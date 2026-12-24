"""S5 report from the Monte Carlo, nominal (B4) and Sobol runs in runs/s5/.

Usage: python scripts/s5_report.py [--tag full]   -> results/s5_report.md, results/s5_summary.json

Effects are counterfactual minus factual within a draw (common random numbers). Per patient: median and
90% interval over draws. Cohort: median and IQR of the per-patient medians. Only aggregates are written.
"""
from __future__ import annotations

import argparse
import glob
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from carotwin import uq  # noqa: E402

RUNS = ROOT / "runs" / "s5"
LABEL = {"p_mean_mmhg": "MAP (mmHg)", "q_ica_mls": "ICA flow (mL/s)", "q_bed_mls": "ICA bed flow (mL/s)",
         "cca_tawss_pa": "CCA TAWSS (Pa)", "ica_tawss_pa": "ICA TAWSS (Pa)",
         "stenosis_dp_mean_mmhg": "stenosis ΔP (mmHg)", "ica_out_p_mean_mmhg": "distal ICA p (mmHg)"}


def load(path: str) -> dict:
    z = np.load(path, allow_pickle=False)
    return {k: z[k] for k in z.files}


def effects(Y: np.ndarray) -> np.ndarray:
    """(patients, draws, rows - 1, outputs): counterfactual minus factual."""
    return Y[:, :, 1:, :] - Y[:, :, :1, :]


def affected(E: np.ndarray) -> np.ndarray:
    """(patients, rows): the intervention changes something for this patient in at least one draw
    (e.g. do(hypertension = 0) only acts on hypertensive records)."""
    with np.errstate(all="ignore"):
        return np.nanmax(np.abs(E), axis=(1, 3)) > 1e-9


def cohort_medians(E: np.ndarray) -> np.ndarray:
    """Median over affected patients of the per-patient median effect, (rows, outputs)."""
    with np.errstate(all="ignore"):
        pp = np.nanmedian(E, axis=1)
        pp = np.where(affected(E)[:, :, None], pp, np.nan)
        return np.nanmedian(pp, axis=0)


def holm(p: np.ndarray) -> np.ndarray:
    """Holm step-down adjusted p-values (NaN entries are left out and stay NaN)."""
    p = np.asarray(p, float)
    out = np.full(p.shape, np.nan)
    idx = np.where(np.isfinite(p))[0]
    order = idx[np.argsort(p[idx])]
    m, run = len(order), 0.0
    for j, i in enumerate(order):
        run = max(run, min(1.0, (m - j) * p[i]))
        out[i] = run
    return out


def paired_test(a: np.ndarray, b: np.ndarray) -> tuple[int, float, float]:
    """Wilcoxon signed-rank on per-patient values a (full) vs b (baseline), finite pairs only:
    (n, median of a - b, p). Zero differences are dropped (Wilcox); all zero -> p = 1."""
    from scipy.stats import wilcoxon
    ok = np.isfinite(a) & np.isfinite(b)
    d = a[ok] - b[ok]
    if not ok.any():
        return 0, np.nan, np.nan
    if np.count_nonzero(np.abs(d) > 1e-12) == 0:
        return int(ok.sum()), 0.0, 1.0
    return int(ok.sum()), float(np.median(d)), float(wilcoxon(d[np.abs(d) > 1e-12]).pvalue)


def ablation_section(cfg: dict, main_run: dict, rows: list[str], k: dict) -> tuple[list[str], dict]:
    """E3 against the baselines: per-patient median effect, full model vs each of B1-B3 (same first draws,
    runs/s5/mc_B*_seed<seed>.npz) and B4 (runs/s5/mc_nominal.npz), Wilcoxon + Holm."""
    ab = cfg["ablations"]
    seed = int(main_run["seed"])
    E_full = effects(main_run["Y"])
    bases = []
    for b in ("B1", "B2", "B3"):
        f = RUNS / f"mc_{b}_seed{seed}.npz"
        if f.exists():
            bases.append((b, load(str(f))))
    if (RUNS / "mc_nominal.npz").exists():
        bases.append(("B4", load(str(RUNS / "mc_nominal.npz"))))
    if not bases:
        return [], {}
    tests = []                       # (baseline, row, output, n, med_full, med_base, med_diff, p)
    used, paired_draws = [], set()
    for b, run in bases:
        common = np.intersect1d(run["patients"], main_run["patients"])
        if len(common) == 0:
            continue
        used.append(b)
        ia = [int(np.where(main_run["patients"] == p)[0][0]) for p in common]
        ib = [int(np.where(run["patients"] == p)[0][0]) for p in common]
        Eb = effects(run["Y"])[ib]
        n_d = Eb.shape[1]
        Ef = E_full[ia] if b == "B4" else E_full[ia, :n_d]       # B1-B3: the same draws (paired)
        if b != "B4":
            paired_draws.add(n_d)
        act = affected(Ef) | affected(Eb)
        with np.errstate(all="ignore"):
            pf, pb = np.nanmedian(Ef, axis=1), np.nanmedian(Eb, axis=1)
        for r, lab in enumerate(rows):
            for o in ab["outputs"]:
                a, c = pf[act[:, r], r, k[o]], pb[act[:, r], r, k[o]]
                n, md, p = paired_test(a, c)
                with np.errstate(all="ignore"):
                    tests.append((b, lab, o, n, float(np.nanmedian(a)) if n else np.nan,
                                  float(np.nanmedian(c)) if n else np.nan, md, p))
    if not used:
        return [], {}
    p_adj = holm(np.array([t[-1] for t in tests]))
    nd = "/".join(str(n) for n in sorted(paired_draws)) or str(ab["draws"])
    L = ["## E3 against the baselines (ablations)", "",
         "Each baseline removes one component: B1 prescribed inflow without autoregulation or collateral, "
         "Young–Tsai loss; B2 Young–Tsai loss instead of the CFD surrogate; B3 interventions as parameter "
         "substitution without abduction; B4 one imputation, nominal θ. B1–B3 rerun the first "
         f"{nd} draws of the full run (same MICE set, U and θ); B4 is compared with the full median over "
         "all draws. Cell: cohort median of the per-patient median effect, full → baseline, over the patients "
         "either acts on; * Holm-adjusted Wilcoxon signed-rank p < "
         f"{ab['alpha']} over all {int(np.isfinite(p_adj).sum())} tests.", ""]
    out = {}
    for b in used:
        L += [f"**{b}**", "", "| Intervention / horizon | n | " + " | ".join(LABEL[o] for o in ab["outputs"]) + " |",
              "|---|---|" + "---|" * len(ab["outputs"])]
        for lab in rows:
            cells, n_row = [], 0
            for t, pa in zip(tests, p_adj):
                if t[0] != b or t[1] != lab:
                    continue
                n_row = max(n_row, t[3])
                star = "*" if np.isfinite(pa) and pa < ab["alpha"] else ""
                cells.append(f"{fmt(t[4], 3)} → {fmt(t[5], 3)}{star}")
                out.setdefault(b, {}).setdefault(lab, {})[t[2]] = {
                    "n": t[3], "median_full": t[4], "median_baseline": t[5], "median_diff": t[6],
                    "p": t[7], "p_holm": float(pa)}
            L.append(f"| {lab} | {n_row} | " + " | ".join(cells) + " |")
        L.append("")
    return L, out


def sparse_patients(min_imputed: int = 12) -> np.ndarray:
    """Cohort indices of records with at least min_imputed imputed variables (S1b: 2 patients, 14-15 of 15)."""
    cohort = json.loads((ROOT / "data" / "s1" / "cohort.json").read_text())["records"]
    imp = json.loads((ROOT / "data" / "s1" / "imputed.json").read_text())["imputed"]
    return np.array([i for i, r in enumerate(cohort) if len(imp.get(r["patient_id"], {})) >= min_imputed], int)


def fmt(x: float, d: int = 2) -> str:
    return "–" if not np.isfinite(x) else f"{x:.{d}f}"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--tag", default="full")
    args = ap.parse_args(argv)
    cfg = uq.load_config()
    runs = sorted(glob.glob(str(RUNS / f"mc_{args.tag}_seed*.npz")))
    if not runs:
        raise SystemExit(f"no runs/s5/mc_{args.tag}_seed*.npz")
    R = [load(r) for r in runs]
    main_run = R[0]
    Y, labels, outs = main_run["Y"], [str(x) for x in main_run["labels"]], [str(x) for x in main_run["outputs"]]
    rows = labels[1:]
    rep = cfg["report_outputs"]
    k = {o: outs.index(o) for o in outs}
    E = effects(Y)
    n_pat, n_draw = Y.shape[:2]
    summary = {"runs": [Path(r).name for r in runs], "patients": int(n_pat), "draws": int(n_draw)}
    L = ["# S5: counterfactual Monte Carlo and global sensitivity", "",
         f"Run `{Path(runs[0]).name}`: {n_pat} patients × {n_draw} draws (MICE set, SCM noise U, model assumptions θ "
         "from `configs/s5_uq.json`), factual + each intervention under the same draw. "
         f"Failed runs: {int(main_run['failed'])} of {n_pat * n_draw * Y.shape[2]}.", ""]
    cf = Y[:, :, 0, k["calib_flag"]]
    shares = {int(c): float(np.mean(cf == c)) for c in (0, 1, 2)}
    summary["calibration_flags"] = shares
    L += [f"Compliance calibration: {100 * shares[0]:.1f}% of draws reach the pulse-pressure target; "
          f"{100 * shares[1]:.1f}% have a target below the reachable PP floor (largest compliance used), "
          f"{100 * shares[2]:.1f}% above the ceiling (smallest compliance used).", ""]

    # ---- E3
    med = cohort_medians(E)
    aff = affected(E)
    with np.errstate(all="ignore"):
        pp = np.where(aff[:, :, None], np.nanmedian(E, axis=1), np.nan)   # per-patient medians, affected only
    L += ["## E3: cohort counterfactuals", "",
          "Over the patients the intervention acts on (n: effect nonzero in at least one draw): median [IQR] "
          "of the per-patient median effect (counterfactual − factual).", "",
          "| Intervention / horizon | n | " + " | ".join(LABEL[o] for o in rep) + " |", "|---|---|" + "---|" * len(rep)]
    summary["E3"] = {}
    for r, lab in enumerate(rows):
        cells = []
        for o in rep:
            v = pp[:, r, k[o]]
            with np.errstate(all="ignore"):
                q1, q3 = np.nanpercentile(v, [25, 75]) if np.isfinite(v).any() else (np.nan, np.nan)
            cells.append(f"{fmt(med[r, k[o]], 3)} [{fmt(q1, 3)}, {fmt(q3, 3)}]")
            summary["E3"].setdefault(lab, {})[o] = {"median": float(med[r, k[o]]), "iqr": [float(q1), float(q3)]}
        L.append(f"| {lab} | {int(aff[:, r].sum())} | " + " | ".join(cells) + " |")
        summary["E3"].setdefault(lab, {})["n"] = int(aff[:, r].sum())
    L.append("")

    La, s_ab = ablation_section(cfg, main_run, rows, k)
    L += La
    if s_ab:
        summary["E3_ablations"] = s_ab

    # ---- by autoregulation mode (structural uncertainty)
    f_names = [str(x) for x in main_run["factors"]]
    am = main_run["theta_unit"][:, :, f_names.index("autoregulation")]
    modes = cfg["factors"]["autoregulation"]["values"]
    mode_idx = np.minimum((am * len(modes)).astype(int), len(modes) - 1)
    L += ["By autoregulation mode (cohort median of per-patient median over the draws with that mode; affected patients):", "",
          "| Intervention | Output | " + " | ".join(modes) + " |", "|---|---|" + "---|" * len(modes)]
    summary["E3_by_autoregulation"] = {}
    for lab in ("bp/acute", "all/acute"):
        r = rows.index(lab)
        for o in ("q_ica_mls", "q_bed_mls", "cca_tawss_pa"):
            cells = []
            for mi, mname in enumerate(modes):
                Em = np.where((mode_idx == mi)[:, :, None, None], E, np.nan)
                v = cohort_medians(Em)[r, k[o]]
                cells.append(fmt(v, 3))
                summary["E3_by_autoregulation"].setdefault(lab, {}).setdefault(o, {})[mname] = float(v)
            L.append(f"| {lab} | {LABEL[o]} | " + " | ".join(cells) + " |")
    L.append("")

    # ---- stenosis subgroup
    nas = Y[:, :, 0, k["nascet"]]
    has = nas >= cfg["min_nascet"]["value"]
    L += ["## Factual stenosis (NASCET ≥ 30%)", "",
          f"{100 * np.mean(has):.1f}% of draws have a lesion that enters the 1D model "
          f"({100 * np.mean(has.any(axis=1)):.1f}% of patients in at least one draw, "
          f"{100 * np.mean(has.mean(axis=1) >= 0.5):.1f}% in at least half).", ""]
    if has.any():
        dp = Y[:, :, 0, k["stenosis_dp_mean_mmhg"]][has]
        psv = Y[:, :, 0, k["psv_cm_s"]][has]
        inr = Y[:, :, 0, k["stenosis_in_range"]][has]
        r_np = rows.index("no_plaque/acute")
        bed = E[:, :, r_np, k["q_bed_mls"]][has]
        dist = E[:, :, r_np, k["ica_out_p_mean_mmhg"]][has]
        L += ["| Quantity (draws with a lesion) | median | P5–P95 |", "|---|---|---|"]
        for name, v in (("NASCET", nas[has]), ("mean translesional ΔP (mmHg)", dp), ("PSV (cm/s)", psv),
                        ("do(plaque = 0): Δ ICA bed flow (mL/s)", bed), ("do(plaque = 0): Δ distal ICA p (mmHg)", dist)):
            a, b, c = np.nanpercentile(v, [50, 5, 95])
            L.append(f"| {name} | {fmt(a)} | {fmt(b)}–{fmt(c)} |")
        L += ["", f"Inside the CFD surrogate range (geometry hull and trained Re_D): {100 * np.nanmean(inr):.1f}% of these draws.", ""]
        summary["stenosis"] = {"share_draws": float(np.mean(has)), "in_range": float(np.nanmean(inr))}

    # ---- E4
    L += ["## E4: per-patient uncertainty", "",
          "Per patient: 90% interval of the effect over draws. Width: median of the interval width over the "
          "patients the intervention acts on. Excludes 0: share of those patients whose interval lies entirely "
          "on one side of zero.", "",
          "| Intervention / horizon | Output | median width | excludes 0 |", "|---|---|---|---|"]
    with np.errstate(all="ignore"):
        lo, hi = np.nanpercentile(E, 5, axis=1), np.nanpercentile(E, 95, axis=1)
    summary["E4"] = {}
    for r, lab in enumerate(rows):
        if not lab.endswith("/acute"):
            continue
        for o in ("p_mean_mmhg", "q_ica_mls", "cca_tawss_pa"):
            a = aff[:, r]
            if not a.any():
                continue
            w = np.nanmedian(hi[a, r, k[o]] - lo[a, r, k[o]])
            ex = np.nanmean((lo[a, r, k[o]] > 0) | (hi[a, r, k[o]] < 0))
            L.append(f"| {lab} | {LABEL[o]} | {fmt(w, 3)} | {100 * ex:.0f}% |")
            summary["E4"].setdefault(lab, {})[o] = {"median_width": float(w), "excludes_zero": float(ex)}
    nom = RUNS / "mc_nominal.npz"
    if nom.exists():
        from scipy.stats import kendalltau
        N = load(str(nom))
        common = np.intersect1d(N["patients"], main_run["patients"])
        ia = [int(np.where(main_run["patients"] == p)[0][0]) for p in common]
        ib = [int(np.where(N["patients"] == p)[0][0]) for p in common]
        EN = effects(N["Y"])[ib, 0]
        L += ["", "Ranking of patients by effect: B4 (one imputation, nominal θ, U at its prior mean except the "
              "abducted cIMT residual) vs the full Monte Carlo median (Kendall τ):", "",
              "| Intervention | Output | Kendall τ |", "|---|---|---|"]
        for lab in ("bp/acute", "all/acute"):
            r = rows.index(lab)
            for o in ("p_mean_mmhg", "q_ica_mls", "cca_tawss_pa"):
                a, b = np.nanmedian(E[ia, :, r, k[o]], axis=1), EN[:, r, k[o]]
                ok = np.isfinite(a) & np.isfinite(b)
                tau = kendalltau(a[ok], b[ok]).statistic if ok.sum() > 2 else np.nan
                L.append(f"| {lab} | {LABEL[o]} | {fmt(tau)} |")
                summary["E4"].setdefault("kendall_b4", {})[f"{lab} {o}"] = float(tau)
    L.append("")

    # ---- E5
    sob = sorted(glob.glob(str(RUNS / "sobol_n*.json")))
    if sob:
        S = json.loads(Path(sob[-1]).read_text())
        f, o = S["factors"], S["outputs"]
        ST, S1 = np.array(S["total_order"]), np.array(S["first_order"])
        lo_, hi_ = np.array(S["total_order_ci"][0]), np.array(S["total_order_ci"][1])
        L += ["## E5: global sensitivity (Sobol)", "",
              f"Saltelli design, n = {S['n']} ({S['evaluations']} patient runs), {S['patients']} patients with fixed U "
              f"(enriched with lesions), outputs = cohort means over them. Total-order index S_T [90% bootstrap CI]; "
              "**bold**: S_T ≥ 0.1 (priority for measurement).", "",
              "| Factor | " + " | ".join(o) + " |", "|---|" + "---|" * len(o)]
        for i, name in enumerate(f):
            cells = []
            for j in range(len(o)):
                c = f"{fmt(ST[j, i])} [{fmt(lo_[j, i])}, {fmt(hi_[j, i])}]"
                cells.append(f"**{c}**" if ST[j, i] >= 0.1 else c)
            L.append(f"| {name} | " + " | ".join(cells) + " |")
        L.append("")
        summary["E5"] = {"file": Path(sob[-1]).name}

    # ---- sensitivity to the calibration flags
    keep = (cf == 0)[:, :, None, None]
    med_ok = cohort_medians(np.where(keep, E, np.nan))
    worst = []
    for r in range(len(rows)):
        for o in rep:
            a, b = med[r, k[o]], med_ok[r, k[o]]
            if np.isfinite(a) and np.isfinite(b):
                worst.append((abs(a - b), rows[r], o, a, b))
    worst.sort(reverse=True)
    if worst:
        d, lab, o, a, b = worst[0]
        L += [f"Leaving out the flagged draws changes the cohort medians of E3 by at most {d:.3g} "
              f"({lab}, {LABEL[o]}: {a:.3g} → {b:.3g}).", ""]
        summary["flag_sensitivity_max"] = float(d)

    # ---- sensitivity without the sparse records (S1b: two patients lack nearly all clinical variables)
    sparse = sparse_patients()
    keep_p = ~np.isin(main_run["patients"], sparse)
    if (~keep_p).any():
        med_s = cohort_medians(E[keep_p])
        worst = sorted(((abs(med[r, k[o]] - med_s[r, k[o]]), rows[r], o, med[r, k[o]], med_s[r, k[o]])
                        for r in range(len(rows)) for o in rep
                        if np.isfinite(med[r, k[o]]) and np.isfinite(med_s[r, k[o]])), reverse=True)
        if worst:
            d, lab, o, a, b = worst[0]
            L += [f"Leaving out the {int((~keep_p).sum())} patients with nearly all clinical variables imputed (S1b) changes "
                  f"the cohort medians of E3 by at most {d:.3g} ({lab}, {LABEL[o]}: {a:.3g} → {b:.3g}).", ""]
            summary["sparse_sensitivity_max"] = float(d)

    # ---- gate
    tol = cfg["gate"]
    rng = np.random.default_rng(0)

    def ok(a, b, o):
        if not (np.isfinite(a) or np.isfinite(b)):
            return True                                    # no affected patient in either
        if not (np.isfinite(a) and np.isfinite(b)):
            return False
        return abs(a - b) <= max(tol["abs"][o], tol["rel"] * max(abs(a), abs(b)))

    def n_bad(m1, m2):
        return [(rows[r], o) for r in range(len(rows)) for o in rep if not ok(m1[r, k[o]], m2[r, k[o]], o)]

    L += ["## S5 gate: stability", "",
          "Seeds: cohort medians of independent Monte Carlo runs agree within the tolerance (Monte Carlo precision). "
          "MICE: the cohort medians from draws with MICE sets 0–9 and 10–19 differ no more than those of random "
          "half-splits of the same draws (95th percentile of 200 splits). Each comparison exceeds that percentile "
          "with probability 0.05 under no imputation effect; the check fails if the number of exceedances is "
          "improbable under that rate (one-sided binomial p < 0.05; the comparisons share draws, so this is "
          "approximate).", ""]
    checks = []
    if len(R) > 1:
        same = all(np.array_equal(r["patients"], main_run["patients"]) for r in R)
        meds = [cohort_medians(effects(r["Y"])) for r in R]
        bad = sorted({b for m in meds[1:] for b in n_bad(meds[0], m)})
        checks.append(("seeds", same and not bad, f"{len(R)} seeds × {n_draw} draws; {len(bad)} of {len(rows) * len(rep)} "
                       "cohort medians outside tolerance" + (f", e.g. {bad[:3]}" if bad else "")))
    # Monte Carlo standard error of the cohort medians (bootstrap over draws) and the draws needed
    boots = []
    for _ in range(50):
        idx = rng.integers(0, n_draw, n_draw)
        boots.append(cohort_medians(E[:, idx]))
    se = np.nanstd(np.array(boots), axis=0)
    need = 0
    for r in range(len(rows)):
        for o in rep:
            t = max(tol["abs"][o], tol["rel"] * abs(med[r, k[o]])) if np.isfinite(med[r, k[o]]) else np.inf
            if np.isfinite(se[r, k[o]]) and se[r, k[o]] > 0:
                need = max(need, int(np.ceil(n_draw * (2 * se[r, k[o]] * np.sqrt(2) / t) ** 2)))
    summary["mc_draws_needed"] = need
    ms = np.floor(main_run["theta_unit"][:, :, -1] * uq.N_MICE)
    def split_meds(mask):
        a = cohort_medians(np.where(mask[:, :, None, None], E, np.nan))
        b = cohort_medians(np.where(~mask[:, :, None, None], E, np.nan))
        return np.abs(a - b)
    d_mice = split_meds(ms <= 9)
    d_rand = np.array([split_meds(rng.random(ms.shape) < 0.5) for _ in range(200)])
    with np.errstate(all="ignore"):
        ref = np.nanpercentile(d_rand, 95, axis=0)
    bad = [(rows[r], o) for r in range(len(rows)) for o in rep
           if np.isfinite(d_mice[r, k[o]]) and d_mice[r, k[o]] > max(ref[r, k[o]], 1e-12)]
    n_cmp = sum(1 for r in range(len(rows)) for o in rep if np.isfinite(d_mice[r, k[o]]))
    from scipy.stats import binom
    p_exc = float(binom.sf(len(bad) - 1, n_cmp, 0.05)) if n_cmp else 1.0
    summary["mice_gate"] = {"exceed": len(bad), "n": n_cmp, "p_binom": p_exc}
    checks.append(("MICE sets 0–9 vs 10–19", p_exc >= 0.05,
                   f"{len(bad)} of {n_cmp} differences above the random-split P95 ({0.05 * n_cmp:.1f} expected by chance); "
                   f"one-sided binomial P(≥ {len(bad)}) = {p_exc:.2f}"
                   + (f", e.g. {bad[:3]}" if bad else "")))
    L += ["| Check | Passed | Detail |", "|---|---|---|"] + [f"| {a} | {'yes' if b else 'no'} | {c} |" for a, b, c in checks]
    L += ["", f"Tolerance: max(abs {tol['abs']}, {tol['rel']:.0%} of the value). Draws per patient needed so that two "
          f"seeds agree within it with about 95% probability (from the bootstrap standard error of this run): about {need}.", ""]
    summary["gate"] = {a: bool(b) for a, b, _ in checks}

    (ROOT / "results" / "s5_report.md").write_text("\n".join(L) + "\n")
    (ROOT / "results" / "s5_summary.json").write_text(json.dumps(summary, indent=1))
    print("\n".join(L))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

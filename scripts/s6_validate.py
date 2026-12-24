"""S6: validation of the factual 1D model (+ CFD stenosis surrogate) against published data.

Usage: python scripts/s6_validate.py [--patients 200] [--sweep-patients 30] [--procs 6]
       -> results/s6_validation.md, results/s6_validation.json (aggregates only)

A. Lesion-free waveforms. Cohort patients (MICE set 0, one abducted SCM noise sample, nominal theta; records
   whose SCM stenosis is >= 30% NASCET left out, as Hoi et al. studied adults with little or no carotid
   disease) against Hoi et al. 2010 (Physiol Meas 31:291, Table 1; phase-contrast MRI, n = 94, age 68 +/- 8):
   mean and peak flow, peak:average, pulsatility index PI = (peak - end-diastolic) / mean and resistance index
   RI = (peak - end-diastolic) / peak in CCA, ICA and ECA. End-diastolic flow is taken as the cycle minimum.
   The CCA mean flow is an SCM input taken from the same paper and the CCA waveform shape is prescribed
   (by default Hoi's own characteristic waveform), so CCA rows check the inputs; the ICA/ECA split over the cycle is a model output.
   CCA time-averaged wall shear stress (1D profile, gamma = 9 and 2) against the in vivo range 1.1-1.3 Pa
   (Reneman & Hoeks 2008, Med Biol Eng Comput 46:499).
B. Stenosis. Lesions of fixed NASCET (Ls/D 2, at 30% of the ICA) imposed on lesion-free cohort patients,
   stump index at its mean and +/- 1 SD (classic autoregulation) and the other autoregulation modes at the mean:
   PSV against the Society of Radiologists in Ultrasound consensus (Grant et al. 2003, Radiology 229:340:
   < 125 cm/s below 50%, 125-230 cm/s at 50-69%, > 230 cm/s at >= 70%) and the IAC criteria for >= 50% NASCET
   (Gornik et al. 2021, Vasc Med 26:515, against catheter angiography: PSV >= 180 cm/s alone, or PSV >= 125 cm/s
   with ICA/CCA PSV ratio >= 2.0; no threshold recommended for >= 70%), and the ICA flow relative to the
   same patient without the lesion against Neff et al. 2005 (Rofo 177:992, phase-contrast MRI, n = 62 +
   20 controls: controls 247 +/- 32 mL/min; 70% 225 +/- 32; 80% 184 +/- 54; 90% 85 +/- 42; grading by
   cross-sectional duplex, which is a local (ECST-like) degree and reads higher than NASCET).
"""
from __future__ import annotations

import argparse
import json
import multiprocessing as mp
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from carotwin import carotid, scm, uq  # noqa: E402

HOI = {  # Table 1, mean +/- SD; flows in mL/min
    "cca": {"mean": (389, 74), "peak": (839, 197), "peak_avg": (2.16, 0.35), "PI": (1.72, 0.40), "RI": (0.79, 0.06)},
    "ica": {"mean": (245, 61), "peak": (402, 89), "peak_avg": (1.67, 0.26), "PI": (1.12, 0.32), "RI": (0.66, 0.08)},
    "eca": {"mean": (125, 49), "peak": (353, 138), "peak_avg": (2.89, 0.63), "PI": (2.60, 0.73), "RI": (0.89, 0.07)},
}
HOI_HR = (65, 10)
WSS_RANGE = (1.1, 1.3)
SRU = [(0.0, 0.5, 0, 125), (0.5, 0.7, 125, 230), (0.7, 1.0, 230, np.inf)]     # NASCET band -> PSV band
IAC_50 = {"psv_alone": 180.0, "psv": 125.0, "ratio": 2.0}   # Gornik et al. 2021, >= 50% NASCET
NEFF_CONTROL = (247.0, 32.0)
NEFF = {0.7: (225.3, 32.2), 0.8: (184.0, 53.8), 0.9: (84.6, 41.9)}
SEVERITIES = (0.3, 0.4, 0.5, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.92)
SCENARIOS = [("classic", "mean"), ("classic", "-1sd"), ("classic", "+1sd"), ("narrow", "mean"), ("none", "mean")]
PROBES = {"cca": "cca_in", "ica": "ica_in", "eca": "eca_out"}

_CTX = None


def _init():
    global _CTX
    _CTX = uq.Context.load()


def mediators(i: int, seed: int) -> dict:
    ctx = _CTX
    th = uq.nominal_theta(ctx.cfg)
    P, _, _ = uq.apply_theta(ctx, th)
    x = ctx.record(i, 0)
    U = scm.abduct(P, x, x["cimt_mean"], 1, np.random.default_rng([seed, i]))[0]
    return scm.mediators(P, x, U)


def model_kw(gamma: float | None = None) -> dict:
    ctx = _CTX
    th = uq.nominal_theta(ctx.cfg)
    _, mc, sur = uq.apply_theta(ctx, th)
    if gamma is not None:
        mc["gamma_profile"]["value"] = gamma
    return dict(cfg=mc, shape=ctx.shape, surrogate=sur)


def indices(a: dict) -> dict:
    q = a["q"] * 60e6                                   # mL/min
    m, pk, lo = float(np.mean(q)), float(q.max()), float(q.min())
    return {"mean": m, "peak": pk, "peak_avg": pk / m, "PI": (pk - lo) / m, "RI": (pk - lo) / pk}


def task_waveform(args) -> dict | None:
    i, seed = args
    med = mediators(i, seed)
    if med["stenosis_pct"] >= 30:
        return None
    out = {"i": i}
    try:
        for g in (9.0, 2.0):
            m = carotid.CarotidModel(carotid.Patient.from_mediators(med), stenosis=None, **model_kw(g))
            _, sim = m.calibrate()
            r = carotid.summary(sim, m.period)
            out[f"tawss_{g:.0f}"] = r["cca_tawss_pa"]
            if g == 9.0:
                out["flag"] = m.calibration_note
                out["distension_pct"] = r["distension_pct"]
                for v, p in PROBES.items():
                    out[v] = indices(sim[p])
    except (RuntimeError, ValueError) as e:
        out["error"] = str(e)[:200]
    return out


def task_sweep(args) -> list[dict]:
    i, seed, mode, si = args
    med = mediators(i, seed)
    rows = []
    pt = carotid.Patient.from_mediators(med)
    try:
        m0 = carotid.CarotidModel(pt, stenosis=None, autoregulation=mode, stump_index=si, **model_kw())
        _, s0 = m0.calibrate()
        q0 = carotid.summary(s0, m0.period)["q_ica_mls"]
    except (RuntimeError, ValueError):
        return rows
    for s in SEVERITIES:
        try:
            m = carotid.CarotidModel(pt, stenosis=carotid.Stenosis(s, 2.0), autoregulation=mode, stump_index=si,
                                     **model_kw())
            _, sim = m.calibrate()
            r = carotid.summary(sim, m.period)
            c = sim["cca_mid"]
            cca_u = 100 * float(np.max(c["q"] / c["a"]))       # peak cross-sectional mean velocity (cm/s)
            rows.append({"i": i, "nascet": s, "psv": r["psv_cm_s"], "cca_u": cca_u, "q_ratio": r["q_ica_mls"] / q0,
                         "q_ica": r["q_ica_mls"], "in_range": bool(r["stenosis_in_range"])})
        except (RuntimeError, ValueError):
            rows.append({"i": i, "nascet": s, "psv": np.nan, "cca_u": np.nan, "q_ratio": np.nan, "q_ica": np.nan, "in_range": False})
    return rows


def fmt(x, d=2):
    return "–" if x is None or not np.isfinite(x) else f"{x:.{d}f}"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--patients", type=int, default=200)
    ap.add_argument("--sweep-patients", type=int, default=30)
    ap.add_argument("--procs", type=int, default=6)
    ap.add_argument("--seed", type=int, default=20261217)
    args = ap.parse_args(argv)
    t0 = time.time()
    n_total = len(json.loads((ROOT / "data" / "s1" / "cohort.json").read_text())["records"])
    rng = np.random.default_rng(args.seed)
    pats = sorted(int(i) for i in rng.choice(n_total, min(args.patients, n_total), replace=False))
    si_cfg = carotid.load_config()["collateral"]["stump_index"]
    si = {"mean": si_cfg["value"], "-1sd": round(si_cfg["value"] - si_cfg["sd"], 3),
          "+1sd": round(si_cfg["value"] + si_cfg["sd"], 3)}
    summary = {"sources": {"waveforms": "Hoi et al. 2010, Physiol Meas 31:291, Table 1",
                           "psv": "Grant et al. 2003, Radiology 229:340 (SRU consensus)",
                           "flow_vs_stenosis": "Neff et al. 2005, Rofo 177:992",
                           "wss": "Reneman & Hoeks 2008, Med Biol Eng Comput 46:499"}}
    with mp.get_context("spawn").Pool(args.procs, initializer=_init) as pool:
        A = [r for r in pool.map(task_waveform, [(i, args.seed) for i in pats]) if r is not None]
        _init()
        lesion_free = [r["i"] for r in A if "error" not in r]
        sweep_pats = lesion_free[:args.sweep_patients]
        jobs = [(i, args.seed, mode, si[k]) for mode, k in SCENARIOS for i in sweep_pats]
        B = pool.map(task_sweep, jobs)
    ok = [r for r in A if "error" not in r]
    period = _CTX.shape[0][-1]
    L = ["# S6: validation against published data", "",
         f"Factual model at nominal assumptions (`configs/s5_uq.json`), MICE set 0, one abducted SCM noise sample per "
         f"patient. {len(pats)} random cohort patients, {len(A)} without an SCM lesion ≥ 30% NASCET, {len(ok)} ran "
         f"({len(A) - len(ok)} failed). Run time {time.time() - t0:.0f} s.", "",
         "## A. Lesion-free flow waveforms vs Hoi et al. 2010 (n = 94, age 68 ± 8, phase-contrast MRI)", "",
         "Cohort mean ± SD of the model; Hoi mean ± SD; z = (model mean − Hoi mean) / Hoi SD. "
         "Pass: |z| ≤ 1 (model cohort mean within one population SD).", "",
         "| Vessel | Index | model | Hoi 2010 | z | pass |", "|---|---|---|---|---|---|"]
    summary["A"] = {}
    n_pass = n_all = 0
    for v in ("cca", "ica", "eca"):
        for k, (mu, sd) in HOI[v].items():
            x = np.array([r[v][k] for r in ok])
            z = (x.mean() - mu) / sd
            p = abs(z) <= 1
            note = (" (SCM input)" if k == "mean" else " (prescribed shape)") if v == "cca" else ""
            d = 0 if k in ("mean", "peak") else 2
            L.append(f"| {v.upper()} | {k}{note} | {x.mean():.{d}f} ± {x.std():.{d}f} | {mu} ± {sd} | {z:+.2f} | {'yes' if p else 'no'} |")
            summary["A"][f"{v}_{k}"] = {"model_mean": float(x.mean()), "model_sd": float(x.std()), "ref": [mu, sd],
                                        "z": float(z), "pass": bool(p)}
            if note == "":
                n_pass += p
                n_all += 1
    hr = 60 / period
    tw9 = np.array([r["tawss_9"] for r in ok])
    tw2 = np.array([r["tawss_2"] for r in ok])
    flags = np.mean([r["flag"] != "ok" for r in ok])
    L += ["", f"CCA rows check the inputs: the inflow is the `{carotid.load_config()['inflow_shape']['value']}` CCA waveform "
          "(configs/s3_carotid.json, inflow_shape) scaled to the SCM flow. "
          "The ICA and ECA rows are model outputs (split of the CCA flow over the cycle by the outlet Windkessels, "
          "compliance shared in proportion to mean flow, so both outlets have the same RC time). "
          f"Heart rate of the prescribed waveform: {hr:.0f} bpm (Hoi: {HOI_HR[0]} ± {HOI_HR[1]}). "
          f"Compliance calibration flagged in {100 * flags:.0f}% of these patients.", "",
          f"CCA time-averaged WSS (1D profile): γ = 9: {np.median(tw9):.2f} Pa [P10–P90 {np.percentile(tw9, 10):.2f}–"
          f"{np.percentile(tw9, 90):.2f}]; γ = 2 (Poiseuille): {np.median(tw2):.2f} Pa [{np.percentile(tw2, 10):.2f}–"
          f"{np.percentile(tw2, 90):.2f}]. In vivo carotid mean WSS 1.1–1.3 Pa (Reneman & Hoeks 2008, review of "
          "ultrasound measurements).", ""]
    summary["A"]["passed"] = [int(n_pass), int(n_all)]
    summary["A"]["tawss"] = {"gamma9_median": float(np.median(tw9)), "gamma2_median": float(np.median(tw2)),
                             "ref": list(WSS_RANGE)}
    summary["A"]["heart_rate"] = hr

    # ---- B
    L += ["## B. Stenosis: PSV and ICA flow", "",
          f"Lesions imposed on {len(sweep_pats)} lesion-free cohort patients (Ls/D 2). PSV: CFD peak jet velocity fit. "
          "SRU agreement: share of runs whose PSV falls in the SRU band of the imposed NASCET degree. "
          "Flow ratio: ICA flow with / without the lesion, same patient.", ""]
    summary["B"] = {}
    for (mode, k), rows_job in zip([(m, k) for m, k in SCENARIOS for _ in sweep_pats], B):
        summary["B"].setdefault(f"{mode} SI {si[k]}", []).extend(rows_job)
    for name, rows in summary["B"].items():
        L += [f"**{name}**", "", "| NASCET | PSV median [P10–P90] (cm/s) | SRU band | in band | ICA flow ratio median [P10–P90] | Neff 2005 ratio ± SD | in CFD range |",
              "|---|---|---|---|---|---|---|"]
        for s in SEVERITIES:
            rs = [r for r in rows if r["nascet"] == s]
            psv = np.array([r["psv"] for r in rs], float)
            qr = np.array([r["q_ratio"] for r in rs], float)
            band = next(b for b in SRU if b[0] <= s < b[1])
            inb = np.nanmean((psv >= band[2]) & (psv < band[3])) if np.isfinite(psv).any() else np.nan
            ref = NEFF.get(s)
            ref_s = f"{ref[0] / NEFF_CONTROL[0]:.2f} ± {ref[1] / NEFF_CONTROL[0]:.2f}" if ref else "–"
            inr = np.mean([r["in_range"] for r in rs]) if rs else np.nan
            L.append(f"| {100 * s:.0f}% | {fmt(np.nanmedian(psv), 0)} [{fmt(np.nanpercentile(psv, 10), 0)}–{fmt(np.nanpercentile(psv, 90), 0)}] | "
                     f"{band[2]}–{'∞' if not np.isfinite(band[3]) else band[3]} | {fmt(100 * inb, 0)}% | "
                     f"{fmt(np.nanmedian(qr))} [{fmt(np.nanpercentile(qr, 10))}–{fmt(np.nanpercentile(qr, 90))}] | {ref_s} | {fmt(100 * inr, 0)}% |")
        L.append("")
    # gate summary on the primary scenario
    prim = summary["B"][f"classic SI {si['mean']}"]
    agree = {}
    for lo, hi, plo, phi in SRU:
        rs = [r for r in prim if lo <= r["nascet"] < hi and np.isfinite(r["psv"])]
        agree[f"{int(100 * lo)}-{int(100 * hi)}"] = float(np.mean([(plo <= r["psv"] < phi) for r in rs])) if rs else None
    neff_ok = {}
    for s, (m, sd) in NEFF.items():
        qr = np.nanmedian([r["q_ratio"] for r in prim if r["nascet"] == s])
        neff_ok[f"{int(100 * s)}"] = {"model": float(qr), "ref": m / NEFF_CONTROL[0], "sd": sd / NEFF_CONTROL[0],
                                      "pass": bool(abs(qr - m / NEFF_CONTROL[0]) <= sd / NEFF_CONTROL[0])}
    iac = {}
    prof = {"γ = 9": 11 / 9, "γ = 2": 2.0}          # centreline / mean velocity, (γ + 2) / γ
    for s_ in SEVERITIES:
        rs = [r for r in prim if r["nascet"] == s_ and np.isfinite(r["psv"])]
        if not rs:
            continue
        e = {"psv180": float(np.mean([r["psv"] >= IAC_50["psv_alone"] for r in rs]))}
        for nm, f in prof.items():
            e[f"cca_psv {nm}"] = float(np.median([f * r["cca_u"] for r in rs]))
            e[f"ratio {nm}"] = float(np.median([r["psv"] / (f * r["cca_u"]) for r in rs]))
            e[f"psv125_ratio2 {nm}"] = float(np.mean([(r["psv"] >= IAC_50["psv"]) and
                                                      (r["psv"] / (f * r["cca_u"]) >= IAC_50["ratio"]) for r in rs]))
        iac[f"{int(round(100 * s_))}"] = e
    def iac_agree(key):
        ok = [(v[key] if int(k) >= 50 else 1 - v[key]) for k, v in iac.items()]
        return float(np.mean(ok)) if ok else None
    iac_acc = {k: iac_agree(k) for k in ("psv180", "psv125_ratio2 γ = 9", "psv125_ratio2 γ = 2")}
    summary["B_gate"] = {"sru_agreement": agree, "neff": neff_ok, "iac_50": iac, "iac_50_accuracy": iac_acc}
    L += ["## IAC 2021 criteria for ≥ 50% NASCET (Gornik et al. 2021)", "",
          "Primary scenario. Share of runs classified ≥ 50% by PSV ≥ 180 cm/s alone, and by PSV ≥ 125 cm/s with an "
          "ICA/CCA PSV ratio ≥ 2.0. The ICA PSV is the CFD peak jet velocity; the CCA PSV is the peak centreline velocity "
          "at mid-CCA from the 1D flow, which depends on the assumed profile: (γ + 2)/γ times the cross-sectional mean, "
          "1.22 at the blunt γ = 9 of the model and 2 for Poiseuille (γ = 2), so both are shown. Correct: positive at "
          "≥ 50%, negative below. Gornik et al. recommend no threshold for ≥ 70% (too few cases).", "",
          "| NASCET | CCA PSV γ = 9 / γ = 2 (cm/s) | ICA/CCA γ = 9 / γ = 2 | PSV ≥ 180 | PSV ≥ 125 & ratio ≥ 2.0, γ = 9 / γ = 2 |",
          "|---|---|---|---|---|"]
    L += [f"| {k}% | {v['cca_psv γ = 9']:.0f} / {v['cca_psv γ = 2']:.0f} | {v['ratio γ = 9']:.2f} / {v['ratio γ = 2']:.2f} | "
          f"{100 * v['psv180']:.0f}% | {100 * v['psv125_ratio2 γ = 9']:.0f}% / {100 * v['psv125_ratio2 γ = 2']:.0f}% |"
          for k, v in iac.items()]
    L += ["", "Correct classification over the severity grid (each NASCET level weighted equally): PSV ≥ 180: "
          f"{fmt(100 * iac_acc['psv180'], 0)}%; PSV ≥ 125 & ratio ≥ 2.0: {fmt(100 * iac_acc['psv125_ratio2 γ = 9'], 0)}% "
          f"(γ = 9), {fmt(100 * iac_acc['psv125_ratio2 γ = 2'], 0)}% (γ = 2). Gornik et al., against angiography: "
          "accuracy 85.2% and 87.4%. The model's CCA PSV at γ = 9 is low for a Doppler value, so the ratio is high there; "
          "γ = 2 is the closer analogue of a spectral peak.", ""]
    L += ["## Summary (primary: classic autoregulation, SI at its mean)", "",
          f"- Waveforms: {n_pass} of {n_all} non-input Hoi indices within one population SD.",
          "- SRU PSV agreement by NASCET band: " + ", ".join(f"{k}%: {fmt(100 * v, 0) if v is not None else '–'}%" for k, v in agree.items()) + ".",
          f"- IAC 2021 ≥ 50% criteria, correct classification: PSV ≥ 180: {fmt(100 * iac_acc['psv180'], 0)}%, "
          f"PSV ≥ 125 & ICA/CCA ≥ 2.0: {fmt(100 * iac_acc['psv125_ratio2 γ = 9'], 0)}% (γ = 9) / "
          f"{fmt(100 * iac_acc['psv125_ratio2 γ = 2'], 0)}% (γ = 2).",
          "- ICA flow ratio vs Neff et al. 2005: " + ", ".join(f"{k}%: {v['model']:.2f} vs {v['ref']:.2f} ± {v['sd']:.2f} ({'pass' if v['pass'] else 'fail'})" for k, v in neff_ok.items()) + ".",
          "", "Not validated here: local CFD WSS at the plaque (the 1D value is a profile estimate), carotid distension "
          "(age-specific reference values of Engelen et al. 2015, J Hypertens 33:1981, are distensibility percentiles in the "
          "full text, not read), and the stump pressure (used to calibrate the collateral, so not independent).", ""]
    for k in list(summary["B"]):
        summary["B"][k] = {"runs": len(summary["B"][k])}       # per-patient rows are not written out
    (ROOT / "results" / "s6_validation.md").write_text("\n".join(L) + "\n")
    (ROOT / "results" / "s6_validation.json").write_text(json.dumps(summary, indent=1))
    print("\n".join(L))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

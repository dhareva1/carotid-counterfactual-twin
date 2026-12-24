"""S6 add-on: ECA outlet compliance share.

Usage: python scripts/s6_eca.py [--patients 60] [--procs 20] -> results/s6_eca.md, results/s6_eca.json

With compliance shared in proportion to mean flow, both outlet beds have the same RC time and the ECA waveform
is too damped against Hoi et al. 2010 (PI 2.60 +/- 0.73, RI 0.89 +/- 0.07), while the ICA is within one SD.
This sweeps the ECA weight w (ECA compliance per unit flow relative to the ICA bed; w = 1 is the S5 model) on
lesion-free cohort patients drawn as in s6_validate.py (same seed, nominal assumptions), recalibrating the total
compliance to the pulse-pressure target each time, and reports
- the waveform indices of ICA and ECA against Hoi (the ECA is then a calibration target, no longer a check),
- the change of the S5 outputs that a reweighting could move: ICA mean flow, CCA TAWSS, CCA pulse pressure,
  and the share of patients whose compliance calibration hits a bound.
Aggregates only.
"""
from __future__ import annotations

import argparse
import copy
import json
import multiprocessing as mp
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

import s6_validate as s6  # noqa: E402
from carotwin import carotid  # noqa: E402

WEIGHTS = (1.0, 0.5, 2.0, 3.0, 5.0, 8.0, 12.0, 20.0)


def task(args):
    i, seed = args
    med = s6.mediators(i, seed)
    if med["stenosis_pct"] >= 30:
        return None
    out = {"i": i}
    for w in WEIGHTS:
        kw = s6.model_kw()
        kw["cfg"] = copy.deepcopy(kw["cfg"])
        kw["cfg"]["eca_compliance_weight"] = {"value": w}
        try:
            m = carotid.CarotidModel(carotid.Patient.from_mediators(med), stenosis=None, **kw)
            _, sim = m.calibrate()
            r = carotid.summary(sim, m.period)
            p = sim["cca_in"]["p"] / carotid.MMHG
            out[w] = {"ica": s6.indices(sim["ica_in"]), "eca": s6.indices(sim["eca_out"]),
                      "q_ica": float(np.mean(sim["ica_in"]["q"])) * 1e6, "tawss": r["cca_tawss_pa"],
                      "pp": float(p.max() - p.min()), "flag": m.calibration_note}
        except (RuntimeError, ValueError) as e:
            out[w] = {"error": str(e)[:200]}
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--patients", type=int, default=60)
    ap.add_argument("--procs", type=int, default=20)
    ap.add_argument("--seed", type=int, default=20261217)
    args = ap.parse_args(argv)
    t0 = time.time()
    n_total = len(json.loads((ROOT / "data" / "s1" / "cohort.json").read_text())["records"])
    rng = np.random.default_rng(args.seed)
    pats = sorted(int(i) for i in rng.choice(n_total, min(200, n_total), replace=False))[:args.patients]
    with mp.get_context("spawn").Pool(args.procs, initializer=s6._init) as pool:
        R = [r for r in pool.map(task, [(i, args.seed) for i in pats]) if r is not None]
    ok = [r for r in R if all("error" not in r[w] for w in WEIGHTS)]
    hoi = s6.HOI
    L = ["# S6 add-on: ECA outlet compliance share", "",
         f"{len(R)} lesion-free cohort patients (s6_validate.py sample, seed {args.seed}), {len(ok)} ran at every weight. "
         "w = ECA compliance per unit mean flow relative to the ICA bed (w = 1: the S5 model, equal RC time); the total "
         "compliance is recalibrated to the PP target at each w. Model: cohort mean of the index; Hoi et al. 2010 "
         "mean ± SD. Δ columns: median over patients of the change against w = 1.", "",
         "| w | ECA PI | ECA RI | ICA PI | ICA RI | Δ ICA mean flow (%) | Δ CCA TAWSS (%) | Δ CCA PP (mmHg) | calib. at bound |",
         "|---|---|---|---|---|---|---|---|---|",
         f"| Hoi 2010 | {hoi['eca']['PI'][0]} ± {hoi['eca']['PI'][1]} | {hoi['eca']['RI'][0]} ± {hoi['eca']['RI'][1]} | "
         f"{hoi['ica']['PI'][0]} ± {hoi['ica']['PI'][1]} | {hoi['ica']['RI'][0]} ± {hoi['ica']['RI'][1]} | | | | |"]
    summ = {"n": len(ok), "weights": {}}
    base = {k: np.array([r[1.0][k] for r in ok]) for k in ("q_ica", "tawss", "pp")}
    for w in WEIGHTS:
        g = lambda v, k: np.array([r[w][v][k] for r in ok])  # noqa: E731
        d_q = np.median(100 * (np.array([r[w]["q_ica"] for r in ok]) / base["q_ica"] - 1))
        d_t = np.median(100 * (np.array([r[w]["tawss"] for r in ok]) / base["tawss"] - 1))
        d_p = np.median(np.array([r[w]["pp"] for r in ok]) - base["pp"])
        fl = np.mean([r[w]["flag"] != "ok" for r in ok])
        row = {"eca_PI": g("eca", "PI").mean(), "eca_RI": g("eca", "RI").mean(), "ica_PI": g("ica", "PI").mean(),
               "ica_RI": g("ica", "RI").mean(), "d_q_ica_pct": d_q, "d_tawss_pct": d_t, "d_pp_mmhg": d_p, "flagged": fl}
        summ["weights"][str(w)] = {k: float(v) for k, v in row.items()}
        L.append(f"| {w:g} | {row['eca_PI']:.2f} | {row['eca_RI']:.2f} | {row['ica_PI']:.2f} | {row['ica_RI']:.2f} | "
                 f"{d_q:+.2f} | {d_t:+.2f} | {d_p:+.2f} | {100 * fl:.0f}% |")
    def zsq(w):
        r = summ["weights"][str(w)]
        z = [(r[f"{v}_{k}"] - hoi[v][k][0]) / hoi[v][k][1] for v in ("ica", "eca") for k in ("PI", "RI")]
        return z, float(np.sum(np.square(z)))
    zs = {w: zsq(w) for w in WEIGHTS}
    w_best = min(WEIGHTS, key=lambda w: zs[w][1])
    summ["z"] = {str(w): {"z_ica_PI_RI_eca_PI_RI": zs[w][0], "sum_z2": zs[w][1]} for w in WEIGHTS}
    summ["w_best"] = w_best
    L += ["", "z = (model − Hoi) / Hoi SD for ICA PI, ICA RI, ECA PI, ECA RI and their sum of squares:", "",
          "| w | z ICA PI | z ICA RI | z ECA PI | z ECA RI | Σz² |", "|---|---|---|---|---|---|"]
    L += [f"| {w:g} | " + " | ".join(f"{z:+.2f}" for z in zs[w][0]) + f" | {zs[w][1]:.2f} |" for w in sorted(WEIGHTS)]
    L += ["", f"Smallest Σz² on this grid: w = {w_best:g}. In a three-element Windkessel the outlet flow pulsatility rises "
          "with the RC time (a stiff bed passes a flow that follows the pressure), so the ECA needs a longer RC time "
          "than the ICA, not a shorter one; in this lumped bed the ECA PI levels off near 2.1. "
          "This is a phenomenological fit: with it the ECA rows become calibration targets, and only the ICA rows stay "
          "an independent check.",
          f"Run time {time.time() - t0:.0f} s.", ""]
    (ROOT / "results" / "s6_eca.md").write_text("\n".join(L) + "\n")
    (ROOT / "results" / "s6_eca.json").write_text(json.dumps(summ, indent=1))
    print("\n".join(L))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

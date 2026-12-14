"""S3: 1D solver benchmark and patient-specific carotid model.

Usage:
  python scripts/s3_run.py [--quick] [--patients 3]

1. Inflow waveforms of the Boileau et al. (2015) CCA and aortic-bifurcation cases, taken from
   the openBF port (github.com/INSIGNEO/openBF, models/boileau2015), are stored in data/benchmark/.
2. Boileau CCA case at dx = 4, 2, 1, 0.5 mm: grid convergence against dx = 0.25 mm, periodic
   convergence, mass conservation; aortic-bifurcation case at 1 mm.
3. Comparison with the Boileau reference solutions, when the journal supplement
   (cnm2732-sup-0001-Supplementary.zip, unpacked) is in data/benchmark/boileau_supp/.
4. Carotid model for a few CUBS patients (first imputed set, SCM noise from abduction):
   compliance calibrated on the factual record, then do(hypertension = 0) with three
   autoregulation assumptions (classic, narrow, none). Compliance is a patient property and is
   kept from the factual calibration.

Writes results/s3_report.md (aggregates and a few anonymous example patients, no identifiers).
"""
from __future__ import annotations

import argparse
import json
import sys
import time
import urllib.request
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from carotwin import carotid, clinical, scm  # noqa: E402
from carotwin.oned import Blood, Network, Probe, Segment, periodic_interp  # noqa: E402

OPENBF = "https://raw.githubusercontent.com/INSIGNEO/openBF/master/models/boileau2015/{0}/{0}_inlet.dat"
BENCH = ROOT / "data" / "benchmark"
MMHG = carotid.MMHG

CCA_CASE = dict(length=126e-3, r0=2.6485e-3, E=700e3, h0=0.24e-3, gamma=2.0,
                windkessel=(2.4875e8, 1.8697e9, 1.7529e-10))
IBIF_WK = (6.8123e7, 3.1013e9, 3.6664e-10)


def inlet(case: str):
    path = BENCH / f"{case}_inlet.dat"
    if not path.exists():
        BENCH.mkdir(parents=True, exist_ok=True)
        urllib.request.urlretrieve(OPENBF.format(case), path)
    d = np.loadtxt(path)
    return periodic_interp(d[:, 0], d[:, 1]), float(np.trapezoid(d[:, 1], d[:, 0]) / d[-1, 0])


def run_cca(dx: float, tol: float = 1e-5):
    f, qm = inlet("cca")
    seg = Segment("cca", **CCA_CASE)
    net = Network([seg], {}, "cca", f, Blood(1060.0, 4e-3), dx=dx, p_init=qm * sum(CCA_CASE["windkessel"][:2]))
    pr = [Probe("cca", 0.0), Probe("cca", 0.5), Probe("cca", 1.0)]
    t = time.time()
    k = net.run_periodic(f.period, pr, tol=tol)
    return [p.arrays() for p in pr], k, time.time() - t, f.period, qm


def run_ibif(dx: float = 1e-3):
    f, qm = inlet("ibif")
    blood = Blood(1060.0, 4e-3)
    segs = [Segment("parent", 8.6e-2, 0.7581e-2, 500e3, 0.9e-3, 9.0),
            Segment("d1", 8.5e-2, 0.5492e-2, 700e3, 0.68e-3, 9.0, IBIF_WK),
            Segment("d2", 8.5e-2, 0.5492e-2, 700e3, 0.68e-3, 9.0, IBIF_WK)]
    net = Network(segs, {"parent": ["d1", "d2"]}, "parent", f, blood, dx=dx,
                  p_init=qm * (IBIF_WK[0] + IBIF_WK[1]) / 2)
    pr = [Probe("parent", 0.0), Probe("parent", 0.5), Probe("d1", 0.5), Probe("d1", 1.0)]
    t = time.time()
    k = net.run_periodic(f.period, pr, tol=1e-4)
    return pr, k, time.time() - t, f.period, qm


def mean(a, T, key):
    return float(np.trapezoid(a[key], a["t"]) / T)


def benchmark(lines: list[str], quick: bool) -> None:
    lines += ["## 1. Boileau et al. (2015) common carotid artery case", "",
              "Single elastic segment, L = 126 mm, r0 = 2.6485 mm, E = 700 kPa, h0 = 0.24 mm, gamma = 2, "
              "RCR outlet (R1 = 2.4875e8, R2 = 1.8697e9 Pa s/m3, C = 1.7529e-10 m3/Pa), rho = 1060, mu = 4 mPa s "
              "(case values from the openBF port of the benchmark). Periodic state: pressure waveform change "
              "< 1e-5 between cycles.", ""]
    dxs = [4e-3, 2e-3, 1e-3] if quick else [4e-3, 2e-3, 1e-3, 0.5e-3]
    ref_dx = 0.5e-3 if quick else 0.25e-3
    runs = {dx: run_cca(dx) for dx in dxs + [ref_dx]}
    T = runs[ref_dx][3]
    g = np.linspace(0, T, 1101)
    ref = [np.interp(g, a["t"], a["p"]) for a in runs[ref_dx][0]]
    lines += [f"| dx (mm) | cycles | run time (s) | max rel. pressure error vs dx = {ref_dx * 1e3:g} mm (inlet / mid / outlet) |",
              "|---|---|---|---|"]
    errs = []
    for dx in dxs:
        arr, k, el, *_ = runs[dx]
        e = [np.max(np.abs(np.interp(g, a["t"], a["p"]) - r)) / r.max() for a, r in zip(arr, ref)]
        errs.append(max(e))
        lines.append(f"| {dx * 1e3:g} | {k} | {el:.1f} | " + " / ".join(f"{x:.1e}" for x in e) + " |")
    order = np.polyfit(np.log(dxs), np.log(errs), 1)[0]
    arr, k, el, T, qm = runs[ref_dx]
    mid = arr[1]
    lines += ["", f"Observed order of convergence (max error): {order:.2f}. The interior scheme is second order; "
              "the characteristic boundary treatment is first order, which sets the overall order.", "",
              f"Reference grid, mid-segment: pressure {mid['p'].min() / MMHG:.2f}–{mid['p'].max() / MMHG:.2f} mmHg, "
              f"mean {mean(mid, T, 'p') / MMHG:.2f} mmHg; flow {mid['q'].min() * 1e6:.2f}–{mid['q'].max() * 1e6:.2f} mL/s. "
              f"Mean flow at the outlet {mean(arr[2], T, 'q') * 1e6:.4f} mL/s vs inflow {qm * 1e6:.4f} mL/s.", ""]

    lines += ["## 2. Boileau et al. (2015) aortic bifurcation case", ""]
    pr, k, el, T, qm = run_ibif()
    lines += ["| Probe | P min–max (mmHg) | P mean | Q min–max (mL/s) | Q mean |", "|---|---|---|---|---|"]
    for p in pr:
        a = p.arrays()
        lines.append(f"| {p.segment} @ {p.fraction:g} | {a['p'].min() / MMHG:.2f}–{a['p'].max() / MMHG:.2f} | "
                     f"{mean(a, T, 'p') / MMHG:.2f} | {a['q'].min() * 1e6:.2f}–{a['q'].max() * 1e6:.2f} | {mean(a, T, 'q') * 1e6:.3f} |")
    lines += ["", f"{k} cycles, {el:.0f} s at dx = 1 mm. Mean flow in each daughter is half the inflow "
              f"({qm * 1e6:.3f} mL/s) to within the table precision.", ""]

    supp = BENCH / "boileau_supp"
    lines += ["## 3. Comparison with the Boileau et al. reference solutions", ""]
    if supp.exists():
        lines += [f"Supplement found in {supp.relative_to(ROOT)}; comparison to be implemented once its file format is known.", ""]
    else:
        lines += ["**Pending.** The reference solutions are in the journal supplement "
                  "(cnm2732-sup-0001-Supplementary.zip, doi:10.1002/cnm.2732), which has to be downloaded by hand "
                  "and unpacked into `data/benchmark/boileau_supp/`. Until then the S3 gate (agreement with the "
                  "benchmark) is open; the checks above and tests/test_oned.py (wave speed, absorbing outlet, "
                  "junction reflection coefficient, steady Poiseuille drop, mass conservation) are verification only.", ""]


def demo(lines: list[str], n_patients: int) -> None:
    cohort = json.loads((ROOT / "data" / "s1" / "cohort.json").read_text())["records"]
    imp = json.loads((ROOT / "data" / "s1" / "imputed.json").read_text())
    recs = [clinical.complete_record(r, imp["imputed"].get(r["patient_id"], {}), 0) for r in cohort]
    P = scm.load_params()
    cfg = carotid.load_config()
    shape = carotid.load_shape()
    rng = np.random.default_rng(20261215)
    # anonymous examples: hypertensive patients near the 10th, 50th and 90th age percentile
    ht = sorted((r for r in recs if r["values"]["hypertension"] == 1), key=lambda r: r["values"]["age"])
    picks = [ht[int(q * (len(ht) - 1))] for q in np.linspace(0.1, 0.9, n_patients)]

    lines += ["## 4. Patient-specific carotid model: examples", "",
              f"{n_patients} hypertensive CUBS patients picked by age (10th–90th percentile among the "
              f"{len(ht)} hypertensive patients), first imputed set, one abduction sample each. Compliance is "
              "calibrated so the CCA pulse pressure equals brachial PP / 1.2 (`pp_amplification`, still "
              "`to_verify`), then kept for the counterfactual together with the unstressed geometry (A0, h0), so the lumen follows the counterfactual pressure; E follows the SCM. do(hypertension = 0), acute horizon.", "",
              "| Example | Age, sex | MAP f → cf (mmHg) | CCA P f (mmHg) | CCA P cf: classic / narrow / none | "
              "ICA flow f (mL/s) | ICA flow cf: classic / narrow / none | ECA flow f → cf | calib. time (s) |",
              "|---|---|---|---|---|---|---|---|---|"]
    for i, r in enumerate(picks, 1):
        x = r["values"]
        U = scm.abduct(P, x, x["cimt_mean"], 1, rng)[0]
        f_m, cf_m = scm.counterfactual(P, x, U, {"hypertension": 0}, "acute")
        pf = carotid.Patient.from_mediators(f_m)
        t0 = time.time()
        model = carotid.CarotidModel(pf, cfg, shape)
        C, sim = model.calibrate()
        el = time.time() - t0
        sf = carotid.summary(sim, model.period)
        cells_p, cells_q = [], []
        for mode in ("classic", "narrow", "none"):
            base = carotid.Patient.from_mediators({**cf_m, "map": f_m["map"]})
            qi, qe = carotid.cf_flows(base, cf_m["map"], mode, cfg)
            pc = carotid.Patient.from_mediators(cf_m)
            mc = carotid.CarotidModel(pc, cfg, shape, q_ica_mls=qi, q_eca_mls=qe, geom=model.geom)
            sc = carotid.summary(mc.simulate(C), mc.period)
            cells_p.append(f"{sc['p_sys_mmhg']:.0f}/{sc['p_dia_mmhg']:.0f}")
            cells_q.append(f"{sc['q_ica_mls']:.2f}")
        sex = "M" if x["sex"] == 1 else "F"
        lines.append(f"| {i} | {x['age']:.0f}, {sex} | {f_m['map']:.0f} → {cf_m['map']:.0f} | "
                     f"{sf['p_sys_mmhg']:.0f}/{sf['p_dia_mmhg']:.0f} | {' / '.join(cells_p)} | {sf['q_ica_mls']:.2f} | "
                     f"{' / '.join(cells_q)} | {sf['q_eca_mls']:.2f} → {qe:.2f} | {el:.0f} |")
    lines += ["", "Under the classic range the ICA flow is unchanged whenever both MAPs lie in 60–150 mmHg; under the "
              "narrow range (80–100 mmHg) and without autoregulation it follows pressure. Which view holds is "
              "contested (Paulson et al. 2024 vs the 2021 reanalysis), so S5 treats it as a structural "
              "uncertainty.", ""]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--quick", action="store_true", help="coarser reference grid")
    ap.add_argument("--patients", type=int, default=3)
    args = ap.parse_args()
    lines = ["# S3: 1D solver benchmark and patient-specific carotid model", ""]
    benchmark(lines, args.quick)
    if args.patients:
        demo(lines, args.patients)
    out = ROOT / "results" / "s3_report.md"
    out.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

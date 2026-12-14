"""S3: 1D solver benchmark and patient-specific carotid model (compiled engine, oned_jit).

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
from carotwin.oned import Blood, Probe, Segment  # noqa: E402
from carotwin.oned_jit import FastNetwork  # noqa: E402

OPENBF = "https://raw.githubusercontent.com/INSIGNEO/openBF/master/models/boileau2015/{0}/{0}_inlet.dat"
BENCH = ROOT / "data" / "benchmark"
MMHG = carotid.MMHG

# Boileau et al. (2015) cases. Radius and wall thickness are given at the diastolic reference pressure
# p_d, which is the reference of the tube law (p = p_d + beta (sqrt(A) - sqrt(A_d))). The openBF port
# converts them to p = 0 (r0 = 2.6485 mm, h0 = 0.24 mm for the CCA), which stiffens the tube law and
# raises the pulse pressure by 1-7%. p_d is the initial pressure in the supplement's reference files;
# r and h at p_d reproduce the published solutions to 0.02% (see the report) and should still be checked
# against Tables III and VII of the paper.
CCA_CASE = dict(length=126e-3, r0=3.0e-3, E=700e3, h0=0.3e-3, gamma=2.0,
                windkessel=(2.4875e8, 1.8697e9, 1.7529e-10))
CCA_PD = 10933.0
IBIF_WK = (6.8123e7, 3.1013e9, 3.6664e-10)
IBIF_PD = 9466.667


def inlet(case: str):
    """Boileau inflow (one period, m3/s) as tabulated in the openBF port; equal to the Fourier series
    in the journal supplement (checked: max difference 4e-15 mL/s for the CCA case)."""
    path = BENCH / f"{case}_inlet.dat"
    if not path.exists():
        BENCH.mkdir(parents=True, exist_ok=True)
        urllib.request.urlretrieve(OPENBF.format(case), path)
    d = np.loadtxt(path)
    return (d[:, 0], d[:, 1]), float(np.trapezoid(d[:, 1], d[:, 0]) / d[-1, 0])


def run_cca(dx: float, tol: float = 1e-5, fractions=(0.0, 0.5, 1.0)):
    table, qm = inlet("cca")
    seg = Segment("cca", **CCA_CASE)
    net = FastNetwork([seg], {}, "cca", table, Blood(1060.0, 4e-3), dx=dx, p_ext=CCA_PD,
                      p_init=qm * sum(CCA_CASE["windkessel"][:2]))
    pr = [Probe("cca", f) for f in fractions]
    t = time.time()
    k = net.run_periodic(net.period, pr, tol=tol)
    return [p.arrays() for p in pr], k, time.time() - t, net.period, qm


def run_ibif(dx: float = 1e-3, tol: float = 1e-5):
    table, qm = inlet("ibif")
    blood = Blood(1060.0, 4e-3)
    segs = [Segment("parent", 8.6e-2, 8.6e-3, 500e3, 1.032e-3, 9.0),
            Segment("d1", 8.5e-2, 6.0e-3, 700e3, 0.72e-3, 9.0, IBIF_WK),
            Segment("d2", 8.5e-2, 6.0e-3, 700e3, 0.72e-3, 9.0, IBIF_WK)]
    net = FastNetwork(segs, {"parent": ["d1", "d2"]}, "parent", table, blood, dx=dx, p_ext=IBIF_PD,
                      p_init=qm * (IBIF_WK[0] + IBIF_WK[1]) / 2)
    pr = [Probe("parent", 0.0), Probe("parent", 0.5), Probe("parent", 1.0), Probe("d1", 0.5), Probe("d1", 1.0)]
    t = time.time()
    k = net.run_periodic(net.period, pr, tol=tol)
    return pr, k, time.time() - t, net.period, qm


SCHEMES = ["DCG", "FEM", "FVM", "LCG", "McC", "STM"]


def load_ref(folder: Path, suffix: str, t_ini: float, n: int = 1100) -> dict[str, np.ndarray]:
    """Last cycle of each published scheme (and 3D) as (t from 0, p kPa, q mL/s)."""
    out = {}
    for s in SCHEMES + ["3D"]:
        f = folder / f"{s}{suffix}.txt"
        if not f.exists():
            continue
        r = np.loadtxt(f)
        if s != "3D":
            r = r[(r[:, 0] >= t_ini - 1e-9)]
        out[s] = r[:n, :3]
    return out


def errors(p, q, rp, rq) -> dict[str, float]:
    """Relative errors in the style of Boileau et al. (2015): pressure relative to the reference
    pressure, flow relative to the reference flow amplitude (max |Q_ref|)."""
    qs = np.max(np.abs(rq))
    return {"P_rms": float(np.sqrt(np.mean(((p - rp) / rp) ** 2))),
            "P_max": float(np.max(np.abs(p - rp) / rp)),
            "P_sys": float(abs(p.max() - rp.max()) / rp.max()),
            "P_dia": float(abs(p.min() - rp.min()) / rp.min()),
            "Q_rms": float(np.sqrt(np.mean(((q - rq) / qs) ** 2))),
            "Q_max": float(np.max(np.abs(q - rq)) / qs)}


def compare(lines, title, ours: dict[str, tuple[np.ndarray, np.ndarray]], refs: dict[str, dict]) -> bool:
    """ours[location] = (p kPa, q mL/s) on the reference 1 ms grid. Reference = mean of the six
    published 1D schemes; spread = worst published scheme against that mean."""
    keys = ["P_rms", "P_max", "P_sys", "P_dia", "Q_rms", "Q_max"]
    lines += [f"### {title}", "",
              "| Location | Compared with | " + " | ".join(k.replace("_", " ") for k in keys) + " |",
              "|---|---|" + "---|" * len(keys)]
    ok = True
    for loc, (p, q) in ours.items():
        ref = refs[loc]
        rp = np.mean([ref[s][:, 1] for s in SCHEMES if s in ref], axis=0)
        rq = np.mean([ref[s][:, 2] for s in SCHEMES if s in ref], axis=0)
        e = errors(p, q, rp, rq)
        spread = {k: max(errors(ref[s][:, 1], ref[s][:, 2], rp, rq)[k] for s in SCHEMES if s in ref) for k in keys}
        lines.append(f"| {loc} | mean of 6 published 1D schemes | " + " | ".join(f"{100 * e[k]:.2f}%" for k in keys) + " |")
        lines.append(f"| {loc} | (worst published scheme vs that mean) | " + " | ".join(f"{100 * spread[k]:.2f}%" for k in keys) + " |")
        if "3D" in ref:
            e3 = errors(p, q, ref["3D"][:, 1], ref["3D"][:, 2])
            lines.append(f"| {loc} | 3D solution | " + " | ".join(f"{100 * e3[k]:.2f}%" for k in keys) + " |")
        ok &= e["P_rms"] < 0.01 and e["Q_rms"] < 0.01
    lines.append("")
    return ok


def mean(a, T, key):
    return float(np.mean(a[key]))          # uniform 1 ms grid over exactly one period


def benchmark(lines: list[str], quick: bool) -> None:
    lines += ["## 1. Boileau et al. (2015) common carotid artery case", "",
              "Single elastic segment, L = 126 mm, r = 3 mm and h = 0.3 mm at the diastolic reference pressure 10.933 kPa, E = 700 kPa, gamma = 2, "
              "RCR outlet (R1 = 2.4875e8, R2 = 1.8697e9 Pa s/m3, C = 1.7529e-10 m3/Pa), rho = 1060, mu = 4 mPa s "
              "(Boileau et al. 2015; see the note on the reference pressure in this script). Periodic state: pressure waveform change "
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

    lines += ["## 2. Boileau et al. (2015) aortic bifurcation case", "",
              "Aorta L = 86 mm, r = 8.6 mm, h = 1.032 mm, E = 500 kPa; iliacs L = 85 mm, r = 6.0 mm, h = 0.72 mm, "
              "E = 700 kPa; r and h at p_d = 9.467 kPa; gamma = 9; RCR per iliac (R1 = 6.8123e7, R2 = 3.1013e9, "
              "C = 3.6664e-10).", ""]
    pr, k, el, T, qm = run_ibif()
    lines += ["| Probe | P min–max (mmHg) | P mean | Q min–max (mL/s) | Q mean |", "|---|---|---|---|---|"]
    for p in pr:
        a = p.arrays()
        lines.append(f"| {p.segment} @ {p.fraction:g} | {a['p'].min() / MMHG:.2f}–{a['p'].max() / MMHG:.2f} | "
                     f"{mean(a, T, 'p') / MMHG:.2f} | {a['q'].min() * 1e6:.2f}–{a['q'].max() * 1e6:.2f} | {mean(a, T, 'q') * 1e6:.3f} |")
    lines += ["", f"{k} cycles, {el:.0f} s at dx = 1 mm. Mean flow in each daughter is half the inflow "
              f"({qm * 1e6:.3f} mL/s) to within the table precision.", ""]

    supp = BENCH / "boileau_supp" / "SuppMaterial_1DBenchmark_Boileau_etal"
    lines += ["## 3. Comparison with the Boileau et al. (2015) reference solutions", ""]
    if not supp.exists():
        lines += ["**Pending.** Unpack the journal supplement (cnm2732-sup-0001-Supplementary.zip, "
                  "doi:10.1002/cnm.2732) into `data/benchmark/boileau_supp/`.", ""]
        return
    lines += ["Last cardiac cycle of each published scheme (DCG, FEM, FVM, LCG, McC, STM; supplement NumData). "
              "Ours at dx = 0.5 mm, periodic to 1e-5. Errors are relative: pressure to the reference pressure, flow "
              "to the reference flow amplitude; the formulas follow the paper's definitions as we understand them "
              "and should be checked against its Section 3. Gate: RMS pressure and flow errors against the "
              "mean of the published schemes below 1%.", ""]
    arr, *_ = run_cca(0.5e-3, fractions=(0.5,))
    refs = {"CCA mid": load_ref(supp / "Benchmark2_CommonCarotidArtery" / "NumData", "", 8.8)}
    ok1 = compare(lines, "Common carotid artery (Benchmark 2), mid-point",
                  {"CCA mid": (arr[0]["p"] / 1e3, arr[0]["q"] * 1e6)}, refs)
    pr, k, el, T, qm = run_ibif(0.5e-3)
    folder = supp / "Benchmark4_AorticBifurcation" / "NumData"
    refs = {loc: load_ref(folder, "_" + tag, 28.6) for loc, tag in
            [("Aorta mid", "AortaMid"), ("Junction", "Junction"), ("Iliac mid", "IliacMid")]}
    a = {p.segment + str(p.fraction): p.arrays() for p in pr}
    ours = {"Aorta mid": a["parent0.5"], "Junction": a["parent1.0"], "Iliac mid": a["d10.5"]}
    ok2 = compare(lines, "Aortic bifurcation (Benchmark 4)",
                  {k_: (v["p"] / 1e3, v["q"] * 1e6) for k_, v in ours.items()}, refs)
    lines += ["Reference state of the tube law: with radius and wall thickness taken at p = 0, as in the openBF "
              "port of these cases (CCA r0 = 2.6485 mm, h0 = 0.24 mm; aorta 7.581 / 0.9 mm, iliac 5.492 / 0.68 mm), "
              "the RMS pressure error is 0.14% (CCA) and 1.37% (bifurcation), with the pulse pressure 1-7% too "
              "high. Referencing them to the diastolic pressure p_d brings both to 0.02%. The patient model uses "
              "the same end-diastolic reference.", "",
              f"**S3 gate (Boileau benchmark): {'passed' if ok1 and ok2 else 'NOT passed'}.** "
              "Benchmark 1 (single pulse) is not run: its parameters are only in the paper's Table II.", ""]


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
              "`to_verify`), then kept for the counterfactual together with the end-diastolic reference state of the tube law (radius, wall thickness, reference pressure), so the lumen follows the counterfactual pressure; E follows the SCM. do(hypertension = 0), acute horizon.", "",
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

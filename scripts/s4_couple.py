"""S4: the CFD stenosis surrogate inside the 1D CCA-ICA-ECA model, for one reference patient.

Usage: python scripts/s4_couple.py   -> results/s4_coupling.md

Severity sweep (NASCET 0-90%, Ls/D 2, lesion at 30% of the ICA) under the three autoregulation
assumptions with the circle of Willis collateral, then the collateral capacity (stump index) varied. Columns: mean ICA flow, mean and peak translesional loss, mean distal ICA pressure and the
peak jet velocity (CFD counterpart of PSV). Reference patient: SCM-like mediators of a 60-year-old with
MAP 98 mmHg; the point is the behaviour of the coupled model, not a clinical prediction.
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from carotwin.carotid import CarotidModel, Patient, Stenosis, load_config, summary  # noqa: E402

PT = Patient(d_cca_mm=6.5, E_kpa=600, cimt_mm=0.8, mu_mpas=3.6, q_cca_mls=6.5, ica_fraction=0.7,
             sbp=135, dbp=80, map=98)
SEVERITIES = (0.0, 0.3, 0.5, 0.6, 0.7, 0.75, 0.8, 0.85, 0.9)


def re_cell(r: dict) -> str:
    m = r["stenosis_re_max"]
    return f"{r['stenosis_re_peak']:.0f} / " + ("–" if m != m else f"{m:.0f}")


def table(mode: str, si: float) -> list[str]:
    L = ["| NASCET | ICA flow (mL/s) | collateral (mL/s) | bed flow (mL/s) | ΔP mean (mmHg) | ΔP peak (mmHg) | "
         "distal ICA mean p (mmHg) | PSV (cm/s) | peak Re_D / trained max | in CFD range |", "|---|---|---|---|---|---|---|---|---|---|"]
    for s in SEVERITIES:
        t = time.time()
        m = CarotidModel(PT, stenosis=Stenosis(s, 2.0) if s > 0 else None, autoregulation=mode, stump_index=si)
        _, sim = m.calibrate()
        r = summary(sim, m.period)
        f = (lambda k, d=1: "–" if r.get(k) is None else f"{r[k]:.{d}f}")
        bed = r.get("q_bed_mls", r["q_ica_mls"])
        L.append(f"| {100 * s:.0f}% | {r['q_ica_mls']:.2f} | {f('q_collateral_mls', 2)} | {bed:.2f} | "
                 f"{f('stenosis_dp_mean_mmhg')} | {f('stenosis_dp_peak_mmhg')} | {f('ica_distal_p_mean_mmhg')} | "
                 f"{f('psv_cm_s', 0)} | {'–' if s == 0 else re_cell(r)} | {'–' if s == 0 else ('yes' if r['stenosis_in_range'] else 'no')} |")
        print(mode, si, s, f"{time.time() - t:.1f}s", flush=True)
    return L + [""]


def main() -> int:
    c = load_config()["collateral"]["stump_index"]
    si, sd = c["value"], c["sd"]
    L = ["# S4: stenosis surrogate coupled to the 1D model", "",
         f"Reference patient: CCA {PT.d_cca_mm} mm, E {PT.E_kpa} kPa, cIMT {PT.cimt_mm} mm, μ {PT.mu_mpas} mPa s, "
         f"CCA flow {PT.q_cca_mls} mL/s (ICA fraction {PT.ica_fraction}), BP {PT.sbp}/{PT.dbp} (MAP {PT.map}) mmHg. "
         "Lesion Ls/D = 2 at 30% of the ICA length. Compliance recalibrated to the pulse pressure for each case. "
         f"Collateral (circle of Willis) from the stump index SI = {si} (McCarthy et al. 1996) unless stated; "
         "bed flow = ICA + collateral, the flow reaching the ipsilateral ICA territory.", ""]
    for mode in ("classic", "narrow", "none"):
        L += [f"## Autoregulation: {mode}, SI {si}", ""] + table(mode, si)
    for x in (0.0, round(si - sd, 3), round(si + sd, 3)):
        L += [f"## Collateral sensitivity: classic, SI {x}" + (" (no collateral)" if x == 0 else ""), ""] + table("classic", x)
    L += ["Notes: the bed keeps its lesion-free flow while the distal mean pressure stays at or above the lower "
          "autoregulation limit and is at its smallest resistance below it (`CarotidModel.bed_demand`); the "
          "collateral supplies (MAP - p_d) / R_c, with R_c set so that an occluded ICA gives a distal pressure "
          "of SI MAP (`collateral_resistance`), and the ICA carries the rest (`stenosed_ica_flow`). The collateral "
          "enters the mean balance only; the collateral flow column uses the simulated mean pressure at the distal "
          "ICA outlet. In CFD range: the geometry is inside the convex hull of the trained geometries and the peak Re_D through the lesion is not above the highest Re_D trained there (`StenosisSurrogate.in_range`); outside it the loss is extrapolated in flow. The distal resistance is set from a quasi-steady loss on the CCA waveform shape, which is "
          "more pulsatile than the ICA's; the simulated mean ICA flow can be up to about 2% above the target.", ""]
    (ROOT / "results" / "s4_coupling.md").write_text("\n".join(L))
    print("\n".join(L))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

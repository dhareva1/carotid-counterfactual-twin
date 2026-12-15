"""S4 pulsatile runs and the inertance coefficient Ku.

Usage:
  python scripts/s4_pulse.py run [--work ~/carotwin-work/s4] [--jobs 3]
  python scripts/s4_pulse.py fit

Runs. Eight geometries of the steady sweep with NASCET <= 0.8 (above that the convective term dwarfs the
inertial one and Ku is not identifiable), plus a stenosis-free tube that checks the Womersley
subtraction. Inflow: the carotid waveform of Boileau et al. (2015) (period 1.1 s, peak/mean 2.05),
scaled to a mean Re_D of min(300, 0.9 x the largest steady-sweep Re_D of the geometry / 2.05) so that the
systolic peak stays inside the flow range on which the steady Kv, Kt were fitted. Mesh refinement 0.67
(the GCI study puts f = 1 within 0.6% of the extrapolated loss), two cycles, the second one is used.

Fit, per geometry, on the last cycle:
  (a) Ku alone, with Kv, Kt fixed to the steady fit of the same geometry;
  (b) Kv, Kt, Ku together, as a check of the quasi-steady assumption;
and the error of the loss model with Ku = 0, with the fitted Ku, and with Young & Tsai's Ku = 1.2.
Writes results/s4_pulse.json and appends to results/s4_report.md.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

from carotwin import cfd  # noqa: E402
from carotwin.cfd_pulse import PulseSpec, Waveform, run_pulse  # noqa: E402
from s4_fit import basis, fit_geometries  # noqa: E402

GEOMETRIES = [(0.4087, 1.8986), (0.4996, 3.5369), (0.5748, 1.2300), (0.6421, 2.3977),
              (0.6899, 1.2955), (0.7217, 3.2108), (0.7522, 2.0807), (0.7921, 2.2828)]
REFINE = 0.67
PEAK_TO_MEAN = 2.05
KU_YOUNG_TSAI = 1.2


def waveform() -> Waveform:
    d = np.loadtxt(ROOT / "data" / "benchmark" / "cca_inlet.dat")
    return Waveform(d[:, 0], d[:, 1])


def sweep_geometries() -> dict:
    runs = json.loads((ROOT / "results" / "s4_cases.json").read_text())
    out = {}
    for g in fit_geometries([r for r in runs if "dp_excess" in r]):
        out[(round(g["nascet"], 4), round(g["length_ratio"], 4))] = g
    return out


def specs() -> list[PulseSpec]:
    wf = waveform()
    geoms = sweep_geometries()
    out = [PulseSpec(cfd.StenosisCase(nascet=0.0, length_ratio=2.0, re_d=300, refine=REFINE), wf)]
    for s, lr in GEOMETRIES:
        g = geoms[(s, lr)]
        re_max = max(4 * q / (math.pi * g["case"]["diameter"] * g["case"]["viscosity"] / g["case"]["density"])
                     for q in g["q"])
        re_mean = min(300.0, 0.9 * re_max / PEAK_TO_MEAN)
        out.append(PulseSpec(cfd.StenosisCase(nascet=g["case"]["nascet"], length_ratio=g["case"]["length_ratio"],
                                              re_d=round(re_mean, 1), refine=REFINE), wf))
    return out


def run(work: Path, jobs: int) -> None:
    foam = cfd.DockerFoam(work).start()

    def one(spec):
        case = work / "pulse" / spec.tag()
        if (case / "result.json").exists():
            return json.loads((case / "result.json").read_text())
        try:
            r = run_pulse(foam, case, spec)
        except Exception as e:
            r = {"tag": spec.tag(), "error": str(e)[-1500:]}
        print(spec.tag(), {k: r.get(k) for k in ("periodicity_rms", "wall_s", "error")}, flush=True)
        return r

    with ThreadPoolExecutor(jobs) as ex:
        list(ex.map(one, specs()))


def fit(work: Path) -> dict:
    wf = waveform()
    geoms = sweep_geometries()
    rows = []
    for spec in specs():
        case = work / "pulse" / spec.tag()
        if not (case / "pulse.npz").exists():
            continue
        c = spec.case
        z = np.load(case / "pulse.npz")
        t, dp, tube, q, dq = z["t"], z["dp"], z["tube"], z["q"], z["dq"]
        last = t >= t[-1] - wf.period + 1e-12
        t, ex, q, dq = t[last], (dp - tube)[last], q[last], dq[last]
        a0 = math.pi * c.r0 ** 2
        row = {"tag": spec.tag(), "nascet": c.nascet, "length_ratio": c.length_ratio, "re_mean": c.re_d,
               "periodicity_rms": json.loads((case / "result.json").read_text()).get("periodicity_rms")}
        if c.nascet == 0:
            row["tube_check_rms_pa"] = float(np.sqrt(np.mean(ex ** 2)))
            row["tube_drop_rms_pa"] = float(np.sqrt(np.mean(tube[last] ** 2)))
            rows.append(row)
            continue
        cd = {"diameter": c.diameter, "nascet": c.nascet, "viscosity": c.viscosity, "density": c.density}
        B = basis(cd, np.abs(q)) * np.stack([np.ones_like(q), np.sign(q)], axis=1)   # Q|Q| for the Kt term
        bu = c.density * c.ls / a0 * dq
        g = geoms[(round(c.nascet, 4), round(c.length_ratio, 4))]
        qs = B @ np.array([g["Kv"], g["Kt"]])
        # (a) Ku with Kv, Kt from the steady sweep: least squares on the residual
        ku = float(np.dot(bu, ex - qs) / np.dot(bu, bu))
        # (b) all three free
        k3, *_ = np.linalg.lstsq(np.column_stack([B, bu]), ex, rcond=None)
        scale = np.sqrt(np.mean(ex ** 2))

        def rms(pred):
            return float(np.sqrt(np.mean((pred - ex) ** 2)) / scale)
        row.update({"Kv_steady": g["Kv"], "Kt_steady": g["Kt"], "Ku": ku,
                    "Kv_free": float(k3[0]), "Kt_free": float(k3[1]), "Ku_free": float(k3[2]),
                    "rms_pa": float(scale), "peak_pa": float(ex.max()),
                    "inertial_share": float(np.sqrt(np.mean((ku * bu) ** 2)) / scale),
                    "err_ku0": rms(qs), "err_ku_fit": rms(qs + ku * bu), "err_ku_yt": rms(qs + KU_YOUNG_TSAI * bu),
                    "err_free": rms(np.column_stack([B, bu]) @ k3)})
        np.savez_compressed(case / "fit.npz", t=t, ex=ex, qs=qs, inertial=ku * bu)
        rows.append(row)
    sten = [r for r in rows if r["nascet"] > 0]
    out = {"rows": rows}
    if sten:
        kus = np.array([r["Ku"] for r in sten])
        w = np.array([r["inertial_share"] for r in sten])
        out["Ku_pooled"] = float(np.sum(w * kus) / np.sum(w)) if w.sum() > 0 else float(np.median(kus))
        out["Ku_median"] = float(np.median(kus))
    (ROOT / "results" / "s4_pulse.json").write_text(json.dumps(out, indent=1))
    return out


def report(out: dict) -> str:
    L = ["", "## Pulsatile runs: inertance Ku", "",
         "URANS (k-ω SST) on the wedge, Womersley inflow with the Boileau et al. (2015) carotid waveform, last of two "
         "cycles. Excess loss = CFD drop between the stations minus the analytic Womersley drop of the unobstructed "
         "tube. Errors are RMS over the cycle relative to the RMS excess loss.", ""]
    for r in out["rows"]:
        if r["nascet"] == 0:
            L.append(f"Tube check (no stenosis, mean Re {r['re_mean']:.0f}): RMS of CFD minus Womersley drop "
                     f"{r['tube_check_rms_pa']:.2f} Pa, against an RMS tube drop of {r['tube_drop_rms_pa']:.1f} Pa.")
            L.append("")
    L += ["| NASCET | Ls/D | mean Re | RMS loss (Pa) | Ku | Ku (Kv, Kt, Ku free) | inertial share | "
          "error Ku = 0 | error fitted Ku | error Ku = 1.2 | periodicity |", "|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in out["rows"]:
        if r["nascet"] == 0:
            continue
        L.append(f"| {r['nascet']:.2f} | {r['length_ratio']:.2f} | {r['re_mean']:.0f} | {r['rms_pa']:.0f} | "
                 f"{r['Ku']:.2f} | {r['Ku_free']:.2f} | {100 * r['inertial_share']:.0f}% | {100 * r['err_ku0']:.1f}% | "
                 f"{100 * r['err_ku_fit']:.1f}% | {100 * r['err_ku_yt']:.1f}% | {100 * (r['periodicity_rms'] or 0):.2f}% |")
    if "Ku_pooled" in out:
        L += ["", f"Pooled Ku (weighted by inertial share): {out['Ku_pooled']:.2f}; median {out['Ku_median']:.2f}; "
              f"Young & Tsai (1973): {KU_YOUNG_TSAI}.", ""]
    return "\n".join(L)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", choices=["run", "fit"])
    ap.add_argument("--work", default="~/carotwin-work/s4")
    ap.add_argument("--jobs", type=int, default=3)
    args = ap.parse_args()
    work = Path(args.work).expanduser()
    if args.command == "run":
        run(work, args.jobs)
    out = fit(work)
    text = report(out)
    import subprocess                                   # refit so the stored surrogate carries Ku
    subprocess.run([sys.executable, str(ROOT / "scripts" / "s4_fit.py")], check=True, capture_output=True)
    rep = ROOT / "results" / "s4_report.md"
    body = rep.read_text()
    if "## Pulsatile runs" in body:
        body = body[: body.index("\n## Pulsatile runs")]
    rep.write_text(body.rstrip("\n") + "\n" + text + "\n")
    print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

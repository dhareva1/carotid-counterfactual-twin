"""S4: steady RANS (and laminar) stenosis CFD: mesh study (GCI) and the parametric sweep.

Usage:
  python scripts/s4_cfd.py gci   [--work ~/carotwin-work/s4] [--jobs 3]
  python scripts/s4_cfd.py sweep [--work ...] [--jobs 20] [--n-geom 30]
  python scripts/s4_cfd.py topup [--work ...] [--jobs 3] [--dry-run]
  python scripts/s4_cfd.py edges [--work ...] [--jobs 3] [--dry-run]

Work files (OpenFOAM cases) stay outside the repository; the per-case results are collected in
results/s4_cases.json and summarised in results/s4_report.md.

Sweep design. Geometry (NASCET diameter reduction s in [0.30, 0.92]; near-occlusion is left out, length Ls/D in [1, 4]) from a
scrambled Sobol sequence. For each geometry, flow levels chosen so the stenosis pressure loss spans the
clinically possible range: log-spaced between the flows at which the Young-Tsai estimate of the loss
is 100 Pa and 16 kPa (about 120 mmHg, more than a carotid can lose at mean arterial pressure), with
Re_D kept in [2, 1200].

Top-up. The Young-Tsai estimate over-predicts the loss, so for severe geometries the top level stopped
at real losses of 4-9 kPa. `topup` adds flow levels up to the flow at which the geometry's own fitted
loss (Kv, Kt from its sweep runs) reaches DP_MAX, still capped at RE_MAX: two levels log-spaced above the
current top one, when the target is more than 25% above it in Re_D. Top-up runs are appended to
results/s4_cases.json with "topup": true (the pulsatile runs keep their flow from the original levels).

Edges. A space-filling design leaves the edges of the (NASCET, Ls/D) box outside the convex hull of the
training geometries (the hull reaches NASCET 0.30 only at Ls/D 1.4), and S5 samples the whole box. `edges`
adds EDGE_GEOMETRIES on the box boundary with the usual flow levels ("edge": true); run `topup` after it.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
from pathlib import Path

import numpy as np
from scipy.stats import qmc

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

from carotwin import cfd  # noqa: E402

DP_MAX = 16000.0
DP_MIN = 100.0
RE_MIN, RE_MAX = 2.0, 1200.0
N_FLOWS = 5


def young_tsai_dp(c: cfd.StenosisCase, q: float) -> float:
    """Seeley & Young (1976) steady loss, used only to place the flow levels."""
    a0 = math.pi * c.r0 ** 2
    a1 = math.pi * c.rt ** 2
    la = 0.83 * c.ls + 1.64 * 2 * c.rt
    kv = 32 * (la / c.diameter) * (a0 / a1) ** 2
    return kv * c.viscosity * q / (a0 * c.diameter) + 1.52 * c.density / (2 * a0 ** 2) * (a0 / a1 - 1) ** 2 * q * q


def re_at_loss(c: cfd.StenosisCase, dp: float, lo: float = 1.0, hi: float = 5000.0) -> float:
    """Re_D at which the Young-Tsai loss equals dp (bisection in log Re)."""
    for _ in range(80):
        mid = math.sqrt(lo * hi)
        g = replace(c, re_d=mid)
        if young_tsai_dp(g, g.flow) > dp:
            hi = mid
        else:
            lo = mid
    return lo


def flow_levels(c: cfd.StenosisCase, n: int = N_FLOWS) -> list[float]:
    """Re_D levels, log-spaced between the flows at which the Young-Tsai loss is DP_MIN and DP_MAX,
    kept inside [RE_MIN, RE_MAX] (RE_MAX = 1200: about 16 mL/s in a 5.2 mm ICA, above peak systole)."""
    lo = min(max(re_at_loss(c, DP_MIN), RE_MIN), RE_MAX / 4)
    hi = min(max(re_at_loss(c, DP_MAX), lo * 4), RE_MAX)
    return [float(x) for x in np.geomspace(lo, hi, n)]


def run_one(foam, work: Path, c: cfd.StenosisCase, restart_from: Path | None = None, n_iter: int = 6000) -> dict:
    case = work / c.tag()
    if (case / "result.json").exists():
        return json.loads((case / "result.json").read_text())
    t = time.time()
    try:
        r = cfd.run_case(foam, case, c, n_iter)
    except Exception as e:  # keep the sweep going; the failure is recorded
        r = {"tag": c.tag(), "case": c.__dict__, "error": str(e)[-2000:]}
        (case / "result.json").write_text(json.dumps(r, indent=1))
    r["seconds"] = time.time() - t
    return r


def gci(values: list[float], r: float = 1.5) -> dict:
    """Celik et al. (2008, J Fluids Eng 130:078001) GCI for fine, medium, coarse values (in that order)."""
    f1, f2, f3 = values
    e21, e32 = f2 - f1, f3 - f2
    if e21 == 0 or e32 == 0 or e32 / e21 <= 0:
        return {"p": float("nan"), "gci_fine": float("nan"), "f_ext": float("nan"), "oscillatory": True}
    s = math.copysign(1, e32 / e21)
    p = 2.0
    for _ in range(100):
        q = math.log((r ** p - s) / (r ** p - s))
        p_new = abs(math.log(abs(e32 / e21)) + q) / math.log(r)
        if abs(p_new - p) < 1e-10:
            break
        p = p_new
    f_ext = (r ** p * f1 - f2) / (r ** p - 1)
    ea21 = abs((f1 - f2) / f1)
    return {"p": p, "f_ext": f_ext, "ea21": ea21, "gci_fine": 1.25 * ea21 / (r ** p - 1), "oscillatory": False}


def cmd_gci(args) -> None:
    work = Path(args.work).expanduser() / "gci"
    work.mkdir(parents=True, exist_ok=True)
    foam = cfd.DockerFoam(Path(args.work).expanduser()).start()
    bases = [cfd.StenosisCase(nascet=0.7, length_ratio=2.0, re_d=400.0),
             cfd.StenosisCase(nascet=0.5, length_ratio=2.0, re_d=400.0, model="laminar"),
             cfd.StenosisCase(nascet=0.85, length_ratio=1.5, re_d=200.0)]
    cases = [replace(b, refine=f) for b in bases for f in (1.0, 1.5, 2.25)]
    with ThreadPoolExecutor(args.jobs) as ex:
        res = list(ex.map(lambda c: run_one(foam, work, c, n_iter=20000), cases))
    out = []
    for i, b in enumerate(bases):
        rr = res[3 * i:3 * i + 3]
        row = {"base": b.tag(), "runs": rr}
        for key in ("dp_excess", "u_max"):
            if all(key in x for x in rr):
                row[key] = gci([rr[2][key], rr[1][key], rr[0][key]])
        out.append(row)
    (ROOT / "results" / "s4_gci.json").write_text(json.dumps(out, indent=1, default=float))
    for row in out:
        print(row["base"], {k: row[k] for k in ("dp_excess", "u_max") if k in row})


def cmd_sweep(args) -> None:
    work = Path(args.work).expanduser() / "sweep"
    work.mkdir(parents=True, exist_ok=True)
    foam = cfd.DockerFoam(Path(args.work).expanduser()).start()
    u = qmc.Sobol(2, scramble=True, seed=20261214).random(args.n_geom)
    geoms = [cfd.StenosisCase(nascet=0.30 + 0.62 * a, length_ratio=1.0 + 3.0 * b) for a, b in u]

    def chain(g):
        out = []
        for re_d in flow_levels(g):
            out.append(run_one(foam, work, replace(g, re_d=float(round(re_d, 1)))))
        return out

    t = time.time()
    with ThreadPoolExecutor(args.jobs) as ex:
        res = [r for rr in ex.map(chain, geoms) for r in rr]
    (ROOT / "results" / "s4_cases.json").write_text(json.dumps(res, indent=1, default=float))
    ok = sum(1 for r in res if r.get("converged"))
    print(f"{len(res)} runs, {ok} converged, {time.time() - t:.0f} s")


EDGE_GEOMETRIES = [(0.30, 1.0), (0.30, 2.5), (0.30, 4.0), (0.92, 1.0), (0.92, 2.5), (0.92, 4.0),
                   (0.60, 1.0), (0.60, 4.0)]
TOPUP_MIN_GAIN = 1.25
TOPUP_LEVELS = 2


def topup_plan(runs: list[dict]) -> list[cfd.StenosisCase]:
    """New flow levels for geometries whose fitted loss stays below DP_MAX inside RE_MAX."""
    from scipy.optimize import brentq
    from s4_fit import basis, fit_geometries
    new = []
    done = {r["tag"] for r in runs}
    for g in fit_geometries([r for r in runs if "dp_excess" in r]):
        c = g["case"]
        k = np.array([g["Kv"], g["Kt"]])
        re_of_q = 4 * c["density"] / (math.pi * c["viscosity"] * c["diameter"])
        re_top = max(g["q"]) * re_of_q
        if max(g["dp"]) >= 0.8 * DP_MAX or re_top >= RE_MAX * 0.999:
            continue
        loss = lambda q: float((basis(c, np.array([q])) @ k)[0]) - DP_MAX   # noqa: E731
        q_hi = RE_MAX / re_of_q
        re_target = RE_MAX if loss(q_hi) < 0 else brentq(loss, max(g["q"]), q_hi) * re_of_q
        if re_target < TOPUP_MIN_GAIN * re_top:
            continue
        base = cfd.StenosisCase(**c)
        for re_d in np.geomspace(re_top, re_target, TOPUP_LEVELS + 1)[1:]:
            cc = replace(base, re_d=float(round(re_d, 1)))
            if cc.tag() not in done:
                new.append(cc)
    return new


def cmd_topup(args) -> None:
    path = ROOT / "results" / "s4_cases.json"
    runs = json.loads(path.read_text())
    plan = topup_plan(runs)
    for c in plan:
        print(f"{c.tag()}  Re_D {c.re_d}")
    print(f"{len(plan)} top-up runs")
    if args.dry_run or not plan:
        return
    work = Path(args.work).expanduser() / "sweep"
    foam = cfd.DockerFoam(Path(args.work).expanduser()).start()
    t = time.time()
    with ThreadPoolExecutor(args.jobs) as ex:
        res = list(ex.map(lambda c: run_one(foam, work, c), plan))
    for r in res:
        r["topup"] = True
    tags = {r["tag"] for r in res}
    runs = [r for r in json.loads(path.read_text()) if r["tag"] not in tags] + res
    path.write_text(json.dumps(runs, indent=1, default=float))
    ok = sum(1 for r in res if r.get("converged"))
    print(f"{len(res)} top-up runs, {ok} converged, {time.time() - t:.0f} s")


def cmd_edges(args) -> None:
    path = ROOT / "results" / "s4_cases.json"
    plan = [replace(cfd.StenosisCase(nascet=s, length_ratio=lr), re_d=float(round(re, 1)))
            for s, lr in EDGE_GEOMETRIES for re in flow_levels(cfd.StenosisCase(nascet=s, length_ratio=lr))]
    for c in plan:
        print(f"{c.tag()}  Re_D {c.re_d}")
    print(f"{len(plan)} edge runs")
    if args.dry_run:
        return
    work = Path(args.work).expanduser() / "sweep"
    foam = cfd.DockerFoam(Path(args.work).expanduser()).start()
    t = time.time()
    with ThreadPoolExecutor(args.jobs) as ex:
        res = list(ex.map(lambda c: run_one(foam, work, c), plan))
    for r in res:
        r["edge"] = True
    tags = {r["tag"] for r in res}
    runs = [r for r in json.loads(path.read_text()) if r["tag"] not in tags] + res
    path.write_text(json.dumps(runs, indent=1, default=float))
    print(f"{len(res)} edge runs, {sum(1 for r in res if r.get('converged'))} converged, {time.time() - t:.0f} s")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", choices=["gci", "sweep", "topup", "edges"])
    ap.add_argument("--work", default="~/carotwin-work/s4")
    ap.add_argument("--jobs", type=int, default=3)
    ap.add_argument("--n-geom", type=int, default=32)
    ap.add_argument("--dry-run", action="store_true", help="topup: list the planned runs only")
    args = ap.parse_args()
    {"gci": cmd_gci, "sweep": cmd_sweep, "topup": cmd_topup, "edges": cmd_edges}[args.command](args)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

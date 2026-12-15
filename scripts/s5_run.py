"""S5: counterfactual Monte Carlo (E3, E4), deterministic baseline B4 and global sensitivity (E5).

Usage:
  python scripts/s5_run.py mc      [--patients 694] [--samples 200] [--seed 20261215] [--procs 20] [--tag full]
  python scripts/s5_run.py nominal [--patients 694] [--procs 20]          # B4: one imputation, nominal theta
  python scripts/s5_run.py mc --variant B1 [--limit 50]                    # ablations B1-B3 (carotwin.uq)

Ablations use the same seed and design as the full run and evaluate its first --limit draws (default: config
"ablations"), so draw k has the same MICE set, U and theta as draw k of the full run (paired, E3).
  python scripts/s5_run.py sobol   [--n 128] [--procs 20]
  python scripts/s5_run.py report

Draw arrays go to runs/s5/ (patient-level, not committed); aggregates to results/s5_report.md and
results/s5_summary.json. Settings and factor priors: configs/s5_uq.json; method: carotwin.uq.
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

from carotwin import uq  # noqa: E402

RUNS = ROOT / "runs" / "s5"


def conditions(cfg: dict) -> list[str]:
    return [k for k in cfg["interventions"] if not k.startswith("_")]


def patient_list(n: int, n_total: int, seed: int) -> list[int]:
    if n >= n_total:
        return list(range(n_total))
    return sorted(int(i) for i in np.random.default_rng(seed).choice(n_total, n, replace=False))


def cmd_mc(args, nominal: bool = False) -> None:
    cfg = uq.load_config()
    n_total = len(json.loads((ROOT / "data" / "s1" / "cohort.json").read_text())["records"])
    pats = patient_list(args.patients, n_total, 1)
    conds, hz = conditions(cfg), cfg["horizons"]
    m = 1 if nominal else args.samples
    variant = "full" if nominal else args.variant
    limit = None if variant == "full" else (args.limit or cfg["ablations"]["draws"])
    name = variant if variant != "full" else args.tag
    tag = "nominal" if nominal else f"{name}_seed{args.seed}"
    m_out = m if limit is None else min(limit, m)
    RUNS.mkdir(parents=True, exist_ok=True)
    t = time.time()
    Y = np.full((len(pats), m_out, 1 + len(conds) * len(hz), len(cfg["outputs"])), np.nan, np.float32)
    errs = 0
    TH = np.full((len(pats), m_out, len(uq.factor_names(cfg))), np.nan, np.float32)
    pos = {p: k for k, p in enumerate(pats)}
    with mp.get_context("spawn").Pool(args.procs, initializer=uq._init_worker) as pool:
        jobs = [(i, m, args.seed, conds, hz, nominal, variant, limit) for i in pats]
        for n_done, (i, out, ne, th) in enumerate(pool.imap_unordered(uq.mc_patient, jobs), 1):
            Y[pos[i]] = out
            TH[pos[i]] = th
            errs += ne
            if n_done % 10 == 0 or n_done == len(pats):
                print(f"{n_done}/{len(pats)} patients, {time.time() - t:.0f} s, {errs} failed runs", flush=True)
    np.savez_compressed(RUNS / f"mc_{tag}.npz", Y=Y, theta_unit=TH, factors=np.array(uq.factor_names(cfg)),
                        patients=np.array(pats), labels=np.array(uq.row_labels(conds, hz)),
                        outputs=np.array(cfg["outputs"]), seed=args.seed, failed=errs, seconds=time.time() - t,
                        variant=variant, design_samples=m)
    print(f"saved runs/s5/mc_{tag}.npz")


def cmd_sobol(args) -> None:
    from scipy.stats import sobol_indices, uniform
    cfg = uq.load_config()
    ctx = uq.Context.load(cfg)
    pats, U = uq.sobol_patients(ctx)
    names = uq.factor_names(cfg)
    d = len(names)
    pool = mp.get_context("spawn").Pool(args.procs, initializer=uq._init_worker)
    calls = {"n": 0}
    t = time.time()
    out_names: list[str] = []

    def func(x: np.ndarray) -> np.ndarray:            # x: (d, n) points in the unit cube
        n = x.shape[1]
        Y = np.full((n, len(pats), 1 + len(cfg["sobol"]["conditions"]), len(cfg["outputs"])), np.nan)
        pos = {p: k for k, p in enumerate(pats)}
        jobs = [(j, x[:, j].tolist(), i, U[i]) for j in range(n) for i in pats]
        for j, i, y in pool.imap_unordered(uq.sobol_task, jobs, chunksize=4):
            Y[j, pos[i]] = y
        res = []
        for j in range(n):
            v, nm = uq.sobol_outputs(cfg, Y[j])
            res.append(v)
            out_names[:] = nm
        calls["n"] += n
        print(f"{calls['n']} theta points, {time.time() - t:.0f} s", flush=True)
        return np.array(res).T

    rng = np.random.default_rng(cfg["sobol"]["seed"])
    r = sobol_indices(func=func, n=args.n, dists=[uniform(0, 1)] * d, rng=rng)
    boot = r.bootstrap(confidence_level=0.9, n_resamples=999)
    pool.close()
    out = {"factors": names, "outputs": out_names, "n": args.n, "patients": len(pats),
           "evaluations": calls["n"] * len(pats), "seconds": time.time() - t,
           "first_order": r.first_order.tolist(), "total_order": r.total_order.tolist(),
           "first_order_ci": [boot.first_order.confidence_interval.low.tolist(), boot.first_order.confidence_interval.high.tolist()],
           "total_order_ci": [boot.total_order.confidence_interval.low.tolist(), boot.total_order.confidence_interval.high.tolist()]}
    RUNS.mkdir(parents=True, exist_ok=True)
    (RUNS / f"sobol_n{args.n}.json").write_text(json.dumps(out, indent=1))
    print(f"saved runs/s5/sobol_n{args.n}.json")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", choices=["mc", "nominal", "sobol", "report"])
    ap.add_argument("--patients", type=int, default=694)
    ap.add_argument("--samples", type=int, default=None)
    ap.add_argument("--seed", type=int, default=None)
    ap.add_argument("--procs", type=int, default=20)
    ap.add_argument("--tag", default="full")
    ap.add_argument("--variant", choices=list(uq.VARIANTS), default="full")
    ap.add_argument("--limit", type=int, default=None, help="ablations: evaluate the first LIMIT draws")
    ap.add_argument("--n", type=int, default=None)
    args = ap.parse_args()
    cfg = uq.load_config()
    args.samples = args.samples or cfg["mc"]["samples"]
    args.seed = args.seed if args.seed is not None else cfg["mc"]["seed"]
    args.n = args.n or cfg["sobol"]["n"]
    if args.command == "mc":
        cmd_mc(args)
    elif args.command == "nominal":
        cmd_mc(args, nominal=True)
    elif args.command == "sobol":
        cmd_sobol(args)
    else:
        sys.path.insert(0, str(ROOT / "scripts"))
        from s5_report import main as report
        report(["--tag", args.tag])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

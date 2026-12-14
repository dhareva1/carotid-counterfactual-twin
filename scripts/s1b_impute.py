"""S1b: MICE (m = 20, PMM) over data/s1/cohort.json.

Usage:
  python scripts/s1b_impute.py [--cohort data/s1/cohort.json] [--m 20] [--seed 20261214]

Writes
  data/s1/imputed.json          imputed values only: patient -> variable -> m draws
  results/s1b_diagnostics.md    observed vs imputed per variable (aggregate, no patient rows)
  results/s1b_diagnostics.json  the same numbers, machine readable

Use carotwin.clinical.complete_record(record, imputed[pid], i) to get completed set i.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from carotwin import clinical, mice  # noqa: E402


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cohort", default="data/s1/cohort.json")
    ap.add_argument("--out", default="data/s1/imputed.json")
    ap.add_argument("--results", default=str(ROOT / "results"))
    ap.add_argument("--m", type=int, default=20)
    ap.add_argument("--iter", type=int, default=10)
    ap.add_argument("--k", type=int, default=5)
    ap.add_argument("--seed", type=int, default=20261214)
    args = ap.parse_args()

    cohort = json.loads(Path(args.cohort).read_text())
    records = cohort["records"]
    names = clinical.IMPUTE_VARS
    data = np.array([[np.nan if r["values"].get(v) is None else r["values"][v] for v in names]
                     for r in records], dtype=float)

    completed = mice.impute(data, m=args.m, n_iter=args.iter, k=args.k, seed=args.seed)

    miss = np.isnan(data)
    imputed = {}
    for i, r in enumerate(records):
        cells = {names[j]: [float(c[i, j]) for c in completed] for j in np.flatnonzero(miss[i])}
        if cells:
            imputed[r["patient_id"]] = cells
    settings = {"m": args.m, "n_iter": args.iter, "k": args.k, "seed": args.seed,
                "method": "MICE, Bayesian linear regression + predictive mean matching",
                "variables": names}
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps({"settings": settings, "imputed": imputed}, indent=1))

    diag = mice.diagnostics(data, completed, names)
    res = Path(args.results)
    res.mkdir(parents=True, exist_ok=True)
    (res / "s1b_diagnostics.json").write_text(json.dumps(
        {"settings": settings, "n_patients": len(records), "n_imputed_patients": len(imputed),
         "variables": diag}, indent=1))
    lines = [
        "# S1b imputation diagnostics", "",
        f"MICE with predictive mean matching, m = {args.m}, {args.iter} iterations, k = {args.k} donors, "
        f"seed {args.seed}. {len(records)} patients, {len(imputed)} with at least one imputed value. "
        "SMD = (imputed mean − observed mean) / observed SD, pooled over imputations; "
        "under MAR a non-zero SMD is allowed, |SMD| > 0.25 is flagged for a look.", "",
        "| Variable | Missing | Observed mean (SD) | Imputed mean (SD) | Between-imputation SD of mean | SMD | Flag |",
        "|---|---|---|---|---|---|---|",
    ]
    for d in diag:
        flag = "look" if abs(d["smd"]) > 0.25 else ""
        lines.append(f"| {d['variable']} | {d['n_missing']} | {d['obs_mean']:.3g} ({d['obs_sd']:.3g}) | "
                     f"{d['imp_mean']:.3g} ({d['imp_sd']:.3g}) | {d['between_imp_sd_of_mean']:.3g} | "
                     f"{d['smd']:+.2f} | {flag} |")
    patterns = {}
    for row in miss:
        key = ", ".join(names[j] for j in np.flatnonzero(row))
        if key:
            patterns[key] = patterns.get(key, 0) + 1
    lines += ["", "## Missingness patterns (imputation variables only)", "",
              "| Patients | Missing variables |", "|---|---|"]
    lines += [f"| {n} | {k} |" for k, n in sorted(patterns.items(), key=lambda kv: -kv[1])]
    lines += ["", "The SMD of a variable missing in 2–4 patients rests on those few patients and is "
              "mostly noise. Two patients lack nearly all clinical variables (only cIMT, CVD symptoms and, for one, pack-years "
              "observed), so their imputations are close to draws from the cohort "
              "distribution. That uncertainty is kept on purpose and carried into S5; a sensitivity "
              "analysis without these two patients is planned."]
    (res / "s1b_diagnostics.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

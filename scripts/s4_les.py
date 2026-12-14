"""S4 LES subset: 3D wall-resolved LES (WALE) of a few stenoses as the accuracy reference for the steady
RANS (k-omega SST) sweep, with axisymmetric RANS and laminar runs of the same cases for comparison.

Usage:
  python scripts/s4_les.py [--work ~/carotwin-work/s4] [--procs 16] [--only TAG ...] [--rans-only]

Cases. Steady Poiseuille inflow; the throat is shifted 0.05 D off the axis (Varghese et al. 2007,
J Fluid Mech 582:253) so that the post-stenotic jet can break down as it does in real, never exactly
axisymmetric, vessels. The 50% / Re 500 case has the cosine stenosis shape and 75% area reduction of
the Varghese et al. benchmark, so the jet break-down position can be compared with that study.

Output: results/s4_les.json (LES, RANS and laminar loss per case, and the relative differences).
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from dataclasses import replace
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

from carotwin import cfd  # noqa: E402
from s4_cfd import run_one  # noqa: E402

CASES = [
    cfd.StenosisCase(nascet=0.50, length_ratio=2.0, re_d=500),    # Varghese et al. 2007 geometry
    cfd.StenosisCase(nascet=0.50, length_ratio=2.0, re_d=1000),
    cfd.StenosisCase(nascet=0.70, length_ratio=2.0, re_d=300),
    cfd.StenosisCase(nascet=0.70, length_ratio=2.0, re_d=600),
    cfd.StenosisCase(nascet=0.85, length_ratio=1.5, re_d=150),
]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--work", default="~/carotwin-work/s4")
    ap.add_argument("--procs", type=int, default=16)
    ap.add_argument("--only", nargs="*", default=None, help="case tags (LES geometry) to run")
    ap.add_argument("--rans-only", action="store_true")
    args = ap.parse_args()
    work = Path(args.work).expanduser()
    foam = cfd.DockerFoam(work).start()
    out_path = ROOT / "results" / "s4_les.json"
    rows = json.loads(out_path.read_text()) if out_path.exists() else {}
    for c in CASES:
        if args.only and c.tag() not in args.only:
            continue
        row = rows.get(c.tag(), {})
        for model in ("kOmegaSST", "laminar"):
            r = run_one(foam, work / "les_rans", replace(c, model=model), n_iter=20000)
            row[model] = {k: r.get(k) for k in ("dp_total", "dp_excess", "u_max", "x_u_max", "converged", "error")}
        if not args.rans_only:
            spec = cfd.LesSpec(c, n_procs=args.procs)
            case = work / "les" / c.tag()
            if (case / "result.json").exists():
                r = json.loads((case / "result.json").read_text())
            else:
                t = time.time()
                print(f"LES {c.tag()} ...", flush=True)
                r = cfd.run_les(foam, case, spec)
                print(f"  done in {(time.time() - t) / 3600:.1f} h: dp_excess {r['dp_excess']:.1f} Pa", flush=True)
            row["les"] = {k: r.get(k) for k in ("dp_total", "dp_excess", "u_max", "x_u_max", "k_max", "x_k_max",
                                                "time", "wall_s")}
            ref = row["les"]["dp_excess"]
            for model in ("kOmegaSST", "laminar"):
                v = row[model].get("dp_excess")
                row[model]["rel_diff_vs_les"] = None if v is None or not ref else (v - ref) / ref
        row["case"] = c.__dict__
        rows[c.tag()] = row
        out_path.write_text(json.dumps(rows, indent=1))
        print(c.tag(), json.dumps({m: row[m].get("dp_excess") for m in row if m != "case"}), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

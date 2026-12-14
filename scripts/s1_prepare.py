"""S1: CUBS raw files -> data/s1/cohort.json (values + provenance per patient).

Usage:
  python scripts/s1_prepare.py --raw /path/to/raw_cubs [--out data/s1/cohort.json]

--raw defaults to $CUBS_RAW. Prints a short summary: cohort size and missing values per variable.
Imputation (MICE, m = 20) is the next step and is not done here.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from carotwin import cubs, clinical  # noqa: E402


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--raw", default=os.environ.get("CUBS_RAW"), help="folder with ClinicalDatabase-CUBS.csv")
    ap.add_argument("--out", default="data/s1/cohort.json")
    args = ap.parse_args()
    if not args.raw:
        ap.error("give --raw or set CUBS_RAW")

    records = [clinical.build_record(row, cubs.read_a3_cimt(args.raw, row["patient_id"]))
               for row in cubs.read_clinical(args.raw)]
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps({"source": "CUBS (Meiburger et al. 2021), Cyprus centre",
                               "n": len(records), "records": records}, indent=1))

    missing = Counter(k for r in records for k in r["missing"])
    incomplete = sum(1 for r in records if r["missing"])
    print(f"{len(records)} patients -> {out}")
    print(f"{incomplete} with at least one missing required variable")
    for k, n in missing.most_common():
        print(f"  {k:<14} {n}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

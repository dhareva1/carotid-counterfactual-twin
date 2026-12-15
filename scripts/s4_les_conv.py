"""S4 LES: statistical convergence of the time-averaged pressure loss.

Usage: python scripts/s4_les_conv.py [--work ~/carotwin-work/s4]   -> results/s4_les_conv.json

Each LES keeps its last two written times, t_a = 0.9 t_end and t_end; pMean there is the running mean from
the averaging start t_s (fieldAverage timeStart). With windows W_a = t_a - t_s and W = t_end - t_s, the mean
over the last part alone is p_last = (W pMean(t_end) - W_a pMean(t_a)) / (W - W_a). The loss from the first
part (t_s..t_a) and from the last part (t_a..t_end) are compared with the loss over the whole window:
if the average had not converged (drift or slow modes), the two would differ by more than the RANS-LES
differences that S4 reports.
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

from carotwin import cfd  # noqa: E402
from s4_les import CASES  # noqa: E402


def times(case: Path) -> list[str]:
    ts = [p.name for p in (case / "processor0").iterdir() if p.is_dir() and re.fullmatch(r"[0-9.eE+-]+", p.name)]
    return sorted((t for t in ts if float(t) > 0), key=float)


def ensure_ascii_time(foam: cfd.DockerFoam, case: Path, t: str) -> None:
    if (case / t / "V").exists() and (case / t / "pMean").exists():
        return
    cd = case / "system" / "controlDict"
    foam.run(case, f"reconstructPar -time {t}", log=f"log.reconstructPar.{t}")
    cd.write_text(cd.read_text().replace("writeFormat     binary;", "writeFormat     ascii;"))
    try:
        foam.run(case, f"foamFormatConvert -time {t}", log=f"log.convert.{t}")
        foam.run(case, f"postProcess -time {t} -funcs '(writeCellCentres writeCellVolumes)'", log=f"log.post.{t}")
    finally:
        cd.write_text(cd.read_text().replace("writeFormat     ascii;", "writeFormat     binary;"))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--work", default="~/carotwin-work/s4")
    args = ap.parse_args()
    work = Path(args.work).expanduser()
    foam = cfd.DockerFoam(work).start()
    rows = json.loads((ROOT / "results" / "s4_les.json").read_text())
    out_path = ROOT / "results" / "s4_les_conv.json"
    out = json.loads(out_path.read_text()) if out_path.exists() else {}
    for c in CASES:
        case = work / "les" / c.tag()
        if not (case / "result.json").exists() or c.tag() not in rows:
            continue
        ts = times(case)
        if len(ts) < 2:
            print(c.tag(), "fewer than two stored times; skipped")
            continue
        t_a, t_e = ts[-2], ts[-1]
        for t in (t_a, t_e):
            ensure_ascii_time(foam, case, t)
        cd = (case / "system" / "controlDict").read_text()
        t_s = float(re.search(r"timeStart\s+([0-9.eE+-]+);", cd).group(1))
        W_a, W = float(t_a) - t_s, float(t_e) - t_s
        p_a = cfd._internal_field(case / t_a / "pMean", 1)
        p_e = cfd._internal_field(case / t_e / "pMean", 1)
        p_last = (W * p_e - W_a * p_a) / (W - W_a)
        dp = {}
        for name, t, p in (("whole", t_e, p_e), ("first", t_a, p_a), ("last", t_e, p_last)):
            prof = cfd.les_profile(case, c, t=case / t, p_mean=p)
            dp[name] = cfd.pressure_loss(prof, c)["dp_excess"]
        conv = {"t_start_avg": t_s, "t_split": float(t_a), "t_end": float(t_e),
                "dp_excess_whole": dp["whole"], "dp_excess_first": dp["first"], "dp_excess_last": dp["last"],
                "rel_first_vs_last": (dp["last"] - dp["first"]) / dp["whole"]}
        out[c.tag()] = conv
        print(c.tag(), json.dumps({k: round(v, 4) for k, v in conv.items()}), flush=True)
    out_path.write_text(json.dumps(out, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

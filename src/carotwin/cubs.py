"""S1: read the CUBS cohort (Meiburger et al. 2021, Mendeley doi:10.17632/fpv535fss7.1).

The raw files are not part of this repository. Point the readers at a local copy of the
Mendeley release: the folder that holds ``ClinicalDatabase-CUBS.csv`` and ``SEGMENTATIONS/``.

The clinical CSV uses ``;`` as separator and a decimal comma. The centre name is written only
on the first row of each centre block, so it is carried forward. ``Sex`` appears twice; the
second column is the 0/1 code (1 = male, 0 = female).
"""
from __future__ import annotations

import csv
from pathlib import Path

CLINICAL_CSV = "ClinicalDatabase-CUBS.csv"
A3_DIR = Path("SEGMENTATIONS") / "Manual-A3"

COLUMNS = [
    "centre", "patient_id", "age", "sex_label", "sex", "cvd_symptoms", "packyears", "smoking",
    "hypertension", "diabetes", "bmi", "glucose", "tchol", "hdl", "ldl", "trigl", "creat",
    "apoa1", "apob", "base_cve", "fup_events", "time_to_event",
]
NUMERIC = [c for c in COLUMNS if c not in ("centre", "patient_id", "sex_label")]

CYPRUS = "Nicolaides - Cyprus"


def parse_number(text: str) -> float | None:
    """'0,980' -> 0.98; empty or '.' -> None."""
    text = text.strip()
    if text in ("", "."):
        return None
    return float(text.replace(",", "."))


def read_clinical(raw_dir: str | Path, centre: str | None = CYPRUS) -> list[dict]:
    """Rows of the clinical table as dicts, in file order.

    ``centre=None`` keeps every centre; the default keeps the Cyprus block, the only one whose
    patients have A3 cIMT segmentations linked to the clinical table.
    """
    path = Path(raw_dir) / CLINICAL_CSV
    with open(path, encoding="utf-8-sig", newline="") as fh:
        rows = list(csv.reader(fh, delimiter=";"))
    out, current = [], None
    for row in rows[1:]:
        if not any(cell.strip() for cell in row):
            continue
        rec = dict(zip(COLUMNS, row))
        if rec["centre"].strip():
            current = rec["centre"].strip()
        rec = {"centre": current, "patient_id": rec["patient_id"].strip(),
               **{k: parse_number(rec.get(k, "")) for k in NUMERIC}}
        if centre is None or rec["centre"] == centre:
            out.append(rec)
    return out


def read_a3_cimt(raw_dir: str | Path, patient_id: str) -> dict:
    """Left, right and mean cIMT (mm) from the analyst-A3 manual segmentation files."""
    sides = {}
    for side in "LR":
        f = Path(raw_dir) / A3_DIR / f"{patient_id}_{side}-IMT.txt"
        if f.exists():
            tokens = f.read_text().split()
            if tokens:
                sides[side] = float(tokens[0])
    mean = sum(sides.values()) / len(sides) if sides else None
    return {"cimt_left": sides.get("L"), "cimt_right": sides.get("R"), "cimt_mean": mean}

"""S1: derived clinical variables and provenance labels.

Every variable that leaves S1 carries one of four provenance labels, kept through to the
interface: measured (in the CUBS files), computed (a formula of measured values), imputed
(filled in by MICE in a later step) or assumed (a modelling assumption, e.g. a prior draw).
"""
from __future__ import annotations

MEASURED, COMPUTED, IMPUTED, ASSUMED = "measured", "computed", "imputed", "assumed"

# Variables the SCM (S2) needs from S1. Missing ones are imputed, never silently zeroed.
REQUIRED = ["age", "sex", "bmi", "packyears", "smoking", "hypertension", "diabetes",
            "creat", "apoa1", "apob", "cimt_mean"]


def egfr_ckd_epi_2021(creat_mg_dl: float | None, age: float | None, sex: float | None) -> float | None:
    """Race-free CKD-EPI 2021 creatinine equation (Inker et al., NEJM 2021), mL/min/1.73 m².

    ``sex``: 1 = male, 0 = female. Returns None when an input is missing.
    """
    if creat_mg_dl is None or age is None or sex is None or not creat_mg_dl > 0:
        return None
    female = sex == 0
    kappa, alpha = (0.7, -0.241) if female else (0.9, -0.302)
    r = creat_mg_dl / kappa
    e = 142.0 * min(r, 1.0) ** alpha * max(r, 1.0) ** -1.200 * 0.9938 ** age
    return e * 1.012 if female else e


def apob_apoa1_ratio(apob: float | None, apoa1: float | None) -> float | None:
    if apob is None or apoa1 is None or apoa1 == 0:
        return None
    return apob / apoa1


def build_record(clinical: dict, cimt: dict) -> dict:
    """One S1 patient record: values plus a provenance label per variable."""
    values = {k: v for k, v in clinical.items() if k not in ("centre",)}
    values.update(cimt)
    values["egfr"] = egfr_ckd_epi_2021(values.get("creat"), values.get("age"), values.get("sex"))
    values["apob_apoa1"] = apob_apoa1_ratio(values.get("apob"), values.get("apoa1"))
    provenance = {}
    for k, v in values.items():
        if k == "patient_id":
            continue
        if v is None:
            provenance[k] = None                      # to be imputed in S1b (MICE)
        elif k in ("egfr", "apob_apoa1", "cimt_mean"):
            provenance[k] = COMPUTED
        else:
            provenance[k] = MEASURED
    missing = [k for k in REQUIRED if values.get(k) is None]
    return {"patient_id": values.pop("patient_id"), "values": values,
            "provenance": provenance, "missing": missing}

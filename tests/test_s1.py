import os
from pathlib import Path

import pytest

from carotwin import clinical, cubs

FIXTURE = Path(__file__).parent / "fixtures" / "cubs_mini"


def test_parse_number_decimal_comma():
    assert cubs.parse_number("0,980") == pytest.approx(0.98)
    assert cubs.parse_number(" ") is None
    assert cubs.parse_number(".") is None


def test_read_clinical_carries_centre_forward():
    cyprus = cubs.read_clinical(FIXTURE)
    assert [r["patient_id"] for r in cyprus] == ["clin_0001", "clin_0002"]
    everyone = cubs.read_clinical(FIXTURE, centre=None)
    assert [r["centre"] for r in everyone] == [cubs.CYPRUS, cubs.CYPRUS, "Ghiadoni - Pisa"]
    assert cyprus[0]["bmi"] == pytest.approx(33.0)
    assert cyprus[1]["apob"] is None


def test_read_a3_cimt_mean_of_sides():
    c = cubs.read_a3_cimt(FIXTURE, "clin_0001")
    assert c["cimt_left"] == pytest.approx(0.711)
    assert c["cimt_mean"] == pytest.approx((0.711 + 0.689) / 2)
    assert cubs.read_a3_cimt(FIXTURE, "clin_9999")["cimt_mean"] is None


def test_egfr_ckd_epi_2021_reference_points():
    # At creatinine == kappa both min/max factors are 1.
    assert clinical.egfr_ckd_epi_2021(0.9, 50, 1) == pytest.approx(142 * 0.9938 ** 50)
    assert clinical.egfr_ckd_epi_2021(0.7, 50, 0) == pytest.approx(142 * 0.9938 ** 50 * 1.012)
    # Above kappa the exponent is -1.200 for both sexes.
    assert clinical.egfr_ckd_epi_2021(1.8, 60, 1) == pytest.approx(142 * 2 ** -1.2 * 0.9938 ** 60)
    assert clinical.egfr_ckd_epi_2021(None, 60, 1) is None


def test_build_record_provenance_and_missing():
    row = cubs.read_clinical(FIXTURE)[1]
    rec = clinical.build_record(row, cubs.read_a3_cimt(FIXTURE, row["patient_id"]))
    assert rec["provenance"]["age"] == clinical.MEASURED
    assert rec["provenance"]["egfr"] == clinical.COMPUTED
    assert rec["provenance"]["apob"] is None
    assert "apob" in rec["missing"] and "cimt_mean" in rec["missing"]


RAW = os.environ.get("CUBS_RAW")


@pytest.mark.skipif(not RAW, reason="set CUBS_RAW to the local CUBS release to run")
def test_real_cohort_size():
    rows = cubs.read_clinical(RAW)
    assert len(rows) == 694
    assert rows[0]["patient_id"] == "clin_0001" and rows[-1]["patient_id"] == "clin_0694"


def test_complete_record_fills_and_recomputes():
    row = cubs.read_clinical(FIXTURE)[1]
    rec = clinical.build_record(row, cubs.read_a3_cimt(FIXTURE, row["patient_id"]))
    done = clinical.complete_record(rec, {"apob": [1.2, 0.8], "cimt_mean": [0.7, 0.9]}, 1)
    assert done["values"]["apob"] == 0.8 and done["provenance"]["apob"] == clinical.IMPUTED
    assert done["values"]["apob_apoa1"] == pytest.approx(0.8 / 1.6)
    assert done["provenance"]["apob_apoa1"] == clinical.IMPUTED
    assert done["provenance"]["egfr"] == clinical.COMPUTED      # creat, age, sex were measured
    assert rec["values"]["apob"] is None                         # input record untouched

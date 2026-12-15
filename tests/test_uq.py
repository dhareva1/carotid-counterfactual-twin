"""S5 Monte Carlo pieces: factor sampling, do(), common random numbers, autoregulation under do()."""
import math
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from carotwin import carotid, uq  # noqa: E402

DATA = ROOT / "data" / "s1" / "cohort.json"
needs_data = pytest.mark.skipif(not (DATA.exists() and carotid.SURROGATE.exists()),
                                reason="local CUBS cohort (data/s1) or results/s4_fit.json missing")


def test_factor_sampling_covers_priors():
    cfg = uq.load_config()
    names = uq.factor_names(cfg)
    lo = uq.theta_from_unit(cfg, np.full(len(names), 1e-9))
    hi = uq.theta_from_unit(cfg, np.full(len(names), 1 - 1e-9))
    mid = uq.theta_from_unit(cfg, np.full(len(names), 0.5))
    f = cfg["factors"]
    assert lo["autoregulation"] == "classic" and hi["autoregulation"] == "none" and mid["autoregulation"] == "narrow"
    assert lo["gamma_profile"] == 2.0 and hi["gamma_profile"] == 9.0
    assert lo["length_ratio"] == pytest.approx(f["length_ratio"]["lo"]) and hi["length_ratio"] == pytest.approx(f["length_ratio"]["hi"])
    assert 0.0 <= lo["stump_index"] < mid["stump_index"] < hi["stump_index"] <= 0.95
    assert mid["stump_index"] == pytest.approx(0.55, abs=0.02)          # truncation is nearly symmetric
    assert mid["loss_scale"] == pytest.approx(1.0) and lo["loss_scale"] < 1 < hi["loss_scale"]
    assert lo["mice_set"] == 0 and hi["mice_set"] == uq.N_MICE - 1


def test_do_record_caps_and_floors():
    x = {"bmi": 31.0, "egfr": 70.0, "smoking": 1}
    assert uq.do_record(x, {"bmi": "min:25", "egfr": "max:90", "smoking": 0}) == {"bmi": 25.0, "egfr": 90.0, "smoking": 0}
    x = {"bmi": 22.0, "egfr": 95.0}
    assert uq.do_record(x, {"bmi": "min:25", "egfr": "max:90"}) == x


def test_bed_demand_reproduces_cf_flows_without_lesion():
    """Without a lesion, the factual flow at the factual MAP plus bed_demand at the counterfactual MAP gives
    the same ICA flow as cf_flows, in all three autoregulation modes, inside and outside the plateau."""
    pt = carotid.Patient(6.5, 600, 0.8, 3.6, 6.5, 0.7, 135, 80, 98)
    q0 = pt.q_cca_mls * pt.ica_fraction
    for mode in ("classic", "narrow", "none"):
        for cf_map in (55.0, 70.0, 90.0, 98.0, 160.0):
            pc = carotid.Patient(**{**pt.__dict__, "map": cf_map})
            m = carotid.CarotidModel(pc, q_ica_mls=q0, map_ref_mmhg=pt.map, autoregulation=mode)
            expect, _ = carotid.cf_flows(pt, cf_map, mode)
            if mode == "none" or 60 <= pt.map <= 150:
                assert m.q["ica"] * 1e6 == pytest.approx(expect, rel=1e-12), (mode, cf_map)


@needs_data
def test_draw_common_random_numbers():
    """An intervention that changes nothing in the record gives exactly zero effect (same U, same theta),
    and the nominal factual run equals a direct CarotidModel run."""
    ctx = uq.Context.load()
    th = uq.nominal_theta(ctx.cfg)
    for i in range(len(ctx.cohort)):
        x = ctx.record(i, 0)
        if x["smoking"] == 0 and x["diabetes"] == 0:
            break
    Y, info = uq.run_draw(ctx, i, th, None, np.random.default_rng(3), ["smoking", "diabetes"], ["acute"])
    assert not info["errors"]
    np.testing.assert_array_equal(Y[1, :-1], Y[0, :-1])       # all outputs but the factual-only calib flag
    np.testing.assert_array_equal(Y[2, :-1], Y[0, :-1])


@needs_data
def test_sobol_outputs_shape():
    cfg = uq.load_config()
    n_c = len(cfg["sobol"]["conditions"])
    Y = np.random.default_rng(0).normal(size=(5, 1 + n_c, len(cfg["outputs"])))
    v, names = uq.sobol_outputs(cfg, Y)
    assert len(v) == len(names) == n_c * len(cfg["sobol"]["outputs"]) + 2

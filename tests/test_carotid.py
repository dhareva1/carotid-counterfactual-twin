import math

import numpy as np
import pytest

from carotwin import carotid
from carotwin.oned import Segment

PT = carotid.Patient(d_cca_mm=7.2, E_kpa=850.0, cimt_mm=0.75, mu_mpas=3.8, q_cca_mls=6.48, ica_fraction=0.63,
                     sbp=134.0, dbp=72.5, map=93.0)
SHAPE = (np.linspace(0, 1.0, 101), 1 + 0.6 * np.sin(2 * np.pi * np.linspace(0, 1.0, 101)))


def test_reference_state_is_end_diastolic():
    m = carotid.CarotidModel(PT, shape=SHAPE, dx=4e-3)
    assert m.p_ext == pytest.approx(PT.dbp * carotid.MMHG)
    assert 2 * m.geom["cca"]["r0"] == pytest.approx(PT.d_cca_mm * 1e-3)
    assert m.geom["cca"]["h0"] == pytest.approx(PT.cimt_mm * 1e-3)
    assert m.geom["ica"]["h0"] / m.geom["ica"]["r0"] == pytest.approx(m.geom["cca"]["h0"] / m.geom["cca"]["r0"])


def test_autoregulation_modes():
    cfg = carotid.load_config()
    q_ica = PT.q_cca_mls * PT.ica_fraction
    # inside both plateaus: ICA flow unchanged under autoregulation, ECA pressure-passive
    qi, qe = carotid.cf_flows(PT, 85.0, "classic", cfg)
    assert qi == pytest.approx(q_ica)
    assert qe == pytest.approx((PT.q_cca_mls - q_ica) * 85 / 93)
    assert carotid.cf_flows(PT, 85.0, "narrow", cfg)[0] == pytest.approx(q_ica)
    # below the narrow lower limit: pressure-passive from 80 mmHg
    assert carotid.cf_flows(PT, 70.0, "narrow", cfg)[0] == pytest.approx(q_ica * 70 / 80)
    assert carotid.cf_flows(PT, 70.0, "classic", cfg)[0] == pytest.approx(q_ica)
    assert carotid.cf_flows(PT, 70.0, "none", cfg)[0] == pytest.approx(q_ica * 70 / 93)


def test_model_conserves_flow_and_hits_mean_pressure():
    m = carotid.CarotidModel(PT, shape=SHAPE, dx=4e-3)
    r_tot = (m.p_mean - m.p_out) / m.q_mean
    s = carotid.summary(m.simulate(0.8 / r_tot), m.period)
    assert s["q_ica_mls"] == pytest.approx(PT.q_cca_mls * PT.ica_fraction, rel=5e-3)
    assert s["q_eca_mls"] == pytest.approx(PT.q_cca_mls * (1 - PT.ica_fraction), rel=5e-3)
    assert s["p_mean_mmhg"] == pytest.approx(PT.map, abs=2.0)      # viscous drop and nonlinearity only
    # more compliance, smaller pulse pressure
    s2 = carotid.summary(m.simulate(1.6 / r_tot), m.period)
    assert s2["p_sys_mmhg"] - s2["p_dia_mmhg"] < s["p_sys_mmhg"] - s["p_dia_mmhg"]


def test_counterfactual_keeps_reference_state():
    m = carotid.CarotidModel(PT, shape=SHAPE, dx=4e-3)
    low = carotid.Patient(**{**PT.__dict__, "map": 83.0, "dbp": 65.0})
    mc = carotid.CarotidModel(low, shape=SHAPE, dx=4e-3, geom=m.geom)
    assert mc.geom["cca"]["r0"] == m.geom["cca"]["r0"] and mc.p_ext == m.p_ext
    fresh = carotid.CarotidModel(low, shape=SHAPE, dx=4e-3)
    assert fresh.p_ext < m.p_ext                       # re-anchoring would move the reference state

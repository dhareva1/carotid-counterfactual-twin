import math

import numpy as np
import pytest

from carotwin import carotid
from carotwin.oned import Segment

PT = carotid.Patient(d_cca_mm=7.2, E_kpa=850.0, cimt_mm=0.75, mu_mpas=3.8, q_cca_mls=6.48, ica_fraction=0.63,
                     sbp=134.0, dbp=72.5, map=93.0)
SHAPE = (np.linspace(0, 1.0, 101), 1 + 0.6 * np.sin(2 * np.pi * np.linspace(0, 1.0, 101)))


def test_unstressed_area_reproduces_diameter_at_mean_pressure():
    p = 93 * carotid.MMHG
    A0 = carotid.a0_from_mean_diameter(7.2e-3, p, 850e3, 0.2, 0.0)
    r0 = math.sqrt(A0 / math.pi)
    seg = Segment("s", 0.1, r0, 850e3, 0.2 * r0)
    A = (p / seg.beta + math.sqrt(A0)) ** 2
    assert 2 * math.sqrt(A / math.pi) == pytest.approx(7.2e-3, rel=1e-9)
    assert r0 < 3.6e-3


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


def test_counterfactual_keeps_unstressed_geometry():
    m = carotid.CarotidModel(PT, shape=SHAPE, dx=4e-3)
    low = carotid.Patient(**{**PT.__dict__, "map": 83.0})
    mc = carotid.CarotidModel(low, shape=SHAPE, dx=4e-3, geom=m.geom)
    assert mc.geom["cca"]["r0"] == m.geom["cca"]["r0"]
    fresh = carotid.CarotidModel(low, shape=SHAPE, dx=4e-3)
    assert fresh.geom["cca"]["r0"] > m.geom["cca"]["r0"]     # re-anchoring would inflate A0 at lower pressure

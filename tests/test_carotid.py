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


# ------------------------------------------------------------------------------------------- stenosis (S4)



from carotwin.carotid import MMHG, SURROGATE, CarotidModel, Patient, Stenosis, summary  # noqa: E402
from carotwin.stenosis import StenosisSurrogate  # noqa: E402

needs_surrogate = pytest.mark.skipif(not SURROGATE.exists(), reason="results/s4_fit.json not built")
_PT = Patient(d_cca_mm=6.5, E_kpa=600, cimt_mm=0.8, mu_mpas=3.6, q_cca_mls=6.5, ica_fraction=0.7,
              sbp=135, dbp=80, map=98)


@needs_surrogate
def test_stenosis_pressure_drop_and_mass():
    m = CarotidModel(_PT, stenosis=Stenosis(0.6, 2.0), stump_index=0.0)
    _, sim = m.calibrate()
    r = summary(sim, m.period)
    pre, post = sim["sten_pre"], sim["sten_post"]
    assert np.max(np.abs(pre["q"] - post["q"])) < 1e-9 * np.max(pre["q"])          # mass across the lesion
    assert r["stenosis_dp_mean_mmhg"] > 0 and r["stenosis_dp_peak_mmhg"] > r["stenosis_dp_mean_mmhg"]
    # the 1D drop follows the surrogate (quasi-steady, Ku = 0 unless fitted)
    av, at, au = m.stenosis_loss_coefficients()
    q = pre["q"]
    dq = np.gradient(q, pre["t"])
    model = av * q + at * q * np.abs(q) + au * dq
    dp = pre["p"] - post["p"]
    assert np.sqrt(np.mean((dp - model) ** 2)) < 0.01 * np.sqrt(np.mean(dp ** 2))
    assert abs(r["q_ica_mls"] - 4.55) / 4.55 < 0.03                                 # flow kept (autoregulated)


@needs_surrogate
def test_autoregulation_limits_flow_through_severe_stenosis():
    """Without collateral (stump_index 0)."""
    q = {}
    for mode in ("classic", "none"):
        for s in (0.5, 0.85):
            m = CarotidModel(_PT, stenosis=Stenosis(s, 2.0), autoregulation=mode, stump_index=0.0)
            q[mode, s] = m.q["ica"]
    q0 = _PT.q_cca_mls * _PT.ica_fraction * 1e-6
    assert q["classic", 0.5] == pytest.approx(q0)            # distal pressure above the lower limit
    assert q["none", 0.5] < q0                               # pressure-passive bed loses some flow
    assert q["classic", 0.85] < 0.5 * q0 and q["none", 0.85] < 0.5 * q0
    # below the limit the flow solves q R_min = MAP - dP(q) - p_out
    m = CarotidModel(_PT, stenosis=Stenosis(0.85, 2.0), stump_index=0.0)
    lo = m.cfg["autoregulation"]["classic"]["lo"] * MMHG
    r_min = (lo - m.p_out) / q0
    assert m.q["ica"] * r_min == pytest.approx(m.p_mean - m.p_out - m.stenosis_mean_loss(), rel=1e-8)


def test_no_stenosis_unchanged():
    m = CarotidModel(_PT, stenosis=Stenosis(0.0))
    assert m.stenosis is None and m.q["ica"] == pytest.approx(_PT.q_cca_mls * _PT.ica_fraction * 1e-6)


# ------------------------------------------------------------------------------- collateral (circle of Willis)
@needs_surrogate
def test_collateral_reproduces_stump_pressure():
    """R_c is defined so that, with the ICA occluded, the bed fed only by the collateral sits at SI MAP.
    A loss scaled up 1e5 times stands in for the occlusion."""
    sur = StenosisSurrogate.load(SURROGATE)
    big = StenosisSurrogate(sur.nascet, sur.length_ratio, np.asarray(sur.kv) * 1e5, np.asarray(sur.kt) * 1e5, sur.ku, sur.u_ratio)
    for mode in ("classic", "narrow", "none"):
        m = CarotidModel(_PT, stenosis=Stenosis(0.7, 2.0), surrogate=big, autoregulation=mode, stump_index=0.55)
        p_d = m.p_mean - m.stenosis_mean_loss()
        assert m.q["ica"] < 0.01 * m.q_ica_free
        assert p_d == pytest.approx(0.55 * m.p_mean, rel=0.01)
        assert m.q["ica"] + m.q_collateral == pytest.approx(m.bed_demand(p_d), rel=1e-6)


@needs_surrogate
def test_collateral_shares_load_and_zero_index_is_no_collateral():
    for s in (0.5, 0.7, 0.85):
        a = CarotidModel(_PT, stenosis=Stenosis(s, 2.0), stump_index=0.0)
        b = CarotidModel(_PT, stenosis=Stenosis(s, 2.0), stump_index=0.55)
        assert a.q_collateral == 0.0 and b.q_collateral > 0
        assert b.q["ica"] < a.q["ica"]                                   # collateral unloads the ICA
        assert b.stenosis_mean_loss() < a.stenosis_mean_loss()           # so the distal pressure is higher
        assert b.q["ica"] + b.q_collateral >= a.q["ica"] * (1 - 1e-9)   # and the bed gets at least as much
    m = CarotidModel(_PT)                                                # no lesion: nothing changes
    assert m.q_collateral == 0.0 and m.q["ica"] == pytest.approx(_PT.q_cca_mls * _PT.ica_fraction * 1e-6)


@needs_surrogate
def test_collateral_in_1d_run():
    m = CarotidModel(_PT, stenosis=Stenosis(0.75, 2.0), stump_index=0.55)
    _, sim = m.calibrate()
    r = summary(sim, m.period)
    assert r["q_ica_mls"] == pytest.approx(m.q["ica"] * 1e6, rel=0.03)
    p_d = m.p_mean - m.stenosis_mean_loss()
    assert r["q_collateral_mls"] == pytest.approx(m.collateral_flow(p_d) * 1e6, rel=0.1)

import math

import numpy as np
import pytest

from carotwin import scm


@pytest.fixture
def P():
    p = scm.load_params(fit="/nonexistent")
    p["cimt"].update({"coef": {"intercept": math.log(0.7), "age10": 0.08, "male": 0.03, "ht": 0.05,
                               "dm": 0.04, "smoking": 0.03, "apo": 0.05, "egfr10": -0.01},
                      "sigma": 0.2})
    p["plaque"].update({"a0": 0.0, "a_age": 0.6, "a_male": 0.2, "kappa": 0.3})
    return p


X = {"age": 65, "sex": 1, "bmi": 29, "smoking": 1, "packyears": 30, "hypertension": 1,
     "diabetes": 0, "egfr": 75, "apob_apoa1": 0.9}


def test_eta_rel_reference_point():
    assert scm.eta_rel_large_tube(0.45) == pytest.approx(3.2)
    assert scm.eta_rel_large_tube(0.0) == pytest.approx(1.0)
    assert scm.eta_rel_large_tube(0.50) > scm.eta_rel_large_tube(0.40)


def test_abduction_reproduces_observed_cimt(P):
    U = scm.abduct(P, X, 0.95, 5, np.random.default_rng(0))
    for u in U:
        assert scm.mediators(P, X, u)["cimt"] == pytest.approx(0.95)
    assert len({round(u["hct"], 12) for u in U}) == 5     # unobserved noises keep their prior


def test_null_intervention_is_consistent(P):
    u = scm.abduct(P, X, 0.95, 1, np.random.default_rng(1))[0]
    for horizon in ("acute", "long"):
        f, cf = scm.counterfactual(P, X, u, {}, horizon)
        assert f == cf


def test_acute_keeps_plaque_long_lets_it_move(P):
    u = scm.abduct(P, X, 0.95, 1, np.random.default_rng(2))[0]
    f, acute = scm.counterfactual(P, X, u, {"smoking": 0, "hypertension": 0}, "acute")
    _, long = scm.counterfactual(P, X, u, {"smoking": 0, "hypertension": 0}, "long")
    assert acute["cimt"] == f["cimt"] and acute["stenosis_pct"] == f["stenosis_pct"]
    assert long["cimt"] < f["cimt"]                       # smoking and ht coefficients are positive
    assert acute["sbp"] < f["sbp"] and acute["E_kpa"] < f["E_kpa"]


def test_band_prevalence_monotone_in_age(P):
    assert scm.band_prevalence(P, 40, 50, 0.5) < scm.band_prevalence(P, 70, 80, 0.5)
    assert scm.band_prevalence(P, 70, 80, 1.0) > scm.band_prevalence(P, 70, 80, 0.0)


def test_diameter_follows_yin_endpoints(P):
    assert scm.d_cca_mean_sd(P, 45, 1)[0] == pytest.approx(6.65 + 0.175)
    assert scm.d_cca_mean_sd(P, 90, 0) == pytest.approx((7.99 - 0.175, 1.04))


def test_bp_lower_without_hypertension_at_every_percentile(P):
    pz = P["bp_quantile_p"]["value"]
    # linear tails cross near z = -3.4 (SBP about 73 mmHg), so the check stops at |z| = 3.3
    for z in np.linspace(-3.3, 3.3, 67):
        assert (scm.quantile_from_z(pz, P["sbp_hypertensive"]["quantiles"], z)
                > scm.quantile_from_z(pz, P["sbp_normotensive"]["quantiles"], z))
    # the published percentiles are reproduced at the knots
    assert abs(scm.quantile_from_z(pz, P["sbp_normotensive"]["quantiles"], 0.0) - 119.5) < 1e-9

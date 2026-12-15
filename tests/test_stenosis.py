import json
from pathlib import Path

import numpy as np
import pytest

from carotwin.stenosis import StenosisSurrogate

FIT = Path(__file__).resolve().parents[1] / "results" / "s4_fit.json"


def _toy():
    rng = np.random.default_rng(0)
    s = rng.uniform(0.3, 0.9, 25)
    lr = rng.uniform(1, 4, 25)
    kv = (1 - s) ** -4 * (3 * lr + 15 * (1 - s))
    kt = 0.8 + 0.07 * np.log((1 - s) ** -2) + 0.07 * lr
    return StenosisSurrogate(s, lr, kv, kt), s, lr, kv, kt


def test_reproduces_training_points_and_round_trip():
    sur, s, lr, kv, kt = _toy()
    kv2, kt2 = sur.coefficients(s, lr)
    assert np.allclose(kv2, kv, rtol=1e-3) and np.allclose(kt2, kt, rtol=1e-3)
    again = StenosisSurrogate.from_dict(json.loads(json.dumps(sur.to_dict())))
    assert np.allclose(again.coefficients(0.6, 2.0), sur.coefficients(0.6, 2.0))


def test_linear_structure_is_exact():
    """Kv/r^2 and Kt linear in the features are reproduced exactly between nodes (degree-1 polynomial)."""
    sur, *_ = _toy()
    s, lr = 0.55, 2.7
    kv, kt = sur.coefficients(s, lr)
    assert kv[0] == pytest.approx((1 - s) ** -4 * (3 * lr + 15 * (1 - s)), rel=0.02)
    assert kt[0] == pytest.approx(0.8 + 0.07 * np.log((1 - s) ** -2) + 0.07 * lr, rel=1e-3)


def test_pressure_loss_terms():
    sur, *_ = _toy()
    sur.ku = 1.0
    dp0 = sur.pressure_loss(0.0, 0.6, 2.0, 5.2e-3, 3.5e-3, 1060.0)
    assert dp0 == 0.0
    dp_pos = sur.pressure_loss(5e-6, 0.6, 2.0, 5.2e-3, 3.5e-3, 1060.0)
    dp_neg = sur.pressure_loss(-5e-6, 0.6, 2.0, 5.2e-3, 3.5e-3, 1060.0)
    assert dp_pos > 0 and dp_neg == pytest.approx(-dp_pos)          # odd in Q
    assert sur.pressure_loss(0.0, 0.6, 2.0, 5.2e-3, 3.5e-3, 1060.0, dqdt=1e-4) > 0


@pytest.mark.skipif(not FIT.exists(), reason="results/s4_fit.json not built")
def test_fitted_surrogate_loads_and_passes_gate():
    d = json.loads(FIT.read_text())
    sur = StenosisSurrogate.load(FIT)
    assert sur.in_range(0.7, 2.0)[0] and not sur.in_range(0.95, 2.0)[0]
    # in_range is the convex hull, not the bounding box: points of the box outside the hull are rejected
    rng = np.random.default_rng(0)
    s_, l_ = rng.uniform(sur.nascet.min(), sur.nascet.max(), 400), rng.uniform(sur.length_ratio.min(), sur.length_ratio.max(), 400)
    from scipy.spatial import Delaunay
    from carotwin.stenosis import features
    hull = Delaunay(features(sur.nascet, sur.length_ratio)).find_simplex(features(s_, l_)) >= 0
    np.testing.assert_array_equal(sur.in_range(s_, l_), hull)
    assert not sur.in_range(sur.nascet.max() + 0.01, 2.0)[0] and not sur.in_range(0.6, sur.length_ratio.max() + 0.1)[0]
    # every training geometry is inside, at its own highest Re_D and not above it
    for s, lr, re in zip(sur.nascet, sur.length_ratio, sur.re_max):
        assert sur.in_range(s, lr, re)[0] and not sur.in_range(s, lr, 1.01 * re)[0]
        assert sur.max_reynolds(s, lr)[0] == pytest.approx(re, rel=1e-9)
    # the trained Re_D ceiling falls with severity (flow levels were set by a loss window)
    assert sur.max_reynolds(0.85, 2.0)[0] < sur.max_reynolds(0.6, 2.0)[0]
    assert np.isnan(sur.max_reynolds(0.95, 2.0)[0])
    assert d["gate"]["surrogate"]["passed"]

import numpy as np
import pytest

from carotwin import mice


def _synthetic(n=400, frac=0.3, seed=1):
    rng = np.random.default_rng(seed)
    x = rng.normal(50, 10, n)
    b = (rng.random(n) < 0.4).astype(float)
    y = 2.0 * x + 5.0 * b + rng.normal(0, 4, n)
    full = np.column_stack([x, b, y])
    data = full.copy()
    data[rng.random(n) < frac, 2] = np.nan        # MCAR in y
    data[rng.random(n) < 0.1, 1] = np.nan         # and in the binary
    return full, data


def test_observed_cells_unchanged_and_no_nan():
    _, data = _synthetic()
    for c in mice.impute(data, m=3, n_iter=5, seed=0):
        assert not np.isnan(c).any()
        obs = ~np.isnan(data)
        assert np.array_equal(c[obs], data[obs])


def test_pmm_keeps_binary_binary():
    _, data = _synthetic()
    for c in mice.impute(data, m=3, n_iter=5, seed=0):
        assert set(np.unique(c[:, 1])) <= {0.0, 1.0}


def test_recovers_relationship_under_mcar():
    full, data = _synthetic(n=1000)
    miss = np.isnan(data[:, 2])
    imputed = np.mean([c[miss, 2] for c in mice.impute(data, m=5, n_iter=5, seed=0)], axis=0)
    # Imputations follow the true y given x and b, not the marginal mean.
    assert np.corrcoef(imputed, full[miss, 2])[0, 1] > 0.9
    assert abs(imputed.mean() - full[miss, 2].mean()) < 1.5


def test_seed_reproducible_and_imputations_differ():
    _, data = _synthetic()
    a = mice.impute(data, m=2, n_iter=3, seed=7)
    b = mice.impute(data, m=2, n_iter=3, seed=7)
    assert all(np.array_equal(p, q) for p, q in zip(a, b))
    assert not np.array_equal(a[0], a[1])


def test_column_without_observations_is_rejected():
    data = np.array([[1.0, np.nan], [2.0, np.nan]])
    with pytest.raises(ValueError):
        mice.impute(data, m=1)


def test_diagnostics_lists_only_incomplete_variables():
    _, data = _synthetic()
    rows = mice.diagnostics(data, mice.impute(data, m=2, n_iter=3, seed=0), ["x", "b", "y"])
    assert [r["variable"] for r in rows] == ["b", "y"]
    assert all(abs(r["smd"]) < 0.5 for r in rows)

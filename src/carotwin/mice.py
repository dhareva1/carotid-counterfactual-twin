"""S1b: multiple imputation by chained equations (MICE) with predictive mean matching.

Follows the standard algorithm (van Buuren & Groothuis-Oudshoorn, J. Stat. Softw. 2011;
van Buuren, Flexible Imputation of Missing Data, 2nd ed., 2018, Alg. 3.1 and 3.3):

* each incomplete variable is regressed on all others (linear model with an intercept);
* the regression coefficients are drawn from their posterior (Bayesian linear regression),
  so each imputation reflects parameter uncertainty;
* predictive mean matching (PMM): for each missing cell the k observed cases with the
  closest predicted value are donors, and one donor's observed value is copied.

PMM only ever imputes values that were observed, so binary variables stay 0/1 and bounded
variables stay in range without extra rules.
"""
from __future__ import annotations

import numpy as np


def _draw_coefficients(X: np.ndarray, y: np.ndarray, rng: np.random.Generator,
                       ridge: float = 1e-5) -> tuple[np.ndarray, np.ndarray]:
    """Least-squares fit and one posterior draw of the coefficients."""
    n, q = X.shape
    xtx = X.T @ X
    xtx += ridge * np.diag(np.diag(xtx)) + ridge * np.eye(q)
    xtx_inv = np.linalg.inv(xtx)
    beta_hat = xtx_inv @ X.T @ y
    resid = y - X @ beta_hat
    df = max(n - q, 1)
    sigma = np.sqrt(resid @ resid / rng.chisquare(df))
    chol = np.linalg.cholesky((xtx_inv + xtx_inv.T) / 2)
    beta_star = beta_hat + sigma * chol @ rng.standard_normal(q)
    return beta_hat, beta_star


def _pmm(yhat_obs: np.ndarray, y_obs: np.ndarray, yhat_mis: np.ndarray,
         k: int, rng: np.random.Generator) -> np.ndarray:
    """For each missing case, copy the observed value of one of its k nearest donors."""
    k = min(k, len(y_obs))
    out = np.empty(len(yhat_mis))
    for i, target in enumerate(yhat_mis):
        dist = np.abs(yhat_obs - target)
        donors = np.argpartition(dist, k - 1)[:k]
        out[i] = y_obs[rng.choice(donors)]
    return out


def impute(data: np.ndarray, m: int = 20, n_iter: int = 10, k: int = 5,
           seed: int = 0) -> list[np.ndarray]:
    """Return ``m`` completed copies of ``data`` (n x p, NaN = missing).

    Observed cells are never changed. Columns without missing values are used only as
    predictors. Imputation ``i`` uses its own random stream derived from ``seed``.
    """
    data = np.asarray(data, dtype=float)
    miss = np.isnan(data)
    if miss.all(axis=0).any():
        raise ValueError("a column has no observed values")
    incomplete = [j for j in range(data.shape[1]) if miss[:, j].any()]
    # Standardise predictors so the ridge term and the PMM distances are scale free.
    mu = np.nanmean(data, axis=0)
    sd = np.nanstd(data, axis=0)
    sd[sd == 0] = 1.0

    completed = []
    for rng in (np.random.default_rng(s) for s in np.random.SeedSequence(seed).spawn(m)):
        x = data.copy()
        for j in incomplete:                       # start from random observed values
            obs = data[~miss[:, j], j]
            x[miss[:, j], j] = rng.choice(obs, size=miss[:, j].sum())
        for _ in range(n_iter):
            for j in incomplete:
                others = [c for c in range(data.shape[1]) if c != j]
                Z = (x[:, others] - mu[others]) / sd[others]
                Z = np.column_stack([np.ones(len(Z)), Z])
                o, mi = ~miss[:, j], miss[:, j]
                beta_hat, beta_star = _draw_coefficients(Z[o], data[o, j], rng)
                x[mi, j] = _pmm(Z[o] @ beta_hat, data[o, j], Z[mi] @ beta_star, k, rng)
        completed.append(x)
    return completed


def diagnostics(data: np.ndarray, completed: list[np.ndarray], names: list[str]) -> list[dict]:
    """Observed vs imputed summary per incomplete variable (pooled over imputations).

    ``smd`` is the standardised mean difference (imputed − observed) / observed SD. Under MAR
    the imputed values may differ from the observed ones, so a large |smd| is a flag to look
    at, not an error.
    """
    data = np.asarray(data, dtype=float)
    miss = np.isnan(data)
    rows = []
    for j, name in enumerate(names):
        if not miss[:, j].any():
            continue
        obs = data[~miss[:, j], j]
        imp = np.concatenate([c[miss[:, j], j] for c in completed])
        per_imp_means = [c[miss[:, j], j].mean() for c in completed]
        rows.append({
            "variable": name, "n_missing": int(miss[:, j].sum()),
            "obs_mean": float(obs.mean()), "obs_sd": float(obs.std()),
            "imp_mean": float(imp.mean()), "imp_sd": float(imp.std()),
            "between_imp_sd_of_mean": float(np.std(per_imp_means)),
            "smd": float((imp.mean() - obs.mean()) / (obs.std() or 1.0)),
        })
    return rows

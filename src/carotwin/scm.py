"""S2: structural causal model from risk factors to the physiological inputs of S3.

Exogenous inputs (observed or imputed in S1): age, sex (1 = male), bmi, smoking, packyears,
hypertension, diabetes, egfr, apob_apoa1. Mediators, each with its own exogenous noise U:

    cimt     <- age, sex, hypertension, diabetes, smoking, apob_apoa1, egfr   (observed: U abducted exactly)
    hct      <- sex, smoking
    mu_inf   <- hct, diabetes                       (Pries et al. 1992, large-tube limit)
    sbp, dbp <- hypertension                        (Wright et al. 2011 percentiles, Gaussian copula)
    E        <- age, MAP                             (literature slopes)
    q_cca    <- bmi
    d_cca    <- age, sex                             (Yin et al. 2024)
    plaque, stenosis <- age, sex, U_imt (cIMT residual), U_p

Counterfactuals follow Pearl's three steps: abduction (U given the observed record), action
(do: replace exogenous inputs) and prediction (recompute the mediators with the same U).
Two horizons: "acute" keeps cIMT, plaque and stenosis at their factual values; "long" lets
them follow the intervened parents.

Parameters come from configs/scm_priors.json (sources and status per parameter) and, for the
estimated and calibrated parts, from results/s2_fit.json (scripts/s2_fit.py).
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
from scipy.stats import norm

ROOT = Path(__file__).resolve().parents[2]
NOISES = ["imt", "hct", "mu", "bp1", "bp2", "E", "q", "d", "p"]
CIMT_TERMS = ["intercept", "age10", "male", "ht", "dm", "smoking", "apo", "egfr10"]


def load_params(priors: str | Path = ROOT / "configs" / "scm_priors.json",
                fit: str | Path = ROOT / "results" / "s2_fit.json") -> dict:
    p = json.loads(Path(priors).read_text())
    fit = Path(fit)
    if fit.exists():
        f = json.loads(fit.read_text())
        p["cimt"].update(f["cimt"])
        p["plaque"].update(f["plaque"])
    return p


# ---------------------------------------------------------------- structural pieces

def cimt_design(x: dict) -> np.ndarray:
    """Covariate row of the cIMT equation (order = CIMT_TERMS)."""
    return np.array([1.0, (x["age"] - 60) / 10, float(x["sex"] == 1), x["hypertension"],
                     x["diabetes"], x["smoking"], x["apob_apoa1"] - 0.85, (x["egfr"] - 80) / 10])


def quantile_from_z(p: list[float], q: list[float], z: float) -> float:
    """Value at normal score z of a distribution given by percentiles q at probabilities p:
    piecewise linear in normal-score space, extended linearly beyond the end knots."""
    zk = norm.ppf(p)
    if z <= zk[0]:
        return q[0] + (q[1] - q[0]) / (zk[1] - zk[0]) * (z - zk[0])
    if z >= zk[-1]:
        return q[-1] + (q[-1] - q[-2]) / (zk[-1] - zk[-2]) * (z - zk[-1])
    return float(np.interp(z, zk, q))


def eta_rel_large_tube(hct: float) -> float:
    """Pries et al. (1992) relative apparent viscosity in the large-diameter limit.

    For D -> infinity: eta_0.45 -> 3.2 and C -> -0.8, so
    eta_rel = 1 + 2.2 * ((1 - H)^-0.8 - 1) / ((1 - 0.45)^-0.8 - 1).
    """
    c = -0.8
    return 1.0 + 2.2 * ((1.0 - hct) ** c - 1.0) / ((1.0 - 0.45) ** c - 1.0)


def _phi(z: float) -> float:
    return 0.5 * (1.0 + math.erf(z / math.sqrt(2.0)))


def plaque_mean(P: dict, age: float, male: float) -> float:
    pl = P["plaque"]
    return pl["a0"] + pl["a_age"] * (age - 60) / 10 + pl["a_male"] * male


def d_cca_mean_sd(P: dict, age: float, male: float) -> tuple[float, float]:
    d = P["d_cca"]
    t = min(max((age - d["age_lo"]) / (d["age_hi"] - d["age_lo"]), 0.0), 1.0)
    mean = d["mean_lo"] + t * (d["mean_hi"] - d["mean_lo"]) + (0.5 if male else -0.5) * d["male_minus_female"]
    sd = d["sd_lo"] + t * (d["sd_hi"] - d["sd_lo"])
    return mean, sd


# ---------------------------------------------------------------- the model

def mediators(P: dict, x: dict, U: dict, keep: dict | None = None) -> dict:
    """Structural equations: inputs ``x`` and noise ``U`` -> mediators (S3 inputs).

    ``keep`` holds mediator values to hold fixed (acute horizon: cimt, plaque, stenosis).
    """
    keep = keep or {}
    male = float(x["sex"] == 1)
    out = {}

    c = P["cimt"]
    beta = np.array([c["coef"][t] for t in CIMT_TERMS])
    out["cimt"] = keep.get("cimt", math.exp(float(cimt_design(x) @ beta) + c["sigma"] * U["imt"]))

    hm, hf = P["hct_male"], P["hct_female"]
    base, sd = (hm["value"], hm["sd"]) if male else (hf["value"], hf["sd"])
    out["hct"] = base + P["hct_smoking"]["value"] * x["smoking"] + sd * U["hct"]
    out["mu_inf"] = (P["plasma_viscosity"]["value"] * eta_rel_large_tube(out["hct"])
                     * math.exp(P["viscosity_diabetes"]["value"] * x["diabetes"]))

    grp = "hypertensive" if x["hypertension"] >= 0.5 else "normotensive"
    s, d = P[f"sbp_{grp}"], P[f"dbp_{grp}"]
    rho = P["bp_correlation"]["value"]
    pz = P["bp_quantile_p"]["value"]
    out["sbp"] = quantile_from_z(pz, s["quantiles"], U["bp1"])
    out["dbp"] = quantile_from_z(pz, d["quantiles"], rho * U["bp1"] + math.sqrt(1 - rho ** 2) * U["bp2"])
    out["map"] = out["dbp"] + (out["sbp"] - out["dbp"]) / 3

    out["E_kpa"] = P["wall_e_ref"]["value"] * math.exp(
        P["wall_age_per_decade"]["value"] * (x["age"] - 60) / 10
        + P["wall_map_per_mmhg"]["value"] * (out["map"] - 103.0)
        + P["wall_sd"]["value"] * U["E"])

    q = P["q_cca"]
    out["q_cca_mls"] = (q["value"] + q["sd"] * U["q"]) * math.exp(P["q_bmi_per_unit"]["value"] * (x["bmi"] - 27))
    out["ica_fraction"] = P["ica_fraction"]["value"]

    dm, dsd = d_cca_mean_sd(P, x["age"], male)
    out["d_cca_mm"] = dm + dsd * U["d"]

    pl = P["plaque"]
    b = pl["b_imt"]["value"]
    L = plaque_mean(P, x["age"], male) + b * U["imt"] + math.sqrt(1 - b ** 2) * U["p"]
    out["plaque"] = keep.get("plaque", float(L > 0))
    out["stenosis_pct"] = keep.get("stenosis_pct", 100 * min(0.95, pl["kappa"] * L) if L > 0 else 0.0)
    return out


def abduct(P: dict, x: dict, cimt_obs: float, n: int, rng: np.random.Generator) -> list[dict]:
    """Samples of U given the observed record.

    cIMT is the only observed mediator, so U_imt is fixed exactly by inverting its equation;
    every other noise has no observed descendant and keeps its N(0, 1) prior.
    """
    c = P["cimt"]
    beta = np.array([c["coef"][t] for t in CIMT_TERMS])
    u_imt = (math.log(cimt_obs) - float(cimt_design(x) @ beta)) / c["sigma"]
    draws = rng.standard_normal((n, len(NOISES)))
    samples = []
    for row in draws:
        u = dict(zip(NOISES, row))
        u["imt"] = u_imt
        samples.append(u)
    return samples


def counterfactual(P: dict, x: dict, U: dict, do: dict, horizon: str = "acute") -> tuple[dict, dict]:
    """Factual and counterfactual mediators for one U sample (common random numbers)."""
    factual = mediators(P, x, U)
    x_cf = {**x, **do}
    keep = {k: factual[k] for k in ("cimt", "plaque", "stenosis_pct")} if horizon == "acute" else None
    if horizon not in ("acute", "long"):
        raise ValueError("horizon must be 'acute' or 'long'")
    return factual, mediators(P, x_cf, U, keep)


# ---------------------------------------------------------------- calibration helpers

def band_prevalence(P: dict, age_lo: float, age_hi: float, male_share: float, threshold: float = 0.0) -> float:
    """P(L > threshold) averaged over a uniform age band and a sex mix. L | age, sex ~ N(mean, 1)."""
    ages = np.linspace(age_lo, age_hi, 21)
    tot = 0.0
    for a in ages:
        tot += male_share * (1 - _phi(threshold - plaque_mean(P, a, 1.0)))
        tot += (1 - male_share) * (1 - _phi(threshold - plaque_mean(P, a, 0.0)))
    return tot / len(ages)

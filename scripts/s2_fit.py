"""S2: fit the estimated and calibrated parts of the SCM and check them.

Usage:
  python scripts/s2_fit.py [--cohort data/s1/cohort.json] [--imputed data/s1/imputed.json]

1. cIMT equation: OLS of log cIMT on the CUBS covariates in each of the m imputed sets,
   pooled with Rubin's rules.
2. Plaque/stenosis liability: a0, a_age, a_male, kappa fitted to the published prevalence
   targets in configs/scm_priors.json (Johri et al. 2025; de Weerd et al. 2010).
3. Checks: hold-out target (Song et al. 2020), and the model-implied plaque prevalence in
   CUBS by age band and sex using each patient's abducted cIMT residual (E6).

Writes results/s2_fit.json (aggregate coefficients only) and results/s2_report.md.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares
from scipy.stats import norm

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from carotwin import clinical, scm  # noqa: E402


def fit_cimt(sets: list[list[dict]]) -> dict:
    coefs, variances, sigmas = [], [], []
    for recs in sets:
        X = np.array([scm.cimt_design(r["values"]) for r in recs])
        y = np.log([r["values"]["cimt_mean"] for r in recs])
        beta, *_ = np.linalg.lstsq(X, y, rcond=None)
        resid = y - X @ beta
        s2 = resid @ resid / (len(y) - X.shape[1])
        coefs.append(beta)
        variances.append(np.diag(np.linalg.inv(X.T @ X)) * s2)
        sigmas.append(math.sqrt(s2))
    coefs, variances = np.array(coefs), np.array(variances)
    m = len(sets)
    qbar = coefs.mean(axis=0)
    total = variances.mean(axis=0) + (1 + 1 / m) * coefs.var(axis=0, ddof=1)
    se = np.sqrt(total)
    return {"coef": dict(zip(scm.CIMT_TERMS, qbar.tolist())),
            "se": dict(zip(scm.CIMT_TERMS, se.tolist())),
            "sigma": float(np.mean(sigmas)), "n": len(sets[0]), "m": m}


def calibrate_plaque(P: dict) -> dict:
    pl = P["plaque"]

    def resid(theta):
        a0, a_age, a_male, log_kappa = theta
        Q = {**P, "plaque": {**pl, "a0": a0, "a_age": a_age, "a_male": a_male}}
        kappa = math.exp(log_kappa)
        r = []
        for t in pl["targets_plaque"]:
            p = scm.band_prevalence(Q, t["age_lo"], t["age_hi"], 0.5)
            r.append(norm.ppf(p) - norm.ppf(t["prevalence"]))
        for t in pl["targets_stenosis50"]:
            p = scm.band_prevalence(Q, t["age_lo"], t["age_hi"], float(t["male"]), threshold=0.5 / kappa)
            r.append(norm.ppf(p) - norm.ppf(t["prevalence"]))
        return r

    sol = least_squares(resid, x0=[0.0, 0.5, 0.2, math.log(0.3)])
    a0, a_age, a_male, log_kappa = sol.x
    return {"a0": a0, "a_age": a_age, "a_male": a_male, "kappa": math.exp(log_kappa),
            "fit_residual_probit": [float(v) for v in sol.fun]}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cohort", default="data/s1/cohort.json")
    ap.add_argument("--imputed", default="data/s1/imputed.json")
    ap.add_argument("--results", default=str(ROOT / "results"))
    args = ap.parse_args()

    cohort = json.loads(Path(args.cohort).read_text())["records"]
    imp = json.loads(Path(args.imputed).read_text())
    m = imp["settings"]["m"]
    sets = [[clinical.complete_record(r, imp["imputed"].get(r["patient_id"], {}), i) for r in cohort]
            for i in range(m)]

    P = scm.load_params(fit=Path("/nonexistent"))
    cimt = fit_cimt(sets)
    P["cimt"].update(cimt)
    plaque = calibrate_plaque(P)
    P["plaque"].update(plaque)

    res = Path(args.results)
    res.mkdir(parents=True, exist_ok=True)
    (res / "s2_fit.json").write_text(json.dumps({"cimt": cimt, "plaque": plaque}, indent=1))

    # ---- checks
    pl = P["plaque"]
    lines = ["# S2 structural causal model: fit and checks", ""]
    lines += ["## cIMT equation (log cIMT, mm), CUBS n = %d, pooled over m = %d imputations" % (cimt["n"], m), "",
              "| Term | Coefficient | SE | exp(coef) |", "|---|---|---|---|"]
    for t in scm.CIMT_TERMS:
        lines.append(f"| {t} | {cimt['coef'][t]:+.4f} | {cimt['se'][t]:.4f} | {math.exp(cimt['coef'][t]):.3f} |")
    lines += ["", f"Residual SD sigma = {cimt['sigma']:.4f} (log scale). Terms: age per decade from 60, "
              "male, hypertension, diabetes, current smoking, ApoB/ApoA1 − 0.85, eGFR per 10 from 80.", ""]

    lines += ["## Plaque and stenosis liability (calibrated)", "",
              f"a0 = {pl['a0']:+.3f}, a_age = {pl['a_age']:+.3f} per decade, a_male = {pl['a_male']:+.3f}, "
              f"kappa = {pl['kappa']:.3f} (stenosis ≥ 50% when L ≥ {0.5 / pl['kappa']:.2f}); "
              f"b_imt = {pl['b_imt']['value']} ({pl['b_imt']['status']}).", "",
              "| Target | Source | Published | Model |", "|---|---|---|---|"]
    for t in pl["targets_plaque"]:
        p = scm.band_prevalence(P, t["age_lo"], t["age_hi"], 0.5)
        lines.append(f"| plaque, {t['age_lo']}–{t['age_hi']} y | {t['source']} | {100 * t['prevalence']:.1f}% | {100 * p:.1f}% |")
    for t in pl["targets_stenosis50"]:
        p = scm.band_prevalence(P, t["age_lo"], t["age_hi"], float(t["male"]), 0.5 / pl["kappa"])
        sex = "men" if t["male"] else "women"
        lines.append(f"| stenosis ≥ 50%, {sex} {t['age_lo']}–{t['age_hi']} y | {t['source']} | {100 * t['prevalence']:.1f}% | {100 * p:.1f}% |")
    lines += ["", "Hold-out checks (not used in the fit):", "", "| Check | Source | Published | Model |", "|---|---|---|---|"]
    for t in pl["holdout"]:
        p = scm.band_prevalence(P, t["age_lo"], t["age_hi"], 0.5)
        lines.append(f"| plaque, {t['age_lo']}–{t['age_hi']} y | {t['source']} | {100 * t['prevalence']:.1f}% | {100 * p:.1f}% |")
    p = scm.band_prevalence(P, 40, 50, 0.0, 0.5 / pl["kappa"])
    lines.append(f"| stenosis ≥ 50%, women < 50 y | de Weerd et al. 2010: 0% (0.0–0.2) | 0.0% | {100 * p:.2f}% |")

    # ---- E6: model-implied plaque prevalence in CUBS, patient-specific via abducted U_imt
    b = pl["b_imt"]["value"]
    beta = np.array([cimt["coef"][t] for t in scm.CIMT_TERMS])
    bands = [(0, 45), (46, 60), (61, 70), (71, 200)]
    acc = {(bl, s): [] for bl in bands for s in (0, 1)}
    for recs in sets:
        for r in recs:
            x = r["values"]
            u = (math.log(x["cimt_mean"]) - float(scm.cimt_design(x) @ beta)) / cimt["sigma"]
            male = float(x["sex"] == 1)
            prob = norm.cdf((scm.plaque_mean(P, x["age"], male) + b * u) / math.sqrt(1 - b * b))
            for bl in bands:
                if bl[0] <= x["age"] <= bl[1]:
                    acc[(bl, int(male))].append(prob)
    lines += ["", "## E6: model-implied plaque prevalence in CUBS", "",
              "Each patient's probability of plaque given age, sex and the abducted cIMT residual, "
              "averaged over patients and imputations.", "",
              "| Age band | Women | Men |", "|---|---|---|"]
    for bl in bands:
        name = f"≤ {bl[1]}" if bl[0] == 0 else (f"> {bl[0] - 1}" if bl[1] == 200 else f"{bl[0]}–{bl[1]}")
        cells = []
        for s in (0, 1):
            v = acc[(bl, s)]
            cells.append(f"{100 * np.mean(v):.1f}% (n≈{len(v) // m})" if v else "–")
        lines.append(f"| {name} | {cells[0]} | {cells[1]} |")

    # ---- prior table
    lines += ["", "## Prior table", "", "| Parameter | Value | Status | Source |", "|---|---|---|---|"]
    raw = json.loads((ROOT / "configs" / "scm_priors.json").read_text())
    for k, v in raw.items():
        if k.startswith("_") or not isinstance(v, dict):
            continue
        if "status" not in v:
            continue
        if k == "plaque":
            lines.append(f"| plaque.b_imt | {v['b_imt']['value']} | {v['b_imt']['status']} | {v['b_imt']['source']} |")
            lines.append(f"| plaque a0, a_age, a_male, kappa | see above | calibrated | targets above |")
            continue
        val = v.get("value", "")
        if "sd" in v:
            val = f"{val} ± {v['sd']}"
        if "quantiles" in v:
            val = "P5–P95 " + "/".join(f"{q:g}" for q in v["quantiles"])
        if k == "d_cca":
            val = f"{v['mean_lo']}–{v['mean_hi']} mm"
        lines.append(f"| {k} | {val} | {v.get('status', '')} | {v.get('source', '')} |")
    from collections import Counter
    stats = Counter(v.get("status") for k, v in raw.items()
                    if isinstance(v, dict) and v.get("status") and k not in ("plaque", "cimt"))
    stats[raw["plaque"]["b_imt"]["status"]] += 1
    checks = [k for k, v in raw.items() if isinstance(v, dict) and v.get("check")]
    lines += ["", "Prior status counts (excluding the fitted cIMT and calibrated plaque parameters): "
              + ", ".join(f"{s} {n}" for s, n in sorted(stats.items())) + "."]
    if stats.get("to_verify"):
        lines.append(f"{stats['to_verify']} parameters are still `to_verify`; results that depend on them must not be reported.")
    if checks:
        lines.append("Values still to be checked against the paper's own table: " + ", ".join(checks) + ".")
    lines.append("`assumed` parameters (no published effect size) are fixed at 0 here and varied in the S5 Sobol analysis.")
    (res / "s2_report.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

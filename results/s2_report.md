# S2 structural causal model: fit and checks

## cIMT equation (log cIMT, mm), CUBS n = 694, pooled over m = 20 imputations

| Term | Coefficient | SE | exp(coef) |
|---|---|---|---|
| intercept | -0.3043 | 0.0129 | 0.738 |
| age10 | +0.0419 | 0.0097 | 1.043 |
| male | -0.0524 | 0.0202 | 0.949 |
| ht | -0.0148 | 0.0176 | 0.985 |
| dm | +0.0156 | 0.0239 | 1.016 |
| smoking | +0.0437 | 0.0202 | 1.045 |
| apo | +0.1006 | 0.0372 | 1.106 |
| egfr10 | -0.0074 | 0.0064 | 0.993 |

Residual SD sigma = 0.2011 (log scale). Terms: age per decade from 60, male, hypertension, diabetes, current smoking, ApoB/ApoA1 − 0.85, eGFR per 10 from 80.

## Plaque and stenosis liability (calibrated)

a0 = -0.645, a_age = +0.386 per decade, a_male = +0.248, kappa = 0.254 (stenosis ≥ 50% when L ≥ 1.97); b_imt = 0.5 (to_verify).

| Target | Source | Published | Model |
|---|---|---|---|
| plaque, 18–45 y | Johri et al. 2025, J Clin Lipidol, doi:10.1016/j.jacl.2025.10.069 (pooled 5.2%, 95% CI 2.4-8.9) | 5.2% | 6.2% |
| plaque, 50–65 y | Johri et al. 2025 (30.3%, 95% CI 21.8-39.4) | 30.3% | 27.3% |
| stenosis ≥ 50%, men 40–50 y | de Weerd et al. 2010, Stroke 41:1294: men < 50 y, 0.2% (0.0-0.4) | 0.2% | 0.2% |
| stenosis ≥ 50%, men 80–90 y | de Weerd et al. 2010: men >= 80 y, 7.5% (5.2-10.5) | 7.5% | 8.2% |
| stenosis ≥ 50%, women 80–90 y | de Weerd et al. 2010: women >= 80 y, 5.0% (3.1-7.5) | 5.0% | 5.0% |

Hold-out checks (not used in the fit):

| Check | Source | Published | Model |
|---|---|---|---|
| plaque, 30–79 y | Song et al. 2020, Lancet Glob Health 8:e721: global plaque prevalence 21.1% (13.2-31.5), age 30-79, higher in men | 21.1% | 26.5% |
| stenosis ≥ 50%, women < 50 y | de Weerd et al. 2010: 0% (0.0–0.2) | 0.0% | 0.08% |

## E6: model-implied plaque prevalence in CUBS

Each patient's probability of plaque given age, sex and the abducted cIMT residual, averaged over patients and imputations.

| Age band | Women | Men |
|---|---|---|
| ≤ 45 | 11.0% (n≈26) | 18.4% (n≈26) |
| 46–60 | 19.1% (n≈180) | 26.0% (n≈128) |
| 61–70 | 31.7% (n≈106) | 40.6% (n≈102) |
| > 70 | 48.2% (n≈63) | 62.0% (n≈61) |

## Prior table

| Parameter | Value | Status | Source |
|---|---|---|---|
| cimt |  | estimated | OLS on CUBS (Meiburger et al. 2021), pooled over the m = 20 imputations with Rubin's rules |
| hct_male | 0.45 ± 0.03 | to_verify | placeholder (typical adult reference range); needs a population source |
| hct_female | 0.4 ± 0.03 | to_verify | placeholder (typical adult reference range); needs a population source |
| hct_smoking | 0.0 | to_verify | no journal source yet; set to 0 |
| plasma_viscosity | 1.2 | to_verify | placeholder; needs a population source |
| viscosity_hct_model |  | sourced | Pries, Neuhaus & Gaehtgens 1992, Am J Physiol 263:H1770, large-tube limit of eta_rel(D, H), as restated by Farina et al. 2021, J Biol Phys 47:253 (Eqs 13-15); check against the 1992 paper |
| viscosity_diabetes | 0.0 | to_verify | Sun et al. 2022 (Front Physiol 13:827428) has no non-diabetic control group; no effect size sourced yet, set to 0 |
| sbp_normotensive | 125.0 ± 12.0 | to_verify | placeholder; needs a population survey source |
| dbp_normotensive | 78.0 ± 8.0 | to_verify | placeholder; needs a population survey source |
| sbp_hypertensive | 148.9 ± 18.0 | to_verify | mean 148.9/87.0 mmHg in treated patients (multinational clinic sample incl. Europe, 2012, PMC3254169); author and SD not yet verified |
| dbp_hypertensive | 87.0 ± 10.0 | to_verify | see sbp_hypertensive |
| bp_correlation | 0.6 | to_verify | placeholder SBP-DBP correlation |
| wall_e_ref | 850.0 | sourced | anchor; age and MAP slopes from the literature review in 2027_ESIC/reports/Modulus Young karotis terhadap umur.md (Uejima 2020; Niu et al. 2013 PLoS ONE 8:e67809; Pewowaruk 2022) |
| wall_age_per_decade | 0.2 | sourced | Uejima 2020 (0.16-0.21); Niu et al. 2013 (0.21); Pewowaruk 2022 MESA (0.19) |
| wall_map_per_mmhg | 0.01 | sourced | Spronck et al. 2021, Am J Hypertens 34:737 (dlnE/dP = 1/P); Niu et al. 2013 DBP slope 0.0085 |
| wall_sd | 0.15 | to_verify | placeholder between-person spread of log E |
| q_cca | 6.48 ± 1.23 | sourced | Hoi et al. 2010, Physiol Meas 31:291: CCA 389 +/- 74 mL/min, n = 94, age 68 +/- 8 |
| ica_fraction | 0.63 | sourced | Hoi et al. 2010: ICA 245 / CCA 389 mL/min |
| q_bmi_per_unit | 0.0 | to_verify | direction from Madronio et al. 2025 (Heart Lung Circ 34:1109); no carotid-flow effect size sourced yet, set to 0 |
| d_cca | 6.65–7.99 mm | sourced | Yin et al. 2024, BMC Public Health 24:251: 6.65 +/- 0.71 mm at 40-49 y to 7.99 +/- 1.04 at >= 80 y; men 7.51 vs women 7.16 (rural northeast China, n = 5668); band midpoints 45 and 85 |
| plaque.b_imt | 0.5 | to_verify | placeholder correlation between the cIMT residual and plaque liability |
| plaque a0, a_age, a_male, kappa | see above | calibrated | targets above |

13 parameters are still `to_verify`. Results that depend on them must not be reported until each has a journal source; until then they enter the S5 Sobol analysis as uncertain inputs.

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

a0 = -0.645, a_age = +0.386 per decade, a_male = +0.248, kappa = 0.254 (stenosis ≥ 50% when L ≥ 1.97); b_imt = 0.2 (derived).

| Target | Source | Published | Model |
|---|---|---|---|
| plaque, 18–45 y | Johri et al. 2026, J Clin Lipidol 20:250, doi:10.1016/j.jacl.2025.10.069 (pooled 5.2%, 95% CI 2.4-8.9) | 5.2% | 6.2% |
| plaque, 50–65 y | Johri et al. 2026 (30.3%, 95% CI 21.8-39.4) | 30.3% | 27.3% |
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
| ≤ 45 | 9.6% (n≈26) | 15.5% (n≈26) |
| 46–60 | 19.6% (n≈180) | 26.7% (n≈128) |
| 61–70 | 32.6% (n≈106) | 42.1% (n≈102) |
| > 70 | 47.6% (n≈63) | 60.1% (n≈61) |

## Prior table

| Parameter | Value | Status | Source |
|---|---|---|---|
| cimt |  | estimated | OLS on CUBS (Meiburger et al. 2021), pooled over the m = 20 imputations with Rubin's rules |
| hct_male | 0.45 ± 0.027 | sourced | Piesanen, Kunnas & Nikkari 2023, Prev Med Rep, doi:10.1016/j.pmedr.2023.102192 (Tampere TAMRISK cohort, age 35): men 45% +/- 2.7%; values from a summary of the full text, check the table |
| hct_female | 0.4 ± 0.024 | sourced | Piesanen et al. 2023 (see hct_male): women 40% +/- 2.4% |
| hct_smoking | 0.011 | sourced | Eisenga et al. 2018, Mayo Clin Proc, doi:10.1016/j.mayocp.2018.01.005 (PREVEND, n = 6808): Hct 41.4% +/- 3.6 in current smokers vs 40.3% +/- 3.6 in non-smokers; adjusted beta = 0.12 |
| plasma_viscosity | 1.2 ± 0.05 | sourced | Kesmarky et al. 2008, Clin Hemorheol Microcirc 39:243, doi:10.3233/CH-2008-1088: normal range 1.10-1.30 mPa s at 37 C, independent of age and sex; mean = midpoint, SD = range/4 |
| viscosity_hct_model |  | sourced | Pries, Neuhaus & Gaehtgens 1992, Am J Physiol 263:H1770, large-tube limit of eta_rel(D, H), as restated by Farina et al. 2021, J Biol Phys 47:253 (Eqs 13-15); check against the 1992 paper |
| viscosity_diabetes | 0.0 | assumed | evidence mixed: a 2021 study of 159 T2DM patients vs 25 controls found no clear whole-blood viscosity difference (higher plasma viscosity and aggregation only); Sun et al. 2022 (Front Physiol 13:827428) has no control group; no pooled effect size found, set to 0 and varied in S5 |
| sbp_normotensive | P5–P95 99/111/119.5/127/135.5 | sourced | Wright, Hughes & Ostchega 2011, Natl Health Stat Report 35 (NHANES 2001-2008), Table 8, normotensive: P5/P25/P50/P75/P95 = 98/109/117/124/134 (40-59 y) and 100/113/122/130/137 (60+ y), averaged band by band because CUBS ages split about evenly |
| dbp_normotensive | P5–P95 53/64/70/75.5/83.5 | sourced | Wright et al. 2011, Table 11, normotensive: 58/67/73/78/85 (40-59 y) and 48/61/67/73/82 (60+ y), averaged |
| sbp_hypertensive | P5–P95 104.5/119.5/131.5/144.5/171.5 | sourced | Wright et al. 2011, Table 8, treated hypertensive (CUBS records diagnosed hypertension): 102/116/127/139/163 (40-59 y) and 107/123/136/150/180 (60+ y), averaged |
| dbp_hypertensive | P5–P95 52/64.5/72.5/80/92 | sourced | Wright et al. 2011, Table 11, treated hypertensive: 58/70/77/84/95 (40-59 y) and 46/59/68/76/89 (60+ y), averaged; P5 is 1 mmHg below the normotensive P5 |
| bp_correlation | 0.6 | sourced | Mousavi et al. 2024, IEEE EMBC (arXiv:2402.01598), 75 million encounters: rho(SBP, DBP) 0.67 at 50-59 y, 0.58 at 60-69, 0.52 at 70-79; men 0.60, women 0.56. Conference paper; replace with a journal source if one is found |
| wall_e_ref | 850.0 | sourced | anchor; age and MAP slopes from the literature review in 2027_ESIC/reports/Modulus Young karotis terhadap umur.md (Uejima 2020; Niu et al. 2013 PLoS ONE 8:e67809; Pewowaruk 2022) |
| wall_age_per_decade | 0.2 | sourced | Uejima 2020 (0.16-0.21); Niu et al. 2013 (0.21); Pewowaruk 2022 MESA (0.19) |
| wall_map_per_mmhg | 0.01 | sourced | Spronck et al. 2021, Am J Hypertens 34:737 (dlnE/dP = 1/P); Niu et al. 2013 DBP slope 0.0085 |
| wall_sd | 0.29 | derived | Uejima et al. 2020, J Hum Hypertens, doi:10.1038/s41371-019-0228-5, Table 2: within-decade CV of Ep 0.29-0.40 (ages 18-74); log SD = sqrt(ln(1 + CV^2)) = 0.32 at CV 0.33; times sqrt(0.80) because BP explains about 20% of the variance left after age (R2 0.534 to 0.626) |
| q_cca | 6.48 ± 1.23 | sourced | Hoi et al. 2010, Physiol Meas 31:291: CCA 389 +/- 74 mL/min, n = 94, age 68 +/- 8 |
| ica_fraction | 0.63 | sourced | Hoi et al. 2010: ICA 245 / CCA 389 mL/min |
| q_bmi_per_unit | 0.0 | assumed | direction only: higher BMI goes with lower cerebral blood flow (ASL meta-analysis beta = -0.31 standardised; phase-contrast MRI study of 139 adults, beta = -0.33 for CBF/cardiac output); no carotid volume-flow effect size found, set to 0 and varied in S5 |
| d_cca | 6.65–7.99 mm | sourced | Yin et al. 2024, BMC Public Health 24:251: 6.65 +/- 0.71 mm at 40-49 y to 7.99 +/- 1.04 at >= 80 y; men 7.51 vs women 7.16 (rural northeast China, n = 5668); band midpoints 45 and 85 |
| plaque.b_imt | 0.2 | derived | Tschiderer et al. 2023, J Am Heart Assoc 12:e027657, doi:10.1161/JAHA.122.027657 (IPD meta-analysis, 20 cohorts): OR 1.40 per SD of CCA-IMT for incident plaque, adjusted for age and sex; probit slope ln(1.40)/1.70 = 0.198 = b/sqrt(1-b^2), so b = 0.19. Incident, not prevalent plaque, so a lower bound; S5 varies b over 0.2-0.5 |
| plaque a0, a_age, a_male, kappa | see above | calibrated | targets above |

Prior status counts (excluding the fitted cIMT and calibrated plaque parameters): assumed 2, derived 2, sourced 16.
Values still to be checked against the paper's own table: hct_male, hct_female.
`assumed` parameters (no published effect size) are fixed at 0 here and varied in the S5 Sobol analysis.

# S1b imputation diagnostics

MICE with predictive mean matching, m = 20, 10 iterations, k = 5 donors, seed 20261214. 694 patients, 29 with at least one imputed value. SMD = (imputed mean − observed mean) / observed SD, pooled over imputations; under MAR a non-zero SMD is allowed, |SMD| > 0.25 is flagged for a look.

| Variable | Missing | Observed mean (SD) | Imputed mean (SD) | Between-imputation SD of mean | SMD | Flag |
|---|---|---|---|---|---|---|
| age | 2 | 60.5 (10.2) | 58.8 (10.5) | 5.59 | -0.18 |  |
| sex | 4 | 0.458 (0.498) | 0.65 (0.477) | 0.229 | +0.39 | look |
| bmi | 2 | 28.1 (4.48) | 28.3 (4.91) | 3.18 | +0.06 |  |
| packyears | 2 | 13.5 (26.8) | 22.5 (23.5) | 15.1 | +0.34 | look |
| smoking | 2 | 0.376 (0.484) | 0.8 (0.4) | 0.245 | +0.88 | look |
| hypertension | 2 | 0.35 (0.477) | 0.375 (0.484) | 0.311 | +0.05 |  |
| diabetes | 2 | 0.132 (0.338) | 0.275 (0.447) | 0.334 | +0.42 | look |
| cvd_symptoms | 2 | 0.153 (0.36) | 0.075 (0.263) | 0.179 | -0.22 |  |
| glucose | 23 | 104 (27.6) | 103 (22.3) | 3.63 | -0.03 |  |
| tchol | 26 | 227 (42.7) | 229 (37) | 5.28 | +0.06 |  |
| hdl | 26 | 50.4 (12.5) | 49.2 (11.4) | 2.45 | -0.09 |  |
| ldl | 26 | 136 (30.6) | 137 (26.4) | 4.03 | +0.04 |  |
| trigl | 26 | 152 (90.9) | 154 (88.6) | 16.3 | +0.03 |  |
| creat | 26 | 0.927 (0.247) | 0.912 (0.22) | 0.0308 | -0.06 |  |
| apoa1 | 26 | 1.44 (0.242) | 1.42 (0.23) | 0.0429 | -0.08 |  |
| apob | 27 | 1.2 (0.24) | 1.21 (0.219) | 0.0289 | +0.02 |  |

## Missingness patterns (imputation variables only)

| Patients | Missing variables |
|---|---|
| 21 | glucose, tchol, hdl, ldl, trigl, creat, apoa1, apob |
| 1 | age, sex, bmi, smoking, hypertension, diabetes, glucose, tchol, hdl, ldl, trigl, creat, apoa1, apob |
| 1 | age, sex, bmi, packyears, smoking, hypertension, diabetes, glucose, tchol, hdl, ldl, trigl, creat, apoa1, apob |
| 1 | sex, tchol, hdl, ldl, trigl, creat, apoa1, apob |
| 1 | sex, cvd_symptoms, tchol, hdl, ldl, trigl, creat, apoa1, apob |
| 1 | packyears |
| 1 | tchol, hdl, ldl, trigl, creat, apoa1, apob |
| 1 | apob |
| 1 | cvd_symptoms |

The SMD of a variable missing in 2–4 patients rests on those few patients and is mostly noise. Two patients lack nearly all clinical variables (only cIMT, CVD symptoms and, for one, pack-years observed), so their imputations are close to draws from the cohort distribution. That uncertainty is kept on purpose and carried into S5; a sensitivity analysis without these two patients is planned.

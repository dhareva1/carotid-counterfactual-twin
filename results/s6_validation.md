# S6: validation against published data

Factual model at nominal assumptions (`configs/s5_uq.json`), MICE set 0, one abducted SCM noise sample per patient. 200 random cohort patients, 193 without an SCM lesion ≥ 30% NASCET, 193 ran (0 failed). Run time 184 s.

## A. Lesion-free flow waveforms vs Hoi et al. 2010 (n = 94, age 68 ± 8, phase-contrast MRI)

Cohort mean ± SD of the model; Hoi mean ± SD; z = (model mean − Hoi mean) / Hoi SD. Pass: |z| ≤ 1 (model cohort mean within one population SD).

| Vessel | Index | model | Hoi 2010 | z | pass |
|---|---|---|---|---|---|
| CCA | mean (SCM input) | 392 ± 76 | 389 ± 74 | +0.04 | yes |
| CCA | peak (prescribed shape) | 844 ± 163 | 839 ± 197 | +0.02 | yes |
| CCA | peak_avg (prescribed shape) | 2.15 ± 0.00 | 2.16 ± 0.35 | -0.02 | yes |
| CCA | PI (prescribed shape) | 1.70 ± 0.00 | 1.72 ± 0.4 | -0.04 | yes |
| CCA | RI (prescribed shape) | 0.79 ± 0.00 | 0.79 ± 0.06 | +0.02 | yes |
| ICA | mean | 247 ± 48 | 245 ± 61 | +0.03 | yes |
| ICA | peak | 458 ± 111 | 402 ± 89 | +0.63 | yes |
| ICA | peak_avg | 1.84 ± 0.18 | 1.67 ± 0.26 | +0.66 | yes |
| ICA | PI | 1.32 ± 0.22 | 1.12 ± 0.32 | +0.62 | yes |
| ICA | RI | 0.71 ± 0.06 | 0.66 ± 0.08 | +0.63 | yes |
| ECA | mean | 145 ± 28 | 125 ± 49 | +0.41 | yes |
| ECA | peak | 264 ± 75 | 353 ± 138 | -0.65 | yes |
| ECA | peak_avg | 1.80 ± 0.28 | 2.89 ± 0.63 | -1.73 | no |
| ECA | PI | 1.26 ± 0.35 | 2.6 ± 0.73 | -1.83 | no |
| ECA | RI | 0.69 ± 0.10 | 0.89 ± 0.07 | -2.91 | no |

CCA rows check the inputs: the inflow is the `hoi2010` CCA waveform (configs/s3_carotid.json, inflow_shape) scaled to the SCM flow. The ICA and ECA rows are model outputs (split of the CCA flow over the cycle by the outlet Windkessels, compliance shared in proportion to mean flow, so both outlets have the same RC time). Heart rate of the prescribed waveform: 63 bpm (Hoi: 65 ± 10). Compliance calibration flagged in 14% of these patients.

CCA time-averaged WSS (1D profile): γ = 9: 1.67 Pa [P10–P90 0.98–3.11]; γ = 2 (Poiseuille): 0.61 Pa [0.36–1.13]. In vivo carotid mean WSS 1.1–1.3 Pa (Reneman & Hoeks 2008, review of ultrasound measurements).

## B. Stenosis: PSV and ICA flow

Lesions imposed on 30 lesion-free cohort patients (Ls/D 2). PSV: CFD peak jet velocity fit. SRU agreement: share of runs whose PSV falls in the SRU band of the imposed NASCET degree. Flow ratio: ICA flow with / without the lesion, same patient.

**classic SI 0.55**

| NASCET | PSV median [P10–P90] (cm/s) | SRU band | in band | ICA flow ratio median [P10–P90] | Neff 2005 ratio ± SD | in CFD range |
|---|---|---|---|---|---|---|
| 30% | 79 [59–118] | 0–125 | 93% | 1.00 [0.99–1.00] | – | 100% |
| 40% | 103 [78–153] | 0–125 | 70% | 0.99 [0.98–0.99] | – | 100% |
| 50% | 140 [107–203] | 125–230 | 70% | 0.98 [0.95–0.98] | – | 100% |
| 60% | 195 [154–269] | 125–230 | 63% | 0.93 [0.86–0.95] | – | 100% |
| 65% | 230 [189–306] | 125–230 | 53% | 0.88 [0.79–0.92] | – | 100% |
| 70% | 270 [231–343] | 230–∞ | 90% | 0.81 [0.68–0.86] | 0.91 ± 0.13 | 100% |
| 75% | 312 [272–374] | 230–∞ | 93% | 0.69 [0.55–0.76] | – | 100% |
| 80% | 353 [321–397] | 230–∞ | 100% | 0.53 [0.38–0.61] | 0.74 ± 0.22 | 100% |
| 85% | 382 [356–417] | 230–∞ | 100% | 0.33 [0.23–0.41] | – | 100% |
| 90% | 404 [378–438] | 230–∞ | 100% | 0.15 [0.10–0.20] | 0.34 ± 0.17 | 100% |
| 92% | 408 [385–442] | 230–∞ | 100% | 0.10 [0.06–0.12] | – | 100% |

**classic SI 0.324**

| NASCET | PSV median [P10–P90] (cm/s) | SRU band | in band | ICA flow ratio median [P10–P90] | Neff 2005 ratio ± SD | in CFD range |
|---|---|---|---|---|---|---|
| 30% | 79 [59–118] | 0–125 | 93% | 1.00 [1.00–1.00] | – | 100% |
| 40% | 104 [78–155] | 0–125 | 70% | 1.00 [0.99–1.00] | – | 100% |
| 50% | 142 [108–207] | 125–230 | 73% | 0.99 [0.98–0.99] | – | 100% |
| 60% | 201 [160–283] | 125–230 | 60% | 0.97 [0.94–0.98] | – | 100% |
| 65% | 242 [199–330] | 125–230 | 37% | 0.95 [0.90–0.97] | – | 100% |
| 70% | 292 [244–378] | 230–∞ | 93% | 0.91 [0.82–0.94] | 0.91 ± 0.13 | 100% |
| 75% | 350 [303–425] | 230–∞ | 97% | 0.84 [0.67–0.88] | – | 100% |
| 80% | 406 [365–450] | 230–∞ | 100% | 0.64 [0.47–0.77] | 0.74 ± 0.22 | 100% |
| 85% | 438 [401–483] | 230–∞ | 100% | 0.41 [0.28–0.51] | – | 100% |
| 90% | 465 [442–513] | 230–∞ | 100% | 0.19 [0.12–0.24] | 0.34 ± 0.17 | 93% |
| 92% | 471 [449–511] | 230–∞ | 100% | 0.12 [0.08–0.16] | – | 93% |

**classic SI 0.776**

| NASCET | PSV median [P10–P90] (cm/s) | SRU band | in band | ICA flow ratio median [P10–P90] | Neff 2005 ratio ± SD | in CFD range |
|---|---|---|---|---|---|---|
| 30% | 78 [58–117] | 0–125 | 97% | 0.99 [0.98–1.00] | – | 100% |
| 40% | 102 [77–150] | 0–125 | 70% | 0.98 [0.95–0.99] | – | 100% |
| 50% | 136 [105–194] | 125–230 | 70% | 0.94 [0.88–0.96] | – | 100% |
| 60% | 183 [146–244] | 125–230 | 73% | 0.85 [0.74–0.90] | – | 100% |
| 65% | 212 [173–269] | 125–230 | 67% | 0.77 [0.64–0.84] | – | 100% |
| 70% | 238 [203–293] | 230–∞ | 53% | 0.67 [0.52–0.75] | 0.91 ± 0.13 | 100% |
| 75% | 259 [234–312] | 230–∞ | 90% | 0.53 [0.39–0.62] | – | 100% |
| 80% | 281 [259–323] | 230–∞ | 93% | 0.38 [0.26–0.46] | 0.74 ± 0.22 | 100% |
| 85% | 302 [281–335] | 230–∞ | 100% | 0.23 [0.15–0.29] | – | 100% |
| 90% | 321 [299–354] | 230–∞ | 100% | 0.10 [0.07–0.13] | 0.34 ± 0.17 | 100% |
| 92% | 330 [303–359] | 230–∞ | 100% | 0.06 [0.04–0.08] | – | 100% |

**narrow SI 0.55**

| NASCET | PSV median [P10–P90] (cm/s) | SRU band | in band | ICA flow ratio median [P10–P90] | Neff 2005 ratio ± SD | in CFD range |
|---|---|---|---|---|---|---|
| 30% | 79 [59–118] | 0–125 | 93% | 1.00 [0.99–1.00] | – | 100% |
| 40% | 103 [77–153] | 0–125 | 70% | 0.99 [0.98–1.00] | – | 100% |
| 50% | 140 [107–201] | 125–230 | 70% | 0.98 [0.94–0.99] | – | 100% |
| 60% | 195 [153–266] | 125–230 | 63% | 0.93 [0.84–0.96] | – | 100% |
| 65% | 230 [187–307] | 125–230 | 50% | 0.89 [0.76–0.93] | – | 100% |
| 70% | 271 [232–341] | 230–∞ | 90% | 0.81 [0.65–0.88] | 0.91 ± 0.13 | 100% |
| 75% | 311 [274–367] | 230–∞ | 93% | 0.68 [0.53–0.78] | – | 100% |
| 80% | 349 [315–394] | 230–∞ | 100% | 0.50 [0.37–0.60] | 0.74 ± 0.22 | 100% |
| 85% | 378 [346–416] | 230–∞ | 100% | 0.32 [0.22–0.40] | – | 100% |
| 90% | 400 [372–437] | 230–∞ | 100% | 0.15 [0.10–0.19] | 0.34 ± 0.17 | 100% |
| 92% | 406 [380–441] | 230–∞ | 100% | 0.09 [0.06–0.12] | – | 100% |

**none SI 0.55**

| NASCET | PSV median [P10–P90] (cm/s) | SRU band | in band | ICA flow ratio median [P10–P90] | Neff 2005 ratio ± SD | in CFD range |
|---|---|---|---|---|---|---|
| 30% | 79 [59–118] | 0–125 | 93% | 1.00 [0.99–1.00] | – | 100% |
| 40% | 103 [77–153] | 0–125 | 70% | 0.99 [0.98–0.99] | – | 100% |
| 50% | 139 [107–201] | 125–230 | 70% | 0.97 [0.93–0.98] | – | 100% |
| 60% | 193 [154–263] | 125–230 | 63% | 0.92 [0.84–0.95] | – | 100% |
| 65% | 227 [188–296] | 125–230 | 53% | 0.86 [0.75–0.91] | – | 100% |
| 70% | 267 [226–330] | 230–∞ | 87% | 0.78 [0.64–0.85] | 0.91 ± 0.13 | 100% |
| 75% | 305 [264–360] | 230–∞ | 93% | 0.66 [0.51–0.74] | – | 100% |
| 80% | 340 [307–382] | 230–∞ | 100% | 0.50 [0.36–0.59] | 0.74 ± 0.22 | 100% |
| 85% | 371 [344–409] | 230–∞ | 100% | 0.32 [0.22–0.39] | – | 100% |
| 90% | 398 [370–434] | 230–∞ | 100% | 0.15 [0.10–0.19] | 0.34 ± 0.17 | 100% |
| 92% | 404 [377–439] | 230–∞ | 100% | 0.09 [0.06–0.12] | – | 100% |

## IAC 2021 criteria for ≥ 50% NASCET (Gornik et al. 2021)

Primary scenario. Share of runs classified ≥ 50% by PSV ≥ 180 cm/s alone, and by PSV ≥ 125 cm/s with an ICA/CCA PSV ratio ≥ 2.0. The ICA PSV is the CFD peak jet velocity; the CCA PSV is the peak centreline velocity at mid-CCA from the 1D flow, which depends on the assumed profile: (γ + 2)/γ times the cross-sectional mean, 1.22 at the blunt γ = 9 of the model and 2 for Poiseuille (γ = 2), so both are shown. Correct: positive at ≥ 50%, negative below. Gornik et al. recommend no threshold for ≥ 70% (too few cases).

| NASCET | CCA PSV γ = 9 / γ = 2 (cm/s) | ICA/CCA γ = 9 / γ = 2 | PSV ≥ 180 | PSV ≥ 125 & ratio ≥ 2.0, γ = 9 / γ = 2 |
|---|---|---|---|---|
| 30% | 37 / 60 | 2.15 / 1.31 | 0% | 7% / 0% |
| 40% | 36 / 59 | 2.84 / 1.73 | 3% | 30% / 0% |
| 50% | 36 / 58 | 3.88 / 2.37 | 27% | 73% / 73% |
| 60% | 34 / 56 | 5.61 / 3.43 | 70% | 93% / 93% |
| 65% | 33 / 54 | 6.81 / 4.16 | 90% | 100% / 100% |
| 70% | 31 / 51 | 8.47 / 5.18 | 93% | 100% / 100% |
| 75% | 28 / 46 | 10.73 / 6.56 | 100% | 100% / 100% |
| 80% | 24 / 40 | 14.14 / 8.64 | 100% | 100% / 100% |
| 85% | 20 / 32 | 18.92 / 11.56 | 100% | 100% / 100% |
| 90% | 15 / 25 | 25.27 / 15.44 | 100% | 100% / 100% |
| 92% | 14 / 23 | 27.99 / 17.11 | 100% | 100% / 100% |

Correct classification over the severity grid (each NASCET level weighted equally): PSV ≥ 180: 89%; PSV ≥ 125 & ratio ≥ 2.0: 94% (γ = 9), 97% (γ = 2). Gornik et al., against angiography: accuracy 85.2% and 87.4%. The model's CCA PSV at γ = 9 is low for a Doppler value, so the ratio is high there; γ = 2 is the closer analogue of a spectral peak.

## Summary (primary: classic autoregulation, SI at its mean)

- Waveforms: 7 of 10 non-input Hoi indices within one population SD.
- SRU PSV agreement by NASCET band: 0-50%: 82%, 50-70%: 62%, 70-100%: 97%.
- IAC 2021 ≥ 50% criteria, correct classification: PSV ≥ 180: 89%, PSV ≥ 125 & ICA/CCA ≥ 2.0: 94% (γ = 9) / 97% (γ = 2).
- ICA flow ratio vs Neff et al. 2005: 70%: 0.81 vs 0.91 ± 0.13 (pass), 80%: 0.53 vs 0.74 ± 0.22 (pass), 90%: 0.15 vs 0.34 ± 0.17 (fail).

Not validated here: local CFD WSS at the plaque (the 1D value is a profile estimate), carotid distension (age-specific reference values of Engelen et al. 2015, J Hypertens 33:1981, are distensibility percentiles in the full text, not read), and the stump pressure (used to calibrate the collateral, so not independent).


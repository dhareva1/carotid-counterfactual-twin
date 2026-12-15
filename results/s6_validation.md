# S6: validation against published data

Factual model at nominal assumptions (`configs/s5_uq.json`), MICE set 0, one abducted SCM noise sample per patient. 200 random cohort patients, 193 without an SCM lesion ≥ 30% NASCET, 193 ran (0 failed). Run time 627 s.

## A. Lesion-free flow waveforms vs Hoi et al. 2010 (n = 94, age 68 ± 8, phase-contrast MRI)

Cohort mean ± SD of the model; Hoi mean ± SD; z = (model mean − Hoi mean) / Hoi SD. Pass: |z| ≤ 1 (model cohort mean within one population SD).

| Vessel | Index | model | Hoi 2010 | z | pass |
|---|---|---|---|---|---|
| CCA | mean (SCM input) | 392 ± 76 | 389 ± 74 | +0.04 | yes |
| CCA | peak (prescribed shape) | 802 ± 155 | 839 ± 197 | -0.19 | yes |
| CCA | peak_avg (prescribed shape) | 2.05 ± 0.00 | 2.16 ± 0.35 | -0.33 | yes |
| CCA | PI (prescribed shape) | 1.46 ± 0.00 | 1.72 ± 0.4 | -0.65 | yes |
| CCA | RI (prescribed shape) | 0.71 ± 0.00 | 0.79 ± 0.06 | -1.26 | no |
| ICA | mean | 247 ± 48 | 245 ± 61 | +0.03 | yes |
| ICA | peak | 440 ± 104 | 402 ± 89 | +0.42 | yes |
| ICA | peak_avg | 1.77 ± 0.16 | 1.67 ± 0.26 | +0.38 | yes |
| ICA | PI | 1.14 ± 0.18 | 1.12 ± 0.32 | +0.07 | yes |
| ICA | RI | 0.64 ± 0.05 | 0.66 ± 0.08 | -0.24 | yes |
| ECA | mean | 145 ± 28 | 125 ± 49 | +0.41 | yes |
| ECA | peak | 253 ± 68 | 353 ± 138 | -0.72 | yes |
| ECA | peak_avg | 1.73 ± 0.23 | 2.89 ± 0.63 | -1.84 | no |
| ECA | PI | 1.09 ± 0.28 | 2.6 ± 0.73 | -2.06 | no |
| ECA | RI | 0.62 ± 0.09 | 0.89 ± 0.07 | -3.85 | no |

CCA rows check the inputs: the inflow is the Boileau et al. (2015) CCA waveform scaled to the SCM flow. The ICA and ECA rows are model outputs (split of the CCA flow over the cycle by the outlet Windkessels, compliance shared in proportion to mean flow, so both outlets have the same RC time). Heart rate of the prescribed waveform: 55 bpm (Hoi: 65 ± 10). Compliance calibration flagged in 8% of these patients.

CCA time-averaged WSS (1D profile): γ = 9: 1.67 Pa [P10–P90 0.98–3.11]; γ = 2 (Poiseuille): 0.61 Pa [0.36–1.13]. In vivo carotid mean WSS 1.1–1.3 Pa (Reneman & Hoeks 2008, review of ultrasound measurements).

## B. Stenosis: PSV and ICA flow

Lesions imposed on 30 lesion-free cohort patients (Ls/D 2). PSV: CFD peak jet velocity fit. SRU agreement: share of runs whose PSV falls in the SRU band of the imposed NASCET degree. Flow ratio: ICA flow with / without the lesion, same patient.

**classic SI 0.55**

| NASCET | PSV median [P10–P90] (cm/s) | SRU band | in band | ICA flow ratio median [P10–P90] | Neff 2005 ratio ± SD | in CFD range |
|---|---|---|---|---|---|---|
| 30% | 76 [60–113] | 0–125 | 97% | 1.00 [0.99–1.00] | – | 100% |
| 40% | 100 [79–147] | 0–125 | 70% | 0.99 [0.98–0.99] | – | 100% |
| 50% | 137 [109–197] | 125–230 | 67% | 0.98 [0.95–0.98] | – | 100% |
| 60% | 194 [158–265] | 125–230 | 63% | 0.93 [0.86–0.95] | – | 100% |
| 65% | 233 [193–304] | 125–230 | 47% | 0.89 [0.79–0.92] | – | 100% |
| 70% | 277 [237–345] | 230–∞ | 90% | 0.81 [0.69–0.86] | 0.91 ± 0.13 | 100% |
| 75% | 323 [286–386] | 230–∞ | 97% | 0.70 [0.55–0.76] | – | 100% |
| 80% | 365 [333–414] | 230–∞ | 100% | 0.54 [0.38–0.61] | 0.74 ± 0.22 | 100% |
| 85% | 394 [367–430] | 230–∞ | 100% | 0.34 [0.23–0.41] | – | 100% |
| 90% | 416 [387–452] | 230–∞ | 100% | 0.15 [0.10–0.20] | 0.34 ± 0.17 | 100% |
| 92% | 421 [393–455] | 230–∞ | 100% | 0.10 [0.06–0.12] | – | 100% |

**classic SI 0.324**

| NASCET | PSV median [P10–P90] (cm/s) | SRU band | in band | ICA flow ratio median [P10–P90] | Neff 2005 ratio ± SD | in CFD range |
|---|---|---|---|---|---|---|
| 30% | 76 [60–113] | 0–125 | 97% | 1.00 [1.00–1.00] | – | 100% |
| 40% | 100 [79–148] | 0–125 | 70% | 1.00 [0.99–1.00] | – | 100% |
| 50% | 138 [110–202] | 125–230 | 67% | 0.99 [0.98–0.99] | – | 100% |
| 60% | 201 [162–278] | 125–230 | 60% | 0.97 [0.94–0.98] | – | 100% |
| 65% | 245 [201–327] | 125–230 | 30% | 0.95 [0.90–0.97] | – | 100% |
| 70% | 300 [253–382] | 230–∞ | 93% | 0.91 [0.82–0.94] | 0.91 ± 0.13 | 100% |
| 75% | 363 [313–435] | 230–∞ | 100% | 0.84 [0.68–0.88] | – | 100% |
| 80% | 417 [376–465] | 230–∞ | 100% | 0.65 [0.47–0.77] | 0.74 ± 0.22 | 100% |
| 85% | 449 [411–495] | 230–∞ | 100% | 0.41 [0.28–0.51] | – | 100% |
| 90% | 476 [449–526] | 230–∞ | 100% | 0.19 [0.13–0.25] | 0.34 ± 0.17 | 93% |
| 92% | 481 [457–521] | 230–∞ | 100% | 0.12 [0.08–0.16] | – | 90% |

**classic SI 0.776**

| NASCET | PSV median [P10–P90] (cm/s) | SRU band | in band | ICA flow ratio median [P10–P90] | Neff 2005 ratio ± SD | in CFD range |
|---|---|---|---|---|---|---|
| 30% | 75 [60–112] | 0–125 | 97% | 0.99 [0.98–1.00] | – | 100% |
| 40% | 99 [78–144] | 0–125 | 73% | 0.98 [0.95–0.99] | – | 100% |
| 50% | 133 [107–187] | 125–230 | 67% | 0.94 [0.88–0.96] | – | 100% |
| 60% | 182 [150–238] | 125–230 | 73% | 0.86 [0.74–0.90] | – | 100% |
| 65% | 212 [178–265] | 125–230 | 70% | 0.78 [0.64–0.85] | – | 100% |
| 70% | 244 [211–293] | 230–∞ | 70% | 0.67 [0.52–0.76] | 0.91 ± 0.13 | 100% |
| 75% | 271 [244–319] | 230–∞ | 90% | 0.54 [0.39–0.63] | – | 100% |
| 80% | 296 [273–336] | 230–∞ | 93% | 0.38 [0.27–0.47] | 0.74 ± 0.22 | 100% |
| 85% | 317 [294–350] | 230–∞ | 100% | 0.23 [0.15–0.29] | – | 100% |
| 90% | 336 [310–370] | 230–∞ | 100% | 0.10 [0.07–0.13] | 0.34 ± 0.17 | 100% |
| 92% | 346 [315–375] | 230–∞ | 100% | 0.06 [0.04–0.08] | – | 100% |

**narrow SI 0.55**

| NASCET | PSV median [P10–P90] (cm/s) | SRU band | in band | ICA flow ratio median [P10–P90] | Neff 2005 ratio ± SD | in CFD range |
|---|---|---|---|---|---|---|
| 30% | 76 [60–113] | 0–125 | 97% | 1.00 [0.99–1.00] | – | 100% |
| 40% | 100 [79–146] | 0–125 | 70% | 0.99 [0.98–1.00] | – | 100% |
| 50% | 137 [110–195] | 125–230 | 67% | 0.98 [0.94–0.99] | – | 100% |
| 60% | 196 [159–264] | 125–230 | 63% | 0.93 [0.84–0.96] | – | 100% |
| 65% | 234 [194–308] | 125–230 | 47% | 0.89 [0.76–0.94] | – | 100% |
| 70% | 278 [242–347] | 230–∞ | 90% | 0.81 [0.65–0.88] | 0.91 ± 0.13 | 100% |
| 75% | 326 [287–381] | 230–∞ | 93% | 0.68 [0.53–0.79] | – | 100% |
| 80% | 362 [327–409] | 230–∞ | 100% | 0.51 [0.37–0.61] | 0.74 ± 0.22 | 100% |
| 85% | 390 [357–430] | 230–∞ | 100% | 0.32 [0.22–0.40] | – | 100% |
| 90% | 412 [381–453] | 230–∞ | 100% | 0.15 [0.10–0.19] | 0.34 ± 0.17 | 100% |
| 92% | 418 [388–457] | 230–∞ | 100% | 0.09 [0.06–0.12] | – | 100% |

**none SI 0.55**

| NASCET | PSV median [P10–P90] (cm/s) | SRU band | in band | ICA flow ratio median [P10–P90] | Neff 2005 ratio ± SD | in CFD range |
|---|---|---|---|---|---|---|
| 30% | 76 [60–113] | 0–125 | 97% | 1.00 [0.99–1.00] | – | 100% |
| 40% | 100 [79–146] | 0–125 | 70% | 0.99 [0.98–0.99] | – | 100% |
| 50% | 136 [109–195] | 125–230 | 67% | 0.97 [0.94–0.98] | – | 100% |
| 60% | 192 [157–258] | 125–230 | 63% | 0.92 [0.84–0.95] | – | 100% |
| 65% | 230 [191–294] | 125–230 | 47% | 0.87 [0.76–0.91] | – | 100% |
| 70% | 271 [232–334] | 230–∞ | 90% | 0.78 [0.65–0.85] | 0.91 ± 0.13 | 100% |
| 75% | 314 [277–372] | 230–∞ | 93% | 0.66 [0.51–0.75] | – | 100% |
| 80% | 354 [320–397] | 230–∞ | 100% | 0.50 [0.36–0.59] | 0.74 ± 0.22 | 100% |
| 85% | 384 [355–423] | 230–∞ | 100% | 0.32 [0.22–0.39] | – | 100% |
| 90% | 408 [380–450] | 230–∞ | 100% | 0.15 [0.10–0.19] | 0.34 ± 0.17 | 100% |
| 92% | 416 [386–453] | 230–∞ | 100% | 0.09 [0.06–0.12] | – | 100% |

## Summary (primary: classic autoregulation, SI at its mean)

- Waveforms: 7 of 10 non-input Hoi indices within one population SD.
- SRU PSV agreement by NASCET band: 0-50%: 83%, 50-70%: 59%, 70-100%: 98%.
- ICA flow ratio vs Neff et al. 2005: 70%: 0.81 vs 0.91 ± 0.13 (pass), 80%: 0.54 vs 0.74 ± 0.22 (pass), 90%: 0.15 vs 0.34 ± 0.17 (fail).

Not validated here: local CFD WSS at the plaque (the 1D value is a profile estimate), carotid distension (age-specific reference values of Engelen et al. 2015, J Hypertens 33:1981, are distensibility percentiles in the full text, not read), and the stump pressure (used to calibrate the collateral, so not independent).


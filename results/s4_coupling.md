# S4: stenosis surrogate coupled to the 1D model

Reference patient: CCA 6.5 mm, E 600 kPa, cIMT 0.8 mm, μ 3.6 mPa s, CCA flow 6.5 mL/s (ICA fraction 0.7), BP 135/80 (MAP 98) mmHg. Lesion Ls/D = 2 at 30% of the ICA length. Compliance recalibrated to the pulse pressure for each case. Collateral (circle of Willis) from the stump index SI = 0.55 (McCarthy et al. 1996) unless stated; bed flow = ICA + collateral, the flow reaching the ipsilateral ICA territory.

## Autoregulation: classic, SI 0.55

| NASCET | ICA flow (mL/s) | collateral (mL/s) | bed flow (mL/s) | ΔP mean (mmHg) | ΔP peak (mmHg) | distal ICA mean p (mmHg) | PSV (cm/s) | in CFD range |
|---|---|---|---|---|---|---|---|---|
| 0% | 4.54 | – | 4.54 | – | – | – | – | – |
| 30% | 4.52 | 0.04 | 4.55 | 0.3 | 0.8 | 98.3 | 105 | no |
| 50% | 4.32 | 0.23 | 4.55 | 2.3 | 6.0 | 96.2 | 185 | yes |
| 60% | 3.97 | 0.58 | 4.55 | 5.9 | 14.5 | 92.4 | 251 | yes |
| 70% | 3.17 | 1.35 | 4.52 | 13.8 | 29.4 | 83.9 | 325 | yes |
| 75% | 2.56 | 1.94 | 4.50 | 19.7 | 37.9 | 77.6 | 359 | yes |
| 80% | 1.86 | 2.61 | 4.46 | 26.8 | 46.1 | 70.2 | 388 | yes |
| 85% | 1.14 | 3.28 | 4.41 | 34.2 | 53.6 | 62.9 | 413 | yes |
| 90% | 0.50 | 3.62 | 4.12 | 38.8 | 58.5 | 59.1 | 425 | yes |

## Autoregulation: narrow, SI 0.55

| NASCET | ICA flow (mL/s) | collateral (mL/s) | bed flow (mL/s) | ΔP mean (mmHg) | ΔP peak (mmHg) | distal ICA mean p (mmHg) | PSV (cm/s) | in CFD range |
|---|---|---|---|---|---|---|---|---|
| 0% | 4.54 | – | 4.54 | – | – | – | – | – |
| 30% | 4.53 | 0.03 | 4.55 | 0.3 | 0.8 | 98.3 | 106 | no |
| 50% | 4.37 | 0.18 | 4.55 | 2.3 | 6.1 | 96.2 | 187 | yes |
| 60% | 4.09 | 0.46 | 4.55 | 6.2 | 15.3 | 92.0 | 257 | yes |
| 70% | 3.39 | 1.15 | 4.54 | 15.5 | 32.3 | 82.0 | 339 | yes |
| 75% | 2.66 | 1.56 | 4.22 | 21.1 | 39.8 | 76.0 | 367 | yes |
| 80% | 1.86 | 1.97 | 3.83 | 26.9 | 46.4 | 70.0 | 389 | yes |
| 85% | 1.11 | 2.35 | 3.46 | 32.7 | 51.9 | 64.5 | 407 | yes |
| 90% | 0.50 | 2.65 | 3.15 | 37.9 | 57.6 | 60.0 | 422 | yes |

## Autoregulation: none, SI 0.55

| NASCET | ICA flow (mL/s) | collateral (mL/s) | bed flow (mL/s) | ΔP mean (mmHg) | ΔP peak (mmHg) | distal ICA mean p (mmHg) | PSV (cm/s) | in CFD range |
|---|---|---|---|---|---|---|---|---|
| 0% | 4.54 | – | 4.54 | – | – | – | – | – |
| 30% | 4.52 | 0.02 | 4.54 | 0.3 | 0.8 | 98.3 | 105 | no |
| 50% | 4.30 | 0.14 | 4.44 | 2.3 | 5.9 | 96.2 | 184 | yes |
| 60% | 3.92 | 0.35 | 4.26 | 5.7 | 14.2 | 92.5 | 248 | yes |
| 70% | 3.09 | 0.79 | 3.88 | 13.1 | 28.3 | 84.6 | 320 | yes |
| 75% | 2.48 | 1.11 | 3.59 | 18.5 | 36.2 | 78.9 | 351 | yes |
| 80% | 1.78 | 1.47 | 3.25 | 24.7 | 43.6 | 72.4 | 378 | yes |
| 85% | 1.08 | 1.82 | 2.90 | 31.2 | 50.1 | 66.1 | 401 | yes |
| 90% | 0.49 | 2.12 | 2.61 | 37.2 | 56.8 | 60.8 | 419 | yes |

## Collateral sensitivity: classic, SI 0.0 (no collateral)

| NASCET | ICA flow (mL/s) | collateral (mL/s) | bed flow (mL/s) | ΔP mean (mmHg) | ΔP peak (mmHg) | distal ICA mean p (mmHg) | PSV (cm/s) | in CFD range |
|---|---|---|---|---|---|---|---|---|
| 0% | 4.54 | – | 4.54 | – | – | – | – | – |
| 30% | 4.55 | 0.00 | 4.55 | 0.3 | 0.8 | 98.3 | 106 | no |
| 50% | 4.55 | 0.00 | 4.55 | 2.5 | 6.6 | 96.0 | 193 | yes |
| 60% | 4.55 | 0.00 | 4.55 | 7.6 | 18.4 | 90.6 | 278 | yes |
| 70% | 4.60 | 0.00 | 4.60 | 27.0 | 47.5 | 69.1 | 403 | yes |
| 75% | 3.90 | 0.00 | 3.90 | 42.4 | 64.5 | 52.1 | 455 | yes |
| 80% | 2.79 | 0.00 | 2.79 | 56.7 | 78.1 | 37.3 | 492 | yes |
| 85% | 1.70 | 0.00 | 1.70 | 71.8 | 92.6 | 22.8 | 531 | yes |
| 90% | 0.78 | 0.00 | 0.78 | 85.8 | 107.5 | 10.5 | 568 | yes |

## Collateral sensitivity: classic, SI 0.324

| NASCET | ICA flow (mL/s) | collateral (mL/s) | bed flow (mL/s) | ΔP mean (mmHg) | ΔP peak (mmHg) | distal ICA mean p (mmHg) | PSV (cm/s) | in CFD range |
|---|---|---|---|---|---|---|---|---|
| 0% | 4.54 | – | 4.54 | – | – | – | – | – |
| 30% | 4.53 | 0.01 | 4.55 | 0.3 | 0.8 | 98.3 | 106 | no |
| 50% | 4.45 | 0.10 | 4.55 | 2.4 | 6.3 | 96.1 | 189 | yes |
| 60% | 4.29 | 0.26 | 4.55 | 6.8 | 16.6 | 91.4 | 266 | yes |
| 70% | 3.80 | 0.75 | 4.56 | 19.2 | 37.5 | 77.9 | 362 | yes |
| 75% | 3.32 | 1.24 | 4.57 | 31.5 | 52.4 | 64.3 | 415 | yes |
| 80% | 2.36 | 1.61 | 3.97 | 41.5 | 62.6 | 54.1 | 445 | yes |
| 85% | 1.40 | 1.91 | 3.31 | 50.2 | 70.6 | 45.8 | 469 | yes |
| 90% | 0.63 | 2.14 | 2.77 | 58.0 | 78.2 | 39.2 | 489 | yes |

## Collateral sensitivity: classic, SI 0.776

| NASCET | ICA flow (mL/s) | collateral (mL/s) | bed flow (mL/s) | ΔP mean (mmHg) | ΔP peak (mmHg) | distal ICA mean p (mmHg) | PSV (cm/s) | in CFD range |
|---|---|---|---|---|---|---|---|---|
| 0% | 4.54 | – | 4.54 | – | – | – | – | – |
| 30% | 4.49 | 0.08 | 4.57 | 0.3 | 0.7 | 98.3 | 105 | no |
| 50% | 4.09 | 0.46 | 4.55 | 2.1 | 5.4 | 96.4 | 176 | yes |
| 60% | 3.51 | 1.02 | 4.53 | 4.7 | 11.6 | 93.6 | 227 | yes |
| 70% | 2.53 | 1.95 | 4.48 | 9.0 | 20.5 | 89.0 | 276 | yes |
| 75% | 1.93 | 2.50 | 4.43 | 11.7 | 24.8 | 86.3 | 296 | yes |
| 80% | 1.32 | 3.04 | 4.35 | 14.4 | 28.4 | 83.6 | 310 | yes |
| 85% | 0.77 | 3.51 | 4.27 | 16.9 | 31.6 | 81.2 | 323 | yes |
| 90% | 0.33 | 3.90 | 4.23 | 19.3 | 36.8 | 79.2 | 339 | yes |

Notes: the bed keeps its lesion-free flow while the distal mean pressure stays at or above the lower autoregulation limit and is at its smallest resistance below it (`CarotidModel.bed_demand`); the collateral supplies (MAP - p_d) / R_c, with R_c set so that an occluded ICA gives a distal pressure of SI MAP (`collateral_resistance`), and the ICA carries the rest (`stenosed_ica_flow`). The collateral enters the mean balance only; the collateral flow column uses the simulated mean pressure at the distal ICA outlet. The distal resistance is set from a quasi-steady loss on the CCA waveform shape, which is more pulsatile than the ICA's; the simulated mean ICA flow can be up to about 2% above the target.

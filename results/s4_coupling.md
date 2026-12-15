# S4: stenosis surrogate coupled to the 1D model

Reference patient: CCA 6.5 mm, E 600 kPa, cIMT 0.8 mm, μ 3.6 mPa s, CCA flow 6.5 mL/s (ICA fraction 0.7), BP 135/80 (MAP 98) mmHg. Lesion Ls/D = 2 at 30% of the ICA length. Compliance recalibrated to the pulse pressure for each case. Collateral (circle of Willis) from the stump index SI = 0.55 (McCarthy et al. 1996) unless stated; bed flow = ICA + collateral, the flow reaching the ipsilateral ICA territory.

## Autoregulation: classic, SI 0.55

| NASCET | ICA flow (mL/s) | collateral (mL/s) | bed flow (mL/s) | ΔP mean (mmHg) | ΔP peak (mmHg) | distal ICA mean p (mmHg) | PSV (cm/s) | peak Re_D / trained max | in CFD range |
|---|---|---|---|---|---|---|---|---|---|
| 0% | 4.54 | – | 4.54 | – | – | – | – | – | – |
| 30% | 4.52 | 0.04 | 4.55 | 0.3 | 0.9 | 98.3 | 105 | 605 / – | no |
| 50% | 4.32 | 0.23 | 4.55 | 2.3 | 6.0 | 96.2 | 185 | 566 / 1200 | yes |
| 60% | 3.97 | 0.58 | 4.55 | 5.9 | 14.6 | 92.4 | 252 | 501 / 1092 | yes |
| 70% | 3.18 | 1.35 | 4.52 | 13.7 | 29.4 | 84.0 | 328 | 367 / 742 | yes |
| 75% | 2.57 | 1.93 | 4.50 | 19.6 | 37.8 | 77.7 | 363 | 279 / 531 | yes |
| 80% | 1.87 | 2.60 | 4.46 | 26.6 | 46.0 | 70.3 | 393 | 190 / 332 | yes |
| 85% | 1.14 | 3.27 | 4.41 | 34.2 | 53.5 | 62.9 | 419 | 110 / 180 | yes |
| 90% | 0.51 | 3.62 | 4.12 | 38.8 | 58.5 | 59.1 | 431 | 48 / 76 | yes |

## Autoregulation: narrow, SI 0.55

| NASCET | ICA flow (mL/s) | collateral (mL/s) | bed flow (mL/s) | ΔP mean (mmHg) | ΔP peak (mmHg) | distal ICA mean p (mmHg) | PSV (cm/s) | peak Re_D / trained max | in CFD range |
|---|---|---|---|---|---|---|---|---|---|
| 0% | 4.54 | – | 4.54 | – | – | – | – | – | – |
| 30% | 4.53 | 0.03 | 4.55 | 0.3 | 0.9 | 98.3 | 106 | 605 / – | no |
| 50% | 4.37 | 0.18 | 4.55 | 2.3 | 6.2 | 96.2 | 187 | 573 / 1200 | yes |
| 60% | 4.09 | 0.46 | 4.55 | 6.2 | 15.4 | 92.0 | 258 | 515 / 1092 | yes |
| 70% | 3.39 | 1.15 | 4.54 | 15.4 | 32.2 | 82.1 | 342 | 386 / 742 | yes |
| 75% | 2.67 | 1.55 | 4.23 | 21.0 | 39.7 | 76.1 | 371 | 287 / 531 | yes |
| 80% | 1.87 | 1.96 | 3.84 | 26.8 | 46.3 | 70.1 | 394 | 191 / 332 | yes |
| 85% | 1.12 | 2.34 | 3.46 | 32.7 | 51.8 | 64.5 | 413 | 109 / 180 | yes |
| 90% | 0.50 | 2.65 | 3.15 | 37.9 | 57.5 | 60.0 | 427 | 48 / 76 | yes |

## Autoregulation: none, SI 0.55

| NASCET | ICA flow (mL/s) | collateral (mL/s) | bed flow (mL/s) | ΔP mean (mmHg) | ΔP peak (mmHg) | distal ICA mean p (mmHg) | PSV (cm/s) | peak Re_D / trained max | in CFD range |
|---|---|---|---|---|---|---|---|---|---|
| 0% | 4.54 | – | 4.54 | – | – | – | – | – | – |
| 30% | 4.52 | 0.02 | 4.54 | 0.3 | 0.9 | 98.3 | 105 | 604 / – | no |
| 50% | 4.30 | 0.14 | 4.44 | 2.3 | 6.0 | 96.2 | 185 | 563 / 1200 | yes |
| 60% | 3.91 | 0.35 | 4.26 | 5.8 | 14.3 | 92.5 | 250 | 495 / 1092 | yes |
| 70% | 3.09 | 0.78 | 3.88 | 13.1 | 28.3 | 84.7 | 323 | 360 / 742 | yes |
| 75% | 2.49 | 1.10 | 3.59 | 18.4 | 36.1 | 79.0 | 355 | 273 / 531 | yes |
| 80% | 1.79 | 1.46 | 3.25 | 24.6 | 43.5 | 72.5 | 383 | 185 / 332 | yes |
| 85% | 1.09 | 1.82 | 2.91 | 31.2 | 50.1 | 66.1 | 406 | 107 / 180 | yes |
| 90% | 0.49 | 2.12 | 2.61 | 37.2 | 56.7 | 60.8 | 424 | 47 / 76 | yes |

## Collateral sensitivity: classic, SI 0.0 (no collateral)

| NASCET | ICA flow (mL/s) | collateral (mL/s) | bed flow (mL/s) | ΔP mean (mmHg) | ΔP peak (mmHg) | distal ICA mean p (mmHg) | PSV (cm/s) | peak Re_D / trained max | in CFD range |
|---|---|---|---|---|---|---|---|---|---|
| 0% | 4.54 | – | 4.54 | – | – | – | – | – | – |
| 30% | 4.55 | 0.00 | 4.55 | 0.3 | 1.0 | 98.3 | 106 | 608 / – | no |
| 50% | 4.55 | 0.00 | 4.55 | 2.5 | 6.6 | 96.0 | 194 | 595 / 1200 | yes |
| 60% | 4.55 | 0.00 | 4.55 | 7.6 | 18.4 | 90.6 | 280 | 566 / 1092 | yes |
| 70% | 4.60 | 0.00 | 4.60 | 26.8 | 47.3 | 69.3 | 406 | 470 / 742 | yes |
| 75% | 3.91 | 0.00 | 3.91 | 42.2 | 64.4 | 52.3 | 461 | 368 / 531 | yes |
| 80% | 2.81 | 0.00 | 2.81 | 56.5 | 77.9 | 37.5 | 499 | 250 / 332 | yes |
| 85% | 1.71 | 0.00 | 1.71 | 71.6 | 92.5 | 22.9 | 539 | 148 / 180 | yes |
| 90% | 0.79 | 0.00 | 0.79 | 85.7 | 107.4 | 10.5 | 576 | 67 / 76 | yes |

## Collateral sensitivity: classic, SI 0.324

| NASCET | ICA flow (mL/s) | collateral (mL/s) | bed flow (mL/s) | ΔP mean (mmHg) | ΔP peak (mmHg) | distal ICA mean p (mmHg) | PSV (cm/s) | peak Re_D / trained max | in CFD range |
|---|---|---|---|---|---|---|---|---|---|
| 0% | 4.54 | – | 4.54 | – | – | – | – | – | – |
| 30% | 4.53 | 0.01 | 4.55 | 0.3 | 1.0 | 98.3 | 106 | 607 / – | no |
| 50% | 4.45 | 0.10 | 4.55 | 2.4 | 6.4 | 96.1 | 190 | 583 / 1200 | yes |
| 60% | 4.29 | 0.26 | 4.55 | 6.8 | 16.7 | 91.4 | 268 | 537 / 1092 | yes |
| 70% | 3.81 | 0.75 | 4.56 | 19.1 | 37.4 | 78.0 | 366 | 416 / 742 | yes |
| 75% | 3.33 | 1.24 | 4.57 | 31.3 | 52.2 | 64.6 | 420 | 330 / 531 | yes |
| 80% | 2.37 | 1.61 | 3.98 | 41.3 | 62.5 | 54.2 | 452 | 223 / 332 | yes |
| 85% | 1.41 | 1.90 | 3.32 | 50.1 | 70.5 | 45.9 | 476 | 128 / 180 | yes |
| 90% | 0.63 | 2.14 | 2.78 | 58.0 | 78.2 | 39.2 | 495 | 56 / 76 | yes |

## Collateral sensitivity: classic, SI 0.776

| NASCET | ICA flow (mL/s) | collateral (mL/s) | bed flow (mL/s) | ΔP mean (mmHg) | ΔP peak (mmHg) | distal ICA mean p (mmHg) | PSV (cm/s) | peak Re_D / trained max | in CFD range |
|---|---|---|---|---|---|---|---|---|---|
| 0% | 4.54 | – | 4.54 | – | – | – | – | – | – |
| 30% | 4.49 | 0.08 | 4.57 | 0.3 | 0.9 | 98.3 | 105 | 600 / – | no |
| 50% | 4.09 | 0.46 | 4.55 | 2.1 | 5.4 | 96.4 | 177 | 536 / 1200 | yes |
| 60% | 3.51 | 1.02 | 4.53 | 4.7 | 11.7 | 93.6 | 228 | 446 / 1092 | yes |
| 70% | 2.53 | 1.94 | 4.48 | 9.0 | 20.5 | 89.0 | 279 | 305 / 742 | yes |
| 75% | 1.94 | 2.49 | 4.43 | 11.6 | 24.7 | 86.3 | 299 | 224 / 531 | yes |
| 80% | 1.33 | 3.03 | 4.36 | 14.3 | 28.3 | 83.6 | 314 | 147 / 332 | yes |
| 85% | 0.77 | 3.50 | 4.28 | 16.9 | 31.6 | 81.2 | 326 | 83 / 180 | yes |
| 90% | 0.33 | 3.90 | 4.24 | 19.3 | 36.7 | 79.2 | 343 | 37 / 76 | yes |

Notes: the bed keeps its lesion-free flow while the distal mean pressure stays at or above the lower autoregulation limit and is at its smallest resistance below it (`CarotidModel.bed_demand`); the collateral supplies (MAP - p_d) / R_c, with R_c set so that an occluded ICA gives a distal pressure of SI MAP (`collateral_resistance`), and the ICA carries the rest (`stenosed_ica_flow`). The collateral enters the mean balance only; the collateral flow column uses the simulated mean pressure at the distal ICA outlet. In CFD range: the geometry is inside the convex hull of the trained geometries and the peak Re_D through the lesion is not above the highest Re_D trained there (`StenosisSurrogate.in_range`); outside it the loss is extrapolated in flow. The distal resistance is set from a quasi-steady loss on the CCA waveform shape, which is more pulsatile than the ICA's; the simulated mean ICA flow can be up to about 2% above the target.

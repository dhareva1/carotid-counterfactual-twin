# S4: stenosis surrogate coupled to the 1D model

Reference patient: CCA 6.5 mm, E 600 kPa, cIMT 0.8 mm, μ 3.6 mPa s, CCA flow 6.5 mL/s (ICA fraction 0.7), BP 135/80 (MAP 98) mmHg. Lesion Ls/D = 2 at 30% of the ICA length. Compliance recalibrated to the pulse pressure for each case. Collateral (circle of Willis) from the stump index SI = 0.55 (McCarthy et al. 1996) unless stated; bed flow = ICA + collateral, the flow reaching the ipsilateral ICA territory.

## Autoregulation: classic, SI 0.55

| NASCET | ICA flow (mL/s) | collateral (mL/s) | bed flow (mL/s) | ΔP mean (mmHg) | ΔP peak (mmHg) | distal ICA mean p (mmHg) | PSV (cm/s) | peak Re_D / trained max | in CFD range |
|---|---|---|---|---|---|---|---|---|---|
| 0% | 4.54 | – | 4.54 | – | – | – | – | – | – |
| 30% | 4.52 | 0.04 | 4.55 | 0.3 | 0.9 | 98.3 | 108 | 613 / 1200 | yes |
| 50% | 4.32 | 0.23 | 4.55 | 2.3 | 5.9 | 96.2 | 186 | 562 / 1200 | yes |
| 60% | 3.96 | 0.59 | 4.54 | 5.9 | 13.6 | 92.3 | 245 | 482 / 1092 | yes |
| 70% | 3.17 | 1.36 | 4.52 | 13.7 | 26.5 | 83.9 | 315 | 349 / 742 | yes |
| 75% | 2.56 | 1.93 | 4.49 | 19.5 | 35.1 | 77.6 | 352 | 269 / 531 | yes |
| 80% | 1.86 | 2.60 | 4.45 | 26.5 | 43.4 | 70.3 | 384 | 184 / 332 | yes |
| 85% | 1.14 | 3.26 | 4.40 | 33.9 | 51.1 | 63.0 | 411 | 108 / 180 | yes |
| 90% | 0.50 | 3.59 | 4.10 | 38.5 | 56.3 | 59.3 | 425 | 47 / 76 | yes |

## Autoregulation: narrow, SI 0.55

| NASCET | ICA flow (mL/s) | collateral (mL/s) | bed flow (mL/s) | ΔP mean (mmHg) | ΔP peak (mmHg) | distal ICA mean p (mmHg) | PSV (cm/s) | peak Re_D / trained max | in CFD range |
|---|---|---|---|---|---|---|---|---|---|
| 0% | 4.54 | – | 4.54 | – | – | – | – | – | – |
| 30% | 4.52 | 0.03 | 4.55 | 0.3 | 0.9 | 98.3 | 108 | 614 / 1200 | yes |
| 50% | 4.37 | 0.18 | 4.55 | 2.4 | 6.1 | 96.1 | 188 | 569 / 1200 | yes |
| 60% | 4.08 | 0.47 | 4.55 | 6.3 | 14.3 | 91.9 | 251 | 495 / 1092 | yes |
| 70% | 3.38 | 1.15 | 4.53 | 15.4 | 29.4 | 82.0 | 330 | 369 / 742 | yes |
| 75% | 2.66 | 1.56 | 4.21 | 20.9 | 37.0 | 76.1 | 361 | 277 / 531 | yes |
| 80% | 1.86 | 1.96 | 3.82 | 26.6 | 43.6 | 70.1 | 385 | 185 / 332 | yes |
| 85% | 1.11 | 2.33 | 3.44 | 32.4 | 49.4 | 64.6 | 405 | 106 / 180 | yes |
| 90% | 0.50 | 2.63 | 3.13 | 37.6 | 55.4 | 60.2 | 422 | 47 / 76 | yes |

## Autoregulation: none, SI 0.55

| NASCET | ICA flow (mL/s) | collateral (mL/s) | bed flow (mL/s) | ΔP mean (mmHg) | ΔP peak (mmHg) | distal ICA mean p (mmHg) | PSV (cm/s) | peak Re_D / trained max | in CFD range |
|---|---|---|---|---|---|---|---|---|---|
| 0% | 4.54 | – | 4.54 | – | – | – | – | – | – |
| 30% | 4.51 | 0.02 | 4.54 | 0.3 | 0.9 | 98.3 | 108 | 612 / 1200 | yes |
| 50% | 4.29 | 0.14 | 4.44 | 2.3 | 5.9 | 96.2 | 185 | 560 / 1200 | yes |
| 60% | 3.90 | 0.35 | 4.26 | 5.8 | 13.3 | 92.4 | 243 | 477 / 1092 | yes |
| 70% | 3.08 | 0.79 | 3.87 | 13.0 | 25.3 | 84.6 | 309 | 341 / 742 | yes |
| 75% | 2.47 | 1.11 | 3.58 | 18.3 | 33.2 | 78.9 | 344 | 261 / 531 | yes |
| 80% | 1.78 | 1.46 | 3.24 | 24.4 | 40.7 | 72.5 | 373 | 178 / 332 | yes |
| 85% | 1.08 | 1.81 | 2.89 | 30.9 | 47.5 | 66.3 | 398 | 104 / 180 | yes |
| 90% | 0.49 | 2.11 | 2.60 | 36.8 | 54.5 | 61.0 | 418 | 46 / 76 | yes |

## Collateral sensitivity: classic, SI 0.0 (no collateral)

| NASCET | ICA flow (mL/s) | collateral (mL/s) | bed flow (mL/s) | ΔP mean (mmHg) | ΔP peak (mmHg) | distal ICA mean p (mmHg) | PSV (cm/s) | peak Re_D / trained max | in CFD range |
|---|---|---|---|---|---|---|---|---|---|
| 0% | 4.54 | – | 4.54 | – | – | – | – | – | – |
| 30% | 4.55 | 0.00 | 4.55 | 0.3 | 0.9 | 98.3 | 108 | 616 / 1200 | yes |
| 50% | 4.55 | 0.00 | 4.55 | 2.5 | 6.5 | 95.9 | 194 | 590 / 1200 | yes |
| 60% | 4.55 | 0.00 | 4.55 | 7.7 | 17.0 | 90.4 | 271 | 542 / 1092 | yes |
| 70% | 4.60 | 0.00 | 4.60 | 27.0 | 44.8 | 68.8 | 399 | 459 / 742 | yes |
| 75% | 3.89 | 0.00 | 3.89 | 42.0 | 61.6 | 52.1 | 453 | 360 / 531 | yes |
| 80% | 2.79 | 0.00 | 2.79 | 56.1 | 75.9 | 37.4 | 494 | 247 / 332 | yes |
| 85% | 1.71 | 0.00 | 1.71 | 71.2 | 91.2 | 22.8 | 537 | 146 / 180 | yes |
| 90% | 0.79 | 0.00 | 0.79 | 85.4 | 107.2 | 10.5 | 577 | 67 / 76 | yes |

## Collateral sensitivity: classic, SI 0.324

| NASCET | ICA flow (mL/s) | collateral (mL/s) | bed flow (mL/s) | ΔP mean (mmHg) | ΔP peak (mmHg) | distal ICA mean p (mmHg) | PSV (cm/s) | peak Re_D / trained max | in CFD range |
|---|---|---|---|---|---|---|---|---|---|
| 0% | 4.54 | – | 4.54 | – | – | – | – | – | – |
| 30% | 4.53 | 0.01 | 4.55 | 0.3 | 0.9 | 98.3 | 108 | 615 / 1200 | yes |
| 50% | 4.45 | 0.10 | 4.55 | 2.4 | 6.3 | 96.0 | 190 | 578 / 1200 | yes |
| 60% | 4.28 | 0.27 | 4.55 | 6.9 | 15.4 | 91.3 | 260 | 515 / 1092 | yes |
| 70% | 3.80 | 0.76 | 4.56 | 19.1 | 35.0 | 77.8 | 357 | 403 / 742 | yes |
| 75% | 3.32 | 1.25 | 4.57 | 31.3 | 50.0 | 64.2 | 413 | 323 / 531 | yes |
| 80% | 2.36 | 1.61 | 3.97 | 41.0 | 60.3 | 54.2 | 446 | 219 / 332 | yes |
| 85% | 1.41 | 1.90 | 3.31 | 49.7 | 68.7 | 46.0 | 472 | 126 / 180 | yes |
| 90% | 0.63 | 2.13 | 2.77 | 57.6 | 76.7 | 39.4 | 493 | 56 / 76 | yes |

## Collateral sensitivity: classic, SI 0.776

| NASCET | ICA flow (mL/s) | collateral (mL/s) | bed flow (mL/s) | ΔP mean (mmHg) | ΔP peak (mmHg) | distal ICA mean p (mmHg) | PSV (cm/s) | peak Re_D / trained max | in CFD range |
|---|---|---|---|---|---|---|---|---|---|
| 0% | 4.54 | – | 4.54 | – | – | – | – | – | – |
| 30% | 4.48 | 0.08 | 4.57 | 0.3 | 0.9 | 98.3 | 107 | 608 / 1200 | yes |
| 50% | 4.09 | 0.47 | 4.55 | 2.1 | 5.4 | 96.4 | 178 | 534 / 1200 | yes |
| 60% | 3.50 | 1.03 | 4.53 | 4.7 | 11.0 | 93.6 | 223 | 433 / 1092 | yes |
| 70% | 2.52 | 1.95 | 4.47 | 9.0 | 18.1 | 89.0 | 265 | 286 / 742 | yes |
| 75% | 1.92 | 2.49 | 4.41 | 11.5 | 21.6 | 86.3 | 283 | 209 / 531 | yes |
| 80% | 1.32 | 3.01 | 4.33 | 14.2 | 25.2 | 83.7 | 299 | 138 / 332 | yes |
| 85% | 0.76 | 3.48 | 4.24 | 16.7 | 28.5 | 81.3 | 312 | 79 / 180 | yes |
| 90% | 0.33 | 3.88 | 4.21 | 19.2 | 34.2 | 79.3 | 333 | 36 / 76 | yes |

Notes: the bed keeps its lesion-free flow while the distal mean pressure stays at or above the lower autoregulation limit and is at its smallest resistance below it (`CarotidModel.bed_demand`); the collateral supplies (MAP - p_d) / R_c, with R_c set so that an occluded ICA gives a distal pressure of SI MAP (`collateral_resistance`), and the ICA carries the rest (`stenosed_ica_flow`). The collateral enters the mean balance only; the collateral flow column uses the simulated mean pressure at the distal ICA outlet. In CFD range: the geometry is inside the convex hull of the trained geometries and the peak Re_D through the lesion is not above the highest Re_D trained there (`StenosisSurrogate.in_range`); outside it the loss is extrapolated in flow. The distal resistance is set from a quasi-steady loss on the CCA waveform shape, which is more pulsatile than the ICA's; the simulated mean ICA flow can be up to about 2% above the target.

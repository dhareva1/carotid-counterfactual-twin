# S4: stenosis surrogate coupled to the 1D model

Reference patient: CCA 6.5 mm, E 600 kPa, cIMT 0.8 mm, μ 3.6 mPa s, CCA flow 6.5 mL/s (ICA fraction 0.7), BP 135/80 (MAP 98) mmHg. Lesion Ls/D = 2 at 30% of the ICA length. Compliance recalibrated to the pulse pressure for each case.

## Autoregulation: classic

| NASCET | ICA flow (mL/s) | ΔP mean (mmHg) | ΔP peak (mmHg) | distal ICA mean p (mmHg) | PSV (cm/s) | in CFD range |
|---|---|---|---|---|---|---|
| 0% | 4.54 | – | – | – | – | – |
| 30% | 4.55 | 0.3 | 0.8 | 98.3 | 106 | no |
| 50% | 4.55 | 2.5 | 6.6 | 96.0 | 193 | yes |
| 60% | 4.55 | 7.6 | 18.4 | 90.6 | 278 | yes |
| 70% | 4.60 | 27.0 | 47.5 | 69.1 | 403 | yes |
| 75% | 3.90 | 42.4 | 64.5 | 52.1 | 455 | yes |
| 80% | 2.79 | 56.7 | 78.1 | 37.3 | 492 | yes |
| 85% | 1.70 | 71.8 | 92.6 | 22.8 | 531 | yes |
| 90% | 0.78 | 85.8 | 107.5 | 10.5 | 568 | yes |

## Autoregulation: narrow

| NASCET | ICA flow (mL/s) | ΔP mean (mmHg) | ΔP peak (mmHg) | distal ICA mean p (mmHg) | PSV (cm/s) | in CFD range |
|---|---|---|---|---|---|---|
| 0% | 4.54 | – | – | – | – | – |
| 30% | 4.55 | 0.3 | 0.8 | 98.3 | 106 | no |
| 50% | 4.55 | 2.5 | 6.6 | 96.0 | 193 | yes |
| 60% | 4.55 | 7.6 | 18.4 | 90.6 | 278 | yes |
| 70% | 4.17 | 22.6 | 42.2 | 74.0 | 382 | yes |
| 75% | 3.46 | 34.1 | 55.3 | 61.5 | 425 | yes |
| 80% | 2.58 | 49.0 | 70.3 | 45.8 | 469 | yes |
| 85% | 1.63 | 66.0 | 86.6 | 28.9 | 515 | yes |
| 90% | 0.77 | 82.7 | 104.1 | 13.6 | 560 | yes |

## Autoregulation: none

| NASCET | ICA flow (mL/s) | ΔP mean (mmHg) | ΔP peak (mmHg) | distal ICA mean p (mmHg) | PSV (cm/s) | in CFD range |
|---|---|---|---|---|---|---|
| 0% | 4.54 | – | – | – | – | – |
| 30% | 4.53 | 0.3 | 0.7 | 98.3 | 106 | no |
| 50% | 4.43 | 2.4 | 6.3 | 96.1 | 188 | yes |
| 60% | 4.22 | 6.6 | 16.2 | 91.6 | 263 | yes |
| 70% | 3.66 | 17.8 | 35.8 | 79.4 | 355 | yes |
| 75% | 3.13 | 28.3 | 48.8 | 68.0 | 402 | yes |
| 80% | 2.41 | 43.1 | 64.3 | 52.3 | 450 | yes |
| 85% | 1.56 | 61.3 | 81.9 | 34.0 | 502 | yes |
| 90% | 0.75 | 80.1 | 101.2 | 16.4 | 552 | yes |

Notes: the distal bed keeps the lesion-free ICA flow while the distal mean pressure stays at or above the lower autoregulation limit, and is at its smallest resistance below it (`CarotidModel.stenosed_ica_flow`). No collateral flow (circle of Willis) is modelled, so distal pressures in severe stenoses are lower than with collaterals. The distal resistance is set from a quasi-steady loss on the CCA waveform shape, which is more pulsatile than the ICA's; the simulated mean ICA flow can be up to about 2% above the target.

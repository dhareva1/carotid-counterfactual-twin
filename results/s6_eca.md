# S6 add-on: ECA outlet compliance share

57 lesion-free cohort patients (s6_validate.py sample, seed 20261217), 57 ran at every weight. w = ECA compliance per unit mean flow relative to the ICA bed (w = 1: the S5 model, equal RC time); the total compliance is recalibrated to the PP target at each w. Model: cohort mean of the index; Hoi et al. 2010 mean ± SD. Δ columns: median over patients of the change against w = 1.

| w | ECA PI | ECA RI | ICA PI | ICA RI | Δ ICA mean flow (%) | Δ CCA TAWSS (%) | Δ CCA PP (mmHg) | calib. at bound |
|---|---|---|---|---|---|---|---|---|
| Hoi 2010 | 2.6 ± 0.73 | 0.89 ± 0.07 | 1.12 ± 0.32 | 0.66 ± 0.08 | | | | |
| 1 | 1.31 | 0.70 | 1.35 | 0.72 | +0.00 | +0.00 | +0.00 | 11% |
| 0.5 | 1.09 | 0.64 | 1.48 | 0.75 | -0.00 | -0.01 | -0.01 | 11% |
| 2 | 1.54 | 0.76 | 1.22 | 0.68 | +0.00 | -0.01 | -0.01 | 11% |
| 3 | 1.67 | 0.79 | 1.14 | 0.66 | +0.01 | -0.03 | -0.01 | 11% |
| 5 | 1.82 | 0.82 | 1.05 | 0.62 | +0.01 | -0.06 | -0.01 | 11% |
| 8 | 1.95 | 0.85 | 0.97 | 0.60 | +0.01 | -0.08 | -0.02 | 11% |
| 12 | 2.05 | 0.87 | 0.92 | 0.58 | +0.02 | -0.11 | -0.01 | 11% |
| 20 | 2.14 | 0.88 | 0.86 | 0.56 | +0.02 | -0.14 | +0.01 | 11% |

z = (model − Hoi) / Hoi SD for ICA PI, ICA RI, ECA PI, ECA RI and their sum of squares:

| w | z ICA PI | z ICA RI | z ECA PI | z ECA RI | Σz² |
|---|---|---|---|---|---|
| 0.5 | +1.12 | +1.14 | -2.07 | -3.64 | 20.10 |
| 1 | +0.72 | +0.74 | -1.77 | -2.70 | 11.51 |
| 2 | +0.31 | +0.26 | -1.46 | -1.85 | 5.69 |
| 3 | +0.07 | -0.05 | -1.28 | -1.41 | 3.64 |
| 5 | -0.22 | -0.44 | -1.07 | -0.94 | 2.26 |
| 8 | -0.46 | -0.77 | -0.89 | -0.59 | 1.95 |
| 12 | -0.63 | -1.04 | -0.76 | -0.35 | 2.17 |
| 20 | -0.81 | -1.31 | -0.63 | -0.13 | 2.77 |

Smallest Σz² on this grid: w = 8. In a three-element Windkessel the outlet flow pulsatility rises with the RC time (a stiff bed passes a flow that follows the pressure), so the ECA needs a longer RC time than the ICA, not a shorter one; in this lumped bed the ECA PI levels off near 2.1. This is a phenomenological fit: with it the ECA rows become calibration targets, and only the ICA rows stay an independent check.
Run time 45 s.


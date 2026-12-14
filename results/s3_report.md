# S3: 1D solver benchmark and patient-specific carotid model

## 1. Boileau et al. (2015) common carotid artery case

Single elastic segment, L = 126 mm, r0 = 2.6485 mm, E = 700 kPa, h0 = 0.24 mm, gamma = 2, RCR outlet (R1 = 2.4875e8, R2 = 1.8697e9 Pa s/m3, C = 1.7529e-10 m3/Pa), rho = 1060, mu = 4 mPa s (case values from the openBF port of the benchmark). Periodic state: pressure waveform change < 1e-5 between cycles.

| dx (mm) | cycles | run time (s) | max rel. pressure error vs dx = 0.25 mm (inlet / mid / outlet) |
|---|---|---|---|
| 4 | 7 | 1.2 | 2.8e-04 / 2.7e-04 / 3.2e-04 |
| 2 | 7 | 2.3 | 1.4e-04 / 1.3e-04 / 1.5e-04 |
| 1 | 7 | 4.8 | 5.8e-05 / 5.6e-05 / 6.5e-05 |
| 0.5 | 7 | 9.9 | 2.0e-05 / 1.9e-05 / 2.2e-05 |

Observed order of convergence (max error): 1.27. The interior scheme is second order; the characteristic boundary treatment is first order, which sets the overall order.

Reference grid, mid-segment: pressure 81.88–124.47 mmHg, mean 103.62 mmHg; flow 3.99–12.21 mL/s. Mean flow at the outlet 6.4999 mL/s vs inflow 6.5000 mL/s.

## 2. Boileau et al. (2015) aortic bifurcation case

| Probe | P min–max (mmHg) | P mean | Q min–max (mL/s) | Q mean |
|---|---|---|---|---|
| parent @ 0 | 68.96–128.49 | 94.96 | -24.17–87.18 | 7.985 |
| parent @ 0.5 | 68.52–129.22 | 94.96 | -19.14–76.13 | 7.985 |
| d1 @ 0.5 | 67.86–130.32 | 94.94 | -5.13–28.09 | 3.993 |
| d1 @ 1 | 67.61–130.78 | 94.92 | -3.33–23.89 | 3.993 |

16 cycles, 34 s at dx = 1 mm. Mean flow in each daughter is half the inflow (7.985 mL/s) to within the table precision.

## 3. Comparison with the Boileau et al. reference solutions

**Pending.** The reference solutions are in the journal supplement (cnm2732-sup-0001-Supplementary.zip, doi:10.1002/cnm.2732), which has to be downloaded by hand and unpacked into `data/benchmark/boileau_supp/`. Until then the S3 gate (agreement with the benchmark) is open; the checks above and tests/test_oned.py (wave speed, absorbing outlet, junction reflection coefficient, steady Poiseuille drop, mass conservation) are verification only.

## 4. Patient-specific carotid model: examples

3 hypertensive CUBS patients picked by age (10th–90th percentile among the 242 hypertensive patients), first imputed set, one abduction sample each. Compliance is calibrated so the CCA pulse pressure equals brachial PP / 1.2 (`pp_amplification`, still `to_verify`), then kept for the counterfactual together with the unstressed geometry (A0, h0), so the lumen follows the counterfactual pressure; E follows the SCM. do(hypertension = 0), acute horizon.

| Example | Age, sex | MAP f → cf (mmHg) | CCA P f (mmHg) | CCA P cf: classic / narrow / none | ICA flow f (mL/s) | ICA flow cf: classic / narrow / none | ECA flow f → cf | calib. time (s) |
|---|---|---|---|---|---|---|---|---|
| 1 | 53, F | 86 → 82 | 108/66 | 104/63 / 104/63 / 103/63 | 3.83 | 3.83 / 3.83 / 3.66 | 2.25 → 2.15 | 35 |
| 2 | 65, F | 91 → 86 | 125/68 | 118/64 / 118/64 / 116/64 | 4.21 | 4.21 / 4.21 / 3.95 | 2.47 → 2.32 | 33 |
| 3 | 77, M | 91 → 86 | 118/69 | 112/65 / 112/65 / 111/65 | 3.57 | 3.57 / 3.57 / 3.36 | 2.10 → 1.97 | 32 |

Under the classic range the ICA flow is unchanged whenever both MAPs lie in 60–150 mmHg; under the narrow range (80–100 mmHg) and without autoregulation it follows pressure. Which view holds is contested (Paulson et al. 2024 vs the 2021 reanalysis), so S5 treats it as a structural uncertainty.


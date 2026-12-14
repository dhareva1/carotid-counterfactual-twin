# S3: 1D solver benchmark and patient-specific carotid model

## 1. Boileau et al. (2015) common carotid artery case

Single elastic segment, L = 126 mm, r = 3 mm and h = 0.3 mm at the diastolic reference pressure 10.933 kPa, E = 700 kPa, gamma = 2, RCR outlet (R1 = 2.4875e8, R2 = 1.8697e9 Pa s/m3, C = 1.7529e-10 m3/Pa), rho = 1060, mu = 4 mPa s (Boileau et al. 2015; see the note on the reference pressure in this script). Periodic state: pressure waveform change < 1e-5 between cycles.

| dx (mm) | cycles | run time (s) | max rel. pressure error vs dx = 0.25 mm (inlet / mid / outlet) |
|---|---|---|---|
| 4 | 7 | 0.1 | 2.8e-04 / 2.7e-04 / 2.8e-04 |
| 2 | 7 | 0.1 | 1.3e-04 / 1.3e-04 / 1.3e-04 |
| 1 | 7 | 0.4 | 5.8e-05 / 5.6e-05 / 5.5e-05 |
| 0.5 | 7 | 1.5 | 1.9e-05 / 1.9e-05 / 2.0e-05 |

Observed order of convergence (max error): 1.27. The interior scheme is second order; the characteristic boundary treatment is first order, which sets the overall order.

Reference grid, mid-segment: pressure 82.04–124.24 mmHg, mean 103.61 mmHg; flow 3.99–12.18 mL/s. Mean flow at the outlet 6.5000 mL/s vs inflow 6.5000 mL/s.

## 2. Boileau et al. (2015) aortic bifurcation case

Aorta L = 86 mm, r = 8.6 mm, h = 1.032 mm, E = 500 kPa; iliacs L = 85 mm, r = 6.0 mm, h = 0.72 mm, E = 700 kPa; r and h at p_d = 9.467 kPa; gamma = 9; RCR per iliac (R1 = 6.8123e7, R2 = 3.1013e9, C = 3.6664e-10).

| Probe | P min–max (mmHg) | P mean | Q min–max (mL/s) | Q mean |
|---|---|---|---|---|
| parent @ 0 | 70.65–126.10 | 94.95 | -24.15–87.16 | 7.985 |
| parent @ 0.5 | 70.21–126.80 | 94.95 | -18.82–75.45 | 7.985 |
| parent @ 1 | 69.84–127.37 | 94.95 | -13.20–63.00 | 7.985 |
| d1 @ 0.5 | 69.57–127.83 | 94.94 | -4.69–27.07 | 3.993 |
| d1 @ 1 | 69.33–128.25 | 94.92 | -2.78–22.58 | 3.993 |

22 cycles, 3 s at dx = 1 mm. Mean flow in each daughter is half the inflow (7.985 mL/s) to within the table precision.

## 3. Comparison with the Boileau et al. (2015) reference solutions

Last cardiac cycle of each published scheme (DCG, FEM, FVM, LCG, McC, STM; supplement NumData). Ours at dx = 0.5 mm, periodic to 1e-5. Errors are relative: pressure to the reference pressure, flow to the reference flow amplitude; the formulas follow the paper's definitions as we understand them and should be checked against its Section 3. Gate: RMS pressure and flow errors against the mean of the published schemes below 1%.

### Common carotid artery (Benchmark 2), mid-point

| Location | Compared with | P rms | P max | P sys | P dia | Q rms | Q max |
|---|---|---|---|---|---|---|---|
| CCA mid | mean of 6 published 1D schemes | 0.02% | 0.08% | 0.00% | 0.01% | 0.07% | 0.40% |
| CCA mid | (worst published scheme vs that mean) | 0.04% | 0.12% | 0.02% | 0.01% | 0.04% | 0.11% |
| CCA mid | 3D solution | 5.35% | 14.73% | 0.27% | 0.27% | 12.18% | 44.50% |

### Aortic bifurcation (Benchmark 4)

| Location | Compared with | P rms | P max | P sys | P dia | Q rms | Q max |
|---|---|---|---|---|---|---|---|
| Aorta mid | mean of 6 published 1D schemes | 0.02% | 0.10% | 0.01% | 0.01% | 0.11% | 0.56% |
| Aorta mid | (worst published scheme vs that mean) | 0.04% | 0.12% | 0.02% | 0.03% | 0.10% | 0.25% |
| Aorta mid | 3D solution | 0.44% | 0.79% | 0.54% | 0.50% | 0.98% | 3.21% |
| Junction | mean of 6 published 1D schemes | 0.02% | 0.10% | 0.00% | 0.00% | 0.24% | 1.04% |
| Junction | (worst published scheme vs that mean) | 0.04% | 0.12% | 0.02% | 0.03% | 0.80% | 2.18% |
| Junction | 3D solution | 0.47% | 0.87% | 0.70% | 0.55% | 1.24% | 4.12% |
| Iliac mid | mean of 6 published 1D schemes | 0.02% | 0.11% | 0.01% | 0.03% | 0.12% | 0.63% |
| Iliac mid | (worst published scheme vs that mean) | 0.05% | 0.12% | 0.03% | 0.02% | 0.10% | 0.27% |
| Iliac mid | 3D solution | 0.50% | 0.98% | 0.84% | 0.57% | 0.66% | 2.41% |

Reference state of the tube law: with radius and wall thickness taken at p = 0, as in the openBF port of these cases (CCA r0 = 2.6485 mm, h0 = 0.24 mm; aorta 7.581 / 0.9 mm, iliac 5.492 / 0.68 mm), the RMS pressure error is 0.14% (CCA) and 1.37% (bifurcation), with the pulse pressure 1-7% too high. Referencing them to the diastolic pressure p_d brings both to 0.02%. The patient model uses the same end-diastolic reference.

**S3 gate (Boileau benchmark): passed.** Benchmark 1 (single pulse) is not run: its parameters are only in the paper's Table II.

## 4. Patient-specific carotid model: examples

3 hypertensive CUBS patients picked by age (10th–90th percentile among the 242 hypertensive patients), first imputed set, one abduction sample each. Compliance is calibrated so the CCA pulse pressure equals brachial PP / 1.2 (`pp_amplification`, still `to_verify`), then kept for the counterfactual together with the end-diastolic reference state of the tube law (radius, wall thickness, reference pressure), so the lumen follows the counterfactual pressure; E follows the SCM. do(hypertension = 0), acute horizon.

| Example | Age, sex | MAP f → cf (mmHg) | CCA P f (mmHg) | CCA P cf: classic / narrow / none | ICA flow f (mL/s) | ICA flow cf: classic / narrow / none | ECA flow f → cf | calib. time (s) |
|---|---|---|---|---|---|---|---|---|
| 1 | 53, F | 86 → 82 | 108/66 | 104/63 / 104/63 / 103/63 | 3.83 | 3.83 / 3.83 / 3.66 | 2.25 → 2.15 | 1 |
| 2 | 65, F | 91 → 86 | 124/68 | 117/64 / 117/64 / 116/64 | 4.21 | 4.21 / 4.21 / 3.95 | 2.47 → 2.32 | 1 |
| 3 | 77, M | 91 → 86 | 118/69 | 112/65 / 112/65 / 111/65 | 3.57 | 3.57 / 3.57 / 3.36 | 2.10 → 1.97 | 1 |

Under the classic range the ICA flow is unchanged whenever both MAPs lie in 60–150 mmHg; under the narrow range (80–100 mmHg) and without autoregulation it follows pressure. Which view holds is contested (Paulson et al. 2024 vs the 2021 reanalysis), so S5 treats it as a structural uncertainty.


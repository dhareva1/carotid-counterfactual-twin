# S5: counterfactual Monte Carlo and global sensitivity

Run `mc_pilot_seed1.npz`: 40 patients × 40 draws (MICE set, SCM noise U, model assumptions θ from `configs/s5_uq.json`), factual + each intervention under the same draw. Failed runs: 0 of 24000.

Compliance calibration: 88.8% of draws reach the pulse-pressure target; 6.5% have a target below the reachable PP floor (largest compliance used), 4.7% above the ceiling (smallest compliance used).

## E3: cohort counterfactuals

Over the patients the intervention acts on (n: effect nonzero in at least one draw): median [IQR] of the per-patient median effect (counterfactual − factual).

| Intervention / horizon | n | MAP (mmHg) | ICA flow (mL/s) | ICA bed flow (mL/s) | CCA TAWSS (Pa) | ICA TAWSS (Pa) | stenosis ΔP (mmHg) | distal ICA p (mmHg) |
|---|---|---|---|---|---|---|---|---|
| bp/acute | 14 | -5.628 [-6.477, -5.358] | -0.005 [-0.023, -0.002] | -0.005 [-0.023, -0.002] | -0.023 [-0.028, -0.021] | 0.002 [-0.001, 0.003] | 0.000 [0.000, 0.000] | -5.597 [-6.460, -5.359] |
| bp/long | 14 | -5.628 [-6.476, -5.357] | -0.005 [-0.023, -0.002] | -0.005 [-0.023, -0.002] | -0.022 [-0.027, -0.020] | 0.002 [-0.001, 0.003] | 0.000 [0.000, 0.000] | -5.597 [-6.460, -5.359] |
| bmi/acute | 31 | 0.020 [0.009, 0.035] | 0.101 [0.052, 0.175] | 0.101 [0.053, 0.176] | 0.022 [0.010, 0.039] | 0.031 [0.014, 0.054] | 0.000 [0.000, 0.000] | -0.001 [-0.001, -0.000] |
| bmi/long | 31 | 0.020 [0.009, 0.035] | 0.101 [0.052, 0.175] | 0.101 [0.053, 0.176] | 0.022 [0.010, 0.039] | 0.031 [0.014, 0.054] | 0.000 [0.000, 0.000] | -0.001 [-0.001, -0.000] |
| diabetes/acute | 8 | -0.033 [-0.043, -0.028] | -0.000 [-0.000, -0.000] | -0.000 [-0.000, -0.000] | -0.037 [-0.044, -0.035] | -0.051 [-0.061, -0.049] | 0.000 [0.000, 0.000] | -0.000 [-0.000, -0.000] |
| diabetes/long | 8 | -0.035 [-0.043, -0.029] | -0.000 [-0.000, -0.000] | -0.000 [-0.000, -0.000] | -0.037 [-0.045, -0.036] | -0.052 [-0.063, -0.049] | 0.000 [0.000, 0.000] | -0.000 [-0.000, -0.000] |
| egfr/acute | 0 | – [–, –] | – [–, –] | – [–, –] | – [–, –] | – [–, –] | – [–, –] | – [–, –] |
| egfr/long | 30 | -0.000 [-0.000, -0.000] | 0.000 [0.000, 0.000] | 0.000 [0.000, 0.000] | -0.000 [-0.000, -0.000] | -0.000 [-0.001, -0.000] | 0.000 [0.000, 0.000] | 0.000 [0.000, 0.000] |
| smoking/acute | 20 | -0.027 [-0.032, -0.025] | -0.000 [-0.000, -0.000] | -0.000 [-0.000, -0.000] | -0.031 [-0.033, -0.028] | -0.043 [-0.046, -0.038] | 0.000 [0.000, 0.000] | -0.000 [-0.000, -0.000] |
| smoking/long | 20 | -0.030 [-0.034, -0.026] | -0.000 [-0.000, -0.000] | -0.000 [-0.000, -0.000] | -0.033 [-0.035, -0.029] | -0.046 [-0.049, -0.040] | 0.000 [0.000, 0.000] | 0.000 [-0.000, 0.000] |
| all/acute | 37 | -0.027 [-5.447, -0.006] | 0.033 [0.009, 0.133] | 0.033 [0.009, 0.133] | -0.017 [-0.035, 0.003] | -0.017 [-0.042, 0.019] | 0.000 [0.000, 0.000] | -0.001 [-5.415, -0.000] |
| all/long | 37 | -0.029 [-5.446, -0.007] | 0.033 [0.009, 0.133] | 0.033 [0.009, 0.133] | -0.019 [-0.038, 0.003] | -0.017 [-0.045, 0.019] | 0.000 [0.000, 0.000] | -0.001 [-5.415, -0.000] |
| no_plaque/acute | 30 | 0.000 [0.000, 0.000] | 0.000 [0.000, 0.000] | 0.000 [0.000, 0.000] | 0.000 [0.000, 0.000] | 0.000 [0.000, 0.000] | 0.000 [0.000, 0.000] | 0.000 [0.000, 0.000] |
| no_plaque/long | 30 | 0.000 [0.000, 0.000] | 0.000 [0.000, 0.000] | 0.000 [0.000, 0.000] | 0.000 [0.000, 0.000] | 0.000 [0.000, 0.000] | 0.000 [0.000, 0.000] | 0.000 [0.000, 0.000] |

By autoregulation mode (cohort median of per-patient median over the draws with that mode; affected patients):

| Intervention | Output | classic | narrow | none |
|---|---|---|---|---|
| bp/acute | ICA flow (mL/s) | -0.001 | -0.004 | -0.231 |
| bp/acute | ICA bed flow (mL/s) | -0.000 | -0.004 | -0.235 |
| bp/acute | CCA TAWSS (Pa) | -0.014 | -0.022 | -0.054 |
| all/acute | ICA flow (mL/s) | 0.075 | 0.054 | 0.010 |
| all/acute | ICA bed flow (mL/s) | 0.075 | 0.054 | 0.010 |
| all/acute | CCA TAWSS (Pa) | -0.004 | -0.018 | -0.021 |

## Factual stenosis (NASCET ≥ 30%)

6.6% of draws have a lesion that enters the 1D model (75.0% of patients in at least one draw, 0.0% in at least half).

| Quantity (draws with a lesion) | median | P5–P95 |
|---|---|---|
| NASCET | 0.38 | 0.31–0.66 |
| mean translesional ΔP (mmHg) | 0.39 | 0.10–4.54 |
| PSV (cm/s) | 91.58 | 56.49–219.96 |
| do(plaque = 0): Δ ICA bed flow (mL/s) | 0.00 | -0.00–0.25 |
| do(plaque = 0): Δ distal ICA p (mmHg) | 0.40 | 0.11–4.68 |

Inside the CFD surrogate range (geometry hull and trained Re_D): 61.9% of these draws.

## E4: per-patient uncertainty

Per patient: 90% interval of the effect over draws. Width: median of the interval width over the patients the intervention acts on. Excludes 0: share of those patients whose interval lies entirely on one side of zero.

| Intervention / horizon | Output | median width | excludes 0 |
|---|---|---|---|
| bp/acute | MAP (mmHg) | 12.791 | 93% |
| bp/acute | ICA flow (mL/s) | 0.449 | 93% |
| bp/acute | CCA TAWSS (Pa) | 0.131 | 93% |
| bmi/acute | MAP (mmHg) | 0.094 | 97% |
| bmi/acute | ICA flow (mL/s) | 0.213 | 97% |
| bmi/acute | CCA TAWSS (Pa) | 0.108 | 97% |
| diabetes/acute | MAP (mmHg) | 0.151 | 88% |
| diabetes/acute | ICA flow (mL/s) | 0.000 | 25% |
| diabetes/acute | CCA TAWSS (Pa) | 0.154 | 88% |
| smoking/acute | MAP (mmHg) | 0.072 | 100% |
| smoking/acute | ICA flow (mL/s) | 0.000 | 55% |
| smoking/acute | CCA TAWSS (Pa) | 0.067 | 100% |
| all/acute | MAP (mmHg) | 0.131 | 86% |
| all/acute | ICA flow (mL/s) | 0.341 | 59% |
| all/acute | CCA TAWSS (Pa) | 0.129 | 62% |
| no_plaque/acute | MAP (mmHg) | 0.007 | 0% |
| no_plaque/acute | ICA flow (mL/s) | 0.006 | 0% |
| no_plaque/acute | CCA TAWSS (Pa) | 0.001 | 0% |

Ranking of patients by effect: B4 (one imputation, nominal θ, U at its prior mean except the abducted cIMT residual) vs the full Monte Carlo median (Kendall τ):

| Intervention | Output | Kendall τ |
|---|---|---|
| bp/acute | MAP (mmHg) | 0.82 |
| bp/acute | ICA flow (mL/s) | 0.83 |
| bp/acute | CCA TAWSS (Pa) | 0.85 |
| all/acute | MAP (mmHg) | 0.75 |
| all/acute | ICA flow (mL/s) | 0.12 |
| all/acute | CCA TAWSS (Pa) | 0.56 |

Leaving out the flagged draws changes the cohort medians of E3 by at most 0.423 (bp/long, distal ICA p (mmHg): -5.6 → -6.02).

## S5 gate: stability

Seeds: cohort medians of independent Monte Carlo runs agree within the tolerance (Monte Carlo precision). MICE: the cohort medians from draws with MICE sets 0–9 and 10–19 differ no more than those of random half-splits of the same draws (95th percentile of 200 splits), i.e. no dependence on the imputation beyond Monte Carlo noise.

| Check | Passed | Detail |
|---|---|---|
| seeds | yes | 2 seeds × 40 draws; 0 of 98 cohort medians outside tolerance |
| MICE sets 0–9 vs 10–19 | yes | 3 of 98 differences above the random-split P95 (≤ 5% expected by chance), e.g. [('smoking/acute', 'p_mean_mmhg'), ('smoking/long', 'q_ica_mls'), ('smoking/long', 'q_bed_mls')] |

Tolerance: max(abs {'p_mean_mmhg': 0.25, 'q_ica_mls': 0.02, 'q_bed_mls': 0.02, 'cca_tawss_pa': 0.01, 'ica_tawss_pa': 0.01, 'stenosis_dp_mean_mmhg': 0.1, 'ica_out_p_mean_mmhg': 0.25}, 10% of the value). Draws per patient needed so that two seeds agree within it with about 95% probability (from the bootstrap standard error of this run): about 223.


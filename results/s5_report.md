# S5: counterfactual Monte Carlo and global sensitivity

Run `mc_full_seed20261215.npz`: 694 patients × 250 draws (MICE set, SCM noise U, model assumptions θ from `configs/s5_uq.json`), factual + each intervention under the same draw. Failed runs: 19 of 2949500.

Compliance calibration: 86.4% of draws reach the pulse-pressure target; 6.1% have a target below the reachable PP floor (largest compliance used), 7.5% above the ceiling (smallest compliance used).

## E3: cohort counterfactuals

Over the patients the intervention acts on (n: effect nonzero in at least one draw): median [IQR] of the per-patient median effect (counterfactual − factual).

| Intervention / horizon | n | MAP (mmHg) | ICA flow (mL/s) | ICA bed flow (mL/s) | CCA TAWSS (Pa) | ICA TAWSS (Pa) | stenosis ΔP (mmHg) | distal ICA p (mmHg) |
|---|---|---|---|---|---|---|---|---|
| bp/acute | 244 | -5.899 [-6.108, -5.688] | -0.008 [-0.026, -0.003] | -0.008 [-0.026, -0.003] | -0.024 [-0.026, -0.022] | 0.002 [-0.001, 0.003] | 0.000 [0.000, 0.000] | -5.882 [-6.075, -5.671] |
| bp/long | 244 | -5.899 [-6.107, -5.687] | -0.008 [-0.026, -0.003] | -0.008 [-0.026, -0.003] | -0.023 [-0.026, -0.022] | 0.002 [-0.000, 0.003] | 0.000 [0.000, 0.000] | -5.881 [-6.075, -5.671] |
| bmi/acute | 516 | 0.020 [0.010, 0.038] | 0.109 [0.054, 0.194] | 0.110 [0.055, 0.195] | 0.025 [0.012, 0.044] | 0.034 [0.016, 0.060] | 0.000 [0.000, 0.000] | -0.001 [-0.001, -0.000] |
| bmi/long | 516 | 0.020 [0.010, 0.038] | 0.109 [0.054, 0.194] | 0.110 [0.055, 0.195] | 0.025 [0.012, 0.044] | 0.034 [0.016, 0.060] | 0.000 [0.000, 0.000] | -0.001 [-0.001, -0.000] |
| diabetes/acute | 93 | -0.036 [-0.040, -0.032] | -0.000 [-0.000, -0.000] | -0.000 [-0.000, -0.000] | -0.042 [-0.046, -0.037] | -0.058 [-0.063, -0.051] | 0.000 [0.000, 0.000] | -0.000 [-0.000, -0.000] |
| diabetes/long | 93 | -0.037 [-0.041, -0.032] | -0.000 [-0.000, -0.000] | -0.000 [-0.000, -0.000] | -0.042 [-0.046, -0.037] | -0.059 [-0.064, -0.051] | 0.000 [0.000, 0.000] | -0.000 [-0.000, -0.000] |
| egfr/acute | 0 | – [–, –] | – [–, –] | – [–, –] | – [–, –] | – [–, –] | – [–, –] | – [–, –] |
| egfr/long | 436 | -0.000 [-0.001, -0.000] | 0.000 [0.000, 0.000] | 0.000 [0.000, 0.000] | -0.000 [-0.001, -0.000] | -0.000 [-0.001, -0.000] | 0.000 [0.000, 0.000] | 0.000 [0.000, 0.000] |
| smoking/acute | 262 | -0.026 [-0.030, -0.023] | -0.000 [-0.000, -0.000] | -0.000 [-0.000, -0.000] | -0.030 [-0.033, -0.027] | -0.042 [-0.045, -0.038] | 0.000 [0.000, 0.000] | -0.000 [-0.000, -0.000] |
| smoking/long | 262 | -0.029 [-0.033, -0.025] | -0.000 [-0.000, -0.000] | -0.000 [-0.000, -0.000] | -0.032 [-0.035, -0.029] | -0.044 [-0.048, -0.040] | 0.000 [0.000, 0.000] | 0.000 [0.000, 0.000] |
| all/acute | 608 | -0.026 [-5.791, 0.008] | 0.060 [0.011, 0.137] | 0.060 [0.011, 0.137] | -0.004 [-0.027, 0.019] | 0.005 [-0.030, 0.030] | 0.000 [0.000, 0.000] | -0.001 [-5.782, -0.000] |
| all/long | 658 | -0.023 [-5.745, 0.005] | 0.049 [0.003, 0.129] | 0.049 [0.003, 0.130] | -0.001 [-0.026, 0.016] | 0.002 [-0.028, 0.028] | 0.000 [0.000, 0.000] | -0.001 [-5.744, -0.000] |
| bp_target/acute | 244 | -1.181 [-1.566, -0.858] | -0.000 [-0.000, -0.000] | -0.000 [-0.000, -0.000] | -0.003 [-0.004, -0.002] | 0.000 [0.000, 0.000] | 0.000 [0.000, 0.000] | -1.178 [-1.564, -0.854] |
| bp_target/long | 244 | -1.181 [-1.566, -0.858] | -0.000 [-0.000, -0.000] | -0.000 [-0.000, -0.000] | -0.003 [-0.004, -0.002] | 0.000 [0.000, 0.000] | 0.000 [0.000, 0.000] | -1.178 [-1.564, -0.854] |
| no_plaque/acute | 650 | 0.000 [0.000, 0.000] | 0.000 [0.000, 0.000] | 0.000 [0.000, 0.000] | 0.000 [0.000, 0.000] | 0.000 [0.000, 0.000] | 0.000 [0.000, 0.000] | 0.000 [0.000, 0.000] |
| no_plaque/long | 650 | 0.000 [0.000, 0.000] | 0.000 [0.000, 0.000] | 0.000 [0.000, 0.000] | 0.000 [0.000, 0.000] | 0.000 [0.000, 0.000] | 0.000 [0.000, 0.000] | 0.000 [0.000, 0.000] |

## E3 against the baselines (ablations)

Each baseline removes one component: B1 prescribed inflow without autoregulation or collateral, Young–Tsai loss; B2 Young–Tsai loss instead of the CFD surrogate; B3 interventions as parameter substitution without abduction; B4 one imputation, nominal θ. B1–B3 rerun the first 50 draws of the full run (same MICE set, U and θ); B4 is compared with the full median over all draws. Cell: cohort median of the per-patient median effect, full → baseline, over the patients either acts on; * Holm-adjusted Wilcoxon signed-rank p < 0.05 over all 300 tests.

**B1**

| Intervention / horizon | n | MAP (mmHg) | ICA flow (mL/s) | ICA bed flow (mL/s) | CCA TAWSS (Pa) | stenosis ΔP (mmHg) |
|---|---|---|---|---|---|---|
| bp/acute | 244 | -5.942 → -5.912* | -0.014 → -0.000* | -0.014 → -0.000* | -0.024 → 0.008* | 0.000 → 0.000 |
| bp/long | 244 | -5.942 → -5.911* | -0.014 → -0.000* | -0.014 → -0.000* | -0.023 → 0.008* | 0.000 → 0.000 |
| bmi/acute | 516 | 0.020 → 0.020* | 0.104 → 0.106* | 0.105 → 0.106* | 0.024 → 0.024* | 0.000 → 0.000 |
| bmi/long | 516 | 0.020 → 0.020* | 0.104 → 0.106* | 0.105 → 0.106* | 0.024 → 0.024* | 0.000 → 0.000 |
| diabetes/acute | 93 | -0.035 → -0.035 | -0.000 → -0.000* | -0.000 → -0.000* | -0.040 → -0.040 | 0.000 → 0.000 |
| diabetes/long | 93 | -0.035 → -0.035 | -0.000 → -0.000* | -0.000 → -0.000* | -0.040 → -0.040 | 0.000 → 0.000 |
| egfr/acute | 0 | – → – | – → – | – → – | – → – | – → – |
| egfr/long | 436 | -0.000 → -0.000* | 0.000 → 0.000 | 0.000 → 0.000* | -0.000 → -0.000* | 0.000 → 0.000 |
| smoking/acute | 262 | -0.026 → -0.026 | -0.000 → -0.000* | -0.000 → -0.000* | -0.029 → -0.029* | 0.000 → 0.000 |
| smoking/long | 262 | -0.028 → -0.028* | -0.000 → -0.000* | -0.000 → -0.000* | -0.031 → -0.031* | 0.000 → 0.000 |
| all/acute | 608 | -0.025 → -0.025* | 0.060 → 0.091* | 0.060 → 0.091* | -0.004 → 0.009* | 0.000 → 0.000 |
| all/long | 658 | -0.022 → -0.022* | 0.049 → 0.079* | 0.049 → 0.079* | -0.001 → 0.006* | 0.000 → 0.000 |
| bp_target/acute | 244 | -1.165 → -1.153* | -0.000 → 0.000* | -0.000 → 0.000* | -0.003 → 0.001* | 0.000 → 0.000 |
| bp_target/long | 244 | -1.165 → -1.153* | -0.000 → 0.000* | -0.000 → 0.000* | -0.003 → 0.001* | 0.000 → 0.000 |
| no_plaque/acute | 483 | 0.000 → 0.000 | 0.000 → 0.000 | 0.000 → 0.000 | 0.000 → 0.000 | 0.000 → 0.000 |
| no_plaque/long | 483 | 0.000 → 0.000 | 0.000 → 0.000 | 0.000 → 0.000 | 0.000 → 0.000 | 0.000 → 0.000 |

**B2**

| Intervention / horizon | n | MAP (mmHg) | ICA flow (mL/s) | ICA bed flow (mL/s) | CCA TAWSS (Pa) | stenosis ΔP (mmHg) |
|---|---|---|---|---|---|---|
| bp/acute | 244 | -5.942 → -5.937 | -0.014 → -0.015 | -0.014 → -0.015 | -0.024 → -0.024 | 0.000 → 0.000 |
| bp/long | 244 | -5.942 → -5.938 | -0.014 → -0.015 | -0.014 → -0.015 | -0.023 → -0.023 | 0.000 → 0.000 |
| bmi/acute | 516 | 0.020 → 0.020* | 0.104 → 0.104* | 0.105 → 0.104* | 0.024 → 0.024* | 0.000 → 0.000 |
| bmi/long | 516 | 0.020 → 0.020* | 0.104 → 0.104* | 0.105 → 0.104* | 0.024 → 0.024* | 0.000 → 0.000 |
| diabetes/acute | 93 | -0.035 → -0.035 | -0.000 → -0.000* | -0.000 → -0.000 | -0.040 → -0.040* | 0.000 → 0.000 |
| diabetes/long | 93 | -0.035 → -0.035 | -0.000 → -0.000* | -0.000 → -0.000* | -0.040 → -0.040* | 0.000 → 0.000 |
| egfr/acute | 0 | – → – | – → – | – → – | – → – | – → – |
| egfr/long | 436 | -0.000 → -0.000* | 0.000 → 0.000 | 0.000 → 0.000 | -0.000 → -0.000* | 0.000 → 0.000 |
| smoking/acute | 262 | -0.026 → -0.026* | -0.000 → -0.000* | -0.000 → -0.000 | -0.029 → -0.029* | 0.000 → 0.000 |
| smoking/long | 262 | -0.028 → -0.028 | -0.000 → -0.000* | -0.000 → -0.000* | -0.031 → -0.031* | 0.000 → 0.000 |
| all/acute | 608 | -0.025 → -0.025 | 0.060 → 0.059 | 0.060 → 0.060 | -0.004 → -0.004 | 0.000 → 0.000 |
| all/long | 658 | -0.022 → -0.022 | 0.049 → 0.049 | 0.049 → 0.049 | -0.001 → -0.001 | 0.000 → 0.000 |
| bp_target/acute | 244 | -1.165 → -1.165 | -0.000 → -0.000* | -0.000 → -0.000* | -0.003 → -0.003 | 0.000 → 0.000 |
| bp_target/long | 244 | -1.165 → -1.165 | -0.000 → -0.000* | -0.000 → -0.000* | -0.003 → -0.003 | 0.000 → 0.000 |
| no_plaque/acute | 483 | 0.000 → 0.000 | 0.000 → 0.000 | 0.000 → 0.000 | 0.000 → 0.000 | 0.000 → 0.000 |
| no_plaque/long | 483 | 0.000 → 0.000 | 0.000 → 0.000 | 0.000 → 0.000 | 0.000 → 0.000 | 0.000 → 0.000 |

**B3**

| Intervention / horizon | n | MAP (mmHg) | ICA flow (mL/s) | ICA bed flow (mL/s) | CCA TAWSS (Pa) | stenosis ΔP (mmHg) |
|---|---|---|---|---|---|---|
| bp/acute | 244 | -5.942 → -5.963 | -0.014 → -0.001* | -0.014 → -0.001* | -0.024 → -0.014* | 0.000 → 0.000 |
| bp/long | 244 | -5.942 → -5.964 | -0.014 → -0.001* | -0.014 → -0.001* | -0.023 → -0.013* | 0.000 → 0.000 |
| bmi/acute | 516 | 0.020 → 0.022 | 0.104 → 0.133 | 0.105 → 0.133 | 0.024 → 0.027 | 0.000 → 0.000 |
| bmi/long | 516 | 0.020 → 0.022 | 0.104 → 0.133 | 0.105 → 0.133 | 0.024 → 0.027 | 0.000 → 0.000 |
| diabetes/acute | 93 | -0.035 → -0.033 | -0.000 → -0.000 | -0.000 → -0.000 | -0.040 → -0.041 | 0.000 → 0.000 |
| diabetes/long | 93 | -0.035 → -0.035 | -0.000 → -0.000 | -0.000 → -0.000 | -0.040 → -0.041 | 0.000 → 0.000 |
| egfr/acute | 0 | – → – | – → – | – → – | – → – | – → – |
| egfr/long | 436 | -0.000 → 0.000 | 0.000 → 0.000 | 0.000 → 0.000 | -0.000 → 0.000 | 0.000 → 0.000 |
| smoking/acute | 262 | -0.026 → -0.021* | -0.000 → -0.000* | -0.000 → -0.000* | -0.029 → -0.025* | 0.000 → 0.000 |
| smoking/long | 262 | -0.028 → -0.021* | -0.000 → -0.000 | -0.000 → -0.000 | -0.031 → -0.026* | 0.000 → 0.000 |
| all/acute | 608 | -0.025 → -0.026 | 0.060 → 0.074 | 0.060 → 0.075 | -0.004 → -0.001* | 0.000 → 0.000 |
| all/long | 658 | -0.022 → -0.020 | 0.049 → 0.054 | 0.049 → 0.054 | -0.001 → -0.001* | 0.000 → 0.000 |
| bp_target/acute | 244 | -1.165 → -1.165 | -0.000 → -0.000 | -0.000 → -0.000 | -0.003 → -0.003 | 0.000 → 0.000 |
| bp_target/long | 244 | -1.165 → -1.165 | -0.000 → -0.000 | -0.000 → -0.000 | -0.003 → -0.003 | 0.000 → 0.000 |
| no_plaque/acute | 483 | 0.000 → 0.000 | 0.000 → 0.000 | 0.000 → 0.000 | 0.000 → 0.000 | 0.000 → 0.000 |
| no_plaque/long | 483 | 0.000 → 0.000 | 0.000 → 0.000 | 0.000 → 0.000 | 0.000 → 0.000 | 0.000 → 0.000 |

**B4**

| Intervention / horizon | n | MAP (mmHg) | ICA flow (mL/s) | ICA bed flow (mL/s) | CCA TAWSS (Pa) | stenosis ΔP (mmHg) |
|---|---|---|---|---|---|---|
| bp/acute | 244 | -5.899 → -5.682* | -0.008 → -0.001* | -0.008 → -0.001* | -0.024 → -0.023* | 0.000 → 0.000 |
| bp/long | 244 | -5.899 → -5.681* | -0.008 → -0.001* | -0.008 → -0.001* | -0.023 → -0.022* | 0.000 → 0.000 |
| bmi/acute | 516 | 0.020 → 0.000* | 0.109 → 0.000* | 0.110 → 0.000* | 0.025 → 0.000* | 0.000 → 0.000 |
| bmi/long | 516 | 0.020 → 0.000* | 0.109 → 0.000* | 0.110 → 0.000* | 0.025 → 0.000* | 0.000 → 0.000 |
| diabetes/acute | 93 | -0.036 → 0.000* | -0.000 → 0.000* | -0.000 → 0.000* | -0.042 → 0.000* | 0.000 → 0.000 |
| diabetes/long | 93 | -0.037 → -0.001* | -0.000 → 0.000* | -0.000 → 0.000* | -0.042 → -0.001* | 0.000 → 0.000 |
| egfr/acute | 0 | – → – | – → – | – → – | – → – | – → – |
| egfr/long | 436 | -0.000 → -0.001* | 0.000 → 0.000 | 0.000 → 0.000 | -0.000 → -0.001* | 0.000 → 0.000 |
| smoking/acute | 262 | -0.026 → -0.044* | -0.000 → -0.000* | -0.000 → -0.000* | -0.030 → -0.050* | 0.000 → 0.000 |
| smoking/long | 262 | -0.029 → -0.047* | -0.000 → -0.000* | -0.000 → -0.000* | -0.032 → -0.053* | 0.000 → 0.000 |
| all/acute | 608 | -0.026 → -0.049 | 0.060 → -0.000* | 0.060 → -0.000* | -0.004 → -0.025* | 0.000 → 0.000 |
| all/long | 658 | -0.023 → -0.051 | 0.049 → -0.000* | 0.049 → -0.000* | -0.001 → -0.024* | 0.000 → 0.000 |
| bp_target/acute | 244 | -1.181 → -0.501* | -0.000 → -0.000* | -0.000 → -0.000* | -0.003 → -0.002* | 0.000 → 0.000 |
| bp_target/long | 244 | -1.181 → -0.501* | -0.000 → -0.000* | -0.000 → -0.000* | -0.003 → -0.002* | 0.000 → 0.000 |
| no_plaque/acute | 650 | 0.000 → 0.000 | 0.000 → 0.000 | 0.000 → 0.000 | 0.000 → 0.000 | 0.000 → 0.000 |
| no_plaque/long | 650 | 0.000 → 0.000 | 0.000 → 0.000 | 0.000 → 0.000 | 0.000 → 0.000 | 0.000 → 0.000 |

By autoregulation mode (cohort median of per-patient median over the draws with that mode; affected patients):

| Intervention | Output | classic | narrow | none |
|---|---|---|---|---|
| bp/acute | ICA flow (mL/s) | -0.001 | -0.012 | -0.248 |
| bp/acute | ICA bed flow (mL/s) | -0.001 | -0.012 | -0.249 |
| bp/acute | CCA TAWSS (Pa) | -0.013 | -0.020 | -0.051 |
| all/acute | ICA flow (mL/s) | 0.091 | 0.068 | 0.020 |
| all/acute | ICA bed flow (mL/s) | 0.092 | 0.068 | 0.020 |
| all/acute | CCA TAWSS (Pa) | 0.002 | -0.003 | -0.014 |

## Factual stenosis (NASCET ≥ 30%)

5.9% of draws have a lesion that enters the 1D model (93.7% of patients in at least one draw, 0.0% in at least half).

| Quantity (draws with a lesion) | median | P5–P95 |
|---|---|---|
| NASCET | 0.39 | 0.31–0.63 |
| mean translesional ΔP (mmHg) | 0.44 | 0.09–4.64 |
| PSV (cm/s) | 105.42 | 50.59–237.85 |
| do(plaque = 0): Δ ICA bed flow (mL/s) | 0.01 | -0.00–0.16 |
| do(plaque = 0): Δ distal ICA p (mmHg) | 0.45 | 0.09–4.79 |

Inside the CFD surrogate range (geometry hull and trained Re_D): 100.0% of these draws.

## E4: per-patient uncertainty

Per patient: 90% interval of the effect over draws. Width: median of the interval width over the patients the intervention acts on. Excludes 0: share of those patients whose interval lies entirely on one side of zero.

| Intervention / horizon | Output | median width | excludes 0 |
|---|---|---|---|
| bp/acute | MAP (mmHg) | 14.542 | 99% |
| bp/acute | ICA flow (mL/s) | 0.499 | 99% |
| bp/acute | CCA TAWSS (Pa) | 0.145 | 99% |
| bmi/acute | MAP (mmHg) | 0.099 | 97% |
| bmi/acute | ICA flow (mL/s) | 0.221 | 100% |
| bmi/acute | CCA TAWSS (Pa) | 0.099 | 100% |
| diabetes/acute | MAP (mmHg) | 0.165 | 98% |
| diabetes/acute | ICA flow (mL/s) | 0.000 | 41% |
| diabetes/acute | CCA TAWSS (Pa) | 0.171 | 98% |
| smoking/acute | MAP (mmHg) | 0.078 | 100% |
| smoking/acute | ICA flow (mL/s) | 0.000 | 66% |
| smoking/acute | CCA TAWSS (Pa) | 0.074 | 100% |
| all/acute | MAP (mmHg) | 0.189 | 85% |
| all/acute | ICA flow (mL/s) | 0.387 | 64% |
| all/acute | CCA TAWSS (Pa) | 0.147 | 59% |
| bp_target/acute | MAP (mmHg) | 18.627 | 0% |
| bp_target/acute | ICA flow (mL/s) | 0.506 | 0% |
| bp_target/acute | CCA TAWSS (Pa) | 0.130 | 0% |
| no_plaque/acute | MAP (mmHg) | 0.000 | 0% |
| no_plaque/acute | ICA flow (mL/s) | 0.000 | 0% |
| no_plaque/acute | CCA TAWSS (Pa) | 0.000 | 0% |

Ranking of patients by effect: B4 (one imputation, nominal θ, U at its prior mean except the abducted cIMT residual) vs the full Monte Carlo median (Kendall τ):

| Intervention | Output | Kendall τ |
|---|---|---|
| bp/acute | MAP (mmHg) | 0.80 |
| bp/acute | ICA flow (mL/s) | 0.80 |
| bp/acute | CCA TAWSS (Pa) | 0.90 |
| all/acute | MAP (mmHg) | 0.68 |
| all/acute | ICA flow (mL/s) | 0.08 |
| all/acute | CCA TAWSS (Pa) | 0.47 |

## E5: global sensitivity (Sobol)

Saltelli design, n = 128 (57344 patient runs), 32 patients with fixed U (enriched with lesions), outputs = cohort means over them. Total-order index S_T [90% bootstrap CI]; **bold**: S_T ≥ 0.1 (priority for measurement).

| Factor | d[bp] q_ica_mls | d[bp] cca_tawss_pa | d[bp] stenosis_dp_mean_mmhg | d[bp] p_mean_mmhg | d[all] q_ica_mls | d[all] cca_tawss_pa | d[all] stenosis_dp_mean_mmhg | d[all] p_mean_mmhg | d[no_plaque] q_ica_mls | d[no_plaque] cca_tawss_pa | d[no_plaque] stenosis_dp_mean_mmhg | d[no_plaque] p_mean_mmhg | factual stenosis_dp_mean_mmhg | factual q_ica_mls |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| autoregulation | **1.03 [0.88, 1.18]** | **0.65 [0.53, 0.79]** | **1.08 [0.85, 1.37]** | 0.00 [0.00, 0.00] | **0.39 [0.32, 0.47]** | 0.10 [0.08, 0.13] | **0.65 [0.51, 0.84]** | 0.00 [0.00, 0.00] | 0.02 [0.01, 0.03] | 0.02 [0.01, 0.03] | 0.01 [0.01, 0.01] | 0.01 [0.01, 0.02] | 0.01 [0.01, 0.01] | 0.02 [0.01, 0.03] |
| pp_amplification | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.01] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] |
| gamma_profile | 0.00 [0.00, 0.00] | **0.68 [0.56, 0.82]** | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | **0.41 [0.32, 0.53]** | 0.00 [0.00, 0.00] | 0.01 [0.01, 0.02] | 0.00 [0.00, 0.00] | **0.60 [0.49, 0.79]** | 0.00 [0.00, 0.00] | **0.76 [0.60, 1.00]** | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] |
| stump_index | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.04 [0.02, 0.08] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.01 [0.01, 0.02] | 0.00 [0.00, 0.00] | **0.88 [0.62, 1.04]** | **0.76 [0.57, 0.97]** | **0.21 [0.15, 0.32]** | **0.58 [0.42, 0.77]** | **0.21 [0.15, 0.32]** | **0.84 [0.59, 1.00]** |
| length_ratio | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.01 [0.01, 0.01] | 0.00 [0.00, 0.00] | 0.01 [0.01, 0.02] | 0.01 [0.01, 0.02] | **0.16 [0.12, 0.20]** | 0.02 [0.01, 0.02] | **0.16 [0.12, 0.20]** | 0.01 [0.01, 0.02] |
| loss_scale | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.01] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.01 [0.01, 0.01] | 0.01 [0.00, 0.01] | 0.08 [0.07, 0.10] | 0.02 [0.02, 0.03] | 0.08 [0.07, 0.10] | 0.01 [0.01, 0.01] |
| ku | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] |
| b_imt | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.01 [0.01, 0.01] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.01] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.02 [0.02, 0.04] | 0.01 [0.01, 0.02] | 0.02 [0.02, 0.04] | 0.00 [0.00, 0.00] |
| viscosity_diabetes | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | **0.29 [0.23, 0.38]** | 0.00 [0.00, 0.00] | 0.01 [0.01, 0.01] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] |
| q_bmi_per_unit | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | **0.61 [0.51, 0.73]** | **0.40 [0.31, 0.52]** | **0.27 [0.22, 0.37]** | 0.01 [0.01, 0.02] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.01] | 0.00 [0.00, 0.00] | 0.01 [0.00, 0.01] |
| wall_age_per_decade | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.03 [0.01, 0.04] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] |
| mice_set | 0.01 [0.00, 0.01] | 0.02 [0.01, 0.02] | **0.15 [0.10, 0.24]** | **0.98 [0.82, 1.12]** | 0.01 [0.01, 0.01] | 0.01 [0.01, 0.01] | **0.19 [0.14, 0.24]** | **0.96 [0.80, 1.11]** | 0.01 [0.01, 0.02] | 0.01 [0.00, 0.01] | **0.38 [0.31, 0.46]** | 0.06 [0.03, 0.08] | **0.38 [0.31, 0.46]** | 0.03 [0.02, 0.05] |

Leaving out the flagged draws changes the cohort medians of E3 by at most 0.0886 (bp/acute, MAP (mmHg): -5.9 → -5.99).

Leaving out the 2 patients with nearly all clinical variables imputed (S1b) changes the cohort medians of E3 by at most 0.01 (bp_target/long, distal ICA p (mmHg): -1.18 → -1.19).

## S5 gate: stability

Seeds: cohort medians of independent Monte Carlo runs agree within the tolerance (Monte Carlo precision). MICE: the cohort medians from draws with MICE sets 0–9 and 10–19 differ no more than those of random half-splits of the same draws (95th percentile of 200 splits). Each comparison exceeds that percentile with probability 0.05 under no imputation effect; the check fails if the number of exceedances is improbable under that rate (one-sided binomial p < 0.05; the comparisons share draws, so this is approximate).

| Check | Passed | Detail |
|---|---|---|
| seeds | yes | 2 seeds × 250 draws; 0 of 112 cohort medians outside tolerance |
| MICE sets 0–9 vs 10–19 | yes | 7 of 105 differences above the random-split P95 (5.2 expected by chance); one-sided binomial P(≥ 7) = 0.27, e.g. [('diabetes/acute', 'cca_tawss_pa'), ('diabetes/long', 'cca_tawss_pa'), ('diabetes/long', 'ica_tawss_pa')] |

Tolerance: max(abs {'p_mean_mmhg': 0.25, 'q_ica_mls': 0.02, 'q_bed_mls': 0.02, 'cca_tawss_pa': 0.01, 'ica_tawss_pa': 0.01, 'stenosis_dp_mean_mmhg': 0.1, 'ica_out_p_mean_mmhg': 0.25}, 10% of the value). Draws per patient needed so that two seeds agree within it with about 95% probability (from the bootstrap standard error of this run): about 76.


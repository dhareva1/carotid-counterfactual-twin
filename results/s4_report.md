# S4: stenosis loss surrogate from the steady CFD sweep

230 runs: 230 used (188 with all residuals < 1e-5, 42 stopped at a residual floor < 3e-05; continuing three of those 3000 iterations changed the loss by at most 0.04%), 0 rejected, 0 failed. 40 geometries with at least 3 flow levels.

## Per-geometry fit of the Young–Tsai form

| NASCET | Ls/D | Re_D range | Re_t range | Kv | Kt | max rel. error over its flows | Young–Tsai Kv (Kt = 1.52) |
|---|---|---|---|---|---|---|---|
| 0.30 | 1.00 | 300–1200 | 429–1714 | 0.0 | 0.901 | 18.3% | 263.6 |
| 0.30 | 2.50 | 300–1200 | 429–1714 | 10.9 | 1.110 | 8.4% | 429.6 |
| 0.30 | 4.00 | 282–1200 | 404–1714 | 64.6 | 1.223 | 6.9% | 595.5 |
| 0.30 | 1.41 | 300–1200 | 430–1719 | 0.0 | 0.952 | 13.5% | 312.1 |
| 0.34 | 2.59 | 268–1200 | 404–1813 | 22.9 | 1.113 | 8.4% | 538.9 |
| 0.35 | 3.28 | 233–1200 | 358–1845 | 77.4 | 1.120 | 7.3% | 677.1 |
| 0.37 | 2.22 | 240–1200 | 378–1893 | 18.5 | 1.091 | 8.6% | 571.1 |
| 0.39 | 3.73 | 179–1200 | 292–1958 | 161.2 | 1.099 | 6.4% | 930.9 |
| 0.41 | 1.90 | 197–1200 | 334–2029 | 27.9 | 1.081 | 8.4% | 666.2 |
| 0.43 | 1.11 | 190–1200 | 336–2121 | 0.0 | 1.106 | 9.2% | 578.1 |
| 0.44 | 3.02 | 146–1200 | 260–2129 | 185.6 | 1.065 | 6.7% | 1086.8 |
| 0.47 | 1.67 | 142–1200 | 269–2272 | 81.0 | 1.083 | 7.3% | 925.0 |
| 0.48 | 2.85 | 116–1200 | 222–2302 | 262.9 | 1.055 | 6.0% | 1394.6 |
| 0.50 | 3.54 | 92–1200 | 184–2398 | 426.6 | 1.056 | 4.6% | 1916.9 |
| 0.53 | 2.48 | 90–1200 | 189–2531 | 349.6 | 1.051 | 5.3% | 1794.4 |
| 0.55 | 3.85 | 63–1200 | 139–2648 | 703.8 | 1.056 | 2.9% | 2988.3 |
| 0.56 | 2.01 | 77–1200 | 175–2719 | 379.2 | 1.059 | 5.0% | 2020.9 |
| 0.57 | 1.23 | 80–1200 | 188–2822 | 235.7 | 1.126 | 5.2% | 1681.7 |
| 0.60 | 1.00 | 70–1200 | 176–3000 | 253.5 | 1.171 | 4.6% | 1857.5 |
| 0.60 | 4.00 | 40–1200 | 101–3000 | 1151.2 | 1.057 | 2.2% | 4970.0 |
| 0.61 | 3.13 | 44–1198 | 112–3040 | 959.0 | 1.053 | 1.8% | 4310.1 |
| 0.62 | 3.47 | 38–1123 | 100–2917 | 1145.4 | 1.058 | 1.7% | 5121.5 |
| 0.64 | 2.40 | 37–962 | 103–2689 | 1048.6 | 1.061 | 1.3% | 5023.8 |
| 0.66 | 1.59 | 36–841 | 108–2508 | 919.8 | 1.088 | 1.7% | 4724.2 |
| 0.67 | 2.78 | 25–986 | 77–3009 | 1624.7 | 1.055 | 2.3% | 7877.8 |
| 0.69 | 1.30 | 31–707 | 100–2280 | 1031.4 | 1.116 | 1.2% | 5483.1 |
| 0.72 | 3.21 | 13–676 | 47–2431 | 3124.8 | 1.071 | 2.9% | 16654.4 |
| 0.74 | 3.93 | 9–577 | 33–2218 | 4729.4 | 1.081 | 3.1% | 25733.3 |
| 0.75 | 2.08 | 12–528 | 47–2133 | 3136.9 | 1.080 | 2.4% | 18118.0 |
| 0.77 | 3.35 | 6–423 | 25–1878 | 6604.3 | 1.087 | 3.1% | 39253.8 |
| 0.79 | 2.28 | 6–360 | 28–1731 | 6002.2 | 1.091 | 2.9% | 38285.9 |
| 0.81 | 1.47 | 6–314 | 32–1613 | 5161.9 | 1.109 | 2.8% | 34269.5 |
| 0.84 | 2.66 | 2–200 | 13–1265 | 17537.7 | 1.104 | 3.7% | 126115.8 |
| 0.86 | 1.04 | 2–157 | 18–1119 | 11602.7 | 1.142 | 3.7% | 89827.9 |
| 0.86 | 2.95 | 2–148 | 15–1072 | 30708.4 | 1.119 | 3.6% | 238603.8 |
| 0.89 | 3.67 | 2–90 | 18–817 | 79893.8 | 1.142 | 4.4% | 700115.7 |
| 0.91 | 1.82 | 2–58 | 23–657 | 85902.9 | 1.161 | 2.1% | 879522.3 |
| 0.92 | 1.00 | 2–48 | 25–604 | 72385.9 | 1.175 | 2.6% | 750937.5 |
| 0.92 | 2.50 | 2–46 | 25–578 | 160207.0 | 1.170 | 2.7% | 1723593.8 |
| 0.92 | 4.00 | 2–46 | 25–578 | 257875.3 | 1.144 | 4.4% | 2696250.0 |

## Gate

Rule: |error| ≤ 133.3 Pa (1 mmHg) + 5% of ΔP for at least 95% of the leave-one-geometry-out (LOGO) predictions: all runs of each held-out geometry, predicted from the other 39. The 1 mmHg floor is the unit in which clinical pressures are reported and far below the accuracy required of blood-pressure devices (mean difference ≤ 5 mmHg, ISO 81060-2); the 5% term is above the CFD discretisation error (GCI < 0.6%) and close to the RANS-vs-LES difference.

| Model | within tolerance | worst error / tolerance | |error| median | P90 | max | relative median | P90 | gate |
|---|---|---|---|---|---|---|---|---|
| Surrogate: per-geometry Kv, Kt + cubic RBF (primary) | 100.0% | 0.67 | 8 Pa | 138 Pa | 409 Pa | 1.9% | 6.3% | passed |
| Parametric: global Young–Tsai-form fit | 87.4% | 3.24 | 24 Pa | 646 Pa | 2781 Pa | 7.1% | 18.2% | not met |

The primary surrogate interpolates Kv/r² and Kt of the CFD geometries with a cubic radial basis function (linear polynomial, smoothing 1e-3) in (ln A0/A1, (Ls/D)/3), `carotwin.stenosis.StenosisSurrogate`. Trained range: NASCET 0.30–0.92, Ls/D 1.00–4.00.

## Parametric form across geometries

Kv = r² (a Ls/D + b D1/D0), Kt = t0 + t1 ln r + t2 Ls/D (r = A0/A1), one weighted least-squares fit to all runs:

| | a | b | t0 | t1 | t2 |
|---|---|---|---|---|---|
| CFD fit | 2.45 | 16.9 | 0.756 | 0.0596 | 0.0779 |
| Young & Tsai (1973) | 26.6 | 52.5 | 1.52 | 0 | 0 |

Relative error on the CFD pressure loss; LOGO = leave one geometry out, all runs of the held-out geometry:

| Model | median | 90th percentile | max |
|---|---|---|---|
| CFD surrogate, in sample | 6.9% | 17.4% | 42.2% |
| CFD surrogate (LOGO) | 7.1% | 18.2% | 49.4% |
| Young–Tsai, literature coefficients | 138.3% | 436.0% | 814.9% |

## Peak axial velocity

u_max / U_t = 2.389 + -0.162 ln(Re_t) + -0.069 s; median relative error 4.1%, max 18.8% (U_t = Q / A1).

## Viscous-limit check

Runs with Re_D ≤ 3: CFD loss over the lubrication-theory loss 8μQ/π ∫(R⁻⁴ − R0⁻⁴)dx (taper = (R0 − Rt) / (Ls/2)). The ratio must tend to 1 from above as the taper and Re_t go to 0.

| NASCET | Ls/D | Re_t | taper | CFD (Pa) | lubrication (Pa) | ratio |
|---|---|---|---|---|---|---|
| 0.92 | 4.00 | 25 | 0.23 | 255.34 | 248.35 | 1.028 |
| 0.89 | 3.67 | 18 | 0.24 | 78.18 | 75.77 | 1.032 |
| 0.86 | 2.95 | 15 | 0.29 | 29.88 | 28.52 | 1.047 |
| 0.84 | 2.66 | 13 | 0.32 | 16.96 | 16.02 | 1.058 |
| 0.92 | 2.50 | 25 | 0.37 | 165.47 | 155.22 | 1.066 |
| 0.91 | 1.82 | 23 | 0.50 | 90.56 | 81.10 | 1.117 |
| 0.86 | 1.04 | 18 | 0.83 | 15.89 | 11.70 | 1.358 |
| 0.92 | 1.00 | 25 | 0.92 | 84.54 | 62.09 | 1.362 |

## Pulsatile runs: inertance Ku

URANS (k-ω SST) on the wedge, Womersley inflow with the Boileau et al. (2015) carotid waveform, last complete cycle. Excess loss = CFD drop between the stations minus the analytic Womersley drop of the unobstructed tube. Errors are RMS over the cycle relative to the RMS excess loss.

Tube check (no stenosis, mean Re 300, 4 cycles): RMS of CFD minus Womersley drop 5.76 Pa, against an RMS tube drop of 208.9 Pa; cycle-to-cycle change 4.45 Pa.

| NASCET | Ls/D | mean Re | RMS loss (Pa) | Ku | Ku, previous cycle | Ku (Kv, Kt, Ku free) | inertial share | error Ku = 0 | error fitted Ku | error Ku = 1.2 | cycle change (Pa) | accepted |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.41 | 1.90 | 300 | 153 | 0.66 | 0.65 | 0.66 | 5% | 12.9% | 11.9% | 12.6% | 2.0 | yes |
| 0.50 | 3.54 | 300 | 462 | 0.48 | 0.48 | 0.48 | 2% | 5.0% | 4.5% | 5.6% | 0.0 | yes |
| 0.57 | 1.23 | 300 | 1055 | -0.56 | -0.56 | -0.56 | 0% | 1.6% | 1.6% | 2.0% | 1.2 | yes |
| 0.64 | 2.40 | 300 | 2306 | 0.58 | 0.58 | 0.59 | 0% | 0.9% | 0.9% | 1.0% | 0.0 | yes |
| 0.69 | 1.30 | 300 | 4458 | 0.73 | 0.73 | 0.73 | 0% | 1.1% | 1.1% | 1.1% | 0.0 | yes |
| 0.72 | 3.21 | 227 | 4147 | 1.64 | 1.64 | 1.64 | 1% | 1.2% | 1.0% | 1.0% | 0.0 | yes |
| 0.75 | 2.08 | 180 | 4296 | 1.82 | 1.82 | 1.82 | 0% | 0.9% | 0.9% | 0.9% | 0.0 | yes |
| 0.79 | 2.28 | 118 | 4023 | 2.81 | 2.81 | 2.82 | 0% | 1.1% | 1.0% | 1.0% | 0.6 | yes |

Accepted: cycle change <= 5% of the RMS loss and fit error <= 20%. Pooled Ku = median of the 8 accepted runs: 0.69 (weighted by inertial share: 0.75); Young & Tsai (1973): 1.2.


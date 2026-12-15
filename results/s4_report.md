# S4: stenosis loss surrogate from the steady CFD sweep

160 runs: 160 used (139 with all residuals < 1e-5, 21 stopped at a residual floor < 3e-05; continuing three of those 3000 iterations changed the loss by at most 0.04%), 0 rejected, 0 failed. 32 geometries with at least 3 flow levels.

## Per-geometry fit of the Young–Tsai form

| NASCET | Ls/D | Re_D range | Re_t range | Kv | Kt | max rel. error over its flows | Young–Tsai Kv (Kt = 1.52) |
|---|---|---|---|---|---|---|---|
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
| 0.61 | 3.13 | 44–1198 | 112–3040 | 959.0 | 1.053 | 1.8% | 4310.1 |
| 0.62 | 3.47 | 38–1123 | 100–2917 | 1145.4 | 1.058 | 1.7% | 5121.5 |
| 0.64 | 2.40 | 37–962 | 103–2689 | 1048.6 | 1.061 | 1.3% | 5023.8 |
| 0.66 | 1.59 | 36–841 | 108–2508 | 919.8 | 1.088 | 1.7% | 4724.2 |
| 0.67 | 2.78 | 25–774 | 77–2359 | 1601.0 | 1.069 | 1.7% | 7877.8 |
| 0.69 | 1.30 | 31–707 | 100–2280 | 1031.4 | 1.116 | 1.2% | 5483.1 |
| 0.72 | 3.21 | 13–517 | 47–1858 | 3086.7 | 1.089 | 2.0% | 16654.4 |
| 0.74 | 3.93 | 9–428 | 33–1645 | 4686.4 | 1.100 | 2.0% | 25733.3 |
| 0.75 | 2.08 | 12–411 | 47–1658 | 3090.6 | 1.097 | 2.1% | 18118.0 |
| 0.77 | 3.35 | 6–308 | 25–1370 | 6548.8 | 1.106 | 2.1% | 39253.8 |
| 0.79 | 2.28 | 6–270 | 28–1298 | 5927.8 | 1.113 | 2.3% | 38285.9 |
| 0.81 | 1.47 | 6–244 | 32–1252 | 5076.0 | 1.130 | 2.6% | 34269.5 |
| 0.84 | 2.66 | 2–134 | 13–844 | 17458.2 | 1.118 | 3.6% | 126115.8 |
| 0.86 | 1.04 | 2–119 | 18–849 | 11425.2 | 1.167 | 2.8% | 89827.9 |
| 0.86 | 2.95 | 2–89 | 15–647 | 30607.0 | 1.129 | 3.8% | 238603.8 |
| 0.89 | 3.67 | 2–41 | 18–374 | 80195.2 | 1.127 | 4.2% | 700115.7 |
| 0.91 | 1.82 | 2–30 | 23–339 | 84912.1 | 1.186 | 2.0% | 879522.3 |

## Gate

Rule: |error| ≤ 133.3 Pa (1 mmHg) + 5% of ΔP for at least 95% of the leave-one-geometry-out (LOGO) predictions: all runs of each held-out geometry, predicted from the other 31. The 1 mmHg floor is the unit in which clinical pressures are reported and far below the accuracy required of blood-pressure devices (mean difference ≤ 5 mmHg, ISO 81060-2); the 5% term is above the CFD discretisation error (GCI < 0.6%) and close to the RANS-vs-LES difference.

| Model | within tolerance | worst error / tolerance | |error| median | P90 | max | relative median | P90 | gate |
|---|---|---|---|---|---|---|---|---|
| Surrogate: per-geometry Kv, Kt + cubic RBF (primary) | 100.0% | 0.89 | 5 Pa | 80 Pa | 331 Pa | 1.9% | 7.0% | passed |
| Parametric: global Young–Tsai-form fit | 91.2% | 2.14 | 12 Pa | 287 Pa | 1062 Pa | 6.2% | 16.5% | not met |

The primary surrogate interpolates Kv/r² and Kt of the CFD geometries with a cubic radial basis function (linear polynomial, smoothing 1e-3) in (ln A0/A1, (Ls/D)/3), `carotwin.stenosis.StenosisSurrogate`. Trained range: NASCET 0.30–0.91, Ls/D 1.04–3.93.

## Parametric form across geometries

Kv = r² (a Ls/D + b D1/D0), Kt = t0 + t1 ln r + t2 Ls/D (r = A0/A1), one weighted least-squares fit to all runs:

| | a | b | t0 | t1 | t2 |
|---|---|---|---|---|---|
| CFD fit | 2.81 | 16.1 | 0.757 | 0.0735 | 0.0744 |
| Young & Tsai (1973) | 26.6 | 52.5 | 1.52 | 0 | 0 |

Relative error on the CFD pressure loss; LOGO = leave one geometry out, all runs of the held-out geometry:

| Model | median | 90th percentile | max |
|---|---|---|---|
| CFD surrogate, in sample | 6.1% | 15.7% | 38.8% |
| CFD surrogate (LOGO) | 6.2% | 16.5% | 46.9% |
| Young–Tsai, literature coefficients | 138.3% | 392.8% | 753.6% |

## Peak axial velocity

u_max / U_t = 2.365 + -0.160 ln(Re_t) + -0.070 s; median relative error 4.1%, max 15.8% (U_t = Q / A1).

## Viscous-limit check

Runs with Re_D ≤ 3: CFD loss over the lubrication-theory loss 8μQ/π ∫(R⁻⁴ − R0⁻⁴)dx (taper = (R0 − Rt) / (Ls/2)). The ratio must tend to 1 from above as the taper and Re_t go to 0.

| NASCET | Ls/D | Re_t | taper | CFD (Pa) | lubrication (Pa) | ratio |
|---|---|---|---|---|---|---|
| 0.89 | 3.67 | 18 | 0.24 | 78.18 | 75.77 | 1.032 |
| 0.86 | 2.95 | 15 | 0.29 | 29.88 | 28.52 | 1.047 |
| 0.84 | 2.66 | 13 | 0.32 | 16.96 | 16.02 | 1.058 |
| 0.91 | 1.82 | 23 | 0.50 | 90.56 | 81.10 | 1.117 |
| 0.86 | 1.04 | 18 | 0.83 | 15.89 | 11.70 | 1.358 |


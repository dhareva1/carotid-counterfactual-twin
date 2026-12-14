# Plan

The full 12-month plan (pipeline diagram, stage descriptions, research gaps from the literature, ablations B0–B4, experiments E1–E6, schedule and risks) is kept outside this repository, in the project document "Pipeline digital twin karotis (rencana 12 bulan)".

## Gates

| Stage | Gate before the output is used downstream |
|---|---|
| S1 | Imputed distributions consistent with observed ones (MICE diagnostics) |
| S2 | Plaque prevalence per age band and sex within published population ranges (E6) |
| S3 | Passes the Boileau et al. (2015) 1D benchmark |
| S4 | GCI < 5% on ΔP; surrogate test ΔP error < 5% (target) |
| S5 | Results stable over 3 seeds and over MICE sets |
| S6 | PSV vs stenosis within IAC 2021 bands; flow waveforms within Hoi et al. (2010) |

## Next steps

1. S2b: source the 13 `to_verify` priors (Hct by sex and smoking, plasma viscosity, diabetes viscosity effect, BP by hypertension status, SBP–DBP correlation, between-person SD of log E, BMI effect on carotid flow, cIMT–plaque correlation b_imt). Check the CUBS sex coding: raw cIMT is equal in men and women (0.743 vs 0.749 mm), unlike most cohorts.
2. S3: 1D solver; reuse the verified elastic-tube solver from `hemocouple` where possible.

## Done

- S1b (2026-12-14): MICE m = 20, PMM, seed 20261214; diagnostics in `results/s1b_diagnostics.md`. Open: sensitivity analysis without the two patients that lack nearly all clinical variables.
- S2 framework (2026-12-14): SCM with abduction (cIMT residual), do() and two horizons; cIMT equation fitted on CUBS (Rubin pooling); plaque/stenosis liability calibrated to Johri et al. 2025 and de Weerd et al. 2010, hold-out Song et al. 2020 21.1% vs model 26.5% (inside the published 13.2–31.5% interval). Report: `results/s2_report.md`.

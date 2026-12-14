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

1. Read the Hct-by-sex table in Piesanen et al. 2023 (only a summary was read) and, if possible, replace the conference source for the SBP–DBP correlation with a journal one.
2. Sensitivity analysis without the two sparse patients (S1b).
3. S3: 1D solver; reuse the verified elastic-tube solver from `hemocouple` where possible.

## Done

- S1b (2026-12-14): MICE m = 20, PMM, seed 20261214; diagnostics in `results/s1b_diagnostics.md`. Open: sensitivity analysis without the two patients that lack nearly all clinical variables.
- S2 framework (2026-12-14): SCM with abduction (cIMT residual), do() and two horizons; cIMT equation fitted on CUBS (Rubin pooling); plaque/stenosis liability calibrated to Johri et al. 2025 and de Weerd et al. 2010, hold-out Song et al. 2020 21.1% vs model 26.5% (inside the published 13.2–31.5% interval). Report: `results/s2_report.md`.
- S2b (2026-12-14): priors sourced: Hct by sex (Piesanen et al. 2023, to be checked), smoking +0.011 Hct (Eisenga et al. 2018, PREVEND), plasma viscosity 1.20 mPa s (Késmárky et al. 2008), BP by hypertension status as NHANES percentiles (Wright et al. 2011) joined by a Gaussian copula, SBP–DBP correlation 0.6 (Mousavi et al. 2024), wall_sd 0.29 from Uejima et al. 2020, b_imt 0.20 from Tschiderer et al. 2023. Diabetes viscosity effect and BMI flow effect have no published effect size: fixed at 0 and varied in S5. BP marginals changed from normal to percentile-based because normal marginals with different SDs made do(hypertension = 0) raise SBP for patients below about P5. CUBS sex coding confirmed: in the Pisa block the M/F letter column matches the numeric column (M = 1) in all 394 rows; the Cyprus block has only the numeric column, so the same convention is assumed there (the dataset readme defines one binary sex variable for both centres). The equal cIMT in Cyprus men and women stays a property of the data to report, not a known coding error.

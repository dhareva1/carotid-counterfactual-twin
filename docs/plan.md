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

1. S2: DAG and structural equations with a sourced prior table.
2. S3: 1D solver; reuse the verified elastic-tube solver from `hemocouple` where possible.

## Done

- S1b (2026-12-14): MICE m = 20, PMM, seed 20261214; diagnostics in `results/s1b_diagnostics.md`. Open: sensitivity analysis without the two patients that lack nearly all clinical variables.

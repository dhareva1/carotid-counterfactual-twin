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

1. Source `pp_amplification` (brachial / carotid PP, by age; McEniery et al. 2005 tables or Herbert et al. reference values), check the ECA/ICA diameter ratio and the authors of the narrow autoregulation reanalysis.
2. Decide what do(hypertension = 0) means: the S2 hypertensive BP prior is *treated* hypertension (NHANES), so removing hypertension lowers MAP by only about 5 mmHg. "Never hypertensive" vs "untreated" vs "treated to target" are different interventions; S5 should name the one it reports.
3. Read the Hct-by-sex table in Piesanen et al. 2023; journal source for the SBP–DBP correlation.
4. Sensitivity analysis without the two sparse patients (S1b).
5. S4: parametric 3D CFD of the stenosed bulb with `hemocouple`.

## Done

- S1b (2026-12-14): MICE m = 20, PMM, seed 20261214; diagnostics in `results/s1b_diagnostics.md`. Open: sensitivity analysis without the two patients that lack nearly all clinical variables.
- S2 framework (2026-12-14): SCM with abduction (cIMT residual), do() and two horizons; cIMT equation fitted on CUBS (Rubin pooling); plaque/stenosis liability calibrated to Johri et al. 2026 and de Weerd et al. 2010, hold-out Song et al. 2020 21.1% vs model 26.5% (inside the published 13.2–31.5% interval). Report: `results/s2_report.md`.
- S2b (2026-12-14): priors sourced: Hct by sex (Piesanen et al. 2023, to be checked), smoking +0.011 Hct (Eisenga et al. 2018, PREVEND), plasma viscosity 1.20 mPa s (Késmárky et al. 2008), BP by hypertension status as NHANES percentiles (Wright et al. 2011) joined by a Gaussian copula, SBP–DBP correlation 0.6 (Mousavi et al. 2024), wall_sd 0.29 from Uejima et al. 2020, b_imt 0.20 from Tschiderer et al. 2023. Diabetes viscosity effect and BMI flow effect have no published effect size: fixed at 0 and varied in S5. BP marginals changed from normal to percentile-based because normal marginals with different SDs made do(hypertension = 0) raise SBP for patients below about P5. CUBS sex coding confirmed: in the Pisa block the M/F letter column matches the numeric column (M = 1) in all 394 rows; the Cyprus block has only the numeric column, so the same convention is assumed there (the dataset readme defines one binary sex variable for both centres). The equal cIMT in Cyprus men and women stays a property of the data to report, not a known coding error.
- S3 (2026-12-14): `oned.py` network solver (two-step Lax–Wendroff, characteristic inlet/junction/RCR outlets as in Alastruey et al. 2008). Verification (tests/test_oned.py): linear wave speed within 0.05%, absorbing outlet, junction reflection coefficient 0.378 vs 0.380 theory, steady Poiseuille drop within 2%, mass conservation. Boileau CCA case: grid error 2.6e-4 at 4 mm, order 1.4 (first-order boundaries). `carotid.py`: CCA–ICA–ECA model from SCM mediators (Krejza et al. 2006 ICA/CCA ratio, cIMT as wall thickness, R1 = characteristic impedance, compliance calibrated to PP), counterfactuals keep the unstressed geometry and the calibrated compliance; autoregulation classic (60–150 mmHg, Paulson et al. 2024) / narrow (80–100) / none.
- S3b (2026-12-14): compiled engine `oned_jit.py` (numba), same numerics as `oned.py` (final states equal to 1e-13; tests/test_oned_jit.py), about 50x faster: 0.05 s per cardiac cycle, patient calibration about 1 s. Boileau et al. (2015) comparison with the journal supplement: the tube law must be referenced to the diastolic pressure (radius and wall thickness given at p_d), not to p = 0 as in the openBF port; with that, RMS pressure error against the mean of the six published 1D schemes is 0.02% for the CCA and the aortic bifurcation (published spread 0.04-0.05%), RMS flow error 0.07-0.24%. S3 gate passed. The carotid model now uses the same end-diastolic reference (p_ref = DBP, SCM diameter as end-diastolic, h = cIMT).

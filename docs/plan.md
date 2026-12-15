# Plan

The full 12-month plan (pipeline diagram, stage descriptions, research gaps from the literature, ablations B0–B4, experiments E1–E6, schedule and risks) is kept outside this repository, in the project document "Pipeline digital twin karotis (rencana 12 bulan)".

## Gates

| Stage | Gate before the output is used downstream |
|---|---|
| S1 | Imputed distributions consistent with observed ones (MICE diagnostics) |
| S2 | Plaque prevalence per age band and sex within published population ranges (E6) |
| S3 | Passes the Boileau et al. (2015) 1D benchmark |
| S4 | GCI < 5% on ΔP (met: < 0.6%); surrogate test ΔP error < 5% (target; not yet met: leave-one-geometry-out median 6.2%, P90 16.5%); RANS within 10% of LES on the reference cases |
| S5 | Results stable over 3 seeds and over MICE sets |
| S6 | PSV vs stenosis within IAC 2021 bands; flow waveforms within Hoi et al. (2010) |

## Next steps

1. Source `pp_amplification` (brachial / carotid PP, by age; McEniery et al. 2005 tables or Herbert et al. reference values), check the ECA/ICA diameter ratio and the authors of the narrow autoregulation reanalysis.
2. Decide what do(hypertension = 0) means: the S2 hypertensive BP prior is *treated* hypertension (NHANES), so removing hypertension lowers MAP by only about 5 mmHg. "Never hypertensive" vs "untreated" vs "treated to target" are different interventions; S5 should name the one it reports.
3. Read the Hct-by-sex table in Piesanen et al. 2023; journal source for the SBP–DBP correlation.
4. Sensitivity analysis without the two sparse patients (S1b).
5. S4, to finish:
   - LES subset (running): 70% Re 300 / 600, 85% Re 150 still to come; check the statistical convergence of the LES averages (loss over the first vs second half of the averaging window).
   - Pulsatile runs (running): fit Ku, compare with Young & Tsai's 1.2, check the quasi-steady assumption (Kv, Kt, Ku free vs Kv, Kt from the steady sweep).
   - Surrogate gate: the error is largest where the loss is small (mild stenoses, low flow). Options: more geometries in that corner, a richer Kt(s, Ls/D) or a Re-dependent Kt, or a gate on the loss in Pa where it matters for the 1D model instead of a relative one. Decide which, then refit.
   - Couple the surrogate into the 1D ICA segment (S3 model) and export it (ONNX or plain coefficients).
   - Note for the write-up: with the cosine stenosis, Young & Tsai's literature coefficients over-predict the CFD loss (median 138%); the CFD matches lubrication theory in the viscous limit (ratio 1.03 at the gentlest taper), so the difference is in the coefficients, not the CFD.

## Done

- S1b (2026-12-14): MICE m = 20, PMM, seed 20261214; diagnostics in `results/s1b_diagnostics.md`. Open: sensitivity analysis without the two patients that lack nearly all clinical variables.
- S2 framework (2026-12-14): SCM with abduction (cIMT residual), do() and two horizons; cIMT equation fitted on CUBS (Rubin pooling); plaque/stenosis liability calibrated to Johri et al. 2026 and de Weerd et al. 2010, hold-out Song et al. 2020 21.1% vs model 26.5% (inside the published 13.2–31.5% interval). Report: `results/s2_report.md`.
- S2b (2026-12-14): priors sourced: Hct by sex (Piesanen et al. 2023, to be checked), smoking +0.011 Hct (Eisenga et al. 2018, PREVEND), plasma viscosity 1.20 mPa s (Késmárky et al. 2008), BP by hypertension status as NHANES percentiles (Wright et al. 2011) joined by a Gaussian copula, SBP–DBP correlation 0.6 (Mousavi et al. 2024), wall_sd 0.29 from Uejima et al. 2020, b_imt 0.20 from Tschiderer et al. 2023. Diabetes viscosity effect and BMI flow effect have no published effect size: fixed at 0 and varied in S5. BP marginals changed from normal to percentile-based because normal marginals with different SDs made do(hypertension = 0) raise SBP for patients below about P5. CUBS sex coding confirmed: in the Pisa block the M/F letter column matches the numeric column (M = 1) in all 394 rows; the Cyprus block has only the numeric column, so the same convention is assumed there (the dataset readme defines one binary sex variable for both centres). The equal cIMT in Cyprus men and women stays a property of the data to report, not a known coding error.
- S3 (2026-12-14): `oned.py` network solver (two-step Lax–Wendroff, characteristic inlet/junction/RCR outlets as in Alastruey et al. 2008). Verification (tests/test_oned.py): linear wave speed within 0.05%, absorbing outlet, junction reflection coefficient 0.378 vs 0.380 theory, steady Poiseuille drop within 2%, mass conservation. Boileau CCA case: grid error 2.6e-4 at 4 mm, order 1.4 (first-order boundaries). `carotid.py`: CCA–ICA–ECA model from SCM mediators (Krejza et al. 2006 ICA/CCA ratio, cIMT as wall thickness, R1 = characteristic impedance, compliance calibrated to PP), counterfactuals keep the unstressed geometry and the calibrated compliance; autoregulation classic (60–150 mmHg, Paulson et al. 2024) / narrow (80–100) / none.
- S3b (2026-12-14): compiled engine `oned_jit.py` (numba), same numerics as `oned.py` (final states equal to 1e-13; tests/test_oned_jit.py), about 50x faster: 0.05 s per cardiac cycle, patient calibration about 1 s. Boileau et al. (2015) comparison with the journal supplement: the tube law must be referenced to the diastolic pressure (radius and wall thickness given at p_d), not to p = 0 as in the openBF port; with that, RMS pressure error against the mean of the six published 1D schemes is 0.02% for the CCA and the aortic bifurcation (published spread 0.04-0.05%), RMS flow error 0.07-0.24%. S3 gate passed. The carotid model now uses the same end-diastolic reference (p_ref = DBP, SCM diameter as end-diastolic, h = cIMT).
- S4 steady part (2026-12-14/15): OpenFOAM v2412 (Docker) axisymmetric wedge, cosine stenosis in a 5.2 mm ICA, k-ω SST low-Re (y+ < 0.4) and laminar. GCI (Celik et al. 2008, refinement 1, 1.5, 2.25): < 0.6% on the excess loss for 50% laminar, 70% SST and 85% SST cases. Sweep: 32 Sobol geometries (NASCET 0.30–0.92, Ls/D 1–4) x 5 flows bounded by a Young–Tsai loss of 100 Pa to 16 kPa and Re_D 2–1200; 160 runs, 139 strictly converged, 21 stopped at a residual floor < 3e-5 and accepted after continuing three of them by 3000 iterations (loss change at most 0.04%). Surrogate: Kv = r²(a Ls/D + b D1/D0), Kt = t0 + t1 ln r + t2 Ls/D, one weighted least-squares fit; in sample 6.1% median, leave-one-geometry-out 6.2% median / 16.5% P90 / 47% max; peak velocity u_max/U_t = f(ln Re_t, s), 4% median error. LES (WALE, 1.26M cells, throat offset 0.05 D after Varghese et al. 2007), first two cases: SST within 4.5% of LES, laminar 15–23% below. Pulsatile URANS with exact Womersley inflow set up for Ku. Report: `results/s4_report.md`.

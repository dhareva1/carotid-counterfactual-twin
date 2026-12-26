# carotwin

Code for a physics-based counterfactual digital twin of the carotid artery. A structural causal model maps routine clinical risk factors to blood, wall and pressure properties. A pulsatile 1D model with a CFD-trained stenosis surrogate turns those properties into ΔP, flow, PSV and wall shear stress in physical units. Every per-patient counterfactual is reported with a 90% interval.

> **Status (2026-12-24):** S1 done: 694 Cyprus patients read, 29 with at least one imputed value, MICE m = 20 with predictive mean matching (`results/s1b_diagnostics.md`). S2 done (`results/s2_report.md`): cIMT equation fitted on CUBS, plaque/stenosis calibrated to Johri et al. 2026 and de Weerd et al. 2010; S2b sourced the priors (16 sourced, 2 derived, 2 assumed and varied in S5). S3 done (`results/s3_report.md`): 1D network solver matches the Boileau et al. (2015) reference solutions to 0.02% RMS in pressure (gate passed); compiled engine, about 1 s per patient calibration. S4 done (`results/s4_report.md`): steady CFD sweep (160 runs), GCI < 0.6%, stenosis-loss surrogate (Young–Tsai form, CFD coefficients interpolated between geometries) passes the gate |error| ≤ 1 mmHg + 5% on all leave-one-geometry-out predictions (median error 5 Pa, max 331 Pa); surrogate coupled into the 1D ICA as a lumped stenosis with autoregulation-limited flow and a circle-of-Willis collateral calibrated to the carotid stump index (`results/s4_coupling.md`); 4-cycle pulsatile URANS: 8/8 accepted, pooled Ku 0.69 (Young–Tsai 1.2), inertia 0–5% of the loss; LES reference subset done: k-ω SST within −1.3% to −5.4% of LES in all 5 cases (`results/s4_les.json`). S5 done (`results/s5_report.md`): 694 patients × 250 draws over MICE sets, SCM noise and the model assumptions, 7 interventions × 2 horizons under common random numbers, ablations B1–B4, Sobol indices; seed gate passed, MICE half-split gate passed (7 of 105 exceedances, binomial P = 0.27). S6 done except distension (`results/s6_validation.md`, `results/s6_eca.md`): ICA waveform indices within one SD of Hoi et al. 2010, ECA within one SD with a fitted ECA compliance share (S5 outputs change < 0.1%), IAC 2021 ≥ 50% PSV criteria 89–97% correct, Neff flow ratio within one SD at 70–80%; ASME V&V 40 credibility assessment in `docs/vv40.md`; see `docs/plan.md`.

## Paper

This repository accompanies the manuscript *Structural assumptions dominate the uncertainty of individual counterfactual haemodynamics: a causal carotid digital twin from routine clinical data* (D. Hareva, submitted to *Computer Methods and Programs in Biomedicine*). Every prior and its source is in `configs/`; aggregate results are in `results/`.

## Pipeline

| Stage | What | Code | Status |
|---|---|---|---|
| S1 | CUBS data, derived variables (eGFR CKD-EPI 2021, ApoB/ApoA1), provenance labels; MICE m = 20 | `src/carotwin/cubs.py`, `clinical.py`, `mice.py`, `scripts/s1_prepare.py`, `s1b_impute.py` | done |
| S2 | Structural causal model: risk factors → viscosity, MAP, wall stiffness, flow, diameter, plaque | `src/carotwin/scm.py`, `configs/scm_priors.json`, `scripts/s2_fit.py` | done |
| S3 | 1D pulsatile CCA–ICA–ECA network (Lax–Wendroff, junctions, RCR outlets), CCA flow inlet scaled from the SCM, compliance calibrated to pulse pressure, cerebral autoregulation (classic / narrow / none) | `src/carotwin/oned.py`, `oned_jit.py`, `carotid.py`, `configs/s3_carotid.json`, `scripts/s3_run.py` | done |
| S4 | Stenosis CFD (OpenFOAM v2412 in Docker): axisymmetric k-ω SST sweep, GCI, 3D LES (WALE) reference subset, pulsatile URANS for the inertance; Young–Tsai-form loss surrogate | `src/carotwin/cfd.py`, `cfd_pulse.py`, `stenosis.py`, `oned_jit.py` (stenosis element), `carotid.py`, `scripts/s4_cfd.py`, `s4_fit.py`, `s4_les.py`, `s4_pulse.py`, `s4_couple.py` | done |
| S5 | Counterfactuals (abduction, action, prediction), Monte Carlo UQ, Sobol indices | `src/carotwin/uq.py`, `configs/s5_uq.json`, `scripts/s5_run.py`, `s5_report.py` | done |
| S6 | Verification (Boileau benchmark, GCI), validation against published references, ASME V&V 40 | `scripts/s6_validate.py`, `s6_eca.py`, `docs/vv40.md` | done except distension |

## Data

The cohort is the Carotid Ultrasound Boundary Study (CUBS; Meiburger et al., *Ultrasound Med. Biol.* 2021), Mendeley Data doi:10.17632/fpv535fss7.1. Raw and derived patient data are not committed (`data/` is ignored). Download the release and point S1 at it:

```bash
export CUBS_RAW=/path/to/raw_cubs      # folder with ClinicalDatabase-CUBS.csv and SEGMENTATIONS/
python scripts/s1_prepare.py           # -> data/s1/cohort.json
python scripts/s1b_impute.py           # -> data/s1/imputed.json, results/s1b_diagnostics.md
python scripts/s2_fit.py               # -> results/s2_fit.json, results/s2_report.md
python scripts/s3_run.py               # -> data/benchmark/ (inflow shapes), results/s3_report.md (about 30 s; Boileau comparison needs the journal supplement unpacked in data/benchmark/boileau_supp/)
```

S4 needs Docker with the `opencfd/openfoam-run:2412` image; OpenFOAM cases are written to `~/carotwin-work/s4` (outside the repository), results to `results/`:

```bash
python scripts/s4_cfd.py gci             # mesh study, 9 runs        -> results/s4_gci.json
python scripts/s4_cfd.py sweep --jobs 14 # 32 geometries x 5 flows    -> results/s4_cases.json (about 1.5 h on 24 cores)
python scripts/s4_fit.py                 # surrogate and checks       -> results/s4_fit.json, results/s4_report.md
python scripts/s4_les.py --procs 20      # 5 LES + RANS/laminar pairs -> results/s4_les.json (2.5 h to about 1 day per case)
python scripts/s4_pulse.py run --jobs 3  # pulsatile runs, Ku         -> results/s4_pulse.json (appends to s4_report.md)
python scripts/s4_couple.py              # surrogate in the 1D model  -> results/s4_coupling.md (about 3 min)
python scripts/s5_run.py mc --procs 20   # Monte Carlo, 694 patients x 250 draws -> runs/s5/ (about 11 h on 20 cores)
python scripts/s5_run.py mc --variant B1 --procs 20   # ablations B1, B2, B3: first 50 draws of the same design (about 2.2 h each)
python scripts/s5_run.py nominal         # B4 baseline (one imputation, nominal assumptions)
python scripts/s5_run.py sobol           # Sobol indices, n = 128 (about 2-3 h on 20 cores)
python scripts/s5_report.py              # -> results/s5_report.md, results/s5_summary.json
python scripts/s6_validate.py            # S6 validation vs published data -> results/s6_validation.md, .json
python scripts/s6_eca.py                 # S6 ECA compliance-share sweep -> results/s6_eca.md, .json
python scripts/figures.py                # figures from the result files -> results/figures/ (needs numpy + matplotlib; run with a separate venv)
```

## Quickstart

```bash
python3 -m venv .venv && .venv/bin/pip install -e ".[dev]"
.venv/bin/python -m pytest            # the real-cohort test runs only when CUBS_RAW is set
```

The code is under the MIT license (`LICENSE`).

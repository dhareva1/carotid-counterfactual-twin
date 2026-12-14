# carotwin

Code for a physics-based counterfactual digital twin of the carotid artery. A structural causal model maps routine clinical risk factors to blood, wall and pressure properties. A pulsatile 1D model with a CFD-trained stenosis surrogate turns those properties into ΔP, flow, PSV and wall shear stress in physical units. Every per-patient counterfactual is reported with a 90% interval.

> **Status (2026-12-14):** S1 done: 694 Cyprus patients read, 29 with at least one imputed value, MICE m = 20 with predictive mean matching (`results/s1b_diagnostics.md`). S2 done (`results/s2_report.md`): cIMT equation fitted on CUBS, plaque/stenosis calibrated to Johri et al. 2026 and de Weerd et al. 2010; S2b sourced the priors (16 sourced, 2 derived, 2 assumed and varied in S5; Hct by sex still to be checked against the paper's table). S3 (`results/s3_report.md`): 1D network solver verified against linear theory, Boileau CCA and bifurcation cases run, patient-specific CCA–ICA–ECA model with compliance calibration and three autoregulation assumptions; matches the Boileau et al. (2015) reference solutions to 0.02% RMS in pressure (gate passed); compiled engine, about 1 s per patient calibration. S4–S6 are planned; see `docs/plan.md`.

## Pipeline

| Stage | What | Code | Status |
|---|---|---|---|
| S1 | CUBS data, derived variables (eGFR CKD-EPI 2021, ApoB/ApoA1), provenance labels; MICE m = 20 | `src/carotwin/cubs.py`, `clinical.py`, `mice.py`, `scripts/s1_prepare.py`, `s1b_impute.py` | done |
| S2 | Structural causal model: risk factors → viscosity, MAP, wall stiffness, flow, diameter, plaque | `src/carotwin/scm.py`, `configs/scm_priors.json`, `scripts/s2_fit.py` | done |
| S3 | 1D pulsatile CCA–ICA–ECA network (Lax–Wendroff, junctions, RCR outlets), CCA flow inlet scaled from the SCM, compliance calibrated to pulse pressure, cerebral autoregulation (classic / narrow / none) | `src/carotwin/oned.py`, `oned_jit.py`, `carotid.py`, `configs/s3_carotid.json`, `scripts/s3_run.py` | done |
| S4 | Parametric 3D CFD dataset (OpenFOAM) and stenosis surrogate exported to ONNX | reuses `hemocouple` | planned |
| S5 | Counterfactuals (abduction, action, prediction), Monte Carlo UQ, Sobol indices | | planned |
| S6 | Verification (Boileau benchmark, GCI), validation against published references, ASME V&V 40 | | planned |

## Data

The cohort is the Carotid Ultrasound Boundary Study (CUBS; Meiburger et al., *Ultrasound Med. Biol.* 2021), Mendeley Data doi:10.17632/fpv535fss7.1. Raw and derived patient data are not committed (`data/` is ignored). Download the release and point S1 at it:

```bash
export CUBS_RAW=/path/to/raw_cubs      # folder with ClinicalDatabase-CUBS.csv and SEGMENTATIONS/
python scripts/s1_prepare.py           # -> data/s1/cohort.json
python scripts/s1b_impute.py           # -> data/s1/imputed.json, results/s1b_diagnostics.md
python scripts/s2_fit.py               # -> results/s2_fit.json, results/s2_report.md
python scripts/s3_run.py               # -> data/benchmark/ (inflow shapes), results/s3_report.md (about 30 s; Boileau comparison needs the journal supplement unpacked in data/benchmark/boileau_supp/)
```

## Quickstart

```bash
python3 -m venv .venv && .venv/bin/pip install -e ".[dev]"
.venv/bin/python -m pytest            # the real-cohort test runs only when CUBS_RAW is set
```

The code is under the MIT license (`LICENSE`).

# carotwin

Code for a physics-based counterfactual digital twin of the carotid artery. A structural causal model maps routine clinical risk factors to blood, wall and pressure properties. A pulsatile 1D model with a CFD-trained stenosis surrogate turns those properties into ΔP, flow, PSV and wall shear stress in physical units. Every per-patient counterfactual is reported with a 90% interval.

> **Status (2026-12-14):** S1 data reader done (694 Cyprus patients, 28 with missing values). Imputation (MICE) and S2–S6 are planned; see `docs/plan.md`.

## Pipeline

| Stage | What | Code | Status |
|---|---|---|---|
| S1 | CUBS data, derived variables (eGFR CKD-EPI 2021, ApoB/ApoA1), provenance labels; MICE m = 20 | `src/carotwin/cubs.py`, `clinical.py`, `scripts/s1_prepare.py` | reader done, MICE planned |
| S2 | Structural causal model: risk factors → viscosity, MAP, wall stiffness, flow, diameter, plaque | | planned |
| S3 | 1D pulsatile CCA–ICA–ECA model, aortic pressure inlet, cerebral autoregulation, Windkessel | | planned |
| S4 | Parametric 3D CFD dataset (OpenFOAM) and stenosis surrogate exported to ONNX | reuses `hemocouple` | planned |
| S5 | Counterfactuals (abduction, action, prediction), Monte Carlo UQ, Sobol indices | | planned |
| S6 | Verification (Boileau benchmark, GCI), validation against published references, ASME V&V 40 | | planned |

## Data

The cohort is the Carotid Ultrasound Boundary Study (CUBS; Meiburger et al., *Ultrasound Med. Biol.* 2021), Mendeley Data doi:10.17632/fpv535fss7.1. Raw and derived patient data are not committed (`data/` is ignored). Download the release and point S1 at it:

```bash
export CUBS_RAW=/path/to/raw_cubs      # folder with ClinicalDatabase-CUBS.csv and SEGMENTATIONS/
python scripts/s1_prepare.py           # -> data/s1/cohort.json
```

## Quickstart

```bash
python3 -m venv .venv && .venv/bin/pip install -e ".[dev]"
.venv/bin/python -m pytest            # the real-cohort test runs only when CUBS_RAW is set
```

The code is under the MIT license (`LICENSE`).

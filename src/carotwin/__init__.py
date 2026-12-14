"""carotwin: physics-based counterfactual digital twin of the carotid artery.

Pipeline stages (see docs/plan.md):
  S1 data and imputation       cubs.py, clinical.py
  S2 structural causal model   (planned)
  S3 1D pulsatile model        (planned)
  S4 CFD dataset and surrogate (planned, reuses hemocouple)
  S5 counterfactuals and UQ    (planned)
  S6 verification, validation  (planned)
"""

__version__ = "0.1.0"

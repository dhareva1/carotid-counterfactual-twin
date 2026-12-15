"""Stenosis pressure-loss surrogate trained on the S4 CFD (Young-Tsai form, CFD coefficients).

    dP = Kv mu Q / (A0 D) + Kt rho / (2 A0^2) (A0/A1 - 1)^2 Q|Q| + Ku rho Ls / A0 dQ/dt

Kv and Kt of each CFD geometry come from its own flow levels; between geometries they are interpolated
with a cubic radial basis function (plus a linear polynomial) in (ln(A0/A1), (Ls/D) / 3), on Kv / r^2
(r = A0/A1; removes the steep r^2 growth of the viscous term) and Kt. Ku comes from the pulsatile runs.
Outside the convex hull of the training geometries the interpolant extrapolates linearly: `in_range`
says whether a query is inside the trained box.
"""
from __future__ import annotations

import json
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.interpolate import RBFInterpolator

L_SCALE = 3.0
KERNEL = "cubic"
SMOOTHING = 1e-3


def features(nascet, length_ratio) -> np.ndarray:
    nascet, length_ratio = np.atleast_1d(nascet).astype(float), np.atleast_1d(length_ratio).astype(float)
    return np.column_stack([-2 * np.log1p(-nascet), length_ratio / L_SCALE])


@dataclass
class StenosisSurrogate:
    nascet: np.ndarray            # training geometries
    length_ratio: np.ndarray
    kv: np.ndarray                # per-geometry CFD coefficients
    kt: np.ndarray
    ku: float = 0.0
    u_ratio: tuple | None = None  # u_max / U_t = c0 + c1 ln(Re_t) + c2 s (steady CFD, U_t = Q / A1)

    def __post_init__(self):
        self.nascet, self.length_ratio = np.asarray(self.nascet, float), np.asarray(self.length_ratio, float)
        r2 = (1 - self.nascet) ** -4
        y = np.column_stack([np.asarray(self.kv, float) / r2, np.asarray(self.kt, float)])
        self._rbf = RBFInterpolator(features(self.nascet, self.length_ratio), y, kernel=KERNEL,
                                    smoothing=SMOOTHING, degree=1)

    def coefficients(self, nascet, length_ratio) -> tuple[np.ndarray, np.ndarray]:
        y = self._rbf(features(nascet, length_ratio))
        r2 = (1 - np.atleast_1d(nascet).astype(float)) ** -4
        return np.maximum(y[:, 0], 0.0) * r2, y[:, 1]

    def in_range(self, nascet, length_ratio) -> np.ndarray:
        s, lr = np.atleast_1d(nascet), np.atleast_1d(length_ratio)
        return ((s >= self.nascet.min()) & (s <= self.nascet.max())
                & (lr >= self.length_ratio.min()) & (lr <= self.length_ratio.max()))

    def pressure_loss(self, q, nascet, length_ratio, diameter, mu, rho, dqdt=0.0) -> np.ndarray:
        """Excess loss (Pa) of a stenosis for flow q (m3/s), scalar geometry."""
        kv, kt = (float(k[0]) for k in self.coefficients(nascet, length_ratio))
        a0 = math.pi * diameter ** 2 / 4
        r = (1 - nascet) ** -2
        q = np.asarray(q, float)
        return (kv * mu * q / (a0 * diameter) + kt * rho / (2 * a0 ** 2) * (r - 1) ** 2 * q * np.abs(q)
                + self.ku * rho * length_ratio * diameter / a0 * np.asarray(dqdt, float))

    def peak_velocity(self, q, nascet, diameter, mu, rho) -> np.ndarray:
        """Peak axial velocity in the jet (m/s) at flow q, quasi-steady; the CFD counterpart of PSV."""
        if self.u_ratio is None:
            raise ValueError("no peak-velocity fit loaded")
        d1 = diameter * (1 - nascet)
        ut = np.abs(np.asarray(q, float)) / (math.pi * d1 ** 2 / 4)
        re_t = np.maximum(rho * ut * d1 / mu, 1e-12)
        c0, c1, c2 = self.u_ratio
        return ut * (c0 + c1 * np.log(re_t) + c2 * nascet)

    def to_dict(self) -> dict:
        return {"kernel": KERNEL, "smoothing": SMOOTHING, "length_scale": L_SCALE, "ku": self.ku,
                "u_ratio": list(self.u_ratio) if self.u_ratio else None,
                "nascet": self.nascet.tolist(), "length_ratio": self.length_ratio.tolist(),
                "kv": list(map(float, self.kv)), "kt": list(map(float, self.kt))}

    @classmethod
    def from_dict(cls, d: dict) -> "StenosisSurrogate":
        u = d.get("u_ratio")
        return cls(d["nascet"], d["length_ratio"], d["kv"], d["kt"], d.get("ku", 0.0), tuple(u) if u else None)

    @classmethod
    def load(cls, path: str | Path) -> "StenosisSurrogate":
        return cls.from_dict(json.loads(Path(path).read_text())["surrogate"])

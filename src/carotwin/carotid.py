"""S3: patient-specific CCA-ICA-ECA 1D model built from the S2 mediators.

Inputs (one patient, factual or counterfactual), as returned by scm.mediators:
d_cca_mm, E_kpa, cimt (mm, used as wall thickness), mu_inf (mPa s), q_cca_mls, ica_fraction,
sbp, dbp, map (mmHg).

Steps
1. Geometry: CCA lumen diameter from the SCM at mean pressure; ICA and ECA from published
   diameter ratios; A0 at p_ext from the tube law. Same E and h0/r0 in the three segments.
2. Outlets: R_total = (MAP - p_out) / Q_branch, R1 = rho c / A at the outlet, R2 = R_total - R1;
   compliance split by flow, total compliance calibrated so that the simulated CCA pulse pressure
   equals (SBP - DBP) / pp_amplification.
3. Inflow: the Boileau et al. (2015) CCA waveform shape scaled to q_cca.

Counterfactual flows (autoregulation) are set by `cf_flows` before the model is built.
Parameters and sources: configs/s3_carotid.json.
"""
from __future__ import annotations

import json
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .oned import Blood, Network, Probe, Segment, periodic_interp

ROOT = Path(__file__).resolve().parents[2]
MMHG = 133.322


def load_config(path: str | Path = ROOT / "configs" / "s3_carotid.json") -> dict:
    return json.loads(Path(path).read_text())


def load_shape(path: str | Path = ROOT / "data" / "benchmark" / "cca_inlet.dat") -> tuple[np.ndarray, np.ndarray]:
    """Inflow shape normalised to mean 1 over one period."""
    d = np.loadtxt(path)
    t, q = d[:, 0], d[:, 1]
    return t, q / (np.trapezoid(q, t) / t[-1])


def a0_from_mean_diameter(d_m: float, p_mean: float, E: float, h_over_r: float, p_ext: float) -> float:
    """Area at p_ext such that the tube law gives lumen diameter d_m at pressure p_mean."""
    rm = d_m / 2
    r0 = rm
    for _ in range(50):                      # fixed point: beta depends on A0 through h0 = h_over_r r0
        A0 = math.pi * r0 * r0
        beta = 4 / 3 * math.sqrt(math.pi) * E * (h_over_r * r0) / A0
        r_new = (math.sqrt(math.pi) * rm - (p_mean - p_ext) / beta) / math.sqrt(math.pi)
        if abs(r_new - r0) < 1e-12:
            break
        r0 = r_new
    return math.pi * r0 * r0


@dataclass
class Patient:
    d_cca_mm: float
    E_kpa: float
    cimt_mm: float
    mu_mpas: float
    q_cca_mls: float
    ica_fraction: float
    sbp: float
    dbp: float
    map: float

    @classmethod
    def from_mediators(cls, m: dict) -> "Patient":
        return cls(m["d_cca_mm"], m["E_kpa"], m["cimt"], m["mu_inf"], m["q_cca_mls"], m["ica_fraction"],
                   m["sbp"], m["dbp"], m["map"])


def cf_flows(factual: Patient, cf_map: float, mode: str = "classic", cfg: dict | None = None,
             p_out_mmhg: float = 0.0) -> tuple[float, float]:
    """Mean (ICA, ECA) flow in mL/s at a counterfactual MAP, given the factual flows and MAP.

    ICA: flat inside the autoregulation range, pressure-passive outside it (from the limit);
    ECA: pressure-passive. mode 'none' makes the ICA pressure-passive too."""
    cfg = cfg or load_config()
    q_ica = factual.q_cca_mls * factual.ica_fraction
    q_eca = factual.q_cca_mls - q_ica
    eca = q_eca * (cf_map - p_out_mmhg) / (factual.map - p_out_mmhg)
    if mode == "none":
        return q_ica * (cf_map - p_out_mmhg) / (factual.map - p_out_mmhg), eca
    lo, hi = cfg["autoregulation"][mode]["lo"], cfg["autoregulation"][mode]["hi"]
    # the factual flow is taken as the plateau flow; outside the plateau flow follows pressure from the limit
    clamp = min(max(cf_map, lo), hi)
    ica = q_ica * (cf_map - p_out_mmhg) / (clamp - p_out_mmhg)
    return ica, eca


class CarotidModel:
    def __init__(self, pt: Patient, cfg: dict | None = None, shape=None, dx: float = 2e-3,
                 q_ica_mls: float | None = None, q_eca_mls: float | None = None, geom: dict | None = None):
        """geom: unstressed geometry (r0, h0, length) of a factual model, kept under do() so the lumen
        follows the counterfactual pressure; E is still taken from pt."""
        self.cfg = cfg = cfg or load_config()
        self.pt = pt
        t, s = shape if shape is not None else load_shape()
        self.period = float(t[-1])
        q_ica = pt.q_cca_mls * pt.ica_fraction if q_ica_mls is None else q_ica_mls
        q_eca = pt.q_cca_mls * (1 - pt.ica_fraction) if q_eca_mls is None else q_eca_mls
        self.q = {"ica": q_ica * 1e-6, "eca": q_eca * 1e-6}
        self.q_mean = self.q["ica"] + self.q["eca"]
        self.inflow = periodic_interp(t, s * self.q_mean)
        self.blood = Blood(cfg["blood_density"]["value"], pt.mu_mpas * 1e-3)
        self.p_ext, self.p_out = cfg["p_ext"]["value"], cfg["p_out"]["value"]
        self.p_mean = pt.map * MMHG
        self.dx = dx

        E = pt.E_kpa * 1e3
        r_cca = pt.d_cca_mm * 1e-3 / 2
        h_over_r = pt.cimt_mm * 1e-3 / r_cca
        d = {"cca": pt.d_cca_mm * 1e-3}
        d["ica"] = d["cca"] * cfg["ica_cca_diameter_ratio"]["value"]
        d["eca"] = d["ica"] * cfg["eca_ica_diameter_ratio"]["value"]
        if geom is not None:
            self.geom = {n: {**g, "E": E} for n, g in geom.items()}
            return
        self.geom = {}
        for n in ("cca", "ica", "eca"):
            A0 = a0_from_mean_diameter(d[n], self.p_mean, E, h_over_r, self.p_ext)
            r0 = math.sqrt(A0 / math.pi)
            self.geom[n] = dict(length=cfg[f"length_{n}"]["value"], r0=r0, E=E, h0=h_over_r * r0)

    def _r1(self, n: str) -> float:
        g = self.geom[n]
        seg = Segment(n, g["length"], g["r0"], g["E"], g["h0"])
        A = ((self.p_mean - self.p_ext) / seg.beta + math.sqrt(seg.area0)) ** 2
        c = math.sqrt(seg.beta / (2 * self.blood.rho)) * A ** 0.25
        return self.blood.rho * c / A

    def build(self, c_total: float) -> Network:
        gam = self.cfg["gamma_profile"]["value"]
        segs = [Segment("cca", gamma=gam, **self.geom["cca"])]
        for n in ("ica", "eca"):
            rt = (self.p_mean - self.p_out) / self.q[n]
            r1 = self._r1(n)
            if r1 >= rt:
                raise ValueError(f"{n}: characteristic impedance exceeds total resistance")
            segs.append(Segment(n, gamma=gam, windkessel=(r1, rt - r1, c_total * self.q[n] / self.q_mean),
                                **self.geom[n]))
        return Network(segs, {"cca": ["ica", "eca"]}, "cca", self.inflow, self.blood, dx=self.dx,
                       p_ext=self.p_ext, p_out=self.p_out, p_init=self.p_mean)

    def simulate(self, c_total: float, tol: float = 1e-3) -> dict:
        net = self.build(c_total)
        probes = {"cca_in": Probe("cca", 0.0), "cca_mid": Probe("cca", 0.5), "ica_out": Probe("ica", 1.0),
                  "eca_out": Probe("eca", 1.0), "ica_in": Probe("ica", 0.0)}
        cycles = net.run_periodic(self.period, list(probes.values()), tol=tol)
        out = {k: p.arrays() for k, p in probes.items()}
        out["cycles"] = cycles
        return out

    def calibrate(self, target_pp_mmhg: float | None = None, tol_mmhg: float = 0.5, max_it: int = 12) -> tuple[float, dict]:
        """Total compliance that gives the target CCA inlet pulse pressure (secant on log C)."""
        if target_pp_mmhg is None:
            target_pp_mmhg = (self.pt.sbp - self.pt.dbp) / self.cfg["pp_amplification"]["value"]
        r_tot = (self.p_mean - self.p_out) / self.q_mean
        x0, x1 = math.log(1.0 / r_tot), math.log(0.5 / r_tot)      # RC time constant 1 s and 0.5 s
        f = {}

        def pp(x):
            if x not in f:
                s = self.simulate(math.exp(x))
                p = s["cca_in"]["p"] / MMHG
                f[x] = (p.max() - p.min() - target_pp_mmhg, s)
            return f[x][0]

        for _ in range(max_it):
            f0, f1 = pp(x0), pp(x1)
            if abs(f1) < tol_mmhg:
                return math.exp(x1), f[x1][1]
            x0, x1 = x1, x1 - f1 * (x1 - x0) / (f1 - f0)
            x1 = min(max(x1, math.log(0.02 / r_tot)), math.log(5.0 / r_tot))
        raise RuntimeError(f"compliance calibration did not reach PP {target_pp_mmhg:.1f} mmHg")


def summary(sim: dict, period: float) -> dict:
    """Clinical summaries of one simulated cycle."""
    def mean(a, k):
        return float(np.trapezoid(a[k], a["t"]) / period)
    cin, ica, eca = sim["cca_in"], sim["ica_in"], sim["eca_out"]
    A = sim["cca_mid"]["a"]
    return {
        "p_sys_mmhg": float(cin["p"].max() / MMHG), "p_dia_mmhg": float(cin["p"].min() / MMHG),
        "p_mean_mmhg": mean(cin, "p") / MMHG,
        "q_cca_mls": mean(cin, "q") * 1e6, "q_ica_mls": mean(ica, "q") * 1e6, "q_eca_mls": mean(eca, "q") * 1e6,
        "q_cca_peak_mls": float(cin["q"].max() * 1e6),
        "distension_pct": float(100 * (math.sqrt(A.max()) - math.sqrt(A.min())) / math.sqrt(A.min())),
        "cycles": sim["cycles"],
    }

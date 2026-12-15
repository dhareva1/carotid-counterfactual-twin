"""S3: patient-specific CCA-ICA-ECA 1D model built from the S2 mediators.

Inputs (one patient, factual or counterfactual), as returned by scm.mediators:
d_cca_mm, E_kpa, cimt (mm, used as wall thickness), mu_inf (mPa s), q_cca_mls, ica_fraction,
sbp, dbp, map (mmHg).

Steps
1. Geometry: CCA lumen diameter from the SCM, taken as end-diastolic, is the tube-law reference
   at p_ref = DBP (as in Boileau et al. 2015); ICA and ECA from published diameter ratios; wall
   thickness = cIMT, same h/r and E in the three segments.
2. Outlets: R_total = (MAP - p_out) / Q_branch, R1 = rho c / A at the outlet, R2 = R_total - R1;
   compliance split by flow, total compliance calibrated so that the simulated CCA pulse pressure
   equals (SBP - DBP) / pp_amplification.
3. Inflow: the Boileau et al. (2015) CCA waveform shape scaled to q_cca.

Counterfactual flows (autoregulation) are set by `cf_flows` before the model is built.

Stenosis (optional, S4): the ICA is split at `position` (fraction of its length) into "ica" and
"ica_d", joined by a lumped stenosis with the CFD surrogate loss (carotwin.stenosis):
dP = Kv mu Q/(A0 D) + Kt rho/(2 A0^2) (A0/A1 - 1)^2 Q|Q| + Ku rho Ls/A0 dQ/dt, with D and A0 the ICA
reference lumen. The CFD loss is the excess over a uniform tube, so the two ICA segments keep their own
friction. The distal ICA resistance is lowered by the mean stenosis loss so that the prescribed ICA
flow is kept (a distal bed that autoregulates); whether the distal pressure is still inside the
autoregulation range is reported (`summary`).

Collateral (circle of Willis): the ipsilateral bed also receives q_c = (MAP - p_d) / R_c, with p_d the
distal mean pressure and R_c set from the carotid stump index (configs, "collateral"); the ICA then carries
bed demand - q_c. The collateral enters the mean balance only: the distal ICA Windkessel resistance is
(p_d - p_out) / q_ica, so the 1D ICA sees the right mean load (its pulsatile load is approximate).
Parameters and sources: configs/s3_carotid.json.
"""
from __future__ import annotations

import json
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .oned import Blood, Network, Probe, Segment, periodic_interp
from .oned_jit import FastNetwork
from .stenosis import StenosisSurrogate

ROOT = Path(__file__).resolve().parents[2]
MMHG = 133.322
SEGMENTS = ("cca", "ica", "eca")
SURROGATE = ROOT / "results" / "s4_fit.json"


@dataclass
class Stenosis:
    nascet: float                 # diameter reduction 1 - d_t / D (NASCET)
    length_ratio: float = 2.0     # Ls / D
    position: float = 0.3         # along the ICA, fraction of its length


def load_config(path: str | Path = ROOT / "configs" / "s3_carotid.json") -> dict:
    return json.loads(Path(path).read_text())


def load_shape(path: str | Path = ROOT / "data" / "benchmark" / "cca_inlet.dat") -> tuple[np.ndarray, np.ndarray]:
    """Inflow shape normalised to mean 1 over one period."""
    d = np.loadtxt(path)
    t, q = d[:, 0], d[:, 1]
    return t, q / (np.trapezoid(q, t) / t[-1])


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
                 q_ica_mls: float | None = None, q_eca_mls: float | None = None, geom: dict | None = None,
                 stenosis: Stenosis | None = None, surrogate: StenosisSurrogate | None = None,
                 autoregulation: str = "classic", stump_index: float | None = None):
        """The tube law is referenced to the end-diastolic state, as in Boileau et al. (2015):
        p = p_ref + beta (sqrt(A) - sqrt(A_ref)), with p_ref = DBP, A_ref from the SCM diameter (taken as
        end-diastolic) and h = cIMT. geom: reference state of a factual model ({"p_ref": ..., "cca": {...},
        ...}), kept under do() so the lumen follows the counterfactual pressure; E is still taken from pt.

        stenosis: ICA lesion (see module docstring). The ICA flow given (q_ica_mls or the patient's) is the
        flow without the lesion; with it, `autoregulation` ('classic', 'narrow' or 'none', as in cf_flows)
        decides how much of it is kept, see `stenosed_ica_flow`. stump_index: collateral capacity as
        stump pressure / MAP (default from the config; 0 = no collateral), see `collateral_resistance`."""
        self.cfg = cfg = cfg or load_config()
        self.pt = pt
        t, s = shape if shape is not None else load_shape()
        self.period = float(t[-1])
        q_ica = pt.q_cca_mls * pt.ica_fraction if q_ica_mls is None else q_ica_mls
        q_eca = pt.q_cca_mls * (1 - pt.ica_fraction) if q_eca_mls is None else q_eca_mls
        self.q = {"ica": q_ica * 1e-6, "eca": q_eca * 1e-6}
        self.shape = (t, s)
        self.blood = Blood(cfg["blood_density"]["value"], pt.mu_mpas * 1e-3)
        self.p_out = cfg["p_out"]["value"]
        self.p_mean = pt.map * MMHG
        self.dx = dx

        E = pt.E_kpa * 1e3
        r_cca = pt.d_cca_mm * 1e-3 / 2
        h_over_r = pt.cimt_mm * 1e-3 / r_cca
        d = {"cca": pt.d_cca_mm * 1e-3}
        d["ica"] = d["cca"] * cfg["ica_cca_diameter_ratio"]["value"]
        d["eca"] = d["ica"] * cfg["eca_ica_diameter_ratio"]["value"]
        if geom is not None:
            self.p_ext = geom["p_ref"]
            self.geom = {"p_ref": geom["p_ref"], **{n: {**geom[n], "E": E} for n in SEGMENTS}}
        else:
            self.p_ext = pt.dbp * MMHG
            self.geom = {"p_ref": self.p_ext}
            for n in SEGMENTS:
                r = d[n] / 2
                self.geom[n] = dict(length=cfg[f"length_{n}"]["value"], r0=r, E=E, h0=h_over_r * r)

        self.stenosis, self.surrogate, self.autoregulation = None, None, autoregulation
        self.q_ica_free = self.q["ica"]
        self.stump_index = cfg["collateral"]["stump_index"]["value"] if stump_index is None else stump_index
        if not 0 <= self.stump_index < 1:
            raise ValueError("stump_index must be in [0, 1)")
        self.q_collateral = 0.0
        if stenosis is not None and stenosis.nascet > 0:
            self.stenosis = stenosis
            self.surrogate = surrogate or StenosisSurrogate.load(SURROGATE)
            self.q["ica"] = self.stenosed_ica_flow()
            self.q_collateral = self.collateral_flow(self.p_mean - self.stenosis_mean_loss())
        self.q_mean = self.q["ica"] + self.q["eca"]
        self.table = (t, s * self.q_mean)
        self.inflow = periodic_interp(*self.table)

    def _r1(self, n: str) -> float:
        g = self.geom[n]
        seg = Segment(n, g["length"], g["r0"], g["E"], g["h0"])
        A = ((self.p_mean - self.p_ext) / seg.beta + math.sqrt(seg.area0)) ** 2
        c = math.sqrt(seg.beta / (2 * self.blood.rho)) * A ** 0.25
        return self.blood.rho * c / A

    def stenosis_loss_coefficients(self) -> tuple[float, float, float]:
        """(a_v, a_t, a_u) in SI of dP = a_v Q + a_t Q|Q| + a_u dQ/dt for the ICA stenosis."""
        st, g = self.stenosis, self.geom["ica"]
        D = 2 * g["r0"]
        a0 = math.pi * D ** 2 / 4
        kv, kt = (float(k[0]) for k in self.surrogate.coefficients(st.nascet, st.length_ratio))
        r = (1 - st.nascet) ** -2
        mu, rho = self.blood.mu, self.blood.rho
        return (kv * mu / (a0 * D), kt * rho / (2 * a0 ** 2) * (r - 1) ** 2,
                self.surrogate.ku * rho * st.length_ratio * D / a0)

    def stenosis_mean_loss(self, q_ica: float | None = None) -> float:
        """Quasi-steady mean loss (Pa) over the inflow shape scaled to the mean ICA flow q_ica (m3/s)."""
        av, at, _ = self.stenosis_loss_coefficients()
        t, s = self.shape
        q = (self.q["ica"] if q_ica is None else q_ica) * s
        return float(np.trapezoid(av * q + at * q * np.abs(q), t) / self.period)

    def bed_demand(self, p_d: float) -> float:
        """Mean flow (m3/s) the ipsilateral ICA bed takes at distal mean pressure p_d (Pa): the lesion-free
        flow q0 at or above the lower autoregulation limit, and (p_d - p_out) / R_min below it, with
        R_min = (lower limit - p_out) / q0 (fully dilated bed). With autoregulation 'none' the bed keeps its
        lesion-free resistance (MAP - p_out) / q0."""
        q0 = self.q_ica_free
        if self.autoregulation == "none":
            return q0 * (p_d - self.p_out) / (self.p_mean - self.p_out)
        lo = self.cfg["autoregulation"][self.autoregulation]["lo"] * MMHG
        return q0 if p_d >= lo else q0 * (p_d - self.p_out) / (lo - self.p_out)

    def collateral_resistance(self) -> float:
        """Effective collateral resistance R_c (Pa s/m3) from the stump index SI: with the ICA occluded the
        distal pressure is the stump pressure SI MAP and the bed is fed by the collateral alone, so
        R_c = (MAP - SI MAP) / demand(SI MAP). inf when SI = 0 (no collateral)."""
        if self.stump_index == 0:
            return math.inf
        ps = self.stump_index * self.p_mean
        return (self.p_mean - ps) / self.bed_demand(ps)

    def collateral_flow(self, p_d: float) -> float:
        """Mean collateral inflow (m3/s) to the ipsilateral bed at distal mean pressure p_d (Pa)."""
        return (self.p_mean - p_d) / self.collateral_resistance()

    def stenosed_ica_flow(self) -> float:
        """Mean ICA flow q (m3/s) with the lesion: the distal mean pressure is p_d = MAP - dP(q) and the bed
        balance is q + collateral_flow(p_d) = bed_demand(p_d). Without collateral this keeps the lesion-free
        flow while p_d stays at or above the lower autoregulation limit and lets it fall below it. The left
        side minus the right grows with q, so the root in (0, q0] is unique."""
        from scipy.optimize import brentq

        def f(q):
            p_d = self.p_mean - self.stenosis_mean_loss(q)
            return q + self.collateral_flow(p_d) - self.bed_demand(p_d)

        q0 = self.q_ica_free
        if f(q0) <= 0:
            return q0
        return brentq(f, 1e-12, q0, xtol=1e-14, rtol=1e-10)

    def build(self, c_total: float, engine: str = "jit"):
        gam = self.cfg["gamma_profile"]["value"]
        segs = [Segment("cca", gamma=gam, **self.geom["cca"])]
        stenoses = None
        for n in ("ica", "eca"):
            rt = (self.p_mean - self.p_out) / self.q[n]
            if n == "ica" and self.stenosis is not None:
                rt -= self.stenosis_mean_loss() / self.q[n]
            r1 = self._r1(n)
            if r1 >= rt:
                raise ValueError(f"{n}: characteristic impedance exceeds total resistance")
            wk = (r1, rt - r1, c_total * self.q[n] / self.q_mean)
            g = self.geom[n]
            if n == "ica" and self.stenosis is not None:
                if engine != "jit":
                    raise ValueError("the stenosis element is only in the compiled engine")
                lp = g["length"] * self.stenosis.position
                segs.append(Segment("ica", gamma=gam, **{**g, "length": lp}))
                segs.append(Segment("ica_d", gamma=gam, windkessel=wk, **{**g, "length": g["length"] - lp}))
                stenoses = {"ica": ("ica_d", self.stenosis_loss_coefficients())}
            else:
                segs.append(Segment(n, gamma=gam, windkessel=wk, **g))
        if engine == "jit":
            return FastNetwork(segs, {"cca": ["ica", "eca"]}, "cca", self.table, self.blood, dx=self.dx,
                               p_ext=self.p_ext, p_out=self.p_out, p_init=self.p_mean, stenoses=stenoses)
        return Network(segs, {"cca": ["ica", "eca"]}, "cca", self.inflow, self.blood, dx=self.dx,
                       p_ext=self.p_ext, p_out=self.p_out, p_init=self.p_mean)

    def simulate(self, c_total: float, tol: float = 1e-3, engine: str = "jit") -> dict:
        net = self.build(c_total, engine)
        probes = {"cca_in": Probe("cca", 0.0), "cca_mid": Probe("cca", 0.5), "ica_out": Probe("ica", 1.0),
                  "eca_out": Probe("eca", 1.0), "ica_in": Probe("ica", 0.0)}
        if self.stenosis is not None:
            probes["ica_out"] = Probe("ica_d", 1.0)
            probes["sten_pre"] = Probe("ica", 1.0)
            probes["sten_post"] = Probe("ica_d", 0.0)
        cycles = net.run_periodic(self.period, list(probes.values()), tol=tol)
        out = {k: p.arrays() for k, p in probes.items()}
        out["cycles"] = cycles
        if self.stenosis is not None:
            st, D = self.stenosis, 2 * self.geom["ica"]["r0"]
            q = out["sten_pre"]["q"]
            p_d = float(np.mean(out["ica_out"]["p"]))        # bed inlet, where the Windkessel sits
            out["stenosis"] = {"nascet": st.nascet, "length_ratio": st.length_ratio,
                               "stump_index": self.stump_index, "q_collateral": self.collateral_flow(p_d),
                               "geometry_in_range": bool(self.surrogate.in_hull(st.nascet, st.length_ratio)[0]),
                               "re_peak": float(self.surrogate.reynolds(np.max(np.abs(q)), D, self.blood.mu,
                                                                        self.blood.rho)),
                               "re_max": float(self.surrogate.max_reynolds(st.nascet, st.length_ratio)[0])}
            out["stenosis"]["in_range"] = bool(self.surrogate.in_range(st.nascet, st.length_ratio,
                                                                       out["stenosis"]["re_peak"])[0])
            if self.surrogate.u_ratio is not None:
                out["stenosis"]["psv"] = float(np.max(self.surrogate.peak_velocity(
                    q, st.nascet, D, self.blood.mu, self.blood.rho)))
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
        t = a["t"]
        if np.allclose(np.diff(t), t[1] - t[0]) and abs(t[-1] + (t[1] - t[0]) - period) < 1e-9:
            return float(np.mean(a[k]))          # uniform grid over exactly one period
        return float(np.trapezoid(a[k], t) / period)
    cin, ica, eca = sim["cca_in"], sim["ica_in"], sim["eca_out"]
    A = sim["cca_mid"]["a"]
    extra = {}
    if "sten_pre" in sim:
        dp = (sim["sten_pre"]["p"] - sim["sten_post"]["p"]) / MMHG
        extra = {"stenosis_dp_mean_mmhg": float(np.mean(dp)), "stenosis_dp_peak_mmhg": float(dp.max()),
                 "ica_distal_p_mean_mmhg": mean(sim["sten_post"], "p") / MMHG,
                 "psv_cm_s": 100 * sim["stenosis"]["psv"] if "psv" in sim["stenosis"] else None,
                 "stenosis_in_range": sim["stenosis"]["in_range"],
                 "stenosis_re_peak": sim["stenosis"]["re_peak"], "stenosis_re_max": sim["stenosis"]["re_max"],
                 "q_collateral_mls": sim["stenosis"]["q_collateral"] * 1e6,
                 "q_bed_mls": mean(ica, "q") * 1e6 + sim["stenosis"]["q_collateral"] * 1e6}
    return {**extra,
        "p_sys_mmhg": float(cin["p"].max() / MMHG), "p_dia_mmhg": float(cin["p"].min() / MMHG),
        "p_mean_mmhg": mean(cin, "p") / MMHG,
        "q_cca_mls": mean(cin, "q") * 1e6, "q_ica_mls": mean(ica, "q") * 1e6, "q_eca_mls": mean(eca, "q") * 1e6,
        "q_cca_peak_mls": float(cin["q"].max() * 1e6),
        "distension_pct": float(100 * (math.sqrt(A.max()) - math.sqrt(A.min())) / math.sqrt(A.min())),
        "cycles": sim["cycles"],
    }

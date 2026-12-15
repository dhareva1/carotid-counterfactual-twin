"""Pulsatile (URANS) stenosis runs for the inertance coefficient Ku of the Young-Tsai loss model.

    dP_excess(t) = Kv mu Q/(A0 D) + Kt rho/(2 A0^2) (A0/A1 - 1)^2 Q|Q| + Ku rho Ls/A0 dQ/dt

Kv and Kt come from the steady sweep of the same geometry; Ku is the one coefficient fitted here.

Set-up. The axisymmetric wedge and turbulence model of the steady sweep (cfd.write_case), solved with
pimpleFoam. Inflow: the fully developed Womersley profile of a periodic flow Q(t), written to
constant/boundaryData for timeVaryingMappedFixedValue (the image has no compiler, so no coded BC).
Pressure: area average over cutting planes at the stations of cfd.pressure_loss, every few steps.
The excess loss subtracts the analytic Womersley drop of the unobstructed tube over the same distance;
a stenosis-free CFD run checks that subtraction (and the inflow profile).
"""
from __future__ import annotations

import json
import math
import re
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np
from scipy.special import jv

from . import cfd
from .cfd import HEADER, DockerFoam, StenosisCase


# ------------------------------------------------------------------------------------------- Womersley

@dataclass
class Waveform:
    """Periodic flow Q(t) = mean_flow * shape(t); shape from one period of samples (last = first allowed)."""
    t: np.ndarray
    q: np.ndarray
    n_harmonics: int = 30

    def __post_init__(self):
        t, q = np.asarray(self.t, float), np.asarray(self.q, float)
        if np.isclose(q[0], q[-1]) and len(q) > 2:
            t, q = t[:-1], q[:-1]
        self.period = float(t[1] - t[0]) * len(t)
        c = np.fft.rfft(q) / len(q)
        self.coef = c[: self.n_harmonics + 1] / c[0].real      # normalised: mean 1

    @property
    def omega(self) -> float:
        return 2 * math.pi / self.period

    def shape(self, t) -> np.ndarray:
        t = np.atleast_1d(np.asarray(t, float))
        n = np.arange(len(self.coef))
        e = np.exp(1j * self.omega * np.outer(t, n))
        w = np.where(n == 0, 1.0, 2.0)
        return (e * (w * self.coef)).sum(axis=1).real

    def dshape(self, t) -> np.ndarray:
        t = np.atleast_1d(np.asarray(t, float))
        n = np.arange(len(self.coef))
        e = np.exp(1j * self.omega * np.outer(t, n))
        w = np.where(n == 0, 1.0, 2.0)
        return (e * (w * self.coef * 1j * self.omega * n)).sum(axis=1).real


def _lam(alpha: float) -> complex:
    return alpha * (1j) ** 1.5


def womersley_velocity(r: np.ndarray, t: np.ndarray, wf: Waveform, mean_flow: float, R: float, nu: float) -> np.ndarray:
    """Axial velocity u(t, r) (shape len(t) x len(r)) of fully developed periodic flow in a rigid tube."""
    r = np.asarray(r, float) / R
    t = np.atleast_1d(np.asarray(t, float))
    u = np.outer(np.ones_like(t), 2 * (1 - r ** 2)) * (wf.coef[0].real * mean_flow / (math.pi * R ** 2))
    for n in range(1, len(wf.coef)):
        a = R * math.sqrt(n * wf.omega / nu)
        L = _lam(a)
        f10 = 2 * jv(1, L) / (L * jv(0, L))
        prof = (1 - jv(0, L * r) / jv(0, L)) / (1 - f10)              # mean of prof over the area is 1
        qn = 2 * wf.coef[n] * mean_flow / (math.pi * R ** 2)
        u += np.outer(np.exp(1j * n * wf.omega * t), qn * prof).real
    return u


def womersley_gradient(t: np.ndarray, wf: Waveform, mean_flow: float, R: float, mu: float, rho: float) -> np.ndarray:
    """-dp/dx (Pa/m) of the same flow."""
    t = np.atleast_1d(np.asarray(t, float))
    g = np.full_like(t, 8 * mu * mean_flow * wf.coef[0].real / (math.pi * R ** 4))
    nu = mu / rho
    for n in range(1, len(wf.coef)):
        w = n * wf.omega
        a = R * math.sqrt(w / nu)
        L = _lam(a)
        f10 = 2 * jv(1, L) / (L * jv(0, L))
        qn = 2 * wf.coef[n] * mean_flow
        g += (np.exp(1j * w * t) * qn * 1j * w * rho / (math.pi * R ** 2 * (1 - f10))).real
    return g


# ------------------------------------------------------------------------------------------- case

@dataclass
class PulseSpec:
    case: StenosisCase                      # re_d sets the MEAN flow
    wf: Waveform = field(repr=False)
    cycles: int = 2
    samples_per_period: int = 220          # boundaryData times
    max_co: float = 1.5
    n_outer: int = 2
    sample_every: int = 2                  # time steps between pressure samples

    def tag(self) -> str:
        return "pulse_" + self.case.tag()


def _time_name(t: float) -> str:
    return f"{t:.10g}"


NON_ORTH_LIMIT = 30.0


def max_non_orthogonality(case: Path) -> float:
    """Max mesh non-orthogonality (deg) from log.checkMesh (0 if not found)."""
    import re
    log = Path(case) / "log.checkMesh"
    m = re.search(r"Mesh non-orthogonality Max:\s*([0-9.eE+-]+)", log.read_text(errors="replace")) if log.exists() else None
    return float(m.group(1)) if m else 0.0


def write_pulse_case(case: Path, spec: PulseSpec, foam: DockerFoam) -> None:
    c, wf = spec.case, spec.wf
    case = Path(case)
    cfd.write_case(case, c)
    foam.run(case, "blockMesh", log="log.blockMesh")
    cfd.apply_stenosis(case, c)
    foam.run(case, "checkMesh", log="log.checkMesh", check=False)
    # short, steep lesions give non-orthogonality up to ~40 deg; without a non-orthogonal corrector the
    # pressure of those runs turned to noise (2026-12-15: 57% Ls/D 1.23 and 69% Ls/D 1.30)
    non_orth = max_non_orthogonality(case)
    n_non_orth = 1 if non_orth > NON_ORTH_LIMIT else 0
    max_co = min(spec.max_co, 0.8) if non_orth > NON_ORTH_LIMIT else spec.max_co
    loss_ref = cfd.pressure_loss({"x": np.array([0.0, 1.0]), "p": np.zeros(2)}, c)   # station positions only
    xa, xb = loss_ref["x_a"], loss_ref["x_b"]
    t_end = spec.cycles * wf.period

    def plane(name, x):
        return f"""
    {name}
    {{
        type            surfaceFieldValue;
        libs            (fieldFunctionObjects);
        regionType      sampledSurface;
        name            {name};
        sampledSurfaceDict
        {{
            type        cuttingPlane;
            planeType   pointAndNormal;
            pointAndNormalDict {{ point ({x:.10g} 0 0); normal (1 0 0); }}
            interpolate false;
        }}
        operation       areaAverage;
        fields          (p);
        writeFields     false;
        writeControl    timeStep;
        writeInterval   {spec.sample_every};
        log             false;
    }}"""
    (case / "system" / "controlDict").write_text(HEADER.format(cls="dictionary", obj="controlDict") + f"""
application     pimpleFoam;
startFrom       latestTime;
startTime       0;
stopAt          endTime;
endTime         {t_end:.10g};
deltaT          1e-5;
adjustTimeStep  yes;
maxCo           {max_co};
writeControl    adjustable;
writeInterval   {wf.period:.10g};
purgeWrite      2;
writeFormat     ascii;
writePrecision  10;
timePrecision   10;
runTimeModifiable false;
functions
{{{plane("pa", xa)}{plane("pb", xb)}
}}
""")
    fs = case / "system" / "fvSchemes"
    fs.write_text(fs.read_text().replace("ddtSchemes      { default steadyState; }", "ddtSchemes      { default backward; }"))
    rans = c.model != "laminar"
    turb = """
    "(k|omega)Final" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-9; relTol 0; }
    "(k|omega)" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-9; relTol 0.05; }""" if rans else ""
    (case / "system" / "fvSolution").write_text(HEADER.format(cls="dictionary", obj="fvSolution") + f"""
solvers
{{
    p {{ solver GAMG; smoother GaussSeidel; tolerance 1e-7; relTol 0.05; }}
    pFinal {{ $p; relTol 0.01; }}
    "(U|UFinal)" {{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-9; relTol 0; }}{turb}
}}
PIMPLE {{ nOuterCorrectors {spec.n_outer}; nCorrectors 2; nNonOrthogonalCorrectors {n_non_orth}; }}
""")
    # inlet face centres -> boundaryData
    foam.run(case, "postProcess -time 0 -func writeCellCentres", log="log.centres")
    Cf = cfd._boundary_field(case / "0" / "C", "inlet", 3)
    (case / "0" / "C").unlink(missing_ok=True)
    for f in ("Cx", "Cy", "Cz"):
        (case / "0" / f).unlink(missing_ok=True)
    r = np.hypot(Cf[:, 1], Cf[:, 2])
    bd = case / "constant" / "boundaryData" / "inlet"
    bd.mkdir(parents=True, exist_ok=True)
    (bd / "points").write_text(f"{len(Cf)}\n(\n" + "\n".join(f"({x:.12g} {y:.12g} {z:.12g})" for x, y, z in Cf) + "\n)\n")
    np.save(case / "inlet_r.npy", r)
    _write_inflow(case, spec, 0, spec.cycles)
    Ufile = case / "0" / "U"
    txt = Ufile.read_text()
    txt = re.sub(r"inlet \{ type fixedProfile;[^}]*\}",
                 "inlet { type timeVaryingMappedFixedValue; mapMethod nearest; offset (0 0 0); setAverage false; }", txt)
    Ufile.write_text(txt)
    (case / "pulse.json").write_text(json.dumps({"case": asdict(c), "period": wf.period, "cycles": spec.cycles,
                                                 "x_a": xa, "x_b": xb, "t_end": t_end}, indent=1))


def _write_inflow(case: Path, spec: PulseSpec, cycle_from: int, cycle_to: int) -> None:
    c, wf = spec.case, spec.wf
    bd = Path(case) / "constant" / "boundaryData" / "inlet"
    if (Path(case) / "inlet_r.npy").exists():
        r = np.load(Path(case) / "inlet_r.npy")
    else:                                            # cases written before inlet_r.npy was saved
        txt = (bd / "points").read_text()
        pts = np.array(txt[txt.index("(") + 1:txt.rindex(")")].replace("(", " ").replace(")", " ").split(),
                       dtype=float).reshape(-1, 3)
        r = np.hypot(pts[:, 1], pts[:, 2])
    k = np.arange(cycle_from * spec.samples_per_period, cycle_to * spec.samples_per_period + 2)
    ts = k * wf.period / spec.samples_per_period
    U = womersley_velocity(r, ts, wf, c.flow, c.r0, c.nu)
    for t, u in zip(ts, U):
        d = bd / _time_name(t)
        d.mkdir(exist_ok=True)
        (d / "U").write_text(f"{len(u)}\n(\n" + "\n".join(f"({ui:.10g} 0 0)" for ui in u) + "\n)\n")


def extend_pulse(case: Path, spec: PulseSpec) -> bool:
    """Extend a finished case to spec.cycles (more boundaryData, later endTime); True if extended."""
    case = Path(case)
    meta = json.loads((case / "pulse.json").read_text())
    if meta["cycles"] >= spec.cycles:
        return False
    _write_inflow(case, spec, meta["cycles"], spec.cycles)
    t_end = spec.cycles * spec.wf.period
    cd = case / "system" / "controlDict"
    cd.write_text(re.sub(r"endTime\s+[^;]+;", f"endTime         {t_end:.10g};", cd.read_text(), count=1))
    meta.update(cycles=spec.cycles, t_end=t_end)
    (case / "pulse.json").write_text(json.dumps(meta, indent=1))
    (case / "result.json").unlink(missing_ok=True)
    return True


def complete_cycles(t: np.ndarray, period: float) -> int:
    """Complete cycles in a sampled record: the last sample lies up to a few time steps before the end of
    the run, so a cycle counts as complete when the record reaches within 1% of a period of its end."""
    return int(np.floor(t[-1] / period + 0.01))


def cycle_change(t: np.ndarray, y: np.ndarray, period: float, n: int = 400) -> float:
    """RMS difference of y between the last two complete cycles, on a uniform grid."""
    k = complete_cycles(t, period)
    if k < 2:
        return float("nan")
    g = np.linspace(0, period, n, endpoint=False) + 0.5 * period / n
    a = np.interp(g + (k - 2) * period, t, y)
    b = np.interp(g + (k - 1) * period, t, y)
    return float(np.sqrt(np.mean((a - b) ** 2)))


def read_planes(case: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """t, p_a, p_b (kinematic) from the cutting-plane averages, all restarts concatenated."""
    out = {}
    for name in ("pa", "pb"):
        rows = []
        for f in sorted((Path(case) / "postProcessing" / name).glob("*/surfaceFieldValue.dat"),
                        key=lambda p: float(p.parent.name)):
            a = np.loadtxt(f, comments="#")
            rows.append(a.reshape(-1, a.shape[-1])[:, :2])
        a = np.vstack(rows)
        _, idx = np.unique(a[:, 0], return_index=True)
        out[name] = a[idx]
    t = np.intersect1d(out["pa"][:, 0], out["pb"][:, 0])
    pa = np.interp(t, *out["pa"].T)
    pb = np.interp(t, *out["pb"].T)
    return t, pa, pb


def run_pulse(foam: DockerFoam, case: Path, spec: PulseSpec) -> dict:
    """Run (restartable) and return the last-cycle time series of the excess loss and its Q, dQ/dt."""
    import time
    case = Path(case)
    c, wf = spec.case, spec.wf
    if not (case / "pulse.json").exists():
        write_pulse_case(case, spec, foam)
    else:
        extend_pulse(case, spec)
    t0 = time.time()
    foam.run(case, "pimpleFoam", log=f"log.pimpleFoam.{int(t0)}")
    meta = json.loads((case / "pulse.json").read_text())
    t, pa, pb = read_planes(case)
    dp = (pa - pb) * c.density
    tube = womersley_gradient(t, wf, c.flow, c.r0, c.viscosity, c.density) * (meta["x_b"] - meta["x_a"])
    q = c.flow * wf.shape(t)
    dq = c.flow * wf.dshape(t)
    ex = dp - tube
    last = t >= t[-1] - wf.period + 1e-12
    per = cycle_change(t, ex, wf.period)                     # Pa
    np.savez_compressed(case / "pulse.npz", t=t, dp=dp, tube=tube, q=q, dq=dq)
    res = {"tag": spec.tag(), "case": asdict(c), "period": wf.period, "cycles": spec.cycles,
           "cycle_change_pa": per, "excess_rms_pa": float(np.sqrt(np.mean(ex[last] ** 2))), "wall_s": time.time() - t0, "n_samples_last": int(last.sum())}
    (case / "result.json").write_text(json.dumps(res, indent=1))
    return res

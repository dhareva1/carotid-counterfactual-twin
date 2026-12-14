"""S3: 1D pulsatile blood flow in a network of elastic arteries.

Equations per segment (area A, flow Q, flat velocity profile in the convective term, alpha = 1),
as in Boileau et al. (2015, Int J Numer Method Biomed Eng 31:e02732):

    dA/dt + dQ/dx = 0
    dQ/dt + d/dx(Q^2/A) + (A/rho) dp/dx = -K_R Q/A,     K_R = 2 (gamma + 2) pi mu / rho
    p = p_ext + beta (sqrt(A) - sqrt(A0)),              beta = (4/3) sqrt(pi) E h0 / A0
    c(A) = sqrt(beta / (2 rho)) A^(1/4)

gamma is the velocity-profile exponent (gamma = 2: Poiseuille, gamma = 9: blunt profile).

Numerics. Interior nodes: two-step (Richtmyer) Lax-Wendroff in conservative form, second order.
End nodes: Riemann invariants W1,2 = u +- 4 (c - c0), the outgoing one traced back along its
characteristic over one step (linear interpolation, friction added along the path), then

* inlet: prescribed Q(t);
* junction: conservation of mass and continuity of total pressure p + rho u^2 / 2 between the
  parent end and every daughter start (Newton on the end areas);
* outlet: three-element Windkessel R1-C-R2 (Alastruey et al. 2008, J Biomech 41:3051 coupling):
  p - p_c = R1 Q at the end node, C dp_c/dt = Q - (p_c - p_out)/R2;
* or absorbing (incoming invariant set to zero), used by the verification tests.

The node grid is uniform in each segment (spacing close to dx); the time step is shared by the
network and set by the CFL condition. Units are SI throughout.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Callable, Optional

import numpy as np


@dataclass(frozen=True)
class Blood:
    rho: float = 1060.0       # kg/m3
    mu: float = 4.0e-3        # Pa s


@dataclass
class Segment:
    name: str
    length: float             # m
    r0: float                 # m, lumen radius at p = p_ext
    E: float                  # Pa
    h0: float                 # m, wall thickness
    gamma: float = 9.0        # velocity-profile exponent for the friction term
    windkessel: Optional[tuple[float, float, float]] = None   # (R1, R2, C) in SI, if a terminal outlet
    absorbing: bool = False   # terminal outlet with no reflection (verification only)

    @property
    def area0(self) -> float:
        return math.pi * self.r0 ** 2

    @property
    def beta(self) -> float:
        return 4.0 / 3.0 * math.sqrt(math.pi) * self.E * self.h0 / self.area0


@dataclass
class Probe:
    segment: str
    fraction: float           # 0 = segment inlet, 1 = segment outlet
    t: list = field(default_factory=list)
    p: list = field(default_factory=list)
    q: list = field(default_factory=list)
    a: list = field(default_factory=list)

    def arrays(self) -> dict[str, np.ndarray]:
        return {"t": np.array(self.t), "p": np.array(self.p), "q": np.array(self.q), "a": np.array(self.a)}


class _Vessel:
    """State and constants of one segment."""

    def __init__(self, seg: Segment, blood: Blood, dx: float, p_ext: float, p_init: float):
        self.seg = seg
        self.n = max(5, int(round(seg.length / dx)) + 1)
        self.dx = seg.length / (self.n - 1)
        self.rho, self.p_ext = blood.rho, p_ext
        self.A0, self.beta = seg.area0, seg.beta
        self.k = math.sqrt(self.beta / (2.0 * blood.rho))
        self.c0 = self.k * self.A0 ** 0.25
        self.KR = 2.0 * (seg.gamma + 2.0) * math.pi * blood.mu / blood.rho
        self.A = np.full(self.n, self.area_at(p_init))
        self.Q = np.zeros(self.n)
        self.pc = p_init      # Windkessel capacitor pressure

    # constitutive relations
    def pressure(self, A):
        return self.p_ext + self.beta * (np.sqrt(A) - math.sqrt(self.A0))

    def area_at(self, p: float) -> float:
        return ((p - self.p_ext) / self.beta + math.sqrt(self.A0)) ** 2

    def c(self, A):
        return self.k * np.asarray(A) ** 0.25

    def flux(self, A, Q):
        return Q, Q * Q / A + self.beta / (3.0 * self.rho) * A ** 1.5

    def source(self, A, Q):
        return -self.KR * Q / A

    # interior update
    def interior(self, dt: float) -> tuple[np.ndarray, np.ndarray]:
        A, Q, dx = self.A, self.Q, self.dx
        F1, F2 = self.flux(A, Q)
        S = self.source(A, Q)
        Ah = 0.5 * (A[1:] + A[:-1]) - dt / (2 * dx) * (F1[1:] - F1[:-1])
        Qh = 0.5 * (Q[1:] + Q[:-1]) - dt / (2 * dx) * (F2[1:] - F2[:-1]) + dt / 4 * (S[1:] + S[:-1])
        G1, G2 = self.flux(Ah, Qh)
        Sh = self.source(Ah, Qh)
        An, Qn = A.copy(), Q.copy()
        An[1:-1] = A[1:-1] - dt / dx * (G1[1:] - G1[:-1])
        Qn[1:-1] = Q[1:-1] - dt / dx * (G2[1:] - G2[:-1]) + dt / 2 * (Sh[1:] + Sh[:-1])
        return An, Qn

    # outgoing invariants traced back over one step
    def w1_out(self, dt: float) -> float:
        """W1 = u + 4(c - c0) arriving at the outlet node."""
        A, Q = self.A, self.Q
        lam = Q[-1] / A[-1] + float(self.c(A[-1]))
        th = lam * dt / self.dx
        Af, Qf = A[-1] + th * (A[-2] - A[-1]), Q[-1] + th * (Q[-2] - Q[-1])
        return Qf / Af + 4 * (float(self.c(Af)) - self.c0) + dt * self.source(Af, Qf) / Af

    def w2_in(self, dt: float) -> float:
        """W2 = u - 4(c - c0) arriving at the inlet node."""
        A, Q = self.A, self.Q
        lam = float(self.c(A[0])) - Q[0] / A[0]
        th = lam * dt / self.dx
        Af, Qf = A[0] + th * (A[1] - A[0]), Q[0] + th * (Q[1] - Q[0])
        return Qf / Af - 4 * (float(self.c(Af)) - self.c0) + dt * self.source(Af, Qf) / Af

    def u_end(self, A: float, w1: float) -> float:
        return w1 - 4 * (float(self.c(A)) - self.c0)

    def u_start(self, A: float, w2: float) -> float:
        return w2 + 4 * (float(self.c(A)) - self.c0)


def _newton(f: Callable[[np.ndarray], np.ndarray], x0: np.ndarray, tol: float = 1e-12, it: int = 30) -> np.ndarray:
    x = np.array(x0, dtype=float)
    for _ in range(it):
        r = f(x)
        J = np.empty((len(x), len(x)))
        for j in range(len(x)):
            h = 1e-7 * x[j]
            xp = x.copy()
            xp[j] += h
            J[:, j] = (f(xp) - r) / h
        dx = np.linalg.solve(J, -r)
        x = x + dx
        if np.max(np.abs(dx) / x) < tol:
            return x
    raise RuntimeError("1D boundary Newton iteration did not converge")


class Network:
    """A tree of segments: one inlet segment with prescribed flow, junctions, terminal outlets.

    junctions maps a parent segment name to the names of its daughters.
    """

    def __init__(self, segments: list[Segment], junctions: dict[str, list[str]], inlet: str,
                 inflow: Callable[[float], float], blood: Blood = Blood(), dx: float = 1e-3,
                 cfl: float = 0.9, p_ext: float = 0.0, p_out: float = 0.0, p_init: Optional[float] = None):
        self.blood, self.cfl, self.p_out = blood, cfl, p_out
        self.inlet, self.inflow, self.junctions = inlet, inflow, junctions
        p_init = p_ext if p_init is None else p_init
        self.v = {s.name: _Vessel(s, blood, dx, p_ext, p_init) for s in segments}
        daughters = {d for ds in junctions.values() for d in ds}
        for s in segments:
            if s.name not in junctions and s.windkessel is None and not s.absorbing:
                raise ValueError(f"terminal segment {s.name} needs a Windkessel or absorbing outlet")
            if s.name != inlet and s.name not in daughters:
                raise ValueError(f"segment {s.name} is not connected")
        self.t = 0.0

    def time_step(self) -> float:
        dt = math.inf
        for v in self.v.values():
            lam = np.abs(v.Q / v.A) + v.c(v.A)
            dt = min(dt, v.dx / float(np.max(lam)))
        return self.cfl * dt

    def step(self, dt_max: float = math.inf) -> float:
        dt = min(self.time_step(), dt_max)
        t1 = self.t + dt
        # boundary invariants from the old state, interior from the old state
        w1 = {n: v.w1_out(dt) for n, v in self.v.items()}
        w2 = {n: v.w2_in(dt) for n, v in self.v.items()}
        new = {n: v.interior(dt) for n, v in self.v.items()}

        # inlet: prescribed flow
        v = self.v[self.inlet]
        qin = float(self.inflow(t1))
        A = _newton(lambda x: np.array([qin / x[0] - 4 * (float(v.c(x[0])) - v.c0) - w2[self.inlet]]),
                    np.array([v.A[0]]))[0]
        new[self.inlet][0][0], new[self.inlet][1][0] = A, qin

        # junctions
        rho = self.blood.rho
        for pn, ds in self.junctions.items():
            p, ch = self.v[pn], [self.v[d] for d in ds]

            def res(x, p=p, ch=ch, pn=pn, ds=ds):
                up = p.u_end(x[0], w1[pn])
                ptot = float(p.pressure(x[0])) + 0.5 * rho * up * up
                r = [x[0] * up]
                for i, (c, d) in enumerate(zip(ch, ds)):
                    ui = c.u_start(x[i + 1], w2[d])
                    r[0] -= x[i + 1] * ui
                    r.append((float(c.pressure(x[i + 1])) + 0.5 * rho * ui * ui - ptot) / p.beta)
                r[0] /= p.A0 * p.c0
                return np.array(r)

            x = _newton(res, np.array([p.A[-1]] + [c.A[0] for c in ch]))
            new[pn][0][-1], new[pn][1][-1] = x[0], x[0] * p.u_end(x[0], w1[pn])
            for i, (c, d) in enumerate(zip(ch, ds)):
                new[d][0][0], new[d][1][0] = x[i + 1], x[i + 1] * c.u_start(x[i + 1], w2[d])

        # terminal outlets
        for n, v in self.v.items():
            if n in self.junctions:
                continue
            if v.seg.absorbing:
                c = v.c0 + w1[n] / 8.0
                A = (c / v.k) ** 4
                new[n][0][-1], new[n][1][-1] = A, A * w1[n] / 2.0
                continue
            R1, R2, C = v.seg.windkessel
            A = _newton(lambda x, v=v, n=n: np.array([
                (float(v.pressure(x[0])) - v.pc - R1 * x[0] * v.u_end(x[0], w1[n])) / v.beta]),
                np.array([v.A[-1]]))[0]
            Q = A * v.u_end(A, w1[n])
            new[n][0][-1], new[n][1][-1] = A, Q
            v.pc += dt / C * (Q - (v.pc - self.p_out) / R2)

        for n, v in self.v.items():
            v.A, v.Q = new[n]
        self.t = t1
        return dt

    def sample(self, probe: Probe) -> None:
        v = self.v[probe.segment]
        s = probe.fraction * (v.n - 1)
        i = min(int(s), v.n - 2)
        w = s - i
        A = (1 - w) * v.A[i] + w * v.A[i + 1]
        probe.t.append(self.t)
        probe.a.append(A)
        probe.p.append(float(v.pressure(A)))
        probe.q.append((1 - w) * v.Q[i] + w * v.Q[i + 1])

    def run(self, t_end: float, probes: list[Probe] = (), record_from: float = 0.0) -> None:
        while self.t < t_end - 1e-12:
            self.step(t_end - self.t)
            if self.t >= record_from:
                for pr in probes:
                    self.sample(pr)

    def run_periodic(self, period: float, probes: list[Probe], max_cycles: int = 30,
                     tol: float = 1e-3) -> int:
        """Run whole cycles until the pressure waveform at every probe changes by less than
        tol (relative, max norm on a common grid) between two cycles. Leaves the last cycle in the
        probes (time shifted to start at 0) and returns the number of cycles run."""
        grid = np.linspace(0.0, period, 201)
        prev = None
        for k in range(1, max_cycles + 1):
            for pr in probes:
                pr.t.clear(); pr.p.clear(); pr.q.clear(); pr.a.clear()
            t0 = self.t
            self.run(t0 + period, probes, record_from=t0)
            cur = [np.interp(grid, np.array(pr.t) - t0, pr.p) for pr in probes]
            if prev is not None:
                err = max(np.max(np.abs(c - p)) / np.max(np.abs(c)) for c, p in zip(cur, prev))
                if err < tol:
                    break
            prev = cur
        for pr in probes:
            pr.t[:] = [t - t0 for t in pr.t]
        return k


def periodic_interp(t: np.ndarray, q: np.ndarray) -> Callable[[float], float]:
    """Inflow function from one sampled cycle (t from 0 to the period, inclusive)."""
    T = float(t[-1])

    def f(x: float) -> float:
        return float(np.interp(x % T, t, q))

    f.period = T
    return f

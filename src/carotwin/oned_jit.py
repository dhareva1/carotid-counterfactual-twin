"""Compiled (numba) engine for the S3 1D network: same equations and numerics as oned.Network.

The network is flattened into arrays (segments concatenated, offsets per segment) and the whole
time loop runs in one compiled function. Differences from oned.Network:

* Newton iterations at the inlet, junctions and Windkessel outlets use analytic Jacobians
  (oned.Network uses finite differences); both stop at a relative step of 1e-12;
* probes are recorded on a uniform output grid (linear interpolation in time between steps)
  rather than at every time step;
* optional lumped stenoses between two segments (`stenoses`), not available in oned.Network: mass
  conservation, the outgoing characteristic of each side, and a static-pressure drop
  dP = a_v Q + a_t Q|Q| + a_u dQ/dt (Young & Tsai 1973 form, dQ/dt implicit), as in Stergiopulos et al.
  (1992, J Biomech 25:1477).

tests/test_oned_jit.py checks that both engines give the same waveforms.
"""
from __future__ import annotations

import math

import numpy as np
from numba import njit

from .oned import Blood, Probe, Segment, _Vessel

OUT_JUNCTION, OUT_WINDKESSEL, OUT_ABSORBING, OUT_STENOSIS = 0, 1, 2, 3


@njit(cache=True)
def _probe_values(A, Q, off, beta, A0, p_ext, pseg, pidx, pw, vals):
    for j in range(pseg.shape[0]):
        s = pseg[j]
        i = off[s] + pidx[j]
        w = pw[j]
        a = (1 - w) * A[i] + w * A[i + 1]
        vals[j, 0] = p_ext + beta[s] * (math.sqrt(a) - math.sqrt(A0[s]))
        vals[j, 1] = (1 - w) * Q[i] + w * Q[i + 1]
        vals[j, 2] = a


@njit(cache=True)
def _run(t, t_end, A, Q, pc,
         off, n, dx, A0, beta, k, c0, KR, out_type, R1, R2, C,
         jpar, jstart, jcount, jlist,
         spar, sdau, sav, sat, sau, sq,
         rho, p_ext, p_out, cfl, tin, qin, period,
         pseg, pidx, pw, t_out, rec):
    nseg = off.shape[0]
    nprobe = pseg.shape[0]
    nout = t_out.shape[0]
    old = np.empty((nprobe, 3))
    new = np.empty((nprobe, 3))
    An = A.copy()
    Qn = Q.copy()
    w1 = np.empty(nseg)
    w2 = np.empty(nseg)
    jo = 0
    _probe_values(A, Q, off, beta, A0, p_ext, pseg, pidx, pw, new)
    while jo < nout and t_out[jo] <= t + 1e-14:
        for j in range(nprobe):
            for m in range(3):
                rec[j, jo, m] = new[j, m]
        jo += 1

    while t < t_end - 1e-12:
        # time step
        dt = 1e300
        for s in range(nseg):
            for i in range(off[s], off[s] + n[s]):
                lam = abs(Q[i] / A[i]) + k[s] * A[i] ** 0.25
                d = dx[s] / lam
                if d < dt:
                    dt = d
        dt = min(cfl * dt, t_end - t)
        t1 = t + dt

        for s in range(nseg):
            o, m_ = off[s], n[s]
            # outgoing invariants from the old state
            e = o + m_ - 1
            lam = Q[e] / A[e] + k[s] * A[e] ** 0.25
            th = lam * dt / dx[s]
            Af = A[e] + th * (A[e - 1] - A[e])
            Qf = Q[e] + th * (Q[e - 1] - Q[e])
            w1[s] = Qf / Af + 4 * (k[s] * Af ** 0.25 - c0[s]) - dt * KR[s] * Qf / (Af * Af)
            lam = k[s] * A[o] ** 0.25 - Q[o] / A[o]
            th = lam * dt / dx[s]
            Af = A[o] + th * (A[o + 1] - A[o])
            Qf = Q[o] + th * (Q[o + 1] - Q[o])
            w2[s] = Qf / Af - 4 * (k[s] * Af ** 0.25 - c0[s]) - dt * KR[s] * Qf / (Af * Af)

            # interior: two-step Lax-Wendroff
            h = dx[s]
            b3 = beta[s] / (3.0 * rho)
            for i in range(o + 1, o + m_ - 1):
                # half steps at i-1/2 and i+1/2
                Al, Ql, Ac, Qc, Ar, Qr = A[i - 1], Q[i - 1], A[i], Q[i], A[i + 1], Q[i + 1]
                F1l, F2l = Ql, Ql * Ql / Al + b3 * Al ** 1.5
                F1c, F2c = Qc, Qc * Qc / Ac + b3 * Ac ** 1.5
                F1r, F2r = Qr, Qr * Qr / Ar + b3 * Ar ** 1.5
                Sl, Sc, Sr = -KR[s] * Ql / Al, -KR[s] * Qc / Ac, -KR[s] * Qr / Ar
                Ahm = 0.5 * (Al + Ac) - dt / (2 * h) * (F1c - F1l)
                Qhm = 0.5 * (Ql + Qc) - dt / (2 * h) * (F2c - F2l) + dt / 4 * (Sl + Sc)
                Ahp = 0.5 * (Ac + Ar) - dt / (2 * h) * (F1r - F1c)
                Qhp = 0.5 * (Qc + Qr) - dt / (2 * h) * (F2r - F2c) + dt / 4 * (Sc + Sr)
                G1m, G2m = Qhm, Qhm * Qhm / Ahm + b3 * Ahm ** 1.5
                G1p, G2p = Qhp, Qhp * Qhp / Ahp + b3 * Ahp ** 1.5
                Shm, Shp = -KR[s] * Qhm / Ahm, -KR[s] * Qhp / Ahp
                An[i] = Ac - dt / h * (G1p - G1m)
                Qn[i] = Qc - dt / h * (G2p - G2m) + dt / 2 * (Shm + Shp)

        # inlet: prescribed flow at t1 (segment 0)
        q = np.interp(t1 % period, tin, qin)
        x = A[0]
        for _ in range(50):
            g = q / x - 4 * (k[0] * x ** 0.25 - c0[0]) - w2[0]
            dg = -q / (x * x) - k[0] * x ** -0.75
            step = -g / dg
            x += step
            if abs(step) < 1e-12 * x:
                break
        An[0] = x
        Qn[0] = q

        # junctions
        for jj in range(jpar.shape[0]):
            p = jpar[jj]
            nd = jcount[jj]
            ds = jlist[jstart[jj]:jstart[jj] + nd]
            x = np.empty(nd + 1)
            x[0] = A[off[p] + n[p] - 1]
            for i in range(nd):
                x[i + 1] = A[off[ds[i]]]
            J = np.zeros((nd + 1, nd + 1))
            r = np.empty(nd + 1)
            sc = A0[p] * c0[p]
            for _ in range(50):
                up = w1[p] - 4 * (k[p] * x[0] ** 0.25 - c0[p])
                dup = -k[p] * x[0] ** -0.75
                ptot = p_ext + beta[p] * (math.sqrt(x[0]) - math.sqrt(A0[p])) + 0.5 * rho * up * up
                dptot = beta[p] / (2 * math.sqrt(x[0])) + rho * up * dup
                r[0] = x[0] * up
                J[0, 0] = (up + x[0] * dup) / sc
                for i in range(nd):
                    d = ds[i]
                    xi = x[i + 1]
                    ui = w2[d] + 4 * (k[d] * xi ** 0.25 - c0[d])
                    dui = k[d] * xi ** -0.75
                    r[0] -= xi * ui
                    J[0, i + 1] = -(ui + xi * dui) / sc
                    pi_ = p_ext + beta[d] * (math.sqrt(xi) - math.sqrt(A0[d])) + 0.5 * rho * ui * ui
                    r[i + 1] = (pi_ - ptot) / beta[p]
                    for c in range(nd + 1):
                        J[i + 1, c] = 0.0
                    J[i + 1, i + 1] = (beta[d] / (2 * math.sqrt(xi)) + rho * ui * dui) / beta[p]
                    J[i + 1, 0] = -dptot / beta[p]
                r[0] /= sc
                dxv = np.linalg.solve(J, -r)
                x += dxv
                conv = True
                for i in range(nd + 1):
                    if abs(dxv[i]) > 1e-12 * x[i]:
                        conv = False
                if conv:
                    break
            e = off[p] + n[p] - 1
            An[e] = x[0]
            Qn[e] = x[0] * (w1[p] - 4 * (k[p] * x[0] ** 0.25 - c0[p]))
            for i in range(nd):
                d = ds[i]
                An[off[d]] = x[i + 1]
                Qn[off[d]] = x[i + 1] * (w2[d] + 4 * (k[d] * x[i + 1] ** 0.25 - c0[d]))

        # lumped stenoses between segment p (end) and d (start)
        for ss in range(spar.shape[0]):
            p, d = spar[ss], sdau[ss]
            e = off[p] + n[p] - 1
            x, y = A[e], A[off[d]]
            sc = A0[p] * c0[p]
            for _ in range(50):
                up = w1[p] - 4 * (k[p] * x ** 0.25 - c0[p])
                dup = -k[p] * x ** -0.75
                ud = w2[d] + 4 * (k[d] * y ** 0.25 - c0[d])
                dud = k[d] * y ** -0.75
                qp = x * up
                dqp = up + x * dup
                dP = sav[ss] * qp + sat[ss] * qp * abs(qp) + sau[ss] * (qp - sq[ss]) / dt
                ddP = sav[ss] + 2 * sat[ss] * abs(qp) + sau[ss] / dt
                r0 = (qp - y * ud) / sc
                r1 = (beta[p] * (math.sqrt(x) - math.sqrt(A0[p])) - beta[d] * (math.sqrt(y) - math.sqrt(A0[d])) - dP) / beta[p]
                j00 = dqp / sc
                j01 = -(ud + y * dud) / sc
                j10 = (beta[p] / (2 * math.sqrt(x)) - ddP * dqp) / beta[p]
                j11 = -beta[d] / (2 * math.sqrt(y)) / beta[p]
                det = j00 * j11 - j01 * j10
                sx = -(r0 * j11 - j01 * r1) / det
                sy = -(j00 * r1 - r0 * j10) / det
                # keep areas positive
                while x + sx <= 0 or y + sy <= 0:
                    sx *= 0.5
                    sy *= 0.5
                x += sx
                y += sy
                if abs(sx) < 1e-12 * x and abs(sy) < 1e-12 * y:
                    break
            qp = x * (w1[p] - 4 * (k[p] * x ** 0.25 - c0[p]))
            An[e] = x
            Qn[e] = qp
            An[off[d]] = y
            Qn[off[d]] = y * (w2[d] + 4 * (k[d] * y ** 0.25 - c0[d]))
            sq[ss] = qp

        # terminal outlets
        for s in range(nseg):
            e = off[s] + n[s] - 1
            if out_type[s] == OUT_ABSORBING:
                c = c0[s] + w1[s] / 8.0
                a = (c / k[s]) ** 4
                An[e] = a
                Qn[e] = a * w1[s] / 2.0
            elif out_type[s] == OUT_WINDKESSEL:
                x0 = A[e]
                for _ in range(50):
                    u = w1[s] - 4 * (k[s] * x0 ** 0.25 - c0[s])
                    du = -k[s] * x0 ** -0.75
                    g = (p_ext + beta[s] * (math.sqrt(x0) - math.sqrt(A0[s])) - pc[s] - R1[s] * x0 * u) / beta[s]
                    dg = (beta[s] / (2 * math.sqrt(x0)) - R1[s] * (u + x0 * du)) / beta[s]
                    step = -g / dg
                    x0 += step
                    if abs(step) < 1e-12 * x0:
                        break
                qq = x0 * (w1[s] - 4 * (k[s] * x0 ** 0.25 - c0[s]))
                An[e] = x0
                Qn[e] = qq
                pc[s] += dt / C[s] * (qq - (pc[s] - p_out) / R2[s])

        for j in range(nprobe):
            for m in range(3):
                old[j, m] = new[j, m]
        A[:] = An
        Q[:] = Qn
        t0 = t
        t = t1
        _probe_values(A, Q, off, beta, A0, p_ext, pseg, pidx, pw, new)
        while jo < nout and t_out[jo] <= t + 1e-14:
            w = (t_out[jo] - t0) / (t - t0)
            for j in range(nprobe):
                for m in range(3):
                    rec[j, jo, m] = (1 - w) * old[j, m] + w * new[j, m]
            jo += 1
    return t


class FastNetwork:
    """Drop-in for oned.Network.run_periodic with a compiled time loop.

    The inlet segment must be a tabulated periodic flow (t, q) over one period."""

    def __init__(self, segments: list[Segment], junctions: dict[str, list[str]], inlet: str,
                 inflow_table: tuple[np.ndarray, np.ndarray], blood: Blood = Blood(), dx: float = 1e-3,
                 cfl: float = 0.9, p_ext: float = 0.0, p_out: float = 0.0, p_init: float | None = None,
                 stenoses: dict[str, tuple[str, tuple[float, float, float]]] | None = None):
        """stenoses: {upstream segment: (downstream segment, (a_v, a_t, a_u))}, loss
        dP = a_v Q + a_t Q|Q| + a_u dQ/dt (Pa, SI units) between the end of one and the start of the other."""
        stenoses = stenoses or {}
        # order: inlet first, then breadth-first so every junction parent precedes its daughters
        by = {s.name: s for s in segments}
        order = [inlet]
        for nm in order:
            order += junctions.get(nm, [])
            if nm in stenoses:
                order.append(stenoses[nm][0])
        if sorted(order) != sorted(by):
            raise ValueError("segments must form a tree rooted at the inlet")
        self.names = order
        self.idx = {nm: i for i, nm in enumerate(order)}
        p_init = p_ext if p_init is None else p_init
        vs = [_Vessel(by[nm], blood, dx, p_ext, p_init) for nm in order]
        self.vessels = vs
        self.off = np.cumsum([0] + [v.n for v in vs[:-1]]).astype(np.int64)
        self.n = np.array([v.n for v in vs], dtype=np.int64)
        self.dx = np.array([v.dx for v in vs])
        self.A0 = np.array([v.A0 for v in vs])
        self.beta = np.array([v.beta for v in vs])
        self.k = np.array([v.k for v in vs])
        self.c0 = np.array([v.c0 for v in vs])
        self.KR = np.array([v.KR for v in vs])
        self.out_type = np.empty(len(vs), dtype=np.int64)
        self.R1, self.R2, self.C = np.zeros(len(vs)), np.ones(len(vs)), np.ones(len(vs))
        for i, (nm, v) in enumerate(zip(order, vs)):
            seg = by[nm]
            if nm in junctions:
                self.out_type[i] = OUT_JUNCTION
            elif nm in stenoses:
                self.out_type[i] = OUT_STENOSIS
            elif seg.absorbing:
                self.out_type[i] = OUT_ABSORBING
            elif seg.windkessel is not None:
                self.out_type[i] = OUT_WINDKESSEL
                self.R1[i], self.R2[i], self.C[i] = seg.windkessel
            else:
                raise ValueError(f"terminal segment {nm} needs a Windkessel or absorbing outlet")
        pars = [nm for nm in order if nm in junctions]
        self.jpar = np.array([self.idx[p] for p in pars], dtype=np.int64)
        self.jcount = np.array([len(junctions[p]) for p in pars], dtype=np.int64)
        self.jstart = np.cumsum([0] + list(self.jcount[:-1])).astype(np.int64) if pars else np.zeros(0, np.int64)
        self.jlist = np.array([self.idx[d] for p in pars for d in junctions[p]], dtype=np.int64)
        sts = list(stenoses.items())
        self.spar = np.array([self.idx[u] for u, _ in sts], dtype=np.int64)
        self.sdau = np.array([self.idx[d] for _, (d, _) in sts], dtype=np.int64)
        self.sav = np.array([float(c[0]) for _, (_, c) in sts])
        self.sat = np.array([float(c[1]) for _, (_, c) in sts])
        self.sau = np.array([float(c[2]) for _, (_, c) in sts])
        self.A = np.concatenate([v.A for v in vs])
        self.Q = np.concatenate([v.Q for v in vs])
        self.pc = np.full(len(vs), float(p_init))
        self.sq = np.array([self.Q[self.off[self.idx[u]] + self.n[self.idx[u]] - 1] for u, _ in sts])
        self.blood, self.cfl, self.p_ext, self.p_out = blood, cfl, p_ext, p_out
        self.tin = np.asarray(inflow_table[0], dtype=float)
        self.qin = np.asarray(inflow_table[1], dtype=float)
        self.period = float(self.tin[-1])
        self.t = 0.0

    def _probe_arrays(self, probes: list[Probe]):
        pseg, pidx, pw = [], [], []
        for pr in probes:
            s = self.idx[pr.segment]
            m = self.n[s]
            x = pr.fraction * (m - 1)
            i = min(int(x), m - 2)
            pseg.append(s); pidx.append(i); pw.append(x - i)
        return np.array(pseg, np.int64), np.array(pidx, np.int64), np.array(pw, float)

    def run(self, t_end: float, probes: list[Probe], dt_out: float = 1e-3) -> np.ndarray:
        """Advance to t_end; returns (n_probe, n_out, 3) with p, q, a on t + j dt_out, j = 0..n_out-1."""
        nout = int(round((t_end - self.t) / dt_out))
        t_out = self.t + dt_out * np.arange(nout)
        rec = np.zeros((len(probes), nout, 3))
        pseg, pidx, pw = self._probe_arrays(probes)
        self.t = _run(self.t, t_end, self.A, self.Q, self.pc,
                      self.off, self.n, self.dx, self.A0, self.beta, self.k, self.c0, self.KR,
                      self.out_type, self.R1, self.R2, self.C,
                      self.jpar, self.jstart, self.jcount, self.jlist,
                      self.spar, self.sdau, self.sav, self.sat, self.sau, self.sq,
                      self.blood.rho, self.p_ext, self.p_out, self.cfl, self.tin, self.qin, self.period,
                      pseg, pidx, pw, t_out, rec)
        for j, pr in enumerate(probes):
            pr.t[:] = list(t_out - t_out[0])
            pr.p[:] = list(rec[j, :, 0]); pr.q[:] = list(rec[j, :, 1]); pr.a[:] = list(rec[j, :, 2])
        return rec

    def run_periodic(self, period: float, probes: list[Probe], max_cycles: int = 30, tol: float = 1e-3,
                     dt_out: float = 1e-3) -> int:
        """As oned.Network.run_periodic; probes hold the last cycle on a uniform grid starting at 0."""
        prev = None
        for kcyc in range(1, max_cycles + 1):
            rec = self.run(self.t + period, probes, dt_out)
            cur = rec[:, :, 0]
            if prev is not None:
                err = np.max(np.abs(cur - prev), axis=1) / np.max(np.abs(cur), axis=1)
                if np.max(err) < tol:
                    break
            prev = cur.copy()
        return kcyc

    def state(self, name: str) -> tuple[np.ndarray, np.ndarray]:
        s = self.idx[name]
        o, m = self.off[s], self.n[s]
        return self.A[o:o + m], self.Q[o:o + m]

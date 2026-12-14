"""Verification of the S3 1D solver against linear theory (no external data needed)."""
import math

import numpy as np
import pytest

from carotwin.oned import Blood, Network, Probe, Segment, periodic_interp

INVISCID = Blood(rho=1060.0, mu=0.0)


def pulse(amp=1e-7, t0=0.02, w=0.004):
    return lambda t: amp * math.exp(-((t - t0) / w) ** 2)


def peak_time(pr: Probe) -> float:
    a = pr.arrays()
    i = int(np.argmax(a["p"]))
    if 0 < i < len(a["t"]) - 1:   # parabolic refinement
        y0, y1, y2 = a["p"][i - 1:i + 2]
        d = 0.5 * (y0 - y2) / (y0 - 2 * y1 + y2)
        return a["t"][i] + d * (a["t"][i + 1] - a["t"][i - 1]) / 2
    return a["t"][i]


def test_linear_wave_speed_and_absorbing_outlet():
    seg = Segment("tube", 0.6, 3e-3, 400e3, 0.3e-3, absorbing=True)
    net = Network([seg], {}, "tube", pulse(), INVISCID, dx=1e-3)
    c0 = net.v["tube"].c0
    a, b = Probe("tube", 0.25), Probe("tube", 0.75)
    net.run(0.02 + 0.6 / c0 + 0.05, [a, b])
    speed = 0.5 * 0.6 / (peak_time(b) - peak_time(a))
    assert speed == pytest.approx(c0, rel=0.01)
    # after the pulse has left, nothing comes back from the absorbing outlet
    pa = a.arrays()
    late = pa["p"][pa["t"] > 0.02 + 0.6 / c0 + 0.03]
    assert np.max(np.abs(late)) < 0.01 * np.max(pa["p"])


def test_bifurcation_reflection_coefficient():
    """Linear reflection coefficient at a junction: R = (Y0 - Y1 - Y2) / (Y0 + Y1 + Y2), Y = A/(rho c)."""
    par = Segment("p", 0.6, 4e-3, 400e3, 0.4e-3)
    d1 = Segment("d1", 0.6, 2.5e-3, 600e3, 0.3e-3, absorbing=True)
    d2 = Segment("d2", 0.6, 2.0e-3, 800e3, 0.25e-3, absorbing=True)
    net = Network([par, d1, d2], {"p": ["d1", "d2"]}, "p", pulse(), INVISCID, dx=1e-3)
    Y = {n: v.A0 / (1060.0 * v.c0) for n, v in net.v.items()}
    R = (Y["p"] - Y["d1"] - Y["d2"]) / (Y["p"] + Y["d1"] + Y["d2"])
    pr = Probe("p", 0.5)
    c0 = net.v["p"].c0
    net.run(0.02 + 0.6 / c0 * 1.6, [pr])          # incident and reflected pulse, before the inlet echo
    a = pr.arrays()
    t_split = 0.02 + 0.6 / c0                      # incident pulse has passed, reflection not yet back
    inc = a["p"][a["t"] < t_split]
    ref = a["p"][a["t"] >= t_split]
    measured = (ref[np.argmax(np.abs(ref))]) / np.max(inc)
    assert measured == pytest.approx(R, abs=0.01)


def test_steady_flow_pressure_drop_and_windkessel_level():
    Q, R1, R2, C = 5e-6, 2e8, 1.8e9, 2e-10
    seg = Segment("v", 0.2, 3e-3, 500e3, 0.3e-3, gamma=2.0, windkessel=(R1, R2, C))
    blood = Blood(1060.0, 4e-3)
    net = Network([seg], {}, "v", lambda t: Q, blood, dx=2e-3, p_init=Q * (R1 + R2))
    net.run(3.0)
    v = net.v["v"]
    p = v.pressure(v.A)
    assert float(p[-1]) == pytest.approx(Q * (R1 + R2), rel=1e-3)         # outlet sits on the Windkessel level
    KR = 2 * (2 + 2) * math.pi * blood.mu / blood.rho                       # Poiseuille friction, gamma = 2
    expected = blood.rho * KR * Q * seg.length / float(np.mean(v.A)) ** 2
    assert float(p[0] - p[-1]) == pytest.approx(expected, rel=0.02)
    assert np.allclose(v.Q, Q, rtol=1e-6)


def test_periodic_mass_conservation_through_bifurcation():
    t = np.linspace(0, 1.0, 101)
    q = 6e-6 * (1 + 0.8 * np.sin(2 * np.pi * t) + 0.3 * np.sin(4 * np.pi * t))
    f = periodic_interp(t, q)
    cca = Segment("cca", 0.1, 3.2e-3, 600e3, 0.5e-3)
    ica = Segment("ica", 0.1, 2.4e-3, 600e3, 0.4e-3, windkessel=(2e8, 2.4e9, 1.5e-10))
    eca = Segment("eca", 0.06, 1.9e-3, 800e3, 0.35e-3, windkessel=(4e8, 4.6e9, 0.6e-10))
    net = Network([cca, ica, eca], {"cca": ["ica", "eca"]}, "cca", f, dx=2e-3, p_init=12000.0)
    probes = [Probe("cca", 0.0), Probe("ica", 1.0), Probe("eca", 1.0)]
    k = net.run_periodic(1.0, probes, tol=1e-3)
    assert k < 30
    mean = [np.trapezoid(p.arrays()["q"], p.arrays()["t"]) for p in probes]
    assert mean[1] + mean[2] == pytest.approx(mean[0], rel=2e-3)
    assert mean[0] == pytest.approx(6e-6, rel=2e-3)

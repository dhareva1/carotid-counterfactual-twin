"""Lumped stenosis between two 1D segments (oned_jit.FastNetwork(stenoses=...))."""
import numpy as np

from carotwin.oned import Probe, Segment
from carotwin.oned_jit import FastNetwork

WK = (2e8, 2.4e9, 1.5e-10)


def _tube(length, name, wk=None):
    return Segment(name, length, 2.4e-3, 600e3, 0.4e-3, windkessel=wk)


def _run(table, loss, period=1.0, cycles=None):
    net = FastNetwork([_tube(0.06, "a"), _tube(0.06, "b", WK)], {}, "a", table, dx=1e-3,
                      p_ext=9000.0, p_init=12000.0, stenoses={"a": ("b", loss)})
    pr = [Probe("a", 1.0), Probe("b", 0.0), Probe("b", 1.0)]
    if cycles:
        for _ in range(cycles):
            net.run(net.t + period, pr, dt_out=1e-3)
    else:
        net.run_periodic(period, pr, tol=1e-6, max_cycles=60)
    return [p.arrays() for p in pr]


def test_zero_loss_matches_continuous_tube():
    t = np.linspace(0, 1.0, 101)
    q = 4e-6 * (1 + 0.8 * np.sin(2 * np.pi * t) + 0.3 * np.sin(4 * np.pi * t))
    a, b, out = _run((t, q), (0.0, 0.0, 0.0))
    ref = FastNetwork([_tube(0.12, "ab", WK)], {}, "ab", (t, q), dx=1e-3, p_ext=9000.0, p_init=12000.0)
    pr = [Probe("ab", 0.5), Probe("ab", 1.0)]
    ref.run_periodic(1.0, pr, tol=1e-6, max_cycles=60)
    mid, end = (p.arrays() for p in pr)
    assert np.max(np.abs(a["p"] - b["p"])) < 1e-6 * np.max(a["p"])          # no jump without a loss
    assert np.max(np.abs(a["q"] - b["q"])) < 1e-9 * np.max(a["q"])          # mass conserved
    assert np.max(np.abs(out["p"] - end["p"])) < 2e-3 * (end["p"].max() - end["p"].min())
    assert np.max(np.abs(a["p"] - mid["p"])) < 2e-3 * (mid["p"].max() - mid["p"].min())


def test_steady_viscous_and_convective_terms():
    table = (np.array([0.0, 1.0]), np.array([5e-6, 5e-6]))
    for loss, expect in (((2e8, 0.0, 0.0), 2e8 * 5e-6), ((0.0, 4e13, 0.0), 4e13 * 25e-12)):
        a, b, _ = _run(table, loss, cycles=6)
        dp = a["p"][-1] - b["p"][-1]
        assert abs(dp - expect) < 1e-4 * expect
        assert abs(a["q"][-1] - 5e-6) < 1e-4 * 5e-6


def test_inertance_term():
    t = np.linspace(0, 1.0, 401)
    q = 4e-6 * (1 + 0.5 * np.sin(2 * np.pi * t))
    av, au = 1e8, 2e7
    a, b, _ = _run((t, q), (av, 0.0, au))
    dp = a["p"] - b["p"]
    qa = a["q"]
    dq = np.gradient(qa, a["t"])
    model = av * qa + au * dq
    assert np.sqrt(np.mean((dp - model) ** 2)) < 0.01 * np.sqrt(np.mean(dp ** 2))
    assert np.sqrt(np.mean((dp - av * qa) ** 2)) > 0.05 * np.sqrt(np.mean(dp ** 2))   # the term matters here

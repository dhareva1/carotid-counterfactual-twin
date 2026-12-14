import math

import numpy as np

from carotwin.cfd_pulse import Waveform, womersley_gradient, womersley_velocity


def _wave(period=1.1):
    t = np.linspace(0, period, 101)
    q = 1 + 0.6 * np.sin(2 * np.pi * t / period) + 0.2 * np.cos(4 * np.pi * t / period)
    return Waveform(t, q, n_harmonics=5)


def test_waveform_series():
    wf = _wave()
    t = np.linspace(0, 1.1, 37)
    assert np.allclose(wf.shape(t), 1 + 0.6 * np.sin(2 * np.pi * t / 1.1) + 0.2 * np.cos(4 * np.pi * t / 1.1), atol=1e-12)
    h = 1e-6
    assert np.allclose(wf.dshape(t), (wf.shape(t + h) - wf.shape(t - h)) / (2 * h), rtol=1e-6, atol=1e-6)


def test_womersley_flux_equals_q():
    wf, R, nu, qm = _wave(), 2.6e-3, 3.3e-6, 5e-6
    r = np.linspace(0, R, 4001)
    t = np.linspace(0, 1.1, 23)
    u = womersley_velocity(r, t, wf, qm, R, nu)
    flux = np.trapezoid(u * 2 * np.pi * r, r, axis=1)
    assert np.allclose(flux, qm * wf.shape(t), rtol=1e-5)
    assert np.allclose(u[:, -1], 0, atol=1e-12)          # no slip


def test_womersley_low_alpha_limit():
    """alpha -> 0: -dp/dx = 8 mu Q / (pi R^4) + (4/3) rho / (pi R^2) dQ/dt."""
    wf, R, mu, rho, qm = _wave(period=200.0), 1e-3, 3.5e-3, 1060.0, 5e-6
    t = np.linspace(0, 200, 41)
    g = womersley_gradient(t, wf, qm, R, mu, rho)
    qs = 8 * mu * qm * wf.shape(t) / (math.pi * R ** 4) + 4 / 3 * rho / (math.pi * R ** 2) * qm * wf.dshape(t)
    assert np.allclose(g, qs, rtol=1e-4)

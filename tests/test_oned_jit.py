"""The compiled engine must reproduce the reference Python engine, and the Boileau benchmark."""
import sys
from pathlib import Path

import numpy as np
import pytest

from carotwin.oned import Network, Probe, Segment, periodic_interp
from carotwin.oned_jit import FastNetwork

ROOT = Path(__file__).resolve().parents[1]
SUPP = ROOT / "data" / "benchmark" / "boileau_supp" / "SuppMaterial_1DBenchmark_Boileau_etal"


def segments():
    return [Segment("cca", 0.1, 3.2e-3, 600e3, 0.5e-3),
            Segment("ica", 0.1, 2.4e-3, 600e3, 0.4e-3, windkessel=(2e8, 2.4e9, 1.5e-10)),
            Segment("eca", 0.06, 1.9e-3, 800e3, 0.35e-3, windkessel=(4e8, 4.6e9, 0.6e-10))]


def test_same_state_as_python_engine():
    t = np.linspace(0, 1.0, 101)
    q = 6e-6 * (1 + 0.8 * np.sin(2 * np.pi * t) + 0.3 * np.sin(4 * np.pi * t))
    J = {"cca": ["ica", "eca"]}
    ref = Network(segments(), J, "cca", periodic_interp(t, q), dx=2e-3, p_ext=9000.0, p_init=12000.0)
    ref.run(0.7)
    fast = FastNetwork(segments(), J, "cca", (t, q), dx=2e-3, p_ext=9000.0, p_init=12000.0)
    fast.run(0.7, [Probe("cca", 0.5)])
    for nm in ("cca", "ica", "eca"):
        A, Q = fast.state(nm)
        assert np.allclose(A, ref.v[nm].A, rtol=1e-10, atol=0)
        assert np.allclose(Q, ref.v[nm].Q, rtol=0, atol=1e-10 * np.max(np.abs(ref.v[nm].Q)))
    assert np.allclose(fast.pc[1:], [ref.v["ica"].pc, ref.v["eca"].pc], rtol=1e-10)


def test_absorbing_outlet_matches():
    seg = [Segment("tube", 0.3, 3e-3, 400e3, 0.3e-3, absorbing=True)]
    t = np.linspace(0, 1.0, 1001)
    q = 1e-7 * np.exp(-((t - 0.02) / 0.004) ** 2)
    ref = Network(seg, {}, "tube", periodic_interp(t, q), dx=1e-3)
    ref.run(0.12)
    fast = FastNetwork(seg, {}, "tube", (t, q), dx=1e-3)
    fast.run(0.12, [Probe("tube", 0.5)])
    assert np.allclose(fast.state("tube")[0], ref.v["tube"].A, rtol=1e-12)


@pytest.mark.skipif(not SUPP.exists(), reason="Boileau et al. (2015) supplement not unpacked in data/benchmark/")
def test_boileau_cca_within_published_spread():
    sys.path.insert(0, str(ROOT / "scripts"))
    import s3_run as S
    arr, *_ = S.run_cca(1e-3, tol=1e-5, fractions=(0.5,))
    ref = S.load_ref(SUPP / "Benchmark2_CommonCarotidArtery" / "NumData", "", 8.8)
    rp = np.mean([ref[s][:, 1] for s in S.SCHEMES], axis=0)
    rq = np.mean([ref[s][:, 2] for s in S.SCHEMES], axis=0)
    e = S.errors(arr[0]["p"] / 1e3, arr[0]["q"] * 1e6, rp, rq)
    assert e["P_rms"] < 5e-4 and e["Q_rms"] < 2e-3

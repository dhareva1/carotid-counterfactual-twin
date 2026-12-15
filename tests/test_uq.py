"""S5 Monte Carlo pieces: factor sampling, do(), common random numbers, autoregulation under do()."""
import math
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from carotwin import carotid, uq  # noqa: E402

DATA = ROOT / "data" / "s1" / "cohort.json"
needs_data = pytest.mark.skipif(not (DATA.exists() and carotid.SURROGATE.exists()),
                                reason="local CUBS cohort (data/s1) or results/s4_fit.json missing")


def test_factor_sampling_covers_priors():
    cfg = uq.load_config()
    names = uq.factor_names(cfg)
    lo = uq.theta_from_unit(cfg, np.full(len(names), 1e-9))
    hi = uq.theta_from_unit(cfg, np.full(len(names), 1 - 1e-9))
    mid = uq.theta_from_unit(cfg, np.full(len(names), 0.5))
    f = cfg["factors"]
    assert lo["autoregulation"] == "classic" and hi["autoregulation"] == "none" and mid["autoregulation"] == "narrow"
    assert lo["gamma_profile"] == 2.0 and hi["gamma_profile"] == 9.0
    assert lo["length_ratio"] == pytest.approx(f["length_ratio"]["lo"]) and hi["length_ratio"] == pytest.approx(f["length_ratio"]["hi"])
    assert 0.0 <= lo["stump_index"] < mid["stump_index"] < hi["stump_index"] <= 0.95
    assert mid["stump_index"] == pytest.approx(0.55, abs=0.02)          # truncation is nearly symmetric
    assert mid["loss_scale"] == pytest.approx(1.0) and lo["loss_scale"] < 1 < hi["loss_scale"]
    assert lo["mice_set"] == 0 and hi["mice_set"] == uq.N_MICE - 1


def test_do_record_caps_and_floors():
    x = {"bmi": 31.0, "egfr": 70.0, "smoking": 1}
    assert uq.do_record(x, {"bmi": "min:25", "egfr": "max:90", "smoking": 0}) == {"bmi": 25.0, "egfr": 90.0, "smoking": 0}
    x = {"bmi": 22.0, "egfr": 95.0}
    assert uq.do_record(x, {"bmi": "min:25", "egfr": "max:90"}) == x


def test_bed_demand_reproduces_cf_flows_without_lesion():
    """Without a lesion, the factual flow at the factual MAP plus bed_demand at the counterfactual MAP gives
    the same ICA flow as cf_flows, in all three autoregulation modes, inside and outside the plateau."""
    pt = carotid.Patient(6.5, 600, 0.8, 3.6, 6.5, 0.7, 135, 80, 98)
    q0 = pt.q_cca_mls * pt.ica_fraction
    for mode in ("classic", "narrow", "none"):
        for cf_map in (55.0, 70.0, 90.0, 98.0, 160.0):
            pc = carotid.Patient(**{**pt.__dict__, "map": cf_map})
            m = carotid.CarotidModel(pc, q_ica_mls=q0, map_ref_mmhg=pt.map, autoregulation=mode)
            expect, _ = carotid.cf_flows(pt, cf_map, mode)
            if mode == "none" or 60 <= pt.map <= 150:
                assert m.q["ica"] * 1e6 == pytest.approx(expect, rel=1e-12), (mode, cf_map)


@needs_data
def test_draw_common_random_numbers():
    """An intervention that changes nothing in the record gives exactly zero effect (same U, same theta),
    and the nominal factual run equals a direct CarotidModel run."""
    ctx = uq.Context.load()
    th = uq.nominal_theta(ctx.cfg)
    for i in range(len(ctx.cohort)):
        x = ctx.record(i, 0)
        if x["smoking"] == 0 and x["diabetes"] == 0:
            break
    Y, info = uq.run_draw(ctx, i, th, None, np.random.default_rng(3), ["smoking", "diabetes"], ["acute"])
    assert not info["errors"]
    np.testing.assert_array_equal(Y[1, :-1], Y[0, :-1])       # all outputs but the factual-only calib flag
    np.testing.assert_array_equal(Y[2, :-1], Y[0, :-1])


@needs_data
def test_sobol_outputs_shape():
    cfg = uq.load_config()
    n_c = len(cfg["sobol"]["conditions"])
    Y = np.random.default_rng(0).normal(size=(5, 1 + n_c, len(cfg["outputs"])))
    v, names = uq.sobol_outputs(cfg, Y)
    assert len(v) == len(names) == n_c * len(cfg["sobol"]["outputs"]) + 2


# ---------------------------------------------------------------- ablations B1-B3

def test_young_tsai_coefficients():
    """Seeley & Young (1976): Kv = 32 (0.83 Ls + 1.64 D1) / D0 (A0/A1)^2, Kt = 1.52, Ku = 1.2."""
    from carotwin.stenosis import StenosisSurrogate, YoungTsai
    sur = StenosisSurrogate.load(carotid.SURROGATE) if carotid.SURROGATE.exists() else None
    if sur is None:
        pytest.skip("results/s4_fit.json missing")
    yt = YoungTsai.from_surrogate(sur)
    s, L = 0.7, 2.5
    kv, kt = yt.coefficients(s, L)
    assert kv[0] == pytest.approx(32 * (0.83 * L + 1.64 * (1 - s)) * (1 - s) ** -4, rel=1e-12)
    assert kt[0] == 1.52 and yt.ku == 1.2
    assert yt.in_hull(s, L)[0] == sur.in_hull(s, L)[0]


def test_prescribed_flow_ignores_pressure_and_lesion():
    pt = carotid.Patient(6.5, 600, 0.8, 3.6, 6.5, 0.7, 135, 80, 98)
    q0 = pt.q_cca_mls * pt.ica_fraction
    for cf_map in (50.0, 98.0, 170.0):
        pc = carotid.Patient(**{**pt.__dict__, "map": cf_map})
        m = carotid.CarotidModel(pc, q_ica_mls=q0, map_ref_mmhg=pt.map, autoregulation="prescribed")
        assert m.q["ica"] * 1e6 == pytest.approx(q0, rel=1e-12)
    if carotid.SURROGATE.exists():
        m = carotid.CarotidModel(pt, stenosis=carotid.Stenosis(0.7), autoregulation="prescribed", stump_index=0.0)
        assert m.q["ica"] * 1e6 == pytest.approx(q0, rel=1e-9)


def test_substitution_without_abduction():
    """B3: mediators the do() changes take the population value (U = 0) for the new record; the rest stay."""
    from carotwin import scm
    P = scm.load_params()
    x = {"age": 62, "sex": 1, "bmi": 29.0, "smoking": 1, "packyears": 20, "hypertension": 1, "diabetes": 0,
         "egfr": 80.0, "apob_apoa1": 0.8}
    U = {n: v for n, v in zip(scm.NOISES, (0.3, 1.1, -0.4, 1.5, -0.7, 0.9, -1.2, 0.5, 0.2))}
    f = scm.mediators(P, x, U)
    keep = {k: f[k] for k in ("cimt", "plaque", "stenosis_pct")}
    assert uq.substituted(P, x, U, f, keep) == f                       # no change -> factual
    x_cf = {**x, "hypertension": 0}
    cf = uq.substituted(P, x_cf, U, f, keep)
    pop = scm.mediators(P, x_cf, {n: 0.0 for n in scm.NOISES}, keep)
    for k in ("sbp", "dbp", "map", "E_kpa"):
        assert cf[k] == pytest.approx(pop[k]) and cf[k] != pytest.approx(f[k])
    for k in ("hct", "mu_inf", "q_cca_mls", "d_cca_mm", "cimt", "plaque", "stenosis_pct"):
        assert cf[k] == f[k]


@needs_data
def test_ablation_variants_run_and_pair_with_full():
    """Each variant runs; a no-op do() gives zero effect in every variant; the first draws of an ablation
    run are the same draws (MICE set, U, theta) as the full run's, so the factual rows of B3 (which changes
    only counterfactuals) equal the full ones."""
    ctx = uq.Context.load()
    uq._CTX = ctx
    for i in range(len(ctx.cohort)):
        x = ctx.record(i, 0)
        if x["smoking"] == 0 and x["hypertension"] == 1:
            break
    th = uq.nominal_theta(ctx.cfg)
    for v in ("B1", "B2", "B3"):
        Y, info = uq.run_draw(ctx, i, th, None, np.random.default_rng(5), ["smoking", "bp"], ["acute"], v)
        assert not info["errors"], (v, info["errors"])
        np.testing.assert_array_equal(Y[1, :-1], Y[0, :-1])
        assert np.isfinite(Y[2]).sum() > 0
    k = ctx.cfg["outputs"].index("q_ica_mls")
    Y1, _ = uq.run_draw(ctx, i, th, None, np.random.default_rng(5), ["bp"], ["acute"], "B1")
    assert Y1[1, k] == pytest.approx(Y1[0, k], rel=1e-3)               # prescribed flow: BP does not move it
    _, full, _, pf = uq.mc_patient((i, 4, 7, ["bp"], ["acute"], False))
    _, b3, _, p3 = uq.mc_patient((i, 4, 7, ["bp"], ["acute"], False, "B3", 2))
    assert b3.shape[0] == 2
    np.testing.assert_array_equal(p3, pf[:2])
    np.testing.assert_array_equal(b3[:, 0], full[:2, 0])


def test_holm():
    sys.path.insert(0, str(ROOT / "scripts"))
    from s5_report import holm
    p = np.array([0.01, 0.04, np.nan, 0.03, 0.2])
    a = holm(p)
    assert np.isnan(a[2])
    np.testing.assert_allclose(a[[0, 3, 1, 4]], [0.04, 0.09, 0.09, 0.2])


def test_mediator_do_bp_target():
    from carotwin import scm
    P = scm.load_params()
    f = {"sbp": 150.0, "dbp": 85.0, "map": 85 + 65 / 3, "E_kpa": 600.0, "plaque": 1.0, "stenosis_pct": 40.0}
    spec = uq.load_config()["interventions"]["bp_target"]
    cf = uq.mediator_do(P, f, spec, {"hypertension": 1})
    assert (cf["sbp"], cf["dbp"]) == (130.0, 80.0) and cf["map"] == pytest.approx(80 + 50 / 3)
    assert cf["E_kpa"] == pytest.approx(600 * math.exp(P["wall_map_per_mmhg"]["value"] * (cf["map"] - f["map"])))
    assert uq.mediator_do(P, f, spec, {"hypertension": 0}) == f                  # only treated patients
    low = {**f, "sbp": 120.0, "dbp": 70.0, "map": 70 + 50 / 3}
    assert uq.mediator_do(P, low, spec, {"hypertension": 1}) == low              # already at target
    np_ = uq.mediator_do(P, f, uq.load_config()["interventions"]["no_plaque"], {"hypertension": 1})
    assert np_["plaque"] == 0.0 and np_["stenosis_pct"] == 0.0 and np_["E_kpa"] == f["E_kpa"]

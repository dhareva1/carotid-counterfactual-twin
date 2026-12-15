"""S5: counterfactual Monte Carlo (E3, E4) and global sensitivity (E5) of the full pipeline.

One draw for one patient = one MICE set, one SCM noise sample U (abduction given the observed cIMT) and one
value of every model assumption theta (configs/s5_uq.json, "factors"). With those fixed (common random
numbers), the factual record and each intervention are run through SCM -> 1D model (+ CFD surrogate):

  factual: mediators -> CarotidModel, compliance calibrated to the pulse pressure
  counterfactual: do() on the record (or on the mediators for no_plaque), same U and theta; the 1D model keeps
  the factual reference state, compliance and collateral resistance; the ICA bed keeps the factual
  lesion-free flow at the factual MAP and follows the autoregulation curve (CarotidModel.bed_demand); ECA
  flow is pressure-passive. Horizon 'acute' keeps cIMT, plaque and stenosis; 'long' lets cIMT follow (the
  wall thickness of the 1D model scales with it).

A stenosis enters as a lumped loss when the SCM gives NASCET >= min_nascet (config), clipped at max_nascet.

Ablations (E3; `variant` of run_draw, config "ablations"), each removing one component on the same draws:
  B1  prescribed inflow: the SCM flow is imposed whatever the pressure (no autoregulation, no collateral,
      ECA flow not pressure-passive), Young-Tsai lesion loss
  B2  full model with the Young-Tsai literature loss instead of the CFD surrogate
  B3  full model, interventions as parameter substitution without abduction: every mediator the do()
      changes takes its population value for the intervened record (all noises U = 0); the others keep
      their factual values
B4 (one imputation, nominal theta) is the 'nominal' run of mc_patient.
"""
from __future__ import annotations

import copy
import json
import math
import os
from dataclasses import dataclass, replace
from pathlib import Path

import numpy as np
from scipy.stats import truncnorm

from . import carotid, clinical, scm
from .stenosis import StenosisSurrogate, YoungTsai

ROOT = Path(__file__).resolve().parents[2]
CONFIG = ROOT / "configs" / "s5_uq.json"
N_MICE = 20
VARIANTS = ("full", "B1", "B2", "B3")


def load_config(path: str | Path = CONFIG) -> dict:
    return json.loads(Path(path).read_text())


# ---------------------------------------------------------------- factors

def factor_names(cfg: dict) -> list[str]:
    return list(cfg["factors"]) + ["mice_set"]


def factor_from_unit(spec: dict, u: float):
    """Value of one factor at the probability u in (0, 1) (inverse CDF; choices split [0, 1) evenly)."""
    d = spec["dist"]
    if d == "choice":
        v = spec["values"]
        return v[min(int(u * len(v)), len(v) - 1)]
    if d == "uniform":
        return spec["lo"] + u * (spec["hi"] - spec["lo"])
    if d == "truncnorm":
        a, b = (spec["lo"] - spec["mean"]) / spec["sd"], (spec["hi"] - spec["mean"]) / spec["sd"]
        return float(truncnorm.ppf(u, a, b, loc=spec["mean"], scale=spec["sd"]))
    if d == "lognormal":
        from scipy.stats import norm
        return float(math.exp(spec["sigma"] * norm.ppf(u)))
    raise ValueError(f"unknown distribution {d}")


def theta_from_unit(cfg: dict, u: np.ndarray) -> dict:
    """theta (all factors + MICE set) from a point of the unit hypercube, order = factor_names."""
    names = factor_names(cfg)
    th = {n: factor_from_unit(cfg["factors"][n], float(x)) for n, x in zip(names[:-1], u[:-1])}
    th["mice_set"] = min(int(u[-1] * N_MICE), N_MICE - 1)
    return th


def nominal_theta(cfg: dict) -> dict:
    return {**{n: f["nominal"] for n, f in cfg["factors"].items()}, "mice_set": 0}


# ---------------------------------------------------------------- shared state

@dataclass
class Context:
    """Everything a worker needs, loaded once."""
    cfg: dict
    P: dict
    model_cfg: dict
    shape: tuple
    surrogate: StenosisSurrogate
    cohort: list[dict]
    imputed: dict

    @classmethod
    def load(cls, cfg: dict | None = None) -> "Context":
        cohort = json.loads((ROOT / "data" / "s1" / "cohort.json").read_text())["records"]
        imputed = json.loads((ROOT / "data" / "s1" / "imputed.json").read_text())["imputed"]
        return cls(cfg or load_config(), scm.load_params(), carotid.load_config(), carotid.load_shape(),
                   StenosisSurrogate.load(carotid.SURROGATE), cohort, imputed)

    def record(self, i: int, mice_set: int) -> dict:
        r = self.cohort[i]
        return clinical.complete_record(r, self.imputed.get(r["patient_id"], {}), mice_set)["values"]


def apply_theta(ctx: Context, th: dict) -> tuple[dict, dict, StenosisSurrogate]:
    """SCM parameters, 1D model config and surrogate for one theta (copies)."""
    P = copy.deepcopy(ctx.P)
    P["plaque"]["b_imt"]["value"] = th["b_imt"]
    P["viscosity_diabetes"]["value"] = th["viscosity_diabetes"]
    P["q_bmi_per_unit"]["value"] = th["q_bmi_per_unit"]
    P["wall_age_per_decade"]["value"] = th["wall_age_per_decade"]
    mc = copy.deepcopy(ctx.model_cfg)
    mc["pp_amplification"]["value"] = th["pp_amplification"]
    mc["gamma_profile"]["value"] = th["gamma_profile"]
    sur = replace(ctx.surrogate, ku=th["ku"])
    return P, mc, sur


def do_record(x: dict, do: dict) -> dict:
    out = dict(x)
    for k, v in do.items():
        if isinstance(v, str) and v.startswith("min:"):
            out[k] = min(x[k], float(v[4:]))
        elif isinstance(v, str) and v.startswith("max:"):
            out[k] = max(x[k], float(v[4:]))
        else:
            out[k] = v
    return out


def mediator_do(P: dict, f_med: dict, spec: dict, x: dict) -> dict:
    """Intervention on the mediators (no_plaque, bp_target): values or caps ('min:v' / 'max:v' as in
    do_record) applied to the factual mediators, only for records matching spec['if'] (all records if
    absent). A change of SBP or DBP recomputes MAP and moves the stiffness by the SCM's pressure slope
    (E ~ exp(wall_map_per_mmhg * MAP)), as the structural equation for E does."""
    if any(x[k] != v for k, v in spec.get("if", {}).items()):
        return dict(f_med)
    cf = do_record(f_med, spec["mediators"])
    if "sbp" in spec["mediators"] or "dbp" in spec["mediators"]:
        cf["map"] = cf["dbp"] + (cf["sbp"] - cf["dbp"]) / 3
        cf["E_kpa"] = f_med["E_kpa"] * math.exp(P["wall_map_per_mmhg"]["value"] * (cf["map"] - f_med["map"]))
    return cf


# ---------------------------------------------------------------- one draw

def _lesion(ctx: Context, med: dict, th: dict) -> carotid.Stenosis | None:
    s = med["stenosis_pct"] / 100
    if s < ctx.cfg["min_nascet"]["value"]:
        return None
    return carotid.Stenosis(min(s, ctx.cfg["max_nascet"]["value"]), th["length_ratio"],
                            ctx.cfg["lesion_position"]["value"])


def _outputs(ctx: Context, sim: dict, model: carotid.CarotidModel, lesion) -> np.ndarray:
    r = carotid.summary(sim, model.period)
    r.setdefault("q_bed_mls", r["q_ica_mls"])
    r.setdefault("q_collateral_mls", 0.0)
    r.setdefault("stenosis_dp_mean_mmhg", 0.0)
    r["psv_cm_s"] = r.get("psv_cm_s") if lesion is not None else float("nan")
    r["nascet"] = lesion.nascet if lesion is not None else 0.0
    r["stenosis_in_range"] = float(r.get("stenosis_in_range", True)) if lesion is not None else float("nan")
    r["calib_flag"] = {"ok": 0.0, "pp_below_floor": 1.0, "pp_above_ceiling": 2.0}.get(
        getattr(model, "calibration_note", None), float("nan"))
    return np.array([np.nan if r.get(k) is None else float(r[k]) for k in ctx.cfg["outputs"]])


def substituted(P: dict, x_cf: dict, U: dict, factual: dict, keep: dict | None) -> dict:
    """Ablation B3: counterfactual mediators without abduction. The mediators the intervention changes (with
    this U) take their population value for x_cf (U = 0); the others keep the factual value."""
    with_u = scm.mediators(P, x_cf, U, keep)
    pop = scm.mediators(P, x_cf, {n: 0.0 for n in scm.NOISES}, keep)
    return {k: pop[k] if not math.isclose(with_u[k], v, rel_tol=1e-12, abs_tol=1e-12) else v
            for k, v in factual.items()}


def run_draw(ctx: Context, i: int, th: dict, U: dict | None, rng: np.random.Generator | None,
             conditions: list[str], horizons: list[str], variant: str = "full") -> tuple[np.ndarray, dict]:
    """Factual and counterfactual outputs of patient i for one draw.

    Returns Y with shape (1 + len(conditions) * len(horizons), n_outputs), rows: factual, then each
    condition for each horizon; and info (U used, errors). A failed run leaves its row NaN.
    variant: 'full' or an ablation 'B1', 'B2', 'B3' (module docstring); theta factors an ablation replaces
    (B1: autoregulation, stump index; B1/B2: loss_scale, ku) are ignored there."""
    if variant not in VARIANTS:
        raise ValueError(f"variant must be one of {VARIANTS}")
    P, mcfg, sur = apply_theta(ctx, th)
    x = ctx.record(i, th["mice_set"])
    if U is None:
        U = scm.abduct(P, x, x["cimt_mean"], 1, rng)[0]
    n_out = len(ctx.cfg["outputs"])
    Y = np.full((1 + len(conditions) * len(horizons), n_out), np.nan)
    info = {"U": U, "errors": []}
    kw = dict(cfg=mcfg, shape=ctx.shape, surrogate=sur, autoregulation=th["autoregulation"],
              stump_index=th["stump_index"], loss_scale=th["loss_scale"])
    if variant in ("B1", "B2"):
        kw.update(surrogate=YoungTsai.from_surrogate(sur), loss_scale=1.0)
    if variant == "B1":
        kw.update(autoregulation="prescribed", stump_index=0.0)

    f_med = scm.mediators(P, x, U)
    lesion_f = _lesion(ctx, f_med, th)
    try:
        fm = carotid.CarotidModel(carotid.Patient.from_mediators(f_med), stenosis=lesion_f, **kw)
        C, sim = fm.calibrate()
        Y[0] = _outputs(ctx, sim, fm, lesion_f)
    except (RuntimeError, ValueError) as e:
        info["errors"].append(("factual", str(e)[:200]))
        return Y, info
    r_c = fm.collateral_resistance()
    p_out_mmhg = mcfg["p_out"]["value"] / carotid.MMHG
    done: dict[tuple, np.ndarray] = {}
    row = 1
    for c in conditions:
        spec = ctx.cfg["interventions"][c]
        for h in horizons:
            key = (c, h if "do" in spec else "-")
            if key in done:
                Y[row] = done[key]
                row += 1
                continue
            try:
                if "do" in spec:
                    do = {k: v for k, v in do_record(x, spec["do"]).items() if k in spec["do"]}
                    if variant == "B3":
                        keep = {k: f_med[k] for k in ("cimt", "plaque", "stenosis_pct")} if h == "acute" else None
                        cf = substituted(P, {**x, **do}, U, f_med, keep)
                    else:
                        _, cf = scm.counterfactual(P, x, U, do, h)
                else:
                    cf = mediator_do(P, f_med, spec, x)
                geom = copy.deepcopy(fm.geom)
                if h == "long" and "do" in spec:
                    for n in carotid.SEGMENTS:
                        geom[n]["h0"] *= cf["cimt"] / f_med["cimt"]
                q_free = cf["q_cca_mls"] * cf["ica_fraction"]
                q_eca = cf["q_cca_mls"] * (1 - cf["ica_fraction"])
                if variant != "B1":           # pressure-passive ECA bed
                    q_eca *= (cf["map"] - p_out_mmhg) / (f_med["map"] - p_out_mmhg)
                lesion = _lesion(ctx, cf, th)
                cm = carotid.CarotidModel(carotid.Patient.from_mediators(cf), q_ica_mls=q_free, q_eca_mls=q_eca,
                                          geom=geom, stenosis=lesion, map_ref_mmhg=f_med["map"], r_collateral=r_c, **kw)
                Y[row] = done[key] = _outputs(ctx, cm.simulate(C), cm, lesion)
            except (RuntimeError, ValueError) as e:
                info["errors"].append((f"{c}/{h}", str(e)[:200]))
            row += 1
    return Y, info


def row_labels(conditions: list[str], horizons: list[str]) -> list[str]:
    return ["factual"] + [f"{c}/{h}" for c in conditions for h in horizons]


# ---------------------------------------------------------------- Monte Carlo (E3, E4)

_CTX: Context | None = None


def _init_worker():
    global _CTX
    os.environ.setdefault("NUMBA_NUM_THREADS", "1")
    _CTX = Context.load()


def mc_patient(args) -> tuple[int, np.ndarray, int, np.ndarray]:
    """M draws for one patient: theta from the priors, MICE set, U. theta points are a Latin hypercube:
    stratified marginals, dimensions paired at random (a scrambled Sobol set of 40-200 points has some
    poorly mixed two-dimensional projections, which coupled the MICE set to the autoregulation mode)."""
    i, m, seed, conditions, horizons, nominal = args[:6]
    variant, limit = (args[6], args[7]) if len(args) > 6 else ("full", None)
    limit = m if limit is None else min(limit, m)
    ctx = _CTX
    rng = np.random.default_rng([seed, i])
    from scipy.stats import qmc
    names = factor_names(ctx.cfg)
    pts = qmc.LatinHypercube(len(names), seed=rng).random(m)
    out = np.full((limit, 1 + len(conditions) * len(horizons), len(ctx.cfg["outputs"])), np.nan, np.float32)
    n_err = 0
    for k in range(limit):
        th = nominal_theta(ctx.cfg) if nominal else theta_from_unit(ctx.cfg, pts[k])
        U = None
        if nominal:      # B4: one imputation, U at its prior mean except the abducted cIMT residual
            x = ctx.record(i, 0)
            U = {**{n: 0.0 for n in scm.NOISES}, "imt": scm.abduct(ctx.P, x, x["cimt_mean"], 1, rng)[0]["imt"]}
        Y, info = run_draw(ctx, i, th, U, rng, conditions, horizons, variant)
        out[k] = Y
        n_err += len(info["errors"])
    if nominal:
        pts[:] = np.nan
    return i, out, n_err, pts[:limit].astype(np.float32)


# ---------------------------------------------------------------- Sobol (E5)

def sobol_patients(ctx: Context) -> tuple[list[int], dict[int, dict]]:
    """Fixed patient subset and their base noise U for the Sobol analysis: random patients plus, so that the
    stenosis outputs are not empty, patients whose nominal draw has NASCET >= min_nascet."""
    sc = ctx.cfg["sobol"]
    rng = np.random.default_rng(sc["seed"])
    base = {}
    sten = []
    for i in range(len(ctx.cohort)):
        x = ctx.record(i, 0)
        U = scm.abduct(ctx.P, x, x["cimt_mean"], 1, rng)[0]
        base[i] = U
        if scm.mediators(ctx.P, x, U)["stenosis_pct"] / 100 >= ctx.cfg["min_nascet"]["value"]:
            sten.append(i)
    pick = list(rng.choice(sten, min(sc["enrich_stenosis"], len(sten)), replace=False))
    rest = [i for i in range(len(ctx.cohort)) if i not in pick]
    pick += list(rng.choice(rest, sc["patients"] - len(pick), replace=False))
    pick = [int(i) for i in pick]
    return pick, {i: base[i] for i in pick}


def sobol_task(args) -> tuple[int, int, np.ndarray]:
    """One (theta, patient) evaluation for the Sobol design: factual + conditions, acute horizon."""
    j, u, i, U_base = args
    ctx = _CTX
    th = theta_from_unit(ctx.cfg, np.asarray(u))
    x = ctx.record(i, th["mice_set"])
    # the cIMT residual is re-abducted for the MICE set; the other noises stay fixed (common random numbers)
    U = {**U_base, "imt": scm.abduct(ctx.P, x, x["cimt_mean"], 1, np.random.default_rng(0))[0]["imt"]}
    Y, _ = run_draw(ctx, i, th, U, None, ctx.cfg["sobol"]["conditions"], ["acute"])
    return j, i, Y


def sobol_outputs(cfg: dict, Y: np.ndarray) -> tuple[np.ndarray, list[str]]:
    """Scalar outputs of one theta from Y[patient, row, output] (rows: factual, then conditions):
    cohort-mean effect (cf - factual) of each condition on each Sobol output, plus factual means of
    the stenosis loss and the ICA flow. NaN rows (failed runs) are left out of the means."""
    outs, names = cfg["outputs"], []
    sel = [outs.index(o) for o in cfg["sobol"]["outputs"]]
    vals = []
    for r, c in enumerate(cfg["sobol"]["conditions"], start=1):
        for k in sel:
            vals.append(np.nanmean(Y[:, r, k] - Y[:, 0, k]))
            names.append(f"d[{c}] {outs[k]}")
    for o in ("stenosis_dp_mean_mmhg", "q_ica_mls"):
        vals.append(np.nanmean(Y[:, 0, outs.index(o)]))
        names.append(f"factual {o}")
    return np.array(vals), names

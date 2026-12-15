"""S4: stenosis loss and peak-velocity surrogate from the steady CFD sweep.

Usage:
  python scripts/s4_fit.py [--cases results/s4_cases.json]

Loss model (the Young-Tsai form, with coefficients fitted to CFD instead of taken from Seeley & Young):

    dP = Kv mu Q / (A0 D) + Kt rho / (2 A0^2) (A0/A1 - 1)^2 Q^2

1. Per geometry: Kv, Kt by non-negative least squares on its flow levels (relative residuals); a check
   that the two-term form fits each geometry, and the data behind the global fit.
2. Across geometries, one weighted least-squares fit to all runs, linear in five parameters and keeping
   the Young-Tsai structure (with r = A0/A1, x = ln r, L = Ls/D, d = D1/D0):
       Kv = r^2 (a L + b d)                (Young & Tsai 1973: a = 32 x 0.83, b = 32 x 1.64)
       Kt = t0 + t1 x + t2 L               (Young & Tsai 1973: Kt = 1.52)
   Fitting log K per geometry instead fails where the viscous term is negligible (NNLS returns Kv = 0).
   Leave-one-geometry-out (LOGO) errors on dP for every run of the held-out geometry.
3. Peak axial velocity: u_max / U_t (U_t = Q / A1, mean throat velocity) against throat Reynolds number
   and severity, the CFD counterpart of the peak systolic velocity.

Writes results/s4_fit.json (coefficients) and results/s4_report.md.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import nnls

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from carotwin.stenosis import StenosisSurrogate  # noqa: E402

GATE_ATOL = 133.3      # Pa, 1 mmHg
GATE_RTOL = 0.05
GATE_SHARE = 0.95


def geometry_key(r: dict) -> tuple:
    c = r["case"]
    return (round(c["nascet"], 6), round(c["length_ratio"], 6), c["model"])


def basis(c: dict, q: np.ndarray) -> np.ndarray:
    a0 = math.pi * (c["diameter"] / 2) ** 2
    a1 = a0 * (1 - c["nascet"]) ** 2
    bv = c["viscosity"] * q / (a0 * c["diameter"])
    bt = c["density"] / (2 * a0 ** 2) * (a0 / a1 - 1) ** 2 * q * q
    return np.stack([bv, bt], axis=1)


PARAMS = ["a", "b", "t0", "t1", "t2"]


def design(c: dict, q: np.ndarray) -> np.ndarray:
    """Columns multiplying (a, b, t0, t1, t2) in the global model."""
    s, lr = c["nascet"], c["length_ratio"]
    r = 1 / (1 - s) ** 2
    bv, bt = basis(c, q).T
    return np.stack([bv * r * r * lr, bv * r * r * (1 - s), bt, bt * math.log(r), bt * lr], axis=1)


def fit_global(geoms: list[dict], exclude: int | None = None) -> np.ndarray:
    X, y = [], []
    for i, g in enumerate(geoms):
        if i == exclude:
            continue
        dp = np.array(g["dp"])
        X.append(design(g["case"], np.array(g["q"])) / dp[:, None])
        y.append(np.ones_like(dp))
    coef, *_ = np.linalg.lstsq(np.vstack(X), np.concatenate(y), rcond=None)
    return coef


def predict_global(coef: np.ndarray, g: dict) -> np.ndarray:
    return design(g["case"], np.array(g["q"])) @ coef


def fit_geometries(runs: list[dict]) -> list[dict]:
    groups: dict[tuple, list[dict]] = {}
    for r in runs:
        groups.setdefault(geometry_key(r), []).append(r)
    out = []
    for key, rr in sorted(groups.items()):
        rr = sorted(rr, key=lambda r: r["flow"])
        q = np.array([r["flow"] for r in rr])
        dp = np.array([r["dp_excess"] for r in rr])
        B = basis(rr[0]["case"], q)
        w = 1 / np.maximum(dp, 1.0)                 # relative residuals
        k, _ = nnls(B * w[:, None], dp * w)
        pred = B @ k
        out.append({"nascet": key[0], "length_ratio": key[1], "model": key[2], "Kv": float(k[0]), "Kt": float(k[1]),
                    "n": len(rr), "max_rel_err": float(np.max(np.abs(pred - dp) / dp)),
                    "q": q.tolist(), "dp": dp.tolist(), "case": rr[0]["case"],
                    "u_max": [r["u_max"] for r in rr], "re_t": [r["re_throat"] for r in rr],
                    "re_d": [r["case"]["re_d"] for r in rr]})
    return out


def young_tsai_k(c: dict) -> tuple[float, float]:
    d0 = c["diameter"]
    d1 = d0 * (1 - c["nascet"])
    a0, a1 = math.pi * d0 ** 2 / 4, math.pi * d1 ** 2 / 4
    la = 0.83 * c["length_ratio"] * d0 + 1.64 * d1
    return 32 * (la / d0) * (a0 / a1) ** 2, 1.52


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cases", default=str(ROOT / "results" / "s4_cases.json"))
    args = ap.parse_args()
    runs_all = json.loads(Path(args.cases).read_text())
    # Acceptance. Strict: all residuals < 1e-5. Runs that stop at a residual floor (p ~1-2e-5, mostly
    # Re_D ~1200) are accepted below RESIDUAL_FLOOR: continuing three of them for 3000 more iterations moved
    # dP_excess by 6e-10, 8e-9 and 4e-4 (relative).
    RESIDUAL_FLOOR = 3e-5
    def accepted(r):
        return "dp_excess" in r and (r.get("converged") or max(r.get("residuals", {"x": 1}).values()) < RESIDUAL_FLOOR)
    runs = [r for r in runs_all if accepted(r)]
    floor = [r["tag"] for r in runs if not r.get("converged")]
    failed = [r["tag"] for r in runs_all if "dp_excess" not in r]
    unconv = [r["tag"] for r in runs_all if "dp_excess" in r and not accepted(r)]
    geoms = [g for g in fit_geometries(runs) if g["n"] >= 3]

    coef = fit_global(geoms)
    insample, logo, yt = [], [], []
    for i, g in enumerate(geoms):
        dp = np.array(g["dp"])
        insample += list(np.abs(predict_global(coef, g) - dp) / dp)
        logo += list(np.abs(predict_global(fit_global(geoms, i), g) - dp) / dp)
        B = basis(g["case"], np.array(g["q"]))
        ykv, ykt = young_tsai_k(g["case"])
        yt += list(np.abs(B @ np.array([ykv, ykt]) - np.array(g["dp"])) / np.array(g["dp"]))
    insample, logo, yt = np.array(insample), np.array(logo), np.array(yt)

    # primary surrogate: per-geometry Kv, Kt interpolated by RBF (carotwin.stenosis); LOGO in Pa
    def surrogate(gs):
        return StenosisSurrogate([g["nascet"] for g in gs], [g["length_ratio"] for g in gs],
                                 [g["Kv"] for g in gs], [g["Kt"] for g in gs], re_max=[max(g["re_d"]) for g in gs])
    sur = surrogate(geoms)
    pulse = ROOT / "results" / "s4_pulse.json"          # Ku from the pulsatile runs (scripts/s4_pulse.py)
    if pulse.exists() and "Ku_pooled" in json.loads(pulse.read_text()):
        sur.ku = float(json.loads(pulse.read_text())["Ku_pooled"])
    dp_all, abs_rbf, abs_glob = [], [], []
    for i, g in enumerate(geoms):
        dp = np.array(g["dp"])
        held = surrogate([h for j, h in enumerate(geoms) if j != i])
        kv, kt = (float(k[0]) for k in held.coefficients(g["nascet"], g["length_ratio"]))
        B = basis(g["case"], np.array(g["q"]))
        dp_all += list(dp)
        abs_rbf += list(np.abs(B @ np.array([kv, kt]) - dp))
        abs_glob += list(np.abs(predict_global(fit_global(geoms, i), g) - dp))
    dp_all, abs_rbf, abs_glob = map(np.array, (dp_all, abs_rbf, abs_glob))
    tol = GATE_ATOL + GATE_RTOL * dp_all

    def gate(a):
        return {"within": float(np.mean(a <= tol)), "worst_ratio": float(np.max(a / tol)),
                "abs_median_pa": float(np.median(a)), "abs_p90_pa": float(np.percentile(a, 90)),
                "abs_max_pa": float(a.max()), "rel_median": float(np.median(a / dp_all)),
                "rel_p90": float(np.percentile(a / dp_all, 90)), "passed": bool(np.mean(a <= tol) >= GATE_SHARE)}
    gate_rbf, gate_glob = gate(abs_rbf), gate(abs_glob)

    # peak velocity ratio u_max / U_t
    ratio, ret, sev = [], [], []
    for g in geoms:
        a1 = math.pi * (g["case"]["diameter"] / 2 * (1 - g["nascet"])) ** 2
        for q, um, rt in zip(g["q"], g["u_max"], g["re_t"]):
            ratio.append(um / (q / a1)); ret.append(rt); sev.append(g["nascet"])
    ratio, ret, sev = map(np.array, (ratio, ret, sev))
    Xr = np.stack([np.ones_like(ret), np.log(ret), sev], axis=1)
    cr, *_ = np.linalg.lstsq(Xr, ratio, rcond=None)
    rr = np.abs(Xr @ cr - ratio) / ratio

    fit = {"loss_model": "dP = Kv mu Q/(A0 D) + Kt rho/(2 A0^2) (A0/A1 - 1)^2 Q^2",
           "Kv": "r^2 (a L + b d), r = A0/A1, L = Ls/D, d = D1/D0", "Kt": "t0 + t1 ln r + t2 L",
           "coef": dict(zip(PARAMS, coef.tolist())),
           "young_tsai_coef": {"a": 32 * 0.83, "b": 32 * 1.64, "t0": 1.52, "t1": 0.0, "t2": 0.0},
           "error": {"in_sample_median": float(np.median(insample)), "in_sample_max": float(insample.max()),
                     "logo_median": float(np.median(logo)), "logo_p90": float(np.percentile(logo, 90)),
                     "logo_max": float(logo.max())},
           "u_ratio": "u_max / U_t = c0 + c1 log(Re_t) + c2 s", "u_ratio_coef": cr.tolist(),
           "range": {"nascet": [min(g["nascet"] for g in geoms), max(g["nascet"] for g in geoms)],
                     "length_ratio": [min(g["length_ratio"] for g in geoms), max(g["length_ratio"] for g in geoms)]},
           "model": sorted({g["model"] for g in geoms}),
           "gate": {"rule": f"|error| <= {GATE_ATOL:g} Pa + {GATE_RTOL:g} dP for >= {GATE_SHARE:.0%} of leave-one-geometry-out runs",
                    "surrogate": gate_rbf, "parametric": gate_glob},
           "surrogate": {**sur.to_dict(), "u_ratio": cr.tolist()}}
    (ROOT / "results" / "s4_fit.json").write_text(json.dumps(fit, indent=1))

    L = ["# S4: stenosis loss surrogate from the steady CFD sweep", "",
         f"{len(runs_all)} runs: {len(runs)} used ({len(runs) - len(floor)} with all residuals < 1e-5, {len(floor)} stopped "
         f"at a residual floor < {RESIDUAL_FLOOR:g}; continuing three of those 3000 iterations changed the loss by at most "
         f"0.04%), {len(unconv)} rejected, {len(failed)} failed. "
         f"{len(geoms)} geometries with at least 3 flow levels.", "",
         "## Per-geometry fit of the Young–Tsai form", "",
         "| NASCET | Ls/D | Re_D range | Re_t range | Kv | Kt | max rel. error over its flows | Young–Tsai Kv (Kt = 1.52) |",
         "|---|---|---|---|---|---|---|---|"]
    for g in geoms:
        L.append(f"| {g['nascet']:.2f} | {g['length_ratio']:.2f} | {min(g['re_d']):.0f}–{max(g['re_d']):.0f} | {min(g['re_t']):.0f}–{max(g['re_t']):.0f} | "
                 f"{g['Kv']:.1f} | {g['Kt']:.3f} | {100 * g['max_rel_err']:.1f}% | {young_tsai_k(g['case'])[0]:.1f} |")
    L += ["", "## Gate", "",
          f"Rule: |error| ≤ {GATE_ATOL:g} Pa (1 mmHg) + {100 * GATE_RTOL:g}% of ΔP for at least {100 * GATE_SHARE:.0f}% of the "
          "leave-one-geometry-out (LOGO) predictions: all runs of each held-out geometry, predicted from the other "
          f"{len(geoms) - 1}. The 1 mmHg floor is the unit in which clinical pressures are reported and far below the accuracy required of blood-pressure devices (mean difference ≤ 5 mmHg, ISO 81060-2); the 5% term is above the CFD "
          "discretisation error (GCI < 0.6%) and close to the RANS-vs-LES difference.", "",
          "| Model | within tolerance | worst error / tolerance | |error| median | P90 | max | relative median | P90 | gate |",
          "|---|---|---|---|---|---|---|---|---|"]
    for name, gd in (("Surrogate: per-geometry Kv, Kt + cubic RBF (primary)", gate_rbf),
                     ("Parametric: global Young–Tsai-form fit", gate_glob)):
        L.append(f"| {name} | {100 * gd['within']:.1f}% | {gd['worst_ratio']:.2f} | {gd['abs_median_pa']:.0f} Pa | "
                 f"{gd['abs_p90_pa']:.0f} Pa | {gd['abs_max_pa']:.0f} Pa | {100 * gd['rel_median']:.1f}% | "
                 f"{100 * gd['rel_p90']:.1f}% | {'passed' if gd['passed'] else 'not met'} |")
    L += ["", "The primary surrogate interpolates Kv/r² and Kt of the CFD geometries with a cubic radial basis function "
          "(linear polynomial, smoothing 1e-3) in (ln A0/A1, (Ls/D)/3), `carotwin.stenosis.StenosisSurrogate`. Trained "
          f"range: NASCET {sur.nascet.min():.2f}–{sur.nascet.max():.2f}, Ls/D {sur.length_ratio.min():.2f}–"
          f"{sur.length_ratio.max():.2f}.", ""]
    L += ["## Parametric form across geometries", "",
          "Kv = r² (a Ls/D + b D1/D0), Kt = t0 + t1 ln r + t2 Ls/D (r = A0/A1), one weighted least-squares fit "
          "to all runs:", "",
          "| | a | b | t0 | t1 | t2 |", "|---|---|---|---|---|---|",
          "| CFD fit | " + " | ".join(f"{v:.3g}" for v in coef) + " |",
          f"| Young & Tsai (1973) | {32 * 0.83:.3g} | {32 * 1.64:.3g} | 1.52 | 0 | 0 |", "",
          "Relative error on the CFD pressure loss; LOGO = leave one geometry out, all runs of the held-out geometry:", "",
          "| Model | median | 90th percentile | max |", "|---|---|---|---|",
          f"| CFD surrogate, in sample | {100 * np.median(insample):.1f}% | {100 * np.percentile(insample, 90):.1f}% | {100 * insample.max():.1f}% |",
          f"| CFD surrogate (LOGO) | {100 * np.median(logo):.1f}% | {100 * np.percentile(logo, 90):.1f}% | {100 * logo.max():.1f}% |",
          f"| Young–Tsai, literature coefficients | {100 * np.median(yt):.1f}% | {100 * np.percentile(yt, 90):.1f}% | {100 * yt.max():.1f}% |",
          "", "## Peak axial velocity", "",
          f"u_max / U_t = {cr[0]:.3f} + {cr[1]:.3f} ln(Re_t) + {cr[2]:.3f} s; median relative error "
          f"{100 * np.median(rr):.1f}%, max {100 * rr.max():.1f}% (U_t = Q / A1).", ""]
    # viscous-limit check: lubrication theory dP = 8 mu Q / pi * int (R^-4 - R0^-4) dx, valid for Re_t -> 0 and a
    # gentle taper; the CFD must approach it from above (inertia only adds loss)
    from carotwin.cfd import StenosisCase
    L += ["## Viscous-limit check", "",
          "Runs with Re_D ≤ 3: CFD loss over the lubrication-theory loss 8μQ/π ∫(R⁻⁴ − R0⁻⁴)dx "
          "(taper = (R0 − Rt) / (Ls/2)). The ratio must tend to 1 from above as the taper and Re_t go to 0.", "",
          "| NASCET | Ls/D | Re_t | taper | CFD (Pa) | lubrication (Pa) | ratio |", "|---|---|---|---|---|---|---|"]
    for r in sorted((r for r in runs if r["case"]["re_d"] <= 3), key=lambda r: -r["case"]["length_ratio"]):
        c = StenosisCase(**r["case"])
        x = np.linspace(c.x_start, c.x_end, 20001)
        lub = 8 * c.viscosity * c.flow / math.pi * np.trapezoid(c.radius(x) ** -4 - c.r0 ** -4, x)
        L.append(f"| {c.nascet:.2f} | {c.length_ratio:.2f} | {c.re_throat:.0f} | {(c.r0 - c.rt) / (c.ls / 2):.2f} | "
                 f"{r['dp_excess']:.2f} | {lub:.2f} | {r['dp_excess'] / lub:.3f} |")
    L.append("")
    if unconv or failed:
        L += ["Not converged: " + ", ".join(unconv) if unconv else "", "Failed: " + ", ".join(failed) if failed else "", ""]
    (ROOT / "results" / "s4_report.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

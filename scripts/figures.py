"""Figures from the aggregate result files (no patient data, no model runs).

  ~/carotwin-work/figvenv/bin/python scripts/figures.py   -> results/figures/*.png, *.pdf

Uses its own virtual environment (numpy + matplotlib) so the project .venv is not touched while
long runs use it. Inputs: results/s4_les.json, s4_pulse.json, s4_fit.json, s6_validation.json,
s6_validation.md (stenosis tables).

  fig_s6_waveforms   model vs Hoi et al. 2010 per waveform index, as z = (model - Hoi) / Hoi SD
  fig_s6_stenosis    PSV and ICA flow ratio vs NASCET (classic autoregulation, SI 0.55), SRU bands,
                     Neff et al. 2005 points; two panels, one y-axis each
  fig_s4_les         excess loss of k-omega SST and laminar relative to LES per reference case
  fig_s4_ku          fitted inertance Ku per accepted pulsatile case, pooled median, Young & Tsai 1.2
  fig_s5_e3          cohort median (IQR over patients) of the per-patient median effect, per intervention,
                     acute and long horizon, one panel per output (results/s5_summary.json)
  fig_s5_sobol       total-order Sobol indices, factor x output (runs/s5/sobol_n*.json: indices only)

A figure whose input file is missing is skipped.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import matplotlib
import matplotlib.ticker

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
RUNS = ROOT / "runs" / "s5"
OUT = RES / "figures"

# reference palette (light mode), slots 1-3 only (validated all-pairs); text in neutral inks
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, INK2, GRID, BAND = "#191919", "#666666", "#e6e6e6", "#f2f2f2"

plt.rcParams.update({
    "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9.5, "legend.fontsize": 8,
    "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
    "text.color": INK, "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True,
    "lines.linewidth": 2, "savefig.dpi": 300, "savefig.bbox": "tight", "figure.dpi": 100,
})


def save(fig, name: str) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"{name}.{ext}")
    plt.close(fig)
    print("wrote", OUT / f"{name}.png")


def fig_s6_waveforms() -> None:
    A = json.loads((RES / "s6_validation.json").read_text())["A"]
    order = [(v, i) for v in ("ica", "eca", "cca") for i in ("mean", "peak", "peak_avg", "PI", "RI")]
    label = {"mean": "mean flow", "peak": "peak flow", "peak_avg": "peak / mean", "PI": "PI", "RI": "RI"}
    rows = [(f"{v.upper()} {label[i]}", A[f"{v}_{i}"]["z"], v) for v, i in order if f"{v}_{i}" in A]
    fig, ax = plt.subplots(figsize=(5.2, 4.6))
    ax.axvspan(-1, 1, color=BAND, zorder=0, lw=0)
    ax.axvline(0, color=INK2, lw=0.8)
    y = np.arange(len(rows))[::-1]
    for yy, (name, z, v) in zip(y, rows):
        col = INK2 if v == "cca" else (BLUE if abs(z) <= 1 else ORANGE)
        ax.plot([0, z], [yy, yy], color=col, lw=1.2, solid_capstyle="round")
        ax.plot(z, yy, "o", ms=6.5, color=col, mec="white", mew=1.5, zorder=3)
        ax.text(z + (0.12 if z >= 0 else -0.12), yy, f"{z:+.2f}", va="center",
                ha="left" if z >= 0 else "right", color=INK2, fontsize=7.5)
    ax.set_yticks(y, [r[0] for r in rows])
    ax.set_xlim(-3.6, 1.6)
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("z = (model cohort mean − Hoi mean) / Hoi SD")
    ax.set_title("Lesion-free flow waveforms vs Hoi et al. 2010 (n = 94)", loc="left")
    ax.set_ylim(-0.8, len(rows) - 0.4)
    ax.text(0.95, -0.55, "±1 SD", ha="right", va="center", color=INK2, fontsize=7.5)
    fig.text(0.01, -0.03, "Blue: within 1 SD. Orange: outside. Grey (CCA): model inputs (SCM flow, prescribed Hoi shape).",
             fontsize=7, color=INK2)
    save(fig, "fig_s6_waveforms")


def stenosis_table(scenario: str = "classic SI 0.55") -> dict:
    md = (RES / "s6_validation.md").read_text()
    block = md.split(f"**{scenario}**", 1)[1].split("**", 1)[0]
    num = r"(-?[\d.]+)"
    rows = []
    for line in block.splitlines():
        m = re.match(rf"\| (\d+)% \| {num} \[{num}–{num}\] \| [^|]+\| [^|]+\| {num} \[{num}–{num}\] \| ([^|]+)\|", line)
        if m:
            g = [float(x) for x in m.groups()[:7]]
            neff = re.match(r"\s*([\d.]+) ± ([\d.]+)", m.group(8))
            rows.append(g + ([float(neff.group(1)), float(neff.group(2))] if neff else [np.nan, np.nan]))
    a = np.array(rows)
    return {"nascet": a[:, 0], "psv": a[:, 1:4], "ratio": a[:, 4:7], "neff": a[:, 7:9]}


def fig_s6_stenosis() -> None:
    t = stenosis_table()
    x = t["nascet"]
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.4, 3.2))
    # PSV with SRU bands (Grant et al. 2003): < 50% PSV < 125; 50-69% 125-230; >= 70% > 230 cm/s
    for (x0, x1, lo, hi) in ((25, 50, 0, 125), (50, 70, 125, 230), (70, 95, 230, 500)):
        a1.fill_between([x0, x1], lo, hi, color=BAND, lw=0, zorder=0)
    a1.plot([25, 95], [125, 125], color=GRID, lw=0.8)
    a1.plot([25, 95], [230, 230], color=GRID, lw=0.8)
    a1.fill_between(x, t["psv"][:, 1], t["psv"][:, 2], color=BLUE, alpha=0.18, lw=0)
    a1.plot(x, t["psv"][:, 0], color=BLUE, marker="o", ms=4.5, mec="white", mew=1)
    for xt, yt, txt in ((26, 118, "SRU < 50%"), (60.5, 140, "SRU 50–69%"), (71, 470, "SRU ≥ 70%")):
        a1.text(xt, yt, txt, fontsize=7, color=INK2, va="top")
    a1.set_xlim(25, 95)
    a1.set_ylim(0, 480)
    a1.set_xlabel("NASCET stenosis (%)")
    a1.set_ylabel("ICA peak systolic velocity (cm/s)")
    a1.set_title("PSV: model median, P10–P90; SRU bands (grey)", loc="left")
    # ICA flow ratio vs Neff et al. 2005
    a2.fill_between(x, t["ratio"][:, 1], t["ratio"][:, 2], color=BLUE, alpha=0.18, lw=0)
    a2.plot(x, t["ratio"][:, 0], color=BLUE, marker="o", ms=4.5, mec="white", mew=1, label="model")
    ok = ~np.isnan(t["neff"][:, 0])
    a2.errorbar(x[ok], t["neff"][ok, 0], yerr=t["neff"][ok, 1], fmt="s", ms=6, color=ORANGE, mec="white",
                mew=1, elinewidth=1.5, capsize=3, label="Neff et al. 2005 (±1 SD)")
    a2.set_xlim(25, 95)
    a2.set_ylim(0, 1.1)
    a2.set_xlabel("NASCET stenosis (%)")
    a2.set_ylabel("ICA flow / lesion-free ICA flow")
    a2.set_title("ICA flow ratio", loc="left")
    a2.legend(frameon=False, loc="lower left")
    fig.text(0.01, -0.04, "30 lesion-free cohort patients with imposed lesions (Ls/D 2), classic autoregulation, "
             "stump index 0.55. Neff grades stenosis by local degree.", fontsize=7, color=INK2)
    fig.tight_layout()
    save(fig, "fig_s6_stenosis")


def fig_s4_les() -> None:
    d = json.loads((RES / "s4_les.json").read_text())
    rows = [(v["case"], v) for v in d.values() if "les" in v]
    rows.sort(key=lambda r: (r[0]["nascet"], r[0]["re_d"]))
    lab = [f"{c['nascet']:.0%}\nRe {c['re_d']}" for c, _ in rows]
    sst = [100 * v["kOmegaSST"]["rel_diff_vs_les"] for _, v in rows]
    lam = [100 * v["laminar"]["rel_diff_vs_les"] for _, v in rows]
    x = np.arange(len(rows))
    w = 0.34
    fig, ax = plt.subplots(figsize=(4.8, 3.2))
    ax.axhspan(-10, 10, color=BAND, lw=0, zorder=0)
    ax.axhline(0, color=INK2, lw=0.8)
    for xx, val, dx, col in [(x, sst, -w / 2 - 0.01, BLUE), (x, lam, w / 2 + 0.01, AQUA)]:
        ax.bar(xx + dx, val, w, color=col, zorder=2)
    for xi, v in zip(x, sst):
        ax.text(xi - w / 2, v - 0.8, f"{v:.1f}", ha="center", va="top", fontsize=7, color=INK2)
    for xi, v in zip(x, lam):
        ax.text(xi + w / 2, v - 0.8, f"{v:.1f}", ha="center", va="top", fontsize=7, color=INK2)
    ax.set_xticks(x, lab)
    ax.set_ylim(-28, 12)
    ax.grid(axis="x", visible=False)
    ax.set_ylabel("excess loss vs LES (%)")
    ax.set_title("Steady RANS vs LES (WALE), Ls/D 2 (85%: 1.5); gate ±10% (grey)", loc="left")
    from matplotlib.patches import Patch
    ax.legend([Patch(color=BLUE), Patch(color=AQUA)], ["k-ω SST", "laminar"], frameon=False, loc="lower right",
              ncol=2)
    save(fig, "fig_s4_les")


def fig_s4_ku() -> None:
    d = json.loads((RES / "s4_pulse.json").read_text())
    rows = [r for r in d["rows"] if r.get("accepted") and r["nascet"] > 0]
    s = np.array([100 * r["nascet"] for r in rows])
    ku = np.array([r["Ku"] for r in rows])
    share = np.array([100 * r["inertial_share"] for r in rows])
    fig, ax = plt.subplots(figsize=(4.6, 3.2))
    ax.axhline(1.2, color=INK2, lw=1, ls=(0, (4, 3)))
    ax.text(41, 1.25, "Young & Tsai 1973: 1.2", color=INK2, fontsize=7.5, va="bottom")
    ax.axhline(d["Ku_pooled"], color=BLUE, lw=1)
    ax.text(83.5, d["Ku_pooled"] - 0.06, f"pooled median {d['Ku_pooled']:.2f}", color=INK2, fontsize=7.5, va="top",
            ha="right")
    ax.axhline(0, color=GRID, lw=0.8)
    ax.plot(s, ku, "o", ms=7, color=BLUE, mec="white", mew=1.5, zorder=3)
    for xi, yi, sh in zip(s, ku, share):
        ax.text(xi + 1, yi, f"{sh:.0f}%", fontsize=7, color=INK2, va="center")
    ax.set_xlim(38, 84)
    ax.set_xlabel("NASCET stenosis (%)")
    ax.set_ylabel("fitted inertance coefficient Ku")
    ax.set_title(f"Pulsatile URANS, 4 cycles ({len(rows)} accepted); labels: inertial share of loss",
                 loc="left", fontsize=8.5)
    save(fig, "fig_s4_ku")


E3_OUTPUTS = [("p_mean_mmhg", "Δ CCA mean pressure\n(mmHg)"), ("q_bed_mls", "Δ ICA-territory flow\n(mL/s)"),
              ("cca_tawss_pa", "Δ CCA TAWSS\n(Pa)"), ("stenosis_dp_mean_mmhg", "Δ stenosis mean ΔP\n(mmHg)")]
E3_LABELS = {"bp": "do(hypertension = 0)", "bp_target": "BP treated to 130/80", "bmi": "do(BMI ≤ 25)",
             "diabetes": "do(diabetes = 0)", "egfr": "do(eGFR ≥ 90)", "smoking": "do(smoking = 0)",
             "all": "all five", "no_plaque": "do(plaque = 0)"}


def fig_s5_e3(path: Path = RES / "s5_summary.json") -> None:
    if not path.exists():
        print("skip fig_s5_e3: no", path)
        return
    S = json.loads(path.read_text())
    E = S["E3"]
    ivs = [k for k in E3_LABELS if E.get(f"{k}/acute", {}).get("n", 0) > 0]
    fig, axes = plt.subplots(1, len(E3_OUTPUTS), figsize=(9.4, 0.42 * len(ivs) + 1.5), sharey=True)
    y = np.arange(len(ivs))[::-1]
    for ax, (o, lab) in zip(axes, E3_OUTPUTS):
        ax.axvline(0, color=INK2, lw=0.8)
        for h, dy, col in (("acute", 0.13, BLUE), ("long", -0.13, ORANGE)):
            for yy, iv in zip(y, ivs):
                r = E.get(f"{iv}/{h}", {}).get(o)
                if not r:
                    continue
                ax.plot(r["iqr"], [yy + dy] * 2, color=col, lw=2, solid_capstyle="round")
                ax.plot(r["median"], yy + dy, "o", ms=5.5, color=col, mec="white", mew=1.2, zorder=3)
        ax.set_title(lab, loc="left", fontsize=8.5)
        ax.grid(axis="y", visible=False)
        ax.ticklabel_format(axis="x", style="plain", useOffset=False)
        ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(3, symmetric=False))
    axes[0].set_yticks(y, [f"{E3_LABELS[iv]}  (n {E[f'{iv}/acute'].get('n', '')})" for iv in ivs])
    from matplotlib.lines import Line2D
    fig.legend([Line2D([], [], color=BLUE, marker="o", mec="white"), Line2D([], [], color=ORANGE, marker="o", mec="white")],
               ["acute", "long horizon"], frameon=False, ncol=2, loc="lower right", bbox_to_anchor=(1.0, -0.02))
    fig.text(0.01, -0.02, f"Per-patient median effect over {S.get('draws', '?')} draws; dot = cohort median, bar = IQR over "
             "the patients the intervention acts on.", fontsize=7, color=INK2)
    fig.tight_layout()
    save(fig, "fig_s5_e3")


def fig_s5_sobol(path: Path | None = None) -> None:
    files = sorted(RUNS.glob("sobol_n*.json")) if path is None else [path]
    if not files:
        print("skip fig_s5_sobol: no runs/s5/sobol_n*.json")
        return
    S = json.loads(files[-1].read_text())
    ST = np.clip(np.array(S["total_order"]).T, 0, 1)          # factors x outputs
    f, o = S["factors"], S["outputs"]
    from matplotlib.colors import LinearSegmentedColormap
    cmap = LinearSegmentedColormap.from_list("seq_blue", ["#ffffff", "#cfe3f9", "#7fb3ee", BLUE, "#0b3f7a"])
    fig, ax = plt.subplots(figsize=(0.9 * len(o) + 2.6, 0.32 * len(f) + 1.4))
    im = ax.imshow(ST, cmap=cmap, vmin=0, vmax=1, aspect="auto")
    for i in range(len(f)):
        for j in range(len(o)):
            v = ST[i, j]
            ax.text(j, i, f"{v:.2f}" if v >= 0.005 else "·", ha="center", va="center", fontsize=7,
                    color="white" if v > 0.55 else INK, fontweight="bold" if v >= 0.1 else "normal")
    ax.set_xticks(range(len(o)), [x.replace("_", " ") for x in o], rotation=35, ha="right")
    ax.set_yticks(range(len(f)), f)
    ax.grid(False)
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    cb = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02)
    cb.set_label("total-order index S_T")
    cb.outline.set_visible(False)
    ax.set_title(f"Global sensitivity (Saltelli n = {S['n']}, {S['patients']} patients); bold: S_T ≥ 0.1",
                 loc="left", fontsize=8.5)
    save(fig, "fig_s5_sobol")


def main() -> int:
    fig_s6_waveforms()
    fig_s6_stenosis()
    fig_s4_les()
    fig_s4_ku()
    fig_s5_e3()
    fig_s5_sobol()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

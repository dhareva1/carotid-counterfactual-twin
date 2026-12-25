"""Fig. 1: pipeline schematic -> figures/fig1_pipeline.png/.pdf (run with the figure venv)."""
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

OUT = Path(__file__).resolve().parent / "figures"
OUT.mkdir(exist_ok=True)
BLUE, ORANGE, AQUA, INK, MUTED = "#257de0", "#f47230", "#00b894", "#191919", "#666666"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9})

fig, ax = plt.subplots(figsize=(10, 4.4))
ax.set_xlim(0, 100)
ax.set_ylim(0, 50)
ax.axis("off")


def box(x, y, w, h, title, body, edge):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.4,rounding_size=1.2",
                                fc="white", ec=edge, lw=1.6))
    ax.text(x + w / 2, y + h - 2.2, title, ha="center", va="top", weight="bold", color=INK, fontsize=9)
    ax.text(x + w / 2, y + h - 6.6, body, ha="center", va="top", color=MUTED, fontsize=7.4, linespacing=1.35)


def arrow(x0, y0, x1, y1, color=INK, style="-|>", ls="-"):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle=style, mutation_scale=11,
                                 color=color, lw=1.3, linestyle=ls, shrinkA=0, shrinkB=0))


y, h = 22, 20
box(1, y, 17, h, "S1  Data", "CUBS records\n(n = 694)\nMICE, m = 20", BLUE)
box(23, y, 20, h, "S2  Causal model", "risk factors →\ncIMT, viscosity, BP,\nstiffness, flow,\ndiameter, plaque", BLUE)
box(48, y, 21, h, "S3  1D carotid model", "CCA–ICA–ECA, pulsatile;\nWindkessel outlets;\nautoregulation;\ncollateral (stump index)", BLUE)
box(74, y, 24, h, "Outputs", "MAP, ICA flow,\nICA-territory flow,\nTAWSS, ΔP, PSV,\ndistal ICA pressure", INK)
box(48, 1, 21, 15, "S4  Stenosis CFD", "RANS sweep (230 runs)\nLES check, URANS Ku\n→ loss surrogate", ORANGE)

arrow(18.8, 32, 22.2, 32)
arrow(43.8, 32, 47.2, 32)
arrow(69.8, 32, 73.2, 32)
arrow(58.5, 16.8, 58.5, 21.2, ORANGE)

# counterfactual annotation on S2
ax.text(33, 47.6, "abduction (U from observed cIMT) → do(·) → prediction, same U", ha="center",
        color=BLUE, fontsize=7.6)
arrow(33, 46.2, 33, 42.8, BLUE)

# S5 loop and S6
ax.add_patch(FancyBboxPatch((1, 1), 42, 15, boxstyle="round,pad=0.4,rounding_size=1.2",
                            fc="white", ec=AQUA, lw=1.6, ls="--"))
ax.text(22, 13.8, "S5  Counterfactual Monte Carlo", ha="center", va="top", weight="bold", color=INK)
ax.text(22, 9.8, "250 draws per patient over imputation set,\nlatent noise U and 11 assumptions;\ncommon random numbers; ablations B1–B4; Sobol",
        ha="center", va="top", color=MUTED, fontsize=7.4, linespacing=1.35)
box(74, 1, 24, 15, "S6  Validation", "Hoi 2010 waveforms\nSRU, IAC 2021 PSV\nNeff 2005 flow; V&V 40", AQUA)
arrow(86, 16.8, 86, 21.2, AQUA, style="<|-|>")

fig.savefig(OUT / "fig1_pipeline.png", dpi=300, bbox_inches="tight")
fig.savefig(OUT / "fig1_pipeline.pdf", bbox_inches="tight")
print("wrote", OUT / "fig1_pipeline.png")

from __future__ import annotations

import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
import numpy as np

OUT = Path(__file__).resolve().parent
BLUE = "#0072B2"
ORANGE = "#D55E00"
GREEN = "#009E73"
PURPLE = "#CC79A7"
INK = "#233142"
PALE = "#F5F7FA"

matplotlib.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 9,
        "axes.labelcolor": INK,
        "text.color": INK,
        "axes.edgecolor": "#667085",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "pdf.fonttype": 42,
        "savefig.facecolor": "white",
    }
)


def save_pair(fig: plt.Figure, stem: str) -> None:
    fig.savefig(OUT / f"{stem}.pdf", bbox_inches="tight")
    fig.savefig(OUT / f"{stem}.png", dpi=140, bbox_inches="tight")
    plt.close(fig)


def route_schematic() -> None:
    fig, ax = plt.subplots(figsize=(9.5, 3.55))
    ax.set_xlim(0, 10.6)
    ax.set_ylim(0, 4)
    ax.axis("off")
    ax.text(5.3, 3.78, "What the paper establishes, and what remains open", ha="center", va="center", fontsize=13, weight="bold", color=INK)
    ax.text(5.3, 3.42, "Specific proof routes meet limits; this is not a no-go theorem for every route", ha="center", va="center", fontsize=9.2, color="#475467")

    boxes = [
        (0.20, 2.02, 2.30, 1.27, BLUE, "Static-gap\nconditioning", "Clustering holds\non all-site gapped\nreferences; Gibbs\ngap weight and\nbuffer stay open."),
        (2.85, 2.02, 2.30, 1.27, ORANGE, "Fixed sup-norm\ncutoff", "A witness limits this\nfixed cutoff family;\nfree-law tail fails\nat linear scale."),
        (5.50, 2.02, 2.30, 1.27, PURPLE, "Static twist /\nWard", "This twist yields a\npower law; Ward has\nrestricted hypotheses."),
        (8.15, 2.02, 2.30, 1.27, GREEN, "Remaining\nroute", "Annealed det-squared\ncontrol near non-\ngapped clusters and\nstatic suppression\nremain open."),
    ]
    for x, y, w, h, color, heading, body in boxes:
        patch = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.04,rounding_size=0.08", linewidth=1.5, edgecolor=color, facecolor=PALE)
        ax.add_patch(patch)
        ax.text(x + 0.12, y + h - 0.20, heading, ha="left", va="center", fontsize=8.2, weight="bold", color=color, linespacing=1.0)
        ax.text(x + 0.12, y + 0.43, body, ha="left", va="center", fontsize=7.0, linespacing=1.15, color=INK)
    for x1, x2 in ((2.50, 2.85), (5.15, 5.50), (7.80, 8.15)):
        ax.add_patch(FancyArrowPatch((x1, 2.655), (x2, 2.655), arrowstyle="-|>", mutation_scale=11, color="#667085", linewidth=1.2))
    ax.text(0.30, 1.27, "Question", ha="left", va="center", fontsize=8, weight="bold", color="#475467")
    ax.text(0.30, 0.93, r"Does the full Gibbs state have a pairing ceiling at scale $O(\Omega)$?", ha="left", va="center", fontsize=10, color=INK)
    ax.text(0.30, 0.38, "Answer in this paper: unresolved. The ceiling is neither proved nor disproved.", ha="left", va="center", fontsize=9, weight="bold", color=GREEN)
    save_pair(fig, "route-schematic")


def cutoff_bound() -> None:
    kappa = 4.0
    a = 1.0
    z = np.logspace(-3, 1, 500)
    bound = np.array(
        [math.erfc(kappa * math.sqrt(12.0 * zi) / math.sqrt(2.0 * (1.0 - a * a / 60.0))) for zi in z]
    )
    fig, ax = plt.subplots(figsize=(7.3, 4.25))
    ax.semilogx(z, bound, color=BLUE, linewidth=2.5)
    ax.fill_between(z, 0.0, bound, color=BLUE, alpha=0.12)
    ax.set_xlim(z.min(), z.max())
    ax.set_ylim(0.0, 1.02)
    ax.set_xlabel(r"$z=\tau^3/(U\Omega^2)$")
    ax.set_ylabel(r"Lower bound on $\mathbb{P}_{\mathrm{free}}(E_x)$")
    ax.set_title("Free-law exclusion bound for one site", loc="left", color=INK, weight="bold", pad=10)
    ax.grid(True, which="major", color="#D0D5DD", linewidth=0.7)
    ax.text(
        0.97,
        0.95,
        r"$\kappa=4,\quad a=\beta\Omega=1$",
        transform=ax.transAxes,
        ha="right",
        va="top",
        color=INK,
        bbox={"boxstyle": "round,pad=0.3", "facecolor": "white", "edgecolor": "#D0D5DD"},
    )
    ax.text(
        0.97,
        0.78,
        "As z decreases, this lower bound tends to 1.",
        transform=ax.transAxes,
        ha="right",
        va="top",
        fontsize=8.5,
        color="#475467",
        bbox={"boxstyle": "round,pad=0.3", "facecolor": "white", "edgecolor": "#D0D5DD"},
    )
    save_pair(fig, "cutoff-bound")


if __name__ == "__main__":
    route_schematic()
    cutoff_bound()

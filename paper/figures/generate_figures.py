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
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 4)
    ax.axis("off")
    ax.text(5, 3.78, "What the paper establishes, and what remains open", ha="center", va="center", fontsize=13, weight="bold", color=INK)
    ax.text(5, 3.42, "Specific proof routes meet limits; this is not a no-go theorem for every route", ha="center", va="center", fontsize=9.2, color="#475467")

    boxes = [
        (0.28, 2.14, 2.15, 0.95, BLUE, "Static-gap conditioning", "Clustering holds on gapped\nreferences; Gibbs gap weight\nand buffer control remain open."),
        (2.75, 2.14, 2.15, 0.95, ORANGE, "Fixed sup-norm cutoff", "A determinant-zero witness\nlimits this cutoff family; its\nfree-law tail fails at linear scale."),
        (5.22, 2.14, 2.15, 0.95, PURPLE, "Static twist / Ward", "This twist gives a power law;\nthe Ward observation has\nrestricted hypotheses."),
        (7.69, 2.14, 2.03, 0.95, GREEN, "Remaining route", "Annealed det-squared control\nnear non-gapped clusters\nand static suppression: open."),
    ]
    for x, y, w, h, color, heading, body in boxes:
        patch = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.04,rounding_size=0.08", linewidth=1.5, edgecolor=color, facecolor=PALE)
        ax.add_patch(patch)
        ax.text(x + 0.12, y + h - 0.22, heading, ha="left", va="center", fontsize=9, weight="bold", color=color)
        ax.text(x + 0.12, y + 0.34, body, ha="left", va="center", fontsize=7.7, linespacing=1.22, color=INK)
    for x1, x2 in ((2.43, 2.75), (4.90, 5.22), (7.37, 7.69)):
        ax.add_patch(FancyArrowPatch((x1, 2.62), (x2, 2.62), arrowstyle="-|>", mutation_scale=11, color="#667085", linewidth=1.2))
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
        0.03,
        0.08,
        "As z decreases, this lower bound tends to 1.",
        transform=ax.transAxes,
        ha="left",
        va="bottom",
        fontsize=8.5,
        color="#475467",
    )
    save_pair(fig, "cutoff-bound")


if __name__ == "__main__":
    route_schematic()
    cutoff_bound()

#!/usr/bin/env python3
"""Generate counted-reference.pdf beside this file with Matplotlib."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch


INK = "#263238"
BLUE = "#155464"
TEAL = "#e7f2f4"
ORANGE = "#9a421e"
GRAY = "#545b60"
WIDTH_MM = 158


def box(ax, x, y, width, height, face, edge="#a4b3b8"):
    ax.add_patch(
        FancyBboxPatch(
            (x, y), width, height,
            boxstyle="round,pad=0.01,rounding_size=0.014",
            linewidth=0.7, edgecolor=edge, facecolor=face, zorder=2,
        )
    )


def flow(ax, x0, x1, y):
    ax.annotate(
        "", (x1, y), (x0, y),
        arrowprops={"arrowstyle": "-|>", "color": BLUE, "linewidth": 0.9},
    )


def draw_layout(ax):
    ax.set(xlim=(0, 1), ylim=(0, 1))
    ax.axis("off")
    ax.text(0, 0.99, "(a)  Optimal encoded-memory construction",
            weight="bold", va="top")

    box(ax, 0.012, 0.15, 0.34, 0.62, "#f5f7f8")
    box(ax, 0.407, 0.15, 0.205, 0.62, TEAL)
    box(ax, 0.672, 0.15, 0.315, 0.62, "#f5f7f8")

    ax.text(0.182, 0.68, "Joint input", ha="center", weight="bold")
    ax.text(0.182, 0.47, r"$n$ sensing qubits", ha="center", va="center")
    ax.text(0.182, 0.265, "Compressed reference\n" + r"in $m$ dual-rail pairs",
            ha="center", va="center", linespacing=1.2)
    ax.text(0.51, 0.60, "Same layer", ha="center", weight="bold")
    ax.text(0.51, 0.41, r"$\mathcal{E}_{p,\theta}^{\otimes N}$",
            ha="center", va="center", fontsize=12)
    ax.text(0.51, 0.23, r"$N=n+2m$", ha="center", va="center")
    ax.text(0.83, 0.68, "Terminal readout", ha="center", weight="bold")
    ax.text(0.83, 0.46, "Record erasure flags", ha="center", va="center")
    ax.text(0.83, 0.265, "Decode on correctable flags\n"
            "and read out the signal", ha="center", va="center", linespacing=1.2)
    for y in (0.50, 0.31):
        flow(ax, 0.37, 0.397, y)
        flow(ax, 0.63, 0.66, y)
    ax.text(0.83, 0.065, "Every trial counts", ha="center", va="center", color=GRAY)


MEMORY = BLUE
TILTED = "#a23e22"
BALANCED = "#494665"
CROSSING = 9/17


def pair_ratios(p):
    eta = 1-p
    balanced = 2*eta
    tilted = 4*eta/(1+np.sqrt(p*(2-p)))
    return balanced, tilted


def draw_ratio_axes(ax, damping):
    balanced, tilted = pair_ratios(damping)
    ax.axhline(1, color="#72777b", linewidth=0.8, linestyle=(0,(1,2)))
    ax.plot(damping, balanced, color=BALANCED, lw=1.35, linestyle=(0,(4,2)))
    ax.plot(damping, tilted, color=TILTED, lw=1.55)
    ax.tick_params(length=2.6, width=0.6, pad=3)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["bottom", "left"]].set_linewidth(0.7)
    ax.set_xlabel(r"Damping probability $p$", labelpad=3)


def draw_rate(fig):
    fig.text(0.06, 0.645, "(b)  Asymptotic information per physical probe, relative to " +
             r"$\eta/p$", weight="bold", fontsize=9)
    handles = [
        Line2D([], [], color=MEMORY, lw=1.9, label="Exact optimum"),
        Line2D([], [], color=TILTED, lw=1.55, label="Tilt-optimized pair moment"),
        Line2D([], [], color=BALANCED, lw=1.35, linestyle=(0,(4,2)),
               label="Balanced pair moment"),
    ]
    fig.legend(handles=handles, loc="center left", bbox_to_anchor=(0.055,0.587),
               ncol=3, frameon=False, handlelength=2.1, handletextpad=0.5,
               columnspacing=1.35, fontsize=7.7)

    full = fig.add_axes([0.097,0.133,0.44,0.378])
    full.set(xlim=(0,1), ylim=(-0.04,4.35))
    full.set_title("Full damping range", loc="left", fontsize=8, pad=4)
    full.set_ylabel(r"Rate / $(\eta/p)$", labelpad=3)
    full.set_xticks([0,0.25,0.5,0.75,1], ["0","0.25","0.5","0.75","1"])
    full.set_yticks([0,1,2,3,4])
    full.axvspan(0.5,1, color="#f0f2f2", zorder=-2)
    full.axvline(0.5, color="#b4bfc0", lw=0.65, zorder=-1)
    # A squared grid resolves the square-root approach to the p -> 0 endpoint.
    damping = np.linspace(0,1,801)**2
    draw_ratio_axes(full, damping)
    full.plot([0,0.5], [4,4], color=MEMORY, lw=1.9)
    full.plot([0,0.5], [4,4], "o", ms=4, mfc="white", mec=MEMORY,
              mew=1, clip_on=False, zorder=5)
    full.text(0.752,3.55, "Exact optimum\nunknown here", ha="center",
              va="center", color=GRAY, fontsize=7.4)
    full.text(0.752,2.60,r"$1/2\leq p<1$", ha="center", color=GRAY, fontsize=7.4)

    zoom = fig.add_axes([0.645,0.133,0.306,0.378])
    zoom.set(xlim=(0.47,0.55), ylim=(0.89,1.165))
    zoom.set_title("Near the crossing", loc="left", fontsize=8, pad=4)
    zoom.set_xticks([0.47,0.5,CROSSING,0.55], ["0.47","1/2","9/17","0.55"])
    zoom.set_yticks([0.9,1,1.1], ["0.9","1","1.1"])
    zoom.axvspan(0.5,CROSSING, color="#faeadd", zorder=-2)
    for p in (0.5,CROSSING):
        zoom.axvline(p, color="#c6a999", lw=0.65, zorder=-1)
    draw_ratio_axes(zoom, np.linspace(0.47,0.55,301))
    yhalf = pair_ratios(0.5)[1]
    zoom.plot([0.5,CROSSING], [yhalf,1], "o", color=TILTED, ms=3.5)
    zoom.plot([0.5],[1],"s", color=BALANCED, ms=3.1)
    zoom.annotate(r"$1.0718$", (0.5,yhalf), xytext=(0.507,1.124),
                  color=TILTED, fontsize=7.6, ha="left",
                  arrowprops={"arrowstyle":"-", "color":TILTED, "lw":0.65})

def main():
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8,
        "pdf.fonttype": 42,
        "text.color": INK,
        "axes.labelcolor": INK,
        "axes.edgecolor": INK,
        "xtick.color": INK,
        "ytick.color": INK,
    })
    fig = plt.figure(figsize=(WIDTH_MM / 25.4, 104 / 25.4), facecolor="white")
    draw_layout(fig.add_axes([0.06, 0.685, 0.91, 0.30]))
    draw_rate(fig)
    fig.savefig(
        Path(__file__).with_name("counted-reference.pdf"),
        metadata={"Title": "Counted reference and phase information", "CreationDate": None},
    )
    plt.close(fig)


if __name__ == "__main__":
    main()

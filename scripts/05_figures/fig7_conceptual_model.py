"""Generate the conceptual summary schematic (Figure 7) comparing assumed
progressive divergence with observed asynchronous, transitional and convergent
dynamics in human umbilical cord MSC trilineage differentiation.

This figure summarises Figs. 2-5 and Tables 1-2 qualitatively and displays no
new quantitative data.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle
import numpy as np
from scipy.interpolate import PchipInterpolator


PALETTE = {
    "Adi": "#C84B31",
    "Ost": "#2E78A6",
    "Cho": "#1B8A75",
    "navy": "#1E3A5F",
    "ink": "#1A2433",
    "sub": "#4E5968",
    "spine": "#222222",
    "band": "#ECEFF3",
    "arrow": "#6E7781",
}


def _logistic(x: np.ndarray, height: float, slope: float = 0.38, x0: float = 7.4) -> np.ndarray:
    raw = 1.0 / (1.0 + np.exp(-slope * (x - x0)))
    r0 = 1.0 / (1.0 + np.exp(-slope * (0.0 - x0)))
    r1 = 1.0 / (1.0 + np.exp(-slope * (21.0 - x0)))
    return height * (raw - r0) / (r1 - r0)


def render_figure7(out_dir: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "DejaVu Sans"],
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "axes.linewidth": 0.6,
    })

    width_mm, height_mm = 173.9, 102.0
    fig = plt.figure(figsize=(width_mm / 25.4, height_mm / 25.4), facecolor="white")

    ax_left = fig.add_axes([0.055, 0.165, 0.365, 0.720])
    ax_right = fig.add_axes([0.492, 0.315, 0.362, 0.570])
    ax_win = fig.add_axes([0.492, 0.165, 0.362, 0.116])

    fig.text(0.055, 0.920, "Assumed: progressive, synchronous divergence",
             fontsize=7.6, fontweight="bold", color=PALETTE["ink"], ha="left", va="bottom")
    fig.text(0.492, 0.920, "Observed in hUC-MSCs: asynchronous, transitional, convergent",
             fontsize=7.6, fontweight="bold", color=PALETTE["ink"], ha="left", va="bottom")

    x_fine = np.linspace(0.0, 21.0, 400)

    # Left panel: assumed progressive, synchronous divergence
    ax_left.axvspan(14.0, 21.0, ymin=0.0, ymax=0.98, color=PALETTE["band"], zorder=0)
    ax_left.text(17.5, 0.90, "single endpoint\ncanonical markers", fontsize=6.1,
                 color=PALETTE["sub"], ha="center", va="top", linespacing=1.18, zorder=2)

    ax_left.plot(x_fine, _logistic(x_fine, 0.78, 0.38, 7.2), color=PALETTE["Adi"], lw=1.7, label="Adipogenic", zorder=3)
    ax_left.plot(x_fine, _logistic(x_fine, 0.69, 0.38, 7.4), color=PALETTE["Ost"], lw=1.7, label="Osteogenic", zorder=3)
    ax_left.plot(x_fine, _logistic(x_fine, 0.60, 0.38, 7.6), color=PALETTE["Cho"], lw=1.7, label="Chondrogenic", zorder=3)

    ax_left.annotate(
        "lineages diverge together\nand stay apart",
        xy=(7.4, 0.36), xytext=(5.6, 0.70),
        fontsize=6.0, color=PALETTE["ink"], ha="center", va="center", linespacing=1.15,
        arrowprops=dict(arrowstyle="-|>,head_width=0.18,head_length=0.35", color=PALETTE["arrow"], lw=0.65),
        zorder=4,
    )
    ax_left.set_xlim(0.0, 21.4)
    ax_left.set_ylim(0.0, 1.06)
    ax_left.set_xticks([0, 4, 7, 14, 21])
    ax_left.set_yticks([])
    ax_left.set_xlabel("Day", fontsize=7.0, color=PALETTE["ink"], labelpad=3)
    ax_left.set_ylabel("Separation from the other lineages (schematic)", fontsize=6.7, color=PALETTE["ink"], labelpad=5)
    ax_left.tick_params(axis="x", labelsize=6.3, colors=PALETTE["ink"], length=2.6, width=0.55)
    for spine in ("top", "right"):
        ax_left.spines[spine].set_visible(False)
    ax_left.spines["left"].set_color(PALETTE["spine"])
    ax_left.spines["bottom"].set_color(PALETTE["spine"])
    ax_left.legend(loc="lower right", bbox_to_anchor=(0.98, 0.05), frameon=False,
                   fontsize=6.0, handlelength=1.4, labelspacing=0.35)

    # Right panel (upper): qualitative schematic of observed dynamics
    grad = np.linspace(0.0, 1.0, 256).reshape(1, -1)
    cmap_conv = LinearSegmentedColormap.from_list("conv", ["#9CB4CE", PALETTE["navy"]])
    ax_right.imshow(grad, aspect="auto", cmap=cmap_conv, extent=[4.0, 21.0, 1.08, 1.19], zorder=2)
    ax_right.text(12.5, 1.135, "induced responses converge (Fig. 4a)",
                  fontsize=5.6, fontweight="bold", color="white", ha="center", va="center", zorder=3)

    t_nodes = np.array([0.0, 4.0, 7.0, 14.0, 21.0])
    f_adi = PchipInterpolator(t_nodes, np.array([0.0, 0.80, 0.43, 0.56, 0.48]))
    f_ost = PchipInterpolator(t_nodes, np.array([0.0, 0.00, 0.49, 0.16, 0.17]))
    f_cho = PchipInterpolator(t_nodes, np.array([0.0, 0.99, 0.10, 0.40, 0.54]))

    ax_right.axhline(0.0, color="#CBD2D9", lw=0.6, zorder=1)
    ax_right.plot(x_fine, f_cho(x_fine), color=PALETTE["Cho"], lw=1.7, zorder=3)
    ax_right.plot(x_fine, f_adi(x_fine), color=PALETTE["Adi"], lw=1.7, zorder=3)
    ax_right.plot(x_fine, f_ost(x_fine), color=PALETTE["Ost"], lw=1.7, zorder=4)

    ax_right.annotate(
        "early stress &\ninnate-immune state (Fig. 3d)",
        xy=(4.15, 0.985), xytext=(6.2, 0.955),
        fontsize=5.6, color=PALETTE["ink"], ha="left", va="center", linespacing=1.12,
        arrowprops=dict(arrowstyle="-|>,head_width=0.16,head_length=0.32", color=PALETTE["arrow"], lw=0.6),
        zorder=7,
    )
    ax_right.annotate(
        "translational switch +\ntransient mitotic repression (Fig. 3d–f)",
        xy=(7.12, 0.50), xytext=(8.3, 0.745),
        fontsize=5.5, color=PALETTE["ink"], ha="left", va="center", linespacing=1.12,
        arrowprops=dict(arrowstyle="-|>,head_width=0.16,head_length=0.32", color=PALETTE["arrow"], lw=0.6),
        zorder=7,
    )
    ax_right.annotate(
        "attenuation (Fig. 3a)",
        xy=(9.6, float(f_adi(9.6)) + 0.015), xytext=(11.6, 0.595),
        fontsize=5.5, color=PALETTE["sub"], ha="left", va="center",
        arrowprops=dict(arrowstyle="-|>,head_width=0.16,head_length=0.32", color=PALETTE["arrow"], lw=0.6),
        zorder=7,
    )
    ax_right.annotate(
        "reversion / trough (Fig. 3a, 5a)",
        xy=(7.25, 0.10), xytext=(9.2, 0.045),
        fontsize=5.5, color=PALETTE["sub"], ha="left", va="center",
        arrowprops=dict(arrowstyle="-|>,head_width=0.16,head_length=0.32", color=PALETTE["arrow"], lw=0.6),
        zorder=7,
    )

    ax_right.text(21.45, 0.575, "late matrix\nprogramme (Fig. 4b)", fontsize=5.5, fontweight="bold",
                  color=PALETTE["Cho"], ha="left", va="center", linespacing=1.08, clip_on=False)
    ax_right.text(21.45, 0.435, "persistent\nprogramme (Fig. 4b)", fontsize=5.5, fontweight="bold",
                  color=PALETTE["Adi"], ha="left", va="center", linespacing=1.08, clip_on=False)
    ax_right.text(21.45, 0.170, "narrow late\nprogramme (Fig. 4b–c)", fontsize=5.5, fontweight="bold",
                  color=PALETTE["Ost"], ha="left", va="center", linespacing=1.08, clip_on=False)

    ax_right.set_xlim(0.0, 21.3)
    ax_right.set_ylim(0.0, 1.22)
    ax_right.set_xticks([])
    ax_right.set_yticks([])
    for spine in ("top", "right", "bottom"):
        ax_right.spines[spine].set_visible(False)
    ax_right.spines["left"].set_color(PALETTE["spine"])

    # Right panel (lower): readout windows
    bar_h = 0.25
    ax_win.add_patch(Rectangle((4.0, 0.72), 17.0, bar_h, facecolor=PALETTE["Adi"], edgecolor="none"))
    ax_win.text(12.5, 0.72 + bar_h / 2.0, "Adi markers, d4–21 (Table 1)", fontsize=5.2, fontweight="bold",
                color="white", ha="center", va="center")

    ax_win.add_patch(Rectangle((4.0, 0.39), 1.25, bar_h, facecolor=PALETTE["Cho"], edgecolor="none"))
    ax_win.add_patch(Rectangle((14.0, 0.39), 7.0, bar_h, facecolor=PALETTE["Cho"], edgecolor="none"))
    ax_win.text(9.6, 0.39 + bar_h / 2.0, "Cho: d4 + d14–21", fontsize=5.3, fontweight="bold",
                color=PALETTE["Cho"], ha="center", va="center")

    ax_win.add_patch(Rectangle((14.0, 0.06), 7.0, bar_h, facecolor=PALETTE["Ost"], edgecolor="none"))
    ax_win.text(17.5, 0.06 + bar_h / 2.0, "Ost composite, d14–21", fontsize=4.65, fontweight="bold",
                color="white", ha="center", va="center")

    ax_win.text(-0.5, 0.52, "readout\nwindows\n(Fig. 5)", fontsize=5.4, style="italic", color=PALETTE["sub"],
                ha="right", va="center", linespacing=1.08, clip_on=False)

    ax_win.set_xlim(0.0, 21.3)
    ax_win.set_ylim(0.0, 1.05)
    ax_win.set_xticks([0, 4, 7, 14, 21])
    ax_win.set_yticks([])
    ax_win.set_xlabel("Day", fontsize=7.0, color=PALETTE["ink"], labelpad=3)
    ax_win.tick_params(axis="x", labelsize=6.3, colors=PALETTE["ink"], length=2.6, width=0.55)
    for spine in ("top", "right", "left"):
        ax_win.spines[spine].set_visible(False)
    ax_win.spines["bottom"].set_color(PALETTE["spine"])

    fig.text(0.50, 0.025,
             "Schematic conceptual model summarising Figs. 2–5 and Tables 1–2; no new data are shown.",
             fontsize=5.8, style="italic", color=PALETTE["sub"], ha="center", va="bottom")

    fig.savefig(out_dir / "Fig7_temporal_model.pdf", format="pdf", facecolor="white")
    fig.savefig(out_dir / "Fig7_temporal_model.png", format="png", dpi=300, facecolor="white")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="Render conceptual summary schematic (Figure 7).")
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path(__file__).resolve().parents[2] / "output" / "figures",
        help="Output directory for Fig7_temporal_model.{pdf,png}",
    )
    args = parser.parse_args()
    render_figure7(args.out_dir)


if __name__ == "__main__":
    main()

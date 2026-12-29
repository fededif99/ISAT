"""
plotting.py
===========
Visualization utilities for bolted joint patterns and analysis results,
harmonized with ISAT's shared :class:`~isat.core.plot_style.PlotStyle` and
:func:`~isat.core.plot_style.smart_units`.
"""

from __future__ import annotations

from typing import Optional

import matplotlib.pyplot as plt
import numpy as np

from ...core.plot_style import DEFAULT_STYLE, PlotStyle, smart_units
from ...core.units import get_unit_system
from .joint import JointResult


def plot_joint(
    result: JointResult,
    ax=None,
    show_shear_vectors: bool = True,
    show_margins: bool = False,
    title: Optional[str] = None,
    output_path: Optional[str] = None,
    dpi: Optional[int] = None,
    style: PlotStyle = DEFAULT_STYLE,
):
    """
    Plot a bolted joint pattern colored by tension/compression (or Margin of Safety),
    with optional in-plane shear force arrows, weighted centroid, and heel line.
    """
    u = get_unit_system(getattr(result, "units", "si_mm"))
    created_fig = False
    if ax is None:
        fig, ax = plt.subplots(figsize=style.figsize_square)
        created_fig = True
    else:
        fig = ax.figure

    x = result.pattern.x
    y = result.pattern.y
    labels = result.pattern.labels
    bl = result.bolt_loads

    if show_margins:
        vals = result.table["MS_combined"].to_numpy()
        vals_plot = np.where(np.isfinite(vals), vals, np.nan)
        cmap = "RdYlGn"
        vmin = min(-0.5, float(np.nanmin(vals_plot))) if np.any(np.isfinite(vals_plot)) else -0.5
        vmax = max(1.0, float(np.nanmax(vals_plot))) if np.any(np.isfinite(vals_plot)) else 1.0
        cbar_label = "Combined Margin of Safety (MoS)"
    else:
        f_scale, f_lbl = smart_units(float(np.max(np.abs(bl.P_signed))) if bl.P_signed.size else 0.0, "force", u)
        vals_plot = bl.P_signed / f_scale
        abs_max = float(np.max(np.abs(vals_plot))) if np.max(np.abs(vals_plot)) > 0 else 1.0
        cmap = "coolwarm"
        vmin, vmax = -abs_max, abs_max
        cbar_label = f"Out-of-plane load P (+tension / -compression) [{f_lbl}]"

    sc = ax.scatter(
        x, y,
        c=vals_plot,
        cmap=cmap,
        vmin=vmin,
        vmax=vmax,
        s=150,
        edgecolors=style.colour_zero_line,
        linewidths=1.0,
        zorder=3,
        label="Fasteners",
    )
    fig.colorbar(sc, ax=ax, shrink=0.82, label=cbar_label)

    for xi, yi, lbl in zip(x, y, labels):
        ax.annotate(
            lbl,
            (xi, yi),
            textcoords="offset points",
            xytext=(0, 9),
            ha="center",
            fontsize=max(8, style.annotation_fontsize - 3),
            fontweight="bold",
            zorder=4,
        )

    span = max(float(np.ptp(x)), float(np.ptp(y)), 1.0)
    if show_shear_vectors and np.max(bl.Q) > 0:
        q_max = float(np.max(bl.Q))
        scale = 0.22 * span / q_max
        ax.quiver(
            x, y,
            bl.Qx * scale,
            bl.Qy * scale,
            angles="xy",
            scale_units="xy",
            scale=1.0,
            color=style.colour_zero_line,
            width=0.005,
            zorder=2,
            label="Shear Q",
        )

    xc, yc = bl.centroid
    ax.scatter(
        [xc], [yc],
        marker="x",
        s=115,
        linewidths=2.0,
        color=style.colour_udl,
        zorder=5,
        label="Centroid",
    )

    if "heel_point" in bl.info and "heel_angle_deg" in bl.info:
        x0, y0 = bl.info["heel_point"]
        th = np.radians(bl.info["heel_angle_deg"])
        t = np.array([np.cos(th), np.sin(th)])
        p1 = np.array([x0, y0]) - 0.8 * span * t
        p2 = np.array([x0, y0]) + 0.8 * span * t
        ax.plot(
            [p1[0], p2[0]], [p1[1], p2[1]],
            linestyle="--",
            color=style.colour_zero_line,
            linewidth=1.6,
            label="Heel line",
            zorder=1,
        )
        if "C_point" in bl.info:
            cx, cy = bl.info["C_point"]
            ax.scatter([cx], [cy], marker="^", s=105, color=style.colour_zero_line, zorder=5, label="Heel C")

    ax.set_xlabel(f"x ({u.length})", fontsize=style.label_fontsize)
    ax.set_ylabel(f"y ({u.length})", fontsize=style.label_fontsize)
    ax.set_title(
        title or f"{result.pattern.name} — {result.load.name} ({bl.method})",
        fontsize=max(13, style.title_fontsize - 4),
    )
    ax.grid(True, linestyle=":", alpha=style.grid_alpha + 0.2)
    ax.set_aspect("equal", adjustable="datalim")
    ax.legend(loc="best", fontsize=9)

    if created_fig:
        fig.tight_layout()

    if output_path is not None:
        fig.savefig(output_path, dpi=dpi or style.dpi, bbox_inches="tight")
        if created_fig:
            plt.close(fig)

    return ax

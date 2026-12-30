"""
plotting.py
===========
Diagnostic figures for web buckling, combined Bruhn Ch. C5 interaction, and
spanwise utilization envelopes using ISAT's shared :class:`PlotStyle` and
:func:`smart_units`.
"""

from __future__ import annotations

from typing import Optional

import matplotlib.pyplot as plt
import numpy as np

from ...core.plot_style import DEFAULT_STYLE, PlotStyle, smart_units
from ...core.units import get_unit_system


def _plot_interaction_panel(ax, res, style: PlotStyle) -> None:
    """Render Bruhn Ch. C5 interaction envelope & operating point on ``ax``."""
    rc, rb, rs = float(res.Rc), float(res.Rb), float(res.Rs)
    sf_int = float(res.interaction_sf)
    mos_int = sf_int - 1.0 if np.isfinite(sf_int) else float("inf")
    pt_color = style.colour_moment if (np.isinf(sf_int) or sf_int >= 1.0) else style.colour_max

    if rc > 0.0 and rb == 0.0:
        # Bruhn §C5.11: Rc + Rs^2 = 1
        rc_curve = np.linspace(0.0, 1.0, 200)
        rs_curve = np.sqrt(np.clip(1.0 - rc_curve, 0.0, None))
        ax.plot(rc_curve, rs_curve, color=style.colour_primary, linewidth=2.2, label="Bruhn §C5.11: Rc + Rs² = 1")
        ax.fill_between(rc_curve, 0.0, rs_curve, color=style.colour_primary, alpha=0.08)

        ax.scatter([rc], [rs], s=95, color=pt_color, edgecolors=style.colour_zero_line, zorder=5, label="Operating state")
        if np.isfinite(sf_int) and (rc > 0.0 or rs > 0.0):
            ax.plot(
                [0.0, sf_int * rc],
                [0.0, sf_int * rs],
                linestyle=":",
                color=style.colour_zero_line,
                linewidth=1.5,
                label=f"Load ray (SF={sf_int:.2f})",
            )
            ax.scatter([sf_int * rc], [sf_int * rs], marker="x", s=70, color=style.colour_zero_line, zorder=5)

        ax.set_xlabel("Compression Ratio Rc = f_c / F_ccr", fontsize=style.label_fontsize)
        ax.set_ylabel("Shear Ratio Rs = f_s / F_scr", fontsize=style.label_fontsize)
        ax.set_xlim(0.0, max(1.15, rc * 1.15))
        ax.set_ylim(0.0, max(1.15, rs * 1.15))
    else:
        # Bruhn §C5.10 (Rc = 0) & Fig. C5.19 (constant-Rc contour)
        rb_ref = np.linspace(0.0, 1.0, 200)
        rs_ref = np.sqrt(np.clip(1.0 - rb_ref ** 2, 0.0, None))
        ax.plot(
            rb_ref,
            rs_ref,
            color=style.colour_primary,
            linestyle="--" if rc > 0.0 else "-",
            linewidth=1.8 if rc > 0.0 else 2.2,
            label="Bruhn §C5.10 (Rc = 0): Rb² + Rs² = 1",
        )
        if rc <= 0.0:
            ax.fill_between(rb_ref, 0.0, rs_ref, color=style.colour_primary, alpha=0.08)

        if rc > 0.0:
            rc_draw = rc if rc < 1.0 else min(0.95, sf_int * rc) if np.isfinite(sf_int) else 0.0
            if 0.0 < rc_draw < 1.0:
                rem = 1.0 - rc_draw
                rb_max = rem ** (1.0 / 1.75)
                rb_c = np.linspace(0.0, rb_max, 200)
                inside = np.clip(1.0 - (rb_c / rb_max) ** 2, 0.0, None)
                rs_c = np.sqrt(rem * inside)
                ax.plot(
                    rb_c,
                    rs_c,
                    color=style.colour_udl,
                    linewidth=2.2,
                    label=f"Fig. C5.19 (Rc = {rc_draw:.2f})",
                )
                ax.fill_between(rb_c, 0.0, rs_c, color=style.colour_udl, alpha=0.10)

        ax.scatter([rb], [rs], s=95, color=pt_color, edgecolors=style.colour_zero_line, zorder=5, label="Operating state")
        if np.isfinite(sf_int) and (rb > 0.0 or rs > 0.0):
            ax.plot(
                [0.0, sf_int * rb],
                [0.0, sf_int * rs],
                linestyle=":",
                color=style.colour_zero_line,
                linewidth=1.5,
                label=f"Load ray (SF={sf_int:.2f})",
            )
            ax.scatter([sf_int * rb], [sf_int * rs], marker="x", s=70, color=style.colour_zero_line, zorder=5)

        ax.set_xlabel("Bending Ratio Rb = f_b / F_bcr", fontsize=style.label_fontsize)
        ax.set_ylabel("Shear Ratio Rs = f_s / F_scr", fontsize=style.label_fontsize)
        ax.set_xlim(0.0, max(1.15, rb * 1.15))
        ax.set_ylim(0.0, max(1.15, rs * 1.15))

    sf_txt = f"{sf_int:.3f}" if np.isfinite(sf_int) else "inf"
    mos_txt = f"{mos_int:+.3f}" if np.isfinite(mos_int) else "+inf"
    ax.text(
        0.03,
        0.96,
        f"Rc = {rc:.3f}\nRb = {rb:.3f}\nRs = {rs:.3f}\nSF = {sf_txt}\nMoS = {mos_txt}",
        transform=ax.transAxes,
        va="top",
        ha="left",
        fontsize=9,
        bbox={"boxstyle": "round,pad=0.35", "facecolor": "white", "alpha": 0.88, "edgecolor": "#CBD5E1"},
    )
    ax.set_title(
        f"Buckling Interaction ({res.interaction_method})",
        fontsize=max(12, style.title_fontsize - 5),
    )
    ax.grid(True, linestyle=":", alpha=style.grid_alpha + 0.15)
    ax.legend(loc="upper right", fontsize=8)


def _plot_utilization_panel(ax, result, res, style: PlotStyle) -> None:
    """Render spanwise utilization profile (if available) or per-mode bar chart."""
    u = get_unit_system(getattr(result, "units", res.units))
    detail_df = getattr(result, "detail_table", None)

    has_span = (
        detail_df is not None
        and not detail_df.empty
        and len(detail_df) >= 2
        and "Critical_s" in detail_df.columns
        and "Utilization" in detail_df.columns
    )

    if has_span:
        s_vals = detail_df["Critical_s"].to_numpy(dtype=float)
        util_vals = detail_df["Utilization"].to_numpy(dtype=float)
        s_max = float(np.max(np.abs(s_vals))) if s_vals.size else 0.0
        l_scale, l_lbl = smart_units(s_max, "length", u)
        s_plot = s_vals / l_scale

        order = np.argsort(s_plot)
        ax.plot(s_plot[order], util_vals[order], "-o", color=style.colour_primary, linewidth=2.0, markersize=4, label="Utilization (1/SF)")
        ax.axhline(1.0, color=style.colour_max, linestyle="--", linewidth=1.6, label="Limit (Util = 1.0)")

        stiffeners = getattr(result, "stiffener_positions", None)
        if stiffeners:
            for idx, sp in enumerate(stiffeners):
                ax.axvline(
                    float(sp) / l_scale,
                    color=style.colour_zero_line,
                    linestyle=":",
                    alpha=0.55,
                    label="Stiffener" if idx == 0 else None,
                )

        crit_s = float(getattr(result, "critical_position", s_vals[int(np.argmax(util_vals))])) / l_scale
        crit_u = float(np.max(util_vals)) if np.any(np.isfinite(util_vals)) else 0.0
        ax.scatter(
            [crit_s],
            [crit_u],
            marker="*",
            s=180,
            color=style.colour_max if crit_u > 1.0 else style.colour_moment,
            edgecolors=style.colour_zero_line,
            zorder=6,
            label="Governing",
        )
        ax.set_xlabel(f"Span Position s ({l_lbl})", fontsize=style.label_fontsize)
        ax.set_ylabel("Utilization (1 / SF)", fontsize=style.label_fontsize)
        ax.set_title("Spanwise Governing Utilization", fontsize=max(12, style.title_fontsize - 5))
        ax.set_ylim(0.0, max(1.2, crit_u * 1.2 if np.isfinite(crit_u) else 1.2))
        ax.grid(True, linestyle=":", alpha=style.grid_alpha + 0.15)
        ax.legend(loc="best", fontsize=8)
        return

    # Standalone / single-station per-mode utilization bar chart
    df = res.summary_table
    labels = df["Check"].tolist()
    sfs = df["SF"].to_numpy(dtype=float)
    utils = np.where(np.isinf(sfs), 0.0, np.where(sfs <= 0.0, np.nan, 1.0 / sfs))
    colors = [style.colour_moment if (np.isfinite(v) and v <= 1.0) else style.colour_max for v in utils]
    y_pos = np.arange(len(labels))
    plot_vals = np.nan_to_num(utils, nan=0.0)

    ax.barh(y_pos, plot_vals, color=colors, edgecolor=style.colour_zero_line, linewidth=0.7, alpha=0.88)
    ax.axvline(1.0, color=style.colour_max, linestyle="--", linewidth=1.6, label="Limit (Util = 1.0)")
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels, fontsize=9)
    ax.invert_yaxis()
    ax.set_xlabel("Utilization (1 / SF)", fontsize=style.label_fontsize)
    ax.set_title("Failure Mode Utilization", fontsize=max(12, style.title_fontsize - 5))
    max_u = float(np.max(plot_vals)) if plot_vals.size else 1.0
    ax.set_xlim(0.0, max(1.2, max_u * 1.2))
    ax.grid(True, axis="x", linestyle=":", alpha=style.grid_alpha + 0.15)
    ax.legend(loc="lower right", fontsize=8)


def plot_web_buckling(
    result,
    ax=None,
    title: Optional[str] = None,
    output_path: Optional[str] = None,
    dpi: Optional[int] = None,
    style: PlotStyle = DEFAULT_STYLE,
):
    """
    Plot Bruhn Ch. C5 interaction envelope and either the spanwise utilization
    profile (for multi-bay/envelope scans) or per-mode utilization bars.
    """
    res = getattr(result, "critical_result", result)
    created_fig = False

    if ax is None:
        fig, axes = plt.subplots(1, 2, figsize=style.figsize_wide)
        created_fig = True
        _plot_interaction_panel(axes[0], res, style)
        _plot_utilization_panel(axes[1], result, res, style)
        fig.suptitle(
            title or f"Web Buckling Check — {res.panel.name} (Governing SF = {res.min_sf:.3f})",
            fontsize=max(13, style.title_fontsize - 3),
            fontweight="bold",
        )
        fig.tight_layout(rect=[0, 0, 1, 0.94])
        ret_ax = axes[0]
    else:
        fig = ax.figure
        _plot_interaction_panel(ax, res, style)
        if title:
            ax.set_title(title, fontsize=max(12, style.title_fontsize - 4))
        ret_ax = ax

    if output_path is not None:
        fig.savefig(output_path, dpi=dpi or style.dpi, bbox_inches="tight")
        if created_fig:
            plt.close(fig)

    return ret_ax

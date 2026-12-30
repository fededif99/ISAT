"""
plotting.py
===========
Scale 2D perforated-web elevation schematic (opening contour, optional 45°
flange ring, horizontal stiffeners, adjacent web-post, and Tee Vierendeel
free-body labels) plus failure-mode utilization bar chart, styled with ISAT's
shared :class:`PlotStyle` and :func:`smart_units`.
"""

from __future__ import annotations

from typing import Optional

import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np

from ...core.plot_style import DEFAULT_STYLE, PlotStyle, smart_units
from ...core.units import get_unit_system


def _opening_polygon(xc: float, yc: float, length: float, height: float, rc: float, n_arc: int = 16):
    """Return ``(xs, ys)`` closed polygon tracing a rounded rectangle / circle / slot."""
    hx = 0.5 * length
    hy = 0.5 * height
    if rc <= 1e-12:
        xs = np.array([xc - hx, xc + hx, xc + hx, xc - hx, xc - hx])
        ys = np.array([yc - hy, yc - hy, yc + hy, yc + hy, yc - hy])
        return xs, ys

    r = min(rc, hx, hy)
    corners = [
        (xc + hx - r, yc + hy - r, 0.0, 0.5 * np.pi),
        (xc - hx + r, yc + hy - r, 0.5 * np.pi, np.pi),
        (xc - hx + r, yc - hy + r, np.pi, 1.5 * np.pi),
        (xc + hx - r, yc - hy + r, 1.5 * np.pi, 2.0 * np.pi),
    ]
    xs_list, ys_list = [], []
    for cx, cy, a0, a1 in corners:
        ang = np.linspace(a0, a1, n_arc)
        xs_list.append(cx + r * np.cos(ang))
        ys_list.append(cy + r * np.sin(ang))
    xs = np.concatenate(xs_list)
    ys = np.concatenate(ys_list)
    xs = np.append(xs, xs[0])
    ys = np.append(ys, ys[0])
    return xs, ys


def _plot_elevation_panel(ax, res, style: PlotStyle) -> None:
    u = get_unit_system(res.units)
    cut = res.cutout
    d = res.total_height
    hw = res.clear_web_height
    tf = res.flange_thickness

    l_scale, l_lbl = smart_units(max(d, cut.length), "length", u)
    f_scale, f_lbl = smart_units(max(abs(res.N_top), abs(res.N_bot), abs(res.V_top), abs(res.V_bot), 1.0), "force", u)

    w_win = max(2.2 * cut.length, 1.4 * d)
    if cut.center_spacing is not None:
        w_win = max(w_win, 1.6 * cut.center_spacing + cut.length)
    x_left = -0.5 * w_win
    x_right = 0.5 * w_win
    x_c = -0.25 * cut.center_spacing if cut.center_spacing is not None else 0.0

    # Web panel & flanges
    ax.add_patch(
        mpatches.Rectangle(
            (x_left / l_scale, -0.5 * hw / l_scale),
            w_win / l_scale,
            hw / l_scale,
            facecolor="#EFF6FF",
            edgecolor=style.colour_zero_line,
            linewidth=1.0,
            zorder=1,
        )
    )
    for y_fl in (0.5 * hw, -0.5 * d):
        ax.add_patch(
            mpatches.Rectangle(
                (x_left / l_scale, y_fl / l_scale),
                w_win / l_scale,
                tf / l_scale,
                facecolor="#CBD5E1",
                edgecolor=style.colour_zero_line,
                linewidth=1.2,
                zorder=2,
            )
        )

    # Adjacent ghost cutout & web-post highlight when center_spacing is given
    if cut.center_spacing is not None:
        x_adj = x_c + cut.center_spacing
        ax.add_patch(
            mpatches.Rectangle(
                ((x_c + 0.5 * cut.length) / l_scale, (cut.offset_y - 0.5 * cut.height) / l_scale),
                (cut.center_spacing - cut.length) / l_scale,
                cut.height / l_scale,
                facecolor="#FEF3C7",
                edgecolor="#D97706",
                linestyle="--",
                linewidth=1.0,
                alpha=0.65,
                zorder=2,
            )
        )
        gx, gy = _opening_polygon(x_adj, cut.offset_y, cut.length, cut.height, cut.corner_radius)
        ax.fill(gx / l_scale, gy / l_scale, facecolor="white", edgecolor="#94A3B8", linestyle="--", linewidth=1.2, zorder=3)

    # Optional 45° formed flange ring (Bruhn §C10.18)
    if cut.shape == "circular" and cut.flange_width_45 is not None:
        outer_d = cut.height + 2.0 * cut.flange_width_45
        fx, fy = _opening_polygon(x_c, cut.offset_y, outer_d, outer_d, 0.5 * outer_d, n_arc=24)
        ax.fill(fx / l_scale, fy / l_scale, facecolor="#BFDBFE", edgecolor=style.colour_primary, linewidth=1.2, zorder=3)

    # Primary cutout opening
    ox, oy = _opening_polygon(x_c, cut.offset_y, cut.length, cut.height, cut.corner_radius)
    ax.fill(ox / l_scale, oy / l_scale, facecolor="white", edgecolor=style.colour_primary, linewidth=2.0, zorder=4)

    # Horizontal reinforcing stiffeners
    if res.reinforcement is not None:
        r_len = 1.45 * cut.length
        r_t = res.reinforcement.thickness
        y_rt = cut.offset_y + 0.5 * cut.height + res.reinforcement.edge_offset
        y_rb = cut.offset_y - 0.5 * cut.height - res.reinforcement.edge_offset - r_t
        for idx, yr in enumerate((y_rt, y_rb)):
            ax.add_patch(
                mpatches.Rectangle(
                    ((x_c - 0.5 * r_len) / l_scale, yr / l_scale),
                    r_len / l_scale,
                    r_t / l_scale,
                    facecolor=style.colour_udl,
                    edgecolor=style.colour_zero_line,
                    linewidth=0.9,
                    zorder=5,
                    label="Reinforcement" if idx == 0 else None,
                )
            )

    # Vierendeel corner markers
    pt_col = style.colour_moment if res.passed else style.colour_max
    dx_k = max(0.0, 0.5 * cut.length - cut.corner_radius)
    dy_k = max(0.0, 0.5 * cut.height - cut.corner_radius)
    if cut.corner_radius > 0.0:
        cx_pts = [x_c - dx_k - cut.corner_radius / np.sqrt(2), x_c + dx_k + cut.corner_radius / np.sqrt(2)]
        cy_pts = [cut.offset_y - dy_k - cut.corner_radius / np.sqrt(2), cut.offset_y + dy_k + cut.corner_radius / np.sqrt(2)]
    else:
        cx_pts = [x_c - 0.5 * cut.length, x_c + 0.5 * cut.length]
        cy_pts = [cut.offset_y - 0.5 * cut.height, cut.offset_y + 0.5 * cut.height]
    pts_x = [cx_pts[0], cx_pts[1], cx_pts[0], cx_pts[1]]
    pts_y = [cy_pts[0], cy_pts[0], cy_pts[1], cy_pts[1]]
    ax.scatter(np.array(pts_x) / l_scale, np.array(pts_y) / l_scale, s=55, color=pt_col, edgecolors=style.colour_zero_line, zorder=6, label="Vierendeel corners")

    # Tee free-body annotations
    ax.text(
        x_c / l_scale,
        (0.5 * d + 0.08 * d) / l_scale,
        f"Top Tee: N={res.N_top / f_scale:+.1f} {f_lbl}, V={res.V_top / f_scale:+.1f} {f_lbl}",
        ha="center",
        va="bottom",
        fontsize=8.5,
        fontweight="bold",
        color=style.colour_zero_line,
    )
    ax.text(
        x_c / l_scale,
        (-0.5 * d - 0.08 * d) / l_scale,
        f"Bot Tee: N={res.N_bot / f_scale:+.1f} {f_lbl}, V={res.V_bot / f_scale:+.1f} {f_lbl}",
        ha="center",
        va="top",
        fontsize=8.5,
        fontweight="bold",
        color=style.colour_zero_line,
    )

    ax.set_xlim(x_left / l_scale, x_right / l_scale)
    ax.set_ylim((-0.74 * d) / l_scale, (0.74 * d) / l_scale)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel(f"Span x ({l_lbl})", fontsize=style.label_fontsize)
    ax.set_ylabel(f"Section y ({l_lbl})", fontsize=style.label_fontsize)
    ax.set_title(f"Web Cutout Elevation ({cut.shape})", fontsize=max(12, style.title_fontsize - 5))
    ax.grid(True, linestyle=":", alpha=style.grid_alpha)
    ax.legend(loc="lower right", fontsize=8)


def _plot_utilization_panel(ax, res, style: PlotStyle) -> None:
    df = res.summary_table
    labels = df["Check"].tolist()
    sfs = df["SF"].to_numpy(dtype=float)
    utils = np.where(np.isinf(sfs), 0.0, np.where(sfs <= 0.0, np.nan, 1.0 / sfs))
    colors = [style.colour_moment if (np.isfinite(v) and v <= 1.0) else style.colour_max for v in utils]
    plot_vals = np.nan_to_num(utils, nan=0.0)
    y_pos = np.arange(len(labels))

    ax.barh(y_pos, plot_vals, color=colors, edgecolor=style.colour_zero_line, linewidth=0.65, alpha=0.88)
    ax.axvline(1.0, color=style.colour_max, linestyle="--", linewidth=1.6, label="Limit (Util = 1.0)")
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels, fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel("Utilization (1 / SF)", fontsize=style.label_fontsize)
    ax.set_title("Failure Mode Utilization", fontsize=max(12, style.title_fontsize - 5))
    max_u = float(np.max(plot_vals)) if plot_vals.size else 1.0
    ax.set_xlim(0.0, max(1.2, max_u * 1.2))
    ax.grid(True, axis="x", linestyle=":", alpha=style.grid_alpha + 0.15)
    ax.legend(loc="lower right", fontsize=8)


def plot_web_cutout(
    result,
    ax=None,
    title: Optional[str] = None,
    output_path: Optional[str] = None,
    dpi: Optional[int] = None,
    style: PlotStyle = DEFAULT_STYLE,
):
    """Plot web cutout elevation schematic and failure-mode utilization bars."""
    res = getattr(result, "critical_result", result)
    created_fig = False

    if ax is None:
        fig, axes = plt.subplots(1, 2, figsize=style.figsize_wide)
        created_fig = True
        _plot_elevation_panel(axes[0], res, style)
        _plot_utilization_panel(axes[1], res, style)
        fig.suptitle(
            title or f"Web Cutout Check — {res.cutout.name} (Governing SF = {res.min_sf:.3f})",
            fontsize=max(13, style.title_fontsize - 3),
            fontweight="bold",
        )
        fig.tight_layout(rect=[0, 0, 1, 0.94])
        ret_ax = axes[0]
    else:
        fig = ax.figure
        _plot_elevation_panel(ax, res, style)
        if title:
            ax.set_title(title, fontsize=max(12, style.title_fontsize - 4))
        ret_ax = ax

    if output_path is not None:
        fig.savefig(output_path, dpi=dpi or style.dpi, bbox_inches="tight")
        if created_fig:
            plt.close(fig)

    return ret_ax

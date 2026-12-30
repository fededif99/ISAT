"""
beam_bridge.py
==============
Bridge between ``isat.beam.BeamSolver`` and :mod:`isat.checks.web_cutout`,
supporting single openings, arrays of identical openings, or heterogeneous
lists of spanwise openings with automatic nearest-neighbor web-post spacing
inference.
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from typing import List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from ...core.contracts import CheckResult, DetailCheck
from ...core.units import UnitSystem, get_unit_system
from .cutout import (
    CutoutDesignFactors,
    CutoutGeometry,
    CutoutReinforcement,
    WebCutoutResult,
    _coerce_cutout_factors,
    analyze_web_cutout,
)


def _util_from_sf(sf: float) -> float:
    if np.isinf(sf):
        return 0.0
    if sf <= 0.0:
        return float("inf")
    return float(1.0 / sf)


@dataclass
class WebCutoutSpanResult:
    """Wrapper returned by :func:`check_beam_web_cutout` for 1 or more openings."""

    critical_result: WebCutoutResult
    critical_position: float
    critical_label: str
    detail_table: pd.DataFrame
    units: UnitSystem
    messages: List[str] = field(default_factory=list)

    @property
    def governing_mode(self) -> str:
        return self.critical_result.governing_mode

    @property
    def min_sf(self) -> float:
        return self.critical_result.min_sf

    @property
    def min_margin(self) -> float:
        return self.critical_result.min_margin

    @property
    def passed(self) -> bool:
        return self.critical_result.passed

    @property
    def summary_table(self) -> pd.DataFrame:
        return self.critical_result.summary_table

    def report(self) -> str:
        lines = [
            f"Beam web cutout check — governing: {self.critical_label} "
            f"(s = {self.critical_position:g} {self.units.length})",
            "",
            self.critical_result.report(),
        ]
        if not self.detail_table.empty and "Opening" in self.detail_table.columns and len(self.detail_table) > 1:
            lines.extend(["", "Opening breakdown:", self.detail_table.to_string(index=False)])
        return "\n".join(lines)

    def to_check_result(self, name: str, location: str = "") -> CheckResult:
        import matplotlib.pyplot as plt
        from ...core.plot_style import DEFAULT_STYLE
        from .plotting import plot_web_cutout

        def _save_plot(output_path: str, dpi: int = 150) -> None:
            fig = plot_web_cutout(self, style=DEFAULT_STYLE).figure
            fig.savefig(output_path, dpi=dpi, bbox_inches="tight")
            plt.close(fig)

        all_msgs = list(dict.fromkeys(list(self.critical_result.messages) + list(self.messages)))
        return CheckResult(
            name=name,
            category="web_cutout",
            governing_mode=self.governing_mode,
            mos=self.min_margin,
            sf=self.min_sf,
            location=location or self.critical_label,
            units=self.units,
            summary_table=self.summary_table,
            detail_table=self.detail_table if not self.detail_table.empty else None,
            messages=all_msgs,
            raw_result=self,
            plot_fn=_save_plot,
        )


def _resolve_openings_list(
    cutout: Optional[CutoutGeometry],
    position: Optional[float],
    positions: Optional[Sequence[float]],
    openings: Optional[Sequence[Tuple[float, CutoutGeometry]]],
) -> List[Tuple[float, CutoutGeometry]]:
    specified = sum(
        [
            (position is not None),
            (positions is not None),
            (openings is not None),
        ]
    )
    if specified != 1:
        raise ValueError("Specify exactly one of 'position', 'positions', or 'openings'.")

    if openings is not None:
        raw = [(float(s), c) for s, c in openings]
        if not raw:
            raise ValueError("'openings' must contain at least one (position, CutoutGeometry) pair.")
    else:
        if cutout is None:
            raise ValueError("'cutout' is required when specifying 'position' or 'positions'.")
        if position is not None:
            raw = [(float(position), cutout)]
        else:
            pos_list = [float(s) for s in positions]
            if not pos_list:
                raise ValueError("'positions' must contain at least one station.")
            raw = [(s, cutout) for s in pos_list]

    # Auto-infer nearest-neighbor center spacing when >= 2 openings exist
    if len(raw) >= 2:
        sorted_pos = sorted(s for s, _ in raw)
        inferred: List[Tuple[float, CutoutGeometry]] = []
        for s_i, c_i in raw:
            if c_i.center_spacing is None:
                dists = [abs(s_j - s_i) for s_j in sorted_pos if abs(s_j - s_i) > 1e-12]
                if dists:
                    min_pitch = min(dists)
                    if min_pitch > c_i.length:
                        c_i = replace(c_i, center_spacing=min_pitch)
            inferred.append((s_i, c_i))
        return inferred
    return raw


def check_beam_web_cutout(
    solver,
    cutout: Optional[CutoutGeometry] = None,
    *,
    position: Optional[float] = None,
    positions: Optional[Sequence[float]] = None,
    openings: Optional[Sequence[Tuple[float, CutoutGeometry]]] = None,
    reinforcement: Optional[CutoutReinforcement] = None,
    side: str = "max",
    edge_restraint: str = "simply_supported",
    check_kt_yield: bool = False,
    F_cy: Optional[float] = None,
    F_sy: Optional[float] = None,
    F_su: Optional[float] = None,
    factors: Optional[CutoutDesignFactors] = None,
) -> WebCutoutSpanResult:
    """
    Evaluate one or more web cutouts along a solved ``BeamSolver`` using exact
    ``solver.get_section_state(s, side=side)`` queries.
    """
    if getattr(solver, "displacements", None) is None:
        raise ValueError("Beam solver has no static displacements yet. Call solver.solve_static() first.")

    u = get_unit_system(getattr(solver, "units", "si_mm"))
    fac = _coerce_cutout_factors(factors)
    items = _resolve_openings_list(cutout, position, positions, openings)

    best_res: Optional[WebCutoutResult] = None
    best_s = 0.0
    best_lbl = ""
    best_sf = float("inf")
    opening_rows = []

    for idx, (s_req, c_geom) in enumerate(items, start=1):
        state = solver.get_section_state(s_req, side=side)
        res = analyze_web_cutout(
            state.section,
            state.material,
            c_geom,
            N=state.N,
            V=state.V,
            M=state.M,
            reinforcement=reinforcement,
            edge_restraint=edge_restraint,
            check_kt_yield=check_kt_yield,
            F_cy=F_cy,
            F_sy=F_sy,
            F_su=F_su,
            factors=fac,
            units=state.units,
        )
        lbl = f"{c_geom.name} #{idx} @ s = {state.s:g} {u.length} ({side})"
        opening_rows.append(
            {
                "Opening": f"{c_geom.name} #{idx}",
                "Position_s": float(state.s),
                "Shape": c_geom.shape,
                "Center_Spacing": np.nan if c_geom.center_spacing is None else float(c_geom.center_spacing),
                "Governing_Mode": res.governing_mode,
                "SF": res.min_sf,
                "MoS": res.min_margin,
                "Utilization": _util_from_sf(res.min_sf),
                "Status": "PASS" if res.passed else "FAIL",
            }
        )
        if best_res is None or res.min_sf < best_sf:
            best_res = res
            best_s = float(state.s)
            best_lbl = lbl
            best_sf = res.min_sf

    detail_df = best_res.tee_table if len(items) == 1 else pd.DataFrame(opening_rows)
    return WebCutoutSpanResult(
        critical_result=best_res,
        critical_position=best_s,
        critical_label=best_lbl,
        detail_table=detail_df,
        units=u,
    )


@dataclass
class WebCutoutCheck(DetailCheck):
    """
    Attachable perforated-web cutout check for ``BeamSolver``.

    Provide exactly one of:
    * ``position`` + ``cutout`` (single opening)
    * ``positions`` + ``cutout`` (array of identical openings; neighbor spacing inferred)
    * ``openings=[(s1, cutout1), ...]`` (heterogeneous openings; neighbor spacing inferred)
    """

    cutout: Optional[CutoutGeometry] = None
    position: Optional[float] = None
    positions: Optional[Sequence[float]] = None
    openings: Optional[Sequence[Tuple[float, CutoutGeometry]]] = None
    reinforcement: Optional[CutoutReinforcement] = None
    name: str = "Web Cutout Check"
    side: str = "max"
    edge_restraint: str = "simply_supported"
    check_kt_yield: bool = False
    F_cy: Optional[float] = None
    F_sy: Optional[float] = None
    F_su: Optional[float] = None
    factors: CutoutDesignFactors = field(default_factory=CutoutDesignFactors)
    category: str = field(default="web_cutout", init=False)

    def __post_init__(self):
        # Validate configuration early
        _resolve_openings_list(self.cutout, self.position, self.positions, self.openings)

    def evaluate(self, solver) -> CheckResult:
        res = check_beam_web_cutout(
            solver,
            cutout=self.cutout,
            position=self.position,
            positions=self.positions,
            openings=self.openings,
            reinforcement=self.reinforcement,
            side=self.side,
            edge_restraint=self.edge_restraint,
            check_kt_yield=self.check_kt_yield,
            F_cy=self.F_cy,
            F_sy=self.F_sy,
            F_su=self.F_su,
            factors=self.factors,
        )
        return res.to_check_result(name=self.name, location=res.critical_label)

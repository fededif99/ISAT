"""
beam_bridge.py
==============
Bridge between ``isat.beam.BeamSolver`` and :mod:`isat.checks.web_buckling`,
supporting three exact evaluation modes via :class:`WebBucklingCheck`:

1. **Single station** (``position=s``)
2. **Stiffener-bounded bays** (``stiffener_positions=[s0, s1, ...]``)
3. **Full-span envelope scan** (default when both are omitted)
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from ...core.contracts import CheckResult, DetailCheck
from ...core.units import UnitSystem, get_unit_system
from .buckling import (
    BearingLoad,
    WebBucklingResult,
    WebDesignFactors,
    _coerce_factors,
    analyze_web_section,
    extract_web_geometry,
)


def _mesh_path_coords(mesh) -> np.ndarray:
    """Compute cumulative arc-length path coordinates for every mesh node."""
    coords = np.asarray(mesh.nodes, dtype=float)
    elements = np.asarray(mesh.elements, dtype=int)
    path = np.zeros(mesh.num_nodes, dtype=float)
    for eid in range(mesh.num_elements):
        n1, n2 = int(elements[eid, 0]), int(elements[eid, 1])
        seg = float(np.hypot(coords[n2, 0] - coords[n1, 0], coords[n2, 1] - coords[n1, 1]))
        path[n2] = path[n1] + seg
    return path


def _node_incident_angle(mesh, node: int) -> float:
    coords = np.asarray(mesh.nodes, dtype=float)
    elements = np.asarray(mesh.elements, dtype=int)
    for eid in range(mesh.num_elements):
        n1, n2 = int(elements[eid, 0]), int(elements[eid, 1])
        if n1 == node or n2 == node:
            return float(np.arctan2(coords[n2, 1] - coords[n1, 1], coords[n2, 0] - coords[n1, 0]))
    return 0.0


def _collect_solver_bearing_loads(
    solver,
    bearing_length: float,
    end_zone_depth: float,
) -> List[Tuple[float, BearingLoad]]:
    """
    Auto-detect concentrated transverse forces entering the web at support
    reaction nodes and applied point-load nodes.
    """
    mesh = solver.mesh
    path_coords = _mesh_path_coords(mesh)
    total_len = float(path_coords[-1]) if path_coords.size else 0.0

    # Accumulate transverse local forces per node separately for loads & reactions
    load_fy: Dict[int, float] = {}
    react_fy: Dict[int, float] = {}

    last_lc = getattr(solver, "last_load_case", None)
    if last_lc is not None:
        for ld in getattr(last_lc, "loads", ()):
            if not (hasattr(ld, "fx") and hasattr(ld, "fy")):
                continue
            node = getattr(ld, "node", None)
            if node is None:
                x_pos = getattr(ld, "x", None)
                if x_pos is None:
                    continue
                node = int(np.argmin(np.abs(mesh.nodes[:, 0] - float(x_pos))))
            node = int(node)
            theta = _node_incident_angle(mesh, node)
            fx = float(ld.fx)
            fy = float(ld.fy)
            f_trans = -np.sin(theta) * fx + np.cos(theta) * fy
            if abs(f_trans) > 1e-9:
                load_fy[node] = load_fy.get(node, 0.0) + f_trans

    reactions = getattr(solver, "reactions", None)
    bc_set = getattr(solver, "last_bc_set", None)
    constrained_nodes = set()
    if bc_set is not None:
        for dof in bc_set.get_all_constrained_dofs():
            constrained_nodes.add(int(dof) // 3)
        for sp in getattr(bc_set, "spring_supports", ()):
            constrained_nodes.add(int(sp.node))

    if reactions is not None:
        for node in range(mesh.num_nodes):
            rx = float(reactions[3 * node])
            ry = float(reactions[3 * node + 1])
            if (node in constrained_nodes) or (abs(rx) > 1e-9 or abs(ry) > 1e-9):
                theta = _node_incident_angle(mesh, node)
                r_trans = -np.sin(theta) * rx + np.cos(theta) * ry
                if abs(r_trans) > 1e-9:
                    react_fy[node] = r_trans

    all_nodes = sorted(set(load_fy) | set(react_fy))
    out: List[Tuple[float, BearingLoad]] = []
    for node in all_nodes:
        p_load = abs(load_fy.get(node, 0.0))
        p_react = abs(react_fy.get(node, 0.0))
        P_mag = max(p_load, p_react)
        if P_mag <= 1e-9:
            continue
        s_node = float(path_coords[node])
        is_end = (s_node <= end_zone_depth + 1e-9) or (s_node >= total_len - end_zone_depth - 1e-9)
        loc = "end" if is_end else "interior"
        kind = "Support" if p_react >= p_load else "Point Load"
        out.append(
            (
                s_node,
                BearingLoad(
                    P=P_mag,
                    bearing_length=bearing_length,
                    location=loc,
                    name=f"{kind} @ Node {node}",
                ),
            )
        )
    return out


@dataclass
class WebSpanResult:
    """Wrapper returned by :func:`check_beam_web_buckling` for any scan mode."""

    critical_result: WebBucklingResult
    critical_position: float
    critical_label: str
    mode: str
    detail_table: pd.DataFrame
    units: UnitSystem
    stiffener_positions: Optional[Tuple[float, ...]] = None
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
            f"Beam web buckling ({self.mode}) — governing: {self.critical_label} "
            f"(s = {self.critical_position:g} {self.units.length})",
            "",
            self.critical_result.report(),
        ]
        if not self.detail_table.empty and len(self.detail_table) > 1:
            lines.extend(["", "Spanwise breakdown:", self.detail_table.to_string(index=False)])
        return "\n".join(lines)

    def to_check_result(self, name: str, location: str = "") -> CheckResult:
        import matplotlib.pyplot as plt
        from ...core.plot_style import DEFAULT_STYLE
        from .plotting import plot_web_buckling

        def _save_plot(output_path: str, dpi: int = 150) -> None:
            fig = plot_web_buckling(self, style=DEFAULT_STYLE).figure
            fig.savefig(output_path, dpi=dpi, bbox_inches="tight")
            plt.close(fig)

        all_msgs = list(dict.fromkeys(list(self.critical_result.messages) + list(self.messages)))
        return CheckResult(
            name=name,
            category="web_buckling",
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


def _util_from_sf(sf: float) -> float:
    if np.isinf(sf):
        return 0.0
    if sf <= 0.0:
        return float("inf")
    return float(1.0 / sf)


def _sample_station_eval(
    solver,
    s: float,
    side: str,
    panel_length: Optional[float],
    bearing_loads: Sequence[BearingLoad],
    kwargs: dict,
) -> Tuple[float, WebBucklingResult]:
    state = solver.get_section_state(s, side=side)
    res = analyze_web_section(
        state.section,
        state.material,
        N=state.N,
        V=state.V,
        M=state.M,
        panel_length=panel_length,
        bearing_loads=bearing_loads,
        units=state.units,
        **kwargs,
    )
    return float(state.s), res


def check_beam_web_buckling(
    solver,
    *,
    position: Optional[float] = None,
    stiffener_positions: Optional[Sequence[float]] = None,
    panel_length: Optional[float] = None,
    side: str = "max",
    edge_restraint: str = "simply_supported",
    plasticity: str = "johnson",
    interaction_method: str = "bruhn_c5",
    interaction_exponents: Tuple[float, float, float] = (1.0, 1.75, 2.0),
    allow_post_buckling: bool = False,
    bearing_length: Optional[float] = None,
    bearing_loads: Sequence[BearingLoad] = (),
    F_cy: Optional[float] = None,
    F_sy: Optional[float] = None,
    F_su: Optional[float] = None,
    factors: Optional[WebDesignFactors] = None,
) -> WebSpanResult:
    """
    Evaluate web buckling along a solved ``BeamSolver`` in one of 3 modes:

    1. **Single station** (``position=s``)
    2. **Stiffener-bounded bays** (``stiffener_positions=[s0, s1, ...]``)
    3. **Full-span envelope scan** (default when both are omitted)
    """
    if getattr(solver, "displacements", None) is None:
        raise ValueError("Beam solver has no static displacements yet. Call solver.solve_static() first.")
    if position is not None and stiffener_positions is not None:
        raise ValueError("Specify at most one of 'position' or 'stiffener_positions'.")

    u = get_unit_system(getattr(solver, "units", "si_mm"))
    fac = _coerce_factors(factors)
    mesh = solver.mesh
    path_coords = _mesh_path_coords(mesh)
    total_len = float(path_coords[-1])
    tol = max(1e-9, 1e-9 * max(total_len, 1.0))

    common_kwargs = dict(
        edge_restraint=edge_restraint,
        plasticity=plasticity,
        interaction_method=interaction_method,
        interaction_exponents=interaction_exponents,
        allow_post_buckling=allow_post_buckling,
        F_cy=F_cy,
        F_sy=F_sy,
        F_su=F_su,
        factors=fac,
    )

    auto_bearings: List[Tuple[float, BearingLoad]] = []
    if bearing_length is not None:
        if bearing_length <= 0.0:
            raise ValueError(f"bearing_length must be positive, got {bearing_length}.")
        try:
            d0 = extract_web_geometry(solver.properties.get_section(0)).total_height
        except TypeError:
            d0 = 0.0
        auto_bearings = _collect_solver_bearing_loads(solver, float(bearing_length), end_zone_depth=d0)

    # Mode 1: Single explicit station
    if position is not None:
        s_req = float(position)
        if s_req < -tol or s_req > total_len + tol:
            raise ValueError(f"position={s_req} {u.length} is outside beam length [0, {total_len:.2f}] {u.length}.")
        s_eval = float(np.clip(s_req, 0.0, total_len))
        station_bearings = list(bearing_loads) + [
            bl for s_b, bl in auto_bearings if abs(s_b - s_eval) <= max(1e-6, 1e-6 * total_len)
        ]
        s_actual, res = _sample_station_eval(solver, s_eval, side, panel_length, station_bearings, common_kwargs)
        label = f"Station s = {s_actual:g} {u.length} ({side})"
        detail = pd.DataFrame(
            [
                {
                    "Region": label,
                    "Critical_s": s_actual,
                    "Panel_a": np.nan if panel_length is None else float(panel_length),
                    "Rc": res.Rc,
                    "Rb": res.Rb,
                    "Rs": res.Rs,
                    "Governing_Mode": res.governing_mode,
                    "SF": res.min_sf,
                    "MoS": res.min_margin,
                    "Utilization": _util_from_sf(res.min_sf),
                    "Status": "PASS" if res.passed else "FAIL",
                }
            ]
        )
        return WebSpanResult(
            critical_result=res,
            critical_position=s_actual,
            critical_label=label,
            mode="station",
            detail_table=detail,
            units=u,
            stiffener_positions=None,
        )

    # Mode 2: Stiffener-bounded bays
    if stiffener_positions is not None:
        stiffs = sorted(float(s) for s in stiffener_positions)
        if len(stiffs) < 2:
            raise ValueError("stiffener_positions must contain at least 2 stations to define a bay.")
        if stiffs[0] < -tol or stiffs[-1] > total_len + tol:
            raise ValueError(
                f"stiffener_positions [{stiffs[0]:g}, {stiffs[-1]:g}] outside beam length [0, {total_len:g}] {u.length}."
            )
        for i in range(len(stiffs) - 1):
            if stiffs[i + 1] - stiffs[i] <= tol:
                raise ValueError("stiffener_positions must be strictly increasing.")

        bay_rows = []
        best_res: Optional[WebBucklingResult] = None
        best_s = stiffs[0]
        best_label = ""
        best_sf = float("inf")

        for b_idx in range(len(stiffs) - 1):
            s0, s1 = stiffs[b_idx], stiffs[b_idx + 1]
            a_bay = s1 - s0
            samples: List[Tuple[float, str]] = [(s0, "right"), (s1, "left")]
            # Interior mesh nodes inside the bay (check both sides for load jumps)
            for sn in path_coords:
                sn_f = float(sn)
                if s0 + tol < sn_f < s1 - tol:
                    samples.append((sn_f, "left"))
                    samples.append((sn_f, "right"))
            # Interior element quarter points overlapping this bay
            for eid in range(mesh.num_elements):
                e0 = float(path_coords[int(mesh.elements[eid, 0])])
                e1 = float(path_coords[int(mesh.elements[eid, 1])])
                lo = max(e0, s0)
                hi = min(e1, s1)
                if hi - lo > tol:
                    for frac in (0.25, 0.5, 0.75):
                        samples.append((lo + frac * (hi - lo), "right"))

            bay_auto = [bl for s_b, bl in auto_bearings if (s0 - tol) <= s_b <= (s1 + tol)]
            bay_bearings = list(bearing_loads) + bay_auto

            bay_best_res: Optional[WebBucklingResult] = None
            bay_best_s = s0
            bay_best_sf = float("inf")
            for idx_s, (ss, sd) in enumerate(samples):
                # Attach bearing loads only once per bay (first sample) or match exact station
                s_val, r_val = _sample_station_eval(
                    solver,
                    ss,
                    sd,
                    a_bay,
                    bay_bearings if idx_s == 0 else (),
                    common_kwargs,
                )
                if bay_best_res is None or r_val.min_sf < bay_best_sf:
                    bay_best_res = r_val
                    bay_best_s = s_val
                    bay_best_sf = r_val.min_sf

            bay_lbl = f"Bay {b_idx + 1} [{s0:g}, {s1:g}] {u.length} @ s = {bay_best_s:g} {u.length}"
            bay_rows.append(
                {
                    "Region": f"Bay {b_idx + 1} [{s0:g}, {s1:g}]",
                    "Critical_s": bay_best_s,
                    "Panel_a": a_bay,
                    "Rc": bay_best_res.Rc,
                    "Rb": bay_best_res.Rb,
                    "Rs": bay_best_res.Rs,
                    "Governing_Mode": bay_best_res.governing_mode,
                    "SF": bay_best_res.min_sf,
                    "MoS": bay_best_res.min_margin,
                    "Utilization": _util_from_sf(bay_best_res.min_sf),
                    "Status": "PASS" if bay_best_res.passed else "FAIL",
                }
            )
            if best_res is None or bay_best_sf < best_sf:
                best_res = bay_best_res
                best_s = bay_best_s
                best_label = bay_lbl
                best_sf = bay_best_sf

        return WebSpanResult(
            critical_result=best_res,
            critical_position=best_s,
            critical_label=best_label,
            mode="panels",
            detail_table=pd.DataFrame(bay_rows),
            units=u,
            stiffener_positions=tuple(stiffs),
        )

    # Mode 3: Full-span envelope scan (1 summary row per element)
    elem_rows = []
    best_res = None
    best_s = 0.0
    best_label = ""
    best_sf = float("inf")
    used_bearing_ids = set()

    for eid in range(mesh.num_elements):
        n1, n2 = int(mesh.elements[eid, 0]), int(mesh.elements[eid, 1])
        e0, e1 = float(path_coords[n1]), float(path_coords[n2])
        e_samples = [
            (e0, "right"),
            (e0 + 0.25 * (e1 - e0), "right"),
            (e0 + 0.50 * (e1 - e0), "right"),
            (e0 + 0.75 * (e1 - e0), "right"),
            (e1, "left"),
        ]
        el_bearings = list(bearing_loads)
        for bi, (s_b, bl) in enumerate(auto_bearings):
            if bi not in used_bearing_ids and (e0 - tol) <= s_b <= (e1 + tol):
                el_bearings.append(bl)
                used_bearing_ids.add(bi)

        el_best_res: Optional[WebBucklingResult] = None
        el_best_s = e0
        el_best_sf = float("inf")
        for idx_s, (ss, sd) in enumerate(e_samples):
            s_val, r_val = _sample_station_eval(
                solver,
                ss,
                sd,
                panel_length,
                el_bearings if idx_s == 0 else (),
                common_kwargs,
            )
            if el_best_res is None or r_val.min_sf < el_best_sf:
                el_best_res = r_val
                el_best_s = s_val
                el_best_sf = r_val.min_sf

        el_lbl = f"Full-Span Envelope @ s = {el_best_s:g} {u.length} (el {eid})"
        elem_rows.append(
            {
                "Region": f"Element {eid}",
                "Critical_s": el_best_s,
                "Panel_a": np.nan if panel_length is None else float(panel_length),
                "Rc": el_best_res.Rc,
                "Rb": el_best_res.Rb,
                "Rs": el_best_res.Rs,
                "Governing_Mode": el_best_res.governing_mode,
                "SF": el_best_res.min_sf,
                "MoS": el_best_res.min_margin,
                "Utilization": _util_from_sf(el_best_res.min_sf),
                "Status": "PASS" if el_best_res.passed else "FAIL",
            }
        )
        if best_res is None or el_best_sf < best_sf:
            best_res = el_best_res
            best_s = el_best_s
            best_label = el_lbl
            best_sf = el_best_sf

    return WebSpanResult(
        critical_result=best_res,
        critical_position=best_s,
        critical_label=best_label,
        mode="envelope",
        detail_table=pd.DataFrame(elem_rows),
        units=u,
        stiffener_positions=None,
    )


@dataclass
class WebBucklingCheck(DetailCheck):
    """
    Attachable web stability, strength, and crippling check for ``BeamSolver``.

    Supports single-station (``position=...``), stiffener-bay scan
    (``stiffener_positions=[...]``), or full-span envelope scan (default).
    """

    name: str = "Web Buckling Check"
    position: Optional[float] = None
    stiffener_positions: Optional[Sequence[float]] = None
    panel_length: Optional[float] = None
    side: str = "max"
    edge_restraint: str = "simply_supported"
    plasticity: str = "johnson"
    interaction_method: str = "bruhn_c5"
    interaction_exponents: Tuple[float, float, float] = (1.0, 1.75, 2.0)
    allow_post_buckling: bool = False
    bearing_length: Optional[float] = None
    bearing_loads: Sequence[BearingLoad] = field(default_factory=tuple)
    F_cy: Optional[float] = None
    F_sy: Optional[float] = None
    F_su: Optional[float] = None
    factors: WebDesignFactors = field(default_factory=WebDesignFactors)
    category: str = field(default="web_buckling", init=False)

    def __post_init__(self):
        if self.position is not None and self.stiffener_positions is not None:
            raise ValueError("Specify at most one of 'position' or 'stiffener_positions'.")

    def evaluate(self, solver) -> CheckResult:
        res = check_beam_web_buckling(
            solver,
            position=self.position,
            stiffener_positions=self.stiffener_positions,
            panel_length=self.panel_length,
            side=self.side,
            edge_restraint=self.edge_restraint,
            plasticity=self.plasticity,
            interaction_method=self.interaction_method,
            interaction_exponents=self.interaction_exponents,
            allow_post_buckling=self.allow_post_buckling,
            bearing_length=self.bearing_length,
            bearing_loads=self.bearing_loads,
            F_cy=self.F_cy,
            F_sy=self.F_sy,
            F_su=self.F_su,
            factors=self.factors,
        )
        return res.to_check_result(name=self.name, location=res.critical_label)

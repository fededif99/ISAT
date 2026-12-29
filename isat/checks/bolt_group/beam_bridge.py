"""
beam_bridge.py
==============
Bridge between ``isat.beam.BeamSolver`` (2D beam finite element solver) and
``isat.checks.bolt_group`` (3D bolted-joint analysis), plus the attachable
:class:`BoltJointCheck` (:class:`~isat.core.contracts.DetailCheck`).

Coordinate mapping at a beam node or cut
----------------------------------------
``isat.beam`` solves in planar axes:
* Beam axis:    ``+X`` (axial force ``N``)
* Transverse:   ``+Y`` (shear force ``V``)
* Out-of-plane: ``+Z`` (bending moment ``Mz``, CCW positive)

Using an explicit proper rotation matrix ``R`` (``det(R) = +1``) maps planar
beam actions ``(Fx_b, Fy_b, Mz_b)`` to 3D bolted-joint coordinates
``(x_j, y_j, z_j)`` (where ``+z_j`` pulls the plate away from the base) with
zero sign ambiguity:

1. ``axis_map='end_plate'`` (cantilever wall / splice flange perpendicular to beam X):
   * ``+z_j = s * X_b``, ``+y_j = Y_b``, ``+x_j = -s * Z_b`` (``s = ±1`` via ``outward_sign``)
2. ``axis_map='base_plate'`` (joint faying plane parallel to beam X–Z plane):
   * ``+z_j = s * Y_b``, ``+x_j = X_b``, ``+y_j = -s * Z_b``
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Optional, Sequence, Union

import numpy as np

from ...core.contracts import CheckResult, DetailCheck
from ...core.units import get_unit_system
from .fasteners import Fastener, Plate
from .joint import DesignFactors, JointResult, analyze_joint
from .loads import JointLoad
from .pattern import BoltPattern


def _basis_matrix(axis_map: str, outward_sign: int = 1) -> np.ndarray:
    """
    Return the 3x3 proper rotation matrix ``R`` (``det(R) = +1``) mapping vectors
    from beam coordinates ``(X_b, Y_b, Z_b)`` to joint coordinates ``(x_j, y_j, z_j)``.
    """
    s = 1.0 if outward_sign >= 0 else -1.0
    if axis_map == "end_plate":
        ex = np.array([0.0, 0.0, -s])
        ey = np.array([0.0, 1.0, 0.0])
        ez = np.array([s, 0.0, 0.0])
    elif axis_map == "base_plate":
        ex = np.array([1.0, 0.0, 0.0])
        ey = np.array([0.0, 0.0, -s])
        ez = np.array([0.0, s, 0.0])
    else:
        raise ValueError(f"Unknown axis_map '{axis_map}'. Use 'end_plate' or 'base_plate'.")

    R = np.vstack([ex, ey, ez])
    if not np.isclose(np.linalg.det(R), 1.0):
        raise AssertionError("Transformation matrix must be right-handed (det=+1).")
    return R


def load_from_beam_reaction(
    solver,
    node: int,
    *,
    axis_map: str = "end_plate",
    outward_sign: int = 1,
    frame: str = "local",
    eccentricity: tuple[float, float] = (0.0, 0.0),
    ref: tuple[float, float, float] = (0.0, 0.0, 0.0),
    name: Optional[str] = None,
) -> JointLoad:
    """
    Extract the nodal reaction at ``node`` from a solved ``BeamSolver`` and
    convert it into a :class:`JointLoad` acting *on* the bolted joint in the
    solver's active :class:`~isat.core.units.UnitSystem`.
    """
    units = get_unit_system(getattr(solver, "units", "si_mm"))

    if hasattr(solver, "get_joint_load"):
        pload = solver.get_joint_load(node, frame=frame, eccentricity=eccentricity)
        F_beam = np.array([pload.Fx, pload.Fy, 0.0], dtype=float)
        M_beam = np.array([0.0, 0.0, pload.Mz], dtype=float)
    else:
        if getattr(solver, "reactions", None) is None:
            raise ValueError("Beam solver has no reactions yet. Call solver.solve_static() first.")
        rx = float(solver.reactions[3 * node])
        ry = float(solver.reactions[3 * node + 1])
        rmz = float(solver.reactions[3 * node + 2])
        dx, dy = float(eccentricity[0]), float(eccentricity[1])
        fx_act, fy_act = -rx, -ry
        mz_act = -rmz + ((-dx) * fy_act - (-dy) * fx_act)
        F_beam = np.array([fx_act, fy_act, 0.0], dtype=float)
        M_beam = np.array([0.0, 0.0, mz_act], dtype=float)

    R = _basis_matrix(axis_map, outward_sign=outward_sign)
    F_j = R @ F_beam
    M_j = R @ M_beam

    lc_name = getattr(getattr(solver, "last_load_case", None), "name", None)
    default_name = f"Node {node} reaction" + (f" ({lc_name})" if lc_name else "")

    return JointLoad(
        Fx=float(F_j[0]),
        Fy=float(F_j[1]),
        Fz=float(F_j[2]),
        Mx=float(M_j[0]),
        My=float(M_j[1]),
        Mz=float(M_j[2]),
        ref=ref,
        name=name or default_name,
        units=units,
    )


def load_from_beam_cut(
    solver,
    position: float,
    *,
    axis_map: str = "end_plate",
    outward_sign: int = 1,
    side: str = "right",
    ref: tuple[float, float, float] = (0.0, 0.0, 0.0),
    name: Optional[str] = None,
) -> JointLoad:
    """
    Extract exact internal forces ``(N, V, M)`` at path coordinate ``position``
    from a solved ``BeamSolver`` and return a :class:`JointLoad` for checking a
    bolted splice or flange at that cut.
    """
    if getattr(solver, "displacements", None) is None:
        raise ValueError("Beam solver has no displacements yet. Call solver.solve_static() first.")

    units = get_unit_system(getattr(solver, "units", "si_mm"))

    if hasattr(solver, "get_section_state"):
        state = solver.get_section_state(position, side=side)
        N, V, M = state.N, state.V, state.M
    else:
        res = solver.calculate_internal_forces(num_points=max(101, 10 * solver.mesh.num_elements + 1))
        s = np.asarray(res["path_positions"], dtype=float)
        if position < s.min() - 1e-9 or position > s.max() + 1e-9:
            raise ValueError(
                f"position={position} {units.length} is outside beam length "
                f"[{s.min():.2f}, {s.max():.2f}] {units.length}."
            )
        N = float(np.interp(position, s, res["axial_forces"]))
        V = float(np.interp(position, s, res["shear_forces"]))
        M = float(np.interp(position, s, res["bending_moments"]))

    F_beam = np.array([N, V, 0.0], dtype=float)
    M_beam = np.array([0.0, 0.0, M], dtype=float)

    R = _basis_matrix(axis_map, outward_sign=outward_sign)
    F_j = R @ F_beam
    M_j = R @ M_beam

    lc_name = getattr(getattr(solver, "last_load_case", None), "name", None)
    default_name = f"Beam cut s={position:g} {units.length}" + (f" ({lc_name})" if lc_name else "")

    return JointLoad(
        Fx=float(F_j[0]),
        Fy=float(F_j[1]),
        Fz=float(F_j[2]),
        Mx=float(M_j[0]),
        My=float(M_j[1]),
        Mz=float(M_j[2]),
        ref=ref,
        name=name or default_name,
        units=units,
    )


def check_beam_support(
    solver,
    node: int,
    pattern: BoltPattern,
    fastener: Union[Fastener, Sequence[Fastener]],
    plates: Sequence[Plate] = (),
    *,
    axis_map: str = "end_plate",
    outward_sign: int = 1,
    frame: str = "local",
    eccentricity: tuple[float, float] = (0.0, 0.0),
    ref: tuple[float, float, float] = (0.0, 0.0, 0.0),
    method: str = "elastic",
    heel_point: Optional[tuple[float, float]] = None,
    heel_angle_deg: float = 0.0,
    factors: DesignFactors = DesignFactors(),
    interaction_exponents: tuple[float, float] = (3.0, 2.0),
) -> JointResult:
    """Extract the support reaction at ``node`` from a solved ``BeamSolver`` and run :func:`analyze_joint`."""
    jload = load_from_beam_reaction(
        solver,
        node,
        axis_map=axis_map,
        outward_sign=outward_sign,
        frame=frame,
        eccentricity=eccentricity,
        ref=ref,
    )
    return analyze_joint(
        pattern,
        jload,
        fastener,
        plates=plates,
        method=method,
        heel_point=heel_point,
        heel_angle_deg=heel_angle_deg,
        factors=factors,
        interaction_exponents=interaction_exponents,
        units=jload.units,
    )


def check_beam_splice(
    solver,
    position: float,
    pattern: BoltPattern,
    fastener: Union[Fastener, Sequence[Fastener]],
    plates: Sequence[Plate] = (),
    *,
    axis_map: str = "end_plate",
    outward_sign: int = 1,
    side: str = "right",
    ref: tuple[float, float, float] = (0.0, 0.0, 0.0),
    method: str = "elastic",
    heel_point: Optional[tuple[float, float]] = None,
    heel_angle_deg: float = 0.0,
    factors: DesignFactors = DesignFactors(),
    interaction_exponents: tuple[float, float] = (3.0, 2.0),
) -> JointResult:
    """Extract exact internal forces at ``position`` from a solved ``BeamSolver`` and run :func:`analyze_joint`."""
    jload = load_from_beam_cut(
        solver,
        position,
        axis_map=axis_map,
        outward_sign=outward_sign,
        side=side,
        ref=ref,
    )
    return analyze_joint(
        pattern,
        jload,
        fastener,
        plates=plates,
        method=method,
        heel_point=heel_point,
        heel_angle_deg=heel_angle_deg,
        factors=factors,
        interaction_exponents=interaction_exponents,
        units=jload.units,
    )


@dataclass
class BoltJointCheck(DetailCheck):
    """
    Attachable bolted-joint check bound to either a beam support ``node`` or an
    internal splice ``position``.

    Once attached via ``solver.attach_check(BoltJointCheck(...))``, it evaluates
    automatically on every static and batch load case and embeds its tables and
    bolt-group diagram into generated Markdown reports.
    """

    pattern: BoltPattern
    fastener: Union[Fastener, Sequence[Fastener]]
    plates: Sequence[Plate] = field(default_factory=tuple)
    node: Optional[int] = None
    position: Optional[float] = None
    name: str = "Bolted Joint Check"
    axis_map: str = "end_plate"
    outward_sign: int = 1
    frame: str = "local"
    side: str = "right"
    eccentricity: tuple[float, float] = (0.0, 0.0)
    ref: tuple[float, float, float] = (0.0, 0.0, 0.0)
    method: str = "elastic"
    heel_point: Optional[tuple[float, float]] = None
    heel_angle_deg: float = 0.0
    factors: DesignFactors = DesignFactors()
    interaction_exponents: tuple[float, float] = (3.0, 2.0)
    category: str = field(default="bolt_group", init=False)

    def __post_init__(self):
        if (self.node is None) == (self.position is None):
            raise ValueError("Specify exactly one of 'node' (support reaction) or 'position' (internal splice cut).")

    def evaluate(self, solver) -> CheckResult:
        u = get_unit_system(getattr(solver, "units", "si_mm"))
        if self.node is not None:
            jres = check_beam_support(
                solver,
                self.node,
                self.pattern,
                self.fastener,
                plates=self.plates,
                axis_map=self.axis_map,
                outward_sign=self.outward_sign,
                frame=self.frame,
                eccentricity=self.eccentricity,
                ref=self.ref,
                method=self.method,
                heel_point=self.heel_point,
                heel_angle_deg=self.heel_angle_deg,
                factors=self.factors,
                interaction_exponents=self.interaction_exponents,
            )
            loc = f"Support Node {self.node} ({self.axis_map})"
        else:
            jres = check_beam_splice(
                solver,
                float(self.position),
                self.pattern,
                self.fastener,
                plates=self.plates,
                axis_map=self.axis_map,
                outward_sign=self.outward_sign,
                side=self.side,
                ref=self.ref,
                method=self.method,
                heel_point=self.heel_point,
                heel_angle_deg=self.heel_angle_deg,
                factors=self.factors,
                interaction_exponents=self.interaction_exponents,
            )
            loc = f"Splice Cut s = {self.position:g} {u.length} ({self.side})"

        return jres.to_check_result(name=self.name, location=loc)

"""
contracts.py
============
Shared structural data contracts connecting global FEA solvers (``isat.beam``)
to downstream detail and connection checks (``isat.checks.*``, such as
``bolt_group``, ``web_buckling``, and ``web_cutout``).

Conventions
-----------
* All quantities inside a contract instance are expressed in its attached
  :class:`~isat.core.units.UnitSystem` (default ``'si_mm'``: mm, N, MPa, N·mm).
* Safety Factor (``sf``) and Margin of Safety (``mos``) follow the aerospace /
  ``failure_criteria.py`` convention:
  ``mos = sf - 1.0``, ``passed = (mos >= 0.0)``, ``utilization = 1.0 / sf``.
"""

from __future__ import annotations

from abc import ABC, abstractmethod
from dataclasses import dataclass, field
from typing import Any, Callable, List, Optional, Sequence, Tuple, Union

import numpy as np
import pandas as pd

from .cross_sections import CrossSection, SectionProperties
from .units import SI_MM, UnitSystem, get_unit_system


@dataclass(frozen=True)
class PlanarLoad:
    """
    2D planar force/moment resultant ``(Fx, Fy, Mz)`` at a 2D reference point.

    Used to pass support reactions or internal section cuts cleanly between
    planar beam models and local connection/detail checks without losing unit
    or reference-point context.
    """

    Fx: float = 0.0
    Fy: float = 0.0
    Mz: float = 0.0
    ref: Tuple[float, float] = (0.0, 0.0)
    units: UnitSystem = SI_MM
    frame: str = "global"
    name: str = "PlanarLoad"

    def __post_init__(self):
        object.__setattr__(self, "Fx", float(self.Fx))
        object.__setattr__(self, "Fy", float(self.Fy))
        object.__setattr__(self, "Mz", float(self.Mz))
        object.__setattr__(self, "ref", (float(self.ref[0]), float(self.ref[1])))
        object.__setattr__(self, "units", get_unit_system(self.units))

    def moment_about(self, point: Sequence[float]) -> float:
        """Out-of-plane moment ``Mz`` transferred to ``point = (x, y)``."""
        rx = self.ref[0] - float(point[0])
        ry = self.ref[1] - float(point[1])
        # (r x F)_z = rx * Fy - ry * Fx
        return self.Mz + (rx * self.Fy - ry * self.Fx)

    def at_point(self, point: Sequence[float]) -> "PlanarLoad":
        """Statically equivalent planar load shifted to ``point = (x, y)``."""
        px, py = float(point[0]), float(point[1])
        return PlanarLoad(
            Fx=self.Fx,
            Fy=self.Fy,
            Mz=self.moment_about((px, py)),
            ref=(px, py),
            units=self.units,
            frame=self.frame,
            name=self.name,
        )

    def rotated(self, angle_rad: float, frame: str = "rotated") -> "PlanarLoad":
        """
        Express the force vector in a coordinate system rotated CCW by
        ``angle_rad`` relative to the current frame (``Mz`` is invariant).
        """
        c = float(np.cos(angle_rad))
        s = float(np.sin(angle_rad))
        fx_new = c * self.Fx + s * self.Fy
        fy_new = -s * self.Fx + c * self.Fy
        return PlanarLoad(
            Fx=fx_new,
            Fy=fy_new,
            Mz=self.Mz,
            ref=self.ref,
            units=self.units,
            frame=frame,
            name=self.name,
        )

    def scaled(self, factor: float) -> "PlanarLoad":
        f = float(factor)
        return PlanarLoad(
            Fx=self.Fx * f,
            Fy=self.Fy * f,
            Mz=self.Mz * f,
            ref=self.ref,
            units=self.units,
            frame=self.frame,
            name=self.name,
        )

    def to_units(self, target_units: Union[str, UnitSystem]) -> "PlanarLoad":
        """Convert forces, moment, and reference coordinates to ``target_units``."""
        dst = get_unit_system(target_units)
        if dst == self.units:
            return self
        k_L = dst.length_from_mm / self.units.length_from_mm
        k_F = dst.force_from_N / self.units.force_from_N
        k_M = k_F * k_L
        return PlanarLoad(
            Fx=self.Fx * k_F,
            Fy=self.Fy * k_F,
            Mz=self.Mz * k_M,
            ref=(self.ref[0] * k_L, self.ref[1] * k_L),
            units=dst,
            frame=self.frame,
            name=self.name,
        )

    def __add__(self, other: "PlanarLoad") -> "PlanarLoad":
        other_u = other.to_units(self.units).at_point(self.ref)
        return PlanarLoad(
            Fx=self.Fx + other_u.Fx,
            Fy=self.Fy + other_u.Fy,
            Mz=self.Mz + other_u.Mz,
            ref=self.ref,
            units=self.units,
            frame=self.frame,
            name=f"{self.name} + {other.name}",
        )


@dataclass(frozen=True)
class SectionState:
    """
    Exact internal demand, geometry, and material snapshot at a beam station.

    Designed as the primary input contract for spanwise detail modules such as
    bolted splices, web shear/crippling buckling, and web cutout checks.

    Sign convention (matches ``isat.beam``):
    * ``N > 0``: axial tension
    * ``V > 0``: upward transverse shear on the negative-x face
    * ``M > 0``: sagging bending moment (bottom fiber in tension)
    """

    s: float
    x: float
    y: float
    element_id: int
    xi: float
    angle_rad: float
    N: float
    V: float
    M: float
    material: Any
    section: SectionProperties
    units: UnitSystem = SI_MM

    @property
    def parent_section(self) -> Optional[CrossSection]:
        """Underlying geometric ``CrossSection`` (e.g. ``IBeamSection``) if available."""
        return getattr(self.section, "parent_section", None)

    def to_planar_load(self, name: Optional[str] = None) -> PlanarLoad:
        """Convert internal ``(N, V, M)`` in local beam coordinates to ``PlanarLoad``."""
        return PlanarLoad(
            Fx=self.N,
            Fy=self.V,
            Mz=self.M,
            ref=(self.x, self.y),
            units=self.units,
            frame="local",
            name=name or f"Section cut s={self.s:g} {self.units.length}",
        )


@dataclass
class CheckResult:
    """
    Standardized result object returned by any ISAT detail/connection check.

    Attributes
    ----------
    name : str
        User-facing identifier (e.g. ``"Root Support Joint"``).
    category : str
        Module category (e.g. ``"bolt_group"``, ``"web_buckling"``, ``"web_cutout"``).
    governing_mode : str
        Description of the critical check and location (e.g. ``"Fastener shear @ Bolt 2"``).
    mos : float
        Minimum Margin of Safety (``mos = sf - 1.0``; ``mos >= 0`` passes).
    sf : float
        Minimum Safety Factor (``sf = mos + 1.0``).
    passed : bool
        ``True`` when ``mos >= 0.0``.
    utilization : float
        Inverse of ``sf`` (``0.0`` when unloaded / ``sf == inf``).
    location : str, optional
        Structural reference location (e.g. ``"Node 0"`` or ``"s = 500 mm"``).
    units : UnitSystem
        Active unit system for tables and plots.
    summary_table : pd.DataFrame, optional
        Per-failure-mode summary table.
    detail_table : pd.DataFrame, optional
        Per-entity (e.g. per-bolt or per-tee) detail table.
    messages : list of str
        Engineering warnings or notes surfaced during the check.
    raw_result : Any
        Underlying domain-specific result object (e.g. ``JointResult``).
    plot_fn : callable, optional
        Optional ``(output_path: str, dpi: int) -> None`` hook used by
        report generators to save a diagnostic figure.
    """

    name: str
    category: str
    governing_mode: str
    mos: float
    sf: Optional[float] = None
    passed: Optional[bool] = None
    utilization: Optional[float] = None
    location: str = ""
    units: UnitSystem = SI_MM
    summary_table: Optional[pd.DataFrame] = None
    detail_table: Optional[pd.DataFrame] = None
    messages: List[str] = field(default_factory=list)
    raw_result: Any = None
    plot_fn: Optional[Callable[[str, int], Any]] = field(default=None, repr=False)

    def __post_init__(self):
        self.units = get_unit_system(self.units)
        self.mos = float(self.mos)
        if self.sf is None:
            self.sf = float(self.mos + 1.0) if np.isfinite(self.mos) else float("inf")
        else:
            self.sf = float(self.sf)
        if self.passed is None:
            self.passed = bool(self.mos >= 0.0)
        if self.utilization is None:
            if np.isinf(self.sf):
                self.utilization = 0.0
            elif self.sf <= 0.0:
                self.utilization = float("inf")
            else:
                self.utilization = float(1.0 / self.sf)

    def to_markdown(self, image_rel_path: Optional[str] = None) -> str:
        """Render a clean Markdown block suitable for embedding in analysis reports."""
        status = "PASS" if self.passed else "FAIL"
        mos_str = f"{self.mos:+.3f}" if np.isfinite(self.mos) else "+inf"
        sf_str = f"{self.sf:.3f}" if np.isfinite(self.sf) else "inf"
        util_str = f"{self.utilization * 100:.1f}%" if np.isfinite(self.utilization) else "inf"
        loc_line = f"- **Location:** {self.location}\n" if self.location else ""

        lines = [
            f"### {self.name} (`{self.category}`)",
            "",
            f"- **Status:** **{status}** (MoS = {mos_str}, SF = {sf_str}, Utilization = {util_str})",
            f"- **Governing Mode:** {self.governing_mode}",
        ]
        if loc_line:
            lines.append(loc_line.rstrip())

        if image_rel_path:
            lines.extend(["", f"![{self.name}]({image_rel_path})"])

        if self.summary_table is not None and not self.summary_table.empty:
            lines.extend(["", "**Failure Mode Summary:**", "", self.summary_table.to_markdown(index=False)])

        if self.detail_table is not None and not self.detail_table.empty:
            lines.extend(["", "**Component Breakdown:**", "", self.detail_table.to_markdown(index=True)])

        if self.messages:
            lines.extend(["", "**Notes:**"] + [f"- {m}" for m in self.messages])

        return "\n".join(lines) + "\n"


class DetailCheck(ABC):
    """
    Abstract base class for downstream structural checks attached to ``BeamSolver``.

    Subclasses (e.g. ``BoltJointCheck``, and future ``WebBucklingCheck`` /
    ``WebCutoutCheck``) implement :meth:`evaluate` against a solved ``BeamSolver``
    and return a standardized :class:`CheckResult`.
    """

    name: str = "Detail Check"
    category: str = "detail_check"

    @abstractmethod
    def evaluate(self, solver: Any) -> CheckResult:
        """Evaluate this check against the current static solution on ``solver``."""
        raise NotImplementedError

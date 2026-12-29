"""
fasteners.py
============
Fastener and joined-plate definitions with ultimate / yield allowables.

Canonical material strengths in :data:`FASTENER_MATERIALS` are stored in MPa
and automatically converted when ``units`` is passed to
:meth:`Fastener.from_material` or :func:`get_fastener_material`.

.. warning::
   The material values in :data:`FASTENER_MATERIALS` and the estimates in
   :meth:`Plate.from_strengths` are typical published figures intended for
   preliminary sizing. For certification-level work, take fastener allowables
   from the fastener specification / MMPDS Ch. 8 and bearing allowables from
   MMPDS for the exact alloy, temper, product form, thickness and basis.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass, field
from typing import Optional, Union

import numpy as np

from ...core.units import UnitSystem, get_unit_system

KSI = 6.894757  # MPa per ksi

#: Typical fastener material ultimate strengths (canonical MPa). Fsu is the
#: ultimate shear strength of the shank.
FASTENER_MATERIALS: dict[str, dict] = {
    "alloy_steel_125ksi": {"F_tu": 125 * KSI, "F_su": 75 * KSI, "note": "Heat-treated alloy steel, 125 ksi (e.g. AN bolts)"},
    "alloy_steel_160ksi": {"F_tu": 160 * KSI, "F_su": 95 * KSI, "note": "Heat-treated alloy steel, 160 ksi (e.g. NAS high-strength bolts)"},
    "alloy_steel_180ksi": {"F_tu": 180 * KSI, "F_su": 108 * KSI, "note": "Heat-treated alloy steel, 180 ksi"},
    "a286_160ksi":        {"F_tu": 160 * KSI, "F_su": 95 * KSI, "note": "A-286 CRES, 160 ksi"},
    "ti_6al_4v":          {"F_tu": 160 * KSI, "F_su": 95 * KSI, "note": "Ti-6Al-4V fastener, 160 ksi tension / 95 ksi shear"},
    "inconel_718":        {"F_tu": 220 * KSI, "F_su": 125 * KSI, "note": "Inconel 718 fastener, 220 ksi"},
    "iso_8.8":            {"F_tu": 800.0, "F_su": 0.6 * 800.0, "note": "ISO 898-1 class 8.8 (d <= 16 mm); Fsu ~ 0.6 Ftu (approx.)"},
    "iso_10.9":           {"F_tu": 1040.0, "F_su": 0.6 * 1040.0, "note": "ISO 898-1 class 10.9; Fsu ~ 0.6 Ftu (approx.)"},
    "iso_12.9":           {"F_tu": 1220.0, "F_su": 0.6 * 1220.0, "note": "ISO 898-1 class 12.9; Fsu ~ 0.6 Ftu (approx.)"},
    "astm_a325":          {"F_tu": 120 * KSI, "F_su": 68 * KSI, "note": "ASTM F3125 Grade A325 structural bolt (120 ksi)"},
    "astm_a490":          {"F_tu": 150 * KSI, "F_su": 84 * KSI, "note": "ASTM F3125 Grade A490 structural bolt (150 ksi)"},
}


def get_fastener_material(name: str, units: Union[str, UnitSystem] = "si_mm") -> dict:
    """Return ``{'F_tu', 'F_su', 'note'}`` scaled to the requested ``units`` stress unit."""
    key = name.strip().lower()
    if key not in FASTENER_MATERIALS:
        raise ValueError(f"Unknown fastener material '{name}'. Options: {sorted(FASTENER_MATERIALS)}")
    u = get_unit_system(units)
    m = FASTENER_MATERIALS[key]
    return {
        "F_tu": m["F_tu"] * u.stress_from_MPa,
        "F_su": m["F_su"] * u.stress_from_MPa,
        "note": m["note"],
    }


@dataclass
class Fastener:
    """
    A fastener and its ultimate allowables.

    Provide strengths (``F_su``, ``F_tu``) and thread data, or explicit
    allowables (``P_su``, ``P_tu``), which take precedence.

    Parameters
    ----------
    d : float
        Nominal (shank) diameter, also used for bearing.
    F_su, F_tu : float, optional
        Ultimate shear / tensile strength of the fastener material.
    pitch : float, optional
        Thread pitch (length per thread, e.g. mm), used to derive minor-diameter
        area (ISO 724) and tensile stress area (ISO 898-1: d - 0.938194 p).
    tpi : float, optional
        Threads per unit length (e.g. threads per inch for UN/UNJ threads when
        working in ``'imperial_in_lbf'`` / ``'imperial_in_kip'``; uses ASME B1.1
        ``d - 0.9743 / tpi`` for tensile stress area).
    minor_diameter, tensile_area : float, optional
        Explicit thread data, overriding ``pitch`` / ``tpi``.
    n_shear_planes : int
        Number of shear planes the fastener crosses.
    threads_in_shear_plane : bool
        If True the minor-diameter area is used for shear.
    P_su : float, optional
        Ultimate shear allowable **per shear plane** (single-shear value).
    P_tu : float, optional
        Ultimate tensile allowable.
    """

    d: float
    F_su: Optional[float] = None
    F_tu: Optional[float] = None
    pitch: Optional[float] = None
    tpi: Optional[float] = None
    minor_diameter: Optional[float] = None
    tensile_area: Optional[float] = None
    n_shear_planes: int = 1
    threads_in_shear_plane: bool = False
    P_su: Optional[float] = None
    P_tu: Optional[float] = None
    name: str = "Fastener"
    _unit_system: Optional[str] = field(default=None, repr=False, compare=False)

    def __post_init__(self):
        if self.d <= 0:
            raise ValueError("Fastener diameter must be positive.")
        if self.n_shear_planes < 1:
            raise ValueError("n_shear_planes must be >= 1.")
        for k in ("F_su", "F_tu", "pitch", "tpi", "minor_diameter", "tensile_area", "P_su", "P_tu"):
            v = getattr(self, k)
            if v is not None and v <= 0:
                raise ValueError(f"{k} must be positive if given.")

    @classmethod
    def from_material(
        cls,
        d: float,
        material: str,
        *,
        units: Union[str, UnitSystem] = "si_mm",
        **kwargs,
    ) -> "Fastener":
        """Create from a :data:`FASTENER_MATERIALS` key in the requested ``units``."""
        u = get_unit_system(units)
        m = get_fastener_material(material, units=u)
        kwargs.setdefault("name", f"{d:g} {u.length} {material.lower()}")
        return cls(d=d, F_su=m["F_su"], F_tu=m["F_tu"], _unit_system=u.name, **kwargs)

    def to_units(
        self,
        target_units: Union[str, UnitSystem],
        source_units: Union[str, UnitSystem, None] = None,
    ) -> "Fastener":
        """Convert fastener geometry and allowables to ``target_units``."""
        src = get_unit_system(source_units or self._unit_system or "si_mm")
        dst = get_unit_system(target_units)
        if src == dst:
            return self
        k_L = dst.length_from_mm / src.length_from_mm
        k_F = dst.force_from_N / src.force_from_N
        k_S = dst.stress_from_MPa / src.stress_from_MPa
        return Fastener(
            d=self.d * k_L,
            F_su=None if self.F_su is None else self.F_su * k_S,
            F_tu=None if self.F_tu is None else self.F_tu * k_S,
            pitch=None if self.pitch is None else self.pitch * k_L,
            tpi=None if self.tpi is None else self.tpi / k_L,
            minor_diameter=None if self.minor_diameter is None else self.minor_diameter * k_L,
            tensile_area=None if self.tensile_area is None else self.tensile_area * (k_L ** 2),
            n_shear_planes=self.n_shear_planes,
            threads_in_shear_plane=self.threads_in_shear_plane,
            P_su=None if self.P_su is None else self.P_su * k_F,
            P_tu=None if self.P_tu is None else self.P_tu * k_F,
            name=self.name,
            _unit_system=dst.name,
        )

    # -------------------------------------------------------------- areas
    @property
    def nominal_area(self) -> float:
        return float(np.pi / 4.0 * self.d ** 2)

    @property
    def minor_area(self) -> Optional[float]:
        if self.minor_diameter is not None:
            return float(np.pi / 4.0 * self.minor_diameter ** 2)
        if self.pitch is not None:
            return float(np.pi / 4.0 * (self.d - 1.226869 * self.pitch) ** 2)  # ISO 724 d3
        if self.tpi is not None:
            return float(np.pi / 4.0 * (self.d - 1.299038 / self.tpi) ** 2)  # ASME B1.1 minor area
        return None

    @property
    def stress_area(self) -> Optional[float]:
        if self.tensile_area is not None:
            return float(self.tensile_area)
        if self.pitch is not None:
            return float(np.pi / 4.0 * (self.d - 0.938194 * self.pitch) ** 2)  # ISO 898-1
        if self.tpi is not None:
            return float(np.pi / 4.0 * (self.d - 0.9743 / self.tpi) ** 2)  # ASME B1.1 UN
        return None

    @property
    def shear_area(self) -> float:
        """Area per shear plane."""
        if self.threads_in_shear_plane:
            a = self.minor_area
            if a is None:
                raise ValueError(f"{self.name}: threads in shear plane requires pitch, tpi, or minor_diameter.")
            return a
        return self.nominal_area

    # --------------------------------------------------------- allowables
    @property
    def shear_allowable(self) -> float:
        """Ultimate shear allowable of the fastener (all shear planes)."""
        if self.P_su is not None:
            return float(self.P_su * self.n_shear_planes)
        if self.F_su is None:
            raise ValueError(f"{self.name}: provide F_su or P_su.")
        return float(self.F_su * self.shear_area * self.n_shear_planes)

    @property
    def tension_allowable(self) -> float:
        """Ultimate tension allowable."""
        if self.P_tu is not None:
            return float(self.P_tu)
        if self.F_tu is None or self.stress_area is None:
            raise ValueError(f"{self.name}: provide P_tu, or F_tu with pitch/tpi/tensile_area.")
        return float(self.F_tu * self.stress_area)

    @property
    def stiffness_weight(self) -> float:
        """Relative stiffness used for load sharing (shank area)."""
        return self.nominal_area


@dataclass
class Plate:
    """
    A joined part (sheet, flange, fitting lug) checked for bearing and shear-out.

    Bearing allowables follow the MMPDS convention: values at edge-distance
    ratios ``e/D = 1.5`` and ``2.0``, interpolated linearly in between.
    """

    t: float
    F_bru_15: float
    F_bru_20: float
    F_bry_15: Optional[float] = None
    F_bry_20: Optional[float] = None
    F_su: Optional[float] = None
    edge_distance: Optional[float] = None
    load_fraction: float = 1.0
    name: str = "Plate"
    _unit_system: Optional[str] = field(default=None, repr=False, compare=False)

    def __post_init__(self):
        if self.t <= 0:
            raise ValueError("Plate thickness must be positive.")
        if not (0 < self.load_fraction <= 1.0):
            raise ValueError("load_fraction must be in (0, 1].")
        if self.F_bru_20 < self.F_bru_15:
            warnings.warn(f"{self.name}: F_bru at e/D=2.0 is lower than at e/D=1.5.", stacklevel=2)
        if self.edge_distance is not None and self.edge_distance <= 0:
            raise ValueError("edge_distance must be positive if given.")

    @classmethod
    def from_strengths(
        cls,
        t: float,
        F_tu: float,
        F_ty: Optional[float] = None,
        name: str = "Plate",
        **kwargs,
    ) -> "Plate":
        """
        Rough estimate of bearing allowables from Ftu/Fty for preliminary work:
        ``F_bru ~ 1.5/1.9 Ftu``, ``F_bry ~ 1.4/1.65 Fty`` at ``e/D = 1.5/2.0``,
        and ``F_su ~ 0.6 Ftu``. Replace with MMPDS values for final analysis.
        """
        warnings.warn(
            f"{name}: bearing allowables estimated from Ftu/Fty; use MMPDS values for final analysis.",
            stacklevel=2,
        )
        kwargs.setdefault("F_su", 0.6 * F_tu)
        return cls(
            t=t,
            F_bru_15=1.5 * F_tu,
            F_bru_20=1.9 * F_tu,
            F_bry_15=None if F_ty is None else 1.4 * F_ty,
            F_bry_20=None if F_ty is None else 1.65 * F_ty,
            name=name,
            **kwargs,
        )

    @classmethod
    def from_material(cls, material, t: float, **kwargs) -> "Plate":
        """Estimate bearing/shear-out allowables from an :class:`~isat.core.materials.Material`."""
        if getattr(material, "ultimate_strength", None) is None:
            raise ValueError(f"Material '{getattr(material, 'name', material)}' has no ultimate_strength.")
        kwargs.setdefault("name", getattr(material, "name", "Plate"))
        kwargs.setdefault("_unit_system", getattr(material, "_unit_system", None))
        return cls.from_strengths(
            t,
            material.ultimate_strength,
            getattr(material, "yield_strength", None),
            **kwargs,
        )

    # Backward-compatible alias for bolt_analysis callers
    from_beam_fea_material = from_material

    def to_units(
        self,
        target_units: Union[str, UnitSystem],
        source_units: Union[str, UnitSystem, None] = None,
    ) -> "Plate":
        """Convert plate thickness, edge distance, and strength allowables to ``target_units``."""
        src = get_unit_system(source_units or self._unit_system or "si_mm")
        dst = get_unit_system(target_units)
        if src == dst:
            return self
        k_L = dst.length_from_mm / src.length_from_mm
        k_S = dst.stress_from_MPa / src.stress_from_MPa
        return Plate(
            t=self.t * k_L,
            F_bru_15=self.F_bru_15 * k_S,
            F_bru_20=self.F_bru_20 * k_S,
            F_bry_15=None if self.F_bry_15 is None else self.F_bry_15 * k_S,
            F_bry_20=None if self.F_bry_20 is None else self.F_bry_20 * k_S,
            F_su=None if self.F_su is None else self.F_su * k_S,
            edge_distance=None if self.edge_distance is None else self.edge_distance * k_L,
            load_fraction=self.load_fraction,
            name=self.name,
            _unit_system=dst.name,
        )

    # ----------------------------------------------------------------- helpers
    @staticmethod
    def _interp(e_over_D: Optional[float], v15: float, v20: float) -> tuple[float, Optional[str]]:
        if e_over_D is None:
            return v15, None
        if e_over_D >= 2.0:
            return v20, None
        if e_over_D >= 1.5:
            return v15 + (v20 - v15) * (e_over_D - 1.5) / 0.5, None
        return v15 * e_over_D / 1.5, (
            f"e/D = {e_over_D:.2f} < 1.5 is outside MMPDS bearing data; "
            "allowable reduced in proportion to e/D (verify by test or other data)."
        )

    def bearing_ultimate(self, d: float) -> tuple[float, Optional[str]]:
        """Ultimate bearing allowable stress for fastener diameter ``d``."""
        eD = None if self.edge_distance is None else self.edge_distance / d
        return self._interp(eD, self.F_bru_15, self.F_bru_20)

    def bearing_yield(self, d: float) -> tuple[Optional[float], Optional[str]]:
        if self.F_bry_15 is None or self.F_bry_20 is None:
            return None, None
        eD = None if self.edge_distance is None else self.edge_distance / d
        return self._interp(eD, self.F_bry_15, self.F_bry_20)

    def shear_out_allowable(self, d: float) -> Optional[float]:
        """Ultimate shear-out load, two shear planes: 2 t (e - d/2) F_su."""
        if self.F_su is None or self.edge_distance is None:
            return None
        return 2.0 * self.t * max(self.edge_distance - 0.5 * d, 0.0) * self.F_su

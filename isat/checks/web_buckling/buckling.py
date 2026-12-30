"""
buckling.py
===========
Aerospace and structural flat-web stability checks based on **E. F. Bruhn**
(*Analysis and Design of Flight Vehicle Structures*, Chapter C5: Buckling
Strength of Flat Sheet in Compression, Shear, Bending and Under Combined Stress
Systems; Gerard & Becker, NACA TN 3781), combined with inelastic plasticity
reduction, material shear/von Mises strength limits, optional stiffened-panel
post-buckling tension-field capacity, and concentrated-load web local yielding
& crippling (AISC 360 J10.2 / J10.3 dimensionless form).

Design invariants
-----------------
* Zero imports from ``isat.beam`` or sibling ``isat.checks.*`` modules.
* Dimensionless ratios across all 5 ISAT :class:`~isat.core.units.UnitSystem`
  presets (``si_mm``, ``si_m``, ``imperial_in_lbf``, ``imperial_in_kip``,
  ``imperial_ft_lbf``).
* Safety factor (``sf``) and Margin of Safety (``mos = sf - 1.0``) match
  :class:`~isat.core.contracts.CheckResult`.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import List, Optional, Sequence, Tuple, Union

import numpy as np
import pandas as pd

from ...core.contracts import CheckResult
from ...core.cross_sections import (
    BoxSection,
    CChannelSection,
    IBeamSection,
    LSection,
    TBeamSection,
)
from ...core.materials import Material
from ...core.units import SI_MM, UnitSystem, get_unit_system

_VALID_RESTRAINTS = ("simply_supported", "clamped_flanges", "clamped")
_VALID_PLASTICITY = ("johnson", "elastic_cutoff", "aisc", "none")
_VALID_INTERACTIONS = ("bruhn_c5", "polynomial", "conservative_linear_normal")
_VALID_BUCKLING_BASIS = ("ultimate", "limit")
_SUPPORTED_SECTION_NAMES = (
    "IBeamSection",
    "CChannelSection",
    "BoxSection",
    "TBeamSection",
    "LSection",
)


@dataclass(frozen=True)
class WebDesignFactors:
    """
    Explicit limit/ultimate load factors for web stability and strength checks.

    Defaults match FAR 25.303 primary structure practice (``ultimate=1.5``,
    ``yield_factor=1.0``, ``fitting=1.0`` — no bolted-fitting penalty on
    continuous web panels).

    Attributes
    ----------
    ultimate : float
        Ultimate factor of safety applied to limit loads (default ``1.5``).
    fitting : float
        Optional fitting/uncertainty factor (default ``1.0``).
    yield_factor : float
        Factor applied to limit loads for yield checks (default ``1.0``).
    loads_are_ultimate : bool
        Set ``True`` if input forces/stresses are already factored ultimate.
    buckling_basis : {'ultimate', 'limit'}
        ``'ultimate'`` (default — shear-resistant machined spars/primary webs):
        no initial buckling below ultimate load.
        ``'limit'`` (semi-monocoque / post-buckling webs): no initial buckling
        below limit load; collapse/crippling remain checked at ultimate load.
    """

    ultimate: float = 1.5
    fitting: float = 1.0
    yield_factor: float = 1.0
    loads_are_ultimate: bool = False
    buckling_basis: str = "ultimate"

    def __post_init__(self):
        for attr in ("ultimate", "fitting", "yield_factor"):
            if float(getattr(self, attr)) < 1.0:
                raise ValueError(f"WebDesignFactors.{attr} must be >= 1.0.")
        basis = str(self.buckling_basis).strip().lower()
        if basis not in _VALID_BUCKLING_BASIS:
            raise ValueError(
                f"Invalid buckling_basis '{self.buckling_basis}'. "
                f"Expected one of {_VALID_BUCKLING_BASIS}."
            )
        object.__setattr__(self, "buckling_basis", basis)

    @property
    def k_ult(self) -> float:
        base = 1.0 if self.loads_are_ultimate else self.ultimate
        return float(base * self.fitting)

    @property
    def k_yield(self) -> float:
        base = (1.0 / self.ultimate) if self.loads_are_ultimate else 1.0
        return float(base * self.yield_factor * self.fitting)

    @property
    def k_buckling(self) -> float:
        return self.k_ult if self.buckling_basis == "ultimate" else self.k_yield


def _coerce_factors(factors) -> WebDesignFactors:
    if factors is None:
        return WebDesignFactors()
    if isinstance(factors, WebDesignFactors):
        return factors
    if all(hasattr(factors, a) for a in ("ultimate", "fitting", "yield_factor", "loads_are_ultimate")):
        basis = getattr(factors, "buckling_basis", "ultimate")
        return WebDesignFactors(
            ultimate=float(factors.ultimate),
            fitting=float(factors.fitting),
            yield_factor=float(factors.yield_factor),
            loads_are_ultimate=bool(factors.loads_are_ultimate),
            buckling_basis=str(basis),
        )
    raise TypeError(f"Expected WebDesignFactors (or compatible object), got {type(factors).__name__}.")


@dataclass(frozen=True)
class WebPanel:
    """
    Standalone flat rectangular web panel geometry for Bruhn Ch. C5 checks.

    Parameters
    ----------
    height : float
        Clear web height ``h_w`` between flanges/supports.
    thickness : float
        Single-web sheet thickness ``t_w``.
    length : float, optional
        Panel length ``a`` between transverse stiffeners. ``None`` treats the
        panel as unstiffened (infinitely long, ``a/h_w -> inf``).
    n_webs : int
        Number of identical parallel webs (e.g., ``1`` for I/C, ``2`` for box).
    has_free_edge : bool
        ``True`` for unstiffened projecting stems (T-beam web, angle leg).
    name : str
        Descriptive identifier.
    """

    height: float
    thickness: float
    length: Optional[float] = None
    n_webs: int = 1
    has_free_edge: bool = False
    name: str = "Web Panel"

    def __post_init__(self):
        if self.height <= 0.0:
            raise ValueError(f"WebPanel.height must be positive, got {self.height}.")
        if self.thickness <= 0.0:
            raise ValueError(f"WebPanel.thickness must be positive, got {self.thickness}.")
        if self.length is not None and self.length <= 0.0:
            raise ValueError(f"WebPanel.length must be positive when provided, got {self.length}.")
        if int(self.n_webs) < 1:
            raise ValueError(f"WebPanel.n_webs must be >= 1, got {self.n_webs}.")
        object.__setattr__(self, "height", float(self.height))
        object.__setattr__(self, "thickness", float(self.thickness))
        object.__setattr__(self, "length", None if self.length is None else float(self.length))
        object.__setattr__(self, "n_webs", int(self.n_webs))

    @property
    def aspect_ratio(self) -> Optional[float]:
        return None if self.length is None else self.length / self.height

    @property
    def slenderness(self) -> float:
        return self.height / self.thickness


@dataclass(frozen=True)
class WebGeometry:
    """Thin-walled web geometry extracted from an ISAT :class:`CrossSection`."""

    section_name: str
    total_height: float
    clear_height: float
    web_thickness: float
    n_webs: int
    flange_thickness_top: float
    flange_thickness_bot: float
    flange_width: float
    has_free_edge: bool
    free_edge_location: Optional[str]
    y_web_top: float
    y_web_bot: float
    A: float
    Iy: float
    Q_na: float
    Q_toe_top: float
    Q_toe_bot: float

    def to_panel(self, length: Optional[float] = None, name: Optional[str] = None) -> WebPanel:
        return WebPanel(
            height=self.clear_height,
            thickness=self.web_thickness,
            length=length,
            n_webs=self.n_webs,
            has_free_edge=self.has_free_edge,
            name=name or self.section_name,
        )


@dataclass(frozen=True)
class BearingLoad:
    """
    Concentrated transverse load (applied load or support reaction) entering
    a thin-walled web through a flange over bearing length ``bearing_length``.
    """

    P: float
    bearing_length: float
    location: str = "interior"
    name: str = "Concentrated Bearing"

    def __post_init__(self):
        if self.bearing_length <= 0.0:
            raise ValueError(f"BearingLoad.bearing_length must be positive, got {self.bearing_length}.")
        loc = str(self.location).strip().lower()
        if loc not in ("interior", "end"):
            raise ValueError(f"BearingLoad.location must be 'interior' or 'end', got '{self.location}'.")
        object.__setattr__(self, "P", float(self.P))
        object.__setattr__(self, "bearing_length", float(self.bearing_length))
        object.__setattr__(self, "location", loc)


def extract_web_geometry(section) -> WebGeometry:
    """
    Extract thin-walled web dimensions and shear-flow moments from a supported
    :class:`~isat.core.cross_sections.CrossSection` or its ``SectionProperties``.
    """
    sec = getattr(section, "parent_section", None) or section

    if isinstance(sec, IBeamSection):
        props = sec.properties()
        d = float(sec.total_height)
        bf = float(sec.flange_width)
        tw = float(sec.web_thickness)
        tf = float(sec.flange_thickness)
        hw = d - 2.0 * tf
        q_toe = bf * tf * 0.5 * (d - tf)
        q_na = q_toe + tw * (0.5 * hw) ** 2 * 0.5
        return WebGeometry(
            section_name=sec.name,
            total_height=d,
            clear_height=hw,
            web_thickness=tw,
            n_webs=1,
            flange_thickness_top=tf,
            flange_thickness_bot=tf,
            flange_width=bf,
            has_free_edge=False,
            free_edge_location=None,
            y_web_top=0.5 * hw,
            y_web_bot=-0.5 * hw,
            A=float(props.A),
            Iy=float(props.Iy),
            Q_na=float(q_na),
            Q_toe_top=float(q_toe),
            Q_toe_bot=float(q_toe),
        )

    if isinstance(sec, CChannelSection):
        props = sec.properties()
        d = float(sec.height)
        bf = float(sec.flange_width)
        tw = float(sec.web_thickness)
        tf = float(sec.flange_thickness)
        hw = d - 2.0 * tf
        q_toe = bf * tf * 0.5 * (d - tf)
        q_na = q_toe + tw * (0.5 * hw) ** 2 * 0.5
        return WebGeometry(
            section_name=sec.name,
            total_height=d,
            clear_height=hw,
            web_thickness=tw,
            n_webs=1,
            flange_thickness_top=tf,
            flange_thickness_bot=tf,
            flange_width=bf,
            has_free_edge=False,
            free_edge_location=None,
            y_web_top=0.5 * hw,
            y_web_bot=-0.5 * hw,
            A=float(props.A),
            Iy=float(props.Iy),
            Q_na=float(q_na),
            Q_toe_top=float(q_toe),
            Q_toe_bot=float(q_toe),
        )

    if isinstance(sec, BoxSection):
        props = sec.properties()
        d = float(sec.height)
        bf = float(sec.width)
        t = float(sec.thickness)
        hw = d - 2.0 * t
        q_toe = bf * t * 0.5 * (d - t)
        q_na = q_toe + (2.0 * t) * (0.5 * hw) ** 2 * 0.5
        return WebGeometry(
            section_name=sec.name,
            total_height=d,
            clear_height=hw,
            web_thickness=t,
            n_webs=2,
            flange_thickness_top=t,
            flange_thickness_bot=t,
            flange_width=bf,
            has_free_edge=False,
            free_edge_location=None,
            y_web_top=0.5 * hw,
            y_web_bot=-0.5 * hw,
            A=float(props.A),
            Iy=float(props.Iy),
            Q_na=float(q_na),
            Q_toe_top=float(q_toe),
            Q_toe_bot=float(q_toe),
        )

    if isinstance(sec, TBeamSection):
        props = sec.properties()
        d = float(sec.total_height)
        bf = float(sec.flange_width)
        tf = float(sec.flange_thickness)
        hw = float(sec.web_height)
        tw = float(sec.web_thickness)
        y_web_top = float(props.y_top) - tf
        y_web_bot = float(props.y_bottom)
        q_toe_top = bf * tf * (float(props.y_top) - 0.5 * tf)
        if y_web_top >= 0.0:
            q_na = 0.5 * tw * (0.0 - y_web_bot) ** 2
        else:
            q_na = tw * hw * abs(0.5 * (y_web_top + y_web_bot))
        return WebGeometry(
            section_name=sec.name,
            total_height=d,
            clear_height=hw,
            web_thickness=tw,
            n_webs=1,
            flange_thickness_top=tf,
            flange_thickness_bot=0.0,
            flange_width=bf,
            has_free_edge=True,
            free_edge_location="bottom",
            y_web_top=y_web_top,
            y_web_bot=y_web_bot,
            A=float(props.A),
            Iy=float(props.Iy),
            Q_na=float(abs(q_na)),
            Q_toe_top=float(abs(q_toe_top)),
            Q_toe_bot=0.0,
        )

    if isinstance(sec, LSection):
        props = sec.properties()
        d = float(sec.leg_length_vertical)
        bf = float(sec.leg_length_horizontal)
        t = float(sec.thickness)
        hw = d - t
        y_web_top = float(props.y_top)
        y_web_bot = float(props.y_bottom) + t
        q_toe_bot = bf * t * abs(float(props.y_bottom) + 0.5 * t)
        if y_web_bot <= 0.0:
            q_na = 0.5 * t * (y_web_top ** 2)
        else:
            q_na = t * hw * abs(0.5 * (y_web_top + y_web_bot))
        return WebGeometry(
            section_name=sec.name,
            total_height=d,
            clear_height=hw,
            web_thickness=t,
            n_webs=1,
            flange_thickness_top=0.0,
            flange_thickness_bot=t,
            flange_width=bf,
            has_free_edge=True,
            free_edge_location="top",
            y_web_top=y_web_top,
            y_web_bot=y_web_bot,
            A=float(props.A),
            Iy=float(props.Iy),
            Q_na=float(abs(q_na)),
            Q_toe_top=0.0,
            Q_toe_bot=float(abs(q_toe_bot)),
        )

    raise TypeError(
        f"Web buckling check does not support section type '{type(sec).__name__}'. "
        f"Supported profiles: {', '.join(_SUPPORTED_SECTION_NAMES)}."
    )


def _validate_restraint(edge_restraint: str) -> str:
    norm = str(edge_restraint).strip().lower()
    if norm not in _VALID_RESTRAINTS:
        raise ValueError(
            f"Unknown edge_restraint '{edge_restraint}'. Expected one of {_VALID_RESTRAINTS}."
        )
    return norm


def shear_buckling_coeff(
    alpha: Optional[float],
    edge_restraint: str = "simply_supported",
    has_free_edge: bool = False,
) -> float:
    """
    Flat-plate shear buckling coefficient ``k_s`` (Bruhn Fig. C5.11 / NACA TN 3781).

    For 4-edge simply supported and 4-edge clamped panels, tall bays
    (``alpha = a/h_w < 1``) preserve exact aspect-ratio reciprocity with
    ``(t_w / h_w)^2``.
    """
    restraint = _validate_restraint(edge_restraint)
    if alpha is not None and alpha <= 0.0:
        raise ValueError(f"Panel aspect ratio alpha must be positive, got {alpha}.")

    if has_free_edge:
        base = 0.85 if restraint == "simply_supported" else 1.28
        return base if alpha is None else float(base + 4.0 / (alpha ** 2))

    if restraint == "simply_supported":
        if alpha is None:
            return 5.34
        return float(5.34 + 4.0 / (alpha ** 2) if alpha >= 1.0 else 4.0 + 5.34 / (alpha ** 2))

    if restraint == "clamped":
        if alpha is None:
            return 8.98
        return float(8.98 + 5.60 / (alpha ** 2) if alpha >= 1.0 else 5.60 + 8.98 / (alpha ** 2))

    # clamped_flanges (continuous value 12.60 at alpha = 1.0)
    if alpha is None:
        return 8.98
    if alpha >= 1.0:
        return float(8.98 + 3.62 / (alpha ** 2))
    return float(5.60 + 5.34 / (alpha ** 2) + 1.66 / alpha)


def compression_buckling_coeff(
    alpha: Optional[float],
    edge_restraint: str = "simply_supported",
    has_free_edge: bool = False,
) -> float:
    """Flat-plate uniform uniaxial compression coefficient ``k_c`` (Bruhn Ch. C5)."""
    restraint = _validate_restraint(edge_restraint)
    if alpha is not None and alpha <= 0.0:
        raise ValueError(f"Panel aspect ratio alpha must be positive, got {alpha}.")

    if has_free_edge:
        base = 0.425 if restraint == "simply_supported" else 1.277
        return base if alpha is None else float(base + 1.0 / (alpha ** 2))

    if restraint == "simply_supported":
        if alpha is None or alpha >= 1.0:
            return 4.00
        return float((alpha + 1.0 / alpha) ** 2)

    if restraint == "clamped_flanges":
        if alpha is None or alpha >= 1.0:
            return 6.97
        return float(max(6.97, (alpha + 1.0 / alpha) ** 2))

    # clamped all 4 edges
    if alpha is None or alpha >= 1.0:
        return 6.97
    return float(max(6.97, 4.0 + 4.0 / (alpha ** 2)))


def bending_buckling_coeff(
    alpha: Optional[float],
    edge_restraint: str = "simply_supported",
    has_free_edge: bool = False,
) -> float:
    """Flat-plate pure in-plane bending coefficient ``k_b`` (Bruhn Fig. C5.14)."""
    restraint = _validate_restraint(edge_restraint)
    if alpha is not None and alpha <= 0.0:
        raise ValueError(f"Panel aspect ratio alpha must be positive, got {alpha}.")

    if has_free_edge:
        return compression_buckling_coeff(alpha, edge_restraint=restraint, has_free_edge=True)

    ss_val = 23.9 if (alpha is None or alpha >= 0.683) else float(15.87 + 1.87 / (alpha ** 2) + 8.6 * (alpha ** 2))
    if restraint == "simply_supported":
        return float(ss_val)
    return float(max(39.6, ss_val))


def apply_plasticity(
    sigma_e: float,
    F_limit: Optional[float],
    plasticity: str = "johnson",
) -> float:
    """
    Apply inelastic buckling knockdown to elastic critical stress ``sigma_e``.

    Modes:
    * ``'johnson'``: smooth C¹ Johnson–Ostenfeld parabola above ``0.5 * F_limit``.
    * ``'elastic_cutoff'``: ``min(sigma_e, F_limit)``.
    * ``'aisc'``: inelastic transition between ``0.642 * F_limit`` and ``1.51 * F_limit``.
    * ``'none'``: unadjusted elastic stress.
    """
    mode = str(plasticity).strip().lower()
    if mode not in _VALID_PLASTICITY:
        raise ValueError(f"Unknown plasticity model '{plasticity}'. Expected one of {_VALID_PLASTICITY}.")
    sigma_e = float(sigma_e)
    if F_limit is None or F_limit <= 0.0 or mode == "none":
        return sigma_e
    F_lim = float(F_limit)
    if mode == "elastic_cutoff":
        return float(min(sigma_e, F_lim))
    if mode == "johnson":
        if sigma_e <= 0.5 * F_lim:
            return sigma_e
        return float(F_lim * (1.0 - F_lim / (4.0 * sigma_e)))
    # aisc transition
    if sigma_e <= 0.642 * F_lim:
        return sigma_e
    if sigma_e < 1.51 * F_lim:
        return float(min(F_lim, np.sqrt(0.642 * sigma_e * F_lim)))
    return F_lim


def buckling_interaction_sf(
    Rc: float,
    Rb: float,
    Rs: float,
    method: str = "bruhn_c5",
    exponents: Tuple[float, float, float] = (1.0, 1.75, 2.0),
) -> float:
    """
    Proportional load multiplier ``k = SF`` (``MoS = k - 1``) at which the
    factored stress-ratio vector ``(k*Rc, k*Rb, k*Rs)`` reaches the flat-plate
    buckling interaction boundary.

    Methods
    -------
    * ``'bruhn_c5'`` (default):
      Exact match to Bruhn §C5.9 (``Rc + Rb^1.75 = 1``), §C5.10 (``Rb^2 + Rs^2 = 1``),
      §C5.11 (``Rc + Rs^2 = 1``), and smooth Fig. C5.19 / NACA TN 3781 Fig. 27
      ellipses for combined ``(Rc, Rb, Rs)``.
    * ``'polynomial'``:
      ``(k*Rc)^ac + (k*Rb)^ab + (k*Rs)^as = 1`` with custom ``exponents``.
    * ``'conservative_linear_normal'``:
      ``(k*(Rc + Rb))^2 + (k*Rs)^2 = 1``.
    """
    rc = max(0.0, float(Rc))
    rb = max(0.0, float(Rb))
    rs = max(0.0, float(Rs))
    if rc == 0.0 and rb == 0.0 and rs == 0.0:
        return float("inf")

    m = str(method).strip().lower()
    if m not in _VALID_INTERACTIONS:
        raise ValueError(f"Unknown interaction_method '{method}'. Expected one of {_VALID_INTERACTIONS}.")

    if m == "conservative_linear_normal":
        return float(1.0 / np.hypot(rc + rb, rs))

    if m == "bruhn_c5":
        if rb == 0.0 and rs == 0.0:
            return float(1.0 / rc)
        if rc == 0.0:
            return float(1.0 / np.hypot(rb, rs))
        if rb == 0.0:
            return float(2.0 / (rc + np.hypot(rc, 2.0 * rs)))
        lo = 0.0
        hi = 1.0 / max(rc, rb, rs)
        exp_b = 2.0 / 1.75
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            rem = 1.0 - mid * rc
            if rem <= 0.0:
                hi = mid
                continue
            g = ((mid * rb) ** 2) / (rem ** exp_b) + ((mid * rs) ** 2) / rem
            if g > 1.0:
                hi = mid
            else:
                lo = mid
        return float(0.5 * (lo + hi))

    # polynomial
    ac, ab, a_s = float(exponents[0]), float(exponents[1]), float(exponents[2])
    if ac <= 0.0 or ab <= 0.0 or a_s <= 0.0:
        raise ValueError("All interaction_exponents must be positive.")
    lo = 0.0
    hi = 1.0 / max(rc, rb, rs)
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        g = 0.0
        if rc > 0.0:
            g += (mid * rc) ** ac
        if rb > 0.0:
            g += (mid * rb) ** ab
        if rs > 0.0:
            g += (mid * rs) ** a_s
        if g > 1.0:
            hi = mid
        else:
            lo = mid
    return float(0.5 * (lo + hi))


def _sf_and_mos(capacity: float, demand: float) -> Tuple[float, float]:
    if demand <= 0.0:
        return float("inf"), float("inf")
    sf = float(capacity / demand)
    return sf, float(sf - 1.0)


def _status_from_mos(mos: float) -> str:
    return "PASS" if mos >= 0.0 else "FAIL"


def _normalize_material_to_units(material: Material, units: UnitSystem) -> Material:
    if hasattr(material, "to_units"):
        src_name = getattr(material, "_unit_system", None)
        if src_name is not None and src_name != units.name:
            return material.to_units(units)
    return material


@dataclass
class WebBucklingResult:
    """Standardized result object for standalone or single-station web checks."""

    panel: WebPanel
    material_name: str
    units: UnitSystem
    factors: WebDesignFactors
    edge_restraint: str
    plasticity: str
    interaction_method: str
    interaction_exponents: Tuple[float, float, float]
    # Unfactored applied stresses
    f_c: float
    f_b: float
    f_s: float
    # Buckling coefficients
    k_c: float
    k_b: float
    k_s: float
    # Elastic and plasticity-adjusted critical stresses
    F_ccr_elastic: float
    F_bcr_elastic: float
    F_scr_elastic: float
    F_ccr: float
    F_bcr: float
    F_scr: float
    # Factored stress ratios used in buckling interaction
    Rc: float
    Rb: float
    Rs: float
    interaction_sf: float
    summary_table: pd.DataFrame
    detail_table: Optional[pd.DataFrame] = None
    messages: List[str] = field(default_factory=list)
    geometry: Optional[WebGeometry] = None

    @property
    def min_sf(self) -> float:
        return float(self.summary_table["SF"].min())

    @property
    def min_margin(self) -> float:
        sf = self.min_sf
        return float(sf - 1.0) if np.isfinite(sf) else float("inf")

    @property
    def passed(self) -> bool:
        return self.min_margin >= 0.0

    @property
    def governing_mode(self) -> str:
        idx = self.summary_table["SF"].idxmin()
        return str(self.summary_table.loc[idx, "Check"])

    def report(self) -> str:
        u = self.units
        a_str = "inf (unstiffened)" if self.panel.length is None else f"{self.panel.length:.2f} {u.length}"
        lines = [
            f"Web buckling check: {self.panel.name}  [units: {u.name} ({u.length}, {u.force}, {u.stress})]",
            f"Material          : {self.material_name}",
            f"Web geometry      : h_w = {self.panel.height:.2f} {u.length}, t_w = {self.panel.thickness:.2f} {u.length}, "
            f"a = {a_str}, n_webs = {self.panel.n_webs}",
            f"Options           : restraint={self.edge_restraint}, plasticity={self.plasticity}, "
            f"interaction={self.interaction_method}, buckling_basis={self.factors.buckling_basis}",
            f"Factors           : ult={self.factors.ultimate}, yield={self.factors.yield_factor}, "
            f"fitting={self.factors.fitting} (loads are {'ultimate' if self.factors.loads_are_ultimate else 'limit'})",
            f"Buckling ratios   : Rc={self.Rc:.4f}, Rb={self.Rb:.4f}, Rs={self.Rs:.4f} "
            f"(interaction SF={self.interaction_sf:.3f})",
            "",
            "Failure mode summary:",
            self.summary_table.to_string(index=False),
            "",
            f"Governing: {self.governing_mode} | SF = {self.min_sf:.3f}, MoS = {self.min_margin:+.3f} "
            f"-> {'PASS' if self.passed else 'FAIL'}",
        ]
        if self.messages:
            lines.append("")
            lines.append("Notes:")
            lines.extend(f"  - {m}" for m in self.messages)
        return "\n".join(lines)

    def to_check_result(self, name: str, location: str = "") -> CheckResult:
        import matplotlib.pyplot as plt
        from ...core.plot_style import DEFAULT_STYLE
        from .plotting import plot_web_buckling

        def _save_plot(output_path: str, dpi: int = 150) -> None:
            fig = plot_web_buckling(self, style=DEFAULT_STYLE).figure
            fig.savefig(output_path, dpi=dpi, bbox_inches="tight")
            plt.close(fig)

        return CheckResult(
            name=name,
            category="web_buckling",
            governing_mode=self.governing_mode,
            mos=self.min_margin,
            sf=self.min_sf,
            location=location,
            units=self.units,
            summary_table=self.summary_table,
            detail_table=self.detail_table,
            messages=list(self.messages),
            raw_result=self,
            plot_fn=_save_plot,
        )


def _evaluate_panel_and_material_rows(
    *,
    panel: WebPanel,
    mat_u: Material,
    u: UnitSystem,
    f_c: float,
    f_b: float,
    f_s: float,
    tau_peak: float,
    sigma_toe_vm: Optional[float],
    edge_restraint: str,
    plasticity: str,
    interaction_method: str,
    interaction_exponents: Tuple[float, float, float],
    allow_post_buckling: bool,
    F_cy: Optional[float],
    F_sy: Optional[float],
    F_su: Optional[float],
    factors: WebDesignFactors,
    messages: List[str],
):
    if getattr(mat_u, "E", None) is None or getattr(mat_u, "nu", None) is None:
        raise TypeError(
            "Web buckling requires an isotropic Material with E and nu attributes "
            f"(got {type(mat_u).__name__})."
        )

    E = float(mat_u.E)
    nu = float(mat_u.nu)
    F_ty = None if getattr(mat_u, "yield_strength", None) is None else float(mat_u.yield_strength)
    F_tu = None if getattr(mat_u, "ultimate_strength", None) is None else float(mat_u.ultimate_strength)

    F_cy_eff = float(F_cy) if F_cy is not None else F_ty
    F_sy_eff = float(F_sy) if F_sy is not None else (F_ty / np.sqrt(3.0) if F_ty is not None else None)
    if F_su is not None:
        F_su_eff = float(F_su)
    elif F_tu is not None:
        F_su_eff = 0.60 * F_tu
        messages.append("F_su estimated as 0.60 * F_tu; provide MMPDS F_su override for final sizing.")
    else:
        F_su_eff = None

    alpha = panel.aspect_ratio
    k_s = shear_buckling_coeff(alpha, edge_restraint=edge_restraint, has_free_edge=panel.has_free_edge)
    k_c = compression_buckling_coeff(alpha, edge_restraint=edge_restraint, has_free_edge=panel.has_free_edge)
    k_b = bending_buckling_coeff(alpha, edge_restraint=edge_restraint, has_free_edge=panel.has_free_edge)

    coeff_base = (np.pi ** 2 * E) / (12.0 * (1.0 - nu ** 2)) * (panel.thickness / panel.height) ** 2
    F_scr_e = float(k_s * coeff_base)
    F_ccr_e = float(k_c * coeff_base)
    F_bcr_e = float(k_b * coeff_base)

    F_scr = apply_plasticity(F_scr_e, F_sy_eff, plasticity=plasticity)
    F_ccr = apply_plasticity(F_ccr_e, F_cy_eff, plasticity=plasticity)
    F_bcr = apply_plasticity(F_bcr_e, F_cy_eff, plasticity=plasticity)

    k_bk = factors.k_buckling
    f_c_pos = max(0.0, float(f_c))
    f_b_pos = max(0.0, float(f_b))
    f_s_pos = abs(float(f_s))

    d_c = k_bk * f_c_pos
    d_b = k_bk * f_b_pos
    d_s = k_bk * f_s_pos

    Rc = d_c / F_ccr if F_ccr > 0.0 else 0.0
    Rb = d_b / F_bcr if F_bcr > 0.0 else 0.0
    Rs = d_s / F_scr if F_scr > 0.0 else 0.0

    int_sf = buckling_interaction_sf(
        Rc, Rb, Rs, method=interaction_method, exponents=interaction_exponents
    )
    int_mos = float(int_sf - 1.0) if np.isfinite(int_sf) else float("inf")

    basis_lbl = factors.buckling_basis
    sf_s, mos_s = _sf_and_mos(F_scr, d_s)
    sf_b, mos_b = _sf_and_mos(F_bcr, d_b)
    sf_c, mos_c = _sf_and_mos(F_ccr, d_c)

    rows = [
        {
            "Check": f"Web shear buckling ({basis_lbl})",
            "Demand": d_s,
            "Capacity": F_scr,
            "Unit": u.stress,
            "Basis": basis_lbl,
            "SF": sf_s,
            "MoS": mos_s,
            "Status": _status_from_mos(mos_s),
        },
        {
            "Check": f"Web bending buckling ({basis_lbl})",
            "Demand": d_b,
            "Capacity": F_bcr,
            "Unit": u.stress,
            "Basis": basis_lbl,
            "SF": sf_b,
            "MoS": mos_b,
            "Status": _status_from_mos(mos_b),
        },
        {
            "Check": f"Web compression buckling ({basis_lbl})",
            "Demand": d_c,
            "Capacity": F_ccr,
            "Unit": u.stress,
            "Basis": basis_lbl,
            "SF": sf_c,
            "MoS": mos_c,
            "Status": _status_from_mos(mos_c),
        },
        {
            "Check": f"Combined web buckling ({interaction_method}, {basis_lbl})",
            "Demand": float(1.0 / int_sf) if (np.isfinite(int_sf) and int_sf > 0.0) else 0.0,
            "Capacity": 1.0,
            "Unit": "ratio",
            "Basis": basis_lbl,
            "SF": int_sf,
            "MoS": int_mos,
            "Status": _status_from_mos(int_mos),
        },
    ]

    if allow_post_buckling:
        if panel.has_free_edge:
            messages.append("Post-buckling tension-field action skipped: panel has a free edge.")
        elif panel.length is None or alpha is None or alpha > 3.0:
            messages.append(
                "Post-buckling tension-field action skipped: requires stiffener spacing with a/h_w <= 3.0."
            )
        elif F_sy_eff is None:
            messages.append("Post-buckling tension-field action skipped: shear yield F_sy unavailable.")
        else:
            Cv = min(F_scr / F_sy_eff, 1.0)
            F_s_tf = float(F_sy_eff * (Cv + (1.0 - Cv) / (1.15 * np.sqrt(1.0 + alpha ** 2))))
            d_tf = factors.k_ult * f_s_pos
            sf_tf, mos_tf = _sf_and_mos(F_s_tf, d_tf)
            rows.append(
                {
                    "Check": "Web post-buckling tension-field (ultimate)",
                    "Demand": d_tf,
                    "Capacity": F_s_tf,
                    "Unit": u.stress,
                    "Basis": "ultimate",
                    "SF": sf_tf,
                    "MoS": mos_tf,
                    "Status": _status_from_mos(mos_tf),
                }
            )

    if F_sy_eff is not None:
        d_sy = factors.k_yield * abs(float(tau_peak))
        sf_sy, mos_sy = _sf_and_mos(F_sy_eff, d_sy)
        rows.append(
            {
                "Check": "Web shear yield (limit)",
                "Demand": d_sy,
                "Capacity": F_sy_eff,
                "Unit": u.stress,
                "Basis": "limit",
                "SF": sf_sy,
                "MoS": mos_sy,
                "Status": _status_from_mos(mos_sy),
            }
        )

    if F_su_eff is not None:
        d_su = factors.k_ult * f_s_pos
        sf_su, mos_su = _sf_and_mos(F_su_eff, d_su)
        rows.append(
            {
                "Check": "Web shear rupture (ultimate)",
                "Demand": d_su,
                "Capacity": F_su_eff,
                "Unit": u.stress,
                "Basis": "ultimate",
                "SF": sf_su,
                "MoS": mos_su,
                "Status": _status_from_mos(mos_su),
            }
        )

    if F_ty is not None:
        if sigma_toe_vm is None:
            sigma_toe_vm = float(np.sqrt((f_c_pos + f_b_pos) ** 2 + 3.0 * f_s_pos ** 2))
        d_vm = factors.k_yield * float(sigma_toe_vm)
        sf_vm, mos_vm = _sf_and_mos(F_ty, d_vm)
        rows.append(
            {
                "Check": "Web-toe von Mises yield (limit)",
                "Demand": d_vm,
                "Capacity": F_ty,
                "Unit": u.stress,
                "Basis": "limit",
                "SF": sf_vm,
                "MoS": mos_vm,
                "Status": _status_from_mos(mos_vm),
            }
        )

    return (
        rows,
        (k_c, k_b, k_s),
        (F_ccr_e, F_bcr_e, F_scr_e),
        (F_ccr, F_bcr, F_scr),
        (Rc, Rb, Rs),
        int_sf,
    )


def analyze_web_panel(
    panel: WebPanel,
    material: Material,
    *,
    f_c: float = 0.0,
    f_b: float = 0.0,
    f_s: float = 0.0,
    edge_restraint: str = "simply_supported",
    plasticity: str = "johnson",
    interaction_method: str = "bruhn_c5",
    interaction_exponents: Tuple[float, float, float] = (1.0, 1.75, 2.0),
    allow_post_buckling: bool = False,
    F_cy: Optional[float] = None,
    F_sy: Optional[float] = None,
    F_su: Optional[float] = None,
    factors: Optional[WebDesignFactors] = None,
    units: Union[str, UnitSystem] = SI_MM,
) -> WebBucklingResult:
    """
    Evaluate a standalone flat rectangular :class:`WebPanel` under uniform
    compression ``f_c``, pure in-plane bending ``f_b``, and shear ``f_s``.
    """
    u = get_unit_system(units)
    mat_u = _normalize_material_to_units(material, u)
    fac = _coerce_factors(factors)
    messages: List[str] = []

    rows, ks, fe, fcr, Rs, int_sf = _evaluate_panel_and_material_rows(
        panel=panel,
        mat_u=mat_u,
        u=u,
        f_c=f_c,
        f_b=f_b,
        f_s=f_s,
        tau_peak=f_s,
        sigma_toe_vm=None,
        edge_restraint=edge_restraint,
        plasticity=plasticity,
        interaction_method=interaction_method,
        interaction_exponents=interaction_exponents,
        allow_post_buckling=allow_post_buckling,
        F_cy=F_cy,
        F_sy=F_sy,
        F_su=F_su,
        factors=fac,
        messages=messages,
    )

    summary_df = pd.DataFrame(rows)
    return WebBucklingResult(
        panel=panel,
        material_name=getattr(mat_u, "name", "Material"),
        units=u,
        factors=fac,
        edge_restraint=_validate_restraint(edge_restraint),
        plasticity=str(plasticity).strip().lower(),
        interaction_method=str(interaction_method).strip().lower(),
        interaction_exponents=tuple(float(e) for e in interaction_exponents),
        f_c=max(0.0, float(f_c)),
        f_b=max(0.0, float(f_b)),
        f_s=abs(float(f_s)),
        k_c=ks[0],
        k_b=ks[1],
        k_s=ks[2],
        F_ccr_elastic=fe[0],
        F_bcr_elastic=fe[1],
        F_scr_elastic=fe[2],
        F_ccr=fcr[0],
        F_bcr=fcr[1],
        F_scr=fcr[2],
        Rc=Rs[0],
        Rb=Rs[1],
        Rs=Rs[2],
        interaction_sf=int_sf,
        summary_table=summary_df,
        detail_table=None,
        messages=messages,
        geometry=None,
    )


def analyze_web_section(
    section,
    material: Material,
    *,
    N: float = 0.0,
    V: float = 0.0,
    M: float = 0.0,
    panel_length: Optional[float] = None,
    bearing_loads: Sequence[BearingLoad] = (),
    edge_restraint: str = "simply_supported",
    plasticity: str = "johnson",
    interaction_method: str = "bruhn_c5",
    interaction_exponents: Tuple[float, float, float] = (1.0, 1.75, 2.0),
    allow_post_buckling: bool = False,
    F_cy: Optional[float] = None,
    F_sy: Optional[float] = None,
    F_su: Optional[float] = None,
    factors: Optional[WebDesignFactors] = None,
    units: Union[str, UnitSystem] = SI_MM,
) -> WebBucklingResult:
    """
    Evaluate thin-walled web stability, strength, and concentrated-load local
    yielding / crippling for a beam cross-section under ``(N, V, M)``.
    """
    u = get_unit_system(units)
    mat_u = _normalize_material_to_units(material, u)
    fac = _coerce_factors(factors)
    geom = extract_web_geometry(section)
    panel = geom.to_panel(length=panel_length)
    messages: List[str] = []

    # Clear-web normal stresses (+ = compression)
    sig_c_top = -float(N) / geom.A + float(M) * geom.y_web_top / geom.Iy
    sig_c_bot = -float(N) / geom.A + float(M) * geom.y_web_bot / geom.Iy
    sig_c_mid = 0.5 * (sig_c_top + sig_c_bot)

    if geom.has_free_edge:
        sig_free = sig_c_bot if geom.free_edge_location == "bottom" else sig_c_top
        f_c = max(sig_free, sig_c_mid, 0.0)
        f_b = 0.0
    else:
        if sig_c_mid > 0.0:
            f_c = sig_c_mid
            f_b = 0.5 * abs(sig_c_top - sig_c_bot)
        else:
            f_c = 0.0
            f_b = max(sig_c_top, sig_c_bot, 0.0)

    f_s = abs(float(V)) / (geom.n_webs * geom.clear_height * geom.web_thickness)
    tau_peak = (
        abs(float(V)) * geom.Q_na / (geom.Iy * geom.n_webs * geom.web_thickness)
        if geom.Q_na > 0.0
        else f_s
    )

    # Web-toe von Mises stress at flange-supported junctions
    vm_candidates = []
    if geom.flange_thickness_top > 0.0:
        tau_top = abs(float(V)) * geom.Q_toe_top / (geom.Iy * geom.n_webs * geom.web_thickness)
        vm_candidates.append(float(np.sqrt(sig_c_top ** 2 + 3.0 * tau_top ** 2)))
    if geom.flange_thickness_bot > 0.0:
        tau_bot = abs(float(V)) * geom.Q_toe_bot / (geom.Iy * geom.n_webs * geom.web_thickness)
        vm_candidates.append(float(np.sqrt(sig_c_bot ** 2 + 3.0 * tau_bot ** 2)))
    sigma_toe_vm = max(vm_candidates) if vm_candidates else float(np.sqrt((f_c + f_b) ** 2 + 3.0 * f_s ** 2))

    rows, ks, fe, fcr, Rs, int_sf = _evaluate_panel_and_material_rows(
        panel=panel,
        mat_u=mat_u,
        u=u,
        f_c=f_c,
        f_b=f_b,
        f_s=f_s,
        tau_peak=tau_peak,
        sigma_toe_vm=sigma_toe_vm,
        edge_restraint=edge_restraint,
        plasticity=plasticity,
        interaction_method=interaction_method,
        interaction_exponents=interaction_exponents,
        allow_post_buckling=allow_post_buckling,
        F_cy=F_cy,
        F_sy=F_sy,
        F_su=F_su,
        factors=fac,
        messages=messages,
    )

    # Concentrated-load web local yielding (AISC J10.2) and crippling (AISC J10.3)
    tf_brg = max(geom.flange_thickness_top, geom.flange_thickness_bot)
    F_ty = None if getattr(mat_u, "yield_strength", None) is None else float(mat_u.yield_strength)
    E = float(mat_u.E)

    if bearing_loads:
        if F_ty is None or tf_brg <= 0.0:
            messages.append("Concentrated bearing checks skipped: material yield_strength or flange thickness missing.")
        else:
            d = geom.total_height
            tw = geom.web_thickness
            for bl in bearing_loads:
                P_web = abs(bl.P) / geom.n_webs
                lb = bl.bearing_length
                # Local web yielding (limit)
                c_k = 5.0 if bl.location == "interior" else 2.5
                R_yield = float(F_ty * tw * (lb + c_k * tf_brg))
                d_yield = fac.k_yield * P_web
                sf_y, mos_y = _sf_and_mos(R_yield, d_yield)
                rows.append(
                    {
                        "Check": f"Web local yielding [{bl.name}] (limit)",
                        "Demand": d_yield,
                        "Capacity": R_yield,
                        "Unit": u.force,
                        "Basis": "limit",
                        "SF": sf_y,
                        "MoS": mos_y,
                        "Status": _status_from_mos(mos_y),
                    }
                )

                # Web crippling (ultimate) — exact dimensionless AISC J10.3
                term = float(np.sqrt(E * F_ty * tf_brg / tw))
                ratio_tw_tf = (tw / tf_brg) ** 1.5
                lb_d = lb / d
                if bl.location == "interior":
                    R_crip = float(0.80 * (tw ** 2) * (1.0 + 3.0 * lb_d * ratio_tw_tf) * term)
                elif lb_d <= 0.2:
                    R_crip = float(0.40 * (tw ** 2) * (1.0 + 3.0 * lb_d * ratio_tw_tf) * term)
                else:
                    R_crip = float(0.40 * (tw ** 2) * (1.0 + (4.0 * lb_d - 0.2) * ratio_tw_tf) * term)
                d_crip = fac.k_ult * P_web
                sf_cr, mos_cr = _sf_and_mos(R_crip, d_crip)
                rows.append(
                    {
                        "Check": f"Web crippling [{bl.name}] (ultimate)",
                        "Demand": d_crip,
                        "Capacity": R_crip,
                        "Unit": u.force,
                        "Basis": "ultimate",
                        "SF": sf_cr,
                        "MoS": mos_cr,
                        "Status": _status_from_mos(mos_cr),
                    }
                )

    summary_df = pd.DataFrame(rows)
    return WebBucklingResult(
        panel=panel,
        material_name=getattr(mat_u, "name", "Material"),
        units=u,
        factors=fac,
        edge_restraint=_validate_restraint(edge_restraint),
        plasticity=str(plasticity).strip().lower(),
        interaction_method=str(interaction_method).strip().lower(),
        interaction_exponents=tuple(float(e) for e in interaction_exponents),
        f_c=f_c,
        f_b=f_b,
        f_s=f_s,
        k_c=ks[0],
        k_b=ks[1],
        k_s=ks[2],
        F_ccr_elastic=fe[0],
        F_bcr_elastic=fe[1],
        F_scr_elastic=fe[2],
        F_ccr=fcr[0],
        F_bcr=fcr[1],
        F_scr=fcr[2],
        Rc=Rs[0],
        Rb=Rs[1],
        Rs=Rs[2],
        interaction_sf=int_sf,
        summary_table=summary_df,
        detail_table=None,
        messages=messages,
        geometry=geom,
    )

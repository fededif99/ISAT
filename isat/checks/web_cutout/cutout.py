"""
cutout.py
=========
Perforated web analysis combining net-section Vierendeel Tee mechanics
(Niu Ch. 7, Darwin / AISC Design Guide 2), elastic hole stress-concentration
screening (``K_t``), Tee-stem & web-post local buckling (Bruhn Ch. C5), and
Bruhn Ch. C10 §C10.18 Eq. (C10.18) (Kuhn NACA ARR L-323) shear collapse for
45°-flanged circular aerospace lightening holes.

Design invariants
-----------------
* Zero imports from ``isat.beam`` or sibling ``isat.checks.*`` modules.
* Strict 5-preset multi-unit invariance across ``si_mm``, ``si_m``,
  ``imperial_in_lbf``, ``imperial_in_kip``, and ``imperial_ft_lbf``.
* Beam sign conventions match ``AGENTS.md``: ``N > 0`` axial tension,
  ``M > 0`` sagging (bottom fiber ``y < 0`` in tension, top fiber ``y > 0``
  in compression).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple, Union

import numpy as np
import pandas as pd

from ...core.contracts import CheckResult
from ...core.cross_sections import BoxSection, CChannelSection, IBeamSection
from ...core.materials import Material
from ...core.units import SI_MM, UnitSystem, get_unit_system

_VALID_SHAPES = ("circular", "rectangular", "slot")
_VALID_RESTRAINTS = ("simply_supported", "clamped_flanges", "clamped")
_VALID_BUCKLING_BASIS = ("ultimate", "limit")
_SUPPORTED_SECTION_NAMES = ("IBeamSection", "CChannelSection", "BoxSection")


@dataclass(frozen=True)
class CutoutDesignFactors:
    """Explicit limit/ultimate factors for web cutout checks."""

    ultimate: float = 1.5
    fitting: float = 1.0
    yield_factor: float = 1.0
    loads_are_ultimate: bool = False
    buckling_basis: str = "ultimate"

    def __post_init__(self):
        for attr in ("ultimate", "fitting", "yield_factor"):
            if float(getattr(self, attr)) < 1.0:
                raise ValueError(f"CutoutDesignFactors.{attr} must be >= 1.0.")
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


def _coerce_cutout_factors(factors) -> CutoutDesignFactors:
    if factors is None:
        return CutoutDesignFactors()
    if isinstance(factors, CutoutDesignFactors):
        return factors
    if all(hasattr(factors, a) for a in ("ultimate", "fitting", "yield_factor", "loads_are_ultimate")):
        return CutoutDesignFactors(
            ultimate=float(factors.ultimate),
            fitting=float(factors.fitting),
            yield_factor=float(factors.yield_factor),
            loads_are_ultimate=bool(factors.loads_are_ultimate),
            buckling_basis=str(getattr(factors, "buckling_basis", "ultimate")),
        )
    raise TypeError(f"Expected CutoutDesignFactors (or compatible object), got {type(factors).__name__}.")


@dataclass(frozen=True)
class CutoutGeometry:
    """
    Web opening geometry definition.

    Attributes
    ----------
    shape : {'circular', 'rectangular', 'slot'}
        Opening profile.
    length : float
        Longitudinal extent ``a_0``.
    height : float
        Vertical extent ``h_0``.
    corner_radius : float
        Corner radius ``r_c`` (auto-set to ``height / 2`` for circular/slot).
    offset_y : float
        Vertical offset ``e_y`` from clear-web mid-height (+Y upward).
    center_spacing : float, optional
        Center-to-center pitch ``s_p`` to adjacent opening (activates web-post
        and Bruhn §C10.18 checks).
    flange_width_45 : float, optional
        Formed 45° flange width ``B`` (or equivalent donut-doubler ring width)
        for circular aerospace lightening holes (Bruhn Ch. C10 §C10.18).
    name : str
        Descriptive label.
    """

    shape: str
    length: float
    height: float
    corner_radius: float = 0.0
    offset_y: float = 0.0
    center_spacing: Optional[float] = None
    flange_width_45: Optional[float] = None
    name: str = "Web Cutout"

    def __post_init__(self):
        sh = str(self.shape).strip().lower()
        if sh not in _VALID_SHAPES:
            raise ValueError(f"Unknown cutout shape '{self.shape}'. Expected one of {_VALID_SHAPES}.")
        length = float(self.length)
        height = float(self.height)
        rc = float(self.corner_radius)
        if length <= 0.0 or height <= 0.0:
            raise ValueError(f"Cutout length and height must be positive (got length={length}, height={height}).")

        if sh == "circular":
            if not np.isclose(length, height, rtol=1e-9, atol=1e-12):
                raise ValueError(f"Circular cutout requires length == height (got {length} vs {height}).")
            rc = 0.5 * height
        elif sh == "slot":
            if length < height - 1e-12:
                raise ValueError(f"Slot cutout requires length >= height (got length={length}, height={height}).")
            rc = 0.5 * height
        else:
            max_rc = 0.5 * min(length, height)
            if rc < 0.0 or rc > max_rc + 1e-12:
                raise ValueError(f"corner_radius must be in [0, {max_rc:g}], got {rc}.")
            rc = min(rc, max_rc)

        if self.center_spacing is not None:
            sp = float(self.center_spacing)
            if sp <= length:
                raise ValueError(
                    f"center_spacing ({sp}) must exceed cutout length ({length}) so a web post exists."
                )
            object.__setattr__(self, "center_spacing", sp)

        if self.flange_width_45 is not None:
            fw = float(self.flange_width_45)
            if fw <= 0.0:
                raise ValueError(f"flange_width_45 must be positive when provided, got {fw}.")
            object.__setattr__(self, "flange_width_45", fw)

        object.__setattr__(self, "shape", sh)
        object.__setattr__(self, "length", length)
        object.__setattr__(self, "height", height)
        object.__setattr__(self, "corner_radius", rc)
        object.__setattr__(self, "offset_y", float(self.offset_y))

    @classmethod
    def circular(
        cls,
        diameter: float,
        *,
        offset_y: float = 0.0,
        center_spacing: Optional[float] = None,
        flange_width_45: Optional[float] = None,
        name: str = "Circular Cutout",
    ) -> "CutoutGeometry":
        d = float(diameter)
        return cls(
            shape="circular",
            length=d,
            height=d,
            corner_radius=0.5 * d,
            offset_y=offset_y,
            center_spacing=center_spacing,
            flange_width_45=flange_width_45,
            name=name,
        )

    @classmethod
    def rectangular(
        cls,
        length: float,
        height: float,
        *,
        corner_radius: float = 0.0,
        offset_y: float = 0.0,
        center_spacing: Optional[float] = None,
        name: str = "Rectangular Cutout",
    ) -> "CutoutGeometry":
        return cls(
            shape="rectangular",
            length=length,
            height=height,
            corner_radius=corner_radius,
            offset_y=offset_y,
            center_spacing=center_spacing,
            name=name,
        )

    @classmethod
    def slot(
        cls,
        length: float,
        height: float,
        *,
        offset_y: float = 0.0,
        center_spacing: Optional[float] = None,
        name: str = "Slot Cutout",
    ) -> "CutoutGeometry":
        return cls(
            shape="slot",
            length=length,
            height=height,
            corner_radius=0.5 * float(height),
            offset_y=offset_y,
            center_spacing=center_spacing,
            name=name,
        )

    @property
    def effective_length(self) -> float:
        """Effective Vierendeel length ``a_0,eff = a_0 - 1.10 * r_c``."""
        return float(max(0.0, self.length - 1.10 * self.corner_radius))

    @property
    def effective_buckling_height(self) -> float:
        """Equivalent rectangular opening height for Tee-stem buckling."""
        if self.shape == "circular":
            return float(0.90 * self.height)
        return float(self.height - 0.20 * self.corner_radius)


@dataclass(frozen=True)
class CutoutReinforcement:
    """
    Horizontal reinforcing stiffener bars placed along top and bottom edges of
    a web opening (symmetric two-sided or one-sided per web).
    """

    width: float
    thickness: float
    two_sided: bool = True
    edge_offset: float = 0.0
    name: str = "Horizontal Stiffener"

    def __post_init__(self):
        if self.width <= 0.0:
            raise ValueError(f"CutoutReinforcement.width must be positive, got {self.width}.")
        if self.thickness <= 0.0:
            raise ValueError(f"CutoutReinforcement.thickness must be positive, got {self.thickness}.")
        if self.edge_offset < 0.0:
            raise ValueError(f"CutoutReinforcement.edge_offset must be >= 0, got {self.edge_offset}.")
        object.__setattr__(self, "width", float(self.width))
        object.__setattr__(self, "thickness", float(self.thickness))
        object.__setattr__(self, "edge_offset", float(self.edge_offset))

    @property
    def area_per_web(self) -> float:
        return float((2.0 if self.two_sided else 1.0) * self.width * self.thickness)


@dataclass(frozen=True)
class TeeSectionProps:
    """Exact elastic and plastic properties of the top or bottom net Tee."""

    location: str
    stem_height: float
    flange_width: float
    flange_thickness: float
    web_thickness_total: float
    reinf_area_total: float
    A: float
    A_web: float
    y_centroid: float
    y_outer: float
    y_inner: float
    I_local: float
    Z_plastic: float


def _piecewise_tee_properties(
    strips: Sequence[Tuple[float, float, float]],
) -> Tuple[float, float, float, float]:
    """
    Compute exact ``(A, y_centroid, I_local, Z_plastic)`` for a union of
    possibly overlapping horizontal rectangular strips ``(y_lo, y_hi, width)``.
    """
    if not strips:
        raise ValueError("Tee section must contain at least one rectangular strip.")

    ys = sorted({float(y0) for y0, _, _ in strips} | {float(y1) for _, y1, _ in strips})
    slabs: List[Tuple[float, float, float]] = []
    for k in range(len(ys) - 1):
        y0, y1 = ys[k], ys[k + 1]
        if y1 - y0 <= 1e-15:
            continue
        ym = 0.5 * (y0 + y1)
        w_tot = sum(float(w) for a, b, w in strips if a <= ym <= b)
        if w_tot > 0.0:
            slabs.append((y0, y1, w_tot))

    A = sum(w * (y1 - y0) for y0, y1, w in slabs)
    if A <= 0.0:
        raise ValueError("Tee section area must be positive.")

    y_c = sum(w * (y1 - y0) * 0.5 * (y0 + y1) for y0, y1, w in slabs) / A
    I_loc = sum(
        w * (y1 - y0) ** 3 / 12.0 + w * (y1 - y0) * (0.5 * (y0 + y1) - y_c) ** 2
        for y0, y1, w in slabs
    )

    # Exact equal-area plastic neutral axis y_pna
    half_A = 0.5 * A
    cum = 0.0
    y_pna = y_c
    for y0, y1, w in slabs:
        dA = w * (y1 - y0)
        if cum + dA >= half_A - 1e-15:
            y_pna = y0 + (half_A - cum) / w
            break
        cum += dA

    Z_p = 0.0
    for y0, y1, w in slabs:
        if y1 <= y_pna:
            dA = w * (y1 - y0)
            Z_p += dA * (y_pna - 0.5 * (y0 + y1))
        elif y0 >= y_pna:
            dA = w * (y1 - y0)
            Z_p += dA * (0.5 * (y0 + y1) - y_pna)
        else:
            d_lo = y_pna - y0
            d_hi = y1 - y_pna
            Z_p += 0.5 * w * (d_lo ** 2 + d_hi ** 2)

    return float(A), float(y_c), float(I_loc), float(Z_p)


def _extract_flanged_dims(section) -> Tuple[str, float, float, float, float, int, float, float]:
    """Return ``(name, d, bf, tf, tw, n_webs, A_gross, I_gross)``."""
    sec = getattr(section, "parent_section", None) or section
    if isinstance(sec, IBeamSection):
        p = sec.properties()
        return sec.name, float(sec.total_height), float(sec.flange_width), float(sec.flange_thickness), float(sec.web_thickness), 1, float(p.A), float(p.Iy)
    if isinstance(sec, CChannelSection):
        p = sec.properties()
        return sec.name, float(sec.height), float(sec.flange_width), float(sec.flange_thickness), float(sec.web_thickness), 1, float(p.A), float(p.Iy)
    if isinstance(sec, BoxSection):
        p = sec.properties()
        return sec.name, float(sec.height), float(sec.width), float(sec.thickness), float(sec.thickness), 2, float(p.A), float(p.Iy)
    raise TypeError(
        f"Web cutout check does not support section type '{type(sec).__name__}'. "
        f"Supported top-and-bottom flanged profiles: {', '.join(_SUPPORTED_SECTION_NAMES)}."
    )


def _johnson_plasticity(sigma_e: float, F_lim: Optional[float]) -> float:
    if F_lim is None or F_lim <= 0.0:
        return float(sigma_e)
    F_l = float(F_lim)
    if sigma_e <= 0.5 * F_l:
        return float(sigma_e)
    return float(F_l * (1.0 - F_l / (4.0 * sigma_e)))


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
class WebCutoutResult:
    """Standardized result object for a single perforated-web cutout check."""

    section_name: str
    material_name: str
    cutout: CutoutGeometry
    reinforcement: Optional[CutoutReinforcement]
    units: UnitSystem
    factors: CutoutDesignFactors
    edge_restraint: str
    # Section dimensions
    total_height: float
    clear_web_height: float
    flange_width: float
    flange_thickness: float
    web_thickness: float
    n_webs: int
    # Applied gross demands
    N: float
    V: float
    M: float
    # Net Tees and internal distribution
    top_tee: TeeSectionProps
    bot_tee: TeeSectionProps
    A_net: float
    y_net: float
    I_net: float
    N_top: float
    N_bot: float
    V_top: float
    V_bot: float
    Mp_top: float
    Mp_bot: float
    Mv_top: float
    Mv_bot: float
    kt_info: Dict[str, float]
    tee_table: pd.DataFrame
    summary_table: pd.DataFrame
    messages: List[str] = field(default_factory=list)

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
        lines = [
            f"Web cutout check: {self.cutout.name} ({self.cutout.shape})  [units: {u.name} ({u.length}, {u.force}, {u.stress})]",
            f"Section         : {self.section_name} | Material: {self.material_name}",
            f"Opening         : a0={self.cutout.length:.2f}, h0={self.cutout.height:.2f}, "
            f"rc={self.cutout.corner_radius:.2f}, offset_y={self.cutout.offset_y:.2f} {u.length} "
            f"(a_eff={self.cutout.effective_length:.2f} {u.length})",
            f"Gross demands   : N={self.N:.1f} {u.force}, V={self.V:.1f} {u.force}, M={self.M:.1f} {u.moment}",
            f"Elastic Kt      : Kt_normal={self.kt_info['Kt_normal']:.3f}, Kt_shear={self.kt_info['Kt_shear']:.3f}, "
            f"sigma_peak_limit={self.kt_info['sigma_peak_limit']:.2f} {u.stress}",
            "",
            "Net Tee breakdown:",
            self.tee_table.to_string(index=False),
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
        from .plotting import plot_web_cutout

        def _save_plot(output_path: str, dpi: int = 150) -> None:
            fig = plot_web_cutout(self, style=DEFAULT_STYLE).figure
            fig.savefig(output_path, dpi=dpi, bbox_inches="tight")
            plt.close(fig)

        return CheckResult(
            name=name,
            category="web_cutout",
            governing_mode=self.governing_mode,
            mos=self.min_margin,
            sf=self.min_sf,
            location=location,
            units=self.units,
            summary_table=self.summary_table,
            detail_table=self.tee_table,
            messages=list(self.messages),
            raw_result=self,
            plot_fn=_save_plot,
        )


def analyze_web_cutout(
    section,
    material: Material,
    cutout: CutoutGeometry,
    *,
    N: float = 0.0,
    V: float = 0.0,
    M: float = 0.0,
    reinforcement: Optional[CutoutReinforcement] = None,
    edge_restraint: str = "simply_supported",
    check_kt_yield: bool = False,
    F_cy: Optional[float] = None,
    F_sy: Optional[float] = None,
    F_su: Optional[float] = None,
    factors: Optional[CutoutDesignFactors] = None,
    units: Union[str, UnitSystem] = SI_MM,
) -> WebCutoutResult:
    """
    Analyze a perforated flanged beam web under combined ``(N, V, M)``.
    """
    u = get_unit_system(units)
    mat_u = _normalize_material_to_units(material, u)
    fac = _coerce_cutout_factors(factors)
    restraint = str(edge_restraint).strip().lower()
    if restraint not in _VALID_RESTRAINTS:
        raise ValueError(f"Unknown edge_restraint '{edge_restraint}'. Expected one of {_VALID_RESTRAINTS}.")

    if getattr(mat_u, "E", None) is None or getattr(mat_u, "nu", None) is None:
        raise TypeError("Web cutout check requires an isotropic Material with E and nu attributes.")

    E = float(mat_u.E)
    nu = float(mat_u.nu)
    G = float(mat_u.G) if getattr(mat_u, "G", None) is not None else E / (2.0 * (1.0 + nu))
    F_ty = None if getattr(mat_u, "yield_strength", None) is None else float(mat_u.yield_strength)
    F_tu = None if getattr(mat_u, "ultimate_strength", None) is None else float(mat_u.ultimate_strength)

    messages: List[str] = []
    F_cy_eff = float(F_cy) if F_cy is not None else F_ty
    F_sy_eff = float(F_sy) if F_sy is not None else (F_ty / np.sqrt(3.0) if F_ty is not None else None)
    if F_su is not None:
        F_su_eff = float(F_su)
    elif F_tu is not None:
        F_su_eff = 0.60 * F_tu
        messages.append("F_su estimated as 0.60 * F_tu; provide MMPDS F_su override for final sizing.")
    else:
        F_su_eff = None

    sec_name, d, bf, tf, tw, n_webs, A_gross, I_gross = _extract_flanged_dims(section)
    hw = d - 2.0 * tf
    tw_tot = n_webs * tw

    y_cut_top = cutout.offset_y + 0.5 * cutout.height
    y_cut_bot = cutout.offset_y - 0.5 * cutout.height
    s_top = 0.5 * hw - y_cut_top
    s_bot = 0.5 * hw + y_cut_bot
    if s_top <= 1e-12 or s_bot <= 1e-12:
        raise ValueError(
            f"Cutout penetrates beam flange: remaining stems top={s_top:g}, bot={s_bot:g} {u.length} "
            f"(hw={hw:g}, h0={cutout.height:g}, offset_y={cutout.offset_y:g})."
        )

    # Aerospace design warnings
    min_rc_rec = max(2.0 * tw, 0.05 * cutout.height)
    if cutout.shape == "rectangular" and cutout.corner_radius < min_rc_rec:
        messages.append(
            f"Rectangular corner radius r_c = {cutout.corner_radius:.2f} {u.length} is below aerospace "
            f"fatigue guideline ({min_rc_rec:.2f} {u.length}; see Bruhn Ch. D3 §D3.15)."
        )
    max_ratio = 0.80 if cutout.flange_width_45 is not None else 0.75
    if cutout.height / hw > max_ratio:
        messages.append(
            f"Deep opening ratio h0/hw = {cutout.height / hw:.2f} exceeds {max_ratio:.2f}; "
            "verify local flange bending and shear lag."
        )
    if reinforcement is not None and not reinforcement.two_sided:
        messages.append(
            "One-sided horizontal reinforcement introduces out-of-plane eccentricity; "
            "symmetric two-sided stiffeners are preferred."
        )

    # Build Top and Bottom Tee strips
    top_strips: List[Tuple[float, float, float]] = [
        (0.5 * hw, 0.5 * d, bf),
        (y_cut_top, 0.5 * hw, tw_tot),
    ]
    bot_strips: List[Tuple[float, float, float]] = [
        (-0.5 * d, -0.5 * hw, bf),
        (-0.5 * hw, y_cut_bot, tw_tot),
    ]

    reinf_A_tot = 0.0
    if reinforcement is not None:
        if reinforcement.edge_offset + reinforcement.thickness > min(s_top, s_bot) + 1e-12:
            raise ValueError(
                "Reinforcement (edge_offset + thickness) exceeds remaining Tee stem height "
                f"(min stem = {min(s_top, s_bot):g} {u.length})."
            )
        reinf_w_tot = n_webs * (2.0 if reinforcement.two_sided else 1.0) * reinforcement.width
        reinf_A_tot = reinf_w_tot * reinforcement.thickness
        y_rt0 = y_cut_top + reinforcement.edge_offset
        y_rb1 = y_cut_bot - reinforcement.edge_offset
        top_strips.append((y_rt0, y_rt0 + reinforcement.thickness, reinf_w_tot))
        bot_strips.append((y_rb1 - reinforcement.thickness, y_rb1, reinf_w_tot))

    At, yt, It, Zt = _piecewise_tee_properties(top_strips)
    Ab, yb, Ib, Zb = _piecewise_tee_properties(bot_strips)
    A_web_top = s_top * tw_tot
    A_web_bot = s_bot * tw_tot

    top_tee = TeeSectionProps(
        location="Top Tee",
        stem_height=s_top,
        flange_width=bf,
        flange_thickness=tf,
        web_thickness_total=tw_tot,
        reinf_area_total=reinf_A_tot,
        A=At,
        A_web=A_web_top,
        y_centroid=yt,
        y_outer=0.5 * d,
        y_inner=y_cut_top,
        I_local=It,
        Z_plastic=Zt,
    )
    bot_tee = TeeSectionProps(
        location="Bottom Tee",
        stem_height=s_bot,
        flange_width=bf,
        flange_thickness=tf,
        web_thickness_total=tw_tot,
        reinf_area_total=reinf_A_tot,
        A=Ab,
        A_web=A_web_bot,
        y_centroid=yb,
        y_outer=-0.5 * d,
        y_inner=y_cut_bot,
        I_local=Ib,
        Z_plastic=Zb,
    )

    # Perforated net-section properties & exact primary force distribution
    A_net = At + Ab
    y_net = (At * yt + Ab * yb) / A_net
    I_net = It + At * (yt - y_net) ** 2 + Ib + Ab * (yb - y_net) ** 2

    N_f, V_f, M_f = float(N), float(V), float(M)
    M_net = M_f + N_f * y_net

    N_top = At * (N_f / A_net - M_net * (yt - y_net) / I_net)
    N_bot = Ab * (N_f / A_net - M_net * (yb - y_net) / I_net)
    Mp_top = M_net * (It / I_net)
    Mp_bot = M_net * (Ib / I_net)

    # Coupled flexural + Timoshenko shear split over effective Vierendeel length
    a_eff = cutout.effective_length
    if a_eff <= 0.0:
        K_top = A_web_top
        K_bot = A_web_bot
    else:
        comp_top = (a_eff ** 3) / (12.0 * E * It) + a_eff / (G * A_web_top)
        comp_bot = (a_eff ** 3) / (12.0 * E * Ib) + a_eff / (G * A_web_bot)
        K_top = 1.0 / comp_top
        K_bot = 1.0 / comp_bot
    V_top = V_f * K_top / (K_top + K_bot)
    V_bot = V_f - V_top

    Mv_top = 0.5 * abs(V_top) * a_eff
    Mv_bot = 0.5 * abs(V_bot) * a_eff

    # Check rows & per-Tee table
    rows: List[dict] = []
    tee_rows: List[dict] = []
    h_bk = cutout.effective_buckling_height
    a_stem = max(a_eff, 0.5 * cutout.length)
    edge_supported = (reinforcement is not None) or (cutout.flange_width_45 is not None)

    for tee, Ni, Vi, Mpi, Mvi, s_bk in (
        (top_tee, N_top, V_top, Mp_top, Mv_top, max(0.5 * hw - (cutout.offset_y + 0.5 * h_bk), s_top)),
        (bot_tee, N_bot, V_bot, Mp_bot, Mv_bot, max(0.5 * hw + (cutout.offset_y - 0.5 * h_bk), s_bot)),
    ):
        tau_i = abs(Vi) / tee.A_web
        sig_inner_prim = Ni / tee.A - Mpi * (tee.y_inner - tee.y_centroid) / tee.I_local
        sig_inner_peak = abs(sig_inner_prim) + Mvi * abs(tee.y_inner - tee.y_centroid) / tee.I_local
        sig_outer_prim = Ni / tee.A - Mpi * (tee.y_outer - tee.y_centroid) / tee.I_local
        sig_outer_peak = abs(sig_outer_prim) + Mvi * abs(tee.y_outer - tee.y_centroid) / tee.I_local
        vm_peak = max(float(np.sqrt(sig_inner_peak ** 2 + 3.0 * tau_i ** 2)), sig_outer_peak)

        # Tee-stem local compression buckling
        alpha_stem = a_stem / s_bk
        if edge_supported:
            k_c = 4.00 if alpha_stem >= 1.0 else float((alpha_stem + 1.0 / alpha_stem) ** 2)
        else:
            base_kc = 0.425 if restraint == "simply_supported" else 1.277
            k_c = float(base_kc + (s_bk / a_stem) ** 2)
        F_ccr_e = k_c * (np.pi ** 2 * E) / (12.0 * (1.0 - nu ** 2)) * (tw / s_bk) ** 2
        F_ccr = _johnson_plasticity(F_ccr_e, F_cy_eff)
        sig_comp_edge = max(0.0, -sig_inner_prim + Mvi * abs(tee.y_inner - tee.y_centroid) / tee.I_local)
        d_stem_bk = fac.k_buckling * sig_comp_edge
        sf_bk, mos_bk = _sf_and_mos(F_ccr, d_stem_bk)

        tee_rows.append(
            {
                "Tee": tee.location,
                "Stem_h": tee.stem_height,
                "N_Tee": Ni,
                "V_Tee": Vi,
                "M_prim": Mpi,
                "M_vier": Mvi,
                "Tau_avg": tau_i,
                "VM_corner": vm_peak,
                "F_ccr_stem": F_ccr,
                "SF_stem_bk": sf_bk,
            }
        )

        # 1. Net-section shear yield (limit) & rupture (ultimate)
        if F_sy_eff is not None:
            d_sy = fac.k_yield * tau_i
            sf_sy, mos_sy = _sf_and_mos(F_sy_eff, d_sy)
            rows.append(
                {
                    "Check": f"{tee.location} shear yield (limit)",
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
            d_su = fac.k_ult * tau_i
            sf_su, mos_su = _sf_and_mos(F_su_eff, d_su)
            rows.append(
                {
                    "Check": f"{tee.location} shear rupture (ultimate)",
                    "Demand": d_su,
                    "Capacity": F_su_eff,
                    "Unit": u.stress,
                    "Basis": "ultimate",
                    "SF": sf_su,
                    "MoS": mos_su,
                    "Status": _status_from_mos(mos_su),
                }
            )

        # 2. Corner von Mises yield (limit)
        if F_ty is not None:
            d_vm = fac.k_yield * vm_peak
            sf_vm, mos_vm = _sf_and_mos(F_ty, d_vm)
            rows.append(
                {
                    "Check": f"{tee.location} Vierendeel corner von Mises (limit)",
                    "Demand": d_vm,
                    "Capacity": F_ty,
                    "Unit": u.stress,
                    "Basis": "limit",
                    "SF": sf_vm,
                    "MoS": mos_vm,
                    "Status": _status_from_mos(mos_vm),
                }
            )

        # 3. Ultimate plastic Vierendeel M-V-N cubic interaction (Darwin / AISC DG2)
        F_n_cap = F_tu if F_tu is not None else F_ty
        F_v_cap = F_su_eff if F_su_eff is not None else F_sy_eff
        if F_n_cap is not None and F_v_cap is not None:
            N_cap = F_n_cap * tee.A
            M_cap = F_n_cap * tee.Z_plastic
            V_cap = F_v_cap * tee.A_web
            R_mn = fac.k_ult * (abs(Ni) / N_cap + (abs(Mpi) + Mvi) / M_cap)
            R_v = fac.k_ult * abs(Vi) / V_cap
            if R_mn == 0.0 and R_v == 0.0:
                sf_pl, mos_pl = float("inf"), float("inf")
            else:
                util_pl = float((R_mn ** 3 + R_v ** 3) ** (1.0 / 3.0))
                sf_pl = float(1.0 / util_pl)
                mos_pl = float(sf_pl - 1.0)
            rows.append(
                {
                    "Check": f"{tee.location} plastic Vierendeel M-V-N (ultimate)",
                    "Demand": 0.0 if np.isinf(sf_pl) else float(1.0 / sf_pl),
                    "Capacity": 1.0,
                    "Unit": "ratio",
                    "Basis": "ultimate",
                    "SF": sf_pl,
                    "MoS": mos_pl,
                    "Status": _status_from_mos(mos_pl),
                }
            )

        # 4. Tee-stem local compression buckling
        rows.append(
            {
                "Check": f"{tee.location} stem local buckling ({fac.buckling_basis})",
                "Demand": d_stem_bk,
                "Capacity": F_ccr,
                "Unit": u.stress,
                "Basis": fac.buckling_basis,
                "SF": sf_bk,
                "MoS": mos_bk,
                "Status": _status_from_mos(mos_bk),
            }
        )

    # 5. Elastic hole stress-concentration (Kt) screening (gross-section basis)
    if cutout.shape == "circular":
        lam = min(0.95, cutout.height / hw)
        kt_net = 2.0 + 0.284 * (1.0 - lam) - 0.600 * (1.0 - lam) ** 2 + 1.316 * (1.0 - lam) ** 3
        Kt_n = float(kt_net / (1.0 - lam))
        Kt_s = 4.0
    elif cutout.corner_radius > 0.0:
        rc = cutout.corner_radius
        Kt_n = float(1.0 + 2.0 * np.sqrt(0.5 * cutout.height / rc))
        Kt_s = float(2.0 + 2.0 * np.sqrt((a_eff + cutout.height) / (4.0 * rc)))
    else:
        Kt_n = float("inf")
        Kt_s = float("inf")

    sig_nom = max(
        abs(N_f / A_gross - M_f * y_cut_top / I_gross),
        abs(N_f / A_gross - M_f * y_cut_bot / I_gross),
    )
    tau_nom = abs(V_f) / (tw_tot * hw)
    sigma_kt_peak = float(Kt_n * sig_nom + Kt_s * tau_nom) if np.isfinite(Kt_n) else float("inf")
    sigma_kt_limit = float(fac.k_yield * sigma_kt_peak) if np.isfinite(sigma_kt_peak) else float("inf")
    kt_info = {
        "Kt_normal": Kt_n,
        "Kt_shear": Kt_s,
        "sigma_peak_limit": sigma_kt_limit,
    }

    if F_ty is not None:
        if check_kt_yield:
            if np.isfinite(sigma_kt_limit):
                sf_kt, mos_kt = _sf_and_mos(F_ty, sigma_kt_limit)
            else:
                sf_kt, mos_kt = (float("inf"), float("inf")) if (sig_nom == 0.0 and tau_nom == 0.0) else (0.0, -1.0)
            rows.append(
                {
                    "Check": "Hole periphery elastic Kt yield (limit)",
                    "Demand": sigma_kt_limit,
                    "Capacity": F_ty,
                    "Unit": u.stress,
                    "Basis": "limit",
                    "SF": sf_kt,
                    "MoS": mos_kt,
                    "Status": _status_from_mos(mos_kt),
                }
            )
        elif np.isfinite(sigma_kt_limit) and sigma_kt_limit > F_ty:
            messages.append(
                f"Elastic Kt periphery peak stress ({sigma_kt_limit:.1f} {u.stress}) exceeds "
                f"F_ty ({F_ty:.1f} {u.stress}); screen for local yielding/fatigue."
            )

    # 6. Adjacent web-post shear & buckling + Bruhn §C10.18 flanged lightening hole
    if cutout.center_spacing is not None:
        sp = cutout.center_spacing
        c_post = sp - cutout.length
        d_tees = top_tee.y_centroid - bot_tee.y_centroid
        V_post = abs(V_f) * sp / d_tees
        tau_post = V_post / (tw_tot * c_post)

        if F_sy_eff is not None:
            d_py = fac.k_yield * tau_post
            sf_py, mos_py = _sf_and_mos(F_sy_eff, d_py)
            rows.append(
                {
                    "Check": "Web-post horizontal shear yield (limit)",
                    "Demand": d_py,
                    "Capacity": F_sy_eff,
                    "Unit": u.stress,
                    "Basis": "limit",
                    "SF": sf_py,
                    "MoS": mos_py,
                    "Status": _status_from_mos(mos_py),
                }
            )
        if F_su_eff is not None:
            d_pu = fac.k_ult * tau_post
            sf_pu, mos_pu = _sf_and_mos(F_su_eff, d_pu)
            rows.append(
                {
                    "Check": "Web-post horizontal shear rupture (ultimate)",
                    "Demand": d_pu,
                    "Capacity": F_su_eff,
                    "Unit": u.stress,
                    "Basis": "ultimate",
                    "SF": sf_pu,
                    "MoS": mos_pu,
                    "Status": _status_from_mos(mos_pu),
                }
            )

        # Web-post shear buckling (panel c_post x h_0, 4-edge SS)
        alpha_p = c_post / cutout.height
        k_sp = float(5.34 + 4.0 / (alpha_p ** 2) if alpha_p >= 1.0 else 4.0 + 5.34 / (alpha_p ** 2))
        tau_post_cr_e = k_sp * (np.pi ** 2 * E) / (12.0 * (1.0 - nu ** 2)) * (tw / cutout.height) ** 2
        tau_post_cr = _johnson_plasticity(tau_post_cr_e, F_sy_eff)
        d_pbk = fac.k_buckling * tau_post
        sf_pbk, mos_pbk = _sf_and_mos(tau_post_cr, d_pbk)
        rows.append(
            {
                "Check": f"Web-post shear buckling ({fac.buckling_basis})",
                "Demand": d_pbk,
                "Capacity": tau_post_cr,
                "Unit": u.stress,
                "Basis": fac.buckling_basis,
                "SF": sf_pbk,
                "MoS": mos_pbk,
                "Status": _status_from_mos(mos_pbk),
            }
        )

        # Bruhn Ch. C10 §C10.18 Eq. (C10.18) — Kuhn NACA ARR L-323 flanged circular hole
        if cutout.shape == "circular" and cutout.flange_width_45 is not None:
            D = cutout.height
            B = cutout.flange_width_45
            C_prime = max(0.0, c_post - 2.0 * B)
            k_kuhn = max(0.10, 0.85 - 0.0006 * (hw / tw))
            base_c = (np.pi ** 2 * E) / (12.0 * (1.0 - nu ** 2)) * 8.98
            f_sh = _johnson_plasticity(base_c * (tw / hw) ** 2, F_sy_eff)
            f_sc = _johnson_plasticity(base_c * (tw / c_post) ** 2, F_sy_eff)
            q_all = k_kuhn * tw * (f_sh * (1.0 - (D / hw) ** 2) + f_sc * np.sqrt(D / hw)) * (C_prime / sp)
            V_all_kuhn = n_webs * q_all * hw
            d_kuhn = fac.k_ult * abs(V_f)
            sf_k, mos_k = _sf_and_mos(V_all_kuhn, d_kuhn)
            rows.append(
                {
                    "Check": "Flanged lightening-hole shear collapse (Bruhn C10.18, ultimate)",
                    "Demand": d_kuhn,
                    "Capacity": V_all_kuhn,
                    "Unit": u.force,
                    "Basis": "ultimate",
                    "SF": sf_k,
                    "MoS": mos_k,
                    "Status": _status_from_mos(mos_k),
                }
            )
            if abs(N_f) > 1e-9 or abs(M_f) > 1e-9:
                messages.append(
                    "Bruhn Eq. (C10.18) is derived for pure shear webs; coexisting N/M are checked "
                    "by the Vierendeel Tee modes."
                )

    return WebCutoutResult(
        section_name=sec_name,
        material_name=getattr(mat_u, "name", "Material"),
        cutout=cutout,
        reinforcement=reinforcement,
        units=u,
        factors=fac,
        edge_restraint=restraint,
        total_height=d,
        clear_web_height=hw,
        flange_width=bf,
        flange_thickness=tf,
        web_thickness=tw,
        n_webs=n_webs,
        N=N_f,
        V=V_f,
        M=M_f,
        top_tee=top_tee,
        bot_tee=bot_tee,
        A_net=A_net,
        y_net=y_net,
        I_net=I_net,
        N_top=N_top,
        N_bot=N_bot,
        V_top=V_top,
        V_bot=V_bot,
        Mp_top=Mp_top,
        Mp_bot=Mp_bot,
        Mv_top=Mv_top,
        Mv_bot=Mv_bot,
        kt_info=kt_info,
        tee_table=pd.DataFrame(tee_rows),
        summary_table=pd.DataFrame(rows),
        messages=messages,
    )

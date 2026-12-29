"""
isat.core
=========
Domain-agnostic structural engineering primitives shared across ISAT solvers
and downstream detail checks:
- Unit systems and conversions (``units``)
- Isotropic and composite materials (``materials``, ``composites``)
- Thin-walled and solid cross-sections + AISC library (``cross_sections``)
- Failure criteria (``failure_criteria``)
- Shared plotting style & smart unit scaling (``plot_style``)
- Inter-module data contracts (``contracts``)
"""

from .composites import Laminate, Ply
from .contracts import CheckResult, DetailCheck, PlanarLoad, SectionState
from .cross_sections import (
    AISC_W_SHAPES,
    BoxSection,
    CChannelSection,
    CircularSection,
    CrossSection,
    HollowCircularSection,
    IBeamSection,
    LSection,
    RectangularSection,
    SectionProperties,
    TBeamSection,
    box,
    c_channel,
    circular,
    get_aisc_section,
    hollow_circular,
    i_beam,
    l_section,
    rectangular,
    t_beam,
)
from .failure_criteria import (
    FailureCriterion,
    MaximumStrainCriterion,
    MaximumStressCriterion,
    MaxPrincipalStressCriterion,
    TrescaCriterion,
    TsaiHillCriterion,
    TsaiWuCriterion,
    VonMisesCriterion,
)
from .materials import MATERIAL_LIBRARY, Material, get_material
from .plot_style import DEFAULT_STYLE, PlotStyle, smart_units
from .units import (
    IMPERIAL_FT_LBF,
    IMPERIAL_IN_KIP,
    IMPERIAL_IN_LBF,
    SI_M,
    SI_MM,
    UNIT_SYSTEMS,
    UnitSystem,
    convert_units,
    get_unit_system,
)

__all__ = [
    # Units
    "UnitSystem",
    "get_unit_system",
    "convert_units",
    "UNIT_SYSTEMS",
    "SI_MM",
    "SI_M",
    "IMPERIAL_IN_LBF",
    "IMPERIAL_IN_KIP",
    "IMPERIAL_FT_LBF",
    # Materials & Composites
    "Material",
    "get_material",
    "MATERIAL_LIBRARY",
    "Ply",
    "Laminate",
    # Cross-sections
    "CrossSection",
    "SectionProperties",
    "RectangularSection",
    "CircularSection",
    "IBeamSection",
    "BoxSection",
    "TBeamSection",
    "CChannelSection",
    "HollowCircularSection",
    "LSection",
    "rectangular",
    "circular",
    "i_beam",
    "box",
    "t_beam",
    "c_channel",
    "hollow_circular",
    "l_section",
    "AISC_W_SHAPES",
    "get_aisc_section",
    # Failure Criteria
    "FailureCriterion",
    "VonMisesCriterion",
    "TrescaCriterion",
    "MaxPrincipalStressCriterion",
    "MaximumStressCriterion",
    "TsaiHillCriterion",
    "TsaiWuCriterion",
    "MaximumStrainCriterion",
    # Plot Style
    "PlotStyle",
    "DEFAULT_STYLE",
    "smart_units",
    # Contracts
    "PlanarLoad",
    "SectionState",
    "CheckResult",
    "DetailCheck",
]

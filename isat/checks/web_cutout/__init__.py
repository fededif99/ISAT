"""
isat.checks.web_cutout
======================
Perforated web analysis: circular, rectangular (with corner radius), and slot
openings with Vierendeel Tee mechanics, elastic ``K_t`` screening, Tee-stem and
web-post buckling, optional horizontal reinforcement, and Bruhn Ch. C10 §C10.18
(Kuhn NACA ARR L-323) 45°-flanged circular lightening-hole collapse checks.
"""

from .beam_bridge import WebCutoutCheck, WebCutoutSpanResult, check_beam_web_cutout
from .cutout import (
    CutoutDesignFactors,
    CutoutGeometry,
    CutoutReinforcement,
    TeeSectionProps,
    WebCutoutResult,
    analyze_web_cutout,
)
from .plotting import plot_web_cutout

__all__ = [
    "CutoutDesignFactors",
    "CutoutGeometry",
    "CutoutReinforcement",
    "TeeSectionProps",
    "WebCutoutResult",
    "WebCutoutSpanResult",
    "analyze_web_cutout",
    "plot_web_cutout",
    "check_beam_web_cutout",
    "WebCutoutCheck",
]

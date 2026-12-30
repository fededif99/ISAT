"""Backward-compatible ``bolt_analysis`` namespace backed by ``isat.checks.bolt_group``."""

import importlib
import sys

from isat.checks.bolt_group import (
    FASTENER_MATERIALS,
    KSI,
    BoltJointCheck,
    BoltLoads,
    BoltPattern,
    DesignFactors,
    Fastener,
    JointLoad,
    JointResult,
    Plate,
    analyze_joint,
    check_beam_splice,
    check_beam_support,
    distribute_loads,
    distribute_shear,
    get_fastener_material,
    interaction_factor,
    load_from_beam_cut,
    load_from_beam_reaction,
    plot_joint,
)

__all__ = [
    "BoltPattern",
    "JointLoad",
    "BoltLoads",
    "distribute_loads",
    "distribute_shear",
    "Fastener",
    "Plate",
    "FASTENER_MATERIALS",
    "KSI",
    "get_fastener_material",
    "DesignFactors",
    "JointResult",
    "analyze_joint",
    "interaction_factor",
    "plot_joint",
    "load_from_beam_reaction",
    "load_from_beam_cut",
    "check_beam_support",
    "check_beam_splice",
    "BoltJointCheck",
]

_SUBMODULE_ALIASES = {
    "beam_bridge": "isat.checks.bolt_group.beam_bridge",
    "beam_fea_integration": "isat.checks.bolt_group.beam_bridge",
    "distribution": "isat.checks.bolt_group.distribution",
    "fasteners": "isat.checks.bolt_group.fasteners",
    "joint": "isat.checks.bolt_group.joint",
    "loads": "isat.checks.bolt_group.loads",
    "pattern": "isat.checks.bolt_group.pattern",
    "plotting": "isat.checks.bolt_group.plotting",
}

for _alias, _target in _SUBMODULE_ALIASES.items():
    _mod = importlib.import_module(_target)
    sys.modules[f"{__name__}.{_alias}"] = _mod
    globals()[_alias] = _mod

"""
joint.py
========
Bolted-joint strength analysis following classical aerospace practice
(Bruhn Ch. D1; Niu, *Airframe Stress Analysis and Sizing*, Ch. 9; MMPDS Ch. 8).

Checks per fastener
-------------------
* Fastener shear (ultimate):        MS = P_su / (Q * k_ult) - 1
* Fastener tension (ultimate):      MS = P_tu / (P * k_prying * k_ult) - 1
* Combined shear + tension:         R_s^a + R_t^b = 1  (default a=3, b=2;
                                    MIL-HDBK-5 / MMPDS, NASA-STD-5020)
* Plate bearing (ultimate):         MS = F_bru(e/D) d t / (f Q k_ult) - 1
* Plate bearing (yield, limit):     MS = F_bry(e/D) d t / (f Q k_yld) - 1
* Plate shear-out (ultimate):       MS = 2 t (e - d/2) F_su / (f Q k_ult) - 1
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Optional, Sequence, Union

import numpy as np
import pandas as pd

from ...core.contracts import CheckResult
from ...core.units import SI_MM, UnitSystem, get_unit_system
from .distribution import BoltLoads, distribute_loads
from .fasteners import Fastener, Plate
from .loads import JointLoad
from .pattern import BoltPattern


@dataclass(frozen=True)
class DesignFactors:
    """Load factors applied to the input (limit) loads."""

    ultimate: float = 1.5          # ultimate factor of safety (FAR 25.303)
    fitting: float = 1.15          # fitting factor (FAR 25.625)
    yield_factor: float = 1.0      # factor on limit load for yield checks
    prying: float = 1.0            # multiplier on fastener tension for prying
    loads_are_ultimate: bool = False

    def __post_init__(self):
        for k in ("ultimate", "fitting", "yield_factor", "prying"):
            if getattr(self, k) < 1.0:
                raise ValueError(f"DesignFactors.{k} should not be below 1.0.")

    @property
    def k_ult(self) -> float:
        return (1.0 if self.loads_are_ultimate else self.ultimate) * self.fitting

    @property
    def k_yield(self) -> float:
        limit = 1.0 / self.ultimate if self.loads_are_ultimate else 1.0
        return limit * self.yield_factor * self.fitting


def _ms(allowable, applied):
    """Margin of safety, +inf where applied load is zero."""
    allowable = np.broadcast_to(np.asarray(allowable, float), np.shape(applied))
    applied = np.asarray(applied, float)
    out = np.full(applied.shape, np.inf)
    nz = applied > 0
    out[nz] = allowable[nz] / applied[nz] - 1.0
    return out


def interaction_factor(Rs, Rt, a: float = 3.0, b: float = 2.0) -> np.ndarray:
    """Load multiplier k such that (k Rs)^a + (k Rt)^b = 1 (vectorised)."""
    Rs = np.atleast_1d(np.asarray(Rs, float))
    Rt = np.atleast_1d(np.asarray(Rt, float))
    k = np.full(Rs.shape, np.inf)
    m = (Rs > 0) | (Rt > 0)
    if not np.any(m):
        return k
    rs, rt = Rs[m], Rt[m]
    if a == b:
        k[m] = (rs ** a + rt ** a) ** (-1.0 / a)
        return k
    lo = np.zeros_like(rs)
    hi = 1.0 / np.maximum(rs, rt)
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        g = (mid * rs) ** a + (mid * rt) ** b
        hi = np.where(g > 1.0, mid, hi)
        lo = np.where(g > 1.0, lo, mid)
    k[m] = 0.5 * (lo + hi)
    return k


@dataclass
class JointResult:
    pattern: BoltPattern
    load: JointLoad
    fasteners: list[Fastener]
    plates: list[Plate]
    factors: DesignFactors
    bolt_loads: BoltLoads
    table: pd.DataFrame
    summary: pd.DataFrame
    messages: list[str] = field(default_factory=list)
    units: UnitSystem = SI_MM

    @property
    def min_margin(self) -> float:
        return float(self.summary["MS"].min())

    @property
    def min_sf(self) -> float:
        m = self.min_margin
        return float(m + 1.0) if np.isfinite(m) else float("inf")

    @property
    def passed(self) -> bool:
        return self.min_margin >= 0.0

    @property
    def critical(self) -> pd.Series:
        return self.summary.loc[self.summary["MS"].idxmin()]

    def report(self) -> str:
        u = get_unit_system(self.units)
        bl = self.bolt_loads
        f = self.factors
        lines = [
            f"Bolted joint: {self.pattern.name}  ({self.pattern.n} fasteners)",
            f"Load case   : {self.load.name}  [units: {u.name} ({u.length}, {u.force}, {u.stress})]",
            f"Tension distribution: {bl.method}; fastener centroid = ({bl.centroid[0]:.2f}, {bl.centroid[1]:.2f}) {u.length}",
            f"Factors     : ultimate {f.ultimate}, fitting {f.fitting}, yield {f.yield_factor}, prying {f.prying}"
            f"  (loads are {'ultimate' if f.loads_are_ultimate else 'limit'})",
        ]
        if "C_heel" in bl.info:
            lines.append(f"Heel compression C = {bl.info['C_heel']:.1f} {u.force}")
        lines += [
            "",
            "Per-fastener loads and margins:",
            self.table.to_string(float_format=lambda v: f"{v:10.3g}"),
            "",
            "Summary (minimum margin per failure mode):",
            self.summary.to_string(float_format=lambda v: f"{v:10.3g}"),
            "",
            f"Critical: {self.critical['Check']} at fastener {self.critical['Bolt']}, "
            f"MS = {self.min_margin:+.3f} (SF = {self.min_sf:.3f})  ->  {'PASS' if self.passed else 'FAIL'}",
        ]
        if self.messages:
            lines += ["", "Notes:"] + [f"  - {m}" for m in self.messages]
        return "\n".join(lines)

    def plot(self, ax=None, **kwargs):
        from .plotting import plot_joint
        return plot_joint(self, ax=ax, **kwargs)

    def to_check_result(self, name: Optional[str] = None, location: str = "") -> CheckResult:
        """Convert this :class:`JointResult` into a standardized ISAT :class:`CheckResult`."""
        crit = self.critical
        gov_mode = f"{crit['Check']} @ Bolt {crit['Bolt']}"

        def _plot_hook(output_path: str, dpi: int = 150):
            from .plotting import plot_joint
            plot_joint(self, show_margins=True, output_path=output_path, dpi=dpi)

        return CheckResult(
            name=name or self.pattern.name,
            category="bolt_group",
            governing_mode=gov_mode,
            mos=self.min_margin,
            sf=self.min_sf,
            passed=self.passed,
            location=location,
            units=get_unit_system(self.units),
            summary_table=self.summary.copy(),
            detail_table=self.table.copy(),
            messages=list(self.messages),
            raw_result=self,
            plot_fn=_plot_hook,
        )


def analyze_joint(
    pattern: BoltPattern,
    load: JointLoad,
    fastener: Union[Fastener, Sequence[Fastener]],
    plates: Sequence[Plate] = (),
    method: str = "elastic",
    heel_point: Optional[tuple[float, float]] = None,
    heel_angle_deg: float = 0.0,
    factors: DesignFactors = DesignFactors(),
    interaction_exponents: tuple[float, float] = (3.0, 2.0),
    units: Union[str, UnitSystem, None] = None,
) -> JointResult:
    """Analyse a bolted joint under 3D loading."""
    u = get_unit_system(units if units is not None else getattr(load, "units", "si_mm"))
    if getattr(load, "units", u) != u:
        load = load.to_units(u)

    if pattern._unit_system is not None and get_unit_system(pattern._unit_system) != u:
        pattern = pattern.to_units(u)

    n = pattern.n
    raw_fasteners = [fastener] * n if isinstance(fastener, Fastener) else list(fastener)
    if len(raw_fasteners) != n:
        raise ValueError(f"Got {len(raw_fasteners)} fasteners for a pattern of {n}.")

    fasteners = [
        f.to_units(u) if (f._unit_system is not None and get_unit_system(f._unit_system) != u) else f
        for f in raw_fasteners
    ]
    resolved_plates = [
        p.to_units(u) if (p._unit_system is not None and get_unit_system(p._unit_system) != u) else p
        for p in plates
    ]

    d = np.array([f.d for f in fasteners])
    weights = np.array([f.stiffness_weight for f in fasteners])
    bl = distribute_loads(pattern, weights, load, method, heel_point, heel_angle_deg)
    messages = list(bl.messages)
    if "note" in bl.info:
        messages.append(bl.info["note"])

    k_ult, k_yld = factors.k_ult, factors.k_yield
    Q, P = bl.Q, bl.P * factors.prying
    Q_ult, P_ult = Q * k_ult, P * k_ult

    P_su = np.array([f.shear_allowable for f in fasteners])
    P_tu = np.full(n, np.nan)
    for i, f in enumerate(fasteners):
        try:
            P_tu[i] = f.tension_allowable
        except ValueError:
            if P[i] > 0:
                raise
    a, b = interaction_exponents

    table = pd.DataFrame(
        {
            "x": pattern.x,
            "y": pattern.y,
            "Qx": bl.Qx,
            "Qy": bl.Qy,
            "Q": Q,
            "P": bl.P_signed,
            "Q_ult": Q_ult,
            "P_ult": P_ult,
            "MS_shear": _ms(P_su, Q_ult),
            "MS_tension": np.where(P_ult > 0, _ms(np.nan_to_num(P_tu, nan=1.0), P_ult), np.inf),
        },
        index=pd.Index(pattern.labels, name="Bolt"),
    )
    Rs = Q_ult / P_su
    Rt = np.where(P_ult > 0, P_ult / np.where(np.isnan(P_tu), 1.0, P_tu), 0.0)
    table["MS_combined"] = interaction_factor(Rs, Rt, a, b) - 1.0

    rows = [
        ("Fastener shear", "MS_shear", Q_ult, P_su),
        ("Fastener tension", "MS_tension", P_ult, P_tu),
        (f"Combined (Rs^{a:g} + Rt^{b:g})", "MS_combined", None, None),
    ]

    for p in resolved_plates:
        Qp = Q * p.load_fraction
        Fbru = np.empty(n)
        for i, di in enumerate(d):
            Fbru[i], msg = p.bearing_ultimate(di)
            if msg and f"{p.name}: {msg}" not in messages:
                messages.append(f"{p.name}: {msg}")
        allow = Fbru * d * p.t
        col = f"MS_bearing[{p.name}]"
        table[col] = _ms(allow, Qp * k_ult)
        rows.append((f"Bearing ult - {p.name}", col, Qp * k_ult, allow))

        Fbry = [p.bearing_yield(di)[0] for di in d]
        if Fbry[0] is not None:
            allow_y = np.array(Fbry) * d * p.t
            col = f"MS_bearing_yield[{p.name}]"
            table[col] = _ms(allow_y, Qp * k_yld)
            rows.append((f"Bearing yield - {p.name}", col, Qp * k_yld, allow_y))

        if p.edge_distance is not None and p.F_su is not None:
            so = np.array([p.shear_out_allowable(di) for di in d])
            col = f"MS_shear_out[{p.name}]"
            table[col] = _ms(so, Qp * k_ult)
            rows.append((f"Shear-out - {p.name}", col, Qp * k_ult, so))
            messages.append(
                f"{p.name}: shear-out uses the minimum edge distance for all fasteners "
                "and assumes the load acts towards that edge (conservative)."
            )
        if p.edge_distance is None:
            messages.append(
                f"{p.name}: no edge distance given; e/D = 1.5 bearing values used and "
                "shear-out not checked."
            )

    summ = []
    for name, col, applied, allow in rows:
        ms = table[col].to_numpy()
        i = int(np.argmin(ms))
        summ.append(
            {
                "Check": name,
                "Bolt": pattern.labels[i],
                "Applied": np.nan if applied is None else float(applied[i]),
                "Allowable": np.nan if allow is None else float(allow[i]),
                "MS": float(ms[i]),
            }
        )
    summary = pd.DataFrame(summ)

    if factors.prying == 1.0 and np.any(P > 0) and bl.method.startswith("heel"):
        messages.append(
            "Prying not included (prying factor = 1.0). Check flange bending / prying "
            "for tension fittings (Bruhn D1, Niu Ch. 9) and set DesignFactors.prying."
        )

    return JointResult(pattern, load, fasteners, resolved_plates, factors, bl, table, summary, messages, units=u)

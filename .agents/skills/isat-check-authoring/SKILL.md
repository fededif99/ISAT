---
name: isat-check-authoring
description: >-
  Blueprint and conventions for designing, implementing, plotting, and verifying
  downstream structural detail and connection check modules under isat.checks
  (such as bolt_group, web_buckling, and web_cutout) with both standalone and
  BeamSolver-attached execution. Use this skill whenever creating a new check
  module, extending an existing check, or auditing cross-module consistency.
---

# ISAT Check-Module Authoring Skill

Follow this blueprint when building any new downstream structural check module under `isat/checks/<module_name>/` (e.g., Phase 3 `web_buckling` and `web_cutout`, or future lug/bearing/weld checks). Always respect the always-on invariants in [AGENTS.md](../../../AGENTS.md).

---

## 1. Standard Subpackage Layout

Mirror `isat/checks/bolt_group/` so every check module feels identical:

```text
isat/checks/<module_name>/
├── __init__.py       # Public exports and __all__
├── <domain>.py       # Frozen input/result dataclasses + pure analyze_<domain>() solver
├── plotting.py       # plot_<domain>(result, ax=None, style=DEFAULT_STYLE)
└── beam_bridge.py    # check_beam_<domain>() helper + <Domain>Check(DetailCheck)
```

Split `<domain>.py` into focused files only when justified (e.g., `pattern.py`, `fasteners.py`, `distribution.py`, `joint.py` in `bolt_group`).

**Rules:**
- Never import another `isat.checks.*` sibling module.
- Never import `isat.beam` inside `<domain>.py` or `plotting.py`; only `beam_bridge.py` interacts with `BeamSolver` (and even there, prefer `solver.get_section_state()` / `solver.get_joint_load()` duck typing).
- Always keep the module runnable **standalone** without creating a `Mesh` or `BeamSolver`.

---

## 2. Exact `CrossSection` (`state.parent_section`) Geometry Reference

When a spanwise check inspects `state = solver.get_section_state(position, side=...)`, extract exact geometric dimensions from `state.parent_section` (`isat/core/cross_sections.py`). Attribute names differ slightly between classes—use this exact table:

| Class | Exact Attributes | Web Count & Clear Web Height (`hw`) |
| --- | --- | --- |
| `IBeamSection` | `total_height`, `flange_width`, `web_thickness`, `flange_thickness` | 1 web; `hw = total_height - 2 * flange_thickness` |
| `CChannelSection` | `height` *(not `total_height`)*, `flange_width`, `web_thickness`, `flange_thickness` | 1 web; `hw = height - 2 * flange_thickness` |
| `BoxSection` | `height`, `width`, `thickness` | 2 webs; `hw = height - 2 * thickness`, single-wall `t_w = thickness`, total shear web `2 * thickness` |
| `TBeamSection` | `total_height`, `flange_width`, `flange_thickness`, `web_height`, `web_thickness` | 1 web (free bottom edge); `hw = web_height` |
| `LSection` | `leg_length_vertical`, `leg_length_horizontal`, `thickness` | 1 vertical leg; `hw = leg_length_vertical - thickness` |
| `RectangularSection` | `width`, `height` | Solid (no separate flanges/web) |
| `CircularSection` | `diameter` | Solid circular (no web) |
| `HollowCircularSection` | `outer_diameter`, `inner_diameter`, `thickness` | Tubular wall (no flat web) |

- Always guard unsupported profiles with an explicit `TypeError` or `ValueError` stating which `CrossSection` types are accepted.
- For composite/orthotropic laminates or `SectionProperties` without `parent_section`, fail loudly rather than guessing dimensions from `sqrt(A)`.

---

## 3. Domain Result & `to_check_result()` Contract

Every `<Domain>Result` returned by `analyze_<domain>(..., units="si_mm")` should expose:
- `units: UnitSystem` (resolved via `get_unit_system(units)`)
- `governing_mode: str`
- `min_sf: float` and `min_margin: float` (`min_margin = min_sf - 1.0`)
- `summary_table: pd.DataFrame` (one row per failure mode)
- `detail_table: Optional[pd.DataFrame]` (optional per-panel, per-tee, or per-bolt breakdown)
- `messages: List[str]` (non-fatal engineering warnings/notes)
- `to_check_result(self, name: str, location: str = "") -> CheckResult`

Implement `plot_fn` using `isat.core.plot_style` and close the figure so batch report generation never leaks Matplotlib memory:

```python
import matplotlib.pyplot as plt
from ...core.contracts import CheckResult
from ...core.plot_style import DEFAULT_STYLE

def to_check_result(self, name: str, location: str = "") -> CheckResult:
    def _save_plot(output_path: str, dpi: int = 150) -> None:
        fig = plot_domain(self, style=DEFAULT_STYLE)
        fig.savefig(output_path, dpi=dpi, bbox_inches="tight")
        plt.close(fig)

    return CheckResult(
        name=name,
        category="<module_name>",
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
```

---

## 4. `DetailCheck` Attachment & Package Wiring

1. **In `beam_bridge.py`**, implement:
   - A functional helper `check_beam_<domain>(solver, ...)` that calls:
     - `solver.get_section_state(position, side=side)` for spanwise checks (`web_buckling`, `web_cutout`), **or**
     - `solver.get_joint_load(node, frame=frame, eccentricity=eccentricity)` for support/reaction checks (`bolt_group`).
   - A `@dataclass class <Domain>Check(DetailCheck)` with `category: str = field(default="<module_name>", init=False)` whose `evaluate(self, solver) -> CheckResult` calls `check_beam_<domain>(...)` and returns `result.to_check_result(name=self.name, location=...)`.
2. **Export public symbols** from:
   - `isat/checks/<module_name>/__init__.py`
   - `isat/checks/__init__.py` (and remove the `*(Roadmap)*` note for the completed module)
   - `isat/__init__.py` (`__all__`)
3. **Never touch `beam_fea/` or `bolt_analysis/`**—new checks live exclusively under `isat.checks`.

Once registered, `solver.attach_check(<Domain>Check(...))` automatically runs on `solve_static()`, folds into `solve_batch()` envelopes (`min_check_sf`, `min_check_mos`, `system_sf`, `governing_check`), and embeds tables + figures into `generate_report()` and `generate_batch_report()`.

---

## 5. Mandatory 3-Tier Verification (`tests/test_<module_name>.py`)

1. **Tier 1 — Analytical / Code Benchmark**:
   Compare computed critical stresses, capacities, and governing modes against closed-form textbook or standard values (e.g., Bruhn, Niu, MMPDS, AISC 360 / Design Guide 2, Eurocode 3).
2. **Tier 2 — Cross-Unit Invariance**:
   Parametrize the identical physical model across at least 4 unit presets:
   ```python
   @pytest.mark.parametrize("unit_name", ["si_mm", "si_m", "imperial_in_lbf", "imperial_in_kip"])
   def test_cross_unit_invariance(unit_name):
       ...
       assert np.isclose(res.sf, ref_sf, rtol=1e-6, atol=1e-8)
       assert np.isclose(res.mos, ref_mos, rtol=1e-6, atol=1e-8)
   ```
   (Include `imperial_ft_lbf` as well when length-heavy formulas or gravity constants are involved.)
3. **Tier 3 — `BeamSolver` Lifecycle & Report Integration**:
   Attach the check via `solver.attach_check(...)` and verify:
   - `solver.solve_static()` populates `solver.last_check_results` with a `CheckResult`.
   - `solver.solve_batch()` populates `min_check_sf`, `system_sf`, and `governing_check`.
   - `solver.generate_report(str(tmp_path / "report.md"))` embeds the check section and saves a `detail_check_01_*.png` figure.
   - `solver.generate_batch_report(str(tmp_path / "batch.md"))` runs cleanly and includes envelope check columns.

---

## 6. Verification Commands

Run after implementing or editing any check module:

```powershell
pytest tests/ -v
flake8 . --count --select=E9,F63,F7,F82 --show-source --statistics
```

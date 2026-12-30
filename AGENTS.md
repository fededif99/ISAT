# ISAT — Always-On Workspace Rules

These invariants apply across every module, check, test, and script in **ISAT (Integrated Structural Analysis Toolkit)**. Keep all new code and Phase 3+ expansions (`web_buckling`, `web_cutout`, etc.) strictly compliant so modules share identical physics, units, and contracts.

## 1. Hub-and-Spoke Package Boundaries

- **`isat.core`**: Domain-agnostic engineering primitives (`units`, `materials`, `cross_sections`, `composites`, `failure_criteria`, `plot_style`, `contracts`). Must **never** import from `isat.beam` or `isat.checks`.
- **`isat.beam`**: 1D/2D planar Euler-Bernoulli and Timoshenko FEA solver, internal force/stress recovery, batch runner, and Markdown report generators. Communicates with downstream checks strictly through `isat.core.contracts` (`PlanarLoad`, `SectionState`, `CheckResult`, `DetailCheck`).
- **`isat.checks.<module>`**: Modular downstream connection and detail checks (`bolt_group`, `web_buckling`, and planned `web_cutout`). Modules under `isat.checks` must not import from one another, and each must work both **standalone** and **attached** to `BeamSolver`.
- **`beam_fea/` and `bolt_analysis/`**: Backward-compatibility shim packages (`__init__.py` only). Never add new logic or per-file stub modules here.

## 2. Sign, Axis & Reaction Conventions

- **Local Beam Coordinates (`isat.beam` & `SectionState`)**:
  - `+X`: element longitudinal axis from Node 1 → Node 2 (`N > 0` axial tension).
  - `+Y`: upward transverse axis (`V > 0` upward shear on the negative-x face).
  - `+Z`: out-of-plane axis (`M > 0` CCW / sagging, bottom fiber `y < 0` in tension).
- **Support Reactions vs. Applied Joint Actions**:
  - `solver.reactions` holds forces exerted *by the support on the beam*.
  - Actions acting *on* a connection/support must be extracted with `solver.get_joint_load(node, frame=..., eccentricity=...)`, which applies the reaction sign flip, optional frame rotation, and moment transfer `Mz + (rx * Fy - ry * Fx)`.
- **3D Frame Transforms**:
  - Any 2D-to-3D coordinate mapping (e.g., beam axes to bolt-group plane) must use an explicit right-handed rotation matrix `R` verified with `np.isclose(np.linalg.det(R), 1.0)`.

## 3. Safety Factor (`sf`), Margin of Safety (`mos`) & Design Factors

Standardize all check outputs on `isat.core.contracts.CheckResult`:
- `sf = capacity / factored_demand` (`float("inf")` when demand is zero).
- `mos = sf - 1.0` (`float("inf")` when `sf` is infinite).
- `passed = (mos >= 0.0)`.
- `utilization = 0.0` when `np.isinf(sf)`, `float("inf")` when `sf <= 0.0`, else `1.0 / sf`.
- Never mix limit and ultimate demands silently. Apply load, ultimate, fitting, or material factors explicitly (e.g., via `DesignFactors`) without double-factoring.

## 4. Strict 5-Preset Multi-Unit Invariance

- All solvers, helpers, and `isat.checks.*` modules must accept `units: Union[str, UnitSystem] = SI_MM` and support all 5 presets: `si_mm`, `si_m`, `imperial_in_lbf`, `imperial_in_kip`, and `imperial_ft_lbf`.
- Identical physical models expressed in different unit systems must yield identical dimensionless `sf`, `mos`, `utilization`, and `passed`.
- Never hardcode dimensional constants (`mm`, `MPa`, `ksi`, `N`, `9806.65`, etc.) inside equations; scale through `UnitSystem` (`length_from_mm`, `force_from_N`, `stress_from_MPa`, `gravity`).

## 5. Exact Station Queries & `parent_section` Geometry

- Always query spanwise internal demands with `solver.get_section_state(position, side="left" | "right" | "max")` (exact `ConsistentRecoveryStrategy` evaluation). Never use `np.interp` across sampled arrays, which smears point-load and concentrated-moment discontinuities.
- Read thin-walled section geometry (web/flange thicknesses and heights) from `state.parent_section` (the underlying `CrossSection` instance). Raise a clear `TypeError` or `ValueError` if an unsupported profile (e.g., solid `CircularSection` for a web check) is provided.

## 6. Plotting, Reporting & Verification Gate

- Diagnostic figures (`CheckResult.plot_fn`) must use `isat.core.plot_style` (`PlotStyle`, `DEFAULT_STYLE`, `smart_units()`) and call `plt.close(fig)` after saving to disk.
- Every new check module under `isat.checks.<module>` must include `tests/test_<module>.py` covering:
  1. Closed-form textbook/code benchmark verification.
  2. `@pytest.mark.parametrize` cross-unit invariance across SI and Imperial presets.
  3. End-to-end `BeamSolver` integration (`attach_check`, `solve_static`, `solve_batch`, `generate_report`, `generate_batch_report`).
- Use `isat` (not legacy `beam_fea` / `bolt_analysis`) in all new code, tests, examples, and scripts.

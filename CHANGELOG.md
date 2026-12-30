# Changelog

All notable changes to **ISAT (Integrated Structural Analysis Toolkit)** are documented in this file.

## [v0.2.0] - 2026-12-30

### Added — Phase 3A: `isat.checks.web_buckling`

- **Flat-web stability (Bruhn Ch. C5 / NACA TN 3781)**:
  - Shear, in-plane bending, and uniform compression buckling coefficients (`shear_buckling_coeff`, `bending_buckling_coeff`, `compression_buckling_coeff`) for `simply_supported`, `clamped_flanges`, and `clamped` edges, plus free-edge stems.
  - `buckling_interaction_sf(method="bruhn_c5")` (default) reproducing Bruhn §C5.9 (`Rc + Rb^1.75 = 1`), §C5.10 (`Rb^2 + Rs^2 = 1`), and §C5.11 (`Rc + Rs^2 = 1`) exactly, with a smooth interpolating surface for combined `(Rc, Rb, Rs)`; `polynomial` and `conservative_linear_normal` alternatives.
  - Plasticity knockdown via `apply_plasticity` (`johnson`, `elastic_cutoff`, `aisc`, `none`).
- **Strength & local checks**: web shear yield (limit), shear rupture (ultimate), web-toe von Mises yield, optional post-buckling tension-field capacity (`allow_post_buckling=True`, `a/h_w <= 3`), and concentrated-load web local yielding & crippling (`BearingLoad`).
- **Factors**: `WebDesignFactors` with explicit `ultimate`, `yield_factor`, `fitting`, `loads_are_ultimate`, and `buckling_basis` (`"ultimate"` or `"limit"`).
- **Profiles**: `IBeamSection` (incl. AISC W-shapes), `CChannelSection`, `BoxSection` (2 webs), `TBeamSection`, `LSection`; non-webbed profiles raise `TypeError`.
- **BeamSolver integration**: `check_beam_web_buckling()` and attachable `WebBucklingCheck(DetailCheck)` with three modes — single station, stiffener-bounded bays, and full-span envelope scan — with optional auto-detection of concentrated support reactions/point loads (`bearing_length`). Results flow into `solve_batch()` envelopes and Markdown reports with a two-panel diagnostic figure (`plot_web_buckling`).
- **Tests**: `tests/test_web_buckling.py` (closed-form benchmarks, 5-preset unit invariance, BeamSolver/report integration).

### Changed — Repository housekeeping

- Added `AGENTS.md` (always-on project conventions) and `.agents/skills/isat-check-authoring/SKILL.md` (check-module blueprint).
- Collapsed 32 legacy stub files in `beam_fea/` and `bolt_analysis/` into dynamic `sys.modules` aliases in each package `__init__.py` (no API change).
- Consolidated `examples/` to `ex01`–`ex08` using `isat` imports, plus `examples/README.md`; generated outputs stay inside `examples/`.
- Migrated scripts to `isat`, removed broken `tests/benchmark_modal.py`, and moved the modal mass participation check into `tests/test_integration.py`.
- Renumbered `THEORY.md` sections and added a web buckling theory section.

## [v0.1.0] - 2026-12-30

### Added — Unified Hub-and-Spoke Architecture (Phases 1 & 2)

- **Package Structure (`isat`)**:
  - `isat.core`: Shared multi-unit engineering core (`units`, `materials`, `cross_sections`, `composites`, `failure_criteria`, `plot_style`, and new inter-module `contracts`).
  - `isat.beam`: Linear static, modal, and batch 1D/2D planar beam FEA engine (Euler-Bernoulli & Timoshenko) with consistent internal force and 3D stress recovery.
  - `isat.checks.bolt_group`: Aerospace & structural 3D bolted-joint analysis (Bruhn Ch. D1, Niu Ch. 9, MMPDS Ch. 8) supporting circular, rectangular, and arbitrary unsymmetric patterns, elastic & heel-line out-of-plane tension, shear–tension interaction (`R_s^a + R_t^b = 1`), and MMPDS bearing/shear-out checks.
  - Full backward-compatibility shim packages (`beam_fea` and `bolt_analysis`) so existing scripts continue running unchanged.
- **Core Contracts & Exact Beam Bridges (`isat.core.contracts`, `isat.beam`)**:
  - Added `PlanarLoad`, `SectionState`, `CheckResult`, and `DetailCheck` abstract base class.
  - Added `InternalForceEngine.evaluate_station()` and `BeamSolver.get_section_state(position, side='left'|'right'|'max')` for exact single-station `ConsistentRecoveryStrategy` evaluation without grid-interpolation smearing across concentrated load jumps.
  - Added `BeamSolver.get_joint_load(node, frame='global'|'local', eccentricity=...)` for automatic reaction sign-flip, angled-element rotation, and eccentricity moment transfer.
- **Multi-Unit Bolt Group & Automated Reporting (`isat.checks.bolt_group`)**:
  - Added multi-unit support across all 5 unit presets (`si_mm`, `si_m`, `imperial_in_lbf`, `imperial_in_kip`, `imperial_ft_lbf`), imperial `tpi` UN thread stress/minor area support, ASTM A325/A490 structural grades, `Plate.from_material()`, and `PlotStyle` / `smart_units` figure styling.
  - Added `BoltJointCheck(DetailCheck)` attachable via `solver.attach_check(...)` to automatically evaluate support and splice joints during `solve_static()`, `solve_batch()`, `generate_report()`, and `generate_batch_report()`.

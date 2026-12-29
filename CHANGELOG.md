# Changelog

All notable changes to **ISAT (Integrated Structural Analysis Toolkit)** are documented in this file.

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

# ISAT — Integrated Structural Analysis Toolkit

**ISAT** (`isat`) is a unified Python structural engineering package combining a 1D/2D planar **Beam Finite Element Solver** (`isat.beam`) with modular **Connection & Detail Checks** (`isat.checks`) built atop a shared, unit-aware engineering core (`isat.core`).

```text
isat/
├── core/                  # Shared engineering primitives & contracts
│   ├── units.py           # 5 unit presets (si_mm, si_m, imperial_in_lbf, imperial_in_kip, imperial_ft_lbf)
│   ├── materials.py       # 20+ built-in metals & alloys, unit-aware conversion
│   ├── cross_sections.py  # Standard thin-walled/solid profiles & AISC W-shapes
│   ├── composites.py      # Classical Laminate Theory (Ply, Laminate)
│   ├── failure_criteria.py# Von Mises, Tresca, Principal, Tsai-Wu, Tsai-Hill, Max Stress/Strain
│   ├── plot_style.py      # Unified figure styling & smart_units() scaling
│   └── contracts.py       # PlanarLoad, SectionState, CheckResult, DetailCheck
├── beam/                  # Global 1D/2D FEA (Euler-Bernoulli & Timoshenko, static, modal, batch, reports)
└── checks/                # Modular downstream detail & connection checks
    ├── bolt_group/        # 3D bolted-joint checks (Bruhn, Niu, MMPDS) + BoltJointCheck bridge
    ├── web_buckling/      # Flat-web buckling (Bruhn Ch. C5), strength & crippling + WebBucklingCheck bridge
    └── web_cutout/        # Perforated webs, Vierendeel Tees & lightening holes + WebCutoutCheck bridge
```

> **Backward Compatibility:** Legacy `import beam_fea` and `import bolt_analysis` namespaces are bundled as zero-overhead module aliases pointing directly to `isat`.

---

## Key Capabilities

- **Global Beam FEA (`isat.beam`)**:
  - Sparse linear static ($K u = F$) and ARPACK Lanczos modal analysis with lumped mass & participation factors.
  - Euler-Bernoulli and shear-deformable Timoshenko elements (with full rotatory inertia).
  - Statically consistent internal force recovery ($N, V, M$) and 3D cross-section / composite ply stress fields.
  - Exact single-station section queries (`solver.get_section_state(s, side='left'|'right'|'max')`) and support-to-joint action extraction (`solver.get_joint_load(node)`).
- **Bolted Joint & Splice Analysis (`isat.checks.bolt_group`)**:
  - Circular, rectangular, and arbitrary unsymmetric fastener groups (`Ixy != 0`).
  - Direct + torsional in-plane shear and elastic or heel-line out-of-plane tension distribution.
  - Aerospace & structural checks: ISO 898-1 (`pitch`) and ASME B1.1 UN (`tpi`) stress areas, $R_s^a + R_t^b \le 1$ interaction, MMPDS $e/D$ bearing interpolation, and plate shear-out.
  - Works **standalone** with `JointLoad` or **attached** directly to a `BeamSolver` via `BoltJointCheck` (for support reactions or internal beam splices).
- **Web Buckling, Strength & Crippling (`isat.checks.web_buckling`)**:
  - Flat-web shear, bending, and compression buckling (Bruhn Ch. C5 / NACA TN 3781) for `IBeamSection`, `CChannelSection`, `BoxSection` (2 webs), and free-edge `TBeamSection` / `LSection` stems, with `simply_supported`, `clamped_flanges`, and `clamped` edge restraint.
  - Bruhn Ch. C5 combined interaction (`interaction_method="bruhn_c5"`, default) reproducing §C5.9, §C5.10, and §C5.11 exactly, plus `polynomial` and `conservative_linear_normal` options.
  - Johnson-Ostenfeld plasticity knockdown, shear yield / rupture and web-toe von Mises checks, optional post-buckling tension-field capacity, and concentrated-load web local yielding & crippling.
  - Explicit `WebDesignFactors` with `buckling_basis="ultimate"` (no buckling below ultimate) or `"limit"` (no buckling below limit).
  - Attach via `WebBucklingCheck` at a single station, per stiffener bay, or as a full-span envelope scan.
- **Perforated Web & Cutout Analysis (`isat.checks.web_cutout`)**:
  - Supports `circular`, `rectangular` (with corner radius), and `slot` openings (centered or eccentric `offset_y`), optional horizontal reinforcing stiffeners (`CutoutReinforcement`), and adjacent web-post checks (`center_spacing`).
  - Computes exact net-Tee elastic/plastic properties, coupled flexural + Timoshenko shear distribution, Vierendeel corner von Mises & cubic plastic `M-V-N` interaction, Tee-stem local buckling, elastic `K_t` stress-concentration screening, and Bruhn Ch. C10 §C10.18 45°-flanged circular lightening-hole shear collapse.
  - Attach via `WebCutoutCheck` for a single cutout, array of identical holes, or heterogeneous spanwise list (auto-inferring web-post pitch).
- **Unified Batch Runs & Markdown Reports**:
  - Attached `DetailCheck` objects run automatically on every `solve_static()` and `solve_batch()` call, adding governing connection Safety Factors (`SF`) and Margins of Safety (`MoS`) to batch envelopes and embedding diagnostic plots and tables into generated Markdown reports.

---

## Installation

```bash
pip install -e .
```

---

## Quick Start: Unified Beam + Bolted End-Plate & Splice

```python
from isat import (
    BeamSolver, Mesh, BoundaryConditionSet, LoadCase,
    BoltPattern, Fastener, Plate, BoltJointCheck, DesignFactors,
    get_material, i_beam,
)

# 1. Global Beam Model (SI: mm, N, MPa)
mesh = Mesh.from_path([(0, 0), (1500, 0)], elements_per_segment=15)
mat = get_material("aluminum_7075")
sec = i_beam(flange_width=100, total_height=160, web_thickness=8, flange_thickness=12)

solver = BeamSolver(mesh, mat, sec, element_type="timoshenko")

# 2. Attach Downstream Bolted-Joint Checks (Root Support + Midspan Splice)
end_pattern = BoltPattern.rectangular(2, 3, pitch_x=60.0, pitch_y=55.0, centered=True, name="Root End-Plate")
bolt = Fastener.from_material(12.0, "alloy_steel_160ksi", pitch=1.75)
flange_plate = Plate.from_material(mat, t=12.0, edge_distance=24.0, name="7075-T6 End Flange")

solver.attach_check(BoltJointCheck(
    name="Root Support End-Plate",
    node=0,
    pattern=end_pattern,
    fastener=bolt,
    plates=[flange_plate],
    factors=DesignFactors(ultimate=1.5, fitting=1.15),
))

# 3. Solve & Generate Combined Beam + Connection Report
bc = BoundaryConditionSet()
bc.fixed_support(0)

lc = LoadCase("Limit Maneuver Tip Load")
lc.point_load(node=15, fx=12_000.0, fy=-18_000.0)

solver.solve_static(lc, bc)
for chk in solver.last_check_results:
    print(f"{chk.name}: {chk.governing_mode} | SF={chk.sf:.3f}, MoS={chk.mos:+.3f} -> {'PASS' if chk.passed else 'FAIL'}")

solver.generate_report("cantilever_with_joint_report.md")
```

---

## Standalone Bolted Joint Check

Every module in `isat.checks` also runs standalone without creating a finite element mesh:

```python
from isat.checks.bolt_group import BoltPattern, Fastener, JointLoad, Plate, analyze_joint

pattern = BoltPattern.rectangular(2, 3, pitch_x=60, pitch_y=50, centered=True)
fastener = Fastener.from_material(10.0, "alloy_steel_160ksi", pitch=1.5)
plate = Plate(t=6.0, F_bru_15=550, F_bru_20=720, F_bry_15=460, F_bry_20=540,
              F_su=310, edge_distance=20, name="7075-T6 Flange")
load = JointLoad.force_at(Fx=4000, Fy=8000, Fz=5000, point=(15, 0, 80))

result = analyze_joint(pattern, load, fastener, plates=[plate])
print(result.report())
```

---

## Web Buckling Check (Standalone & Attached)

```python
from isat import (
    WebPanel, WebDesignFactors, WebBucklingCheck, BearingLoad,
    analyze_web_panel, analyze_web_section, get_material, i_beam,
)

mat = get_material("aluminum_7075")

# 1. Standalone flat panel (Bruhn Ch. C5): h_w = 300 mm, t_w = 1.6 mm, stiffeners @ 300 mm
panel = WebPanel(height=300.0, thickness=1.6, length=300.0)
res = analyze_web_panel(panel, mat, f_s=45.0, f_b=60.0,
                        edge_restraint="clamped_flanges",
                        factors=WebDesignFactors(ultimate=1.5, buckling_basis="ultimate"))
print(res.report())

# 2. Section-level check from internal forces (N, V, M) + concentrated bearing load
sec = i_beam(flange_width=90, total_height=260, web_thickness=2.5, flange_thickness=10)
res = analyze_web_section(sec, mat, V=25_000.0, M=8.0e6, panel_length=400.0,
                          bearing_loads=[BearingLoad(P=25_000.0, bearing_length=50.0, location="end")])

# 3. Attached to a BeamSolver: per stiffener bay, single station, or full-span envelope
solver.attach_check(WebBucklingCheck(name="Spar Web Bays",
                                     stiffener_positions=[0, 400, 800, 1200, 1500],
                                     bearing_length=50.0))
```

---

## Web Cutout & Lightening-Hole Check (Standalone & Attached)

```python
from isat import (
    CutoutGeometry, CutoutReinforcement, WebCutoutCheck,
    analyze_web_cutout, get_material, i_beam,
)

mat = get_material("aluminum_7075")
sec = i_beam(flange_width=90, total_height=260, web_thickness=3.2, flange_thickness=10)

# 1. Standalone flanged circular lightening hole (Bruhn Ch. C10 §C10.18 + Vierendeel Tees)
hole = CutoutGeometry.circular(diameter=140.0, center_spacing=300.0, flange_width_45=8.0)
res = analyze_web_cutout(sec, mat, hole, V=25_000.0, M=6.0e6)
print(res.report())

# 2. Attached multi-opening array along a BeamSolver (neighbor spacing inferred automatically)
solver.attach_check(WebCutoutCheck(name="Spar Lightening Holes",
                                   cutout=CutoutGeometry.circular(diameter=120.0, flange_width_45=6.0),
                                   positions=[300.0, 600.0, 900.0]))
```

---

## Running Tests

```bash
pytest -v
```

---

## Documentation

- [THEORY.md](THEORY.md) — beam FEA, CLT, web buckling, and perforated-web cutout theory.
- [CHANGELOG.md](CHANGELOG.md) — release history.
- [AGENTS.md](AGENTS.md) — project-wide conventions (signs, units, `sf`/`mos`, check-module contracts).
- [examples/README.md](examples/README.md) — runnable examples.

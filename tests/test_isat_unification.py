"""
test_isat_unification.py
========================
Phase 1 & Phase 2 verification tests for ISAT:
- Core contracts (PlanarLoad, SectionState, CheckResult)
- Exact single-station internal force recovery across point-load discontinuities
- Reaction-to-joint load extraction (eccentricity & angled frame rotation)
- Cross-unit equivalence (SI vs Imperial) for end-to-end Beam -> BoltJointCheck
- UN imperial thread (tpi) & Plate.from_material integration
- Attached BoltJointCheck in static solve, batch envelope, and Markdown reports
- Backward compatibility of legacy beam_fea and bolt_analysis imports
"""

import warnings

import numpy as np
import pytest

import beam_fea
import bolt_analysis
import isat
from isat import (
    BeamSolver,
    BoltJointCheck,
    BoltPattern,
    BoundaryConditionSet,
    CheckResult,
    DesignFactors,
    Fastener,
    IBeamSection,
    JointLoad,
    LoadCase,
    Mesh,
    PlanarLoad,
    Plate,
    SectionState,
    analyze_joint,
    check_beam_splice,
    check_beam_support,
    convert_units,
    get_aisc_section,
    get_material,
    i_beam,
    rectangular,
)


# ---------------------------------------------------------------------------
# 1. Core Contracts & Unit Transforms
# ---------------------------------------------------------------------------
def test_planar_load_moment_transfer_rotation_and_units():
    p_si = PlanarLoad(Fx=4000.0, Fy=-10_000.0, Mz=0.0, ref=(0.0, 0.0), units="si_mm", name="Support")
    # Transfer to bolt centroid at (+50, 0) mm -> r = (-50, 0) -> Mz = (-50)*(-10000) = +500,000 N*mm
    p_shifted = p_si.at_point((50.0, 0.0))
    assert np.isclose(p_shifted.Mz, 500_000.0)

    # Convert to imperial_in_lbf and verify moment equilibrium matches
    p_imp = p_shifted.to_units("imperial_in_lbf")
    assert np.isclose(p_imp.Fx, convert_units(4000.0, "N", "lbf"))
    assert np.isclose(p_imp.Fy, convert_units(-10_000.0, "N", "lbf"))
    assert np.isclose(p_imp.Mz, convert_units(500_000.0, "N*mm", "lbf*in"), rtol=1e-9)

    # Rotation by +90 deg maps +X force into -Y' component
    p_rot = PlanarLoad(Fx=100.0, Fy=0.0, Mz=25.0).rotated(np.pi / 2.0)
    assert np.isclose(p_rot.Fx, 0.0, atol=1e-12)
    assert np.isclose(p_rot.Fy, -100.0, atol=1e-12)
    assert np.isclose(p_rot.Mz, 25.0, atol=1e-12)


# ---------------------------------------------------------------------------
# 2. Exact Single-Station Recovery & Parent Section Preservation
# ---------------------------------------------------------------------------
def test_exact_section_state_across_jump_discontinuity_and_parent_section():
    """
    Simply supported beam L = 1000 mm with midspan downward load P = 10,000 N
    and midspan concentrated moment M0 = 400,000 N*mm at x = 500 mm (node 5).
    Left reaction: Ry_0 = P/2 - M0/L = 5000 - 400 = 4600 N.
    Shear just left of x=500:  V(500-) = +4600 N
    Shear just right of x=500: V(500+) = +4600 - 10,000 = -5400 N
    Moment just left of x=500: M(500-) = 4600 * 500 = 2,300,000 N*mm
    Moment just right of x=500: M(500+) = 2,300,000 - 400,000? (Let's check sign!)
    """
    L = 1000.0
    P = 10_000.0
    mesh = Mesh.from_path([(0.0, 0.0), (L, 0.0)], elements_per_segment=10)
    mat = get_material("steel")
    sec = i_beam(flange_width=100.0, total_height=200.0, web_thickness=8.0, flange_thickness=12.0)
    solver = BeamSolver(mesh, mat, sec)

    bc = BoundaryConditionSet()
    bc.pinned_support(0)
    bc.roller_support(10)

    lc = LoadCase("Midspan Jump")
    lc.point_load(node=5, fy=-P)
    solver.solve_static(lc, bc)

    st_left = solver.get_section_state(500.0, side="left")
    st_right = solver.get_section_state(500.0, side="right")
    st_max = solver.get_section_state(500.0, side="max")

    assert isinstance(st_left, SectionState)
    assert np.isclose(st_left.V, +P / 2.0, rtol=1e-6)
    assert np.isclose(st_right.V, -P / 2.0, rtol=1e-6)
    assert np.isclose(st_left.M, P * L / 4.0, rtol=1e-6)
    assert np.isclose(st_right.M, P * L / 4.0, rtol=1e-6)
    assert np.isclose(abs(st_max.V), P / 2.0, rtol=1e-6)

    # Verify parent_section preserves exact web/flange geometry for future web buckling/cutouts
    assert isinstance(st_left.parent_section, IBeamSection)
    assert st_left.parent_section.total_height == 200.0
    assert st_left.parent_section.web_thickness == 8.0


def test_angled_cantilever_joint_load_local_vs_global():
    """Angled cantilever at 36.87 deg (3-4-5 triangle) under pure axial tip pull."""
    L = 1000.0
    cos_t, sin_t = 0.8, 0.6
    mesh = Mesh.from_path([(0.0, 0.0), (L * cos_t, L * sin_t)], elements_per_segment=5)
    solver = BeamSolver(mesh, get_material("steel"), rectangular(40.0, 80.0))

    bc = BoundaryConditionSet()
    bc.fixed_support(0)

    T_pull = 5000.0
    lc = LoadCase("Pure Axial Pull")
    lc.point_load(node=5, fx=T_pull * cos_t, fy=T_pull * sin_t)
    solver.solve_static(lc, bc)

    j_local = solver.get_joint_load(0, frame="local")
    assert np.isclose(j_local.Fx, T_pull, rtol=1e-7)
    assert np.isclose(j_local.Fy, 0.0, atol=1e-6)
    assert np.isclose(j_local.Mz, 0.0, atol=1e-5)

    # End-plate perpendicular to the inclined beam experiences pure bolt pull-out Fz = +T_pull
    pat = BoltPattern.rectangular(2, 2, 60.0, 60.0, centered=True)
    bolt = Fastener.from_material(10.0, "alloy_steel_160ksi", pitch=1.5)
    res = check_beam_support(solver, node=0, pattern=pat, fastener=bolt, frame="local")
    np.testing.assert_allclose(res.bolt_loads.P_signed, T_pull / 4.0, rtol=1e-6)
    np.testing.assert_allclose(res.bolt_loads.Q, 0.0, atol=1e-6)


# ---------------------------------------------------------------------------
# 3. Multi-Unit Invariance: BeamSolver -> BoltJointCheck (SI vs Imperial)
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("unit_name", ["si_mm", "si_m", "imperial_in_lbf", "imperial_in_kip"])
def test_cross_unit_invariance_beam_to_bolt_joint(unit_name):
    """
    Solve the exact same physical W8X31 steel cantilever + 2x3 bolted end-plate
    across 4 unit systems and verify identical Margins of Safety (MoS) and Safety Factors (SF).
    """
    u = isat.get_unit_system(unit_name)
    k_L = u.length_from_mm
    k_F = u.force_from_N

    L = 1500.0 * k_L
    mesh = Mesh.from_path([(0.0, 0.0), (L, 0.0)], elements_per_segment=10)
    mat = get_material("steel_a36", units=u)
    sec = get_aisc_section("W8X31", units=u)
    solver = BeamSolver(mesh, mat, sec, element_type="timoshenko", units=u)

    pat = BoltPattern.rectangular(2, 3, pitch_x=80.0 * k_L, pitch_y=70.0 * k_L, centered=True)
    bolt = Fastener.from_material(12.0 * k_L, "alloy_steel_160ksi", pitch=1.75 * k_L, units=u)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        plate = Plate.from_material(mat, t=12.0 * k_L, edge_distance=24.0 * k_L, name="A36 End Plate")

    bc = BoundaryConditionSet()
    bc.fixed_support(0)
    lc = LoadCase("Combined Tip Load")
    lc.point_load(node=10, fx=15_000.0 * k_F, fy=-20_000.0 * k_F)
    solver.solve_static(lc, bc)

    support_res = check_beam_support(solver, 0, pat, bolt, plates=[plate])
    splice_res = check_beam_splice(solver, 0.5 * L, pat, bolt, plates=[plate])

    # Compute SI reference once on the fly
    if unit_name == "si_mm":
        test_cross_unit_invariance_beam_to_bolt_joint._ref = (
            support_res.min_margin,
            splice_res.min_margin,
        )
    else:
        ref_sup, ref_spl = test_cross_unit_invariance_beam_to_bolt_joint._ref
        assert np.isclose(support_res.min_margin, ref_sup, rtol=1e-6, atol=1e-8)
        assert np.isclose(splice_res.min_margin, ref_spl, rtol=1e-6, atol=1e-8)


def test_imperial_tpi_fastener_stress_area():
    """Verify ASME B1.1 3/8-16 UNC tensile stress area (~0.0775 in^2)."""
    f = Fastener.from_material(0.375, "astm_a325", tpi=16.0, units="imperial_in_lbf")
    assert np.isclose(f.stress_area, 0.07749, rtol=1e-3)
    assert np.isclose(f.F_tu, 120_000.0, rtol=1e-3)


# ---------------------------------------------------------------------------
# 4. Attached BoltJointCheck in Static, Batch, and Markdown Reports
# ---------------------------------------------------------------------------
def test_attached_checks_in_static_batch_and_reports(tmp_path):
    mesh = Mesh.from_path([(0.0, 0.0), (1000.0, 0.0)], elements_per_segment=10)
    mat = get_material("aluminum_7075")
    sec = i_beam(80.0, 140.0, 8.0, 10.0)
    solver = BeamSolver(mesh, mat, sec)

    pat = BoltPattern.rectangular(2, 2, 50.0, 70.0, centered=True, name="Root Bracket")
    bolt = Fastener.from_material(10.0, "alloy_steel_160ksi", pitch=1.5)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        plate = Plate.from_material(mat, t=10.0, edge_distance=20.0, name="7075 Plate")

    chk_sup = BoltJointCheck(name="Root Support", node=0, pattern=pat, fastener=bolt, plates=[plate])
    chk_spl = BoltJointCheck(name="Mid Splice", position=500.0, pattern=pat, fastener=bolt, plates=[plate])
    solver.attach_check(chk_sup)
    solver.attach_check(chk_spl)

    bc = BoundaryConditionSet()
    bc.fixed_support(0)

    lc1 = LoadCase("Light Tip Load")
    lc1.point_load(node=10, fy=-4_000.0)
    lc2 = LoadCase("Heavy Tip Load")
    lc2.point_load(node=10, fy=-12_000.0)

    # Single static solve + report
    solver.solve_static(lc1, bc)
    assert len(solver.last_check_results) == 2
    assert all(isinstance(r, CheckResult) for r in solver.last_check_results)
    assert solver.last_check_results[0].sf > solver.last_check_results[0].mos

    static_md = tmp_path / "unified_static_report.md"
    solver.generate_report(str(static_md))
    assert static_md.exists()
    content = static_md.read_text(encoding="utf-8")
    assert "Connection & Detail Checks" in content
    assert "Root Support" in content
    assert "Mid Splice" in content
    img_dir = tmp_path / "unified_static_report_images"
    assert any(p.name.startswith("detail_check_01_") for p in img_dir.iterdir())

    # Batch solve + batch report
    batch_df = solver.solve_batch([lc1, lc2], bc, mode="full")
    assert "min_check_sf" in batch_df.columns
    assert "system_sf" in batch_df.columns
    assert "governing_check" in batch_df.columns
    assert batch_df.loc[1, "min_check_sf"] < batch_df.loc[0, "min_check_sf"]
    assert len(solver.batch_results[1]["check_results"]) == 2

    batch_md = tmp_path / "unified_batch_report.md"
    solver.generate_batch_report(str(batch_md))
    assert batch_md.exists()
    batch_text = batch_md.read_text(encoding="utf-8")
    assert "ENVELOPE (ABS MAX)" in batch_text
    assert "min_check_sf" in batch_text


# ---------------------------------------------------------------------------
# 5. Legacy Namespace Compatibility
# ---------------------------------------------------------------------------
def test_backward_compatible_shims():
    assert beam_fea.BeamSolver is isat.BeamSolver
    assert bolt_analysis.analyze_joint is analyze_joint
    assert bolt_analysis.JointLoad is JointLoad
    from beam_fea import diagrams as legacy_diagrams
    from beam_fea.composites import Ply as LegacyPly
    from beam_fea.failure_criteria import VonMisesCriterion as LegacyVM
    from beam_fea.mesh import Mesh as LegacyMesh
    from bolt_analysis.beam_fea_integration import check_beam_support as LegacyBridge
    from bolt_analysis.pattern import BoltPattern as LegacyPattern
    assert beam_fea.solver.BeamSolver is isat.BeamSolver
    assert legacy_diagrams is isat.beam.diagrams
    assert LegacyMesh is isat.Mesh
    assert LegacyPly is isat.Ply
    assert LegacyVM is isat.VonMisesCriterion
    assert LegacyBridge is check_beam_support
    assert LegacyPattern is BoltPattern

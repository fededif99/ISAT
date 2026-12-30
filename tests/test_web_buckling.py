"""
test_web_buckling.py
====================
Phase 3A verification suite for ``isat.checks.web_buckling``:
- Tier 1: Closed-form flat-plate buckling coefficients, reciprocity, Bruhn Ch. C5
  interaction boundaries (§C5.9, §C5.10, §C5.11, Fig. C5.19), plasticity
  knockdown, post-buckling tension-field capacity, profile support/rejection,
  and concentrated-load web local yielding / crippling.
- Tier 2: Strict 5-preset multi-unit invariance (si_mm, si_m, imperial_in_lbf,
  imperial_in_kip, imperial_ft_lbf).
- Tier 3: End-to-end BeamSolver integration (single-station, stiffener-bounded
  bays, full-span envelope scan, coexisting BoltJointCheck, batch envelopes,
  and Markdown report + figure generation).
"""

import warnings

import numpy as np
import pytest

import isat
from isat import (
    BeamSolver,
    BearingLoad,
    BoltJointCheck,
    BoltPattern,
    BoundaryConditionSet,
    CheckResult,
    Fastener,
    LoadCase,
    Mesh,
    Plate,
    WebBucklingCheck,
    WebDesignFactors,
    WebPanel,
    analyze_web_panel,
    analyze_web_section,
    apply_plasticity,
    bending_buckling_coeff,
    box,
    buckling_interaction_sf,
    c_channel,
    check_beam_web_buckling,
    circular,
    compression_buckling_coeff,
    extract_web_geometry,
    get_aisc_section,
    get_material,
    i_beam,
    l_section,
    rectangular,
    shear_buckling_coeff,
    t_beam,
)


# ---------------------------------------------------------------------------
# Tier 1: Closed-Form Benchmarks & Bruhn Chapter C5 Verification
# ---------------------------------------------------------------------------
def test_buckling_coefficients_and_tall_bay_reciprocity():
    # Classical infinite-strip limits
    assert np.isclose(shear_buckling_coeff(None, "simply_supported"), 5.34)
    assert np.isclose(shear_buckling_coeff(None, "clamped"), 8.98)
    assert np.isclose(compression_buckling_coeff(None, "simply_supported"), 4.00)
    assert np.isclose(compression_buckling_coeff(None, "clamped"), 6.97)
    assert np.isclose(bending_buckling_coeff(None, "simply_supported"), 23.9)
    assert np.isclose(bending_buckling_coeff(None, "clamped"), 39.6)

    # Free-edge stem limits (T-beam / angle)
    assert np.isclose(compression_buckling_coeff(None, "simply_supported", has_free_edge=True), 0.425)
    assert np.isclose(compression_buckling_coeff(None, "clamped_flanges", has_free_edge=True), 1.277)

    # Continuity at alpha = 1.0 for clamped_flanges shear coefficient
    assert np.isclose(
        shear_buckling_coeff(1.0 + 1e-6, "clamped_flanges"),
        shear_buckling_coeff(1.0 - 1e-6, "clamped_flanges"),
        rtol=1e-4,
    )

    # Exact aspect-ratio reciprocity for tall bays (a=200, hw=400) vs (a=400, hw=200)
    mat = get_material("aluminum_7075")
    t = 2.5
    for restraint in ("simply_supported", "clamped"):
        p_tall = WebPanel(height=400.0, thickness=t, length=200.0)
        p_wide = WebPanel(height=200.0, thickness=t, length=400.0)
        r_tall = analyze_web_panel(p_tall, mat, f_s=10.0, edge_restraint=restraint)
        r_wide = analyze_web_panel(p_wide, mat, f_s=10.0, edge_restraint=restraint)
        assert np.isclose(r_tall.F_scr_elastic, r_wide.F_scr_elastic, rtol=1e-12)


def test_bruhn_c5_interaction_boundaries_and_general_state():
    # §C5.9 (Rs = 0): k*Rc + (k*Rb)^1.75 = 1
    rc, rb = 0.25, 0.45
    k_c59 = buckling_interaction_sf(rc, rb, 0.0, method="bruhn_c5")
    assert np.isclose(k_c59 * rc + (k_c59 * rb) ** 1.75, 1.0, atol=1e-10)

    # §C5.10 (Rc = 0): SF = 1 / sqrt(Rb^2 + Rs^2)
    rb, rs = 0.36, 0.48
    k_c510 = buckling_interaction_sf(0.0, rb, rs, method="bruhn_c5")
    assert np.isclose(k_c510, 1.0 / np.hypot(rb, rs), rtol=1e-12)

    # §C5.11 (Rb = 0): exact quadratic formula (same form as Eq. C9.6)
    rc, rs = 0.30, 0.50
    k_c511 = buckling_interaction_sf(rc, 0.0, rs, method="bruhn_c5")
    exact_c511 = 2.0 / (rc + np.sqrt(rc ** 2 + 4.0 * rs ** 2))
    assert np.isclose(k_c511, exact_c511, rtol=1e-12)

    # Fig. C5.19 general 3-way state: (k*Rb)^2 / (1-k*Rc)^(2/1.75) + (k*Rs)^2 / (1-k*Rc) = 1
    rc, rb, rs = 0.20, 0.35, 0.40
    k_3d = buckling_interaction_sf(rc, rb, rs, method="bruhn_c5")
    rem = 1.0 - k_3d * rc
    assert 0.0 < rem < 1.0
    residual = ((k_3d * rb) ** 2) / (rem ** (2.0 / 1.75)) + ((k_3d * rs) ** 2) / rem - 1.0
    assert abs(residual) < 1e-10

    # Zero demand -> inf
    assert np.isinf(buckling_interaction_sf(0.0, 0.0, 0.0))

    # Conservative linear normal gives lower or equal SF than bruhn_c5
    k_cons = buckling_interaction_sf(rc, rb, rs, method="conservative_linear_normal")
    assert k_cons <= k_3d + 1e-12


def test_plasticity_knockdown_and_post_buckling_tension_field():
    F_y = 400.0
    # Elastic below 0.5 * F_y
    assert np.isclose(apply_plasticity(150.0, F_y, "johnson"), 150.0)
    # Continuous at 0.5 * F_y
    assert np.isclose(apply_plasticity(200.0, F_y, "johnson"), 200.0)
    # Smoothly bounded below F_y for high elastic stress
    f_stocky = apply_plasticity(1200.0, F_y, "johnson")
    assert 200.0 < f_stocky < F_y

    # Slender stiffened 7075-T6 spar web: post-buckling tension-field > initial buckling
    mat = get_material("aluminum_7075")
    panel = WebPanel(height=300.0, thickness=1.6, length=300.0)
    res_ult = analyze_web_panel(
        panel,
        mat,
        f_s=45.0,
        allow_post_buckling=True,
        factors=WebDesignFactors(ultimate=1.5, buckling_basis="ultimate"),
    )
    res_lim = analyze_web_panel(
        panel,
        mat,
        f_s=45.0,
        allow_post_buckling=True,
        factors=WebDesignFactors(ultimate=1.5, buckling_basis="limit"),
    )
    sf_bk_ult = float(res_ult.summary_table.loc[res_ult.summary_table["Check"].str.contains("Web shear buckling"), "SF"].iloc[0])
    sf_bk_lim = float(res_lim.summary_table.loc[res_lim.summary_table["Check"].str.contains("Web shear buckling"), "SF"].iloc[0])
    sf_tf = float(res_ult.summary_table.loc[res_ult.summary_table["Check"].str.contains("tension-field"), "SF"].iloc[0])

    assert np.isclose(sf_bk_lim / sf_bk_ult, 1.5, rtol=1e-9)
    assert sf_tf > sf_bk_ult


def test_supported_sections_and_unsupported_rejection():
    mat = get_material("steel_a36")

    s_i = i_beam(flange_width=100.0, total_height=200.0, web_thickness=6.0, flange_thickness=10.0)
    s_c = c_channel(height=200.0, flange_width=80.0, web_thickness=6.0, flange_thickness=10.0)
    s_b = box(width=120.0, height=192.0, thickness=6.0)
    s_t = t_beam(flange_width=120.0, flange_thickness=10.0, web_height=180.0, web_thickness=6.0)
    s_l = l_section(leg_vertical=150.0, leg_horizontal=100.0, thickness=8.0)

    for sec in (s_i, s_c, s_b, s_t, s_l):
        res = analyze_web_section(sec, mat, V=50_000.0, M=1_000_000.0)
        assert np.isfinite(res.min_sf)

    # BoxSection has 2 webs -> half the shear stress of a single-web I-beam with same hw, tw
    ri = analyze_web_section(s_i, mat, V=50_000.0)
    rb = analyze_web_section(s_b, mat, V=50_000.0)
    assert np.isclose(rb.f_s, 0.5 * ri.f_s, rtol=1e-12)

    # Free-edge detection
    assert extract_web_geometry(s_t).has_free_edge is True
    assert extract_web_geometry(s_l).has_free_edge is True
    assert extract_web_geometry(s_c).clear_height == 180.0

    # Unsupported profiles fail explicitly
    with pytest.raises(TypeError, match="Supported profiles"):
        extract_web_geometry(circular(50.0))
    with pytest.raises(TypeError, match="Supported profiles"):
        extract_web_geometry(rectangular(40.0, 80.0))


def test_concentrated_bearing_yield_and_crippling():
    mat = get_material("steel_a36")
    sec = get_aisc_section("W8X31")
    bl_int = BearingLoad(P=120_000.0, bearing_length=80.0, location="interior", name="Midspan Load")
    bl_end = BearingLoad(P=120_000.0, bearing_length=80.0, location="end", name="End Support")

    r_int = analyze_web_section(sec, mat, V=60_000.0, bearing_loads=[bl_int])
    r_end = analyze_web_section(sec, mat, V=60_000.0, bearing_loads=[bl_end])

    cap_y_int = float(r_int.summary_table.loc[r_int.summary_table["Check"].str.contains("local yielding"), "Capacity"].iloc[0])
    cap_y_end = float(r_end.summary_table.loc[r_end.summary_table["Check"].str.contains("local yielding"), "Capacity"].iloc[0])
    cap_c_int = float(r_int.summary_table.loc[r_int.summary_table["Check"].str.contains("crippling"), "Capacity"].iloc[0])
    cap_c_end = float(r_end.summary_table.loc[r_end.summary_table["Check"].str.contains("crippling"), "Capacity"].iloc[0])

    assert cap_y_int > cap_y_end
    assert cap_c_int > cap_c_end


# ---------------------------------------------------------------------------
# Tier 2: Strict 5-Preset Multi-Unit Invariance
# ---------------------------------------------------------------------------
@pytest.mark.parametrize(
    "unit_name",
    ["si_mm", "si_m", "imperial_in_lbf", "imperial_in_kip", "imperial_ft_lbf"],
)
def test_cross_unit_invariance_all_5_presets(unit_name):
    u = isat.get_unit_system(unit_name)
    k_L = u.length_from_mm
    k_F = u.force_from_N
    k_M = k_F * k_L

    L = 2000.0 * k_L
    mat = get_material("aluminum_7075", units=u)
    sec = i_beam(
        flange_width=100.0 * k_L,
        total_height=250.0 * k_L,
        web_thickness=3.2 * k_L,
        flange_thickness=10.0 * k_L,
    )

    # Standalone section + bearing check
    bl = BearingLoad(P=35_000.0 * k_F, bearing_length=60.0 * k_L, location="end")
    sec_res = analyze_web_section(
        sec,
        mat,
        N=-10_000.0 * k_F,
        V=35_000.0 * k_F,
        M=1.2e7 * k_M,
        panel_length=500.0 * k_L,
        bearing_loads=[bl],
        edge_restraint="clamped_flanges",
        allow_post_buckling=True,
        units=u,
    )

    # BeamSolver + stiffener-bay WebBucklingCheck
    mesh = Mesh.from_path([(0.0, 0.0), (L, 0.0)], elements_per_segment=10)
    solver = BeamSolver(mesh, mat, sec, element_type="timoshenko", units=u)
    bc = BoundaryConditionSet()
    bc.pinned_support(0)
    bc.roller_support(10)
    lc = LoadCase("Midspan Point Load")
    lc.point_load(node=5, fy=-60_000.0 * k_F, fx=-8_000.0 * k_F)
    solver.solve_static(lc, bc)

    span_res = check_beam_web_buckling(
        solver,
        stiffener_positions=[0.0, 500.0 * k_L, 1000.0 * k_L, 1500.0 * k_L, L],
        bearing_length=60.0 * k_L,
        edge_restraint="clamped_flanges",
    )

    if unit_name == "si_mm":
        test_cross_unit_invariance_all_5_presets._ref = (
            sec_res.min_sf,
            sec_res.min_margin,
            sec_res.interaction_sf,
            span_res.min_sf,
            span_res.min_margin,
        )
    else:
        r_sf, r_mos, r_int, s_sf, s_mos = test_cross_unit_invariance_all_5_presets._ref
        assert np.isclose(sec_res.min_sf, r_sf, rtol=1e-6, atol=1e-8)
        assert np.isclose(sec_res.min_margin, r_mos, rtol=1e-6, atol=1e-8)
        assert np.isclose(sec_res.interaction_sf, r_int, rtol=1e-6, atol=1e-8)
        assert np.isclose(span_res.min_sf, s_sf, rtol=1e-6, atol=1e-8)
        assert np.isclose(span_res.min_margin, s_mos, rtol=1e-6, atol=1e-8)


# ---------------------------------------------------------------------------
# Tier 3: BeamSolver Lifecycle, 3 Scan Modes & Report Integration
# ---------------------------------------------------------------------------
def test_beam_solver_all_three_modes_batch_and_reports(tmp_path):
    L = 1600.0
    mesh = Mesh.from_path([(0.0, 0.0), (L, 0.0)], elements_per_segment=8)
    mat = get_material("aluminum_7075")
    sec = i_beam(flange_width=90.0, total_height=260.0, web_thickness=2.5, flange_thickness=10.0)
    solver = BeamSolver(mesh, mat, sec, element_type="timoshenko")

    # Attach all 3 WebBucklingCheck modes + a sibling BoltJointCheck
    pat = BoltPattern.rectangular(2, 3, pitch_x=60.0, pitch_y=60.0, centered=True, name="Root Flange")
    bolt = Fastener.from_material(12.0, "alloy_steel_160ksi", pitch=1.75)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        plate = Plate.from_material(mat, t=10.0, edge_distance=24.0, name="7075 End Plate")

    solver.attach_check(
        WebBucklingCheck(name="Web Station Mid", position=800.0, panel_length=400.0)
    )
    solver.attach_check(
        WebBucklingCheck(
            name="Web Stiffener Bays",
            stiffener_positions=[0.0, 400.0, 800.0, 1200.0, L],
            bearing_length=50.0,
        )
    )
    solver.attach_check(
        WebBucklingCheck(name="Web Full Envelope", bearing_length=50.0)
    )
    solver.attach_check(
        BoltJointCheck(name="Root Support Bolts", node=0, pattern=pat, fastener=bolt, plates=[plate])
    )

    bc = BoundaryConditionSet()
    bc.fixed_support(0)
    lc1 = LoadCase("Light Tip Load")
    lc1.point_load(node=8, fy=-5_000.0)
    lc2 = LoadCase("Heavy Tip Load")
    lc2.point_load(node=8, fy=-25_000.0)

    # Static solve + report
    solver.solve_static(lc2, bc)
    assert len(solver.last_check_results) == 4
    assert all(isinstance(r, CheckResult) for r in solver.last_check_results)

    # Full-span envelope (unstiffened) should be more critical than stiffener bays
    sf_bays = solver.last_check_results[1].sf
    sf_env = solver.last_check_results[2].sf
    assert sf_env <= sf_bays + 1e-9

    # Report & diagnostic PNGs
    report_md = tmp_path / "web_static_report.md"
    solver.generate_report(str(report_md))
    assert report_md.exists()
    text = report_md.read_text(encoding="utf-8")
    assert "Web Station Mid" in text
    assert "Web Stiffener Bays" in text
    assert "Web Full Envelope" in text
    assert "Root Support Bolts" in text
    img_dir = tmp_path / "web_static_report_images"
    imgs = sorted(p.name for p in img_dir.iterdir())
    assert any(n.startswith("detail_check_01_") for n in imgs)
    assert any(n.startswith("detail_check_02_") for n in imgs)
    assert any(n.startswith("detail_check_03_") for n in imgs)

    # Batch solve + batch report
    batch_df = solver.solve_batch([lc1, lc2], bc, mode="full")
    assert "min_check_sf" in batch_df.columns
    assert "system_sf" in batch_df.columns
    assert "governing_check" in batch_df.columns
    assert batch_df.loc[1, "min_check_sf"] < batch_df.loc[0, "min_check_sf"]

    batch_md = tmp_path / "web_batch_report.md"
    solver.generate_batch_report(str(batch_md))
    assert batch_md.exists()
    assert "min_check_sf" in batch_md.read_text(encoding="utf-8")

"""
test_web_cutout.py
==================
Phase 3B verification suite for ``isat.checks.web_cutout``:
- Tier 1: Exact net-Tee static equilibrium, effective Vierendeel length,
  corner rounding effect, horizontal reinforcement gain, multi-opening web-post
  checks, Bruhn Ch. C10 §C10.18 flanged lightening holes, elastic Kt screening,
  and profile/geometry rejection.
- Tier 2: Strict 5-preset multi-unit invariance (si_mm, si_m, imperial_in_lbf,
  imperial_in_kip, imperial_ft_lbf).
- Tier 3: Unified Phase 1-3 BeamSolver integration (BoltJointCheck +
  WebBucklingCheck + multi-opening WebCutoutCheck), batch envelopes, and
  Markdown report + diagnostic PNG generation.
"""

import warnings

import numpy as np
import pytest

import isat
from isat import (
    BeamSolver,
    BoltJointCheck,
    BoltPattern,
    BoundaryConditionSet,
    CheckResult,
    CutoutDesignFactors,
    CutoutGeometry,
    CutoutReinforcement,
    Fastener,
    LoadCase,
    Mesh,
    Plate,
    WebBucklingCheck,
    WebCutoutCheck,
    analyze_web_cutout,
    box,
    c_channel,
    check_beam_web_cutout,
    circular,
    get_material,
    i_beam,
    l_section,
    t_beam,
)


# ---------------------------------------------------------------------------
# Tier 1: Statics, Vierendeel Mechanics, Reinforcement, Web-Post & Bruhn C10.18
# ---------------------------------------------------------------------------
def test_exact_net_tee_equilibrium_centered_and_eccentric():
    mat = get_material("aluminum_7075")
    sec = i_beam(flange_width=100.0, total_height=280.0, web_thickness=4.0, flange_thickness=12.0)
    N, V, M = 18_000.0, -24_000.0, 9.5e6

    for offset_y in (0.0, 28.0, -35.0):
        cut = CutoutGeometry.rectangular(160.0, 110.0, corner_radius=12.0, offset_y=offset_y)
        res = analyze_web_cutout(sec, mat, cut, N=N, V=V, M=M)
        # Axial equilibrium: N_top + N_bot == N
        assert np.isclose(res.N_top + res.N_bot, N, rtol=1e-12, atol=1e-9)
        # Moment equilibrium about gross centroid: Mp_top + Mp_bot - N_top*y_top - N_bot*y_bot == M
        m_recovered = res.Mp_top + res.Mp_bot - res.N_top * res.top_tee.y_centroid - res.N_bot * res.bot_tee.y_centroid
        assert np.isclose(m_recovered, M, rtol=1e-12, atol=1e-6)
        # Shear equilibrium
        assert np.isclose(res.V_top + res.V_bot, V, rtol=1e-12, atol=1e-9)

    # Reinforced eccentric slot also satisfies exact equilibrium
    reinf = CutoutReinforcement(width=20.0, thickness=5.0, two_sided=True, edge_offset=4.0)
    slot = CutoutGeometry.slot(180.0, 90.0, offset_y=20.0)
    res_r = analyze_web_cutout(sec, mat, slot, N=-12_000.0, V=20_000.0, M=-5.0e6, reinforcement=reinf)
    assert np.isclose(res_r.N_top + res_r.N_bot, -12_000.0, rtol=1e-12)
    m_rec_r = res_r.Mp_top + res_r.Mp_bot - res_r.N_top * res_r.top_tee.y_centroid - res_r.N_bot * res_r.bot_tee.y_centroid
    assert np.isclose(m_rec_r, -5.0e6, rtol=1e-12)


def test_effective_length_corner_radius_and_reinforcement():
    rect_sharp = CutoutGeometry.rectangular(200.0, 100.0, corner_radius=0.0)
    circ = CutoutGeometry.circular(120.0)
    slot = CutoutGeometry.slot(200.0, 100.0)
    assert np.isclose(rect_sharp.effective_length, 200.0)
    assert np.isclose(circ.effective_length, 0.45 * 120.0)
    assert np.isclose(slot.effective_length, 200.0 - 0.55 * 100.0)

    mat = get_material("aluminum_7075")
    sec = i_beam(flange_width=90.0, total_height=260.0, web_thickness=3.2, flange_thickness=10.0)
    rect_round = CutoutGeometry.rectangular(200.0, 100.0, corner_radius=25.0)

    r_sharp = analyze_web_cutout(sec, mat, rect_sharp, V=22_000.0, M=4.0e6)
    r_round = analyze_web_cutout(sec, mat, rect_round, V=22_000.0, M=4.0e6)
    assert r_round.min_sf > r_sharp.min_sf

    # Adding horizontal reinforcement increases both Vierendeel plastic and stem-buckling capacity
    reinf = CutoutReinforcement(width=18.0, thickness=5.0, two_sided=True)
    r_reinf = analyze_web_cutout(sec, mat, rect_round, V=22_000.0, M=4.0e6, reinforcement=reinf)
    assert r_reinf.min_sf > r_round.min_sf
    assert r_reinf.top_tee.Z_plastic > r_round.top_tee.Z_plastic
    assert r_reinf.bot_tee.Z_plastic > r_round.bot_tee.Z_plastic


def test_web_post_bruhn_c10_18_and_kt_screening():
    mat = get_material("aluminum_2024")
    # Bruhn p. C10.20 proportions (scaled to mm): h~181, D~142.5, b~317.5, t~2.06, B~4.83
    sec = i_beam(flange_width=80.0, total_height=201.0, web_thickness=2.06, flange_thickness=10.0)

    c_wide = CutoutGeometry.circular(142.5, center_spacing=317.5, flange_width_45=4.83)
    c_tight = CutoutGeometry.circular(142.5, center_spacing=160.5, flange_width_45=4.83)

    r_wide = analyze_web_cutout(sec, mat, c_wide, V=12_000.0)
    r_tight = analyze_web_cutout(sec, mat, c_tight, V=12_000.0)

    # Web-post horizontal shear yield SF drops sharply as holes move closer together
    sf_wp_wide = float(r_wide.summary_table.loc[r_wide.summary_table["Check"].str.contains("Web-post horizontal shear yield"), "SF"].iloc[0])
    sf_wp_tight = float(r_tight.summary_table.loc[r_tight.summary_table["Check"].str.contains("Web-post horizontal shear yield"), "SF"].iloc[0])
    assert sf_wp_wide > sf_wp_tight

    # Bruhn Eq. (C10.18) capacity collapses as clear flat web post C' -> 0 (b -> D + 2B)
    row_wide = r_wide.summary_table.loc[r_wide.summary_table["Check"].str.contains("Bruhn C10.18")]
    row_tight = r_tight.summary_table.loc[r_tight.summary_table["Check"].str.contains("Bruhn C10.18")]
    assert len(row_wide) == 1
    assert float(row_wide["Capacity"].iloc[0]) > float(row_tight["Capacity"].iloc[0])

    # Verify exact closed-form Bruhn Eq. (C10.18) formula at b = 317.5 mm (12.5 in)
    hw, tw, D, b, B = 181.0, 2.06, 142.5, 317.5, 4.83
    c_post, c_prime = b - D, b - D - 2.0 * B
    k_kuhn = 0.85 - 0.0006 * (hw / tw)
    base_c = (np.pi ** 2 * mat.E) / (12.0 * (1.0 - mat.nu ** 2)) * 8.98
    f_sy = mat.yield_strength / np.sqrt(3.0)
    def _j(se):
        return se if se <= 0.5 * f_sy else f_sy * (1.0 - f_sy / (4.0 * se))
    f_sh = _j(base_c * (tw / hw) ** 2)
    f_sc = _j(base_c * (tw / c_post) ** 2)
    v_expected = k_kuhn * tw * (f_sh * (1.0 - (D / hw) ** 2) + f_sc * np.sqrt(D / hw)) * (c_prime / b) * hw
    assert np.isclose(float(row_wide["Capacity"].iloc[0]), v_expected, rtol=1e-12)

    # Small circular hole elastic Kt_normal approaches Kirsch limit 3.0; Kt_shear == 4.0
    c_small = CutoutGeometry.circular(10.0)
    r_small = analyze_web_cutout(sec, mat, c_small, V=5_000.0, M=1.0e6, check_kt_yield=True)
    assert np.isclose(r_small.kt_info["Kt_normal"], 3.0, atol=0.10)
    assert np.isclose(r_small.kt_info["Kt_shear"], 4.0)
    assert r_small.summary_table["Check"].str.contains("elastic Kt yield").any()


def test_supported_sections_and_validation_errors():
    mat = get_material("steel_a36")
    cut = CutoutGeometry.circular(100.0)

    s_i = i_beam(flange_width=100.0, total_height=220.0, web_thickness=6.0, flange_thickness=10.0)
    s_c = c_channel(height=220.0, flange_width=80.0, web_thickness=6.0, flange_thickness=10.0)
    s_b = box(width=120.0, height=212.0, thickness=6.0)  # hw = 200 matches s_i

    ri = analyze_web_cutout(s_i, mat, cut, V=40_000.0)
    rc = analyze_web_cutout(s_c, mat, cut, V=40_000.0)
    rb = analyze_web_cutout(s_b, mat, cut, V=40_000.0)
    assert np.isfinite(rc.min_sf)
    # 2-web BoxSection carries half the shear stress per web of matching I-beam
    assert np.isclose(rb.top_tee.A_web, 2.0 * ri.top_tee.A_web, rtol=1e-12)

    for bad in (
        t_beam(flange_width=120.0, flange_thickness=10.0, web_height=200.0, web_thickness=6.0),
        l_section(leg_vertical=150.0, leg_horizontal=100.0, thickness=8.0),
        circular(50.0),
    ):
        with pytest.raises(TypeError, match="Supported top-and-bottom flanged profiles"):
            analyze_web_cutout(bad, mat, cut, V=10_000.0)

    # Flange-penetrating opening rejected
    with pytest.raises(ValueError, match="penetrates beam flange"):
        analyze_web_cutout(s_i, mat, CutoutGeometry.circular(210.0), V=10_000.0)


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

    mat = get_material("aluminum_7075", units=u)
    sec = i_beam(
        flange_width=100.0 * k_L,
        total_height=260.0 * k_L,
        web_thickness=3.2 * k_L,
        flange_thickness=10.0 * k_L,
    )

    slot = CutoutGeometry.slot(
        length=160.0 * k_L,
        height=90.0 * k_L,
        offset_y=18.0 * k_L,
        center_spacing=300.0 * k_L,
    )
    reinf = CutoutReinforcement(
        width=16.0 * k_L,
        thickness=4.0 * k_L,
        two_sided=True,
        edge_offset=3.0 * k_L,
    )
    sec_res = analyze_web_cutout(
        sec,
        mat,
        slot,
        N=-15_000.0 * k_F,
        V=28_000.0 * k_F,
        M=8.0e6 * k_M,
        reinforcement=reinf,
        check_kt_yield=True,
        factors=CutoutDesignFactors(ultimate=1.5, buckling_basis="limit"),
        units=u,
    )

    L = 1800.0 * k_L
    mesh = Mesh.from_path([(0.0, 0.0), (L, 0.0)], elements_per_segment=9)
    solver = BeamSolver(mesh, mat, sec, element_type="timoshenko", units=u)
    bc = BoundaryConditionSet()
    bc.fixed_support(0)
    lc = LoadCase("Tip Load")
    lc.point_load(node=9, fx=10_000.0 * k_F, fy=-22_000.0 * k_F)
    solver.solve_static(lc, bc)

    hole = CutoutGeometry.circular(diameter=130.0 * k_L, flange_width_45=6.0 * k_L)
    span_res = check_beam_web_cutout(
        solver,
        hole,
        positions=[350.0 * k_L, 700.0 * k_L, 1050.0 * k_L],
    )

    if unit_name == "si_mm":
        test_cross_unit_invariance_all_5_presets._ref = (
            sec_res.min_sf,
            sec_res.min_margin,
            span_res.min_sf,
            span_res.min_margin,
        )
    else:
        r_sf, r_mos, s_sf, s_mos = test_cross_unit_invariance_all_5_presets._ref
        assert np.isclose(sec_res.min_sf, r_sf, rtol=1e-6, atol=1e-8)
        assert np.isclose(sec_res.min_margin, r_mos, rtol=1e-6, atol=1e-8)
        assert np.isclose(span_res.min_sf, s_sf, rtol=1e-6, atol=1e-8)
        assert np.isclose(span_res.min_margin, s_mos, rtol=1e-6, atol=1e-8)


# ---------------------------------------------------------------------------
# Tier 3: Unified Phase 1-3 BeamSolver Integration & Reports
# ---------------------------------------------------------------------------
def test_unified_phase1_to_phase3_solver_batch_and_reports(tmp_path):
    L = 1600.0
    mesh = Mesh.from_path([(0.0, 0.0), (L, 0.0)], elements_per_segment=8)
    mat = get_material("aluminum_7075")
    sec = i_beam(flange_width=90.0, total_height=260.0, web_thickness=3.2, flange_thickness=10.0)
    solver = BeamSolver(mesh, mat, sec, element_type="timoshenko")

    pat = BoltPattern.rectangular(2, 3, pitch_x=60.0, pitch_y=60.0, centered=True, name="Root Flange")
    bolt = Fastener.from_material(12.0, "alloy_steel_160ksi", pitch=1.75)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        plate = Plate.from_material(mat, t=10.0, edge_distance=24.0, name="7075 Plate")

    # Attach all three ISAT check modules together
    solver.attach_check(BoltJointCheck(name="Root Bolt Joint", node=0, pattern=pat, fastener=bolt, plates=[plate]))
    solver.attach_check(
        WebBucklingCheck(name="Web Stiffener Bays", stiffener_positions=[0.0, 400.0, 800.0, 1200.0, L], bearing_length=50.0)
    )
    solver.attach_check(
        WebCutoutCheck(
            name="Spar Lightening Holes",
            cutout=CutoutGeometry.circular(diameter=130.0, flange_width_45=6.0),
            positions=[300.0, 650.0, 1000.0],
        )
    )

    bc = BoundaryConditionSet()
    bc.fixed_support(0)
    lc1 = LoadCase("Light Maneuver")
    lc1.point_load(node=8, fy=-6_000.0)
    lc2 = LoadCase("Heavy Maneuver")
    lc2.point_load(node=8, fy=-18_000.0)

    solver.solve_static(lc2, bc)
    assert len(solver.last_check_results) == 3
    assert all(isinstance(r, CheckResult) for r in solver.last_check_results)
    assert {r.category for r in solver.last_check_results} == {"bolt_group", "web_buckling", "web_cutout"}

    # Auto-inferred center spacing should appear in cutout detail table
    cut_res = solver.last_check_results[2]
    assert cut_res.detail_table is not None
    assert "Center_Spacing" in cut_res.detail_table.columns
    assert np.allclose(cut_res.detail_table["Center_Spacing"].to_numpy(), 350.0)

    report_md = tmp_path / "phase3_full_report.md"
    solver.generate_report(str(report_md))
    text = report_md.read_text(encoding="utf-8")
    assert "Root Bolt Joint" in text
    assert "Web Stiffener Bays" in text
    assert "Spar Lightening Holes" in text
    imgs = sorted(p.name for p in (tmp_path / "phase3_full_report_images").iterdir())
    assert any(n.startswith("detail_check_03_") for n in imgs)

    batch_df = solver.solve_batch([lc1, lc2], bc, mode="full")
    assert "min_check_sf" in batch_df.columns
    assert "system_sf" in batch_df.columns
    assert "governing_check" in batch_df.columns
    assert batch_df.loc[1, "min_check_sf"] < batch_df.loc[0, "min_check_sf"]

    batch_md = tmp_path / "phase3_batch_report.md"
    solver.generate_batch_report(str(batch_md))
    assert batch_md.exists()
    assert "min_check_sf" in batch_md.read_text(encoding="utf-8")

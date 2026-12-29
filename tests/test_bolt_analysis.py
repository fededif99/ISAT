"""
Comprehensive test suite for bolt_analysis / isat.checks.bolt_group.
Tests cover every bug identified in the original AS4100 scripts as well as
aerospace fastener/plate checks, equilibrium invariants, and beam_fea bridging.
"""

from types import SimpleNamespace

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pytest

from bolt_analysis import (
    BoltPattern,
    DesignFactors,
    Fastener,
    JointLoad,
    Plate,
    analyze_joint,
    check_beam_support,
    distribute_loads,
    interaction_factor,
    load_from_beam_cut,
    load_from_beam_reaction,
)


def test_moment_axis_pairing_2x2_pure_fy_at_height():
    pat = BoltPattern.rectangular(2, 2, pitch_x=100.0, pitch_y=200.0, centered=True)
    load = JointLoad.force_at(Fy=15_000.0, point=(0.0, 0.0, 150.0))
    bl = distribute_loads(pat, np.ones(4), load, method="elastic")

    expected = np.array([5625.0, 5625.0, -5625.0, -5625.0])
    np.testing.assert_allclose(bl.P_signed, expected, atol=1e-9)
    np.testing.assert_allclose(bl.P, np.array([5625.0, 5625.0, 0.0, 0.0]), atol=1e-9)


def test_bolts_on_axis_have_no_nan():
    pat3 = BoltPattern.rectangular(3, 3, pitch_x=100.0, pitch_y=100.0, centered=True)
    f = Fastener.from_material(16.0, "alloy_steel_160ksi", pitch=2.0)
    load = JointLoad.force_at(Fx=10_000.0, Fy=15_000.0, Fz=10_000.0, point=(0.0, 0.0, 150.0))
    res = analyze_joint(pat3, load, f)
    assert res.table["P"].notna().all()
    assert res.table["MS_tension"].notna().all()
    assert res.table["MS_combined"].notna().all()
    assert np.isclose(res.bolt_loads.P_signed[4], 10_000.0 / 9.0)


def test_compression_not_treated_as_tension_in_interaction():
    pat = BoltPattern.rectangular(2, 2, 100.0, 100.0, centered=True)
    f = Fastener.from_material(10.0, "alloy_steel_160ksi", pitch=1.5)
    load = JointLoad(Fx=5_000.0, Fz=-20_000.0)
    res = analyze_joint(pat, load, f)
    assert np.all(res.bolt_loads.P_signed < 0)
    assert np.all(res.bolt_loads.P == 0.0)
    assert np.all(np.isinf(res.table["MS_tension"]))
    np.testing.assert_allclose(res.table["MS_combined"], res.table["MS_shear"], rtol=1e-6)


def test_elastic_equilibrium_unsymmetric_custom_pattern():
    pat = BoltPattern.custom([[100, 100], [200, 200], [300, 100], [100, 300]])
    weights = np.array([1.0, 1.5, 1.0, 2.0])
    load = JointLoad(
        Fx=4_000.0, Fy=-3_000.0, Fz=8_000.0,
        Mx=500_000.0, My=-300_000.0, Mz=200_000.0,
        ref=(150.0, 150.0, 0.0),
    )
    bl = distribute_loads(pat, weights, load, method="elastic")

    xc, yc = bl.centroid
    M_applied = load.moment_about((xc, yc, 0.0))
    dx, dy = pat.x - xc, pat.y - yc

    np.testing.assert_allclose(bl.Qx.sum(), load.Fx, atol=1e-8)
    np.testing.assert_allclose(bl.Qy.sum(), load.Fy, atol=1e-8)
    np.testing.assert_allclose(np.sum(dx * bl.Qy - dy * bl.Qx), M_applied[2], atol=1e-6)
    np.testing.assert_allclose(bl.P_signed.sum(), load.Fz, atol=1e-8)
    np.testing.assert_allclose(np.sum(bl.P_signed * dy), M_applied[0], atol=1e-6)
    np.testing.assert_allclose(-np.sum(bl.P_signed * dx), M_applied[1], atol=1e-6)


def test_heel_method_equilibrium_and_fallback():
    pat = BoltPattern.rectangular(2, 2, pitch_x=100.0, pitch_y=200.0, centered=True)
    load = JointLoad(Fz=5_000.0, Mx=1_000_000.0, ref=(0.0, 0.0, 0.0))
    bl = distribute_loads(pat, np.ones(4), load, method="heel", heel_point=(0.0, -100.0), heel_angle_deg=0.0)
    assert bl.method == "heel"
    np.testing.assert_allclose(bl.P_signed[:2], 0.0, atol=1e-9)
    C = bl.info["C_heel"]
    assert np.isclose(bl.P_signed.sum() - C, load.Fz, atol=1e-8)
    M_heel = load.moment_about((0.0, -100.0, 0.0))[0]
    np.testing.assert_allclose(np.sum(bl.P_signed * bl.info["d"]), M_heel, atol=1e-6)

    load_open = JointLoad(Fz=10_000.0)
    with pytest.warns(UserWarning, match="opens the whole joint"):
        bl_open = distribute_loads(
            pat, np.ones(4), load_open, method="heel",
            heel_point=(0.0, -100.0), heel_angle_deg=0.0,
        )
    assert "fallback" in bl_open.method
    np.testing.assert_allclose(bl_open.P_signed, 2500.0, atol=1e-9)


def test_in_plane_torsion():
    pat = BoltPattern.circular(diameter=200.0, num_bolts=4, offset_angle_deg=0.0)
    load = JointLoad(Mz=400_000.0)
    bl = distribute_loads(pat, np.ones(4), load)
    np.testing.assert_allclose(bl.Q, 1000.0, atol=1e-8)
    np.testing.assert_allclose(bl.Qx.sum(), 0.0, atol=1e-8)
    np.testing.assert_allclose(bl.Qy.sum(), 0.0, atol=1e-8)


def test_zero_load_no_div_by_zero():
    pat = BoltPattern.rectangular(2, 2, 100.0, 100.0, centered=True)
    f = Fastener.from_material(10.0, "alloy_steel_160ksi", pitch=1.5)
    res = analyze_joint(pat, JointLoad(), f)
    assert res.passed
    assert np.isinf(res.min_margin)


def test_iso_stress_area_corrected():
    f = Fastener.from_material(16.0, "iso_8.8", pitch=2.0)
    assert np.isclose(f.stress_area, np.pi / 4 * (16.0 - 0.938194 * 2.0) ** 2, rtol=1e-12)
    assert np.isclose(f.minor_area, np.pi / 4 * (16.0 - 1.226869 * 2.0) ** 2, rtol=1e-12)


def test_interaction_factor_cubic_quadratic():
    k = interaction_factor(Rs=0.6, Rt=0.5, a=3.0, b=2.0)
    lhs = (k[0] * 0.6) ** 3 + (k[0] * 0.5) ** 2
    assert np.isclose(lhs, 1.0, atol=1e-9)
    assert np.isclose(interaction_factor(0.5, 0.0, 3.0, 2.0)[0], 2.0, atol=1e-9)
    assert np.isclose(interaction_factor(0.0, 0.5, 3.0, 2.0)[0], 2.0, atol=1e-9)


def test_plate_bearing_and_shear_out():
    pat = BoltPattern.rectangular(1, 2, 100.0, 50.0, centered=True)
    f = Fastener.from_material(6.35, "alloy_steel_160ksi", pitch=0.907)
    plate = Plate(
        t=3.2, F_bru_15=520.0, F_bru_20=690.0, F_bry_15=440.0, F_bry_20=520.0,
        F_su=310.0, edge_distance=11.1125, name="2024-T3 skin",
    )
    fbru, msg = plate.bearing_ultimate(6.35)
    assert msg is None
    assert np.isclose(fbru, 605.0, atol=1e-6)

    load = JointLoad(Fx=2000.0)
    factors = DesignFactors(ultimate=1.5, fitting=1.15)
    res = analyze_joint(pat, load, f, plates=[plate], factors=factors)
    assert "MS_bearing[2024-T3 skin]" in res.table.columns
    assert "MS_bearing_yield[2024-T3 skin]" in res.table.columns
    assert "MS_shear_out[2024-T3 skin]" in res.table.columns
    assert res.passed


def test_plotting_runs_headless():
    pat = BoltPattern.circular(120.0, 6)
    f = Fastener.from_material(8.0, "ti_6al_4v", pitch=1.25)
    load = JointLoad.force_at(Fy=5_000.0, Fz=2_000.0, point=(0.0, 0.0, 50.0))
    res = analyze_joint(pat, load, f)
    ax = res.plot()
    assert ax is not None
    plt.close(ax.figure)


def test_beam_fea_reaction_and_cut_match_cantilever():
    P = 5000.0
    L = 1000.0
    fake_solver = SimpleNamespace(
        reactions=np.array([0.0, P, P * L, 0.0, 0.0, 0.0]),
        displacements=np.zeros(6),
        mesh=SimpleNamespace(num_elements=1),
        calculate_internal_forces=lambda num_points=101: {
            "path_positions": np.array([0.0, L]),
            "axial_forces": np.array([0.0, 0.0]),
            "shear_forces": np.array([P, P]),
            "bending_moments": np.array([-P * L, 0.0]),
        },
    )

    j_reac = load_from_beam_reaction(fake_solver, node=0, axis_map="end_plate", outward_sign=1)
    j_cut = load_from_beam_cut(fake_solver, position=0.0, axis_map="end_plate", outward_sign=1)

    assert np.isclose(j_reac.Fy, -P)
    assert np.isclose(j_reac.Mx, P * L)
    assert np.isclose(j_cut.Mx, P * L)

    pat = BoltPattern.rectangular(2, 2, pitch_x=80.0, pitch_y=120.0, centered=True)
    f = Fastener.from_material(10.0, "alloy_steel_160ksi", pitch=1.5)
    res = check_beam_support(fake_solver, node=0, pattern=pat, fastener=f)
    assert res.bolt_loads.P_signed[2] > 0
    assert res.bolt_loads.P_signed[3] > 0
    assert res.bolt_loads.P_signed[0] < 0
    assert res.bolt_loads.P_signed[1] < 0

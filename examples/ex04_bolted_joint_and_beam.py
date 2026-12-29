"""
Example 04: Unified ISAT Workflow — Beam FEA + Bolted Support & Splice Checks
=============================================================================
Demonstrates running a beam static & batch analysis with attached bolted-joint
checks at the root support and midspan splice.
"""

import warnings
from isat import (
    BeamSolver,
    BoltJointCheck,
    BoltPattern,
    BoundaryConditionSet,
    DesignFactors,
    Fastener,
    LoadCase,
    Mesh,
    Plate,
    get_material,
    i_beam,
)


def main():
    mesh = Mesh.from_path([(0.0, 0.0), (1200.0, 0.0)], elements_per_segment=12)
    mat = get_material("aluminum_7075")
    sec = i_beam(flange_width=90.0, total_height=150.0, web_thickness=8.0, flange_thickness=12.0)

    solver = BeamSolver(mesh, mat, sec, element_type="timoshenko")

    pattern = BoltPattern.rectangular(2, 3, pitch_x=55.0, pitch_y=55.0, centered=True, name="2x3 End Flange")
    fastener = Fastener.from_material(12.0, "alloy_steel_160ksi", pitch=1.75)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        plate = Plate.from_material(mat, t=12.0, edge_distance=24.0, name="7075-T6 Flange")

    factors = DesignFactors(ultimate=1.5, fitting=1.15)

    solver.attach_check(
        BoltJointCheck(
            name="Root Support Joint",
            node=0,
            pattern=pattern,
            fastener=fastener,
            plates=[plate],
            factors=factors,
        )
    )
    solver.attach_check(
        BoltJointCheck(
            name="Midspan Splice Joint",
            position=600.0,
            pattern=pattern,
            fastener=fastener,
            plates=[plate],
            factors=factors,
        )
    )

    bc = BoundaryConditionSet("Fixed Root")
    bc.fixed_support(0)

    lc1 = LoadCase("LC1: Downward Tip Shear")
    lc1.point_load(node=12, fy=-12_000.0)

    lc2 = LoadCase("LC2: Combined Shear + Axial Tension")
    lc2.point_load(node=12, fx=15_000.0, fy=-16_000.0)

    batch_df = solver.solve_batch([lc1, lc2], bc)
    print("=== Batch Summary (Beam + Attached Bolt Checks) ===")
    print(batch_df[["case_name", "sf", "mos", "min_check_sf", "min_check_mos", "system_sf", "governing_check"]].to_string(index=False))


if __name__ == "__main__":
    main()

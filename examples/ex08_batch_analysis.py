"""
Example 08: Parametric Batch Analysis
=====================================
Demonstrates driving a template ``LoadCase`` from a parameter table (CSV),
solving all cases in batch mode, exporting summary CSV results, and generating
a Markdown batch report — all kept inside ``examples/``.
"""

import os
import pandas as pd

from isat import (
    BatchProcessor,
    BeamSolver,
    BoundaryConditionSet,
    LoadCase,
    Mesh,
    get_material,
    rectangular,
)


def run_batch_demo():
    print("ISAT - Batch Analysis Demo")
    print("==========================\n")

    out_dir = os.path.dirname(os.path.abspath(__file__))

    # Setup Common Model
    mesh = Mesh.from_path([(0, 0), (2000, 0)], elements_per_segment=20)
    mat = get_material("aluminum_7075")
    sec = rectangular(50, 100)
    solver = BeamSolver(mesh, mat, sec)

    bc = BoundaryConditionSet("Simply Supported")
    bc.pinned_support(0)
    bc.roller_support(20)

    # 1. Define Template with Placeholders
    template = LoadCase("Parametric Template")
    template.point_load(node=10, fy="P_mid")
    template.distributed_load(x_start=0, x_end=2000, distribution="uniform", wy="W_dist")

    # 2. Create Temporary Parameter Table (simulating loading from CSV)
    param_csv = os.path.join(out_dir, "parametric_study.csv")
    param_df = pd.DataFrame(
        {
            "case_name": ["Nominal", "Heavy_Point", "Heavy_UDL", "Extreme"],
            "P_mid": [-5000, -10000, -5000, -15000],
            "W_dist": [-2.0, -2.0, -10.0, -12.0],
        }
    )
    param_df.to_csv(param_csv, index=False)

    try:
        # 3. Load and Solve
        load_cases = BatchProcessor.load_from_table(template, param_csv)
        summary = solver.solve_batch(load_cases, bc)
    finally:
        if os.path.exists(param_csv):
            os.remove(param_csv)

    print("\nBatch Summary Table:")
    print(summary.to_markdown(index=False))

    # 4. Export and Report inside examples/
    results_csv = os.path.join(out_dir, "batch_results.csv")
    report_md = os.path.join(out_dir, "batch_analysis_summary.md")
    solver.export_results(results_csv)
    solver.generate_batch_report(report_md)

    print(f"\nResults exported to '{results_csv}'")
    print(f"Summary report generated: '{report_md}'")


if __name__ == "__main__":
    run_batch_demo()

# ISAT Examples

Run any example from the repository root with your active Python interpreter:

| Script | Topic |
| --- | --- |
| [ex01_cantilever.py](ex01_cantilever.py) | Linear static cantilever I-beam, analytical check, 3D stresses & report |
| [ex02_fixed_fixed_beam.py](ex02_fixed_fixed_beam.py) | Fixed-fixed hollow tube under UDL with coarse-mesh consistent force recovery |
| [ex03_vibration.py](ex03_vibration.py) | Modal analysis of a simply supported shaft (natural frequencies & mode shapes) |
| [ex04_bolted_joint_and_beam.py](ex04_bolted_joint_and_beam.py) | Standalone 3D bolted-joint check + unified `BeamSolver` with attached support & splice `BoltJointCheck` |
| [ex05_composite_beam.py](ex05_composite_beam.py) | Classical Laminate Theory (CLT) sandwich beam, ply stresses & Tsai-Wu/Max Stress checks |
| [ex06_anisotropic_coupling.py](ex06_anisotropic_coupling.py) | Bend-extension coupling (`B11`) in asymmetric vs. symmetric composite beams |
| [ex07_angled_frame.py](ex07_angled_frame.py) | Multi-segment cranked L-frame static analysis & report |
| [ex08_batch_analysis.py](ex08_batch_analysis.py) | Parametric CSV-driven batch solve, envelope export & Markdown summary report |

Generated `.md`, `.csv`, and `*_images/` outputs inside `examples/` are ignored by Git.

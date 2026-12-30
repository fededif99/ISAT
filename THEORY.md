# Theoretical Manual and Reference

This document provides the theoretical foundation for **ISAT** (`isat.beam`, `isat.core`, `isat.checks.web_buckling`, and `isat.checks.web_cutout`), tailored for aerospace, mechanical, and naval engineering applications. It covers governing physics, finite element discretization, and numerical implementation details.

---

## 1. Governing Equations

The package support two distinct beam theories to handle structures ranging from slender wing spars to stout turbine shafts.

### 1.1 Euler-Bernoulli Beam Theory

Standard theory for slender structures (Length/Depth > 15). It assumes sections remain plane and strictly normal to the centroidal axis. In the unified model, this is recovered by setting transverse shear flexibility $\phi = 0$.

**Application:**

- Fuselage stringers and longerons
- High-aspect-ratio wing spars (uav/glider)
- Stabilizer components

**Implementation Details:**

- **Shape Functions**: Cubic Hermite polynomials are used for transverse displacement ($v$) and rotation ($\theta$), while linear shape functions handle axial ($u$) deformation.
- **Stiffness Matrix**: Derived using the Principle of Virtual Work. The bending-shear coupling terms ($12EI/L^3$) represent the restored forces from curvature, neglecting axial-bending interaction (linear theory).

**Governing Equation:**
$$ \frac{d^2}{dx^2} \left( EI \frac{d^2 w}{dx^2} \right) = q(x) $$

### 1.2 Timoshenko Beam Theory

Essential for short, deep components or high-frequency vibrations where shear deformation cannot be ignored.

**Application:**

- Gas turbine main shafts
- Engine mounting brackets
- Heavy machinery fixtures and frames

**Implementation Details:**

- **Shear Flexibility**: Introduces the non-dimensional parameter $\Phi = \frac{12EI}{G A_s L^2}$, where $A_s = \kappa A$.
- **Shear Correction ($\kappa$)**: Accounts for the non-uniform shear stress distribution.
  - Rectangular: $5/6$
  - Circular: $9/10$
  - I-Beam/Thin-walled: $\approx 0.5$ (shear primarily carried by web)
- **Locking Prevention**: The stiffness matrix is formulated using the exact solution to the Timoshenko differential equations, preventing "shear locking" in the slender limit ($\Phi \to 0$).

---

## 2. Finite Element Formulation

The system uses a 2D beam element with **3 Degrees of Freedom (DOFs)** per node, aligned with standard aeronautical structural analysis:

1. **$u$**: Axial (longitudinal) displacement
2. **$v$**: Transverse (vertical) displacement
3. **$\theta$**: Rotation in the $x$-$y$ plane

### 2.1 Coordinate Systems & Axis Conventions

- **Global System $(X, Y)$**: User-defined coordinate space.
- **Local System $(x, y)$**: Element-aligned system where $x$ runs from Node 1 to Node 2.
- **Cross-Section System $(y, z)$**:
  - $x$ is the longitudinal axis (out of page).
  - $y$ is the vertical axis (height).
  - $z$ is the lateral axis (width).
  - Moments of Inertia: $I_y$ (Inertia for bending about the $z$-axis, resisting $y$-deflection).

### 2.2 Local Stiffness & Mass Matrices

- **Stiffness ($k_{local}$)**: Uses exact formulation for both EB and Timoshenko elements.
- **Mass ($m_{local}$)**: Implements the **Consistent Mass Matrix**. This captures the inertia of the beam volume far more accurately than "Lumped Mass" methods.
  - **Euler-Bernoulli**: Standard 420-denominator matrix.
  - **Timoshenko**: High-fidelity formulation including both translational inertia and **rotational inertia** (effect of cross-section depth), adjusted by the shear flexibility parameter $\Phi$.

---

## 3. Global Assembly & Constraints

### 3.1 Direct Stiffness Assembly

Global matrices are assembled using sparse triplet formats (`coo_matrix`) for efficient memory management during large-scale structural analysis.

### 3.2 Boundary Conditions (Fixtures)

The package treats supports as **Kinematic Constraints**:

- **Fixed Fixtures**: All DOFs ($u, v, \theta$) set to zero or a prescribed value.
- **Pin Joints**: Displacement ($u, v$) constrained; rotation ($\theta$) remains free.
- **Elastic Foundations**: Modeled via `SpringSupport` classes adding to the diagonal of $K$.

---

## 4. Post-Processing & Result Recovery

### 4.1 Statically Consistent Force Recovery

For elements with distributed loads, simple interpolation of nodal displacements (homogeneous solution) is insufficient. The package implements **Internal Force Recovery** by superimposing:

1. **Homogeneous Solution**: Internal forces derived from the element's nodal displacement vector $u$ ($F_h = k_{local} \cdot u$).
2. **Particular Solution**: The contribution of intra-element distributed loads, derived via analytical integration of the load profile along the element.

This ensures that shear force $V(x)$ and bending moment $M(x)$ diagrams are accurate even with a single element per span.

### 4.2 Numerical Solvers

- **Statics**: LU-decomposition utilizing sparse CSR matrices (`spsolve`).
- **Dynamics**: Lanczos algorithm (`eigsh`) to extract the fundamental natural frequencies and mode shapes, avoiding the expensive computation of high-frequency noise.

---

## 5. Classical Laminate Theory (CLT) & Composite Beams

The package supports composite beams modelled via **Classical Laminate Theory** (CLT), following Jones (1999) and Reddy (2003).

### 5.1 Ply-Level Reduced Stiffness

For an orthotropic ply in plane stress, the reduced stiffness matrix $[Q]$ is (Jones §2.4):

$$Q_{11} = \frac{E_1}{1 - \nu_{12}\nu_{21}}, \quad Q_{22} = \frac{E_2}{1 - \nu_{12}\nu_{21}}, \quad Q_{12} = \frac{\nu_{12} E_2}{1-\nu_{12}\nu_{21}}, \quad Q_{66} = G_{12}$$

where $\nu_{21} = \nu_{12} E_2 / E_1$. For a ply at angle $\theta$ the transformed matrix $[\bar{Q}]$ is computed via standard trigonometric transformation (Jones §2.9).

### 5.2 ABD Matrix (Jones §4.2)

For a laminate with $n$ plies spanning $z \in [-t/2, t/2]$:

$$A_{ij} = \sum_k \bar{Q}_{ij}^{(k)}(z_k - z_{k-1})$$
$$B_{ij} = \frac{1}{2}\sum_k \bar{Q}_{ij}^{(k)}(z_k^2 - z_{k-1}^2)$$
$$D_{ij} = \frac{1}{3}\sum_k \bar{Q}_{ij}^{(k)}(z_k^3 - z_{k-1}^3)$$

- $[A]$: extensional stiffness (N/mm)
- $[B]$: bend-extension coupling stiffness (N) — zero for symmetric laminates
- $[D]$: bending stiffness (N·mm)

The constitutive relation is: $\{N, M\} = [ABD]\{\varepsilon^0, \kappa\}$.

### 5.3 Effective Engineering Properties (MIT OCW 16.20)

All effective moduli are derived from the **compliance matrix** $[a] = [A]^{-1}$ to correctly handle off-axis and unbalanced laminates:

$$E_x = \frac{1}{a_{11} t}, \quad E_y = \frac{1}{a_{22} t}, \quad G_{xy} = \frac{1}{a_{66} t}, \quad \nu_{xy} = -\frac{a_{12}}{a_{11}}$$

> **Note**: The simplified formula $E_x = (A_{11}A_{22} - A_{12}^2)/(A_{22}\cdot t)$ is only valid for symmetric+balanced laminates where $A_{16} = A_{26} = 0$.

The effective bending modulus uses the **full ABD inverse**:

$$E_b = \frac{12}{[ABD]^{-1}_{[3,3]} \cdot t^3}$$

This captures B-D coupling for asymmetric laminates.

### 5.4 Narrow vs. Wide Beam Assumptions

The choice of effective stiffness parameters depends on the beam's cross-sectional aspect ratio:

- **Wide Beam** (Plate-like, $\varepsilon_y = 0$): Stiffness terms $A_{11}$ and $D_{11}$ are used directly.
- **Narrow Beam** (1D Beam-like, $\sigma_y = 0$): Compliance terms $a_{11}$ and $d_{11}$ (from $[ABD]^{-1}$) are used to account for the zero-stress boundary condition on the free edges.

### 5.5 Unified Stiffness Architecture

All element matrices are derived from a unified coupled Timoshenko formulation:

$$EA = \text{Axial Stiffness (N)}, \quad ES = \text{Coupling (N·mm)}, \quad EI = \text{Bending (N·mm²)}, \quad GA_s = \text{Shear (N)}$$

Constitutive law: $\{N, M, V\} = \text{diag}([A_{coupled}], GA_s) \{\varepsilon_0, \kappa, \gamma\}$.

The element stiffness matrix $k_{local}$ is assembled from:

1. **Axial sub-matrix**: $\frac{EA}{L}\begin{bmatrix}1&-1\\-1&1\end{bmatrix}$
2. **Timoshenko bending sub-matrix**: Standard $\phi$-corrected form with $\phi = 12EI/(GA_s L^2)$.
3. **Coupling kernel**: $\frac{ES}{L}(u_2-u_1)(\theta_2-\theta_1)$ accounting for $B_{11}$ effects.

### 5.6 Transverse Shear Stress Recovery ($\tau_{xz}$)

Out-of-plane shear stress is recovered by integrating the 3D equilibrium equation layer-wise through the thickness $z$:

$$\frac{\partial \sigma_x}{\partial x} + \frac{\partial \tau_{xz}}{\partial z} = 0 \implies \tau_{xz}(z) = -\int_{-t/2}^{z} \frac{\partial \sigma_x}{\partial x} dz$$

where $\frac{\partial \sigma_x}{\partial x}$ is derived from the rate of change of mid-plane strains $\{\frac{\partial \varepsilon^0}{\partial x}, \frac{\partial \kappa}{\partial x}\}$ which are related to the axial load rate $dN/dx$ and shear force $V = dM/dx$.

### 5.7 Composite Failure Criteria

Calculated in local material coordinates $(1, 2, 12)$ and standardized on **Safety Factor (SF)**:

1. **Maximum Stress**: $SF = 1 / \max\left(\frac{\sigma_1}{X}, \frac{\sigma_2}{Y}, \frac{|\tau_{12}|}{S}, \frac{|\tau_{13}|}{S_{13}}, \frac{|\tau_{23}|}{S_{23}}\right)$
2. **Tsai-Hill**: $SF = 1 / \sqrt{\left(\frac{\sigma_1}{X}\right)^2 - \frac{\sigma_1\sigma_2}{X^2} + \left(\frac{\sigma_2}{Y}\right)^2 + \left(\frac{\tau_{12}}{S}\right)^2 + \left(\frac{\tau_{13}}{S_{13}}\right)^2 + \left(\frac{\tau_{23}}{S_{23}}\right)^2}$
3. **Tsai-Wu**: Evaluated as the positive root of the failure tensor polynomial to determine the critical $SF$.

### 5.8 Composite References

1. R. M. Jones, *Mechanics of Composite Materials*, 2nd ed., 1999.
2. J. N. Reddy, *Mechanics of Laminated Composite Plates and Shells*, 2003.
3. L. P. Kollár & G. S. Springer, *Mechanics of Composite Structural Elements*, 2003.
4. MIT OCW 16.20 Structural Mechanics — CLT lecture notes.

---

## 6. Flat-Web Buckling & Strength (`isat.checks.web_buckling`)

Thin beam and spar webs are checked as flat rectangular plates of clear height $h_w$, thickness $t_w$, and stiffener spacing $a$ (aspect ratio $\alpha = a/h_w$; $a = \infty$ when unstiffened), following Bruhn Chapter C5 and Gerard & Becker (NACA TN 3781).

### 6.1 Elastic Critical Stress

$$F_{cr,e} = k \, \frac{\pi^2 E}{12(1-\nu^2)} \left(\frac{t_w}{h_w}\right)^2$$

| Coefficient | Simply supported (4 edges) | Long-panel limit |
| --- | --- | --- |
| Shear $k_s$ | $5.34 + 4/\alpha^2$ ($\alpha \ge 1$); $4.0 + 5.34/\alpha^2$ ($\alpha < 1$) | 5.34 |
| Compression $k_c$ | $4.0$ ($\alpha \ge 1$); $(\alpha + 1/\alpha)^2$ ($\alpha < 1$) | 4.00 |
| Bending $k_b$ | $23.9$ ($\alpha \ge 0.683$); short-panel fit below | 23.9 |

Clamped and clamped-flange restraints raise the long-panel limits to $k_s = 8.98$, $k_c = 6.97$, and $k_b = 39.6$. Free-edge stems (T-beam web, angle leg) use $k_c = 0.425$ (SS) or $1.277$ (clamped). The `clamped_flanges` shear curve and the short-panel bending fit are smooth curve fits to Bruhn Fig. C5.11 / C5.14 and should be confirmed against the source charts for final sizing.

### 6.2 Plasticity

Inelastic buckling uses a Johnson-Ostenfeld knockdown by default (with $F_{lim} = F_{cy}$ for normal stress, $F_{sy}$ for shear):

$$F_{cr} = \begin{cases} F_{cr,e} & F_{cr,e} \le 0.5\,F_{lim} \\ F_{lim}\left(1 - \dfrac{F_{lim}}{4 F_{cr,e}}\right) & F_{cr,e} > 0.5\,F_{lim} \end{cases}$$

### 6.3 Combined Loading — Bruhn Ch. C5 Interaction

With stress ratios $R_c = f_c/F_{ccr}$, $R_b = f_b/F_{bcr}$, $R_s = f_s/F_{scr}$ (factored demand), Bruhn gives the pairwise boundaries:

- §C5.9 compression + bending: $R_c + R_b^{1.75} = 1$
- §C5.10 bending + shear: $R_b^2 + R_s^2 = 1$
- §C5.11 compression + shear: $R_c + R_s^2 = 1 \;\Rightarrow\; \mathrm{SF} = \dfrac{2}{R_c + \sqrt{R_c^2 + 4R_s^2}}$

Bruhn presents the three-way case (§C5.12, Fig. C5.19) as charts only. ISAT's default `bruhn_c5` method uses the following surface, which reduces exactly to all three pairwise boundaries and gives elliptical constant-$R_c$ contours in the $(R_b, R_s)$ plane:

$$\frac{(kR_b)^2}{(1 - kR_c)^{2/1.75}} + \frac{(kR_s)^2}{1 - kR_c} = 1, \qquad \mathrm{SF} = k, \quad \mathrm{MoS} = k - 1$$

> **Note**: The three-way surface is an interpolation consistent with the C5 boundaries, not an equation printed in Bruhn. Validate against Fig. C5.19 for critical applications, or use `interaction_method="conservative_linear_normal"` ($[(R_c + R_b)^2 + R_s^2]^{-1/2}$).

### 6.4 Section Stresses

From beam internal forces $(N, V, M)$, the clear-web edge stresses (compression positive) are $\sigma = -N/A + M y / I$ at $y_{web,top}$ and $y_{web,bot}$. The mean is taken as $f_c$ and half the difference as $f_b$; average web shear is $f_s = V / (n_{webs} h_w t_w)$, with peak shear $VQ/(I\,n_{webs} t_w)$ used for the shear yield check.

### 6.5 Strength, Post-Buckling & Concentrated Loads

- **Shear yield (limit)** $F_{sy} = F_{ty}/\sqrt{3}$ unless overridden; **shear rupture (ultimate)** $F_{su}$ (default estimate $0.6\,F_{tu}$ with a report note).
- **Web-toe von Mises (limit)**: $\sqrt{\sigma^2 + 3\tau^2} \le F_{ty}$ at flange-web junctions.
- **Tension field (optional, ultimate)**: for stiffened panels with $\alpha \le 3$, $F_{s,tf} = F_{sy}\left[C_v + \dfrac{1 - C_v}{1.15\sqrt{1 + \alpha^2}}\right]$, $C_v = \min(F_{scr}/F_{sy}, 1)$.
- **Web local yielding (limit)**: $R = F_{ty}\,t_w\,(l_b + c\,t_f)$, $c = 5$ interior / $2.5$ end.
- **Web crippling (ultimate)**: AISC 360 J10.3 dimensionless form (interior vs. end, $l_b/d$ branches).

### 6.6 Design Factors

`WebDesignFactors` applies $k_{ult}$ (default 1.5) to ultimate checks and $k_{yield}$ to limit checks. `buckling_basis="ultimate"` requires no initial buckling below ultimate load; `"limit"` permits buckling above limit load while collapse, rupture, and crippling remain checked at ultimate.

### 6.7 References

1. E. F. Bruhn, *Analysis and Design of Flight Vehicle Structures*, Ch. C5 (flat sheet buckling) and Ch. C11 (tension field webs).
2. G. Gerard & H. Becker, *Handbook of Structural Stability, Part I — Buckling of Flat Plates*, NACA TN 3781, 1957.
3. AISC 360, *Specification for Structural Steel Buildings*, Ch. G (shear) and J10 (concentrated forces).

---

## 7. Perforated Webs, Vierendeel Tee Analysis & Lightening Holes (`isat.checks.web_cutout`)

Web openings (`circular`, `rectangular` with corner radius $r_c$, and elongated `slot`) split top-and-bottom flanged sections (`IBeamSection`, `CChannelSection`, `BoxSection`) into upper and lower net **Tee sections** separated by the cutout void.

### 7.1 Net-Section Equilibrium & Tee Shear Split

Using exact piecewise-rectangular integration (handling optional horizontal reinforcing bars additively), each Tee has area $A_i$, global centroid $y_i$, local inertia $I_i$, and equal-area plastic modulus $Z_{p,i}$. With net centroid $y_{\text{net}}$ and shifted moment $M_{\text{net}} = M + N y_{\text{net}}$ (under ISAT sign convention $N>0$ tension, $M>0$ sagging):

$$N_i = A_i\left(\frac{N}{A_{\text{net}}} - \frac{M_{\text{net}}(y_i - y_{\text{net}})}{I_{\text{net}}}\right), \qquad M_{p,i} = M_{\text{net}}\frac{I_i}{I_{\text{net}}}$$

Transverse shear $V$ divides between the upper and lower Tees by coupled Euler-Bernoulli flexural and Timoshenko shear compliance over the effective Vierendeel length $a_{0,\text{eff}} = a_0 - 1.10\,r_c$:

$$C_i = \frac{a_{0,\text{eff}}^3}{12 E I_i} + \frac{a_{0,\text{eff}}}{G A_{\text{web},i}}, \qquad V_i = V \frac{1/C_i}{1/C_{\text{top}} + 1/C_{\text{bot}}}, \qquad M_{v,i} = \frac{|V_i|\,a_{0,\text{eff}}}{2}$$

### 7.2 Vierendeel Strength, Stem Buckling & Stress Concentration ($K_t$)

- **Net-section shear**: $V_i / A_{\text{web},i}$ checked against $F_{sy}$ (limit) and $F_{su}$ (ultimate).
- **Corner von Mises yield (limit)**: combines primary + Vierendeel normal stress with average Tee shear at the cutout edge ($\sqrt{\sigma^2 + 3\tau^2} \le F_{ty}$).
- **Plastic Vierendeel $M\text{–}V\text{–}N$ interaction (ultimate, Darwin / AISC DG2)**:
  $$\left(\frac{|N_i|}{N_{\text{cap}}} + \frac{|M_{p,i}| + M_{v,i}}{M_{\text{cap}}}\right)^3 + \left(\frac{|V_i|}{V_{\text{cap}}}\right)^3 \le 1$$
- **Tee-stem local compression buckling**: unreinforced free cutout edges use Bruhn Ch. C5 flange coefficients ($k_c = 0.425 + (s_{bk}/a_{\text{stem}})^2$ SS; $1.277 + (s_{bk}/a_{\text{stem}})^2$ clamped); stiffened/flanged openings use 4-edge supported plate coefficients, both with Johnson-Ostenfeld plasticity knockdown.
- **Elastic $K_t$ screening**: circular holes use finite-width plate $K_{t,\text{normal}}(\lambda)$ and $K_{t,\text{shear}} = 4.0$; radiused rectangular/slot openings use elliptical-notch estimates $K_{t,n} = 1 + 2\sqrt{h_0/(2r_c)}$ and $K_{t,s} = 2 + 2\sqrt{(a_{0,\text{eff}} + h_0)/(4r_c)}$.

### 7.3 Web-Post Checks & Bruhn §C10.18 Flanged Lightening Holes

When center-to-center spacing $s_p$ is specified (or inferred across multiple openings on a `BeamSolver`), clear web post $c = s_p - a_0$ is checked for horizontal shear $V_p = |V| s_p / (y_{\text{top}} - y_{\text{bot}})$ (limit yield, ultimate rupture, and 4-edge SS shear buckling). For circular holes with formed $45^\circ$ flanges of width $B$ (`flange_width_45`), **Bruhn Ch. C10 §C10.18 Eq. (C10.18)** (Kuhn, NACA ARR L-323) is also evaluated:

$$q_{\text{all}} = k\,t_w\left[f_{sh}\left(1 - \left(\frac{D}{h_w}\right)^2\right) + f_{sc}\sqrt{\frac{D}{h_w}}\right]\frac{c - 2B}{s_p}, \qquad k = 0.85 - 0.0006\frac{h_w}{t_w}$$

*(Note: ISAT evaluates $f_{sh}$ and $f_{sc}$ via Johnson-plasticity-adjusted long-plate clamped-flange shear buckling stress, which is conservative relative to the empirical 24S-T collapsing curves in Bruhn Fig. C10.20.)*

### 7.4 References

1. E. F. Bruhn, *Analysis and Design of Flight Vehicle Structures*, Ch. C10 §C10.18 (flanged lightening holes) and Ch. D3 §D3.6 / §D3.15 (cutouts & corner radii).
2. M. C.-Y. Niu, *Airframe Stress Analysis and Sizing*, Ch. 7 (cutouts & reinforced webs).
3. D. Darwin, *Steel and Composite Beams with Web Openings*, AISC Design Guide 2, 1990.

---

## 8. Validation References

Verified against industry-standard benchmarks:

1. **Roark's Formulas for Stress and Strain**: Analytical deflection of aerospace-grade sections.
2. **Timoshenko, Vibration Problems in Engineering**: Exact solutions for shaft critical speeds.
3. **Bruhn Ch. C5**: Pairwise flat-plate interaction boundaries (§C5.9–C5.11) in `tests/test_web_buckling.py`.
4. **Cutout equilibrium & Bruhn §C10.18**: Net-Tee statics, `a_eff`, `K_t`, and flanged-hole checks in `tests/test_web_cutout.py`.

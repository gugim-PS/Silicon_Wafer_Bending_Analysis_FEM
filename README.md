# Silicon Wafer Bending Analysis Using Kirchhoff–Morley FEM

A Python-based finite element model for investigating the bending stress and out-of-plane displacement of a 300 mm silicon wafer under a normal load with three finite support footprints.

## 1. Overview

This project uses a linear Kirchhoff–Love thin-plate formulation with nonconforming Morley triangular elements to calculate wafer deformation, surface bending stresses, and the maximum principal tensile stress across both wafer surfaces.

The reference case uses a normal force of 0.0682 N. A comparison case with 0.778 N can also be reproduced using the command-line interface.

## 2. Model configuration

| Parameter | Value |
| --- | ---: |
| Wafer diameter | 300 mm |
| Wafer thickness | 1.0 mm |
| Young's modulus (isotropic approximation) | 130 GPa |
| Poisson's ratio | 0.28 |
| Normal force | 0.0682 N (+z) |
| Nominal mesh spacing | 2.5 mm |
| Mesh nodes | 11,573 |
| Morley triangular elements | 22,763 |
| Displacement and slope DOFs | 45,908 |
| Support footprint width (circumferential) | 10 mm |
| Support footprint depth (radial, assumed) | 3 mm |
| Load distribution radius | 12 mm |
| Support condition | Three bilateral mean-displacement constraints |
| Contour color intervals | 20 |

The wafer is oriented vertically in the x–y plane, with z normal to its surface. Gravity acts in the wafer plane and is excluded from the bending-only model. The support centers are (-120, -90), (120, -90), and (0, -150) mm. The normal force is distributed over a finite region near (0, 150) mm.

## 3. Governing equations

### 3.1 Equivalent normal load

The reference normal load magnitude was obtained from the previously supplied force-balance expression:

$$
F_{\mathrm{top}}=\frac{F_z-F_y\tan\theta}{2}
$$

For the assumed inclination of 12 degrees, with the supplied force components:

$$
\left|F_{\mathrm{top}}\right|=\left|\frac{0.0289-0.778\tan(12^\circ)}{2}\right|\approx 0.0682\ \mathrm{N}
$$

The load magnitude is applied in the positive z direction in the bending solver. The sign from the original force balance depends on its coordinate convention. The inclination is an assumption, not a separately verified measurement.

### 3.2 Thin-plate bending

For an isotropic, homogeneous plate, the flexural rigidity is

$$
D=\frac{Et^3}{12(1-\nu^2)}.
$$

The governing equation for transverse deflection is

$$
D\nabla^4 w=q(x,y),
$$

where w is the out-of-plane displacement and q is the transverse load per unit area. The bending rigidity matrix is

$$
\mathbf D_b=D\begin{bmatrix}
1&\nu&0\\
\nu&1&0\\
0&0&(1-\nu)/2
\end{bmatrix}.
$$

### 3.3 Morley finite element discretization

Each triangular element uses six degrees of freedom: three vertex deflections and three edge-normal slopes. A quadratic polynomial represents the local deflection field.

$$
w_e(x,y)=a_0+a_1x+a_2y+a_3x^2+a_4xy+a_5y^2.
$$

The curvature convention used by the code is

$$
\boldsymbol\kappa=\begin{bmatrix}
w_{,xx}\\ w_{,yy}\\ 2w_{,xy}
\end{bmatrix}=\mathbf B_e\mathbf u_e.
$$

The element stiffness matrix is

$$
\mathbf K_e=\int_{\Omega_e}\mathbf B_e^T\mathbf D_b\mathbf B_e\,dA
=A_e\mathbf B_e^T\mathbf D_b\mathbf B_e.
$$

### 3.4 Load and support constraints

The force is distributed among nodes using normalized compact weights. With $r_i$ measured from the top loading point and $a = 12$ mm, the unnormalized weight is

$$
\widetilde{p}_i = \left(1-\frac{r_i^2}{a^2}\right)^2, \quad r_i < a
$$

$$
\widetilde{p}_i = 0, \quad r_i \geq a
$$

$$
f_i=F\frac{\widetilde{p}_i}{\sum_j\widetilde{p}_j}.
$$

Each support imposes a zero mean normal displacement over its footprint, approximated using equally weighted selected mesh nodes. The constraints are bilateral, not unilateral contact constraints.

$$
\mathbf C\mathbf u=\mathbf 0.
$$

The constrained static equilibrium system is

$$
\begin{bmatrix}
\mathbf K&\mathbf C^T\\
\mathbf C&\mathbf 0
\end{bmatrix}
\begin{bmatrix}
\mathbf u\\\boldsymbol\lambda
\end{bmatrix}=
\begin{bmatrix}
\mathbf f\\\mathbf 0
\end{bmatrix}.
$$

The signed support reactions are the negatives of the Lagrange multipliers under the solver's sign convention.

### 3.5 Surface bending stresses

At a distance z from the neutral plane, the plane-stress constitutive relation gives

$$
\begin{bmatrix}
\sigma_x\\\sigma_y\\\tau_{xy}
\end{bmatrix}
=-z\frac{E}{1-\nu^2}
\begin{bmatrix}
1&\nu&0\\
\nu&1&0\\
0&0&(1-\nu)/2
\end{bmatrix}
\boldsymbol\kappa.
$$

The front and back surfaces correspond to $z=+t/2$ and $z=-t/2$, respectively. Under pure bending, their stress tensors have opposite signs.

### 3.6 Maximum principal tensile stress on both surfaces

The in-plane principal stresses on the front surface are

$$
\sigma_{1,2}=\frac{\sigma_x+\sigma_y}{2}\pm
\sqrt{\left(\frac{\sigma_x-\sigma_y}{2}\right)^2+\tau_{xy}^2}.
$$

Since the back surface stress tensor is the negative of the front surface tensor, its maximum principal stress is $-\sigma_2$. The tensile envelope over the two surfaces is therefore

$$
\boxed{\sigma_{\mathrm{tens,max}}=\max(\sigma_1,-\sigma_2)}
$$

or equivalently

$$
\boxed{
\sigma_{\mathrm{tens,max}}=
\left|\frac{\sigma_x+\sigma_y}{2}\right|+
\sqrt{\left(\frac{\sigma_x-\sigma_y}{2}\right)^2+\tau_{xy}^2}
}.
$$

This envelope is valid for the bending-only model. When membrane or thermal stresses are added, the total principal stresses must be evaluated independently at each surface.

## 4. Computational workflow

```mermaid
flowchart TD
    A[Define wafer geometry, material and normal load] --> B[Generate triangular mesh]
    B --> C[Construct Morley element stiffness matrices]
    C --> D[Assemble global stiffness matrix]
    D --> E[Apply distributed load and support constraints]
    E --> F[Solve constrained equilibrium]
    F --> G[Recover curvature and front and back stresses]
    G --> H[Calculate maximum tensile principal stress envelope]
    H --> I[Export stress and displacement contours and CSV files]
```

## 5. Reference results

The standalone solver reproduces the original 0.0682 N results.

| Result | Value |
| --- | ---: |
| Maximum tensile principal stress, both surfaces | 1.687479 MPa |
| Maximum stress location (x, y) | (0, -149.167) mm |
| Maximum absolute nodal deflection | 0.481628 mm |
| Maximum deflection location (x, y) | (0, 150) mm |
| Load-weighted mean deflection | 0.476456 mm |
| Left support reaction (+z sign) | -0.170066 N |
| Right support reaction (+z sign) | -0.168904 N |
| Bottom support reaction (+z sign) | +0.270770 N |

### 5.1 Maximum principal tensile stress contour

![Both-surface maximum tensile principal stress](results/stress_contour.png)

The peak occurs near the bottom central support. Colors represent element-level stresses; black isolines are based on area-weighted nodal averaging for visualization. The Max marker identifies the actual peak element, not a smoothed nodal value.

### 5.2 Out-of-plane displacement contour

![Out-of-plane displacement magnitude](results/displacement_contour.png)

The largest nodal displacement occurs at the top of the wafer, near the applied load. The plotted field is the displacement magnitude; the CSV retains signed nodal values.

## 6. Installation and execution

Python 3 with NumPy, SciPy and Matplotlib is required.

```bash
pip install -r requirements.txt
python wafer_bending_fem.py
```

To run the earlier 0.778 N comparison case without overwriting the reference results:

```bash
python wafer_bending_fem.py --force 0.778 --mesh 2.5 --out results_0778N
```

The output directory is `results/` by default.

## 7. Repository structure

```text
wafer_bending_fem.py
README.md
requirements.txt
results/
  stress_contour.png
  displacement_contour.png
  element_stress.csv
  nodal_displacement.csv
  summary.txt
```

## 8. Assumptions and limitations

- The model uses linear small-deflection plate theory and an isotropic silicon approximation. Silicon crystal anisotropy is not represented.
- The three support footprints are bilateral mean-displacement constraints; the radial depth of 3 mm is assumed. The mixed reaction signs indicate that passive same-side contact cannot sustain this load case without an additional retention mechanism. This is a restraint-model solution, not a verified physical contact solution.
- In-plane gravity, membrane stresses, friction, geometric nonlinearity and local three-dimensional contact stresses are omitted.
- The numerical peak stress is sensitive to mesh size and support footprint geometry. Mesh-independent fracture stress and failure criteria have not been established.
- The reported deflection is the maximum among mesh vertices, not an independently optimized continuous-field extremum.
- The larger 0.778 N case may exceed the small-deflection assumption; geometric nonlinear analysis is required to assess its physical accuracy.

## 9. Reference formulation

Kirchhoff–Love thin-plate bending theory and the nonconforming Morley triangular finite element. The implementation is consolidated from the original wafer bending calculation, retaining its mesh generation, stiffness assembly, support weighting, and stress recovery algorithms.

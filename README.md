
# AE334 – Analysis of Plates

This repository contains MATLAB implementations for the analysis of thin rectangular plates using analytical methods and the Galerkin Finite Element Method (FEM), based on Kirchhoff-Love plate theory.

## 1. Analytical Solutions

Analytical solutions are developed using polynomial approximations for transverse displacement under different boundary conditions.

The repository includes:

- Third-order polynomial approximation for simply supported plates.
- Fourth-order polynomial approximation for simply supported plates.
- Third-order polynomial approximation for clamped plates.
- Fourth-order polynomial approximation for clamped plates.

## 2. Galerkin Finite Element Method

A Galerkin FEM framework is implemented in MATLAB for Kirchhoff-Love thin plate bending under uniformly distributed transverse loading.

### Problem Description

Consider a rectangular plate of length $a$, width $b$, and thickness $h$, subjected to a uniformly distributed transverse load $q_z$.

The flexural rigidity is given by:

$$
D = \frac{Eh^3}{12(1-\nu^2)}
$$

where:

- $E$ – Young's modulus
- $\nu$ – Poisson's ratio
- $h$ – Plate thickness
- $D$ – Flexural rigidity

### Galerkin Weak Formulation

The governing weak formulation is:

$$
B(w,\delta w)=F(\delta w)
$$

The bending bilinear form is:

$$
\begin{aligned}
B(w,\delta w)=D\int_A [&w_{,xx}\delta w_{,xx}
+w_{,yy}\delta w_{,yy}\\
&+\nu(w_{,xx}\delta w_{,yy}
+w_{,yy}\delta w_{,xx})\\
&+2(1-\nu)w_{,xy}\delta w_{,xy}]\,dA
\end{aligned}
$$

The transverse loading contribution is:

$$
F(\delta w)=\int_A q_z\delta w\,dA
$$

### Finite Element Discretization

- The rectangular plate is discretized into four equal rectangular elements using a $2\times2$ mesh.
- Tensor-product cubic Hermite shape functions are used for displacement interpolation.
- Four degrees of freedom are considered at each node:

$$
\{d\}=\{w,w_{,x},w_{,y},w_{,xy}\}^T
$$

- Element stiffness matrices and force vectors are evaluated using Gauss quadrature.
- Element contributions are assembled into the global stiffness matrix and force vector.
- Essential boundary conditions are imposed before solving the global system.

### Boundary Conditions

Two configurations are implemented:

**Case 1: Simply Supported Plate**

All four edges are simply supported.

**Case 2: Clamped-Free Plate**

One edge is clamped, while the remaining three edges are free.

### Results and Visualization

The FEM implementation calculates nodal transverse displacements and reconstructs the displacement field over the plate.

The results are visualized using:

- Two-dimensional displacement contour plots.
- Three-dimensional displacement surface plots.

## 3. MATLAB Files

### Analytical Solutions

- `SS_ThirdOrderPolynomial_plots.m`
- `SS_ThirdOrderPolynomial_w_contours.m`
- `SS_FourthOrderPolynomial_plots.m`
- `SS_FourthOrderPolynomial_w_contours.m`
- `Clamped_ThirdOrderPolynomial_plots.m`
- `Clamped_ThirdOrderPolynomial_w_contours.m`
- `Clamped_FourthOrderPolynomial_plots.m`
- `Clamped_FourthOrderPolynomial_w_conoturs.m`

### Finite Element Implementation

- `FEMofplate.m` – Galerkin FEM implementation for Kirchhoff-Love plate bending.

## 4. Software Requirements

- MATLAB
- No additional toolboxes are required for the basic FEM implementation.

## 5. Applications

This repository provides a computational framework for studying thin plate bending, understanding the influence of boundary conditions, and comparing analytical and numerical approaches for structural analysis.

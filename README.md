# libquadra

### Linear Algebra · Conics · Quadric Surfaces · Parametric Mesh Generation

**A modular C11 library connecting analytical geometry to computational geometry: from the implicit equation of a quadric to an exportable triangular mesh.**

<p align="center">
  <img src="https://img.shields.io/badge/C-C11-00599C?style=for-the-badge&logo=c&logoColor=white" alt="C11">
  <img src="https://img.shields.io/badge/Build-GNU%20Make-A42E2B?style=for-the-badge&logo=gnu" alt="GNU Make">
  <img src="https://img.shields.io/badge/Output-Wavefront%20OBJ-2E8B57?style=for-the-badge" alt="Wavefront OBJ">
  <img src="https://img.shields.io/badge/Standard-ISO%20C11-blueviolet?style=for-the-badge" alt="ISO C11">
  <img src="https://img.shields.io/badge/License-MIT-lightgrey?style=for-the-badge" alt="MIT">
</p>

---

## Table of contents

1. [Overview](#overview)
2. [Notation](#notation)
3. [Module 01 — Matrix algebra (`mat`)](#module-01--matrix-algebra-mat)
4. [Module 02 — Conic sections (`conic`)](#module-02--conic-sections-conic)
5. [Module 03 — Quadric surfaces (`quadric`)](#module-03--quadric-surfaces-quadric)
6. [Module 04 — Mesh generation (`mesh`)](#module-04--mesh-generation-mesh)
7. [How the modules fit together](#how-the-modules-fit-together)
8. [Verification and testing strategy](#verification-and-testing-strategy)
9. [Project architecture](#project-architecture)
10. [Getting started](#getting-started)
11. [Applications](#applications)
12. [Roadmap](#roadmap)
13. [Contributing](#contributing)
14. [References](#references)
15. [License](#license)

---

## Overview

**libquadra** is a small, dependency-free mathematical library written in **ISO C11**. Its purpose is to make one idea concrete: a quadric surface is simultaneously

1. an **algebraic object**, the zero set of a second-degree polynomial,
2. a **geometric object**, classified by the signs of eigenvalues, and
3. a **computational object**, a parametric surface that can be sampled into a triangular mesh.

The library implements each of these views and the bridges between them:

```text
   implicit form F(p) = 0  ──────►  classification (signature, rank)
          │                                   │
          │  z = k                            │
          ▼                                   ▼
   conic section A,B,C,D,E,F        canonical equation, parameters (a, b, c)
          │                                   │
          ▼                                   ▼
   conic sampling (2D points)       parametric map S(u,v)  ──►  mesh  ──►  .obj
```

Generated meshes are exported to **Wavefront OBJ**, so they open directly in Blender, MeshLab and any OBJ-capable viewer.

---

## Notation

| Symbol | Meaning |
|---|---|
| $\mathbf{p}=(x,y,z)^T$ | point in $\mathbb{R}^3$ |
| $\tilde{\mathbf{p}}=(x,y,z,1)^T$ | homogeneous coordinates |
| $Q\in\mathbb{R}^{3\times3}$ | symmetric matrix of quadratic coefficients, $Q=Q^T$ |
| $\mathbf{l}\in\mathbb{R}^3$, $J\in\mathbb{R}$ | linear coefficients and constant term |
| $\hat{Q}\in\mathbb{R}^{4\times4}$ | homogeneous (augmented) quadric matrix |
| $\mathbf{S}(u,v)$ | parametric surface |
| $\mathcal{M}=(\mathcal{V},\mathcal{F})$ | triangular mesh: vertex set and face set |
| $\varepsilon_{\text{mach}}$ | machine epsilon of `double` ($\approx 2.2\times10^{-16}$) |

---

## Module 01 — Matrix algebra (`mat`)

The numerical foundation used by every other module.

**Features**

- Three-dimensional vectors (`Vec3`): addition, scaling, dot and cross product, norm.
- Homogeneous $4\times4$ transformation matrices (`Mat4`): translation, rotation, scaling, composition.
- Matrix inversion for `Mat4`.
- Dynamic $n\times n$ matrices (`MatN`).
- Linear system solver based on Gaussian elimination with partial pivoting.

### Homogeneous transformations

Affine maps of $\mathbb{R}^3$ are represented as a single matrix product in homogeneous coordinates:

$$
\tilde{\mathbf{p}}' = M\,\tilde{\mathbf{p}},
\qquad
M=\begin{bmatrix} R & \mathbf{t}\\ \mathbf{0}^T & 1\end{bmatrix}
$$

where $R\in\mathbb{R}^{3\times3}$ carries rotation and scaling and $\mathbf{t}$ is the translation. Composition of transformations is matrix multiplication, which is **associative but not commutative**: the order in which transformations are applied matters.

For a **rigid** transformation ($R^TR=I$, $\det R=1$) the inverse has the closed form

$$
M^{-1}=\begin{bmatrix} R^T & -R^T\mathbf{t}\\ \mathbf{0}^T & 1\end{bmatrix}
$$

which avoids a general inversion and is exact up to rounding. General affine matrices are inverted with the linear solver below.

### Linear systems

Given $A\in\mathbb{R}^{n\times n}$ and $\mathbf{b}\in\mathbb{R}^n$, the solver computes $\mathbf{x}$ such that

$$
A\mathbf{x}=\mathbf{b}
$$

Gaussian elimination reduces $A$ to upper-triangular form by row operations, followed by back substitution. **Partial pivoting** selects, at step $k$, the row $r\ge k$ maximizing $|a_{rk}|$ and swaps it into position $k$. This is equivalent to computing the factorization

$$
PA=LU,\qquad |\ell_{ij}|\le 1
$$

**Numerical properties**

- **Cost:** $\tfrac{2}{3}n^3 + O(n^2)$ floating-point operations for the factorization, $O(n^2)$ per right-hand side.
- **Stability:** partial pivoting bounds the multipliers by 1. The backward error is controlled by the *growth factor* $\rho_n$, which is $O(1)$ in practice although it can reach $2^{n-1}$ in contrived worst cases.
- **Accuracy:** the relative forward error is bounded, to first order, by

$$
\frac{\lVert\delta\mathbf{x}\rVert}{\lVert\mathbf{x}\rVert}\;\lesssim\;\kappa(A)\,\rho_n\,\varepsilon_{\text{mach}},
\qquad
\kappa(A)=\lVert A\rVert\,\lVert A^{-1}\rVert
$$

- **Singularity detection:** a pivot with magnitude below a tolerance is reported as a singular (or numerically singular) system rather than silently producing infinities.

---

## Module 02 — Conic sections (`conic`)

Representation, classification and sampling of plane curves of degree two.

### General form

$$
Ax^2+Bxy+Cy^2+Dx+Ey+F=0
$$

Equivalently, in matrix form with $\tilde{\mathbf{x}}=(x,y,1)^T$:

$$
\tilde{\mathbf{x}}^T
\underbrace{\begin{bmatrix}
A & B/2 & D/2\\
B/2 & C & E/2\\
D/2 & E/2 & F
\end{bmatrix}}_{M_3}
\tilde{\mathbf{x}}=0
$$

### Classification by invariants

Two quantities are invariant under rigid motions of the plane and therefore classify the curve independently of its position and orientation:

$$
\delta = B^2-4AC,
\qquad
\Delta_3=\det M_3
$$

**Step 1: non-degenerate conics ($\Delta_3\neq0$).** The sign of $\delta$ decides the type.

| $\delta$ | Type | Additional condition |
|:---:|---|---|
| $\delta<0$ | Ellipse | real if $(A+C)\,\Delta_3<0$; otherwise it has **no real points** |
| $\delta=0$ | Parabola | always real |
| $\delta>0$ | Hyperbola | always real |

A circle is the ellipse with $B=0$ and $A=C$.

**Step 2: degenerate conics ($\Delta_3=0$).**

| $\delta$ | Degenerate case |
|:---:|---|
| $\delta<0$ | a single point (two complex-conjugate lines meeting at a real point) |
| $\delta=0$ | two parallel lines, a double line, or the empty set |
| $\delta>0$ | two intersecting lines |

> **Why $\delta$ alone is not enough.** The discriminant $B^2-4AC$ only distinguishes the *families*. For example, $x^2+y^2+1=0$ and $x^2+y^2-1=0$ both have $\delta<0$, but the first has no real points. The determinant $\Delta_3$ and the sign test above resolve these cases.

### Features

- Automatic classification using $\delta$, $\Delta_3$ and the reality test.
- Identification of ellipse, parabola and hyperbola, including degenerate cases.
- Point sampling of the real curve for 2D visualization.

---

## Module 03 — Quadric surfaces (`quadric`)

### Implicit representation

A general quadric is the zero set of

$$
F(\mathbf{p})=\mathbf{p}^TQ\,\mathbf{p}+\mathbf{l}^T\mathbf{p}+J=0
$$

with $Q=Q^T$. Expanding, $F$ contains the six terms $x^2,y^2,z^2,xy,xz,yz$, the three linear terms and the constant, ten coefficients in total.

Using homogeneous coordinates, the whole equation collapses into a single quadratic form:

$$
\tilde{\mathbf{p}}^T\hat{Q}\,\tilde{\mathbf{p}}=0,
\qquad
\hat{Q}=\begin{bmatrix} Q & \mathbf{l}/2\\ \mathbf{l}^T/2 & J\end{bmatrix}
$$

**Surface normal.** Wherever $\nabla F\neq\mathbf{0}$, the normal is given analytically by

$$
\nabla F(\mathbf{p}) = 2Q\,\mathbf{p}+\mathbf{l}
$$

so no numerical differentiation is needed.

### Supported surfaces

| Surface | Canonical equation |
|---|---|
| Ellipsoid | $\dfrac{x^2}{a^2}+\dfrac{y^2}{b^2}+\dfrac{z^2}{c^2}=1$ |
| Elliptic cone | $\dfrac{x^2}{a^2}+\dfrac{y^2}{b^2}-\dfrac{z^2}{c^2}=0$ |
| Elliptic paraboloid | $\dfrac{x^2}{a^2}+\dfrac{y^2}{b^2}=z$ |
| Hyperbolic paraboloid | $\dfrac{x^2}{a^2}-\dfrac{y^2}{b^2}=z$ |
| One-sheet hyperboloid | $\dfrac{x^2}{a^2}+\dfrac{y^2}{b^2}-\dfrac{z^2}{c^2}=1$ |
| Two-sheet hyperboloid | $\dfrac{z^2}{c^2}-\dfrac{x^2}{a^2}-\dfrac{y^2}{b^2}=1$ |

### Classification by signature and rank

The type of a quadric is determined by the signs of the eigenvalues of $Q$ (real, since $Q$ is symmetric) and by $\det\hat{Q}$. The sign of $\det\hat{Q}$ is invariant under $F\mapsto -F$ because $\hat{Q}$ is $4\times4$.

| Surface | Eigenvalues of $Q$ | $\det\hat{Q}$ |
|---|---|:---:|
| Ellipsoid (real) | all three of the same sign | $<0$ |
| One-sheet hyperboloid | two of one sign, one of the other | $>0$ |
| Two-sheet hyperboloid | two of one sign, one of the other | $<0$ |
| Elliptic cone | two of one sign, one of the other | $=0$ |
| Elliptic paraboloid | rank 2, two nonzero of the same sign | $<0$ |
| Hyperbolic paraboloid | rank 2, two nonzero of opposite signs | $>0$ |

The one-sheet and two-sheet hyperboloids have the same eigenvalue pattern (up to an overall sign) and are separated by $\operatorname{sign}\det\hat{Q}$. Cylinders, planes and other degenerate quadrics appear when $\operatorname{rank}Q$ or $\operatorname{rank}\hat{Q}$ drops further.

### Rigid and affine transformations

If the surface is moved by an affine map $\tilde{\mathbf{p}}'=M\tilde{\mathbf{p}}$, the new implicit matrix is

$$
\hat{Q}'=M^{-T}\,\hat{Q}\,M^{-1}
$$

since $\tilde{\mathbf{p}}^T\hat{Q}\tilde{\mathbf{p}}=\tilde{\mathbf{p}}'^T\,M^{-T}\hat{Q}M^{-1}\,\tilde{\mathbf{p}}'$. For a pure rotation, this reduces to $Q'=RQR^T$. Rotations preserve the eigenvalues of $Q$, hence the *type* of the surface; only its orientation changes.

### Plane intersection and the bridge to `conic`

Fixing $z=k$ and expanding $F(x,y,k)=0$ yields a conic whose coefficients are explicit functions of $k$:

$$
\begin{aligned}
A&=Q_{11}, & B&=2Q_{12}, & C&=Q_{22},\\
D&=2Q_{13}k+l_1, & E&=2Q_{23}k+l_2, & F&=Q_{33}k^2+l_3k+J.
\end{aligned}
$$

These coefficients are passed directly to the `conic` module for classification. This gives the classical *section analysis* of each surface:

| Surface | Section $z=k$ |
|---|---|
| Ellipsoid | ellipse for $\lvert k\rvert<c$, a point at $\lvert k\rvert=c$, empty for $\lvert k\rvert>c$ |
| One-sheet hyperboloid | ellipse for every $k$ (the *waist* ellipse at $k=0$ is the smallest) |
| Two-sheet hyperboloid | empty for $\lvert k\rvert<c$, a point at $\lvert k\rvert=c$, ellipse for $\lvert k\rvert>c$ |
| Elliptic cone | a point at $k=0$, ellipse for $k\neq0$ |
| Elliptic paraboloid | empty for $k<0$, a point at $k=0$, ellipse for $k>0$ |
| Hyperbolic paraboloid | pair of intersecting lines at $k=0$, hyperbola for $k\neq0$ |

### Features

- Implicit evaluation $F(x,y,z)$ and analytic gradient.
- Classification by signature and rank.
- Rigid/affine transformation of the implicit matrix.
- Plane sections $z=k$ with automatic conic classification.

---

## Module 04 — Mesh generation (`mesh`)

Converts continuous parametric surfaces into discrete triangular meshes.

### Parametrizations

Both hyperboloids are parametrized with hyperbolic functions, which satisfy $\cosh^2v-\sinh^2v=1$. This identity is exactly what makes the parametrization satisfy the implicit equation.

**One-sheet hyperboloid**

$$
\mathbf{S}(u,v)=
\begin{bmatrix}
a\cosh v\cos u\\
b\cosh v\sin u\\
c\sinh v
\end{bmatrix},
\qquad u\in[0,2\pi),\; v\in[-v_{\max},v_{\max}]
$$

*Verification:* $\dfrac{x^2}{a^2}+\dfrac{y^2}{b^2}-\dfrac{z^2}{c^2}=\cosh^2v\,(\cos^2u+\sin^2u)-\sinh^2v=1$.

**Two-sheet hyperboloid** (each branch is generated independently)

$$
\mathbf{S}_{\pm}(u,v)=
\begin{bmatrix}
a\sinh v\cos u\\
b\sinh v\sin u\\
\pm c\cosh v
\end{bmatrix},
\qquad u\in[0,2\pi),\; v\in[0,v_{\max}]
$$

*Verification:* $\dfrac{z^2}{c^2}-\dfrac{x^2}{a^2}-\dfrac{y^2}{b^2}=\cosh^2v-\sinh^2v=1$.

At $v=0$ the whole circle of parameters $u\in[0,2\pi)$ collapses onto the single vertex $(0,0,\pm c)$. The parametrization is singular there, and the mesher handles this **pole** with a triangle fan instead of degenerate (zero-area) triangles.

### Discretization

Choose resolutions $N_u,N_v$ and sample uniformly:

$$
u_i=i\,\Delta u,\quad \Delta u=\frac{2\pi}{N_u};
\qquad
v_j=v_{\min}+j\,\Delta v,\quad \Delta v=\frac{v_{\max}-v_{\min}}{N_v}
$$

$$
\mathbf{v}_{ij}=\mathbf{S}(u_i,v_j)
$$

Because $u$ is periodic, the seam is closed by wrapping the index, $\operatorname{idx}(i,j)=j\,N_u+(i \bmod N_u)$, so no duplicate vertices are created. Each quad cell $(i,j)$ is split into two triangles:

$$
(\mathbf{v}_{i,j},\,\mathbf{v}_{i+1,j},\,\mathbf{v}_{i+1,j+1})
\quad\text{and}\quad
(\mathbf{v}_{i,j},\,\mathbf{v}_{i+1,j+1},\,\mathbf{v}_{i,j+1})
$$

giving the mesh $\mathcal{M}=(\mathcal{V},\mathcal{F})$.

### Mesh size and topology

For the one-sheet hyperboloid (an open cylinder):

| Quantity | Value |
|---|---|
| Vertices $\lvert\mathcal{V}\rvert$ | $N_u\,(N_v+1)$ |
| Triangles $\lvert\mathcal{F}\rvert$ | $2N_uN_v$ |
| Edges $\lvert\mathcal{E}\rvert$ | $N_u\,(3N_v+1)$ |
| Euler characteristic $\chi=V-E+F$ | $0$ |

$\chi=0$ matches the topology of a cylinder. Each branch of the two-sheet hyperboloid (a disk) has $\chi=1$ once the pole is a single vertex. These values are used as automated sanity checks (see below).

### Normals and orientation

The (unnormalized) normal of the parametrization is $\mathbf{S}_u\times\mathbf{S}_v$. For the one-sheet hyperboloid it evaluates in closed form to

$$
\mathbf{S}_u\times\mathbf{S}_v=\cosh v\;
\bigl(bc\cosh v\cos u,\;\; ac\cosh v\sin u,\;\; -ab\sinh v\bigr)
$$

which is parallel to $abc\,\nabla F$. The parametric and implicit descriptions therefore produce the **same normal field**, which is a useful cross-check between modules. The lower branch $\mathbf{S}_-$ is a mirror image of $\mathbf{S}_+$ and reverses orientation, so its triangle winding is flipped to keep normals consistently outward.

### Approximation error

Replacing the surface by piecewise-linear triangles gives a geometric (Hausdorff) error of order $O(h^2)$, where $h$ is the largest edge length, and a normal error of order $O(h)$. Halving the step sizes therefore reduces the positional error by about a factor of four. With uniform sampling in $v$, triangles grow quickly in area as $\cosh v$ increases, so $v_{\max}$ should be kept moderate and $N_v$ raised accordingly. Large $v_{\max}$ also risks overflow in $\cosh$ and $\sinh$ in single precision.

### Wavefront OBJ export

Vertices are written as `v x y z`, normals as `vn nx ny nz` and triangles as `f i//k j//k l//k`. Note that **OBJ indices are 1-based**.

### Features

- Parametric discretization with periodic seam closure.
- Hyperbolic parametrizations (`cosh`, `sinh`).
- Independent generation of each branch of the two-sheet hyperboloid, with pole handling.
- Analytic normals and consistent triangle orientation.
- OBJ export, viewable in Blender, MeshLab and other OBJ-capable viewers.

---

## How the modules fit together

| From | To | Mechanism |
|---|---|---|
| `mat` | `quadric` | $\hat{Q}'=M^{-T}\hat{Q}M^{-1}$ for transformed surfaces; eigen-analysis of $Q$ |
| `quadric` | `conic` | substitution $z=k$ gives conic coefficients $(A,B,C,D,E,F)$ |
| `quadric` | `mesh` | the implicit type selects the matching parametrization $\mathbf{S}(u,v)$ |
| `mat` | `mesh` | vertices are transformed by `Mat4` before export |

---

## Verification and testing strategy

The mathematics provides natural **invariants** that make strong automated tests. These are the properties the library is designed to satisfy; the automated suite is on the [roadmap](#roadmap).

| Module | Property to verify | Expected result |
|---|---|---|
| `mat` | residual $\lVert A\mathbf{x}-\mathbf{b}\rVert/\lVert\mathbf{b}\rVert$ | $\lesssim\kappa(A)\,\varepsilon_{\text{mach}}$ |
| `mat` | $MM^{-1}$ for random rigid/affine $M$ | identity within tolerance |
| `mat` | singular matrices | reported, not silently solved |
| `conic` | $x^2+y^2-1$, $x^2+y^2+1$, $y-x^2$, $xy-1$, $x^2-y^2$ | circle, empty set, parabola, hyperbola, two lines |
| `quadric` | $F(\mathbf{S}(u,v))$ over a grid of $(u,v)$ | $\lvert F\rvert\lesssim10^{-12}$ |
| `quadric` | classification invariance under random rotations | type unchanged |
| `mesh` | Euler characteristic | $\chi=0$ (one sheet), $\chi=1$ per branch (two sheets) |
| `mesh` | each edge shared by exactly two triangles (interior) | manifold mesh |
| `mesh` | normals from $\mathbf{S}_u\times\mathbf{S}_v$ vs. $\nabla F$ | parallel, same orientation |
| `mesh` | no zero-area triangles | holds, including at the pole |

---

## Project architecture

```text
libquadra/
│
├── include/
│   ├── mat.h
│   ├── conic.h
│   ├── quadric.h
│   └── mesh.h
│
├── src/
│   ├── mat.c
│   ├── conic.c
│   ├── quadric.c
│   └── mesh.c
│
├── examples/
│   └── demo.c
│
├── bin/
│
├── Makefile
├── LICENSE
└── README.md
```

| Component | Description |
|---|---|
| `include/` | Public module interfaces |
| `src/` | Core library implementations |
| `examples/` | Demonstration programs |
| `bin/` | Compiled executables |
| `Makefile` | Build automation |
| `LICENSE` | Project licensing |

Modules depend on each other in one direction only: `mat` ← `conic` ← `quadric` ← `mesh` (each arrow means "is used by"), with no circular dependencies.

---

## Getting started

### Requirements

- GCC, Clang or another C11-compatible compiler.
- GNU Make.
- The standard C math library (`libm`).

### Clone the repository

```bash
git clone https://github.com/<your-username>/libquadra.git
cd libquadra
```

### Build

```bash
make
```

### Run the demonstration

```bash
./bin/demo
```

The demonstration covers linear-system solving, conic classification, quadric analysis with plane sections, and mesh generation with OBJ export. The exported `.obj` file can be opened directly in Blender or MeshLab.

---

## Applications

- Scientific computing and numerical linear algebra.
- Computational geometry and geometric modeling.
- Computer graphics and 3D surface visualization.
- Teaching: linear algebra, analytical geometry, and the classification of conics and quadrics.
- Architectural and structural geometry, where hyperboloids appear in cooling towers and lattice shells.

---

## Roadmap

- [x] Modular C11 architecture.
- [x] Vector and matrix operations.
- [x] Linear system solving.
- [x] Conic classification.
- [x] Quadric surface representation.
- [x] Parametric mesh generation.
- [x] OBJ export.
- [ ] Automated test suite based on the invariants above.
- [ ] Complete API reference.
- [ ] Eigen-decomposition of $Q$ (Jacobi method) for automatic quadric classification.
- [ ] Adaptive tessellation driven by curvature.
- [ ] Complete API documentation and performance profiling.

---

## Contributing

Contributions, suggestions and improvements are welcome.

1. Fork the repository.
2. Create a feature branch.
3. Implement your changes and add tests that verify a mathematical invariant.
4. Submit a pull request describing the contribution and the mathematical reasoning behind it.

---

## References

1. G. H. Golub and C. F. Van Loan, *Matrix Computations*, 4th ed., Johns Hopkins University Press, 2013.
2. N. J. Higham, *Accuracy and Stability of Numerical Algorithms*, 2nd ed., SIAM, 2002.
3. G. Strang, *Linear Algebra and Its Applications*, 4th ed., Cengage, 2006.
4. M. P. do Carmo, *Differential Geometry of Curves and Surfaces*, Prentice-Hall, 1976.
5. D. Hilbert and S. Cohn-Vossen, *Geometry and the Imagination*, Chelsea, 1952.

---

## License

This project is distributed under the MIT License. See the `LICENSE` file for details.

---

<p align="center">
  <strong>libquadra</strong>
  <br>
  From mathematical equations to computational geometry.
  <br><br>
  <sub>Developed in C11 · Linear Algebra · Quadrics · Mesh Generation</sub>
</p>

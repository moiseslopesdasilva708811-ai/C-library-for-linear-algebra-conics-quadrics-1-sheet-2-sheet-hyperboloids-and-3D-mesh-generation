# libquadra

### Mathematical Computing · Linear Algebra · Computational Geometry · 3D Mesh Generation

**A modular C11 library for matrix algebra, analytical geometry, quadric surfaces and parametric 3D mesh generation.**

<p align="center">
  <img src="https://img.shields.io/badge/C-C11-00599C?style=for-the-badge&logo=c&logoColor=white" alt="C11">
  <img src="https://img.shields.io/badge/Build-GNU%20Make-A42E2B?style=for-the-badge&logo=gnu" alt="GNU Make">
  <img src="https://img.shields.io/badge/Output-Wavefront%20OBJ-2E8B57?style=for-the-badge" alt="Wavefront OBJ">
  <img src="https://img.shields.io/badge/Standard-ISO%20C11-blueviolet?style=for-the-badge" alt="ISO C11">
  <img src="https://img.shields.io/badge/License-MIT-lightgrey?style=for-the-badge" alt="MIT">
</p>

---

## Overview

**libquadra** is a modular mathematical computing library written in **C11**, designed to bridge analytical mathematics and computational geometry.

The library provides a collection of tools for linear algebra, conic classification, quadric surface analysis, geometric transformations and three-dimensional mesh generation.

Its architecture is organized into independent modules, allowing mathematical structures to be represented, evaluated, transformed and converted into discrete geometric models.

A central feature is the computational representation of **quadric surfaces**, particularly hyperboloids of one and two sheets, using implicit equations and hyperbolic parametric functions.

The generated meshes can be exported to the Wavefront OBJ format, enabling visualization and further processing in external 3D applications.

## Core modules

### 01. Matrix Algebra — `mat`

A mathematical foundation for vector operations, matrix transformations and numerical linear systems.

**Features**

- Three-dimensional vectors (`Vec3`).
- Homogeneous transformation matrices (`Mat4`).
- Translation, rotation and scaling.
- Matrix inversion.
- Dynamic matrices (`MatN`).
- Linear system solving.
- Gaussian elimination with partial pivoting.

Linear systems are represented as:

\[
A\mathbf{x}=\mathbf{b}
\]

The solution is obtained through Gaussian elimination, using partial pivoting to improve numerical stability.

Homogeneous transformations operate on:

\[
\mathbf{p}'=M\mathbf{p}
\]

This provides a unified representation for geometric transformations in three-dimensional space.

### 02. Conic Sections — `conic`

A module for representing, classifying and sampling two-dimensional conic sections.

The general second-degree equation is:

\[
Ax^2+Bxy+Cy^2+Dx+Ey+F=0
\]

Classification is initially based on the discriminant:

\[
\boxed{\Delta=B^2-4AC}
\]

| Discriminant | Geometric classification |
|:---:|---|
| \(\Delta<0\) | Elliptic type |
| \(\Delta=0\) | Parabolic type |
| \(\Delta>0\) | Hyperbolic type |

Additional analysis is required to identify degenerate cases and determine whether real points exist.

**Features**

- Automatic conic classification.
- Ellipse, parabola and hyperbola identification.
- Degenerate case handling.
- Point sampling for geometric visualization.

### 03. Quadric Surfaces — `quadric`

A module dedicated to the mathematical representation and analysis of three-dimensional second-degree surfaces.

A general quadric can be expressed as:

\[
\boxed{
F(\mathbf{p})=
\mathbf{p}^{T}Q\mathbf{p}
+\mathbf{l}^{T}\mathbf{p}+J=0
}
\]

Where:

- \(\mathbf{p}=(x,y,z)^T\) is a point in three-dimensional space.
- \(Q\) is the symmetric quadratic coefficient matrix.
- \(\mathbf{l}\) contains the linear coefficients.
- \(J\) is the independent constant.

**Supported surfaces**

| Surface | Canonical equation |
|---|---|
| Ellipsoid | \(\frac{x^2}{a^2}+\frac{y^2}{b^2}+\frac{z^2}{c^2}=1\) |
| Elliptic cone | \(\frac{x^2}{a^2}+\frac{y^2}{b^2}-\frac{z^2}{c^2}=0\) |
| Elliptic paraboloid | \(\frac{x^2}{a^2}+\frac{y^2}{b^2}=z\) |
| Hyperbolic paraboloid | \(\frac{x^2}{a^2}-\frac{y^2}{b^2}=z\) |
| One-sheet hyperboloid | \(\frac{x^2}{a^2}+\frac{y^2}{b^2}-\frac{z^2}{c^2}=1\) |
| Two-sheet hyperboloid | \(\frac{z^2}{c^2}-\frac{x^2}{a^2}-\frac{y^2}{b^2}=1\) |

**Additional capabilities**

- Implicit surface evaluation through \(F(x,y,z)\).
- Spatial rigid transformations.
- Plane intersections using \(z=k\).
- Extraction of resulting conic sections.

### 04. 3D Mesh Generation — `mesh`

A parametric tessellation module that converts continuous mathematical surfaces into discrete triangular meshes.

**Features**

- Parametric surface discretization.
- Hyperbolic functions (`cosh` and `sinh`).
- Independent generation of the two-sheet hyperboloid branches.
- Triangular mesh construction.
- Wavefront OBJ export.

The resulting geometry can be imported into:

- Blender
- MeshLab
- Three-dimensional model viewers supporting OBJ.

---

## Mathematical foundation

One of the main aspects of `libquadra` is the connection between analytical surface equations and their computational representation.

The following examples illustrate the mathematical models used in the geometric domain.

### Hyperboloid of one sheet

<details>
<summary><strong>Canonical representation and parametrization</strong></summary>

The one-sheet hyperboloid is represented by:

\[
\boxed{
\frac{x^2}{a^2}+
\frac{y^2}{b^2}-
\frac{z^2}{c^2}=1
}
\]

Its parametric representation is:

\[
\mathbf{S}(u,v)=
\begin{bmatrix}
a\cosh(v)\cos(u)\\
b\cosh(v)\sin(u)\\
c\sinh(v)
\end{bmatrix}
\]

With:

\[
u\in[0,2\pi],\qquad v\in\mathbb{R}
\]

The parameters control angular variation and vertical extension, respectively.

</details>

### Hyperboloid of two sheets

<details>
<summary><strong>Canonical representation and parametrization</strong></summary>

The two-sheet hyperboloid is represented by:

\[
\boxed{
\frac{z^2}{c^2}-
\frac{x^2}{a^2}-
\frac{y^2}{b^2}=1
}
\]

Its two independent branches can be described by:

\[
\mathbf{S}_{\pm}(u,v)=
\begin{bmatrix}
a\sinh(v)\cos(u)\\
b\sinh(v)\sin(u)\\
\pm c\cosh(v)
\end{bmatrix}
\]

With:

\[
u\in[0,2\pi],\qquad v\geq0
\]

The positive and negative signs define the upper and lower components of the surface.

</details>

### Parametric discretization

A continuous surface is converted into a finite set of vertices by sampling its parameters.

\[
u_i=u_{\min}+i\Delta u
\]

\[
v_j=v_{\min}+j\Delta v
\]

Each sampled pair produces a three-dimensional vertex:

\[
\mathbf{v}_{ij}=\mathbf{S}(u_i,v_j)
\]

The resulting vertices are connected to form triangular faces:

\[
\boxed{\mathcal{M}=(\mathcal{V},\mathcal{F})}
\]

Where:

- \(\mathcal{V}\) represents the vertex set.
- \(\mathcal{F}\) represents the triangular face set.
- \(\mathcal{M}\) represents the resulting polygonal mesh.

This process establishes the connection between analytical geometry and computational 3D representation.

### Plane intersection

The intersection between a quadric surface and a horizontal plane is obtained by fixing:

\[
z=k
\]

Substitution into the implicit equation gives:

\[
\boxed{F(x,y,k)=0}
\]

The resulting expression is a second-degree equation in two variables, allowing the intersection to be analyzed as a conic section.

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

## Getting started

### Requirements

- GCC or another C11-compatible compiler.
- GNU Make.
- Standard C mathematical library (`libm`).

### Clone the repository

```bash
git clone https://github.com/SEU-USUARIO/libquadra.git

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

The demonstration program showcases the library's mathematical and geometric operations, including matrix calculations, quadric analysis and three-dimensional mesh generation.

## Applications

`libquadra` is designed for applications involving mathematical modeling and computational geometry.

Potential application areas include:

- Scientific computing.
- Computational geometry.
- Computer graphics.
- Three-dimensional surface visualization.
- Linear algebra education.
- Analytical geometry education.
- Geometric modeling and simulation.
- Mathematical surface analysis.

## Technology stack

| Technology | Purpose |
|---|---|
| C11 | Core implementation |
| GCC | Compilation |
| GNU Make | Build automation |
| `libm` | Mathematical functions |
| Wavefront OBJ | 3D geometry interchange |
| Blender | Mesh visualization |
| MeshLab | Mesh inspection |

## Development roadmap

- [x] Modular C11 architecture.
- [x] Vector and matrix operations.
- [x] Linear system solving.
- [x] Conic classification.
- [x] Quadric surface representation.
- [x] Parametric mesh generation.
- [x] OBJ export.
- [ ] Expanded automated testing.
- [ ] Complete API reference.
- [ ] Additional geometric algorithms.
- [ ] Performance optimization.

## Contributing

Contributions, suggestions and improvements are welcome.

1. Fork the repository.
2. Create a feature branch.
3. Implement and test your changes.
4. Submit a pull request describing your contribution.

## License

This project is distributed under the MIT License. See the `LICENSE` file for details.

---

<p align="center">
  <strong>libquadra</strong>
  <br>
  From mathematical equations to computational geometry.
  <br><br>
  <sub>Developed in C11 · Mathematical Computing · Computational Geometry</sub>
</p>

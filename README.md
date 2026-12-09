
# Technical Report: Configuration-Driven Body-Fitted Cylinder Mesh Generator

## Abstract

This project presents the implementation of a two-dimensional, structured, body-fitted O-grid around a circular cylinder using C++17.

The mesh is generated through an analytical coordinate transformation from a uniform computational domain to the physical Cartesian domain. A nonlinear radial stretching function controls grid distribution while allowing the first radial spacing near the cylinder surface to be prescribed.

The complete workflow integrates:

- C++17 for mesh generation and numerical calculations.
- Bash scripting for compilation, execution, and automation.
- Python, NumPy, and Matplotlib for scientific visualization.
- An external configuration file for mesh parameters.

The example configuration generates **161,644 mesh nodes (322 × 502)** with a cylinder radius of 0.5, first radial spacing of 0.002, and outer radius of approximately 39.9224.

The objective is to develop a reproducible scientific-computing workflow and reconstruct the analytical mesh described in the original *Body Fitted Mesh* report.

The implementation is operational. However, exact numerical agreement with the historical Fortran implementation has not yet been independently verified.

---

## 1. Introduction

Structured body-fitted meshes are widely used in computational fluid dynamics (CFD) to represent curved boundaries while preserving a regular computational topology.

For flow around a circular cylinder, an O-type structured grid provides a convenient representation of the computational domain.

The grid consists of:

- Circumferential lines surrounding the cylinder.
- Radial lines extending from the cylinder surface toward the outer boundary.
- A nonuniform physical radial distribution controlled through an analytical stretching function.

The physical grid is obtained by mapping a uniform computational mesh in the $(\xi,\eta)$ coordinate system into Cartesian coordinates $(x,y)$.

### 1.1 Objectives

The principal objectives are:

1. Implement the analytical body-fitted coordinate transformation in C++17.
2. Generate a structured O-grid with configurable mesh parameters.
3. Prescribe the first radial spacing near the cylinder surface.
4. Calculate selected analytical mesh metrics, including the Jacobian.
5. Export mesh coordinates in CSV format.
6. Automate compilation and execution using Bash.
7. Generate full-domain and near-cylinder visualizations using Python.

This project focuses on mesh generation and numerical geometry. It does not implement a CFD flow solver.

---

## 2. Mathematical Formulation

### 2.1 Coordinate Transformation

The mesh is constructed using uniform computational coordinates $\xi$ and $\eta$.

The transformation from computational coordinates to physical Cartesian coordinates is defined by:

$$
r(\eta)=R\exp\left[(\eta+a)^p-a^p\right]
$$

$$
x(\xi,\eta)=r(\eta)\cos(2\pi\xi)
$$

$$
y(\xi,\eta)=r(\eta)\sin(2\pi\xi)
$$

where:

| Parameter | Description |
|---|---|
| $R$ | Cylinder radius |
| $\xi$ | Circumferential computational coordinate |
| $\eta$ | Radial computational coordinate |
| $a$ | Radial stretching parameter |
| $p$ | Radial stretching exponent |
| $r(\eta)$ | Physical radial position |

At the cylinder surface:

$$
\eta=0
$$

Therefore:

$$
r(0)=R\exp(a^p-a^p)=R
$$

This confirms that the inner computational boundary maps to the cylinder surface.

### 2.2 Computational Grid Distribution

A uniform distribution is used in the computational domain.

For the circumferential direction:

$$
\xi_i=\frac{i}{N_i}
$$

where:

$$
i=0,1,\ldots,N_i-1
$$

For the radial direction:

$$
\eta_j=j\Delta\eta
$$

where:

$$
j=0,1,\ldots,N_j-1
$$

The physical coordinates of each mesh node are:

$$
x_{j,i}=r(\eta_j)\cos(2\pi\xi_i)
$$

$$
y_{j,i}=r(\eta_j)\sin(2\pi\xi_i)
$$

The angular endpoint $\xi=1$ is excluded because it corresponds to the same physical position as $\xi=0$.

Therefore, the first and last angular indices are connected periodically without duplicating a mesh node.

The mesh contains:

$$
N_{\mathrm{total}}=N_iN_j
$$

For the selected configuration:

$$
N_{\mathrm{total}}=322\times502=161644
$$

### 2.3 Determination of Radial Computational Spacing

The physical radial spacing is controlled through the analytical stretching transformation.

The desired first radial spacing is defined as:

$$
s=r(\Delta\eta)-R
$$

Substituting the radial transformation:

$$
R+s=R\exp\left[(\Delta\eta+a)^p-a^p\right]
$$

Dividing by $R$:

$$
1+\frac{s}{R}
=\exp\left[(\Delta\eta+a)^p-a^p\right]
$$

Taking the natural logarithm:

$$
\ln\left(1+\frac{s}{R}\right)
=(\Delta\eta+a)^p-a^p
$$

Rearranging gives:

$$
(\Delta\eta+a)^p
=\ln\left(1+\frac{s}{R}\right)+a^p
$$

Thus:

$$
\boxed{
\Delta\eta=
\left[
\ln\left(1+\frac{s}{R}\right)+a^p
\right]^{1/p}-a
}
$$

This expression allows the program to calculate the computational radial spacing directly from the prescribed physical first spacing.

The outer boundary is then determined by the number of radial points and the mapping:

$$
r_{\max}
=
R\exp\left[
\left((N_j-1)\Delta\eta+a\right)^p-a^p
\right]
$$

The outer radius is therefore an output of the selected configuration rather than an independently prescribed input.

### 2.4 Radial Stretching and Derivative

The radial coordinate transformation is:

$$
r(\eta)=R\exp\left[(\eta+a)^p-a^p\right]
$$

Differentiating with respect to $\eta$:

$$
\boxed{
\frac{dr}{d\eta}
=
r(\eta)p(\eta+a)^{p-1}
}
$$

This derivative describes how physical radial spacing changes with the computational coordinate.

For the selected parameters, the radial grid spacing increases away from the cylinder, providing a finer distribution close to the surface and a coarser distribution farther away.

### 2.5 Coordinate Metrics

The coordinate transformation is:

$$
x=r(\eta)\cos(2\pi\xi)
$$

$$
y=r(\eta)\sin(2\pi\xi)
$$

The derivatives with respect to the circumferential computational coordinate are:

$$
x_{\xi}=-2\pi r\sin(2\pi\xi)
$$

$$
y_{\xi}=2\pi r\cos(2\pi\xi)
$$

The derivatives with respect to the radial computational coordinate are:

$$
x_{\eta}=\frac{dr}{d\eta}\cos(2\pi\xi)
$$

$$
y_{\eta}=\frac{dr}{d\eta}\sin(2\pi\xi)
$$

These derivatives are important for numerical methods formulated in generalized curvilinear coordinates.

### 2.6 Jacobian of the Transformation

Using the computational coordinate order $(\xi,\eta)$, the signed Jacobian is:

$$
J=
\frac{\partial(x,y)}{\partial(\xi,\eta)}
$$

Expanding the determinant:

$$
J=x_{\xi}y_{\eta}-x_{\eta}y_{\xi}
$$

Substituting the coordinate derivatives:

$$
J=
-2\pi r\frac{dr}{d\eta}
\left[
\sin^2(2\pi\xi)+\cos^2(2\pi\xi)
\right]
$$

Using the trigonometric identity:

$$
\sin^2\theta+\cos^2\theta=1
$$

The final expression becomes:

$$
\boxed{
J=-2\pi r\frac{dr}{d\eta}
}
$$

The negative sign results from the selected computational coordinate ordering.

For positive $R$, $a$, and $p$, the analytical radial mapping is monotonically increasing in the considered domain. Consequently, the Jacobian maintains the same negative sign.

A negative signed Jacobian does not, by itself, indicate an invalid mesh. Mesh validity must also be assessed through coordinate consistency, non-degeneracy, cell geometry, and appropriate numerical quality measures.

---

## 3. Numerical Implementation

### 3.1 C++17 Mesh Generator

The mesh-generation algorithm is implemented in `main.cpp`.

The program performs the following operations:

1. Reads the configuration filename from the command line.
2. Opens the input file using `std::ifstream`.
3. Extracts mesh parameters from the configuration file.
4. Converts parameter values into integer and floating-point variables.
5. Computes the radial computational spacing.
6. Generates circumferential and radial grid coordinates.
7. Calculates the analytical Jacobian along each radial ring.
8. Exports Cartesian mesh coordinates.
9. Reports selected geometric properties.

The implementation uses the C++ standard library and does not require external numerical libraries.

### 3.2 Mesh Configuration

Mesh parameters are stored externally in `mesh.cfg`.

The example configuration is:

```ini
Ni = 322
Nj = 502

radius = 0.5
a = 0.10
p = 1.30

first_radial_spacing = 0.002
```

This separation allows mesh resolution and stretching parameters to be changed without modifying the C++ source code.

### 3.3 Mesh Indexing and Output

The program uses nested loops over radial and circumferential coordinates.

The radial index is the outer loop, and the angular index is the inner loop.

A corresponding flattened array index is:

$$
k=jN_i+i
$$

The exported CSV file contains four columns:

```text
i,j,x,y
```

Each row represents one mesh node.

The streamlined implementation writes coordinates directly to the CSV file using high-precision floating-point output.

---

## 4. Automation and Software Workflow

### 4.1 Bash Automation

The Bash script `run_mesh.sh` automates the workflow.

Its responsibilities are:

- Verify that the input configuration file exists.
- Compile the C++ source code.
- Execute the mesh generator.
- Save the program's output in a log file.
- Run the Python visualization script.

The workflow is executed using:

```bash
./run_mesh.sh mesh.cfg
```

The Python virtual environment is accessed directly through:

```bash
./.venv/bin/python plot_mesh.py
```

This removes the need to manually activate the Python environment before each automated run.

### 4.2 Python Post-Processing

Python is used for mesh visualization.

The workflow uses:

- NumPy to import and organize mesh coordinates.
- Matplotlib to render the computational grid.
- PNG files to store the resulting figures.

The dimensions of the mesh are detected from the CSV indices.

The imported coordinate arrays are reshaped into:

$$
(N_j,N_i)=(502,322)
$$

Every circumferential and radial grid line is included in the visualizations.

Black grid lines on a white background are used to improve readability and consistency with the original mesh report.

---

## 5. Mesh Visualization

Three visualization views are generated from the same complete mesh.

The differences between the figures are limited to the axis ranges and viewing region. The underlying mesh coordinates remain unchanged.

### 5.1 Full Computational Domain

![Full computational domain](figures/cylinder_mesh_full.png)

**Figure 1.** Complete two-dimensional body-fitted O-grid around a circular cylinder. The computational domain extends to an outer radius of approximately 39.92.

The full-domain visualization shows the overall circular topology and radial grid distribution.

Because the physical radial spacing is much smaller near the cylinder, grid lines become visually dense in the central region.

### 5.2 Near-Cylinder Full-Circle View

![Near-cylinder full-circle mesh](figures/cylinder_mesh_near_wall.png)

**Figure 2.** Full-circle close-up around the cylinder surface, using axis limits from -0.65 to 0.65 in both Cartesian directions.

This visualization highlights the concentration of grid lines near the cylinder boundary.

### 5.3 Quarter-Circle Close-Up

![Quarter-circle near-cylinder mesh](figures/cylinder_mesh_quarter.png)

**Figure 3.** First-quadrant near-cylinder detail, using axis limits from 0 to 0.6 in both Cartesian directions.

This view provides a clearer representation of near-wall radial layers and circumferential grid distribution.

The quarter-circle image is a cropped visualization of the complete O-grid, not a separately generated quarter-sector computational mesh.

---

## 6. Numerical Results

### 6.1 Input Parameters

| Parameter | Value |
|---|---:|
| Angular mesh points, $N_i$ | 322 |
| Radial mesh points, $N_j$ | 502 |
| Cylinder radius, $R$ | 0.5 |
| Stretching parameter, $a$ | 0.10 |
| Stretching exponent, $p$ | 1.30 |
| Prescribed first radial spacing, $s$ | 0.002 |

### 6.2 Generated Mesh Properties

The successful program execution produced:

| Quantity | Result |
|---|---:|
| Total mesh nodes | 161,644 |
| Cylinder radius | 0.5 |
| First radial spacing | 0.002 |
| Outer boundary radius | 39.9224049078 |
| Minimum reported signed Jacobian | -18354.0245173 |
| Maximum reported signed Jacobian | -1.0234419853 |

The program generated the following output:

```text
Mesh generation completed
Ni = 322
Nj = 502
Total points = 161644
Cylinder radius = 0.5
First radial spacing = 0.002
Outer radius = 39.9224049078
Jacobian range = -18354.0245173 to -1.0234419853
Output: cylinder_mesh.csv
```

The calculated outer radius is consistent with the approximate outer-domain extent shown in the original mesh report.

The reported first radial spacing matches the prescribed value.

---

## 7. Verification and Validation

### 7.1 Completed Checks

The following checks were completed during development:

- Successful compilation and execution of the C++17 program.
- Successful reading of external configuration parameters.
- Correct reported mesh dimensions of 322 × 502.
- Correct total node count of 161,644.
- Reported first radial spacing equal to 0.002.
- Computed outer radius consistent with the intended domain extent.
- Analytical Jacobian evaluation during mesh generation.
- Successful CSV import into Python.
- Correct detection of mesh dimensions using NumPy.
- Successful generation of three mesh visualizations.

The generated mesh visually exhibits the expected structured O-grid topology and near-cylinder refinement.

### 7.2 Additional Verification Required

Before using the mesh in a validated numerical solver, further checks are recommended:

1. Verify all exported coordinates are finite.
2. Check radial monotonicity at every circumferential location.
3. Confirm the cylinder boundary radius at all inner-boundary nodes.
4. Verify the first radial spacing directly from exported coordinates.
5. Check periodic connectivity at the circumferential boundary.
6. Calculate discrete cell areas and detect any degenerate cells.
7. Evaluate cell aspect ratios, skewness, and orthogonality.
8. Compare generated coordinates with the original Fortran implementation.

These checks are future verification tasks and are not claimed as completed within the current implementation.

---

## 8. Discussion

The project demonstrates how an analytical mesh transformation can be integrated into a configuration-driven scientific-computing application.

### 8.1 Radial Stretching

The nonlinear radial transformation enables the grid to remain concentrated near the cylinder surface while spacing increases with radial distance.

The stretching parameters $a$ and $p$ influence this distribution.

By prescribing the first radial spacing, the computational spacing can be calculated analytically rather than selected through repeated trial and error.

### 8.2 Structured Mesh Topology

The resulting O-type grid has a regular computational indexing structure.

Its periodic circumferential coordinate and radial organization make it suitable as a starting point for studying generalized curvilinear coordinates and structured-grid numerical methods.

However, numerical suitability for a particular CFD problem requires additional mesh-quality assessment and solver-specific considerations.

### 8.3 Reproducibility

A central software-engineering improvement is the separation of configuration, computation, execution, and visualization.

The configuration file defines the mesh case.

C++ performs the numerical calculations.

Bash controls compilation and program execution.

Python provides independent post-processing.

This structure supports repeatable runs and can be extended to different grid resolutions and parameter studies.

---

## 9. Current Limitations

The current implementation has several limitations:

- The configuration parser supports a simple `key = value` format and is not a fully general input parser.
- The mesh output contains node coordinates but not explicit cell connectivity.
- The coordinate system is specialized to circular-cylinder O-grid geometry.
- Mesh-quality metrics such as cell skewness and aspect ratio are not fully evaluated in the streamlined generator.
- Exact point-by-point equivalence with the original Fortran implementation has not been demonstrated.
- No fluid-flow or heat-transfer equations are solved.

These limitations define the scope of the present project rather than representing completed numerical validations.

---

## 10. Conclusions

A structured, two-dimensional body-fitted cylinder mesh generator has been implemented using C++17, with configuration-driven parameters and automated Python visualization.

The implementation successfully generated a 322 × 502 O-grid containing 161,644 nodes.

The example mesh has a cylinder radius of 0.5, prescribed first radial spacing of 0.002, and calculated outer radius of approximately 39.9224.

The project demonstrates:

- Analytical coordinate transformation.
- Controlled radial mesh stretching.
- Structured computational indexing.
- Analytical coordinate metrics.
- Configuration-file input.
- C++ numerical implementation.
- Bash workflow automation.
- Python-based scientific visualization.

The resulting workflow provides a practical foundation for further work involving structured-grid geometry, mesh-quality verification, generalized coordinates, and numerical PDE solvers.

### Future Work

Potential extensions include:

- Independent mesh-quality diagnostics.
- Point-by-point comparison with the historical Fortran grid.
- Grid refinement and sensitivity studies.
- Export of cell-connectivity information.
- Integration with a numerical flow or heat-transfer solver.

---

## Reference and Provenance

**Primary source:** *Body Fitted Mesh*, original project report supplied by the author.

The source report provides the analytical radial mapping, recommended stretching parameters, mesh dimensions, and first radial spacing used as the basis for this implementation.

The present project reconstructs the analytical geometry and implements a separate C++17 workflow. Exact agreement with the historical Fortran source code has not been independently established.

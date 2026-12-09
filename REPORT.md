# Technical Report: Configuration-Driven Body-Fitted Cylinder Mesh Generator

## Abstract

This project implements an analytic, structured, two-dimensional body-fitted grid around a circular cylinder. The computational domain is uniform in circumferential and radial computational coordinates. A nonlinear radial transformation stretches the physical grid away from the cylinder while enforcing a specified first radial spacing. A C++17 implementation reads mesh parameters from a text configuration file, generates Cartesian mesh coordinates, reports selected diagnostics, and exports a CSV dataset. Bash automates the build and execution, while Python/NumPy/Matplotlib produces full-domain and near-cylinder views. The example configuration generates 161,644 nodes (322 × 502) with prescribed cylinder radius 0.5 and first radial spacing 0.002. The reported outer radius is 39.9224049078. The implementation is operational; exact agreement with a historical Fortran implementation remains unverified.

## 1. Objective and scope

The immediate objective was to reproduce the **mesh geometry described in an earlier “Body Fitted Mesh” report** and convert a learning exercise into a simple, reusable scientific-computing workflow. The deliverable is a coordinate generator and associated visualizations, **not** a CFD solver or an independently validated legacy-code reproduction.

The workflow separates: (i) *configuration* (`mesh.cfg`), (ii) *numerical geometry* (`main.cpp`), (iii) *execution* (`run_mesh.sh`), and (iv) *visual inspection* (`plot_mesh.py`).

## 2. Mathematical formulation

### 2.1 Coordinate transformation

The physical mesh is obtained from uniform computational coordinates `ξ` and `η`:

\[
r(\eta)=R\exp[(\eta+a)^p-a^p],\quad
x=r(\eta)\cos(2\pi\xi),\quad
y=r(\eta)\sin(2\pi\xi).
\]

`R` denotes the cylinder radius, `a` and `p` control radial stretching, and `ξ` is the normalized angular coordinate. The cylinder boundary occurs at `η=0` because `r(0)=R`.

### 2.2 Computational indexing

For `Ni` angular nodes and `Nj` radial nodes:

\[
\xi_i=i/N_i,\quad i=0,\ldots,N_i-1;
\qquad \eta_j=j\Delta\eta,\quad j=0,\ldots,N_j-1.
\]

The angular endpoint `ξ=1` is excluded to avoid duplicating the first physical location; the angular direction is periodic. The CSV export loops over `j` first and `i` second, making the flattened point index `k=jNi+i`. Python restores the shape `(Nj,Ni)` with `reshape(Nj,Ni)`.

### 2.3 Enforcing first radial spacing

Let the requested first spacing be `s = r(Δη)-R`. Solving the radial mapping gives:

\[
\Delta\eta=\left[\ln\left(\frac{R+s}{R}\right)+a^p\right]^{1/p}-a.
\]

The radial location of the outermost ring is then:

\[
r_{\max}=R\exp\left(\left[(N_j-1)\Delta\eta+a\right]^p-a^p\right).
\]

Thus `r_max` is an output, not a separately fixed input. Any change in `Nj`, `a`, `p`, or `s` can affect the outer radius.

### 2.4 Radial derivative and Jacobian

\[
\frac{dr}{d\eta}=rp(\eta+a)^{p-1},
\quad
\begin{aligned}
x_\xi&=-2\pi r\sin(2\pi\xi), & y_\xi&=2\pi r\cos(2\pi\xi),\\
x_\eta&=r'\cos(2\pi\xi), & y_\eta&=r'\sin(2\pi\xi).
\end{aligned}
\]

For the ordered computational coordinates `(ξ,η)`,

\[
J=x_\xi y_\eta-x_\eta y_\xi=-2\pi rr'.
\]

For positive `R,a,p` and nonnegative `η`, `r` and `r'` are positive, so this signed Jacobian is negative by the chosen orientation. A sign alone is not a sufficient quality assessment; the important properties include consistency, non-degeneracy and cell quality.

## 3. Implementation and automation

### 3.1 C++17 mesh generation

The implemented program:

1. Accepts one command-line argument: the configuration filename (`argv[1]`).
2. Reads simple whitespace-delimited `key = value` lines into a key/value map.
3. Converts `Ni`, `Nj`, `radius`, `a`, `p`, and `first_radial_spacing` to numerical values.
4. Checks basic parameter bounds and computes `Δη` analytically.
5. Iterates through `Nj` radial rings and `Ni` angular positions, computes `(x,y)`, and writes each coordinate to a CSV row.
6. Reports total node count, actual first spacing, outer radius and signed Jacobian range.

The generated CSV uses `std::setprecision(17)` in the streamlined implementation, retaining high precision in coordinate values.

### 3.2 Bash execution

`run_mesh.sh` validates the existence of the selected config file, compiles the program, passes the config filename to the C++ executable, redirects C++ stdout into a log, and executes the Python plotting script using the project-local virtual-environment interpreter. Bash is responsible for orchestration; the mesh mathematics are evaluated in C++.

### 3.3 Python visualization

Python loads the four CSV columns with NumPy, detects `Ni` and `Nj` from unique integer indices, and reshapes coordinate columns into `(Nj,Ni)` arrays. Matplotlib draws all `Nj` circular rings and all `Ni` radial lines in black on a white background. Three views share the same underlying mesh:

- Full domain: nominal display limits `x,y ∈ [-41,41]`.
- Full-circle near-cylinder view: axis limits narrowed around the cylinder (the latest user-supplied figure uses approximately ±0.65).
- Quarter-circle close-up: first-quadrant cropped view with limits near `[0,0.6]` based on the user's most recent local adjustment.

Unlike a distinct quarter-sector computational mesh, the third image is a **cropped visualization of the full O-grid**. No nodes are removed from the exported dataset.

## 4. Generated mesh figures

The following figures are supplied by the project owner after generating the 322 × 502 mesh and adjusting the presentation to black lines on a white background. **All mesh lines are rendered in each figure.** The quarter view is a display crop, not a change to the mesh connectivity or resolution.

### Figure 1. Complete O-type mesh

![Complete circular body-fitted mesh, outer radius near 40](figures/cylinder_mesh_full.png)

**Figure 1.** Full-domain view of the analytical O-type mesh. Grid lines become visually dense toward the cylinder because of the grid topology and the global plotting scale.

### Figure 2. Full-circle near-cylinder detail

![Full-circle mesh detail around cylinder radius 0.5](figures/cylinder_mesh_near_wall.png)

**Figure 2.** Close-up with axes approximately ±0.65, highlighting the near-wall radial clustering around the cylinder of radius 0.5.

### Figure 3. First-quadrant near-cylinder detail

![Quarter-circle close-up displaying the wall-normal and circumferential grid lines](figures/cylinder_mesh_quarter.png)

**Figure 3.** First-quadrant crop over x,y ∈ [0,0.6], showing the body-fitted geometry, radial layers and circumferential spacing more clearly.

## 5. Example case and observed results

**Configuration:**

```ini
Ni = 322
Nj = 502
radius = 0.5
a = 0.10
p = 1.30
first_radial_spacing = 0.002
```

**Actual successful run log provided by the project owner:**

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

The first radial spacing matches the prescribed value as printed; the outer radius is consistent with the earlier report's full-domain plot showing a radius of approximately 40. The reported Jacobian range is consistent in sign with the analytical orientation; this is **not** by itself a complete grid-quality verification.

## 6. Verification framework

### 6.1 Checks achieved in the documented run

- Input configuration was read and passed from Bash to C++.
- Code compiled and executed successfully under C++17.
- Program reported 322 × 502 = 161,644 mesh nodes.
- Program reported the target first radial spacing (0.002).
- Program reported an outer radius near 40.
- Python parsed the CSV as shape `(161644,4)` and detected dimensions `(Ni,Nj)=(322,502)`.
- Python rendering executed and produced mesh images; the project's author visually inspected the quarter-circle view.

### 6.2 Recommended checks before publication or numerical simulation

1. **Count and indexing:** verify `CSV rows = Ni × Nj`, unique `(i,j)` pairs, correct index ranges, and no missing nodes.
2. **Boundary radius:** ensure `sqrt(x^2+y^2) = R` for every `j=0` node to numerical tolerance.
3. **First spacing:** compute `r_1-r_0` from exported coordinates and compare against `s`.
4. **Monotonicity:** ensure radial locations increase strictly with `j`.
5. **Periodicity:** verify angular seam connectivity (last angular index connects to first without duplicating coordinates).
6. **Finite values:** reject `NaN` or infinite coordinates and derivatives.
7. **Cell quality:** evaluate signed cell areas, cell angles/skewness and aspect ratios where relevant to solver use.
8. **Legacy comparison:** compare coordinates and ordering with the original Fortran generator using a well-defined absolute/relative tolerance.

These steps are recommended procedures, **not all completed validations**.

## 7. Limitations and lessons learned

**Current limitations:** The input parser is intentionally basic and assumes spaced `key = value` lines; it does not provide production-grade diagnostics for every malformed input. The output is a coordinate table, not a solver-ready cell-connectivity format. The supplied plot views show line geometry, not flow fields. The project does not solve the Navier–Stokes or energy equations. Neither independent mesh-quality testing nor point-by-point Fortran equivalence has been demonstrated.

**Software-engineering lessons:** Externalized configuration avoids recompiling for each parameter change. Bash provides a repeatable, one-command pipeline. C++ handles the mathematical transformation and high-volume output. Python separates post-processing from geometry generation. Python's virtual environment can be invoked via its explicit path without requiring terminal activation.

## 8. Conclusion

A report-parameterized, structured O-grid mesh generator has been implemented and exercised with a 322 × 502 case. The workflow demonstrates end-to-end file-based parameter control, C++ coordinate generation, CSV export, automated execution and full-resolution scientific visualization. The next technically meaningful milestone is independent coordinate validation against the original Fortran mesh, followed by cell-quality diagnostics and use of the grid in a numerical PDE solver.

## Source note

**Primary project source:** the original user-provided one-page report, *Body Fitted Mesh*, giving the radial mapping, recommended `a=0.1`, `p=1.3`, a 322 × 502 grid, near-cylinder spacing 0.002, and full/near-cylinder visualizations. Historic Fortran implementation settings discussed separately may not match the report. This report does not imply a verified match between the two.

# Structured Body-Fitted Mesh Generation Around a Circular Cylinder

**C++17 · Bash · Python · NumPy · Matplotlib · Linux/WSL**

A small, reproducible scientific-computing project that generates a two-dimensional, structured **O-type body-fitted mesh** around a circular cylinder. Grid coordinates are constructed analytically in C++, exported as CSV, and plotted in Python. A Bash script connects configuration, compilation, execution, and plotting in a single workflow.

> **Project status:** Configuration-driven mesh generation and plotting have been exercised with the report-based 322 × 502 grid. Point-for-point agreement with the historical Fortran implementation has **not** yet been established.

## Mesh visualization

The plots below were produced from the **same 322 × 502 grid**. All 502 radial rings and 322 angular lines are drawn in black; the close-ups change only the axis limits, not the numerical resolution. The quarter-circle panel is a **cropped view** of the full O-grid, not a separately generated quarter-domain mesh.

**Full computational domain** (outer radius approximately 39.92):

![Full structured O-grid around a circular cylinder](figures/cylinder_mesh_full.png)

**Near-cylinder full-circle view** (−0.65 to 0.65 on each axis):

![Full-circle near-cylinder view showing clustered body-fitted lines](figures/cylinder_mesh_near_wall.png)

**Near-cylinder quarter-circle view** (0 to 0.6 on each axis):

![Quarter-circle near-wall detail of the body-fitted cylinder mesh](figures/cylinder_mesh_quarter.png)

## Sample configuration and result

| Quantity | Configuration / measured output |
|---|---:|
| Angular nodes (`Ni`) | 322 |
| Radial nodes (`Nj`) | 502 |
| Total nodes | 161,644 |
| Cylinder radius, `R` | 0.5 |
| Radial stretching coefficient, `a` | 0.10 |
| Radial stretching exponent, `p` | 1.30 |
| Target first radial spacing | 0.002 |
| First radial spacing (reported) | 0.002 |
| Outer radius (reported) | 39.9224049078 |
| Jacobian range (reported) | −18354.0245173 to −1.0234419853 |

These figures are from the project's successful `mesh_run.log` output. The original source report specifies a 322 × 502 mesh with near-cylinder spacing 0.002 and stretching parameters `a = 0.1`, `p = 1.3`.

## Mathematical formulation

The computational coordinates are uniform in `ξ` and `η`; their transformation to physical Cartesian coordinates is

\[
\begin{aligned}
 r(\eta) &= R\exp\left[(\eta+a)^p-a^p\right],\\
 \theta_i &= 2\pi\xi_i,\qquad \xi_i=\frac{i}{N_i},\\
 x_{j,i} &= r(\eta_j)\cos\theta_i,\\
 y_{j,i} &= r(\eta_j)\sin\theta_i,\\
 \eta_j &= j\Delta\eta.
\end{aligned}
\]

`i = 0, ..., Ni-1` and `j = 0, ..., Nj-1`. The angular endpoint is **not duplicated**: the first and last angular nodes are connected when plotting the rings.

To prescribe the first radial spacing `s = r(Δη) - R`, the program computes

\[
\Delta\eta = \left[\log\left(1+\frac{s}{R}\right)+a^p\right]^{1/p}-a.
\]

This produces the specified spacing between radial rings `j=0` and `j=1`; the outer boundary is determined by the number of rings and radial mapping. It is not independently prescribed.

The radial derivative and signed Jacobian (using coordinate order `ξ, η`) are

\[
\frac{dr}{d\eta}=r p(\eta+a)^{p-1},\qquad
J=\frac{\partial(x,y)}{\partial(\xi,\eta)}=-2\pi r\frac{dr}{d\eta}.
\]

The negative Jacobian is a consequence of this coordinate ordering, not by itself evidence of invalid cells. Validity still requires checking the mapping and mesh properties.

## Repository structure

```text
body-fitted-mesh-cpp/
├── main.cpp                    # C++ mesh-generation program
├── mesh.cfg                    # Input configuration
├── run_mesh.sh                 # Bash build-and-run automation
├── plot_mesh.py                # Python post-processing (three figures)
├── README.md                   # Project overview
├── REPORT.md                   # Detailed technical report
├── .gitignore                  # Ignore generated artifacts
└── figures/                    # Three selected, tracked mesh figures
    ├── cylinder_mesh_full.png
    ├── cylinder_mesh_near_wall.png
    └── cylinder_mesh_quarter.png
```

In the current working version, the mesh CSV, run log, and newly generated PNGs are written to the **project root**. The `figures/` folder holds selected copies of the final plots for GitHub documentation. To update the published figures, copy the regenerated PNGs into `figures/`.

## Requirements

- Linux or WSL Ubuntu with Bash
- C++17 compiler (`g++`)
- Python 3 with `numpy` and `matplotlib`

Example environment setup (if not already installed):

```bash
python3 -m venv .venv
./.venv/bin/python -m pip install numpy matplotlib
```

## Configuration

`mesh.cfg`:

```ini
# Cylinder mesh input parameters
Ni = 322
Nj = 502
radius = 0.5
a = 0.10
p = 1.30
first_radial_spacing = 0.002
```

The current C++ parser expects **whitespace-delimited** `key = value` lines, including spaces around `=`. It requires the six keys above. It is not intended as a fully general INI parser.

## Run

From the repository directory:

```bash
chmod +x run_mesh.sh
./run_mesh.sh mesh.cfg
```

The script checks whether the supplied configuration file exists, compiles `main.cpp` with `g++ -std=c++17 -Wall -Wextra`, runs the executable with the configuration filename, and invokes the project's Python plot script through `./.venv/bin/python`.

If Python has already been set up and only plots are needed:

```bash
./.venv/bin/python plot_mesh.py
```

### Outputs

- `cylinder_mesh.csv`: columns `i,j,x,y`; 161,644 data rows for the example above
- `mesh_run.log`: run summary (mesh size, spacing, outer radius, signed Jacobian range)
- `cylinder_mesh_full.png`: full domain
- `cylinder_mesh_near_wall.png`: full-circle close-up
- `cylinder_mesh_quarter.png`: quarter-circle cropped close-up

All three figures are **full-resolution line plots**. They draw every ring and angular line; differences arise only from axis limits. Dense lines can visually merge at full-domain scale. Images are black on white, without node scatter markers.

## Refresh the figures used in this README

After regenerating the images, update the tracked portfolio figures:

```bash
mkdir -p figures
cp cylinder_mesh_full.png cylinder_mesh_near_wall.png cylinder_mesh_quarter.png figures/
```

The repository `.gitignore` excludes generated root-level PNGs and CSV outputs, while keeping these selected `figures/` copies.

## Reproducibility checks

For the sample case:

```bash
wc -l cylinder_mesh.csv  # Expected: 161645 (one header + 161644 data rows)
cat mesh_run.log
```

The logged results agree with the requested node count and first radial spacing. The computed outer radius is approximately 39.92. A comprehensive numerical grid-quality assessment, independent comparison with reference Fortran coordinates, and flow-solver validation are **not** claimed.

## Scope and limitations

- **Included:** analytic structured mesh generation; configuration-file input; C++ CSV output; signed Jacobian diagnostic; Bash orchestration; Python full and close-up visualizations.
- **Not included:** flow/heat-transfer solver, boundary-condition discretization, mesh-quality metrics such as minimum cell angle or scaled Jacobian, VTK/CGNS export, parallelization, automated regression-test suite.
- **Known parser limitation:** simple `key = value` format; strict handling of duplicates, unknown keys, in-line comments, trailing tokens, and non-finite numeric values can be improved.
- **Reproduction caveat:** the provided mesh report and separately discussed historic Fortran settings are not known to be identical. Direct coordinate comparison is required before claiming exact reproduction of the legacy code.

For technical details and suggested verification tests, see [REPORT.md](REPORT.md).

## Next steps

1. Compare generated coordinates point by point against the original Fortran output, including angular ordering and boundary indexing.
2. Add automated checks for spacing, number of nodes, finite coordinates, and mesh orientation.
3. Export solver-compatible mesh format and connect to a basic discretized PDE solver.

## Origin

The mapping and target mesh parameters are based on the user's original **“Body Fitted Mesh”** report. This repository implements and automates that analytic mesh-generation approach; it does not claim a new mesh-generation method.

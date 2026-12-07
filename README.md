# Deep in the Flux of Texas

### A 2D Neutron Transport Study Using Elevation-Based Materials and Population-Based Sources

**NUEN 430 — Fall 2026 Final Project**<br>
**Team:** Joseangel Lima-Tapia, Madalyn Oliver, and Luke Wood<br>
**Status:** The source-free eigensolve, fixed-source study, and Texas mesh and angular sensitivity runs are complete.

This project uses a simplified Texas map as a test problem for steady-state, single-group neutron transport. Elevation selects hypothetical materials, population density selects the locations of external sources, and **all cross sections are evaluated at 2 MeV**. The mesh includes surrounding void inside the convex hull. The eigenvalue calculation uses vacuum inflow on the hull. The fixed-source study prescribes inflow on the top edge of the panhandle and uses vacuum on the remaining exterior faces.

## Project status

| Component | Status |
| --- | --- |
| Texas preprocessing | Hull and void meshing, centroid sampling, material and source assignment, and cell-face geometry export are implemented. All 191 listed elevation tiles were present for the production runs, and every Texas cell had an elevation sample at each of the three mesh levels. |
| Transport sweep | Cartesian and quadrilateral step differencing are implemented. The quad initializer supports vacuum and prescribed inflow. |
| Fixed-source iteration | Isotropic scattering and fission-production sources, convergence tracking, and a Texas baseline/comparison runner are implemented and tested on synthetic cases. |
| Eigenvalue solver | Source-free power iteration converged to a subcritical eigenvalue for all seven mesh and quadrature cases. The 127,616-cell, 24-ordinate case gave $k_{\mathrm{eff}}=0.289647$. |
| Verification | The constant-solution, two-cell, skewed-cell, and solver handoff checks passed. The Cartesian attenuation plot gives an observed spatial order of **0.993**. |
| Production Texas results | Baseline and comparison flux maps, fixed-source convergence histories, and spatial and angular sensitivity results. |

The current project scope is steady state. Transient beam transport, reflective boundaries, and DG-P1 are deferred.

## Set up

Use Python 3 and install the dependencies in [requirements.txt](requirements.txt). These PowerShell commands run from the repository root and use the virtual environment without activation. On Unix-like systems, use `.venv/bin/python`.

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
```

## Run verification

```powershell
.\.venv\Scripts\python.exe -m verification.infinite_medium_square
.\.venv\Scripts\python.exe -m verification.sweep_handoff
$env:MPLBACKEND = "Agg"
.\.venv\Scripts\python.exe -m verification.attenuation_refinement
```

The attenuation driver writes `results/cartesian_convergence.png`, the error-versus-cell-width plot for the verification checkpoint. The secondary axis shows total cell count. The constant solution is preserved to roundoff and serves as a separate check of inflow and cell balance.

For the constant check on the Texas geometry, generate the level-zero mesh and export geometry without the raster inputs.

```powershell
.\.venv\Scripts\python.exe scripts/preprocessing/Quads_Meshing.py
.\.venv\Scripts\python.exe scripts/preprocessing/calculation_params.py --geometry-only
.\.venv\Scripts\python.exe -m verification.texas_quad_constant
```

See [verification/README.md](verification/README.md) for all cases, expected results, and their limits.

## Prepare and run the Texas case

1. **Prepare matching production exports.** Generate the mesh, download the elevation tiles, and assign materials and sources. Verify elevation coverage in Texas before using the assignments. The current code assigns missing elevation to material ID 4, so unresolved cells need an explicit treatment before the data are used.

   ```powershell
   .\.venv\Scripts\python.exe scripts/preprocessing/Quads_Meshing.py
   .\.venv\Scripts\python.exe scripts/preprocessing/elevation_download.py
   .\.venv\Scripts\python.exe scripts/preprocessing/assign_mesh_params.py
   .\.venv\Scripts\python.exe scripts/preprocessing/calculation_params.py
   ```

   The last two commands produce `data/processed/mesh_params_ref0.npz` and `data/processed/calculation_params_ref0.npz`. Keep both exports from the same mesh run and preserve cell order. See [data/processed/README.md](data/processed/README.md) for the export contents and length scale.

2. **Finalize the case inputs.** Use [configs/README.md](configs/README.md) to record the 2 MeV cross sections, model length units, quadrature, and weak, strong, and comparison source strengths. The comparison holds the weak source and the mesh fixed and changes the strong source strength.

3. **Run the source-free eigenvalue solver.** Use the same mesh, materials, and quadrature as the fixed-source case and set vacuum inflow on the whole hull. Record the eigenvalue and fission-source convergence and establish $k_{\mathrm{eff}}<1$ before running the fixed-source study.

4. **Run and analyze the fixed-source comparison.** Replace `CONVERGED_KEFF` with the converged value from step 3. Check convergence and include the baseline and comparison flux maps and source strengths in the report.

   ```powershell
   .\.venv\Scripts\python.exe -m scripts.run_texas_fixed_source configs/texas.json --keff CONVERGED_KEFF
   ```

   Add `--panhandle-inflow VALUE` to prescribe angular flux per inward ordinate on the tagged panhandle faces. Use `--geometry` and `--mesh` for a different mesh level. The runner saves `flux.npz`, `texas_scalar_flux.png`, and `texas_flux_comparison.png` in `results/texas_fixed_source/` by default. Both figures use Viridis with a fixed square-root color scale.

To regenerate the report cases and figures from the raw inputs, follow the
[report figure workflow](results/README.md#regenerate-the-report-figures).
The report uses [the study configuration](configs/texas_study.json), with
weak, baseline strong, and comparison strong source strengths of 1, 15,
and 30. The example runner configuration uses 1, 2, and 10.

To view the preprocessing maps, launch `scripts/preprocessing/assign_mesh_params.py` with `python -i` and call `mesh_map()`, `elev_map()`, `pop_map()`, `mat_map()`, or `source_map()`. The mesh, material, and source functions also save PNGs in the working directory.

## Numerical method

The solver uses discrete ordinates ($S_N$) and first-order upwind step differencing. For direction $m$, the steady transport equation is

$$
\mu_m\frac{\partial\psi_m}{\partial x}
+\eta_m\frac{\partial\psi_m}{\partial y}
+\Sigma_t\psi_m=q_m.
$$

With isotropic scattering and fission, the angular source in each cell is

$$
q_{Km}=\frac{Q_K+(\Sigma_{s,K}+\nu\Sigma_{f,K})\phi_K}{4\pi},
\qquad \phi_K\approx \sum_m w_m\psi_{Km},
\qquad \sum_m w_m=4\pi.
$$

Here $Q_K$ is the angle-integrated prescribed source and $\nu\Sigma_{f,K}$ is the macroscopic fission-production coefficient. The eigenvalue case sets $Q_K=0$ and divides fission production by $k_{\mathrm{eff}}$. Void cells have zero cross sections and source and transmit flux through the same face balance as other cells.

For quad cell $K$, let $A_K$ be its area, $\ell_f$ the length of face $f$, and $a_{mf}=(\mu_m,\eta_m)\cdot\mathbf n_{Kf}$ the direction projected onto its outward unit normal. Negative projections are incoming, positive projections are outgoing, and zero projections contribute no streaming. The cell balance gives

$$
\psi_{Km}=\frac{A_K q_{Km}+\sum_{f:a_{mf}<0}\ell_f|a_{mf}|\psi^{\mathrm{in}}_{fm}}
{A_K\Sigma_{t,K}+\sum_{f:a_{mf}>0}\ell_f a_{mf}}.
$$

Step differencing uses the cell value on every outgoing face. An incoming face uses the upstream cell value or prescribed exterior inflow. The face sums handle both one-inflow/three-outflow and three-inflow/one-outflow cases. First-order step differencing can smear sharp spatial gradients. The sweep reports an error if no remaining cell can be advanced for an ordinate. Solving a cyclic dependency would require a separate treatment. [NIST finite-volume notes](https://pages.nist.gov/fipy/en/master/numerical/discret.html), [OpenSn sweep dependencies](https://open-sn.github.io/opensn/theory/discretization.html)

The fixed-source solver starts with zero scalar flux and repeats source construction, directional sweeps, and angular integration until the relative scalar-flux change meets tolerance. See [src/texas_transport/README.md](src/texas_transport/README.md) for the callable interface and stopping rule.

## Repository guide

| Location | Contents |
| --- | --- |
| [scripts/preprocessing/](scripts/preprocessing/) | Elevation download, hull meshing, region assignment, and geometry export |
| [src/texas_transport/](src/texas_transport/) | Cartesian and quad sweeps, fixed-source iteration, and eigenvalue helpers |
| [configs/](configs/) | Case format and Texas runner instructions |
| [data/](data/) and [meshes/](meshes/) | Input provenance, region thresholds, reference mesh, and generated file locations |
| [verification/](verification/) and [results/](results/) | Reproducible checks, refinement plot, and generated output locations |
| [docs/](docs/) | Reporting and reproducibility notes |

## Course deliverables

| Date (2026) | Deliverable |
| --- | --- |
| October 30 | Proposal submitted |
| November 20 | Error-versus-mesh-size verification plot with observed order, generated by the attenuation case |
| **December 7, 11:59 p.m.** | Final report, slides, and Git repository link |
| December 10 | Presentation and live Q&A |

The final report should give the case inputs and sources, convergence evidence, comparison results, reproduction commands, and required AI-use disclosure. See [data/README.md](data/README.md) for the input data sources and the [report figure index](results/README.md#report-figure-index) for the commands.

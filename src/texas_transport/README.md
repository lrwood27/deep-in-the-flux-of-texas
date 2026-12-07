# Reusable solver code

Keep reusable numerical routines here, separate from scripts that read files or run cases.

Solver modules and planned additions

| Module | Responsibility |
| --- | --- |
| `mesh.py` | Shared cell/face representation, square grids, mesh import, areas, normals, neighbors, region IDs. |
| `quadrature.py` | Discrete directions and weights with an explicit normalization. |
| `materials.py` | 2 MeV cross-section input, density/composition conversion, units, and consistency checks. |
| `sources.py` | Population IDs mapped to physical source strengths; scattering/fission source construction. |
| `boundaries.py` | Vacuum, prescribed analytical inflow, and eventually incident-beam boundary data. |
| `sweep.py` | Upwind step cell balance, ordinate-dependent dependencies, and detection of stalled sweeps. |
| `fixed_source.py` | Scattering/fission iteration, convergence, and source-driven flux calculation. |
| `eigenvalue.py` | Source-free k-effective iteration and normalization. |

## Quadrilateral sweep

Call `initialize_quad_sweep` with the mesh geometry, directions, and total
cross sections. It returns a callable that accepts `angular_source` with
shape `(N, M)` for `N` cells and `M` directions and returns angular flux
with the same shape. The callable delegates the cell balances to
`sweep_quads`.

Omit `boundary_inflow` for vacuum, or supply an array of shape `(N, 4, M)`
for prescribed incoming angular flux. The sweep uses these values on
incoming exterior faces. Set entries to zero on exterior portions that
should remain vacuum. Reflection requires updating incoming values from
outgoing boundary fluxes and would need a boundary coupling step.

Start with a square-grid mesh and the absorption-only infinite-medium case.
Use the same cell/face interface for the arbitrary quadrilateral solver afterward.
Add a transient module only after the steady-state solver is verified.
Avoid file downloads, plotting windows, or full calculations as side effects of imports.

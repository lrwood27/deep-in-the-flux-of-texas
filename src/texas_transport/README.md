# Reusable solver code

Keep reusable numerical routines here, separate from scripts that read files or run cases.

| Module | Current implementation |
| --- | --- |
| `sweep.py` | Cartesian and quadrilateral step differencing, prescribed or vacuum inflow, and detection of stalled quad sweeps |
| `fixed_source.py` | Isotropic scattering and fission-production source iteration with a scalar-flux convergence history |
| `eigenvalue.py` | Fission-source, eigenvalue-update, and convergence helpers. The full `scaled_power_iteration` routine is unfinished. |

## Quadrilateral sweep

Call `initialize_quad_sweep` with the mesh geometry, directions, and total
cross sections. It returns a callable that accepts `angular_source` with
shape `(N, M)` for `N` cells and `M` directions and returns angular flux
with the same shape. The callable delegates the cell balances to
`sweep_quads`.

Omit `boundary_inflow` for vacuum, or supply an array of shape `(N, 4, M)`
for prescribed incoming angular flux. The sweep uses these values on
incoming exterior faces. Set entries to zero on exterior portions that
should use vacuum. The number of ordinates comes from the directions
array. Match each direction to a positive quadrature weight when forming
scalar flux. The fixed-source solver expects those weights to sum to $4\pi$.

## Fixed-source iteration

`solve_fixed_source` takes the sweep callable, quadrature weights, per-cell
scattering and fission-production cross sections, and the angle-integrated
external source. It returns scalar flux and an array of relative changes,
one per sweep. The convergence metric divides the maximum absolute change
by the larger maximum absolute flux of the two iterates. Two zero iterates
give a change of zero. The defaults are a tolerance of `1e-8` and a limit
of 500 sweeps. Failure to converge within the limit raises an error.

Run the synthetic boundary and solver checks with
`python -m verification.sweep_handoff`. Case inputs and the production
workflow are described in [configs/README.md](../../configs/README.md).

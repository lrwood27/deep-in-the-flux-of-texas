# Numerical verification

Run each module from the repository root with the Python environment described
in the [project README](../README.md#set-up).

| Command | What it checks | Expected result |
| --- | --- | --- |
| `python -m verification.infinite_medium_square` | Exact constant angular and scalar flux with prescribed Cartesian inflow | Maximum errors at roundoff |
| `python -m verification.attenuation_refinement` | Outlet flux compared with the pure-absorber exponential solution on four Cartesian grids | Observed order **0.993** and `results/cartesian_convergence.png` |
| `python -m verification.two_cell_quad` | Upwind flux transfer over a shared face | Angular fluxes of `0.5` and `0.25` |
| `python -m verification.skewed_quad` | Quad face balance with one and three incoming faces | Angular fluxes of `20/17` and `22/17` |
| `python -m verification.texas_quad_constant` | Constant flux on the level-zero Texas geometry with uniform coefficients and prescribed exact inflow | For the tested 7,976-cell export, maximum angular and scalar errors of `6.939e-17` and `4.441e-16` |
| `python -m verification.sweep_handoff` | Default and explicit vacuum, prescribed inflow, invalid inflow, repeated sources, one eigenvalue update, and synthetic fixed-source iteration | Hand calculations match and the fixed-source flux reaches `5/6` in 15 sweeps |

For the Texas constant test, generate the mesh and then run
`python scripts/preprocessing/calculation_params.py --geometry-only`. The test
also accepts the level-zero production calculation export when the
geometry-only export is absent. See [generated solver inputs](../data/processed/README.md).

For the absorption-only constant case, the exact scalar flux is
$Q/\Sigma_t$ and the angular inflow is $Q/(4\pi\Sigma_t)$ for the
angle-integrated external source $Q$. The Texas benchmark applies those same
uniform inputs to every cell. The nonconstant Cartesian attenuation benchmark
provides the measured spatial order. Its plot compares the maximum absolute
outlet error against cell width, with the slope computed from the two finest
grids. Set `MPLBACKEND=Agg` in the environment if a graphical backend is unavailable.

The handoff test checks one eigenvalue update against a hand calculation.
The full Texas computation converged to a subcritical eigenvalue for all
seven cases. Both level-2 S6 fixed-source cases reached a relative
scalar-flux change below `1e-8` in 47 sweeps. The Texas mesh and angular
comparisons measure sensitivity to resolution. The Cartesian attenuation
test supplies the measured order against a known solution. See the
[report figure workflow](../results/README.md#regenerate-the-report-figures).

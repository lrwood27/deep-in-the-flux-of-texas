# Generated results

Generated outputs here are ignored by Git.

| Output | How it is generated |
| --- | --- |
| `cartesian_convergence.png` | `python -m verification.attenuation_refinement` from the repository root |
| `texas_fixed_source/flux.npz` | The Texas runner saves the two scalar-flux fields, iteration histories, and case arrays. |
| `texas_fixed_source/texas_scalar_flux.png` | The Texas runner plots the baseline scalar flux with the Texas outline and a Viridis square-root scale fitted to that case. |
| `texas_fixed_source/texas_flux_comparison.png` | The same runner plots the baseline and comparison with a shared color scale. |

See [the Texas workflow](../README.md#prepare-and-run-the-texas-case) for the
inputs and eigenvalue required to generate the production results. Record
the mesh level, quadrature, configuration, software versions, convergence
criteria, and command with the figures used in the report.

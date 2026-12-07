# Case inputs

Put small, version-controlled simulation inputs here once an input format is chosen.
Do not embed team-specific paths or generated flux arrays in case inputs.

Future cases should declare mesh/geometry, material assignments, 2 MeV cross sections
(or microscopic data plus densities/compositions), length units, angular quadrature,
external source strengths, boundary conditions, iteration tolerances, and output location.
Keep the eigenvalue and source-driven Texas cases distinct.
Record the source of cross-section data and conversion assumptions.

For the Texas baseline and source comparison, save a JSON case file with this
structure. Replace the `null` entries with the team's confirmed inputs. The
directions and weights below are the four-direction convention used in the
constant verification case. Use the same quadrature as in the eigenvalue run.

```json
{
  "sigma_t": [null, null, null, null, null, 0.0],
  "sigma_s": [null, null, null, null, null, 0.0],
  "nu_sigma_f": [null, null, null, null, null, 0.0],
  "directions": [
    [0.5773502691896258, 0.5773502691896258],
    [-0.5773502691896258, 0.5773502691896258],
    [-0.5773502691896258, -0.5773502691896258],
    [0.5773502691896258, -0.5773502691896258]
  ],
  "weights": [3.141592653589793, 3.141592653589793, 3.141592653589793, 3.141592653589793],
  "weak_source": null,
  "strong_source": null,
  "comparison_strong_source": null
}
```

Cross-section entries follow material IDs 0 through 5 and use inverse model
length units. Material 5 is void. Record the 2 MeV data source and length
scaling alongside the case. Source strengths are angle-integrated, with source
ID 0 fixed at zero.

Use the two production exports from the same mesh level in
`data/processed/`. The runner checks that their quads and region IDs match in
cell order. The runner calls `initialize_quad_sweep` with its default vacuum
inflow on every exterior face.

From the repository root, replace `CONVERGED_KEFF` with the converged
eigenvalue from the same mesh, materials, and quadrature.

```powershell
python -m scripts.run_texas_fixed_source configs/texas.json --keff CONVERGED_KEFF
```

The command writes the scalar flux maps and iteration histories to
`results/texas_fixed_source/`. Run the synthetic boundary and solver handoff checks with
`python -m verification.sweep_handoff`.

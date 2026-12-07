# Case inputs

The implemented Texas runner reads a JSON case. Save the production inputs
as `configs/texas.json` using this structure. Replace the `null` values with
the team's confirmed inputs before running. The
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
scaling alongside the case. If the tables are computed from microscopic
data, also record the assumed densities and compositions. Source strengths
are angle-integrated, with source ID 0 fixed at zero. The comparison holds
the weak source fixed and changes the strong source strength.

The default inputs are `data/processed/calculation_params_ref0.npz` and
`data/processed/mesh_params_ref0.npz`, generated together from the same
mesh. The runner checks that their quads, material IDs, and source IDs
match in cell order. It calls `initialize_quad_sweep` with default vacuum
inflow on every exterior face. Use `--geometry` and `--mesh` to supply
different paths.

From the repository root, replace `CONVERGED_KEFF` with the converged
source-free eigenvalue from the same mesh, materials, and quadrature. The
full eigenvalue iteration is still being completed. The runner requires a
supplied value in the range $0<k_{\mathrm{eff}}<1$.

```powershell
python -m scripts.run_texas_fixed_source configs/texas.json --keff CONVERGED_KEFF
```

The command writes `flux.npz` and `texas_flux_comparison.png` to
`results/texas_fixed_source/` by default. The NPZ contains both scalar flux
fields and their iteration histories. Run the synthetic boundary and solver
handoff checks with `python -m verification.sweep_handoff`.

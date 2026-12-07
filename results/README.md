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

## Regenerate the report figures

Run these commands from the repository root in a Python environment with
the project dependencies installed. The elevation downloader fetches the
USGS tiles listed in `data/raw/elevation/urls.txt`. The Census boundary
and population raster are included in the repository.

```powershell
python -m pip install -r requirements.txt
python -m scripts.preprocessing.elevation_download
python -m scripts.preprocessing.Quads_Meshing --max-refinement-level 2
foreach ($level in 0, 1, 2) {
    python -m scripts.preprocessing.assign_mesh_params --level $level
    if ($LASTEXITCODE -ne 0) { throw "Parameter assignment failed at level $level" }
    python -m scripts.preprocessing.calculation_params --level $level
    if ($LASTEXITCODE -ne 0) { throw "Geometry export failed at level $level" }
}
python -m scripts.run_texas_study
python -m scripts.plot_texas_study
$env:MPLBACKEND = "Agg"
python -m verification.attenuation_refinement
Remove-Item Env:MPLBACKEND
```

The study uses [the report case settings](../configs/texas_study.json).
For each mesh and quadrature combination, the driver solves the
vacuum eigenvalue problem first, then saves the two fixed-source fields
and their iteration histories to
`results/texas_extended_study/ref<level>_s<order>/flux.npz`.
The report uses the level-2 S6 baseline and comparison. The driver
reuses existing flux arrays. Use `--force` after changing inputs or
`--level 2` to run only the three finest-mesh cases.

The plot command writes `texas_scalar_flux.png`,
`angular_refinement_level2.png`, `fixed_source_convergence.png`, and
`texas_flux_comparison.png` under `results/texas_extended_study/`.
The Cartesian verification command writes
`results/cartesian_convergence.png`.

To generate the four preprocessing figures from level zero, run the
following after the study commands. The maps are saved in
`results/texas_extended_study/`.

```powershell
$env:MPLBACKEND = "Agg"
python -c "import os; from scripts.preprocessing.assign_mesh_params import domain_map, mesh_map, mat_map, source_map; os.chdir('results/texas_extended_study'); domain_map(); mesh_map(); mat_map(); source_map()"
Remove-Item Env:MPLBACKEND
```

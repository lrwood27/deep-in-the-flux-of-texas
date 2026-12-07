# Input and processed data

- `raw/boundaries/cb_2023_us_state_500k.zip` is the U.S. Census Bureau 2023
  Cartographic Boundary File for states and equivalent entities at 1:500,000
  scale. The ZIP includes its metadata.
- `raw/population/usa_pd_2020_1km.tif` is the tracked population raster.
  Its original source still needs to be recorded for the report.
- `raw/elevation/urls.txt` lists the USGS elevation GeoTIFF URLs. Downloaded and
  partial tiles under `raw/elevation/tiles/` are ignored by Git.
- [`processed/`](processed/) contains generated mesh and transport geometry exports.

## Region assignments

`scripts/preprocessing/assign_mesh_params.py` samples the rasters at cell
centroids. Elevation picks a hypothetical material and population density
picks a hypothetical source strength category.

| Material ID | Sampled elevation in meters | Material label |
| --- | --- | --- |
| 0 | Below 100 | Water |
| 1 | 100 to under 300 | Graphite |
| 2 | 300 to under 700 | Boron |
| 3 | 700 to under 1,500 | Low-enriched uranium |
| 4 | 1,500 and above | Weapons-grade plutonium |
| 5 | Surrounding void | Zero cross sections |

| Source ID | Population density in people/km² | Prescribed source |
| --- | --- | --- |
| 0 | Below 100 or missing | Zero |
| 1 | 100 to under 1,000 | Weak |
| 2 | 1,000 and above | Strong |

Void cells are assigned material ID 5 and source ID 0. Missing elevation
currently falls through to material ID 4 in Texas cells. Verify coverage and
resolve missing samples before using the material map in the eigenvalue solve.

The export stores IDs. The production [case file](../configs/README.md) supplies
the 2 MeV cross sections and source strengths. Record their provenance, units,
and any density or composition assumptions with the final case.

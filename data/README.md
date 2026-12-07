# Input and processed data

- `raw/boundaries/cb_2023_us_state_500k.zip` is the U.S. Census Bureau 2023
  Cartographic Boundary File for states and equivalent entities at 1:500,000
  scale. The ZIP includes its metadata.
- `raw/population/usa_pd_2020_1km.tif` is the 2020 U.S. population density
  raster from [WorldPop and CIESIN](https://doi.org/10.5258/SOTON/WP00674).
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

Void cells are assigned material ID 5 and source ID 0. The exporter stops
if any Texas cell lacks a valid elevation sample. The three production
meshes passed the elevation coverage check.

The export stores IDs. The [production case file](../configs/texas_study.json)
supplies the 2 MeV coefficients and source strengths. See the
[case documentation](../configs/README.md) for their units and provenance.

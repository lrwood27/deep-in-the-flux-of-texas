# Generated solver inputs

Generated NPZ files here are ignored by Git. The scripts use refinement
level zero by default.

| File | Producer | Contents |
| --- | --- | --- |
| `mesh_params_ref0.npz` | `assign_mesh_params.py` | Node coordinates, quad connectivity, centroids, region and void labels, material and source IDs, and panhandle edges |
| `calculation_params_ref0.npz` | `calculation_params.py` | Matching quads and material/source IDs, cell areas, face lengths, outward normals, neighbors, and boundary tags |
| `calculation_geometry_ref0.npz` | `calculation_params.py --geometry-only` | Cell areas, face lengths, outward normals, and neighbors for the constant-flux verification case |

The Texas fixed-source runner uses both production exports and verifies
that their cell ordering and IDs match. Exterior faces have neighbor
index `-1`. The fixed-source runner uses vacuum by default and
`--panhandle-inflow` to prescribe inflow on the tagged panhandle faces.

Mesh nodes and centroids are stored in EPSG:5070 meters. The geometry
exporter divides coordinate distances by 100,000 before it computes
transport lengths and areas. Supply macroscopic cross sections in inverse
units of that model length and document the scaling in the case and report.
See the [root workflow](../../README.md#prepare-and-run-the-texas-case) for
the generation commands.

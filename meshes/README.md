# Mesh files

- `generated/tx_mesh_ref0.msh` is the level-zero quad mesh used by the current
  preprocessing workflow. Generated meshes are ignored by Git.

From the repository root, run `python scripts/preprocessing/Quads_Meshing.py`
to generate the Texas and surrounding void regions inside the convex hull.
The script projects the boundary to EPSG:5070 and uses a requested
characteristic mesh size of 30,000 m. It writes a separate file for each
generated refinement level. Use `--max-refinement-level 2` to generate
all three report meshes. Pass the same `--level` to the material
assignment and geometry export commands.

See [generated solver inputs](../data/processed/README.md) for the exports
used by the solver and the geometry-only verification case.

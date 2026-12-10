"""Check constant angular and scalar flux on an exported Texas quad mesh.

From the repository root, run: python -m verification.texas_quad_constant
"""

from pathlib import Path

import numpy as np

from src.texas_transport.sweep import sweep_quads


def main(mesh_file=None):
    if mesh_file is None:
        mesh_file = Path("data/processed/calculation_geometry_ref0.npz")
        if not mesh_file.is_file():
            mesh_file = Path("data/processed/calculation_params_ref0.npz")
    if not mesh_file.is_file():
        raise SystemExit("No level-0 mesh export. Run Quads_Meshing.py, then "
                         "calculation_params.py --geometry-only.")

    # Keep Madalyn's cell and face order so the neighbor indices stay valid.
    with np.load(mesh_file, allow_pickle=False) as mesh:
        cell_areas = mesh["cell_areas"]
        face_lengths = mesh["face_lengths"]
        normals = mesh["normals"]
        cell_neighbors = mesh["cell_neighbors"]

    # Use the same four projected directions as the Cartesian check.
    # Each weight is pi, so their sum is 4*pi.
    directions = np.array([[1, 1], [-1, 1], [-1, -1], [1, -1]]) / np.sqrt(3)
    weights = np.full(len(directions), np.pi)
    n_cells = len(cell_areas)

    # Use the Texas mesh only for its geometry. Give every cell the same
    # absorption and isotropic source, including cells marked as void.
    sigma_t_value = 1.0
    Q = 1.0  # External source integrated over all directions.
    sigma_t = np.full(n_cells, sigma_t_value)
    angular_source = np.full((n_cells, len(directions)), Q / (4 * np.pi))
    exact_phi = Q / sigma_t_value
    exact_psi = exact_phi / (4 * np.pi)

    # A neighbor of -1 marks an exterior face. Prescribe the exact angular
    # flux only where the direction points into the cell.
    exterior_faces = cell_neighbors == -1
    boundary_inflow = np.zeros((n_cells, 4, len(directions)))
    for m, direction in enumerate(directions):
        incoming_faces = (normals @ direction) < 0
        # This slice is a view, so assigning through it fills direction m in the original array.
        inflow_for_direction = boundary_inflow[:, :, m]
        inflow_for_direction[exterior_faces & incoming_faces] = exact_psi

    psi = sweep_quads(
        cell_areas, face_lengths, normals, cell_neighbors,
        directions, sigma_t, angular_source, boundary_inflow,
    )

    # Sum the weighted angular flux over directions to get scalar flux.
    phi = np.sum(psi * weights, axis=1)
    np.testing.assert_allclose(psi, exact_psi, rtol=1e-12, atol=1e-12)
    np.testing.assert_allclose(phi, exact_phi, rtol=1e-12, atol=1e-12)
    print(f"PASS: homogeneous benchmark on {n_cells:,} exported cells")
    print(f"Maximum angular flux error: {np.max(np.abs(psi - exact_psi)):.3e}")
    print(f"Maximum scalar flux error:  {np.max(np.abs(phi - exact_phi)):.3e}")


if __name__ == "__main__":
    main()

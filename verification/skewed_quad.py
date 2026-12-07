"""Check flow through the four faces of one skewed quadrilateral."""

import numpy as np

from src.texas_transport.sweep import sweep_quads


def main():
    # The trapezoid's corners are (0, -2), (1, -1), (1, 1), (0, 3).
    # Its vertical sides have lengths 5 and 2, and they are 1 unit apart.
    cell_areas = np.array([(5.0 + 2.0) / 2.0])

    # Face order is sloped bottom, right, sloped top, left.
    # Divide each outward vector by its length to get a unit normal.
    bottom_length = np.sqrt(2.0)
    top_length = np.sqrt(5.0)
    face_lengths = np.array([[bottom_length, 2.0, top_length, 5.0]])
    normals = np.array([[
        [1.0 / bottom_length, -1.0 / bottom_length],
        [1.0, 0.0],
        [2.0 / top_length, 1.0 / top_length],
        [-1.0, 0.0],
    ]])
    cell_neighbors = np.array([[-1, -1, -1, -1]])

    directions = np.array([[1.0, 0.0], [-1.0, 0.0]])
    sigma_t = np.array([1.0])
    angular_source = np.zeros((1, 2))
    boundary_inflow = np.zeros((1, 4, 2))

    # For +x, the left face is the only inflow. For -x, the other
    # three faces are incoming, with a different flux on each face.
    boundary_inflow[0, 3, 0] = 2.0
    boundary_inflow[0, 0, 1] = 1.0
    boundary_inflow[0, 1, 1] = 2.0
    boundary_inflow[0, 2, 1] = 3.0

    psi = sweep_quads(
        cell_areas, face_lengths, normals, cell_neighbors,
        directions, sigma_t, angular_source, boundary_inflow,
    )

    # For horizontal flow, length times the magnitude of the dot product
    # is the face's vertical span. In face order the spans are 1, 2, 2, 5.
    # +x: inflow = 5*2 and outflow coefficient = 1+2+2.
    # -x: inflow = 1*1 + 2*2 + 2*3 and outflow coefficient = 5.
    # The collision coefficient is 1*3.5 for both directions.
    expected_psi = np.array([[20.0 / 17.0, 22.0 / 17.0]])
    np.testing.assert_allclose(psi, expected_psi, rtol=1e-12, atol=1e-12)
    print(f"PASS: +x flux = {psi[0, 0]:.8f} (one incoming face)")
    print(f"PASS: -x flux = {psi[0, 1]:.8f} (three incoming faces)")


if __name__ == "__main__":
    main()

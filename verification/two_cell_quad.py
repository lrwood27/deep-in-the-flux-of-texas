import numpy as np

from src.texas_transport.sweep import sweep_quads


def main():
    # Cell 0 is the left unit square and cell 1 is the right unit square.
    # Every face array uses the order left, right, bottom, top.
    cell_areas = np.array([1.0, 1.0])
    face_lengths = np.ones((2, 4))

    # TODO 1: Replace None with the outward normals, one (x, y) pair per
    # face. Both squares have the same four normals. Shape: (2, 4, 2).
    square_normals = [[-1, 0], [1, 0], [0, -1], [0, 1]]
    normals = np.array([square_normals, square_normals])

    # TODO 2: Replace None with the integer neighbor indices. Shape: (2, 4).
    # Use -1 on exterior faces. Cell 0's right face and cell 1's left
    # face share an edge and should point to each other's cell index.
    cell_neighbors = [[-1, 1, -1, -1], [0, -1, -1, -1]]

    if normals is None or cell_neighbors is None:
        print("Fill in TODOs 1 and 2 to run the face geometry checkpoint.")
        return

    # TODO 3: You can use these inputs as written for the first beam case.
    # One direction along +x, absorption in both cells, and zero volume source.
    directions = np.array([[1.0, 0.0]])
    sigma_t = np.ones(2)
    angular_source = np.zeros((2, 1))

    # A face's dot product with the direction is negative for inflow,
    # positive for outflow, and zero when the beam runs along the face.
    face_dots = normals @ directions[0]
    print("Direction dot outward normal for each cell and face:")
    print(face_dots)
    print("Neighbor indices in the same face order:")
    print(cell_neighbors)

    # TODO 4: Set unit incoming angular flux on cell 0's left face for
    # direction 0. The array is indexed by (cell, face, direction).
    boundary_inflow = np.zeros((2, 4, 1))
    boundary_inflow[0, 0, 0] = 1.0

    # Pass the geometry, direction, and prescribed inputs to the quad sweep.
    # Its result psi[cell, direction] has two rows and one column here.
    psi = sweep_quads(cell_areas, face_lengths, normals, cell_neighbors, directions, sigma_t, angular_source, boundary_inflow,)

    # The sweep should have one angular flux per cell for this direction.
    # With step differencing, each square passes half its inflow onward
    # for the specific coefficients and cell dimensions used here.
    np.testing.assert_allclose(psi[:, 0], [0.5, 0.25])
    print("PASS: two-cell sweep matches the hand calculation.")


if __name__ == "__main__":
    main()

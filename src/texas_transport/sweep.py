"""Step-difference transport sweeps."""

import numpy as np


def sweep_cartesian(x_edges, y_edges, directions, sigma_t, angular_source,
                    boundary_inflow):
    """Return angular flux on uniformly spaced x and y grids.

    x_edges, y_edges: NumPy arrays of cell boundary positions.
    directions: direction cosines (mu, eta) for each angular direction.
    sigma_t: scalar total macroscopic cross section in inverse grid-length units.
    angular_source: scalar source per unit solid angle.
    boundary_inflow: dictionary of scalar incoming angular fluxes keyed by
        "left", "right", "bottom", or "top". Missing sides have zero inflow.

    Output: psi[j, i, m], where j is y, i is x, and m is direction.
    """
    nx = len(x_edges) - 1
    ny = len(y_edges) - 1
    hx = x_edges[1] - x_edges[0]
    hy = y_edges[1] - y_edges[0]

    psi = np.zeros((ny, nx, len(directions)))
    # Each direction fills its own slice psi[:, :, m].
    for m, (mu, eta) in enumerate(directions):
        # Start at the incoming side so the upstream neighbor is already solved.
        # For negative directions, the stop value -1 is excluded, so we end at 0.
        if mu >= 0:
            x_order = range(nx)
        else:
            x_order = range(nx - 1, -1, -1)
        if eta >= 0:
            y_order = range(ny)
        else:
            y_order = range(ny - 1, -1, -1)

        # Dividing the integrated balance by cell area hx*hy gives these
        # streaming coefficients. They are magnitudes; the signs set the order.
        ax = abs(mu) / hx
        ay = abs(eta) / hy
        denominator = sigma_t + ax + ay
        if denominator <= 0:
            raise ValueError("The cell needs a positive collision or outflow coefficient.")

        for j in y_order:
            for i in x_order:
                # At a boundary, get the prescribed inflow before attempting
                # to index a neighbor. Otherwise, Python's -1 index wraps around.
                if mu > 0:
                    x_in = boundary_inflow.get("left", 0.0) if i == 0 else psi[j, i - 1, m]
                elif mu < 0:
                    x_in = boundary_inflow.get("right", 0.0) if i == nx - 1 else psi[j, i + 1, m]
                else:
                    x_in = 0.0  # This direction carries no flux across x faces.

                if eta > 0:
                    y_in = boundary_inflow.get("bottom", 0.0) if j == 0 else psi[j - 1, i, m]
                elif eta < 0:
                    y_in = boundary_inflow.get("top", 0.0) if j == ny - 1 else psi[j + 1, i, m]
                else:
                    y_in = 0.0  # This direction carries no flux across y faces.

                # Source plus inflow balances collisions plus outflow. Step
                # differencing uses this same cell value on every outgoing face.
                psi[j, i, m] = (angular_source + ax * x_in + ay * y_in) / denominator

    # Every direction is complete before the function returns.
    return psi


def sweep_quads(cell_areas, face_lengths, normals, cell_neighbors,
                directions, sigma_t, angular_source, boundary_inflow):
    """Return angular flux indexed as psi[cell, direction].

    For N cells and M directions, use these input shapes:
        cell_areas (N,), face_lengths (N, 4), normals (N, 4, 2)
        cell_neighbors (N, 4), where -1 marks an exterior face
        directions (M, 2), sigma_t (N,), angular_source (N, M)
        boundary_inflow (N, 4, M), containing actual incoming angular flux

    Keep the same cell order and the same local face order across all arrays.
    """
    normals = np.asarray(normals)
    cell_neighbors = np.asarray(cell_neighbors)
    n_cells = len(cell_areas)
    psi = np.zeros((n_cells, len(directions)))

    for m, direction in enumerate(directions):
        # TODO 1: Use the same dot product as in two_cell_quad.py.
        # The result should have one number per cell and face.
        face_dots = normals @ direction

        # Visit any cell whose upstream cells have already been solved.
        # A new direction needs its own solved flags.
        solved = np.zeros(n_cells, dtype=bool)
        while not np.all(solved):
            made_progress = False
            for cell in range(n_cells):
                if solved[cell]:
                    continue

                # TODO 2: Find this cell's incoming and outgoing face indices
                # using the signs of face_dots[cell]. Zero means no crossing.
                # Then skip the cell if an incoming interior neighbor is
                # still unsolved. A boundary face (-1) has no dependency.
                incoming_faces = np.where(face_dots[cell] < 0)[0]
                outgoing_faces = np.where(face_dots[cell] > 0)[0]
                # Add the upstream-neighbor check here, before reading psi.
                ready = True
                for face in incoming_faces:
                    neighbor = cell_neighbors[cell, face]
                    if neighbor != -1 and not solved[neighbor]:
                        ready = False
                        break

                if not ready:
                    continue

                # TODO 3: For each incoming face, choose the boundary value
                # or the upstream cell value. Add flux times face length
                # times the magnitude of the dot product to inflow_sum.
                inflow_sum = 0.0
                for face in incoming_faces:
                    neighbor = cell_neighbors[cell, face]
                    if neighbor == -1:
                        face_flux = boundary_inflow[cell, face, m]  # Look up the prescribed boundary value.
                    else:
                        face_flux = psi[neighbor, m]  # Look up the solved upstream cell value.
                    inflow_sum += face_flux * face_lengths[cell, face] * np.abs(face_dots[cell, face])
                    # Add this face's contribution to inflow_sum here.

                # TODO 4: Divide source times cell area plus inflow_sum by
                # collision plus outflow. Collision is sigma_t times area.
                # Outflow is the sum of length times dot product on outgoing
                # faces, since every outgoing face uses the cell's flux.
                outflow_coefficient = 0.0
                for face in outgoing_faces:
                    outflow_coefficient += face_lengths[cell, face] * face_dots[cell, face]
                area = cell_areas[cell]
                cell_flux = (angular_source[cell, m] * area + inflow_sum) / (sigma_t[cell] * area + outflow_coefficient)
                psi[cell, m] = cell_flux
                solved[cell] = True
                made_progress = True

            if not made_progress:
                raise ValueError(f"Sweep stalled for direction {m}. Check face dependencies.")

    return psi

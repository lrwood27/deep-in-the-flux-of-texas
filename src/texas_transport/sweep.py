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
        # Project the direction onto each outward normal to get one
        # signed value per cell face.
        face_dots = normals @ direction

        # Visit any cell whose upstream cells have already been solved.
        # A new direction needs its own solved flags.
        solved = np.zeros(n_cells, dtype=bool)
        while not np.all(solved):
            made_progress = False
            for cell in range(n_cells):
                if solved[cell]:
                    continue

                # Negative projections mark incoming faces. Positive ones mark
                # outgoing faces. A zero projection carries no flow.
                incoming_faces = np.where(face_dots[cell] < 0)[0]
                outgoing_faces = np.where(face_dots[cell] > 0)[0]
                # Wait for unsolved upstream cells. A boundary face (-1)
                # already has prescribed inflow.
                ready = True
                for face in incoming_faces:
                    neighbor = cell_neighbors[cell, face]
                    if neighbor != -1 and not solved[neighbor]:
                        ready = False
                        break

                if not ready:
                    continue

                # Sum the inflow from boundary faces and upstream cells.
                # The face length and projection magnitude convert angular
                # flux into the incoming contribution to the cell balance.
                inflow_sum = 0.0
                for face in incoming_faces:
                    neighbor = cell_neighbors[cell, face]
                    if neighbor == -1:
                        face_flux = boundary_inflow[cell, face, m]  # Look up the prescribed boundary value.
                    else:
                        face_flux = psi[neighbor, m]  # Look up the solved upstream cell value.
                    inflow_sum += face_flux * face_lengths[cell, face] * np.abs(face_dots[cell, face])

                # Step differencing uses the cell flux on every outgoing face,
                # so their streaming coefficients add in the denominator.
                outflow_coefficient = 0.0
                for face in outgoing_faces:
                    outflow_coefficient += face_lengths[cell, face] * face_dots[cell, face]
                # The cell flux balances source and inflow against
                # collisions and outflow.
                area = cell_areas[cell]
                cell_flux = (angular_source[cell, m] * area + inflow_sum) / (sigma_t[cell] * area + outflow_coefficient)
                psi[cell, m] = cell_flux
                solved[cell] = True
                made_progress = True

            if not made_progress:
                raise ValueError(f"Sweep stalled for direction {m}. Check face dependencies.")

    return psi


def initialize_quad_sweep(cell_areas , face_lengths , normals , cell_neighbors ,
                          directions , sigma_t , boundary_inflow = None):
    """Return a quadrilateral sweep with geometry and boundary data supplied.

    For N cells and M directions, cell_areas and sigma_t have shape (N,).
    face_lengths and cell_neighbors have shape (N, 4), and normals has shape
    (N, 4, 2). Use outward unit normals and mark exterior neighbors with -1.
    directions has shape (M, 2) and contains the in-plane direction cosines.

    boundary_inflow has shape (N, 4, M) and supplies angular flux on incoming
    exterior faces. The default, None, sets all exterior inflow to zero (vacuum).
    The returned sweep(angular_source) takes a source of shape (N, M) and
    returns the angular flux psi with the same shape.
    """
    # Store the case inputs so each iteration supplies only angular_source.
    cell_areas = np.asarray(cell_areas , dtype = float)
    face_lengths = np.asarray(face_lengths , dtype = float)
    normals = np.asarray(normals , dtype = float)
    cell_neighbors = np.asarray(cell_neighbors)
    directions = np.asarray(directions , dtype = float)
    sigma_t = np.asarray(sigma_t , dtype = float)

    ### Checks ###
    if cell_areas.ndim != 1 or cell_areas.size == 0:
        raise ValueError('Cell areas must contain one value per cell.')

    n_cells = cell_areas.size
    if face_lengths.shape != (n_cells , 4) or normals.shape != (n_cells , 4 , 2):
        raise ValueError('Each cell needs four face lengths and four two-component normals.')

    if not np.all(np.isfinite(cell_areas)) or np.any(cell_areas <= 0):
        raise ValueError('Cell areas must be finite and positive.')

    if not np.all(np.isfinite(face_lengths)) or np.any(face_lengths <= 0):
        raise ValueError('Face lengths must be finite and positive.')

    if not np.all(np.isfinite(normals)):
        raise ValueError('Face normals must be finite.')

    if cell_neighbors.shape != (n_cells , 4) or cell_neighbors.dtype.kind not in ('i' , 'u'):
        raise ValueError('Each cell needs four integer neighbor indices.')

    if np.any(cell_neighbors < -1) or np.any(cell_neighbors >= n_cells):
        raise ValueError('Use a valid cell index for a neighbor or -1 for an exterior face.')

    if directions.ndim != 2 or directions.shape[1] != 2 or directions.shape[0] == 0:
        raise ValueError('Provide at least one pair of direction cosines.')

    if not np.all(np.isfinite(directions)):
        raise ValueError('Direction cosines must be finite.')

    if sigma_t.shape != cell_areas.shape or not np.all(np.isfinite(sigma_t)) or np.any(sigma_t < 0):
        raise ValueError('Provide one finite, nonnegative total cross section per cell.')

    ### Boundary inflow ###
    n_directions = directions.shape[0]
    boundary_shape = (n_cells , 4 , n_directions)
    if boundary_inflow is None:
        boundary_inflow = np.zeros(boundary_shape)
    else:
        boundary_inflow = np.asarray(boundary_inflow , dtype = float)
        if boundary_inflow.shape != boundary_shape:
            raise ValueError(f'boundary_inflow must have shape {boundary_shape} (cells, faces, directions).')
        if not np.all(np.isfinite(boundary_inflow)):
            raise ValueError('boundary_inflow must contain finite angular flux values.')

    ### Sweep callback ###
    source_shape = (n_cells , n_directions)

    # The returned function reuses the arrays above and accepts a new source.
    def sweep(angular_source):
        angular_source = np.asarray(angular_source , dtype = float)

        ### Checks ###
        if angular_source.shape != source_shape:
            raise ValueError(f'angular_source must have shape {source_shape}.')

        if not np.all(np.isfinite(angular_source)):
            raise ValueError('The angular source must be finite.')

        return sweep_quads(
            cell_areas , face_lengths , normals , cell_neighbors ,
            directions , sigma_t , angular_source , boundary_inflow ,
        )

    return sweep

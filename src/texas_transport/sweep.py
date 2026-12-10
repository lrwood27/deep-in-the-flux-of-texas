"""Step-difference transport sweeps."""

from collections import deque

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
    # A direct call builds the sweep order and uses it for one angular source.
    cell_areas = np.asarray(cell_areas)
    prepared_directions = _prepare_quad_directions(
        cell_areas, np.asarray(face_lengths), np.asarray(normals),
        np.asarray(cell_neighbors), directions, np.asarray(sigma_t),
    )
    return _sweep_prepared_quads(cell_areas, prepared_directions, angular_source,
                               boundary_inflow)


def _prepare_quad_directions(cell_areas, face_lengths, normals, cell_neighbors,
                             directions, sigma_t):
    """Compute the upstream order and fixed balance terms for each direction."""
    n_cells = len(cell_areas)
    # The collision term in the cell balance is the same for every direction.
    # In a void cell this term is zero, so neutrons stream through without collisions.
    collision = sigma_t * cell_areas
    prepared_directions = []

    for m, direction in enumerate(directions):
        # The dot product is negative for inflow and positive for outflow.
        # Multiplying by face length gives the signed streaming coefficient.
        face_dots = normals @ direction
        streaming = face_lengths * face_dots

        # Step differencing uses the cell flux on every outgoing face.
        # Add their streaming coefficients to the collision coefficient.
        denominator = collision + np.sum(np.where(face_dots > 0, streaming, 0), axis=1)

        # Store each incoming face and its coefficient for the sweep.
        # Also count how many upstream faces each cell is waiting for.
        incoming = [[] for _ in range(n_cells)]
        downstream = [[] for _ in range(n_cells)]
        pending = [0] * n_cells
        # Pair the cell and face indices from nonzero to visit each incoming face once.
        for cell, face in zip(*np.nonzero(face_dots < 0)):
            neighbor = cell_neighbors[cell, face]
            # The minus sign turns an incoming coefficient into a magnitude.
            incoming[cell].append((face, neighbor, -streaming[cell, face]))
            if neighbor != -1:
                # Record which cell becomes one step closer to ready when
                # its upstream neighbor is scheduled.
                pending[cell] += 1
                downstream[neighbor].append(cell)

        # Exterior inflow is already prescribed, so only interior faces
        # can hold up a cell. The queue starts with cells that have no waits.
        ready = deque(cell for cell, count in enumerate(pending) if count == 0)
        order = []
        while ready:
            # Take the next ready cell and put it in the sweep order.
            cell = ready.popleft()
            order.append(cell)
            for neighbor in downstream[cell]:
                # One upstream face is now accounted for. Add the neighbor
                # to the queue as soon as all of its upstream faces are ready.
                pending[neighbor] -= 1
                if pending[neighbor] == 0:
                    ready.append(neighbor)

        # If the queue runs out early, some cells are still waiting on
        # each other. Report the direction where the sweep would stall.
        if len(order) != n_cells:
            raise ValueError(f"Sweep stalled for direction {m}. Check face dependencies.")
        prepared_directions.append((order, incoming, denominator))

    return prepared_directions


def _sweep_prepared_quads(cell_areas, prepared_directions, angular_source,
                         boundary_inflow):
    """Evaluate the cell balance in the precomputed order."""
    # Start fresh for this source. Each column holds one direction's flux.
    psi = np.zeros((len(cell_areas), len(prepared_directions)))

    for m, (order, incoming, denominator) in enumerate(prepared_directions):
        for cell in order:
            inflow_sum = 0.0
            for face, neighbor, coefficient in incoming[cell]:
                # An exterior face uses the prescribed value. An interior
                # face takes the flux from the already-solved upstream cell.
                if neighbor == -1:
                    face_flux = boundary_inflow[cell, face, m]
                else:
                    face_flux = psi[neighbor, m]
                inflow_sum += face_flux * coefficient

            # Multiply the source density by the cell area. The sum of
            # source and inflow is divided by the cached loss coefficient.
            psi[cell, m] = (angular_source[cell, m] * cell_areas[cell] + inflow_sum) / denominator[cell]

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
    returns the angular flux psi with the same shape. Initialize a new
    sweep if the geometry, directions, or total cross sections change.
    """
    # Copy the areas so the source and collision terms keep using the same
    # areas even if the caller changes its input array later.
    cell_areas = np.array(cell_areas , dtype = float)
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
    # Build the order and coefficients once for the whole iterative solve.
    prepared_directions = _prepare_quad_directions(
        cell_areas , face_lengths , normals , cell_neighbors , directions , sigma_t ,
    )

    # Each call uses the saved order and coefficients with the new source.
    def sweep(angular_source):
        angular_source = np.asarray(angular_source , dtype = float)

        ### Checks ###
        if angular_source.shape != source_shape:
            raise ValueError(f'angular_source must have shape {source_shape}.')

        if not np.all(np.isfinite(angular_source)):
            raise ValueError('The angular source must be finite.')

        return _sweep_prepared_quads(
            cell_areas , prepared_directions , angular_source , boundary_inflow ,
        )

    return sweep

# fixed_source.py
# Iterate scattering and fission sources for a prescribed external source.
# The sweep takes angular source and returns angular flux as (cells, directions).
# The external source is integrated over angle, with one value per cell.

#################
#### Modules ####
#################

import numpy as np

#################
### Functions ###
#################


def solve_fixed_source(sweep , weights , sigma_s , nu_sigma_f , external_source ,
                       tolerance = 1e-8 , max_iterations = 500):
    # Return the scalar flux and the relative flux change from each iteration.
    weights = np.asarray(weights , dtype = float)
    sigma_s = np.asarray(sigma_s , dtype = float)
    nu_sigma_f = np.asarray(nu_sigma_f , dtype = float)
    external_source = np.asarray(external_source , dtype = float)

    ### Checks ###
    if not callable(sweep):
        raise ValueError('Sweep must be a function.')

    if weights.ndim != 1 or weights.size == 0:
        raise ValueError('Weights must be a nonempty one-dimensional array.')

    if not np.all(np.isfinite(weights)) or np.any(weights <= 0):
        raise ValueError('Weights must be finite and positive.')

    weight_sum = np.sum(weights)
    if not np.isclose(weight_sum , 4 * np.pi):
        raise ValueError('Direction weights must sum to 4*pi.')

    if external_source.ndim != 1 or external_source.size == 0:
        raise ValueError('External source must contain one value per cell.')

    for values in (external_source , sigma_s , nu_sigma_f):
        if values.shape != external_source.shape:
            raise ValueError('Source and cross-section arrays must use the same cell shape.')

        if not np.all(np.isfinite(values)) or np.any(values < 0):
            raise ValueError('Sources and cross sections must be finite and nonnegative.')

    if np.ndim(tolerance) != 0 or not np.isfinite(tolerance) or tolerance <= 0:
        raise ValueError('Tolerance must be a positive finite scalar.')

    if not isinstance(max_iterations , (int , np.integer)) or max_iterations < 1:
        raise ValueError('Maximum iterations must be a positive integer.')

    ### Initial flux ###
    phi = np.zeros_like(external_source)
    changes = []

    ### Source iteration ###
    for _ in range(max_iterations):
        # The first sweep starts with the external source and any prescribed inflow.
        # Later sweeps use the previous flux to compute the scattering and fission sources.
        scattering_source = sigma_s * phi
        fission_source = nu_sigma_f * phi
        source_per_angle = (external_source + scattering_source + fission_source) / weight_sum

        # Isotropic source means each direction gets the same per-angle value.
        angular_source = np.empty((external_source.size , weights.size))
        for direction in range(weights.size):
            angular_source[: , direction] = source_per_angle

        psi = np.asarray(sweep(angular_source))

        ### Sweep result checks ###
        if psi.shape != angular_source.shape:
            raise ValueError('Angular flux must have the same shape as the angular source.')

        if not np.all(np.isfinite(psi)):
            raise ValueError('The sweep returned nonfinite angular flux.')

        ### Scalar flux and convergence ###
        new_phi = np.sum(psi * weights , axis = 1) # Sum over directions to get one value per cell.
        # Scale the largest cell-by-cell change by the larger of the old and new peak fluxes.
        flux_scale = max(np.max(np.abs(new_phi)) , np.max(np.abs(phi)))
        if flux_scale > 0:
            relative_change = np.max(np.abs(new_phi - phi)) / flux_scale
        else:
            relative_change = 0.0 # Both flux arrays are zero.

        changes.append(relative_change)
        phi = new_phi
        if relative_change <= tolerance:
            return phi , np.array(changes)

    raise RuntimeError(f'Fixed-source iteration did not converge in {max_iterations} '
                       f'iterations. Last relative change: {changes[-1]:.3e}')

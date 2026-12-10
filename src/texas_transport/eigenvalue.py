# eigenvalue.py
# Helpers and a scaled power-iteration for finding one global k_eff.
# k_eff is the effective neutron multiplication factor for the whole system.
# The caller supplies the transport sweep and its geometry.
# The eigenvalue calculation excludes external volume sources (and the possible incident beam).
#
# scalar_flux: average scalar neutron flux in each cell.
# nu_sigma_f: average neutrons per fission times the macroscopic fission cross section.
# fission_source: neutron production in each cell, before dividing by k_eff.
# cell_areas: area of each cell; all cell arrays must use the same cell order.
# Void cells remain in the arrays and have zero fission production.
# Old/new inputs refer to consecutive iterations; tolerances are allowed changes.

#################
#### Modules ####
#################

import numpy as np

#################
### Functions ###
#################

def compute_fission_source(scalar_flux , nu_sigma_f , cell_areas):  # Calculate each cell's fission source and the area-weighted total.
    scalar_flux = np.asarray(scalar_flux , dtype = float)
    nu_sigma_f = np.asarray(nu_sigma_f , dtype = float)
    cell_areas = np.asarray(cell_areas , dtype = float)

    ### Checks ###
    if scalar_flux.ndim != 1 or nu_sigma_f.ndim != 1 or cell_areas.ndim != 1:
        raise ValueError('Inputs should be one dimensional.')

    if scalar_flux.size == 0 or nu_sigma_f.size == 0 or cell_areas.size == 0:
        raise ValueError('Inputs should not be empty.')

    if scalar_flux.shape != nu_sigma_f.shape or scalar_flux.shape != cell_areas.shape:
        raise ValueError('Inputs must have the same array shape.')

    if np.any(scalar_flux < 0):
        raise ValueError('Negative scalar flux is nonphysical.')

    if np.any(nu_sigma_f < 0):
        raise ValueError('Negative fission XS is nonphysical.')

    if np.any(cell_areas <= 0):
        raise ValueError('Negative/zero cell area is nonphysical.')

    # np.isfinite checks each entry; np.all is True only if every entry is finite.
    if not np.all(np.isfinite(scalar_flux)) or not np.all(np.isfinite(nu_sigma_f)) or not np.all(np.isfinite(cell_areas)):
        raise ValueError('Input contains a NaN or Infinite quantity.')

    ### Fission Source Calculation ###
    fission_source = scalar_flux * nu_sigma_f # Production rate per unit volume (this is fission source per cell), before k_eff or angular scaling.

    ### Integration Calculation ###
    fP = fission_source * cell_areas # Area-weighted fission production for each cell.
    total_fiss_source = np.sum(fP)

    return fission_source , total_fiss_source # Return the cell source array and its integrated total.

def update_keff(old_keff , old_total , new_total , target_total = 1.0):  # Return the updated k and the normalization factor.
    ### Checks ###
    for value in (old_keff , old_total , new_total , target_total):
        if np.ndim(value) != 0:
            raise ValueError('Inputs should be single values, not arrays.')

        if np.asarray(value).dtype.kind not in ('i' , 'u' , 'f'):
            raise ValueError('Inputs should be real numeric values.')

        if not np.isfinite(value):
            raise ValueError('Input contains a NaN or Infinite quantity.')

        if value <= 0:
            raise ValueError('Inputs should be greater than zero.')

    ### Calculations ###
    # If total fission production grows between outer iterations, k grows by the same factor.
    ratio = new_total / old_total
    new_keff = ratio * old_keff

    ### Normalization ###
    normalization_factor = target_total / new_total # Apply this factor to the new flux and fission source in the transport loop.

    return new_keff , normalization_factor

def check_eigenvalue_convergence(old_keff , new_keff , old_source , new_source , cell_areas , k_tolerance , source_tolerance): # Check that both k and the normalized fission-source shape have stopped changing.
    old_source = np.asarray(old_source , dtype = float)
    new_source = np.asarray(new_source , dtype = float)
    cell_areas = np.asarray(cell_areas , dtype = float)

    ### Checks ###
    for value in (old_keff , new_keff , k_tolerance , source_tolerance):
        if np.ndim(value) != 0:
            raise ValueError('k_eff values and tolerances should be simple numeric values.')

        if np.asarray(value).dtype.kind not in ('i' , 'u' , 'f'): # i = regular integer , u = unsigned integer (basically just the magnitude of the number; zero and positive whole numbers.); f = float
            raise ValueError('k_eff values and tolerances should be real numeric values.')

        if not np.isfinite(value):
            raise ValueError('k_eff values and tolerances should be finite.')

    if old_keff <= 0 or new_keff <= 0:
        raise ValueError('Old and new k_eff must be greater than zero.')

    if k_tolerance < 0 or source_tolerance < 0:
        raise ValueError('Tolerances must be zero or greater.')

    for value in (old_source , new_source , cell_areas):
        if value.ndim != 1:
            raise ValueError('Sources and cell areas should be one dimensional arrays.')

        if value.size == 0:
            raise ValueError('Sources and cell areas should not be empty.')

        if value.shape != old_source.shape:
            raise ValueError('Sources and cell areas must have the same array shape.')

        if not np.all(np.isfinite(value)):
            raise ValueError('Sources and cell areas must contain finite numbers.')

    if np.any(old_source < 0) or np.any(new_source < 0):
        raise ValueError('Negative fission source is nonphysical.')

    if np.any(cell_areas <= 0):
        raise ValueError('Negative/zero cell area is nonphysical.')

    # With positive areas, each source needs a positive entry to be normalized.
    if not np.any(old_source > 0) or not np.any(new_source > 0):
        raise ValueError('Old and new sources must each have positive fission production.')

    ### Calculations ###
    old_keff = float(old_keff)
    new_keff = float(new_keff)
    rel_k_change = abs(new_keff - old_keff) / new_keff

    old_source_contribution = old_source * cell_areas # Finds (old) source contribution in each individual cell
    old_source_contribution /= np.sum(old_source_contribution) # Normalizes to one

    new_source_contribution = new_source * cell_areas # Finds (new) source contribution in each individual cell
    new_source_contribution /= np.sum(new_source_contribution) # Normalizes to one

    # Compare source shapes by adding the absolute change in each cell's share of production.
    source_change = np.sum(np.abs(new_source_contribution - old_source_contribution))

    if rel_k_change > k_tolerance or source_change > source_tolerance:
        return False
    else:
        return True


def scaled_power_iteration(sweep , weights , sigma_s , nu_sigma_f , cell_areas , initial_flux = None , initial_keff = 1.0 , * , k_tolerance = 1e-6 , source_tolerance = 1e-6 , scattering_tolerance = 1e-8 , max_iterations = 500 , max_scattering_iterations = 500):
                                                                               # ^^ Initial guess                           ^ Optional definitions that the user can omit to define. If being supplied, needs to be done by name.
    weights = np.asarray(weights , dtype = float)
    sigma_s = np.asarray(sigma_s , dtype = float)
    nu_sigma_f = np.asarray(nu_sigma_f , dtype = float)
    cell_areas = np.asarray(cell_areas , dtype = float)

    ### Checks ###
    if not callable(sweep):
        raise ValueError('Sweep must be a function.')

    if weights.ndim != 1 or weights.size == 0:
        raise ValueError('Weights must be a nonempty one dimensional array.')

    if not np.all(np.isfinite(weights)) or np.any(weights <= 0):
        raise ValueError('Weights must be finite and greater than zero.')

    if cell_areas.ndim != 1 or cell_areas.size == 0:
        raise ValueError('Cell areas must be a nonempty one dimensional array.')

    if not np.all(np.isfinite(cell_areas)) or np.any(cell_areas <= 0):
        raise ValueError('Cell areas must be finite and greater than zero.')

    for values in (sigma_s , nu_sigma_f):
        if values.shape != cell_areas.shape:
            raise ValueError('Cross section arrays must match the shape of cell_areas.')
        if not np.all(np.isfinite(values)) or np.any(values < 0):
            raise ValueError('Cross sections must be finite and nonnegative.')

    if not np.any(nu_sigma_f > 0):
        raise ValueError('At least one cell must have a positive fission coefficient.')

    if initial_flux is not None:
        initial_flux = np.asarray(initial_flux , dtype = float)
        if initial_flux.shape != cell_areas.shape:
            raise ValueError('Initial flux must match the shape of cell_areas.')
        if not np.all(np.isfinite(initial_flux)) or np.any(initial_flux < 0):
            raise ValueError('Initial flux must be finite and nonnegative.')
        if not np.any((initial_flux > 0) & (nu_sigma_f > 0)):
            raise ValueError('Initial flux must be positive in at least one fissioning cell.')

    for value in (initial_keff , k_tolerance , source_tolerance , scattering_tolerance):
        if np.ndim(value) != 0 or np.asarray(value).dtype.kind not in ('i' , 'u' , 'f'):
            raise ValueError('Initial k_eff and tolerances must be real numeric scalars.')
        if not np.isfinite(value) or value < 0:
            raise ValueError('Initial k_eff and tolerances must be finite and nonnegative.')

    if initial_keff == 0:
        raise ValueError('Initial k_eff must be greater than zero.')

    for limit in (max_iterations , max_scattering_iterations):
        if np.ndim(limit) != 0 or np.asarray(limit).dtype.kind not in ('i' , 'u') or limit < 1:
            raise ValueError('Iteration limits must be positive integers.')

    ### Initial flux and fission source ###
    if initial_flux is None:
        scalar_flux = np.ones_like(cell_areas) # provides an initial flux guess for every cell (specifically 1 n/cm2-s)
    else:
        scalar_flux = initial_flux.copy() # In case user has a guess they want to supply for each cell in the mesh

    old_keff = float(initial_keff) # first sweep keff definition -- will update throughout function
    old_source , old_total = compute_fission_source(scalar_flux , nu_sigma_f , cell_areas) ## same as above but with fission source per cell and total

    ### Outer Power Iteration ###
    weight_sum = np.sum(weights)

    for _ in range(max_iterations):
        # Hold fission/k fixed while the inner sweeps update scattering from the latest flux.
        fission_term = old_source / old_keff

    ### Inner Scattering Iteration
        for _ in range(max_scattering_iterations):
            scattering_source = sigma_s * scalar_flux # this is not angle dependent... yet. Scattering source per cell before splitting into directions.
            source_per_angle = (fission_term + scattering_source) / weight_sum
            angular_source = np.empty((cell_areas.size , weights.size)) # rows are cells; columns are sweep directions

            # Copy the "per cell" source values into each direction column
            for direction in range(weights.size):
                angular_source[: , direction] = source_per_angle

            # Sweep all directions after every source column has been filled.
            angular_flux = sweep(angular_source)
            # Each row is one cell. Its dot product with the weights sums flux over directions.
            new_scalar_flux = angular_flux @ weights

            # Compare for convergence
            flux_change = np.max(np.abs(new_scalar_flux - scalar_flux)) / np.max(np.abs(new_scalar_flux))
            scalar_flux = new_scalar_flux

            if flux_change <= scattering_tolerance:
                break

        else:
            raise RuntimeError(f"Scattering source value did not converge in {max_scattering_iterations} iterations.")

        # Defining new sources to find new keff as well as checking if it converged
        new_source , new_total = compute_fission_source(scalar_flux , nu_sigma_f , cell_areas)
        new_keff , normalization_factor = update_keff(old_keff , old_total , new_total)
        converged = check_eigenvalue_convergence(old_keff , new_keff , old_source , new_source , cell_areas , k_tolerance , source_tolerance)

        if converged:
            return float(new_keff)

        # The eigenproblem leaves the flux magnitude arbitrary. Scale all three together
        # so the next iteration starts with unit total production and the same spatial shape.
        scalar_flux = scalar_flux * normalization_factor
        old_source = new_source * normalization_factor
        old_total = new_total * normalization_factor
        old_keff = new_keff
        
    else:
        raise RuntimeError(f'New k_eff value did not converge in {max_iterations} iterations')

# sweep_handoff.py
# Check boundary inflow, one eigenvalue source update, and fixed-source iteration.

#################
#### Modules ####
#################

import numpy as np

from src.texas_transport.eigenvalue import compute_fission_source , update_keff
from src.texas_transport.fixed_source import solve_fixed_source
from src.texas_transport.sweep import initialize_quad_sweep

#################
### Functions ###
#################


def main():
    ### Two-cell geometry ###
    areas = np.ones(2)
    lengths = np.ones((2 , 4))
    # Face order is left, right, bottom, top for both cells.
    square_normals = [[-1 , 0] , [1 , 0] , [0 , -1] , [0 , 1]]
    normals = np.array([square_normals , square_normals])
    neighbors = np.array([[-1 , 1 , -1 , -1] , [0 , -1 , -1 , -1]])
    directions = np.array([[1 , 0] , [-1 , 0]])
    weights = np.full(2 , 2 * np.pi)
    sigma_t = np.ones(2)
    sweep = initialize_quad_sweep(areas , lengths , normals , neighbors ,
                                  directions , sigma_t)

    ### Boundary inflow checks ###
    inflow = np.zeros((2 , 4 , 2))
    zero_inflow_sweep = initialize_quad_sweep(areas , lengths , normals , neighbors ,
                                              directions , sigma_t , boundary_inflow = inflow)
    unit_source = np.ones((2 , 2))
    # With unit source and unit coefficients, (1 + inflow)/2 gives 0.5, then 0.75.
    # Reversing direction swaps which cell the neutrons reach first.
    vacuum_flux = sweep(unit_source)
    np.testing.assert_allclose(vacuum_flux , [[0.5 , 0.75] , [0.75 , 0.5]])
    np.testing.assert_array_equal(zero_inflow_sweep(unit_source) , vacuum_flux)

    # A beam of magnitude 2 enters the left face in the +x direction.
    inflow = np.zeros((2 , 4 , 2))
    inflow[0 , 0 , 0] = 2.0
    beam_sweep = initialize_quad_sweep(areas , lengths , normals , neighbors ,
                                       directions , sigma_t , boundary_inflow = inflow)
    np.testing.assert_allclose(beam_sweep(np.zeros((2 , 2))) , [[1.0 , 0.0] , [0.5 , 0.0]])
    np.testing.assert_allclose(beam_sweep(unit_source) , [[1.5 , 0.75] , [1.25 , 0.5]])

    with np.testing.assert_raises_regex(ValueError , 'boundary_inflow must have shape'):
        initialize_quad_sweep(areas , lengths , normals , neighbors ,
                              directions , sigma_t , boundary_inflow = np.zeros((2 , 4)))

    with np.testing.assert_raises_regex(ValueError , 'finite angular flux'):
        initialize_quad_sweep(areas , lengths , normals , neighbors ,
                              directions , sigma_t , boundary_inflow = np.full((2 , 4 , 2) , np.nan))

    # Give cell 0 an artificial upstream neighbor on its left face.
    # Cell 1 already depends on cell 0, so neither can be scheduled for +x.
    cyclic_neighbors = neighbors.copy()
    cyclic_neighbors[0 , 0] = 1

    # Check that initialization reports the blocked direction.
    with np.testing.assert_raises_regex(ValueError , 'Sweep stalled for direction 0'):
        initialize_quad_sweep(areas , lengths , normals , cyclic_neighbors ,
                              directions[:1] , sigma_t)

    print('PASS: default vacuum, explicit zero inflow, and prescribed inflow.')
    print('PASS: repeated sweeps accept different sources and malformed inflow is rejected.')
    print('PASS: the initializer reports a cyclic face dependency.')

    ### One eigenvalue update ###
    # Use Jose's helper to build a synthetic source for a single update.
    old_keff = 1.0
    nu_sigma_f = np.array([0.2 , 0.4])
    old_source , old_total = compute_fission_source([1.0 , 2.0] , nu_sigma_f , areas)
    source_per_angle = old_source / (old_keff * weights.sum())
    angular_source = np.empty((areas.size , weights.size))
    for direction in range(weights.size):
        angular_source[: , direction] = source_per_angle

    psi = sweep(angular_source)
    phi = np.sum(psi * weights , axis = 1)
    new_source , new_total = compute_fission_source(phi , nu_sigma_f , areas)
    new_keff , scale = update_keff(old_keff , old_total , new_total)

    ### Eigenvalue update checks ###
    np.testing.assert_allclose(phi , [0.2 , 0.425])
    # Production was 1.0 and is now 0.2*0.2 + 0.4*0.425 = 0.21 after one sweep.
    np.testing.assert_allclose(new_keff , 0.21)
    np.testing.assert_allclose(np.sum(new_source * scale * areas) , 1.0)
    print('PASS: sweep callback and eigenvalue helper update agree with the hand calculation.')

    ### Fixed-source iteration ###
    # With symmetric sources, transport gives phi = (5/8)*total_source
    # in each cell. Here total_source = 1 + (0.25 + 0.15)*phi.
    phi , changes = solve_fixed_source(
        sweep , weights , np.full(2 , 0.25) , np.full(2 , 0.15) , np.ones(2) ,
    )

    ### Fixed-source checks ###
    np.testing.assert_allclose(phi , 5 / 6 , rtol = 1e-8)
    assert changes[-1] <= 1e-8
    print(f'PASS: fixed-source flux matches 5/6 after {len(changes)} iterations.')


if __name__ == '__main__':
    main()

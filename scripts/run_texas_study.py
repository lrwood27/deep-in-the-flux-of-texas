"""Run the additional Texas refinement cases from the repository root."""

import argparse
from itertools import permutations, product
import json
from pathlib import Path
from time import perf_counter

import numpy as np
from numba import njit

from src.texas_transport.eigenvalue import scaled_power_iteration
from src.texas_transport.fixed_source import solve_fixed_source
from src.texas_transport.sweep import sweep_quads


@njit
def upstream_order(upstream):
    """Put each cell after all of its incoming neighbors."""
    n_cells = len(upstream)
    pending = np.zeros(n_cells, dtype=np.int32)
    first = np.full(n_cells, -1, dtype=np.int32)
    following = np.empty(n_cells * 4, dtype=np.int32)
    downstream = np.empty(n_cells * 4, dtype=np.int32)
    edge = 0
    for cell in range(n_cells):
        for neighbor in upstream[cell]:
            if neighbor >= 0:
                # this cell needs flux from neighbor, so add it to that neighbor's list of waiting cells
                pending[cell] += 1
                downstream[edge] = cell
                following[edge] = first[neighbor]
                first[neighbor] = edge
                edge += 1

    # pending counts incoming neighbors. We can start with cells that have none.
    order = np.empty(n_cells, dtype=np.int32)
    count = 0
    for cell in range(n_cells):
        if pending[cell] == 0:
            order[count] = cell
            count += 1
    index = 0
    while index < count:
        # first and following let us visit just the cells waiting on this one
        edge = first[order[index]]
        while edge >= 0:
            cell = downstream[edge]
            pending[cell] -= 1
            # once the last incoming neighbor is accounted for, add this cell to the ready list
            if pending[cell] == 0:
                order[count] = cell
                count += 1
            edge = following[edge]
        index += 1
    if count != n_cells:
        raise ValueError('Sweep stalled. Check the face dependencies.')
    return order


@njit
def sweep_compiled(source, areas, order, upstream, coefficients, loss, beam):
    """Apply the same step-difference balance in the prepared order."""
    angular_flux = np.empty((len(order), len(areas)))
    for direction in range(len(order)):
        for cell in order[direction]:
            # start with inflow from the panhandle, then add flux crossing each incoming interior face
            inflow = beam[direction, cell]
            for face in range(4):
                neighbor = upstream[direction, cell, face]
                if neighbor >= 0:
                    inflow += coefficients[direction, cell, face] * angular_flux[direction, neighbor]
            # step differencing uses this one cell flux on all its outgoing faces
            angular_flux[direction, cell] = (source[cell, direction] * areas[cell] + inflow) / loss[direction, cell]
    # the solvers expect a row per cell and a column per direction
    return angular_flux.T


def geometry(level):
    with np.load(f'data/processed/calculation_params_ref{level}.npz') as data:
        return {name: data[name] for name in data.files}


def boundary_current(mesh, directions, weights):
    tags = mesh['face_bc'] == 1
    # for unit angular inflow, sum the inward normal components using angle weights and face lengths
    inward = np.maximum(0, -(mesh['normals'][tags] @ directions.T))
    return float(mesh['face_lengths'][tags] @ (inward @ weights))


def make_s6():
    # Positive-octant level-symmetric S6 values from the published table.
    low, mid, high = 0.2666355, 0.6815076, 0.9261808
    directions = []
    weights = []
    # permute the 3D cosines, then keep x and y for the 2D sweep. Both signs of z give the same path here.
    for cosines, weight in [((low, low, high), 0.1761263), ((low, mid, mid), 0.1572071)]:
        for x, y, z in sorted(set(permutations(cosines))):
            magnitude = np.sqrt(x*x + y*y + z*z)
            for sx, sy in product((-1, 1), repeat=2):
                directions.append([sx * x / magnitude, sy * y / magnitude])
                weights.append(weight)
    # the weights still cover the full solid angle, so their sum is 4*pi
    weights = 4 * np.pi * np.array(weights) / sum(weights)
    assert len(directions) == 24
    return {'directions': directions, 'weights': weights.tolist()}


def run_case(level, angular_order, case, target_current, destination):
    mesh = geometry(level)
    areas = mesh['cell_areas']
    ids = mesh['cell_mat']
    neighbors = mesh['cell_neighbors']
    assert np.all((neighbors >= -1) & (neighbors < len(areas)))
    tags = mesh['face_bc'] == 1
    assert tags.sum() == 20 * 2**level and np.all(neighbors[tags] == -1)
    directions = np.array(case['directions'])
    weights = np.array(case['weights'])
    np.testing.assert_allclose(weights.sum(), 4 * np.pi)
    total, scatter, fission = [np.array(case[key])[ids] for key in ('sigma_t', 'sigma_s', 'nu_sigma_f')]
    baseline_source = np.array([0.0, case['weak_source'], case['strong_source']])[mesh['cell_source']]
    comparison_source = np.array([0.0, case['weak_source'], case['comparison_strong_source']])[mesh['cell_source']]
    # scale the beam so the same total current enters the panhandle on every mesh and quadrature
    amplitude = target_current / boundary_current(mesh, directions, weights)

    n = len(areas)
    m = len(directions)
    order = np.empty((m, n), dtype=np.int32)
    upstream = np.empty((m, n, 4), dtype=np.int32)
    coefficients = np.empty((m, n, 4))
    loss = np.empty((m, n))
    incoming_beam = np.empty((m, n))
    for i, direction in enumerate(directions):
        # a negative dot product means the direction points into the cell across that face
        projection = mesh['normals'] @ direction
        streaming = mesh['face_lengths'] * projection
        upstream[i] = np.where(projection < 0, neighbors, -1)
        order[i] = upstream_order(upstream[i])
        coefficients[i] = np.where(projection < 0, -streaming, 0.0)
        # collisions and streaming out through the faces both contribute to the loss in the cell balance
        loss[i] = total * areas + np.sum(np.where(projection > 0, streaming, 0.0), axis=1)
        incoming_beam[i] = amplitude * np.sum(np.where(tags, coefficients[i], 0.0), axis=1)

    # Check all directions against the repository sweep on level 1 and
    # a representative direction on level 2 before using this kernel.
    sample_size = m if level == 1 else 1
    sample = np.random.default_rng(45).uniform(0, 1, size=(n, sample_size))
    boundary = amplitude * (tags[:, :, None] & (mesh['normals'] @ directions[:sample_size].T < 0))
    expected = sweep_quads(areas, mesh['face_lengths'], mesh['normals'], neighbors,
                            directions[:sample_size], total, sample, boundary)
    actual = sweep_compiled(sample, areas, order[:sample_size], upstream[:sample_size],
                            coefficients[:sample_size], loss[:sample_size], incoming_beam[:sample_size])
    np.testing.assert_allclose(actual, expected, rtol=2e-13, atol=1e-13)
    check_error = float(np.max(np.abs(actual - expected)))
    print(f'Level {level} S{angular_order}: original sweep matched within {check_error:.3g}.', flush=True)

    # use vacuum inflow to find k_eff from the system's own neutron production
    beam = np.zeros_like(incoming_beam)
    sweeps = 0
    start = perf_counter()

    def sweep(source):
        nonlocal sweeps
        sweeps += 1
        if sweeps % 100 == 0:
            print(f'Level {level} S{angular_order}: {sweeps} sweeps at {perf_counter() - start:.1f}s', flush=True)
        return sweep_compiled(source, areas, order, upstream, coefficients, loss, beam)

    keff = scaled_power_iteration(sweep, weights, scatter, fission, areas)
    eigen_seconds = perf_counter() - start
    eigen_sweeps = sweeps
    print(f'Level {level} S{angular_order}: k_eff={keff:.10f} in {eigen_sweeps} sweeps.', flush=True)
    if not 0 < keff < 1:
        raise ValueError('The source-driven case requires a subcritical eigenvalue.')

    # turn the beam on for both population-source runs using the same sweep order
    beam[:] = incoming_beam
    baseline, baseline_changes = solve_fixed_source(sweep, weights, scatter, fission, baseline_source)
    comparison, comparison_changes = solve_fixed_source(sweep, weights, scatter, fission, comparison_source)
    assert np.all(np.isfinite(baseline)) and np.all(baseline >= 0)
    assert np.all(np.isfinite(comparison)) and np.all(comparison >= 0)
    destination.mkdir(parents=True, exist_ok=True)
    (destination / 'case.json').write_text(json.dumps(case, indent=2) + '\n', encoding='utf-8')
    np.savez(destination / 'flux.npz', baseline=baseline, comparison=comparison,
             baseline_changes=baseline_changes, comparison_changes=comparison_changes,
             baseline_source=baseline_source, comparison_source=comparison_source, keff=keff,
             directions=directions, weights=weights, panhandle_inflow=amplitude, flux_gamma=0.5,
             sigma_t=total, sigma_s=scatter, nu_sigma_f=fission,
             eigen_sweeps=eigen_sweeps, eigen_seconds=eigen_seconds, original_sweep_max_error=check_error)
    print(f'Level {level} S{angular_order}: baseline peak {baseline.max():.5f}, '
          f'comparison peak {comparison.max():.5f}. Saved {destination}.', flush=True)


def main():
    parser = argparse.ArgumentParser(description="Regenerate Texas report flux arrays.")
    parser.add_argument("--level", type=int, choices=(0, 1, 2),
                        help="Run only this mesh level. By default run all levels.")
    parser.add_argument("--force", action="store_true", help="Recompute existing arrays.")
    args = parser.parse_args()

    settings = json.loads(Path("configs/texas_study.json").read_text())
    target = settings.pop("panhandle_current")
    quadratures = {2: {}, 4: settings.pop("s4"), 6: make_s6()}
    out = Path("results/texas_extended_study")
    study_orders = {0: (2,), 1: (2, 4, 6), 2: (2, 4, 6)}
    levels = study_orders if args.level is None else (args.level,)

    for level in levels:
        for angular_order in study_orders[level]:
            destination = out / f"ref{level}_s{angular_order}"
            if (destination / "flux.npz").is_file() and not args.force:
                print(f"Using existing result for level {level} S{angular_order}.", flush=True)
                continue
            case = {**settings, **quadratures[angular_order]}
            run_case(level, angular_order, case, target, destination)


if __name__ == '__main__':
    main()

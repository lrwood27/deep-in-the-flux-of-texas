"""Rebuild the comparison plots and tables from the saved Texas beam runs."""

import csv
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import PowerNorm
from matplotlib.tri import Triangulation
import numpy as np

from scripts.run_texas_fixed_source import _plot_flux_panel

OUT = Path("results/texas_extended_study")
CASES = {
    (level, order): OUT / f"ref{level}_s{order}" / "flux.npz"
    for level, orders in [(0, (2,)), (1, (2, 4, 6)), (2, (2, 4, 6))]
    for order in orders
}


def read_npz(path):
    with np.load(path, allow_pickle=False) as data:
        return dict(data)


def plot_maps(name, title, fields, geometries, meshes):
    fig, axes = plt.subplots(1, len(fields), figsize=(5.4 * len(fields) + 0.8, 5.6),
                             layout='constrained', squeeze=False)
    axes = axes[0]
    norm = PowerNorm(0.5, vmin=0, vmax=max(field.max() for _, field, _ in fields))
    for ax, (level, field, label) in zip(axes, fields):
        geometry, mesh = geometries[level], meshes[level]
        neighbors = geometry['cell_neighbors']
        materials = geometry['cell_mat']
        # To trace Texas, keep faces where a Texas cell meets void (material 5) or the edge
        # of the mesh. Check for missing neighbors first since -1 indexes the last cell.
        inside = neighbors >= 0
        neighbor_is_texas = np.zeros(neighbors.shape, dtype=bool)
        neighbor_is_texas[inside] = materials[neighbors[inside]] != 5
        cells, faces = np.nonzero((materials[:, None] != 5) & ~neighbor_is_texas)
        polygons = mesh['nodes'][mesh['quads']] / 1000
        edges = polygons[cells[:, None], np.column_stack((faces, (faces + 1) % 4))]
        colors = _plot_flux_panel(ax, polygons, edges, field, norm, label)
        colors.set_cmap('viridis')
    axes[0].set_ylabel('Northing (km)')
    fig.suptitle(title)
    fig.colorbar(colors, ax=axes, label='Scalar flux (model units)\nPowerNorm (gamma = 0.5)')
    fig.savefig(OUT / name, dpi=180)
    plt.close(fig)


def coarse_parents(coarse_mesh, fine_mesh, coarse_areas, fine_areas):
    quads = coarse_mesh['quads']
    triangles = np.stack((quads[:, [0, 1, 2]], quads[:, [0, 2, 3]]), axis=1).reshape(-1, 3)
    x, y = coarse_mesh['nodes'].T
    lookup = Triangulation(x, y, triangles).get_trifinder()
    fine_x, fine_y = fine_mesh['centers'].T
    # Triangles 0 and 1 came from quad 0, 2 and 3 from quad 1, and so on.
    # For each fine cell center, integer division by 2 takes its triangle ID back to the parent quad.
    parents = lookup(fine_x, fine_y) // 2
    assert np.all(parents >= 0)
    np.testing.assert_array_equal(np.bincount(parents, minlength=len(quads)), 4)
    np.testing.assert_allclose(np.bincount(parents, weights=fine_areas), coarse_areas,
                               rtol=2e-9, atol=1e-10)
    return parents


def relative_difference(older, newer, weights):
    # Sum the absolute changes by cell area so increases and decreases both count.
    # The newer flux integrated over Texas sets the scale for that change.
    return np.dot(weights, np.abs(newer - older)) / np.dot(weights, np.abs(newer))


def main():
    results = {key: read_npz(path) for key, path in CASES.items()}
    geometries = [read_npz(f'data/processed/calculation_params_ref{i}.npz') for i in range(3)]
    meshes = [read_npz(f'data/processed/mesh_params_ref{i}.npz') for i in range(3)]
    rows = []
    currents = []
    for (level, order), run in results.items():
        geometry, mesh = geometries[level], meshes[level]
        for key in ('quads', 'cell_mat', 'cell_source'):
            np.testing.assert_array_equal(geometry[key], mesh[key])
        areas = geometry['cell_areas']
        texas = geometry['cell_mat'] != 5
        tags = geometry['face_bc'] == 1
        current = geometry['face_lengths'][tags] @ (
            np.maximum(0, -(geometry['normals'][tags] @ run['directions'].T)) @ run['weights']
        ) * float(run['panhandle_inflow'])
        currents.append(float(current))
        assert 0 < float(run['keff']) < 1
        row = dict(mesh_level=level, cells=len(areas), angular_order=order,
                   ordinates=len(run['weights']), h_model_cm=np.sqrt(areas.mean()),
                   keff=float(run['keff']), panhandle_inflow=float(run['panhandle_inflow']),
                   panhandle_current=float(current))
        for name, strength in [('baseline', 15), ('comparison', 30)]:
            np.testing.assert_array_equal(run[f'{name}_source'], np.array([0, 1, strength])[geometry['cell_source']])
            field, history = run[name], run[name + '_changes']
            assert np.all(np.isfinite(field)) and np.all(field >= 0) and history[-1] <= 1e-8
            row.update({f'{name}_peak': field.max(),
                        f'{name}_texas_mean': np.average(field[texas], weights=areas[texas]),
                        f'{name}_sweeps': len(history), f'{name}_last_change': history[-1]})
        rows.append(row)
    np.testing.assert_allclose(currents, currents[0], rtol=1e-9)
    with (OUT / 'results.csv').open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    spatial = []
    for coarse, fine, order in [(0, 1, 2), (1, 2, 2), (1, 2, 6)]:
        g, f = geometries[coarse], geometries[fine]
        coarse_areas, fine_areas = g['cell_areas'], f['cell_areas']
        parents = coarse_parents(meshes[coarse], meshes[fine], coarse_areas, fine_areas)
        texas = g['cell_mat'] != 5
        fine_texas = f['cell_mat'] != 5
        np.testing.assert_array_equal(texas[parents], fine_texas)
        # To compare flux on the same footprint, average the four children in each coarse cell by area.
        parent_areas = np.bincount(parents, weights=fine_areas)
        projected = np.bincount(parents, weights=fine_areas * results[fine, order]['baseline']) / parent_areas
        change = relative_difference(results[coarse, order]['baseline'][texas], projected[texas], coarse_areas[texas])
        # Sampling elevation and population at the new centers can change the IDs. Measure
        # how much Texas area got a different material or source ID from its parent.
        reclassified = [np.average(f[key][fine_texas] != g[key][parents[fine_texas]],
                                   weights=fine_areas[fine_texas])
                        for key in ('cell_mat', 'cell_source')]
        spatial.append((coarse, fine, order, change, *reclassified))

    angular = []
    for level in (1, 2):
        geometry = geometries[level]
        texas = geometry['cell_mat'] != 5
        for old, new in [(2, 4), (4, 6)]:
            change = relative_difference(results[level, old]['baseline'][texas],
                                         results[level, new]['baseline'][texas],
                                         geometry['cell_areas'][texas])
            angular.append((level, old, new, change))

    plot_maps('mesh_refinement_s2.png', 'Spatial sensitivity at S2',
              [(i, results[i, 2]['baseline'], f'Level {i} ({len(meshes[i]["quads"]):,} cells)')
               for i in range(3)], geometries, meshes)
    plot_maps('mesh_refinement_s6.png', 'Spatial sensitivity at S6',
              [(i, results[i, 6]['baseline'], f'Level {i} ({len(meshes[i]["quads"]):,} cells)')
               for i in (1, 2)], geometries, meshes)
    for level in (1, 2):
        plot_maps(f'angular_refinement_level{level}.png',
                  f'Angular sensitivity on the {len(meshes[level]["quads"]):,}-cell mesh',
                  [(level, results[level, order]['baseline'],
                    f'S{order} ({len(results[level, order]["weights"])} ordinates)')
                   for order in (2, 4, 6)], geometries, meshes)
    finest = results[2, 6]
    plot_maps('texas_scalar_flux.png', 'Texas scalar flux on the level-2 mesh with S6',
              [(2, finest['baseline'], 'Population sources and panhandle beam')], geometries, meshes)
    plot_maps('texas_flux_comparison.png', 'Population source sensitivity on the level-2 mesh with S6',
              [(2, finest[name], f'Strong / weak source ratio {ratio}')
               for name, ratio in [('baseline', 15), ('comparison', 30)]], geometries, meshes)

    fig, ax = plt.subplots(figsize=(7.2, 4.6), layout='constrained')
    for name, ratio in [('baseline', 15), ('comparison', 30)]:
        values = finest[name + '_changes']
        ax.semilogy(np.arange(1, len(values) + 1), values, label=f'Strong / weak = {ratio}')
    ax.axhline(1e-8, color='gray', linestyle='--', label='Stopping tolerance')
    ax.set(xlabel='Transport sweep', ylabel='Relative scalar-flux change',
           title='Fixed-source convergence on the level-2 mesh with S6')
    ax.grid(True, which='major', alpha=0.25)
    ax.legend()
    fig.savefig(OUT / 'fixed_source_convergence.png', dpi=180)
    plt.close(fig)

    lines = [
        '# Texas mesh and angular sensitivity results', '',
        'All runs use the same 2 MeV material tables and weak population source of 1. '
        'The strong source is 15 for the baseline and 30 for the comparison. '
        'The panhandle beam uses the same integrated incoming current at each resolution. '
        'The angular flux per inward ordinate is adjusted for each quadrature.', '',
        'Each eigenvalue run uses vacuum inflow and zero prescribed volume source. '
        'All seven cases converged to subcritical eigenvalues. Flux maps use Viridis with '
        'PowerNorm gamma 0.5 and share a color scale within each multi-panel figure.', '',
        '## Numerical results', '',
        '| Level | Cells | Quadrature | Ordinates | k-effective | Baseline peak | Baseline Texas mean | Comparison peak | Comparison Texas mean |',
        '| ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |',
    ]
    for row in rows:
        lines.append(f'| {row["mesh_level"]} | {row["cells"]:,} | S{row["angular_order"]} | {row["ordinates"]} | '
                     f'{row["keff"]:.6f} | {row["baseline_peak"]:.4f} | {row["baseline_texas_mean"]:.4f} | '
                     f'{row["comparison_peak"]:.4f} | {row["comparison_texas_mean"]:.4f} |')
    lines += ['', 'Flux values are in model units. Texas means are area-weighted. [Full result data and sweep counts](results.csv).', '',
              '## Baseline field differences', '',
              'Differences are area-weighted absolute changes over Texas, divided by the area-weighted integral of the newer field. '
              'For a spatial comparison, the refined flux is first averaged onto its parent cells.', '',
              '| Mesh levels | Quadrature | Flux difference | Area with a changed material ID | Area with a changed source ID |',
              '| --- | --- | ---: | ---: | ---: |']
    for coarse, fine, order, change, material_change, source_change in spatial:
        lines.append(f'| {coarse} to {fine} | S{order} | {change:.2%} | {material_change:.2%} | {source_change:.2%} |')
    lines += ['', '| Mesh level | Quadratures | Flux difference |', '| --- | --- | ---: |']
    for level, old, new, change in angular:
        lines.append(f'| {level} | S{old} to S{new} | {change:.2%} |')
    lines += ['', 'The spatial study includes the effect of resampling elevation and population at the new cell centers.',
              '', '## Plots', '',
              '- [Cartesian observed-order verification](../cartesian_convergence.png)',
              '- [Three spatial levels at S2](mesh_refinement_s2.png)',
              '- [Two finest spatial levels at S6](mesh_refinement_s6.png)',
              '- [S2, S4, and S6 at mesh level 1](angular_refinement_level1.png)',
              '- [S2, S4, and S6 at mesh level 2](angular_refinement_level2.png)',
              '- [Standalone level-2 S6 baseline map](texas_scalar_flux.png)',
              '- [Level-2 S6 population-source comparison](texas_flux_comparison.png)',
              '- [Level-2 S6 fixed-source convergence](fixed_source_convergence.png)',
              '', '## Reproduce', '',
              'Run the documented workflow in the repository results README to regenerate all arrays and figures.',
              '', 'The S6 directions and weights use the published level-symmetric values, with weights normalized to 4 pi. '
              '[SCEPTRE angular quadrature tables](https://www.osti.gov/servlets/purl/1773012#page=50)', '']
    (OUT / 'README.md').write_text('\n'.join(lines), encoding='utf-8')
    print('\n'.join(lines[:lines.index('## Reproduce')]), flush=True)


if __name__ == '__main__':
    main()

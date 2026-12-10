"""Run two steady Texas cases with different strong source strengths."""

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.colors import PowerNorm
from matplotlib.patheffects import withStroke

from src.texas_transport.fixed_source import solve_fixed_source
from src.texas_transport.sweep import initialize_quad_sweep

FLUX_GAMMA = 0.5
FLUX_LABEL = 'Scalar flux (model units)\nSquare-root color scale'


def _plot_flux_panel(ax, polygons, texas_edges, flux, norm, title):
    colors = PolyCollection(polygons, array=flux, edgecolors='none',
                            antialiaseds=False, cmap='viridis', norm=norm)
    ax.add_collection(colors)

    # A thin dark stroke keeps the white outline visible on bright flux cells.
    outline = LineCollection(texas_edges, colors='white', linewidths=0.8,
                             path_effects=[withStroke(linewidth=1.6, foreground='#202020')],
                             zorder=3)
    ax.add_collection(outline)
    ax.autoscale_view()
    ax.set_aspect('equal')
    ax.set_title(title)
    ax.set_xlabel('Easting (km)')
    return colors


def _save_flux_plots(output, polygons, material_ids, neighbors, fluxes, ratios):
    # Trace the faces where Texas meets either the void or the outer hull.
    texas_edges = []
    for cell in np.flatnonzero(material_ids != 5):
        for face, neighbor in enumerate(neighbors[cell]):
            if neighbor == -1 or material_ids[neighbor] == 5:
                next_vertex = (face + 1) % 4
                texas_edges.append(polygons[cell, [face, next_vertex]])

    baseline = fluxes[0]
    fig, ax = plt.subplots(figsize=(6.5, 5.5), layout='constrained')
    # the square-root scale gives low flux values more of the color range so we can see them on the map
    norm = PowerNorm(FLUX_GAMMA, vmin=0, vmax=baseline.max())
    colors = _plot_flux_panel(ax, polygons, texas_edges, baseline, norm,
                              f'Texas baseline (strong / weak = {ratios[0]:g})')
    ax.set_ylabel('Northing (km)')
    fig.colorbar(colors, ax=ax, label=FLUX_LABEL)
    fig.savefig(output / 'texas_scalar_flux.png', dpi=200)
    plt.close(fig)

    # Both comparison panels use the same flux-to-color mapping.
    fig, axes = plt.subplots(1, 2, figsize=(10, 5), layout='constrained')
    norm = PowerNorm(FLUX_GAMMA, vmin=0, vmax=max(flux.max() for flux in fluxes))
    for ax, flux, ratio in zip(axes, fluxes, ratios):
        colors = _plot_flux_panel(ax, polygons, texas_edges, flux, norm,
                                  f'Strong / weak = {ratio:g}')
    axes[0].set_ylabel('Northing (km)')
    fig.colorbar(colors, ax=axes, label=FLUX_LABEL)
    fig.savefig(output / 'texas_flux_comparison.png', dpi=200)
    plt.close(fig)


def main():
    ### Case inputs ###
    parser = argparse.ArgumentParser(description = 'Run a Texas fixed-source comparison.')
    parser.add_argument('case' , type = Path , help = 'JSON file of confirmed cross sections and sources')
    parser.add_argument('--keff' , required = True , type = float ,
                        help = 'Converged eigenvalue for the same mesh, materials, and quadrature')
    parser.add_argument('--geometry' , type = Path ,
                        default = Path('data/processed/calculation_params_ref0.npz'))
    parser.add_argument('--mesh' , type = Path , default = Path('data/processed/mesh_params_ref0.npz'))
    parser.add_argument('--output' , type = Path , default = Path('results/texas_fixed_source'))
    parser.add_argument('--panhandle-inflow' , type = float , default = 0.0 ,
                        help = 'Prescribed angular flux per inward ordinate on panhandle faces')
    args = parser.parse_args()

    ### Checks ###
    # The caller supplies k_eff from Jose's run of this same case.
    if not 0 < args.keff < 1:
        parser.error('The source-driven case requires a converged 0 < k_eff < 1.')

    if not np.isfinite(args.panhandle_inflow) or args.panhandle_inflow < 0:
        parser.error('Panhandle inflow must be finite and nonnegative.')

    if not args.geometry.is_file() or not args.mesh.is_file():
        parser.error('Provide both production exports, calculation_params_ref0.npz '
                     'and mesh_params_ref0.npz. The geometry-only export lacks material and source IDs.')

    if not args.case.is_file():
        parser.error(f'Case file does not exist: {args.case}')

    with args.case.open(encoding = 'utf-8') as case_file:
        case = json.load(case_file)

    required_inputs = ('sigma_t' , 'sigma_s' , 'nu_sigma_f' , 'directions' , 'weights' ,
                       'weak_source' , 'strong_source' , 'comparison_strong_source')
    for name in required_inputs:
        if name not in case or case[name] is None:
            parser.error(f'Fill in {name} in the case file.')

    ### Mesh exports ###
    # Keep the export's cell order in both the calculation and the plot.
    with np.load(args.geometry , allow_pickle = False) as data:
        for name in ('cell_areas' , 'face_lengths' , 'normals' , 'cell_neighbors' ,
                     'quads' , 'cell_mat' , 'cell_source'):
            if name not in data:
                parser.error(f'The production geometry export is missing {name}.')

        areas = data['cell_areas']
        lengths = data['face_lengths']
        normals = data['normals']
        neighbors = data['cell_neighbors']
        quads = data['quads']
        material_ids = data['cell_mat']
        source_ids = data['cell_source']

        if args.panhandle_inflow > 0:
            if 'face_bc' not in data:
                parser.error('Panhandle inflow requires face_bc tags in the geometry export.')
            panhandle_faces = data['face_bc'] == 1

    with np.load(args.mesh , allow_pickle = False) as mesh:
        for name , values in (('quads' , quads) , ('cell_mat' , material_ids) , ('cell_source' , source_ids)):
            if name not in mesh or not np.array_equal(mesh[name] , values):
                parser.error(f'The two exports must match in {name} and cell order.')

        if 'nodes' not in mesh:
            parser.error('The mesh export is missing node coordinates.')

        polygons = mesh['nodes'][quads] / 1000.0 # Plot geographic coordinates in km.

    ### Material checks and lookup ###
    # The tables contain six entries in material ID order. Material 5 is void.
    tables = []
    for name in ('sigma_t' , 'sigma_s' , 'nu_sigma_f'):
        table = np.asarray(case[name] , dtype = float)
        if table.shape != (6 ,) or not np.all(np.isfinite(table)) or np.any(table < 0):
            parser.error(f'{name} needs six finite, nonnegative values.')

        if table[5] != 0:
            parser.error('Material 5 is void and needs zero cross sections.')

        tables.append(table)

    if material_ids.shape != areas.shape or material_ids.dtype.kind not in ('i' , 'u'):
        parser.error('Provide one integer material ID per cell.')

    if np.any((material_ids < 0) | (material_ids > 5)):
        parser.error('Material IDs must be from 0 through 5.')

    if np.any(tables[1] > tables[0]):
        parser.error('Scattering cross sections cannot exceed total cross sections.')

    # Use the material ID of each cell to select its entry in each table.
    sigma_t , sigma_s , nu_sigma_f = [table[material_ids] for table in tables]

    ### Directions and boundary inflow ###
    directions = np.asarray(case['directions'] , dtype = float)
    weights = np.asarray(case['weights'] , dtype = float)
    if directions.ndim != 2 or directions.shape[1] != 2 or weights.shape != (len(directions) ,):
        parser.error('Provide one pair of direction cosines and one weight per ordinate.')

    boundary_inflow = None
    if args.panhandle_inflow > 0:
        if panhandle_faces.shape != neighbors.shape or not np.any(panhandle_faces):
            parser.error('The geometry export must tag at least one panhandle face with face_bc = 1.')
        if np.any(neighbors[panhandle_faces] != -1):
            parser.error('Panhandle inflow can only be applied on exterior faces.')

        # A direction enters the cell if it points against the outward normal.
        incoming = normals[panhandle_faces] @ directions.T < 0
        if not np.all(np.any(incoming , axis = 1)):
            parser.error('Each panhandle face needs at least one inward ordinate.')

        # Leave all other exterior faces at vacuum.
        boundary_inflow = np.zeros((*neighbors.shape , len(directions)))
        boundary_inflow[panhandle_faces] = args.panhandle_inflow * incoming

    sweep = initialize_quad_sweep(areas , lengths , normals , neighbors , directions ,
                                  sigma_t , boundary_inflow = boundary_inflow)

    ### Source checks and lookup ###
    if source_ids.shape != areas.shape or source_ids.dtype.kind not in ('i' , 'u'):
        parser.error('Provide one integer source ID per cell.')

    if np.any((source_ids < 0) | (source_ids > 2)):
        parser.error('Source IDs must be from 0 through 2.')

    if np.any(source_ids[material_ids == 5] != 0):
        parser.error('Void cells must have source ID 0.')

    weak = float(case['weak_source'])
    strong = float(case['strong_source'])
    comparison = float(case['comparison_strong_source'])
    if not np.all(np.isfinite([weak , strong , comparison])):
        parser.error('Source strengths must be finite.')

    if weak <= 0 or strong < 0 or comparison < 0 or comparison == strong:
        parser.error('Provide a positive weak source and two distinct nonnegative strong sources.')

    if not np.any(source_ids == 2):
        parser.error('The source map contains no strong-source cells to compare.')

    # IDs 0, 1, and 2 select no source, weak source, and strong source.
    baseline_source = np.array([0.0 , weak , strong])[source_ids]
    comparison_source = np.array([0.0 , weak , comparison])[source_ids]

    ### Fixed-source runs ###
    baseline , baseline_changes = solve_fixed_source(
        sweep , weights , sigma_s , nu_sigma_f , baseline_source ,
    )
    changed , comparison_changes = solve_fixed_source(
        sweep , weights , sigma_s , nu_sigma_f , comparison_source ,
    )

    ### Save flux and iteration histories ###
    args.output.mkdir(parents = True , exist_ok = True)
    np.savez(
        args.output / 'flux.npz' , baseline = baseline , comparison = changed ,
        baseline_changes = baseline_changes , comparison_changes = comparison_changes ,
        keff = args.keff , baseline_source = baseline_source , comparison_source = comparison_source ,
        directions = directions , weights = weights , sigma_t = sigma_t , sigma_s = sigma_s ,
        nu_sigma_f = nu_sigma_f , panhandle_inflow = args.panhandle_inflow ,
        flux_gamma = FLUX_GAMMA ,
    )

    _save_flux_plots(args.output, polygons, material_ids, neighbors,
                     (baseline, changed), (strong / weak, comparison / weak))

    print(f'Baseline converged in {len(baseline_changes)} sweeps. Peak flux {np.max(baseline):.6g}.')
    print(f'Comparison converged in {len(comparison_changes)} sweeps. Peak flux {np.max(changed):.6g}.')
    print(f'Results written to {args.output}')


if __name__ == '__main__':
    main()

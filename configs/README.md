# Case inputs

The Texas case file contains macroscopic cross sections and fission
production coefficients in **cm⁻¹**, all evaluated at an incident neutron
energy of 2 MeV. Use the same
directions and weights for the eigenvalue and fixed-source calculations.
[texas.json](texas.json)

## Material data and units

| Material ID | Reference material | Density (g/cm³) | Composition used |
| --- | --- | ---: | --- |
| 0 | Liquid water | 0.997 | H₂O stoichiometry with natural hydrogen and oxygen isotopes |
| 1 | Graphite | 1.70 | Natural carbon using the reference graphite density and omitting trace impurities |
| 2 | Elemental boron | 2.37 | 19.9 atom% B-10 and 80.1 atom% B-11 |
| 3 | Low-enriched uranium metal | 18.944 | 5 wt% U-235 and 95 wt% U-238, using the reference LEU density |
| 4 | Reference plutonium metal | 19.84 | PNNL material 268 isotope weight fractions |
| 5 | Void | 0 | Zero cross sections and fission production |

Densities follow PNNL materials 392, 69, 41, 384, and 268, respectively.
Natural isotope fractions and isotope masses are from NIST. The LEU
isotope fractions are the project's two-isotope approximation at 5 wt%
U-235. [PNNL material compendium, Rev. 2](https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-15870Rev2.pdf),
[NIST isotope masses and abundances](https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl)

Microscopic cross sections come from the 300 K pointwise ENDF/B-VIII.1
neutron files processed with NJOY2016.79. At 2,000,000 eV, use MF 3 MT 1 for
total, MT 2 plus MT 4 for elastic and inelastic scattering, and MT 18 for
fission. Fission neutron yield is total $\nu$ from MF 1 MT 452 in the
corresponding evaluation. The single-group model keeps scattered neutrons
in the modeled group. [ENDF/B-VIII.1 neutron release](https://doi.org/10.11578/endf/2571019),
[IAEA ENDF and PENDF files at the revision used](https://github.com/IAEA-NRDCNetwork/ENDF-PENDF-File/tree/56221e08af305b605334560df7b27c0d5d87caee/ENDF-B-VIII.1/n)

For isotope $i$ with mass fraction $w_i$ and molar mass $M_i$ in g/mol,
$N_i=\rho w_iN_A/M_i$ is its number density in atoms/cm³. The conversion
from microscopic barns to macroscopic cm⁻¹ is

$$
\Sigma_x=10^{-24}\sum_i N_i\sigma_{x,i},
\qquad
\nu\Sigma_f=10^{-24}\sum_i N_i\nu_i\sigma_{f,i}.
$$

The geometry exporter maps 100,000 geographic meters to one model
centimeter. Use the cross sections directly with those scaled lengths.

## Fixed-source run

Source strengths are hypothetical, angle-integrated values in model units.
Source ID 0 is fixed at zero. The comparison keeps `weak_source` fixed
and substitutes `comparison_strong_source` for `strong_source`. The
checked-in starting values are 1, 2, and 10 for the weak, strong, and
comparison strong sources, respectively. For the final report runs,
use 1, 15, and 30 with the matching mesh, quadrature, and panhandle inflow.

The default inputs are `data/processed/calculation_params_ref0.npz` and
`data/processed/mesh_params_ref0.npz`, generated together from the same
mesh. The runner checks that their quads, material IDs, and source IDs
match in cell order. Use `--geometry` and `--mesh` to supply exports for
a different mesh level. Use `--panhandle-inflow VALUE` to prescribe
angular flux per inward ordinate on tagged panhandle faces. The other
exterior faces use vacuum.

From the repository root, replace `CONVERGED_KEFF` with the converged
source-free eigenvalue from the same mesh, materials, and quadrature. The
runner requires a supplied value in the range $0<k_{\mathrm{eff}}<1$.

```powershell
python -m scripts.run_texas_fixed_source configs/texas.json --keff CONVERGED_KEFF
```

The command writes `flux.npz`, `texas_scalar_flux.png`, and
`texas_flux_comparison.png` to `results/texas_fixed_source/` by default.
The NPZ contains both scalar-flux fields and their iteration histories.
The maps use Viridis with a fixed square-root color scale. The comparison
panels share one flux range. Run the synthetic boundary and solver handoff
checks with `python -m verification.sweep_handoff`.

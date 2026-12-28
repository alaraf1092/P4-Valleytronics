# J024A — Self-consistent SOC validation of MnSe2

## Objective

Evaluate the fixed-density magnetic anisotropy approximation
against fully self-consistent SOC calculations at matched
numerical settings.

## Computational settings

| Parameter | Value |
|---|---|
| Structure | 1T-MnSe2 monolayer |
| Mn atoms per cell | 1 |
| Lattice parameter | 3.63 angstrom |
| VASP | 6.3.2 noncollinear |
| ENCUT | 500 eV |
| Mn Ueff | 3.99 eV |
| Gamma-centered mesh | 48x48x1 |
| NKPTS | 2304 |
| SIGMA | 0.02 eV |
| ISMEAR | 0 |
| ICHARG | 1 |
| ISTART | 0 |
| EDIFF | 1E-8 eV |
| NBANDS | 48 |
| LMAXMIX | 4 |
| ISYM | -1 |
| Magnetic constraints | None |

## Execution

| Case | Slurm task | Runtime | Electronic iterations |
|---|---|---|---|
| X48 | 23028420_0 | 03:41:50 | 60 |
| Z48 | 23028420_1 | 04:55:03 | 80 |

Both calculations converged electronically and terminated
normally with exit code 0:0.

## Results

MAE = (Ex - Ez) / N_Mn.

| Estimator | Fixed density | Self-consistent | Absolute difference |
|---|---:|---:|---:|
| F | -0.45147 | -0.45202 | 0.00055 |
| E0 | -0.46376 | -0.46237 | 0.00139 |

All values are in meV/Mn.

## Magnetic orientation

The final Cartesian moments are approximately
(3.0213, 0, 0) muB and (0, 0, 3.0351) muB
for the X and Z calculations, respectively.

The reported spinor components and the OUTCAR transformation
matrices support retention of the intended orientations.

## On-site SOC energies

The summed on-site SOC energy difference is -0.1377 meV.
The combined Se contribution to this particular quantity
is approximately 80.3 percent.

The on-site SOC energy difference is distinct from the total
energy anisotropy. Further analysis is required before assigning
a microscopic origin to the MAE.

## Scientific conclusion

The tested in-plane X orientation is energetically favored
over the Z orientation.

At the matched 48x48x1 mesh, the fixed-density approximation
agrees with self-consistent SOC within 0.002 meV/Mn
for both energy estimators.

Scientific Gate C is accepted for the tested X/Z screening
benchmark under the specified computational conditions.

## Limitations

The complete angular anisotropy landscape, independent
54x54x1 SCF confirmation, exchange stability, finite-temperature
magnetism and spontaneous valley polarization remain outside
the scope of this validation.

## Reproduction

Run the supplied Python script with the calculation root
and output directory as positional arguments.

    python scripts/analyze_scf_mae.py CALCULATION_ROOT OUTPUT_DIRECTORY

Raw calculations and charge densities are retained separately
on Anvil project storage. Licensed PAW datasets are excluded
from this repository.

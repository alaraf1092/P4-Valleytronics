# J021 — Dense k-mesh magnetic anisotropy of 1T-MnSe2

## Objective

Assess the k-point sensitivity of the fixed-density SOC
magnetic anisotropy energy of monolayer 1T-MnSe2.

## Computational configuration

| Parameter | Value |
|---|---|
| VASP | 6.3.2, noncollinear |
| Structure | 1T-MnSe2 |
| Mn atoms per cell | 1 |
| Lattice parameter | 3.63 Å |
| Cell height | 25 Å |
| ENCUT | 500 eV |
| Mn Ueff | 3.99 eV |
| ICHARG | 11 |
| ISMEAR | 0 |
| SIGMA | 0.02 eV |
| EDIFF | 1E-8 eV |
| NBANDS | 48 |
| ISYM | -1 |
| LMAXMIX | 4 |
| Mesh | Gamma-centered |

## Execution history

| Case | Slurm job | Status |
|---|---|---|
| X42 | 22991855 | Completed |
| Z42 | 23008975_0 | Completed |
| X48 | 23008975_1 | Completed |
| Z48 | 23008975_2 | Completed |

The original array 22977137 failed during MPI execution.
Recovery used OpenMPI OB1 with self, vader and TCP transports,
with the Vader single-copy mechanism disabled.

All four recovery calculations reached electronic convergence
and normal termination.

## Results

MAE = (Ex - Ez) / N_Mn.

| Mesh | MAE(F), meV/Mn | MAE(E0), meV/Mn |
|---|---:|---:|
| 42x42x1 | -0.43369 | -0.43317 |
| 48x48x1 | -0.45147 | -0.46376 |

The absolute 42-to-48 mesh changes are 0.01778 meV/Mn
for F and 0.03059 meV/Mn for E0.

## Interpretation

Both dense meshes favor the tested in-plane X orientation
over the out-of-plane Z orientation.

The calculations use a fixed charge density. Quantitative
convergence, smearing sensitivity and self-consistent SOC
validation remain under investigation.

## Reproduction

Run the extraction script with the R1 calculation directory,
R2 calculation directory and an existing output directory.

    python scripts/extract_mae.py R1_DIRECTORY R2_DIRECTORY results

The inputs directory contains INCAR, POSCAR, KPOINTS and
source checksums for each calculation.

Licensed PAW datasets and large calculation outputs remain
outside this repository.

## Research status

- J021 execution complete.
- Dense-mesh sign consistency established for X versus Z.
- Scientific Gate C remains open.
- No final spontaneous valley polarization claim is made.

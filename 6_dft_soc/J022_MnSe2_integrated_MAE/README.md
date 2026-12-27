# J022 — Integrated MnSe2 MAE convergence analysis

## Objective

Assess numerical convergence of fixed-density SOC magnetic
anisotropy in monolayer 1T-MnSe2.

## Controlled dataset

The controlled series uses identical POSCAR, POTCAR and
CHGCAR files, with a common magnetic input convention.

| Mesh | Sigma (eV) | MAE(F) | MAE(E0) |
|---|---:|---:|---:|
| 30 | 0.02 | -0.27065 | -0.27851 |
| 36 | 0.02 | -0.61152 | -0.67442 |
| 42 | 0.02 | -0.43369 | -0.43317 |
| 48 | 0.02 | -0.45147 | -0.46376 |
| 54 | 0.02 | -0.46445 | -0.48300 |

All MAE values are in meV/Mn.

The sign convention is Ex minus Ez per Mn atom.

## Historical observations

J016 showed a sign reversal between the 18 and 24 meshes.
Its charge density differs from the controlled series.

J017 used an earlier MAGMOM convention. The inspected final
magnetic orientations were consistent with the intended axes.

These historical cases are excluded from the controlled
numerical convergence table.

## Interpretation

The tested dense meshes consistently favor X over Z.
The convergence sequence is nonmonotonic.

J023 provides an additional dense mesh and reduced-smearing
comparison.

## Reproduction

Run scripts/analyze_mae.py with the calculation parent
directory, J022 output directory and J023 output directory.

The script checks input hashes, selected INCAR settings,
electronic convergence, termination and energy differences.

## Limitations

The calculations use ICHARG=11.
Fully self-consistent SOC validation remains outstanding.
No finite-temperature magnetic stability or spontaneous
valley polarization is inferred from these calculations.

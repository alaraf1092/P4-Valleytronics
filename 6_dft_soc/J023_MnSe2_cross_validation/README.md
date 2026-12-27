# J023 — Dense-mesh and smearing cross-validation

## Execution

Slurm array 23020615 completed all four calculations.

| Task | Case | Runtime |
|---|---|---|
| 0 | X48, sigma 0.01 | 00:36:50 |
| 1 | Z48, sigma 0.01 | 00:36:39 |
| 2 | X54, sigma 0.02 | 00:49:41 |
| 3 | Z54, sigma 0.02 | 00:47:22 |

## Results

| Mesh | Sigma (eV) | MAE(F) | MAE(E0) |
|---|---:|---:|---:|
| 48 | 0.01 | -0.46506 | -0.47291 |
| 48 | 0.02 | -0.45147 | -0.46376 |
| 54 | 0.02 | -0.46445 | -0.48300 |

The 48 mesh at sigma 0.02 eV is the J021 reference.

All MAE values are in meV/Mn.

## Numerical validation

| Test | Observed | Threshold | Status |
|---|---:|---:|---|
| Mesh F | 0.01298 | 0.030 | PASS |
| Mesh E0 | 0.01924 | 0.050 | PASS |
| Smearing F | 0.01359 | 0.050 | PASS |
| Smearing E0 | 0.00915 | 0.050 | PASS |

These thresholds are project-specific numerical criteria.

## Conclusion

The fixed-density MAE meets the specified numerical
acceptance criteria. The tested in-plane X orientation
is energetically favored over the Z orientation.

Further validation requires self-consistent SOC calculations
and confirmation of the final magnetic directions.

## Provenance

Parent stage J021, commit a579c90.

The J022 analysis script reproduces the numerical tables.
Original scientific input checksums are preserved.
Licensed PAW datasets and large raw outputs are excluded.

Scientific Gate C remains open.

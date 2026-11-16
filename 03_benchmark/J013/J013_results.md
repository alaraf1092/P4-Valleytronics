# J013 — Magnetization-Reversal Control

## Objective

Test whether reversing the Mn magnetization reverses
the signed valley splitting in WTe2/MnSe2.

## Calculation

Reference: J008, SeH_MnTe
Geometry: Identical to J008
Interlayer separation: approximately 2.975 Angstrom
SOC: Self-consistent
K-mesh: Gamma 18x18x1
U(W): 2.87 eV
U(Mn): 3.99 eV

Only input difference:
Mn initial MAGMOM changed from +5 to -5.

Slurm job: 22191055
Status: COMPLETED (0:0)
Electronic convergence: EDIFF reached

## Results

| Quantity | J008 (+Mz) | J013 (-Mz) |
|---|---:|---:|
| Delta VB (meV) | -149.46 | +149.46 |
| Delta CB (meV) | +52.36 | -52.36 |
| Delta KK' (meV) | -201.82 | +201.82 |
| Mn moment (mu_B) | +3.980 | -3.980 |
| W moment (mu_B) | -0.049 | +0.049 |

## Symmetry verification

All tested splitting and magnetic-moment reversal
residuals are zero at reported CSV precision.

The selected K and K' valence-like and conduction-like
energies exchange under magnetization reversal.

Total-energy difference (J013 minus J008):
0.00009 meV per simulation cell.

These results support time-reversal consistency of
the numerical calculations and valley-band tracking.

## Scientific limitations

- The selected valence-like branches are above EF.
- The parser's Mn-direction warning is expected for J013.
- Zero residuals are limited by reported numerical precision.
- This test does not establish the microscopic origin
  of the valley splitting.
- The paper's K/K' convention is not yet independently verified.
- The published splitting magnitudes remain unreproduced.

## Data provenance

Original J013 Slurm job: 22191055

Anvil archive:
J013/archive/J013_completed_22191055.tar.gz

SHA-256 verification: passed.

Lightweight results:
j004_summary.csv

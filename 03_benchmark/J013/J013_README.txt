P4-Valleytronics J013 — Magnetization Reversal Control
=======================================================

Slurm job: 22191055
State: COMPLETED (0:0)
Runtime: 03:25:07
Electronic convergence: EDIFF reached

Reference: J008, SeH_MnTe, d = 2.975 Angstrom
Method: Self-consistent SOC
K-mesh: Gamma 18x18x1
U(W): 2.87 eV
U(Mn): 3.99 eV

Only input difference from J008:
Initial Mn MAGMOM z = +5 -> -5

J013 results:
Mn moment: -3.980 mu_B
W projected moment: +0.049 mu_B
Delta VB: +149.46 meV
Delta CB: -52.36 meV
Delta KK': +201.82 meV

J008/J013 time-reversal residuals:
Delta VB sum: 0.000000 meV
Delta CB sum: 0.000000 meV
Delta KK' sum: 0.000000 meV
Mn moment sum: 0.000000 mu_B
W moment sum: 0.000000 mu_B
Selected opposite-valley energy differences:
0.0000 meV at reported precision.

Total-energy difference J013 minus J008:
0.00009 meV.

The parser warning concerning the Mn direction
is expected for this intentional -z control.

Limitations:
Zero residuals are at reported CSV precision.
This validates the time-reversal consistency of
the numerical workflow, not the published
valley convention or the microscopic mechanism.

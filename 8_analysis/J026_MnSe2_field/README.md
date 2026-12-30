# P4 | Field reversal in 1T-MnSe₂
30 December 2026 · J026A through J026C-III · Preliminary computational results

With initial magnetization along Z, reversing the perpendicular field exchanges the lower-energy valley for bands 26 and 27. Their responses have opposite signs. The final moment remained along +Z without a magnetic constraint. The data support a correlation with valley-dependent Se-pz weight. Further tests are needed to establish its microscopic origin.

## Reproducible comparison

VASP 6.3.2 noncollinear self-consistent SOC, fixed ions, Mn Ueff 3.99 eV, ENCUT 500 eV, Gamma 48×48×1, 48 bands, Gaussian width 0.02 eV, EDIFF 1e−8 eV. Identical J024A-Z starting density and structure for all three runs. LDIPOL enabled, IDIPOL 3, DIPOL (0.5,0.5,0.5), LVHAR enabled. Cell height 25 Å. Signs follow VASP EFIELD input in eV/Å.

| Case | Job | Field | F (eV) | E0 (eV) | Mz (μB) | Printed z dipole (eÅ) |
|---|---|---:|---:|---:|---:|---:|
| ZM05 | 23070327_1 | −0.05 | −15.54092429 | −15.54076257 | 3.0351 | −0.016377 |
| Z00 | 23050898 | 0 | −15.54049828 | −15.54033657 | 3.0351 | 0.000000 |
| ZP05 | 23070327_0 | +0.05 | −15.54092441 | −15.54076270 | 3.0351 | +0.016393 |

The supplied logs report convergence, normal termination and checksum verification. F(+) − F(−) = −0.00012 meV per cell. K and K′ are mesh indices 785 and 1569 at ±(1/3,1/3,0). Δ = 1000 [E(K) − E(K′)] in meV for energies in eV. Odd = [Δ(+) − Δ(−)]/2. Even residual = [Δ(+) + Δ(−)]/2 − Δ(0).

| Band | Δ(−) | Δ(0) | Δ(+) | Odd | Even residual |
|---|---:|---:|---:|---:|---:|
| 24 | −5.162 | 0 | +5.162 | +5.162 | 0 |
| 25 | +5.228 | 0 | −5.228 | −5.228 | 0 |
| 26 | +3.384 | 0 | −3.384 | −3.384 | 0 |
| 27 | −3.028 | 0 | +3.027 | +3.0275 | −0.0005 |
| 28 | −0.013 | 0 | +0.014 | +0.0135 | +0.0005 |
| 29 | −1.451 | 0 | +1.451 | +1.451 | 0 |

All 18 differences were recomputed from the printed energy pairs. Zeros reflect print precision. Half-step residuals reflect arithmetic on rounded energies. Numerical convergence of the finite-field splitting remains to be tested.

## State character and scope

At +0.05, band 26 lies 202.526 meV above EF at K and 205.910 at K′. At −0.05 these values are 205.919 and 202.535 meV. For band 27 the pairs are 267.139 / 264.112 and 264.121 / 267.149 meV. Both bands have zero printed occupation at both valleys. The 61.407 meV zero-field separation is between the two bands within each valley.

For band 26 the Se-pz projection lies on upper Se at K and lower Se at K′, with weights 0.289–0.290. Band 27 reverses this pattern with 0.283–0.284. Opposite-side weights print as 0.000. The normalized contrast applies only to projected Se-pz weight. Summing the two bands gives a small absolute contrast of 0.0087–0.0122. Charge transport, net valley population, full wavefunction localization and linearity remain unestablished. X is lower than Z by 0.45202 meV/Mn in the J024A free-energy comparison.

## J026C-II | Vacuum windows and periodic boundary reviewed

All three grids were 56 × 56 × 384 with integrated charge 25.0000001 electrons. The first scalar blocks of LOCPOT and CHGCAR were sampled as planar means. Below, slopes are in eV/Å after subtracting Z00. ΔV is the upper minus lower window mean within each run. Q is signed electron count in the window.

| Case | Slope 3–7 Å | Slope 18–22 Å | ΔV (meV) | Q lower (e) | Q upper (e) |
|---|---:|---:|---:|---:|---:|
| Z00 | 0 | 0 | +0.000037 | 6.3221e−5 | 6.3221e−5 |
| ZP05 | −0.05000202 | −0.05000280 | −488.702841 | 5.8947e−5 | 6.7869e−5 |
| ZM05 | +0.05002431 | +0.05002151 | +488.900953 | 6.6375e−5 | 5.9785e−5 |

Raw Z00 slopes were −0.00003875 and +0.00003876 eV/Å. The odd slopes were −0.05001316 and −0.05001216 eV/Å. Their magnitudes agree with 0.05 within 0.027%. Even residual slopes were +0.00001114 and +0.00000935 eV/Å. Maximum individual fit RMS was 0.05479 meV. The field-odd window difference is −488.801897 meV. This measures the selected vacuum windows, not a Se-site energy or valley splitting.

After constant alignment the vacuum mirror RMS was 0.101884 meV. Maximum mirrored density mismatch was 6.4052e−8 e/Å³. Peak absolute window density reached 1.506e−5 e/Å³ versus 1.415e−5 at zero field. These values support field reversal with similar density tails in the sampled regions. All four archive checksums matched. The 384-point profile reproduces the reported window fits. With the same constant alignment, full-cell mirror RMS is 0.086890 meV and peak absolute residual is 0.132605 meV.

### Cell boundary

The largest adjacent induced-potential changes are 0.187772 eV across the periodic join for ZP05 and 0.187822 eV from 0 to 0.0651 Å for ZM05. Both occur outside the two fits. Within 3 Å of the join, peak absolute planar densities for Z00, ZP05 and ZM05 are 4.62e−9, 1.83e−8 and 5.09e−8 e/Å³. Integrals of the absolute planar means over both edge regions are 1.85e−7, 7.33e−7 and 1.31e−6 electrons, respectively. These are diagnostics of small tails, not counts of escaped electrons. There is no large accumulation evident near the join. A second cell height would test vacuum convergence.

Using the quoted POSCAR volume gives 24.999999 electrons for each profile versus 25.0000001 in the Anvil grid report. The roughly 1.1e−6 electron discrepancy is consistent with different precision in the volume inputs. Raw grid headers were unavailable for a direct check.

## J026C-III | Orbital and profile checks completed

Both supplied inner archive hashes matched the Anvil receipts. All 14 orbital and 27 VASPKIT package manifest entries passed. All 288 PROCAR energies matched the accompanying CSV, which derives from the same source. Original CHGCAR and LOCPOT files stayed on Anvil.

### Higher precision from PROCAR

| Band | Δ(−) meV | Δ(0) meV | Δ(+) meV | Odd meV | Even residual meV |
|---|---:|---:|---:|---:|---:|
| 26 | +3.38424 | +0.00001 | −3.38356 | −3.38390 | +0.00033 |
| 27 | −3.02790 | −0.00001 | +3.02678 | +3.02734 | −0.00055 |

Small differences from the earlier EIGENVAL table reflect the displayed precision. Extra digits do not establish physical accuracy. At positive input field K is lower for B26 and K′ is lower for B27. Both reverse at negative field. These results describe energies of unoccupied states.

### State tracking

For each target band, compare its zero-field vector of 3 sites × 9 orbital weights to all 48 candidates at the same valley at each finite field. In all eight comparisons the same index ranked first, with cosine similarity ≥0.999991 and best alternative ≤0.968288. Under simultaneous field and valley reversal the vectors match to printed precision after exchanging Se sites. The projected z components remained +0.652 and +0.646 for B26 and B27. The transverse totals round to zero. At zero field at K, Mn dxz + dyz contributions were 0.154 and 0.150. Projections support consistent orbital assignments at the sampled endpoints. They cannot recover wavefunction phases or exclude crossings between samples.

### VASPKIT 1.5.1 versus Python

Each of six profiles had 384 matching plane positions within 0.000051 Å. Task 426 potential errors were below 0.005 meV without offset correction. Task 316 reports e/Å. Dividing by 11.411463518 Å² converts to e/Å³. Maximum absolute discrepancy was 4.54 × 10⁻⁷ e/Å³. The largest discrepancy in native units was 5.18 × 10⁻⁶ e/Å, slightly above half the final printed increment. The data agree closely at profile scale. The printed charge resolution cannot verify the much smaller edge densities in J026C-II. This comparison tests extraction from common source files. It does not test DFT convergence.

Proposed controls include other field magnitudes, denser meshes, X initialization and magnetization reversal.

Source log SHA-256 (J026C-I) — be8c0ce4d55301bf5683f0fcc43e03ce07aa307eec1f8460d888b65cd2390e0f. Last reported Git checkpoint d281747 covers J025.

## Reproduction

Verify the distributed files with `sha256sum -c SHA256SUMS` before running. In a disposable copy with Python 3, NumPy and Matplotlib run `python profiles.py` then `python orbitals.py` without optimization. Both scripts verify the data manifest. They regenerate F01–F13 in PDF, PNG and SVG and the numerical results. PDF timestamps and font versions can affect hashes.

The starting point is the extracted data. profiles.csv contains planar averages, valleys.csv the rounded EIGENVAL pairs, valley_band_energies.csv and projections.csv the PROCAR extracts. Site order is Mn, upper Se, lower Se. Z00, ZP05 and ZM05 contain VASPKIT 1.5.1 outputs from tasks 426 and 316. See Wang et al., Computer Physics Communications 267, 108033 (2021), doi 10.1016/j.cpc.2021.108033.

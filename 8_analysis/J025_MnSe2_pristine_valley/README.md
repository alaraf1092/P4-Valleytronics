# J025 — Pristine 1T-MnSe2 valley analysis

## Objective

Establish the inversion-related spectral baseline and
characterize magnetization-dependent electronic states
at K and Kprime using self-consistent SOC calculations.

## Source

J024A, GitHub checkpoint 05f4ddd.

The source calculations used a Gamma-centered 48x48x1
mesh with 2304 k-points, 48 bands, Gaussian smearing
of 0.02 eV and Mn Ueff of 3.99 eV.

## Inversion comparison

| Quantity | X | Z |
|---|---:|---:|
| Unique inversion pairs | 1154 | 1154 |
| Self-inverse points | 4 | 4 |
| Maximum near-EF mismatch (meV) | 0.002 | 0.001 |
| Maximum all-band mismatch (meV) | 1.260 | 1.551 |

The near-Fermi window extends one eV on either side
of the reported Fermi energy.

The larger mismatches occur in high-index bands.

## Magnetization-dependent band separation

| Orientation | K (meV) | Kprime (meV) |
|---|---:|---:|
| X | 0.43894 | 0.43896 |
| Z | 61.40691 | 61.40695 |

The orientation-dependent separation change is approximately
60.968 meV at K.

This quantity describes bands 26 and 27 at the same valley.
The corresponding K and Kprime energies remain equivalent
within the reported numerical precision.

## Band extrema

Bands 24, 25 and 26 cross the Fermi level.

Band 26 exhibits sampled local maxima at K and Kprime.
Band 27 exhibits sampled local minima at these points
and reaches its sampled global minimum there.

The system is metallic under these computational conditions.

## Sublayer polarization

The projected Se-pz polarization is defined as the difference
between upper and lower Se-pz weights divided by their sum.

| Orientation | Band | K | Kprime |
|---|---:|---:|---:|
| X | 26 | 0 | 0 |
| X | 27 | 0 | 0 |
| Z | 26 | +1 | -1 |
| Z | 27 | -1 | +1 |

The displayed values reflect the precision of PROCAR.

For Z magnetization, the combined bands 26 and 27 have
a much smaller projected polarization of approximately
+0.012216 at K and -0.012216 at Kprime.

The strong orbital redistribution is therefore complementary
and primarily band-resolved.

## Spin character

The reported normalized projected spin vectors of bands
26 and 27 are nearly parallel for each magnetic orientation.

## Interpretation and limitations

These calculations support magnetization-dependent,
valley-contrasting Se-pz projection patterns.

The analysis uses energy-ordered bands. Nearly degenerate
states may mix. Projection weights depend on the chosen
basis and do not represent full real-space charge localization.

No spontaneous valley energy splitting, field-induced
valley polarization, finite-temperature stability or
research novelty is claimed.

## Reproduction

Run the following scripts with the archived J024A
calculation root and an output directory.

    python scripts/analyze_j025.py CALCULATION_ROOT OUTPUT_DIRECTORY
    python scripts/analyze_sublayers.py CALCULATION_ROOT OUTPUT_DIRECTORY

The original full inversion CSV files are retained on
Anvil project storage. Their original checksums are
included in the provenance directory.

## Next investigation

Test the response to matched positive, negative and zero
perpendicular electric fields following electrostatic and
magnetic validation.

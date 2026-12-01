# Numerical results and performance

[Return to README](../README.md)

The following are historical measured results from saved calculation records. No new calculation was performed to prepare this document. These comparisons are not independent validation of every configuration, a convergence study, or evidence that OpenMX2RESPACK outperforms another converter.

## Conversion

| Material | Source revision | MPI × OMP | LAPACK (s) | ELPA2 (s) |
| --- | --- | ---: | ---: | ---: |
| SrVO₃ | 5ccc93c | 8 × 4 | 34 | 23 |
| GaAs | b70ff64 | 32 × 4 | 9 | 8 |
| La₂CuO₄ | 99c586d | 32 × 4 | — | 21 |

Measured on ISSP System B (ohtaka), AMD EPYC 7702 CPU nodes. Times exclude OpenMX SCF/CWF and RESPACK calculations. Different material sizes and source revisions preclude a direct scaling comparison. The latest GaAs run uses time-reversal-only symmetry, 63 native k points, 125 full k points, 52 KS bands, eight CWFs and 80 Ry PW cutoff. The earlier SrVO₃ workflow requires a specialized producer.

## OpenSSL-independent GaAs conversion

Latest computational revision b70ff64, identical saved input, comparison against the earlier ELPA2 ordinary result:

| Quantity | LAPACK | ELPA2 |
| --- | ---: | ---: |
| Max KS eigenvalue difference (Ha, 3276 values) | 1.60708e-8 | 1.60709e-8 |
| Max Wannier-center difference (Bohr) | 8.88e-16 | 0 |
| Max UMAT orthogonality residual | 1.20e-14 | 1.18e-14 |
| Max CWF PW coefficient difference (three full k points) | 1.21e-10 | 1.21e-10 |
| Gamma near-degenerate KS subspace projection residual | 4.71e-8 | 4.71e-8 |

The new backends differ in KS energies by at most 2.06e-12 Ha. Near-degenerate KS eigenvectors may rotate within their subspace, so direct raw coefficient differences are not a gauge-invariant metric. The Gamma diagnostic groups adjacent energies with gaps no larger than 1e-6 Ha; this is a diagnostic grouping, not an acceptance threshold. The CWF coefficient comparison is sampled, not exhaustive.

## End-to-end static screening

| Material | q points | Dielectric matrices | Max screened W/J difference (eV) |
| --- | ---: | ---: | ---: |
| SrVO₃ | 84 | 86 | 2.29186e-6 |
| GaAs | 63 | 65 | 2.75442e-3 |
| La₂CuO₄ | 63 | 65 | 4.40114e-9 |

The SrVO₃ and La₂CuO₄ comparisons use previous same-input references. Maximum dielectric differences were 3.23924e-5 (SrVO₃, reciprocal-vector permutations applied where required) and 7.29122e-9 (La₂CuO₄). The GaAs comparison uses an older spatial-symmetry diagnostic route and therefore includes differences in conversion paths, not symmetry alone. Its W relative Frobenius difference was 3.51571e-4. These are comparisons of existing outputs from different source revisions, not a new run of the latest source snapshot.

## Recorded interaction example

SrVO₃, three t2g CWFs, static onsite averages from the earlier ordinary calculation:

| Quantity | eV |
| --- | ---: |
| U (mean diagonal) | 3.462413 |
| U′ (mean off-diagonal direct) | 2.364227 |
| J (mean off-diagonal exchange) | 0.527840 |

These are basis- and calculation-condition-dependent values; not universal material constants. The special producer is not bundled.

## Provenance and limitations

Internal calculation records: SrVO₃ conversion 3231509, screening/W/J 3232113; GaAs original conversion 3231760, screening 3231944, W/J 3232020; La₂CuO₄ conversion 3231814, screening 3231824, W/J 3231898; OpenSSL-independent build 3232705, conversion 3232716. All source revisions refer to development history; the source distribution has not been rebuilt after licensing and documentation edits. The historical independent scientific acceptance remains incomplete. No new tests or physical calculations are implied.

## Covariant update (2026-12-02)

| Material | source | old/new k/q | old/new conversion (s) | old/new static cRPA (s) | W max difference (eV) | W relative Frobenius |
|---|---|---|---|---|---:|---:|
| SrVO3 | ddc1cf6 |84/84|23/30|3205/5845|1.43209e-4|6.98842e-5|
| GaAs | ddc1cf6 |63/10|13/4|161/31|1.08382e-3|2.10781e-4|
| La2CuO4 | 239f1aa |63/39|21/13|2764/562|4.93844e-3|4.21495e-3|

| Material | J max difference (eV) | V max difference (eV) | X max difference (eV) | W/J time old→new (s) |
|---|---:|---:|---:|---|
| SrVO3 |1.43209e-4|7.90e-9|7.90e-9|1106→1121 / 1605→1618|
| GaAs |1.08382e-3|2.59e-8|1.99e-8|67→53 / 75→75|
| La2CuO4 |4.93793e-3|1.00e-10|0|75→60 / 1303→1262|

All 63,292 complex entries compared at identical R/orbital indices, no post hoc symmetrization. Static cRPA MaxRSS (KiB per maximum MPI task): SrVO3 625824→578440, GaAs 297232→201104, La2CuO4 773036→484648. MPI counts also changed 128→256, 30→120, 28→112 (4 threads/rank). SrVO3 slowed down by 82.4%; causes were not isolated. GaAs and La2CuO4 speedups combine symmetry and resources, not equal-resource scaling. W/J used 1 MPI ×128 OMP; Slurm issued CPU-per-task warnings but all six steps completed. The new three-material job completed 9/9 steps in 2:04:33 on 16 nodes. The comparisons are against previous ordinary runs, not formal fixed-reference acceptance; SrVO3 W and off-diagonal J differences exceed the numerical levels of the historical fixed-reference criteria. No gate changed.

Onsite equivalence (maximum complex spread): SrVO3 U 22.64→1.226 µeV, U′ 10.82→0.756 µeV, off-diagonal J 3.550→0.0675 µeV; GaAs Ga-p U 238.1→19.70 µeV, As-p U 1491.1→6.431 µeV; La2CuO4 dxz/dyz U 0.03381→3.821 µeV. The latter is a small absolute worsening. The S8 source was built in Job3235273 and physically used for La2CuO4; GaAs/SrVO3 have not been rerun with S8. Dynamic covariant screening is not tested.

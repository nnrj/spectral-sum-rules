# Reference calculations

[Run the checks](../README.md) · [Exact results](exact.json) · [Numerical results](numerical.json) · [Data license](LICENSE.md)

Tables S1 and S2 below correspond to Sections S3 and S4 of the supplementary material (`SI.pdf`) for [version 1.0 of the preprint](https://zenodo.org/records/25375606).

The two JSON files contain computed values. The verifier creates all inputs before reading these files. The optional comparison checks every field, including row counts and identifiers.

## Exact arithmetic

[exact.json](exact.json) contains 594 rows. The fluxes are 1 through 15, 20, 25 and 32. For each flux, the levels are 0 through 30, 41 and 50. Each `weights` list is ordered by increasing k from 0 to N−1. Fractions are stored as reduced strings. The inverse average excludes the zero scalar level.

The file also contains the single-pole deficit, the 36 node increments for fluxes 1 through 8, and the exceptional nonzero defects of the four-node example. The sign convention for each positive-level defect is charged weight minus scalar average, equal to −ρₙ/N in the article.

## Numerical results

[numerical.json](numerical.json) records the 20 × 41 grid, maximum scalar source degree 5 and seed 384. The random generator advances through all five fluxes in order. The extra profile draws preserve the source sequence in Section S3.

- `matrices` contains one record per flux and source. The first four result columns of S1 each use the larger Frobenius residual from `right` (the source) and `left` (its conjugate).
- `probes` contains six readings per flux. The stored quotient is the real part. The error uses the complex difference. The final column of S1 takes the largest error over r = 0,…,5.
- `jacobi` stores the maximum coefficient discrepancy over the tested degrees for each pair (N, n). S2 takes the largest of those errors over n = 0,…,30 for each flux.
- `light_block_change` and `different_source_residual` measure the deliberately mismatched sources at flux 3. The change is invisible in the light matrix while the heavy-state sums detect it.

Both tables multiply errors by 10¹⁵ and round to three decimal places. Regenerate them from the repository root with `python -B show_tables.py reference/numerical.json`.

### Table S1. Matrix residuals and signed reading errors (units of 1e-15)

| N | Complex | Real | Constant | Degree five | Signed readings |
|---:|---:|---:|---:|---:|---:|
| 1 | 0.111 | 0.083 | 0.000 | 0.042 | 2.387 |
| 2 | 0.751 | 0.417 | 2.734 | 0.203 | 1.332 |
| 3 | 0.387 | 0.611 | 8.291 | 0.197 | 1.388 |
| 4 | 1.864 | 1.408 | 5.209 | 0.699 | 1.887 |
| 5 | 2.560 | 2.400 | 9.051 | 0.701 | 1.332 |

### Table S2. Maximum Gauss-Jacobi coefficient errors (units of 1e-15)

| N | Error | N | Error | N | Error |
|---:|---:|---:|---:|---:|---:|
| 1 | 22.011 | 5 | 7.439 | 9 | 19.891 |
| 2 | 5.704 | 6 | 11.539 | 10 | 19.547 |
| 3 | 7.689 | 7 | 17.669 | 11 | 20.207 |
| 4 | 11.329 | 8 | 17.156 | 12 | 26.361 |

## Acceptance criteria

Rational results, integer fields, names, keys and list lengths must match exactly. For floating-point comparisons against the reference JSON, `math.isclose` uses absolute and relative tolerances of 5 × 10⁻¹¹. The last digits can differ across platforms and linear algebra libraries.

The calculation also performs checks independently of the reference files. The basis, Parseval, matrix identity, signed reading and quadrature errors must be below 5 × 10⁻¹¹. Each additional outer Gram matrix must have norm below 10⁻²¹. In the unequal-source control, the change in the light block must be below 5 × 10⁻¹¹ while the mismatched sum must have norm greater than one.

The tolerances apply to computations only. They do not enter the analytical results.

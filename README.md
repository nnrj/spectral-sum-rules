# Spectral sum rules on a magnetized sphere

[中文说明](README.zh-CN.md) · [Reference tables](reference/README.md) · [Software citation](CITATION.cff)

Reproduce the calculations in the preprint [*Exact spectral sum rules and propagator rigidity on a magnetized sphere*](https://zenodo.org/records/25375606) by [Dongxu Liu](https://orcid.org/0009-0009-5898-5029), Independent Researcher, Beijing, China.

The programs test how two sums over excited states are related to the light matrix when both couplings come from the same local source. They generate the inputs from the formulas and a fixed random seed. The numerical tests use wave functions on the sphere. No external dataset, network connection or AI service is needed to run the calculations once the dependencies are installed.

## Start with the exact checks

Open a terminal in the directory containing `verify.py`. The following command uses only the Python standard library.

```sh
python -B -S verify.py --exact-only --compare
```

A successful run reports 594 exact rows, the four-node and eight-flux examples, the single-pole deficit and a passing reference comparison. Every row is computed three ways using rational arithmetic.

## Run all checks

Use 64-bit CPython 3.13. The reference run used Python 3.13.0 on Windows x64 with NumPy 2.2.6 and SciPy 1.14.1. The examples create a local virtual environment.

**Windows PowerShell**

```powershell
py -3.13 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe -B verify.py --compare --output results
.\.venv\Scripts\python.exe -B show_tables.py results/numerical.json
```

**Linux and macOS**

```sh
python3.13 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -B verify.py --compare --output results
.venv/bin/python -B show_tables.py results/numerical.json
```

- `--compare` reads [the reference files](reference/README.md) after completing the calculations. Omit this flag to run entirely from the mathematical inputs.
- `--output results` saves fresh JSON. Choose a new directory for each saved run. Omit the option to repeat the checks without writing files.
- [show_tables.py](show_tables.py) prints Tables S1 and S2 in Markdown. To inspect the archived values directly, run `python -B show_tables.py reference/numerical.json`.
- A failed check exits with a nonzero status. The [reference notes](reference/README.md) explain the error tolerances and how to interpret the unequal-source control.

## What to look for

| Calculation | Reference result | Article or supplement |
|---|---|---|
| 594 flux and level pairs | Exact agreement of recurrence, factorial and moment formulas | Eqs. (7)–(10), (20), Section S1 |
| Finite-flux examples | Four perturbed nodes and a separate eight-flux construction with 36 nodes | Eqs. (15)–(17), Section S2 |
| Shifted pole | Exact deficit 5/336 | Eq. (18) |
| 20 sources and their conjugates | Maximum matrix residual 9.05 × 10⁻¹⁵ | Eq. (4), Table S1 |
| 30 signed readings | Maximum absolute error 2.39 × 10⁻¹⁵ | Eqs. (12)–(13), Table S1 |
| 372 Gauss–Jacobi rows | Maximum coefficient error 2.64 × 10⁻¹⁴ | Eq. (7), Table S2 |
| Deliberately mismatched sources | Light matrix change 3.18 × 10⁻¹⁵ and sum-rule residual 54.13 | Section S4 |

The last row tests the common-source assumption. The large residual is expected. The calculations check finite examples of the analytical results. The proofs in the paper establish the statements for arbitrary levels.

## Files and provenance

- [exact.py](exact.py) computes the connection weights and counterexamples with `fractions.Fraction`.
- [quadrature.py](quadrature.py) constructs the angular wave functions, integrates transition matrices and evaluates Jacobi coefficients.
- [verify.py](verify.py) runs the tests and compares or saves the results.
- [SHA256SUMS.txt](SHA256SUMS.txt) covers these three calculation scripts, [requirements.txt](requirements.txt) and both reference JSON files. All six match the original reproduction package. Where GNU coreutils is available, run `sha256sum --check SHA256SUMS.txt` to verify the stored files.

OpenAI Codex assisted with the implementation and documentation. Python computes all reported values. The checks use no experimental measurements.

## Citation and reuse

For the mathematical results, cite the preprint.

> Liu, D. (2026). *Exact spectral sum rules and propagator rigidity on a magnetized sphere* (Version 1.0) [Preprint]. Zenodo. [https://doi.org/10.5281/zenodo.25375606](https://doi.org/10.5281/zenodo.25375606)

For the computations, cite the [software](CITATION.cff) and include the version or Git commit you ran. The code archived with preprint version 1.0 matches software version 1.0.0 at commit [`3116e2f`](https://github.com/nnrj/spectral-sum-rules/commit/3116e2fa9be99ea16eb68e40fc8e783092b2457e).

The [MIT license](LICENSE) covers the programs and documentation. The two reference JSON files are distributed under [CC BY-NC 4.0](reference/LICENSE.md).

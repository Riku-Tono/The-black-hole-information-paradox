# Verification and reproduction

[English overview](README.md) · [日本語の検証手順](VERIFICATION_ja.md) · [Verification script](verify.py)

## Choose a check

Run from the directory containing this file. Use Python 3.13 with assertions enabled. The reference environment was Windows x64, CPython 3.13.17, NumPy 2.5.5 and SymPy 1.14.0. Install the numerical dependencies with `python -m pip install -r requirements.txt`.

| Command | What it checks |
|---|---|
| `python -B verify.py --manifest-only` | In the extracted release, compare each file with `SHA256SUMS`. Standard library only. |
| `python -B verify.py --bounds-only` | Check 15 finite calculations for the onset bounds and phase correlations. Standard library only. |
| `python -B verify.py` | Check the manifest if present, the six-qubit example, ranking counts, integer direction counts, full adaptive regression, restricted-model projections and directional diagnostics. NumPy only. |
| `python -B verify.py --recompute` | Run the previous checks and rebuild 27 CSV files, including circuit bootstrap intervals, from the supplied samples and code. Adds SymPy. |

The last two modes finish with `PASS  All requested numerical checks completed.` A missing file, failed assertion or inconsistent table returns a nonzero exit code. The recomputation starts in an empty temporary directory with no cached bootstrap draws or reference CSVs. It checks headers, row counts and values against the originals. Floating-point comparison allows relative error $10^{-9}$ or absolute error $10^{-12}$. Paths accept either slash convention. The scripts also contain stricter checks for individual identities.

The suite reuses stored optimized scores. It does not repeat the entire native search, test every exploratory script, or certify the mathematical proofs. The direct simulation and native checks below are separate.

## Uniform open chain

For the [new waiting-time results](open_chain/exponential/synthesis_en.md), run `python -B verify.py --bounds-only`. Expect `PASS  15 checks of onset bounds and phase correlations.` The scripts check rational inequalities, identities on finite groups and numerical examples. Run [check_dilation.py](open_chain/exponential/check_dilation.py) and [check_cap.py](open_chain/exponential/check_cap.py) individually to see the comparisons for the onset coefficient $0.14128$ and the phase-error bound $0.0458$. The [Japanese report](open_chain/exponential/onset_bias_ja.html) gives the assumptions and proofs.

Run `python -B verify.py --open-chain` for the standard checks, the four-site example, the interval certificates for two to four sites, the rational examples and phase checks, the six first onsets at lengths 5 through 10 and all 15 checks above. Combine it with `--recompute` to also regenerate the 27 tables. The [open-chain guide](open_chain/README.md) gives individual commands and expected results.

This option builds C++17 code in temporary directories. Use MSVC x64 on Windows and set `VCVARS64` to the path of `vcvars64.bat` if necessary. On other systems use a 64-bit GCC or Clang with signed 128-bit integers and arithmetic right shift for negative integers. Set `CXX` to the compiler name if it differs from `c++`.

The interval checks enclose each physical onset within $10^{-20}$. They test the finite computations in the notes. The asymptotic arguments await peer review, and an exponential lower bound on the first waiting time remains open.

## Expected results

### 1. Explicit circuits

```sh
python -B log/verification/hp_recovery.py --en
python -B log/verification/hp_nonmovable.py
```

- At equal angles $\pi/8$, output 1 improves from 0.75 to 1 and output 3 stays at 0.8535533906. The first script checks 101 equal angles, an independent 11 by 11 grid and 45 unordered commuting Pauli pairs. Six pairs give a strict reversal, 15 have a tie in at least one ranking, and 24 keep the ordering. [Six-qubit note](log/verification/HP_recovery_notes_en.html)
- The second script checks six-, eight- and ten-qubit examples. The adaptive winner changes at $11.25^\circ$ in both angle sweeps. The [sweep table](log/verification/hp_sweep.csv) contains 906 data rows. [Coupled rotations](log/verification/HP_nonmovable_en.html)
- [Scrambling comparison](log/verification/hp_scrambling.py) is a separate experiment with multiple late qubits. Its decoder and observable differ from the one-output ranking tests. To run it separately use `python -B log/verification/hp_scrambling.py scrambling.json`.

### 2. Ranking across Haar circuits

The [size scan](size_scan/output/HP_size_summary.csv) uses 138,000 independent draws. These include 121,000 full-receiver circuits and 17,000 additional three-qubit-receiver controls. Re-evaluations of the same unitary count once. The [extended analysis](size_scan/analysis/results/measurements.csv) adds 2,200 three-qubit controls at $N=9,10$. The receiver always takes one output, so a three-qubit receiver gets exactly two early qubits.

Run `python -B size_scan/analysis/count_dirs.py` to obtain 3,264 fixed and 57,767,424 adaptive maximum-norm directions. The associated limiting argument assumes a fixed three-qubit receiver and exact rankings. [Rank and fidelity gaps](size_scan/analysis/analysis_en.html) · [Integer counting](size_scan/analysis/directions_en.html)

### 3. Full optimization and a restricted counterexample

The full search fits $H=4(A_j-A_k)$ to $D=Q_j-Q_k$ without an intercept, averaging over all site pairs **within** each circuit. The restricted model uses a fixed pair of sites. Each size gets its own coefficient. Intervals resample whole circuits and refit the coefficient. The two columns below refer to different experiments.

| $N$ | Full search, circuits | Full $d^3\widehat V$ | Restricted, circuits | Restricted $d^3\widehat V$ |
|---:|---:|---:|---:|---:|
| 2 | 50,000 | 3.2869 | — | — |
| 3 | 50,000 | 6.6582 | 10,000 | 1.9671 |
| 4 | 20,000 | 9.0937 | 10,000 | 2.2290 |
| 5 | 1,250 | 9.5233 | 5,000 | 4.4195 |
| 6 | 4 (pilot) | 7.2642 | 512 | 5.6757 |

- **Full search.** The $N=5$ regression adds 250 independent circuits to the 1,000 used for the ranking table. In [residual.csv](residual_scan/results/pilot4/residual.csv), `R` denotes the fitted mean square and `d3R` the scaled value. The [natural-log slope](residual_scan/results/pilot4/slopes.csv) for $N=2$ through 5 is −1.72913, with 95% interval [−1.74268, −1.71576] from 10,000 resamples. The [first two trials](residual_scan/results/pilot2/residual_proof_en.html) are included in the [four-trial pilot](residual_scan/results/pilot4/residual_proof_en.html). Its range [6.798, 7.746] covers rounding only. Both pilots are excluded from the fit.
- **Restricted trees.** For the `paired` rows of [residual.csv](four_conditions/residual.csv), the [base-2 slope](four_conditions/slopes.csv) for $N=3$ through 6 is −2.44262, with 95% interval [−2.51127, −2.38215] from 5,000 resamples. The `both_F` control shares the circuits. The `peak_only` control uses separate samples. The [probe](four_conditions/probe.csv) estimates a directional derivative at one site. Its standard errors describe sampling variation. [Four-condition proof](four_conditions/proof_en.html)

The residual bounds and the derivative test concern different observables. These finite-size slopes alone cannot fix an asymptotic exponent. [Haar moments](haar_scaling/results/Haar_proof_en.html) · [Switching](residual_followup/analysis_en.html) · [Tree overlap](tree_correlation/tree_overlap_en.html)

## Regenerate circuits or documents

Work in a separate copy for scripts that overwrite tables, samples or plots. Verify the original archive first. QR rounding may differ across numerical libraries even when seeds match.

- For the original size scan, build `stabilizer.cpp` in `size_scan` with the [compiler options](haar_scaling/README_en.md) for the identical engine. From `size_scan`, use `python -B run.py --out regenerated` followed by `python -B summarize.py --data regenerated --out regenerated_tables`. The full samples use PCG64 seeds [27010581, N, m]. Preserve batch sizes.
- For the other searches, see the [Haar instructions](haar_scaling/README_en.md), [six-output implementation](N6exact/README.md) and [restricted model](four_conditions/README.md). Only the original six-output native search requires the special Windows x64, AVX-512 and BMI2 configuration with about 9 GB for its tables. In `four_conditions`, `python -B exact.py --sizes` runs the native cross-checks without producing new samples.
- For English plots install Pillow 12 or later and use Arial or DejaVu Sans in a standard system location. From the root run `python -B haar_scaling/figure.py --en`, `python -B residual_scan/plot_residual.py` and `python -B four_conditions/figure.py --lang en`. The original Japanese plots use Meiryo or Noto Sans CJK.
- Run `python -B release.py` to package the files in [release-files.txt](release-files.txt) and write the ZIP checksum. Add `--html` to rebuild the English reports with Pandoc first. These offline HTML files contain MathML and embedded figures. The two early English notes present the original plotted comparisons as numerical tables. Text and tables quoted in the manuscripts refer to the archived samples. If you change the experiment, consult the new CSVs.

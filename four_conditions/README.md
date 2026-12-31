# Four conditions and the residual of a measurement tree

[日本語](README_ja.md) · [Proof and numerical checks](proof_en.md) · [Offline HTML](proof_en.html)

Equation (2) in the note defines a restricted decoder on Haar circuits. It satisfies all four conditions, yet its mean squared residual scales as $\Theta(1/(d^2\log d))$. The proof of equation (1) is independent of the numerical samples. Whether the original fully adaptive decoder achieves $O(d^{-3})$ remains open.

## Check the supplied samples

Run the commands from `four_conditions/`. The reference environment uses Python 3.13, NumPy 2.5, and Pillow 12. Only NumPy is needed for the calculations below. Use a fresh copy if you want to preserve the original files when regenerating results.

```sh
python -B check.py
```

This reads the supplied NPZ and CSV files without compiling or overwriting them. It checks the projection onto $D$, leave-one-out errors, selected two-site $M$ and $Q$ values, the decomposition, and the directional test. A successful check prints `PASS`.

To recalculate the tables from the supplied circuit samples, resampling whole circuits 5,000 times and refitting each regression, run

```sh
python -B statistics_haar.py
python -B check.py
```

To regenerate the [English figure](scaling_en.png), run `python -B figure.py --lang en`. The script uses Pillow and looks for Arial, DejaVu Sans, Meiryo, or Noto Sans CJK in standard system locations. The default `python -B figure.py` produces the [Japanese figure](scaling.png) using Meiryo or Noto Sans CJK.

![Two restricted decoders on the same Haar circuits, with circuit-level 95% bootstrap intervals](scaling_en.png)

| Output | What it measures |
|---|---|
| [residual.csv](residual.csv) | Residual estimates and 95% intervals. `paired` is the counterexample, `both_F` measures in a basis on both branches, and `peak_only` uses only the Pauli maximum. `Vloo` is the mean squared leave-one-circuit-out prediction error. |
| [slopes.csv](slopes.csv) | Slopes with equal weight per size. `d2_log_reference_slope` is the slope for $1/(d^2\ln d)$ over the same range. |
| [decomposition.csv](decomposition.csv) | Basis, increment, and cross terms after regression, frequency of a change in the first axis, and the paired comparison against `both_F` on the same circuits. |
| [probe.csv](probe.csv) | Directional derivatives at site 1 for the three decoders in Section 7, with standard errors and finite-difference diagnostics. |

## Regenerate the circuits

The accelerated enumeration needs a C++17 compiler. On Windows the scripts use Visual Studio C++ tools and build temporary DLLs. If needed, point `VCVARS64` to `vcvars64.bat`. Elsewhere they call `c++`. No precompiled library is needed. To run just the explicit matrix checks for $N=3,4$ and independent implementation checks for $N=5,6$, use `python -B exact.py --sizes`.

The full commands below overwrite the saved samples and summary tables. Use the explicit counts for the peak control to reproduce this experiment.

```sh
python -B exact.py --sizes 3 4 5 6 --threads 3
python -B peak.py --counts 6000 3000 1500 600 240
python -B statistics_haar.py
python -B figure.py --lang en
```

- `exact_N*.npz` stores 10,000, 10,000, 5,000, and 512 circuits for $N=3,4,5,6$ in equation (2). The arrays `F` and `M` contain **unnormalized traces** with shape (circuits, 2 sites, 3 output axes). Only `Q`, of shape (circuits, 2 sites), includes direct correlations. Each file also stores `seed` and `batch`.
- `peak_N*.npz` stores `M`, `Q`, and `seed` for a separate control. It uses 6,000, 3,000, 1,500, 600, and 240 circuits generated one at a time for $N=6,7,8,9,10$. Keep these samples separate from equation (2), including at $N=6$.
- QR factorization can introduce small rounding differences across numerical libraries even with the same seeds.

## Compare with fully adaptive measurement trees

Keep `four_conditions/` and `haar_scaling/` next to each other. The test for equation (10) uses `engine.py` and `stabilizer.cpp` from the latter and builds the decoder in a temporary directory. It regenerates the first circuits for $N=3,4,5$ using the seeds and batch sizes in the corresponding `exact_N*.npz` files. On Windows with a compatible CPU, `probe.py` also accepts `--avx512`.

```sh
python -B probe.py
python -B check.py
```

In `probe_N*.npz`, `low` and `high` contain the left and right finite differences for each circuit. The column order is `paired`, `both_F`, `full`. The gap between differences checks the finite step numerically. The standard error measures sampling uncertainty. This is a directional test at site 1 only. It does not estimate the residual of the fully adaptive decoder.

## Rebuild the note and archive

With Pandoc installed, run `python -B build.py` to rebuild the HTML and reproduction archive. The HTML embeds the figure and uses MathML for equations. The tables in the manuscript quote the original experiment. If you change the samples, use the recalculated CSV files for the new values.

# Adaptive decoding with all early radiation

[English report](calculation_en.md) · [Offline HTML](results/Haar_proof_en.html) · [日本語](README.md)

For the fully optimized adaptive decoder, the data extend to $N=5$ plus a two-circuit pilot at $N=6$. The reported results at $N=8,10,12$ use prescribed initial measurements. The asymptotic scaling of the full search remains open. Download and open the HTML in a MathML-capable browser for embedded equations and graphics.

## Reproduce the report from saved samples

Run the following commands inside `haar_scaling` in a fresh copy of the project. The numerical analysis uses Python and NumPy only. The original run used Python 3.13 and NumPy 2.5.5. Keep the two pilot samples in `N6exact`, either next to `haar_scaling` or within it. The analysis scripts rewrite the result tables and reuse the bootstrap cache when sample counts match. Use an empty `cache` directory if replacing samples.

```sh
python -B analysis.py
python -B moments.py
python -B figure.py --en
python -B report_en.py
```

- `analysis.py` recomputes statistics, fits, confidence intervals and the projection decomposition.
- `moments.py` uses SymPy to check the rational expression for the Haar moment.
- `figure.py --en` draws the English plot with Pillow and a local font such as Arial or DejaVu Sans. Skip this step to reuse the supplied `results/Haar_scaling_en.png`.
- `report_en.py` uses Pandoc, `report_template_en.md`, `report.py`, the tables and the English plot to build `calculation_en.md` and `results/Haar_proof_en.html`. The prose describes the published sample sizes. After changing the experiment, consult the new CSVs and update the prose accordingly.

For the Japanese edition, run `python -B figure.py` and `python -B report.py`.

## Data and output files

| File | Contents |
|---|---|
| [SD.csv](results/SD.csv) | Root mean square of within-circuit standard deviations and 95% intervals. The full search uses `global`. Controls use `k1` to `k3`. `mean_sd` is the simple mean of standard deviations and `mean_score` is the mean fidelity over circuits and sites. The pilot uses rounded scores. |
| [slopes.csv](results/slopes.csv) | Equally weighted natural-log and base-2 fits. A `nan` for the fit including the pilot means no interval was estimated. |
| [pilot6.csv](results/pilot6.csv) and [pilot_interval.csv](results/pilot_interval.csv) | Rounded pilot scores at each site and the conservative 95% range. |
| [projection.csv](results/projection.csv) | Empirical and theoretical moments of the sum of squared correlations with the projection and residual scales. |
| [frame_band.csv](results/frame_band.csv) and [gaussian.csv](results/gaussian.csv) | Ranges from the independent two-site calculation and numerical estimates of the Gaussian limit coefficients. |
| `data/full_N*.npz`, `data/extra_N5.npz` | Full-search scores $A$ and squared-correlation sums $Q$ reconstructed from the same draws. The extra file holds 250 independent circuits. |
| `data/k123_Nn_i.npy` | Axes in the order trial, site, $k$. The start index is `i`. |
| `data/frames_N*.npy` | Site differences indexed by trial, $k$ and two bases of the same subspace. |
| `data/normal_k*.npy` | One quarter of the maximum correlation sum for Gaussian inputs. |
| [audit.json](data/audit.json) | Single- versus double-precision discrepancies for the first circuits and small-system checks against direct calculations. |

## Optional regeneration from seeds

The statistical checks above require no compilation. For a fresh simulation, work in a separate copy with a new empty `data` directory and no bootstrap cache. Keep the original saved arrays intact. Build the shared library from `stabilizer.cpp` in this directory, using one of the following commands.

**Windows, Visual Studio C++ developer shell**

```bat
cl /nologo /LD /EHsc /O2 /std:c++17 /fp:precise stabilizer.cpp /link /OUT:stabilizer.dll
```

**Linux, C++17**

```sh
g++ -O3 -std=c++17 -fPIC -shared stabilizer.cpp -o stabilizer.so
```

The original Windows run used an AVX-512 processor and added `/arch:AVX512 /DVECTOR512` to the compiler flags, with one to three OpenBLAS threads. The scripts use NumPy's PCG64 and record seeds by size, trial or batch. Numerical libraries can differ in floating-point rounding.

The full-search arrays for $N=2$ through $5$ come from the sibling `size_scan/data` directory. If you also want to regenerate those samples, use `python -B run.py --sizes 2 3 4 5` from a fresh `size_scan` copy with its own compiled library. Back in `haar_scaling`, `projection.py` consults that directory only if the corresponding `full_N*.npz` is missing. You may instead reuse those four saved files.

```sh
python -B projection.py
python -B more5.py
python -B run_haar.py 12,0,24 10,0,120 8,0,600 6,0,3000 12,24,64 10,120,240
python -B frame.py 240
python -B controls.py
python -B verify.py
```

Run the report commands above after regeneration. For the two full-search $N=6$ samples, see [the six-output implementation](../N6exact/README.md). That enumeration requires x86-64 with AVX-512 and BMI2, and about 9 GB of memory.

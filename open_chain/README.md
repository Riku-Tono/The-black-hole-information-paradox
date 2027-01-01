# When does adaptive decoding help at the far end of an Ising chain?

[Project overview](../README.md) · [4 量子ビットの証明](README_ja.md) · [全鎖長の分類](all_lengths/README_ja.md) · [待ち時間の評価](exponential/README_ja.md)

**At four sites, measurements can change which output to collect even when they give no advantage at the far end.** If the receiver must collect the far end, five sites is the shortest chain for which an advantage ever occurs. For longer chains, a second question is how much physical time must pass before it occurs.

This page summarizes the Japanese research notes and explains how to reproduce the computational checks. The arguments have not undergone external peer review.

## What the receiver gets

We take the uniform open chain at $\Omega=J=1$ from the [four-qubit chain and ring study](https://doi.org/10.5281/zenodo.25770010) and change the input state and the quantity measured. With sites numbered from 0 and $\hbar=1$, only the $N$ inputs evolve under

$$
H_N=\tfrac12\left(\sum_{j=0}^{N-1}X_j+\sum_{j=0}^{N-2}Z_jZ_{j+1}\right),
\qquad U(t)=e^{-itH_N}.
$$

Input 0 forms a Bell pair with a reference. Each remaining input forms a Bell pair with an early radiation qubit. The receiver takes all $N-1$ early qubits and **one** output $j$, then returns one qubit. The score is the probability that the returned qubit and the reference pass a projection onto the original Bell state.

At each time and output we optimize a fixed Clifford circuit ($F_j$) and an adaptive stabilizer decoder ($A_j$) separately. The adaptive decoder may use Pauli measurements, outcome-dependent Clifford operations, stabilizer ancillas and discarding. All outcomes count with their probabilities. The comparison concerns these two classes of decoders.

## Two ways to change the recovery probability

At $N=4$ and $t=4$, the following numerical comparisons use the same input preparation.

| Chain | Output | Fixed | Adaptive |
|---|---:|---:|---:|
| Open | 3 | 56.50% | 56.50% |
| Open | 2 | 54.22% | 72.68% |
| Extra bond of half strength between 3 and 0 | 3 | 42.97% | 59.57% |

- **Change the output.** On the open chain, the best fixed choice is 3 and the best adaptive choice is 2. Under adaptive decoding, switching from 3 to 2 gains about 16.18 percentage points.
- **Change the decoder.** With the extra term $Z_3Z_0/4$ in the Hamiltonian, switching from fixed to adaptive decoding at output 3 gains about 16.60 percentage points. The open-chain classification below applies only when this extra bond is absent.

## Which lengths admit an advantage?

Fix the receiver at output $N-1$ and set $\Delta_N(t)=A_{N-1}(t)-F_{N-1}(t)$. The [classification](all_lengths/README_ja.md) for $N\ge 2$ is

$$
\exists\,t>0\ \text{with}\ \Delta_N(t)>0 \quad\Longleftrightarrow\quad N\ge 5.
$$

| Length | How the argument works |
|---|---|
| [2 and 3](general/small_ja.md), [4](README_ja.md) | Integer interval checks cover the phase domain. Both optima coincide for every time. |
| [5 and 6](general/README_ja.md), [7](seven/README_ja.md) | At specific rational times, a concrete adaptive procedure beats every fixed Clifford circuit. |
| [8 and above](all_lengths/README_ja.md) | An analytical construction uses the first two rows of the Majorana propagation matrix. It finds phases where two fixed candidates tie and an adaptive procedure beats all fixed candidates, then shows that physical evolution approaches those phases. |

## How long must we wait?

Let $\tau_N=\inf\{t>0:\Delta_N(t)>0\}$. Here $t$ is the physical evolution time. Continuity gives $\Delta_N(\tau_N)=0$ at the boundary. The [first-onset calculation](exponential/onsets_ja.md) combines short-time estimates with interval checks up to the transition and isolates a unique crossing in each final interval of width $10^{-20}$.

| $N$ | $\tau_N$ rounded to six decimal places |
|---:|---:|
| 5 | 114174.189011 |
| 6 | 10095.242588 |
| 7 | 3559893.383593 |
| 8 | 52322.304066 |
| 9 | 108011.371666 |
| 10 | 1539428.444359 |

The six values fluctuate sharply. The general bounds come from a separate argument. With $M=2N+1$, the notes derive, for all sufficiently large $N$,

$$
\exp\!\left(0.14128\,(\ln M)^{3/2}\right)\le \tau_N <128^{M/2}<e^{5N}.
$$

The [improved lower bound](exponential/dilation_ja.md) rules out every fixed polynomial in $N$. The [exponential upper bound](exponential/README_ja.md) uses Theorem 1.2 of the [Letwin–Reis–Rothvoss preprint, version 2](https://arxiv.org/abs/2610.29238v2). The [sharper constant](exponential/sharper_ja.md) also uses four rational computations. These results refine the [earlier waiting-time bounds](waiting/README_ja.md).

**Is the first wait at least $e^{cN}$ for some $c>0$ and all sufficiently large $N$?** This remains open. The [long-time analysis](exponential/gaps_ja.md) gives an exponentially small fraction of time with positive gain, $\exp(-\Theta(N))$, and an exponentially large supremum of zero-gain interval lengths, $\exp(\Theta(N))$. A long interval can start far from time zero, so its length gives no such lower bound on the first wait.

The [follow-up notes](exponential/synthesis_en.md) track the Fourier coefficients that must appear before the first onset. They give conditions under which earlier phases could be combined to produce positive gain, and explain why the observed coefficients alone leave a gap in that argument. [English HTML](exponential/synthesis_en.html) · [Japanese proofs](exponential/onset_bias_ja.html)

## Reproduce the checks

Run the commands from this directory (`open_chain/`). Use Python 3.13 with assertions enabled. Keep the surrounding repository or extracted archive intact because the scripts share code across directories.

### Rational and integer checks with the Python standard library

~~~sh
python -B all_lengths/certificate.py
python -B all_lengths/crosscheck.py
python -B exponential/target.py
python -B ../verify.py --bounds-only
~~~

The [certificate](all_lengths/certificate.py) prints `time` for positive-gain examples at specified times for $N=5,\ldots,10$ and `target` for selected phase configurations. A time example can occur after the first onset. A phase configuration alone does not specify a physical time. Use the optional argument `--targets 11 22 52` to select lengths for the phase checks.

The [cross-check](all_lengths/crosscheck.py) tests the coefficient conditions for $N=8,\ldots,10000$ and compares two implementations at $N=8,\ldots,39$ and $52$. The [upper-bound check](exponential/target.py) finishes with `PASS: four residue classes`. These programs check finite computations used in the arguments. The general implications are in the linked proofs.

The last command runs 15 scripts on bounds, shifts and phase correlations. Among them, [check_dilation.py](exponential/check_dilation.py) checks the constant $0.14128$ and [check_cap.py](exponential/check_cap.py) checks the phase-error estimate over 750 intervals. The full command from the project root, `python -B verify.py --open-chain`, includes these checks.

### Checks that compile C++17 in a temporary directory

Use MSVC x64 on Windows. If automatic detection fails, set `VCVARS64` to the path to `vcvars64.bat`. On other systems set `CXX` to a GCC or Clang C++ compiler, or use the default `c++`. The onset verifier needs a 64-bit build with signed 128-bit arithmetic and arithmetic right shift of negative values on GCC or Clang.

~~~sh
python -B run_verify.py --small
python -B run_verify.py
python -B exponential/onsets.py
~~~

The [first two runs](run_verify.py) cover $N=2,3$ and $N=4$, respectively. Look for `unresolved=0` for each length. The [last run](exponential/onsets.py) reuses the [interval verifier](waiting/cover.cpp) and checks all six first onsets, including the earlier four. Its final line is `PASS: all six first onsets enclosed`.

### Four-qubit example and optional checks

Install the [numerical dependencies](../requirements.txt) in your Python environment. The [four-qubit example](example.py) needs NumPy and C++17 and compares all outputs at $t=4$ for both bond settings.

~~~sh
python -m pip install -r ../requirements.txt
python -B example.py
~~~

For additional checks, [algebra.py](algebra.py) verifies symbolic identities with SymPy and [check.py](check.py) runs numerical diagnostics with NumPy. The optional `--engine` flag on the latter requires the [compiled stabilizer solver](../haar_scaling/README_en.md). The [five-site](general/direct.py) and [seven-site](seven/direct.py) scripts check individual examples directly from the full spin Hamiltonians.

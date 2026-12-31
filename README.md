# Which output should a Hayden–Preskill decoder collect?

[![DOI 10.5281/zenodo.25849225](https://zenodo.org/badge/DOI/10.5281/zenodo.25849225.svg)](https://doi.org/10.5281/zenodo.25849225)

**English** · [日本語](README_ja.md) · [Verification guide](VERIFICATION.md) · [Offline HTML](VERIFICATION.html) · [Reproduction ZIP](https://github.com/Riku-Tono/The-black-hole-information-paradox/releases/download/v1.0.1/reproduction.zip) · [SHA-256](reproduction.zip.sha256)

A decoder receives the early radiation and **one** new output qubit. Can a measurement change which output it should choose? In a six-qubit circuit the answer is yes. The best choice changes from output 3 to output 1, even though both choices carry two bits of mutual information with the reference.

| Allowed operations | Output 1 | Output 3 | Best choice |
|---|---:|---:|---|
| Fixed Clifford circuit | 0.750000 | **0.853553** | 3 |
| Adaptive Pauli measurements and Clifford corrections | **1.000000** | 0.853553 | 1 |
| Unrestricted recovery | 1.000000 | 1.000000 | Tie |

Each entry is the probability of recovering the original Bell pair. The decoder keeps **all** measurement outcomes. Each candidate is evaluated separately on the same circuit. [Derivation](log/verification/HP_recovery_notes_en.md) · [Executable example](log/verification/hp_recovery.py)

## Reproduce the results

Extract the archive or clone the repository. From the directory containing this README, use a Python 3.13 environment and run

```sh
python -m pip install -r requirements.txt
python -B verify.py
python -B verify.py --recompute
```

The first check needs only NumPy. The second includes the first and rebuilds **27 CSV files** in a temporary directory, including the bootstrap intervals. It also checks symbolic moments with SymPy. Both finish with `PASS  All requested numerical checks completed.` Neither requires a compiler, a GPU, fonts or network access after dependencies are installed.

To check only the files in an extracted ZIP, run `python -B verify.py --manifest-only`. See the [verification guide](VERIFICATION.md) for expected values, archive rebuilding and the separate steps to regenerate circuits.

## How often does the winner change?

For each Haar unitary on $N$ qubits, compare the highest Bell fidelity across the $N$ possible outputs. The receiver has access to all $N-1$ early qubits. A switch requires a unique winner under both decoders, with each winning margin greater than $10^{-10}$.

| $N$ | Independent circuits | Switches | Rate |
|---:|---:|---:|---:|
| 2 | 50,000 | 7,786 | 15.572% |
| 3 | 50,000 | 21,428 | 42.856% |
| 4 | 20,000 | 12,188 | 60.940% |
| 5 | 1,000 | 694 | 69.400% |

These are finite-size frequencies. A change of winner can bring a very small fidelity gain. [Counts and intervals](size_scan/output/HP_size_summary.csv) · [Analysis of ranking and fidelity gaps](size_scan/analysis/analysis_en.md)

## How fast does the residual shrink?

Let $d=2^N$. Write $A_j$ for the optimized adaptive Bell fidelity and $Q_j$ for the sum of squared Pauli correlations involving the message at site $j$. For $H=4(A_1-A_2)$ and $D=Q_1-Q_2$, the unexplained mean square is

$$
V_d = \min_{\alpha\in\mathbb R}\mathbb E[(H-\alpha D)^2].
$$

**The full adaptive problem remains open.** The notes derive a lower bound of order $d^{-3}$. Whether a matching upper bound holds is unresolved. At $N=6$ there are only four complete full-search circuits. They are excluded from the main regression.

**A restricted family satisfies all four proposed conditions and violates the conjectured bound.** It optimizes the first measurement axis, uses a Clifford basis on one branch and selects a single Pauli correlation on the other. Its residual scales as $\Theta(1/(d^2\log d))$ in the [analytical derivation](four_conditions/proof_en.md). The plot shows finite-size estimates from 25,512 circuits for this family and a paired control.

![Residual and scaled residual for the restricted measurement trees, with circuit bootstrap intervals](four_conditions/scaling_en.png)

[Residual data](four_conditions/residual.csv) · [Paired directional test](four_conditions/probe.csv) · [Restricted model instructions](four_conditions/README.md)

## Research notes

| Question | English | 日本語 |
|---|---|---|
| Can the ranking change when a rotation couples to the message? | [Circuit tests](log/verification/HP_nonmovable_en.md) | [検証ノート](log/verification/HP_nonmovable.pdf) |
| What changes when the receiver has only three qubits? | [Direction counts](size_scan/analysis/directions_en.md) | [整数計数](size_scan/analysis/directions.md) |
| How does fidelity vary across sites? | [Haar scaling](haar_scaling/calculation_en.md) | [Haar 回路](haar_scaling/calculation.md) |
| What survives linear projection? | [Residual](residual_scan/results/pilot4/residual_proof_en.md) | [残差](residual_scan/results/pilot4/residual_proof.md) |
| How do changes of the optimal tree enter? | [Switching](residual_followup/analysis_en.md) | [測定木の切り替わり](residual_followup/analysis_ja.md) |
| What does overlap between trees control? | [Overlap](tree_correlation/tree_overlap_en.md) | [重なり](tree_correlation/tree_overlap_ja.md) |
| Do the four proposed conditions suffice? | [Counterexample](four_conditions/proof_en.md) | [反例](four_conditions/proof_ja.md) |

These are research notes on a finite-dimensional quantum information model. The analytical arguments have not undergone external peer review. The experiments do not settle the black hole information paradox.

## Citation and reuse

Tono, R. (2026). *Which output should a Hayden–Preskill decoder collect?* (v1.0.1) [Computer software]. Zenodo. [10.5281/zenodo.25849225](https://doi.org/10.5281/zenodo.25849225)

Use [10.5281/zenodo.25849224](https://doi.org/10.5281/zenodo.25849224) to cite all versions together.

Riku Tono licenses the original code under MIT and the original notes, figures, tables and data under CC BY 4.0. See [Licenses](LICENSE.md) for details.

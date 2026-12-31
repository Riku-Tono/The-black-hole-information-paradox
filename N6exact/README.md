# Full adaptive Clifford decoding at six outputs

[日本語](README_ja.md) · [Saved results](summary.json) · [State counts](state_counts.csv)

The receiver gets one new output and all five early qubits. For each site, the optimizer maximizes the Bell projection probability over Pauli measurements and operations conditioned on their outcomes. It evaluates all six sites using the same Haar unitary, includes all branches with their probability weights, and uses neither shot sampling nor random pruning. The search covers the same candidates as `stabilizer.cpp`. The stored scores have finite precision.

## Recursion

For a Pauli $P=D_j\otimes E$ on the received qubits and a reference axis $a$, the real input is

$$
c[a,P]=2^{-N}\operatorname{Tr}[U^\dagger D_j U (\sigma_a\otimes E^{\mathsf T})].
$$

It vanishes for $D_j=I$. A rank-$r$ subspace of independent commuting Paulis together with their eigenvalue signs specifies a branch. Optimize its unnormalized correlation sum. With one logical qubit left, compare the best of the 24 orientation-preserving signed permutations with a final measurement and conditional preparation of a Pauli eigenstate. For reference component $v$ and correlations $C$, the latter score is

$$
\max_t\frac{\max_a |v_a+C_{at}|+\max_a |v_a-C_{at}|}{2}.
$$

Discarding is covered by ignoring an outcome. Child scores omit the common factor $2^{-r}$ in their projectors. For each possible next measurement, average the two child entries consistent with the parent signs, then maximize. This accounts for probabilities even if outcomes are unequal. The fidelity is one quarter of one plus the root score.

## Compression

After choosing $i$ generators, there are $2^{2N-i}-2^i$ choices in the orthogonal complement outside the current span. Divide the product by the number of ordered bases of each rank-$r$ subspace. This gives

$$
G(N,r)=\prod_{i=0}^{r-1}\frac{4^{N-i}-1}{2^{r-i}-1}.
$$

| Rank | Subspaces | States including signs |
|---:|---:|---:|
| 0 | 1 | 1 |
| 1 | 4,095 | 8,190 |
| 2 | 1,396,395 | 5,585,580 |
| 3 | 50,868,675 | 406,949,400 |
| 4 | 213,648,435 | 3,418,374,960 |
| 5 | 103,378,275 | 3,308,104,800 |

These are counts per site for this algorithm. They give no universal lower bound on computation. Order binary generators by increasing pivot, taking the highest set bit as pivot. Coordinates $i$ and $2N-1-i$ form a symplectic pair. Both cannot be pivots as the corresponding rows would have symplectic product one. Clear the other pivot columns, use commutation to determine entries paired with earlier pivots and pack the remaining free bits using PDEP and PEXT for direct indexing.

At rank five, signed Walsh sums evaluate all 32 signs for the identity and logical $X,Z,Y=iXZ$. At rank four the quotient of the orthogonal complement by the subspace has dimension four. Each group has 15 extensions. Propagate each computed value to its 15 hyperplanes immediately. The rank-five table takes 6,616,209,600 bytes and each rank-three table takes 813,898,800 bytes per thread. The total for three threads is 9,057,906,000 bytes plus Python and scratch space.

## Rounding and sampling

Leaf sums use single precision. Tables use unsigned 16-bit integers with scale $k=16{,}384$. The program stops if saturation is possible. It rounds leaves to nearest and subsequent averages upward. Both averaging and maximization are nonexpansive in the maximum norm. Given the double-precision input correlations, the stored fidelity minus the exact optimum lies in

$$
[-1/(8k)-\delta,\ N/(8k)+\delta],\qquad
\delta=\frac{3\cdot2^{N-1}}4\max|c|\left[(1+2^{-24})^{N+4}-1\right].
$$

The bound allows $N+4$ rounding steps per path, including conversion, $N-1$ Walsh stages and final sums and differences. The absolute coefficient sum is at most $3\cdot2^{N-1}$. This analysis neglects underflow and still applies if rounding changes the maximizing protocol.

The common midpoint $(N-1)/(16k)$ drops out of the site standard deviation. Centering contracts the Euclidean norm, so the error in a circuit's standard deviation is at most $(N+1)/(16k)+\delta$. The RMS error bound across circuits is the RMS of those bounds. The inspection script independently estimates the largest correlation with a safety margin. The NPZ field `bound` uses $\max|c|\le1$.

| Circuit | Population SD over six sites | SD error bound, rounded up | SD × 512 |
|---|---:|---:|---:|
| 0 | 0.000966216 | 0.000027771 | 0.494703 |
| 1 | 0.001031211 | 0.000027693 | 0.527980 |
| RMS | 0.000999242 | 0.000027732 | 0.511612 |

The independent unit is a circuit. These two samples cannot establish a precise population interval or asymptotic exponent. Two more consecutive samples are in [residual_trials](../residual_trials/extend.py). The four-circuit analysis includes the original two.

## Running the checks

Run from this directory in a copy of the project. With NumPy alone, `python -B inspect_scores.py` checks complete trials and rewrites the summary and counts. Fresh enumeration uses Windows x64, Visual Studio 2022 C++17, AVX-512F/BW/DQ/VL and BMI2. Adjust the path to `vcvars64.bat` in the build scripts if necessary.

1. Run `build.cmd` to compile the DLL. Run `python -B run6.py` to compare the first saved circuits at $N=4,5$ against the full optimizer. The original maximum discrepancies were $1.99\times10^{-5}$ and $2.59\times10^{-5}$.
2. Run `verify.cmd` to compare vector operations with scalar sums for three cases per pivot pattern. The original run matched 1,992 subspaces, 18,432 signed leaves and 86,400 rank-four to rank-three outputs.
3. Run `python -B run6.py 2 6` to compute two six-site circuits. Existing trials resume from saved scores. To start anew, use a separate copy without the trial files. The generator uses PCG64 seed 26617001 and complex Gaussian QR with diagonal phase correction. Each file stores the unitary in `u` and the six fidelities in `scores`.
4. From the project root, `python -B residual_trials/extend.py` computes the next two trials if absent. The [reference code](reference.py) follows the Haar and correlation routines from the size scan. The file `reference45.npz` contains the first unitaries and adaptive fidelities from the original size scan.

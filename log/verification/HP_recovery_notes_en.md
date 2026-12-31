## Which output should the receiver collect?

*Hayden–Preskill recovery · Research note 01 · 31 December 2026*  
[Japanese original (PDF)](HP_recovery_notes.pdf) · [Verification code](hp_recovery.py) · [Next experiment](HP_nonmovable_en.md)

**The preferred output switches from 3 to 1 when the decoder can measure a Pauli product and use the result.** Both receivers collect the same early radiation and one new output from the same circuit. Test each choice on a separately prepared state. For equal exponent angles $\theta=\phi=\pi/8$, the optimal entanglement fidelities are

| Decoder operations | Output 1 and early radiation | Output 3 and early radiation |
|:---|---:|---:|
| Fixed Clifford circuit, no intermediate measurements | 0.750000 | 0.853553 |
| Also allow Pauli measurements and conditional corrections | 1.000000 | 0.853553 |
| Unrestricted | 1.000000 | 1.000000 |

The fidelity is the probability that the recovered qubit and the reference pass a projection onto their original Bell state. The first two rows use no extra magic states or $T$ gates. All measurement outcomes count, weighted by their probabilities.

One bit from the early radiation distinguishes two cases at output 1. Two rotations either cancel or add, and both resulting angles admit exact Clifford correction at the stated point. Only one rotation acts on the relevant logical qubit at output 3. The quantum mutual information and both the ordinary and restricted mean out-of-time-order correlators (OTOCs) agree between the two choices. These diagnostics alone cannot rank the receivers under the stated restrictions. This is a designed small circuit. It establishes neither an astrophysical effect nor a general lower bound on decoding complexity.

### Equal-angle sweep

The original figure connects 101 evenly spaced evaluations of the full six-qubit state. The table samples the same curves. Here $t=\theta=\phi$ is the angle in the exponential, half the magnitude of the Bloch-sphere rotation angle.

| $t$ in degrees | Output 1, fixed | Output 1, adaptive | Output 3, either |
|---:|---:|---:|---:|
| 0 | 1.000000 | 1.000000 | 1.000000 |
| 5.625 | 0.980970 | 0.980970 | 0.990393 |
| 11.25 | 0.926777 | 0.926777 | 0.961940 |
| 13.5 | 0.896946 | 0.952254 | 0.945503 |
| 16.875 | 0.845671 | 0.980970 | 0.915735 |
| 22.5 | 0.750000 | 1.000000 | 0.853553 |

The two output-1 curves coincide through $11.25^\circ$. The adaptive receivers exchange rank at approximately $13.13034454^\circ$, the solution of $\sin(4t)=2\cos(2t)-1$ in the interval from $\pi/16$ to $\pi/8$. Above this crossing, through $\pi/8$, output 1 wins with adaptation and output 3 wins with a fixed Clifford circuit.

## What earlier work covers

This section translates the literature survey in the original note, including its links and its search cutoff of 31 December 2026. It distinguishes recoverability, performance of a particular protocol and the optimum over a class of allowed operations. The survey covered papers and public abstracts available to its authors at the time, with close comparisons checked in the texts. It was not an exhaustive priority search. The linked preprints may be unreviewed.

### Choosing a recoverable radiation region

- [Hayden and Preskill](https://arxiv.org/abs/0708.4025) and [Yoshida and Kitaev](https://arxiv.org/abs/1710.03363) study information recovery from an old black hole and decoding with known time evolution, with access to early radiation. The cost of one decoding circuit does not lower-bound the cost of every decoder.
- [Rampp and Claeys](https://arxiv.org/abs/2312.03838) and [Bao and Kikuchi](https://arxiv.org/abs/2009.13493) address the effects of chaos or integrability in local circuits and of noise during storage of early radiation. Here storage is noiseless and we vary the output of one circuit.
- [Zhang, Han and Zhang](https://arxiv.org/abs/2612.44297), a December 2026 preprint cited in the original, analyze the fraction of recoverable subsets for a fixed unitary and known output positions in §5.3 and Supplement S5.3. Their examples include a one-qubit message recoverable from any one of an odd number of outputs.
- The *price* in [Pastawski and Preskill](https://arxiv.org/abs/1612.00017) is the smallest size of a region supporting logical information. Equation (41) of [Ding](https://doi.org/10.3390/quantum8030090) considers minimum gate counts by region under an error tolerance. The numerical example in §5.4 does not separately retain early radiation.

### Which operations enable recovery?

- [Yoshida](https://arxiv.org/abs/2106.15628) and [Garcia, Bu and Jaffe](https://arxiv.org/abs/2208.10477) cover deterministic recovery with measurements and feedback for Clifford evolution and bounds connecting operator spreading or magic with the fidelity of specific decoding schemes.
- [Oliviero et al.](https://arxiv.org/abs/2212.11337) and [Leone et al.](https://arxiv.org/abs/2212.11338) are particularly close. They use the group $G$ of Paulis that evolve back to Paulis and a restricted OTOC. Theorem 1 and Eq. (26) of the latter address the performance of a constructed decoder. Here we match achievable scores to upper bounds for each of two classes of operations.
- [Bozanic et al.](https://arxiv.org/abs/2612.16042), a December 2026 preprint cited in the original, use the $T$-gate cost of preparing a Choi state to upper-bound the complexity of the corresponding unitary. This does not determine the minimum $T$ count after choosing an individual radiation region.
- [Yashin and Elovenkova](https://arxiv.org/abs/2311.06133) and [Heimendahl et al.](https://arxiv.org/abs/2011.11651) study Clifford channels without classical control and the scope of stabilizer operations. Distinguishing operational classes has precedent.
- [Sierant and Turkeshi](https://arxiv.org/abs/2603.00235) study treatment of measurement outcomes and magic transitions. [Liu, Helsen and Lami](https://arxiv.org/abs/2612.20382) study state discrimination and adaptivity. Our comparison concerns a change in the ranking of recovery locations.

## The six-qubit circuit

Prepare three Bell pairs $|\Phi^+\rangle$, pairing $Q$ with the message $A$, and each old interior qubit $B_2,B_3$ with the corresponding early radiation qubit $E_2,E_3$. Number the wires $A,B_2,B_3$ from 1 to 3. On $B_2,B_3$ set

$$
P=X\otimes Z,\qquad R=Z\otimes X,\qquad S=PR=Y\otimes Y.
$$

Apply

$$
U=W[I\otimes e^{i\theta P}e^{i\phi R}],\qquad 0\le\theta,\phi\le\pi/8,
$$

where the CNOTs in $W$ run in chronological order $1\to2,\ 1\to3,\ 2\to1,\ 3\to1$. Give the decoder only output $j$ and $E_2,E_3$.

An operation on one side of a Bell pair can be moved to the other by transposition. Since $P,R$ are real symmetric and commute, the rotations transfer unchanged to $E_2,E_3$. Unrestricted decoders can invert them on $E$ and recover perfectly from either choice. Hence $I(Q:jE)=2$ bits. The restricted decoders must obey the same operation rules during preprocessing of $E$.

### Fixed Clifford circuits

Before the rotations, the logical operators carrying the Bell correlations have the following form, with strings in the order $j,E_2,E_3$.

| Output | Logical $X$ | Logical $Z$ | Axes anticommuting with both |
|:---:|:---:|:---:|:---:|
| 1 | XXX | ZZZ | $P,R$ |
| 3 | XXI | ZIZ | $R$ |

The base decoders concentrate these logical Paulis on the first receiver wire using CNOTs. For output 1 apply $E_2\to E_3,\ j\to E_2,\ E_3\to j$. For output 3 apply $j\to E_2,\ E_3\to j$.

Conjugation by a rotation splits an anticommuting Pauli into terms with coefficients $\cos(2\theta)$ and $\pm\sin(2\theta)$, or the corresponding coefficients for $\phi$. Two acting axes produce four different strings. Logical $Y$ stays unchanged. A fixed Clifford pulls each output Pauli back to one Pauli string, bounding each correlation by the largest coefficient magnitude. Bell fidelity is the sum of the identity contribution and the three correlations divided by four. The base decoders attain the three bounds simultaneously, giving

$$
F_1^{\mathrm{fix}}=\frac{1+\cos(2\theta)\cos(2\phi)}2,\qquad
F_3^{\mathrm{fix}}=\frac{1+\cos(2\phi)}2.
$$

### Measurement and conditional correction

At output 1 measure only the product $S=Y\otimes Y$ on the early radiation. Measuring the two factors separately would be a different protocol. This product commutes with both logical Paulis. Its two outcomes $s=\pm1$ each occur with probability $1/2$. In that sector $R=sP$, so the effective angle is $\theta+s\phi$. Subtract the nearest multiple of $\pi/4$ by a Clifford operation. At $\theta=\phi=\pi/8$ the two angles are $\pi/4$ and zero, both correctable exactly.

$$
g(t)=\frac{1+\max(|\cos(2t)|,|\sin(2t)|)}2,\qquad
F_1^{\mathrm{ad}}=\frac{g(\theta+\phi)+g(\theta-\phi)}2,\qquad
F_3^{\mathrm{ad}}=g(\phi).
$$

For the upper bound, in the absence of rotations the base decoder gives a Bell pair times a maximally mixed auxiliary system. Each active axis becomes logical $Y$ times an auxiliary Pauli. The auxiliary Paulis commute. Resolve their joint eigenstates and even give the decoder their eigenvalues. At output 3 the $P$ axis acts trivially on the logical qubit, leaving only angles $\pm\phi$.

Transpose the logical rotation onto the reference. The remaining optimization is the overlap of a stabilizer mixture with a rotated Bell state. A Clifford undoing the Bell basis takes the target to a rotated one-qubit state times a fixed bit. Among single-qubit stabilizer mixtures the maximum overlap is the largest overlap with any of the six Pauli eigenstates, namely $g(t)$. The protocols above attain the bound.

## Matched diagnostics and the 45-axis-pair check

Let $G$ contain those output Paulis $D$ for which $H=U^\dagger D U$ is a single Pauli up to sign. At $\theta=\phi=\pi/8$ both outputs give $G=\{I,Y\}$. For message Paulis $A$ define

$$
\operatorname{OTOC}(A,D)=\operatorname{Tr}(HAHA)/8.
$$

Averaging over both Pauli sets including identities gives $1/4$ at each output. Restricting $D$ to $G$ gives $1/2$ at each. The coefficient distributions of the evolved Paulis can still differ.

Keep $W$ and both angles fixed at this point. Of the 15 nonidentity two-qubit Paulis each commutes with six others. Ignoring signs and order gives $15\times6/2=45$ distinct commuting pairs.

| Change on allowing measurement | Pairs | Breakdown |
|:---|---:|:---|
| Strict reversal | 6 | 3 in favor of output 1, 3 in favor of output 3 |
| Same ordering | 24 | Same winner under both restrictions |
| Tie in at least one ordering | 15 | Excluded from strict reversals |

Across the 90 receiver choices, 12 fidelities rose from 0.75 to 1. The other 78 stayed at 0.853553 (24), 0.728553 (48) or 1 (6). These are counts for a finite family at a specific $W$.

### Independent upper bound using the decoder’s Choi state

Let $\rho$ be the reduced state of the reference and $B'=jE_2E_3$. Let $J$ be the normalized Choi state of the decoder, obtained by applying it to one half of a maximally entangled input. With $a\in\{X,Y,Z\}$ and $p$ a Pauli string on $B'$,

$$
c(a,p)=\operatorname{Tr}[\rho(a^{\mathsf T}\otimes p)],\qquad
4F-1=\sum_{a,p}c(a,p)\operatorname{Tr}[J(p^{\mathsf T}\otimes a)].
$$

With Cliffords, stabilizer ancillas, Pauli measurements and classical control, $J$ is a mixture of pure stabilizer states. In each pure stabilizer component all Paulis with nonzero expectations commute and those expectations are $\pm1$. Thus the maximum sum of $|c|$ over mutually commuting subsets of the Choi Pauli terms upper-bounds $4F-1$. Each instance has at most nine nonzero terms. Exhaustive search matches the attained fidelities within numerical tolerance in all 90 cases. This bound need not be tight in general.

## Extensions and limitations

**Parity of commuting rotations.** Suppose a larger Clifford circuit initially permits perfect recovery from one output and the early radiation. Add independent commuting Pauli rotations of angle $\pi/8$ on the old interior. After transferring them to the early radiation, suppose all $m$ active rotations have the same logical axis. Then

$$
F^{\mathrm{fix}}=(1+2^{-m/2})/2,\qquad
F^{\mathrm{ad}}=\begin{cases}
1 & m\ \text{even},\\
(2+\sqrt2)/4 & m\ \text{odd}.
\end{cases}
$$

Each of the two perpendicular logical Paulis splits into $2^m$ distinct, equally weighted terms. After the base decoder, measuring auxiliary Pauli eigenvalues instead allows the signed angles to be added. Even parity leaves a multiple of $\pi/4$ and odd parity a residual $\pi/8$ after correction. The bound $g$ applies branch by branch. Mixed logical axes require another argument.

**Rotations involving the message.** The original note proposed placing rotations inside the circuit that anticommute with a propagated logical Pauli, then testing equal-size receivers with perfect recovery and matching OTOCs. For three to five interior qubits one can check that the reference and lost outputs form a product, enumerate anticommuting Pauli pairs for fixed circuits, and compare constructive adaptive fidelities with the Choi bound. Leave cases unresolved if the bounds do not order the receivers. The [follow-up note](HP_nonmovable_en.md) explores this direction.

**Frequency in other ensembles.** A proposed test would generate independent local and all-to-all circuits and enumerate equal-size, perfectly recoverable output regions within each. Report eligible circuits, total circuits and the fraction with reversals separately. Multiple pairs in one circuit do not constitute independent trials.

**Readout errors.** If the single measured sign is flipped with probability $p$ at $\theta=\phi=\pi/8$, the wrong correction gives fidelity $1/2$. The mean is $1-p/2$, exceeding output 3’s 0.853553 when $p<1-1/\sqrt2\approx0.293$. This threshold applies only to the specified one-shot correction. Remeasurement and gate noise would change the optimization.

## Reproduce the checks

From the directory containing [hp_recovery.py](hp_recovery.py), with Python 3 and NumPy, run

~~~sh
python -B hp_recovery.py --en --csv angles.csv
~~~

The script constructs the six-qubit state and reduced density matrices, compares realized scores and analytical bounds on the 101 equal-angle points and an independent $11\times11$ grid of angle pairs, and enumerates the 45 axis pairs. The absolute tolerance is $2\times10^{-11}$, with zero relative tolerance. The optional CSV contains the equal-angle sweep.

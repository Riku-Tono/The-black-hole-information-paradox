## A ranking reversal with rotations that cannot be moved to early radiation

*Hayden–Preskill recovery · Experimental note 02 · 31 December 2026*  
[Japanese original (PDF)](HP_nonmovable.pdf) · [Verification code](hp_nonmovable.py) · [Sweep data](hp_sweep.csv) · [Earlier experiment](HP_recovery_notes_en.md)

**Output 1 moves from last to first among three candidates when the receiver can measure and make a conditional correction.** The rotations couple the message directly to the old interior. Despite this change, all six fixed and adaptive fidelities match those of the earlier circuit at exponent angles $22.5^\circ$ and $15^\circ$.

| Output | Fixed Clifford | Measurement and correction | Unrestricted | Mutual information (bits) |
|:---:|---:|---:|---:|---:|
| 1 | 0.806186 | 0.982963 | 1 | 2 |
| 2 | 0.853553 | 0.853553 | 1 | 2 |
| 3 | 0.933013 | 0.933013 | 1 | 2 |

Each fidelity is the optimal probability that the reference and recovered qubit pass the original Bell-state test with the given operations. Each receiver gets a freshly prepared copy of the same early radiation and one new output. Every measurement outcome contributes with its probability weight. The mean out-of-time-order correlator (OTOC) is 0.25 for all three choices and the restricted mean is 0.50. The construction demonstrates existence in a small circuit. It gives no frequency estimate for astrophysical black holes.

## The eight-qubit experiment

Prepare Bell pairs $QA,B_2E_2,B_3E_3,B_4E_4$. The message $A$ and interior qubits $B_2,B_3,B_4$ occupy circuit wires 1 through 4. Each receiver collects one of outputs 1, 2, 3 and all of $E_2,E_3,E_4$. Wire 4 stays inside. Other uncollected outputs are inaccessible.

The CNOTs in $W$ run in the order $1\to2,\ 1\to3,\ 1\to4,\ 2\to1,\ 3\to1$. Set $\theta=\pi/8$ and $\phi=\pi/12$. Matrix products act from the right.

$$
\begin{aligned}
U&=W\exp(i\theta Z_1Z_3Z_4)\exp(i\phi Z_1Z_2Z_4)\\
 &=\exp(i\theta Z_1Z_2Z_4)\exp(i\phi Z_1Z_3Z_4)W .
\end{aligned}
$$

The product $Z_1Z_3Z_4$ applies $Z$ to the indicated three wires. Both axes have support on three wires before and after $W$. Each rotation can be implemented by accumulating parity with CNOTs, rotating one qubit and uncomputing parity. Angles refer to the coefficient in the exponential, so $\pi/8$ is $22.5^\circ$.

### Why early radiation alone is insufficient

A unitary on $E$ transposes through the Bell pairs to an operation on $B$. If $W$ plus an operation only on early radiation implemented $U$, then $U=W(I_A\otimes V)$ for some $V$. Consequently $UX_1U^\dagger$ would equal $WX_1W^\dagger=XXXX$. In fact, both rotations anticommute with $X_1$ and produce four Pauli strings.

Allow even an arbitrary Clifford $C$, single-qubit output operations $L_i$, an input basis change $V_A$ and any operation $V_B$ on the old interior. The proposed factorization

$$
U=(L_1\otimes L_2\otimes L_3\otimes L_4) C (V_A\otimes V_B)
$$

would force $UX_1U^\dagger$ to have operator Schmidt rank at most three across every output bipartition. Indeed, $V_B$ cancels. Conjugation of $X$ by $V_A$ gives at most three terms along $X,Y,Z$. Each maps under $C$ to a Pauli product and the local operations preserve product form.

Across $\{1,2\}$ versus $\{3,4\}$ the normalized singular values are 0.612372 twice and 0.353553 twice. Their squared sum is one before rounding. **All four are nonzero**, ruling out the proposed factorization.

### One measured bit suffices at output 1

Order the receiver wires as $j,E_2,E_3,E_4$. For $j=1$, the base decoder in the absence of rotations applies CNOTs $E_2\to E_3,\ j\to E_2,\ j\to E_4,\ E_3\to j$ and keeps $j$. In the rotated state, before base decoding, the effective axes are

$$
L=Z_jZ_{E_2}Z_{E_4},\qquad M=Z_jZ_{E_3}Z_{E_4},\qquad S=LM=Z_{E_2}Z_{E_3}.
$$

Measure only the product $S$. In the sector of outcome $s=\pm1$ we have $M=sL$, so the combined rotation is $\exp[i(\theta+s\phi)L]$. For $s=+1$ the exponent angle is $37.5^\circ$ and a Clifford subtracts $45^\circ$. For $s=-1$ the angle is $7.5^\circ$ and no correction is needed.

| Outcome | Probability | Correction | Residual angle | Conditional fidelity |
|:---:|---:|---:|---:|---:|
| $+1$ | $1/2$ | $-45^\circ$ | $-7.5^\circ$ | 0.982963 |
| $-1$ | $1/2$ | $0^\circ$ | $+7.5^\circ$ | 0.982963 |

### Angle dependence

Keep $\theta=22.5^\circ$ fixed and vary $\phi$ from zero to $22.5^\circ$. The 181-point state-vector sweep checks

$$
\begin{aligned}
F_1^{\mathrm{fix}}&=(1+\cos(2\phi)/\sqrt2)/2,\qquad
F_1^{\mathrm{ad}}=g(22.5^\circ-\phi),\\
F_2^{\mathrm{fix}}&=F_2^{\mathrm{ad}}=\cos^2(\pi/8),\qquad
F_3^{\mathrm{fix}}=F_3^{\mathrm{ad}}=\cos^2\phi,\\
g(t)&=(1+\max(|\cos(2t)|,|\sin(2t)|))/2 .
\end{aligned}
$$

The top two adaptive scores coincide at $\phi=11.25^\circ$. Above this value output 1 wins with measurements. Output 2 stays at 0.853553 throughout and ties output 3 in the fixed ranking at $22.5^\circ$. The table samples the [full sweep](hp_sweep.csv).

| $\phi$ in degrees | Output 1, fixed | Output 1, adaptive | Output 3, either |
|---:|---:|---:|---:|
| 0 | 0.853553 | 0.853553 | 1.000000 |
| 3.75 | 0.850529 | 0.896677 | 0.995722 |
| 7.5 | 0.841506 | 0.933013 | 0.982963 |
| 11.25 | 0.826641 | 0.961940 | 0.961940 |
| 15 | 0.806186 | 0.982963 | 0.933013 |
| 18.75 | 0.780493 | 0.995722 | 0.896677 |
| 22.5 | 0.750000 | 1.000000 | 0.853553 |

### Certifying optimality

Let $\rho$ be the marginal of the reference and receiver and $J$ the normalized Choi state of the decoder. With $a\in\{X,Y,Z\}$ and $p$ a Pauli string on the receiver,

$$
c(a,p)=\operatorname{Tr}[\rho(a^{\mathsf T}\otimes p)],\qquad
4F-1=\sum_{a,p} c(a,p)\operatorname{Tr}[J(p^{\mathsf T}\otimes a)].
$$

A fixed Clifford can pull each $a$ back to at most one Pauli string. Summing the maximum $|c|$ for each $a$ bounds $4F-1$. With measurement, $J$ is a mixture of pure stabilizer states. In each pure component the Paulis with nonzero expectation commute, so the maximum sum of $|c|$ over commuting subsets of the Choi Paulis is an upper bound.

The reported six- and eight-qubit circuits attain these bounds. Both receiver classes allow stabilizer ancillas and discarding. The adaptive class also allows Pauli measurements and outcome-dependent Cliffords. No external magic states, $T$ gates or postselection are used.

**Control.** Remove $Z_1$ from both input rotation axes to make the rotations transferable to $E$. The fixed and adaptive fidelities now agree at 1, 0.933013 and 0.853553 in output order. The reversal disappears in this control. The [earlier experiment](HP_recovery_notes_en.md) shows why this cannot be inferred for every transferable circuit.

## Checks at other circuit widths

### Six qubits with a different rotation layer

Retain the original chronological CNOT sequence $1\to2,\ 1\to3,\ 2\to1,\ 3\to1$. Wire 1 carries the message. A string lists axes on wires 1, 2, 3 in order. Write $R(P,t)=\exp(itP)$. Some rotations do not commute, so apply the rightmost factor first.

$$
U=W R(XIZ,22.5^\circ)R(XXZ,15^\circ)R(XZY,22.5^\circ).
$$

| Output | Fixed | Adaptive | Mutual information (bits) | Mean OTOC |
|:---:|---:|---:|---:|---:|
| 1 | 0.796376 | 0.796376 | 1.677289 | 0.34375 |
| 2 | 0.699760 | 0.699760 | 1.405639 | 0.40625 |
| 3 | 0.688123 | 0.839011 | 1.600876 | 0.37500 |

At output 3 measure $X_{E_2}$ and $Z_{E_3}$, obtaining $x,z$. After base decoding apply $R(X,-22.5^\circ z(1+x))$. All four branches have probability $1/4$. The operator $UZ_1U^\dagger$ has Schmidt rank four across $\{1\}$ versus $\{2,3\}$. Output 3 rises from last to first. The mutual information differs across candidates in this example, so we report it separately from the main experiment.

### Ten qubits with equal mutual information at all five outputs

Apply $1\to j$ for $j=2,\ldots,5$ in order and then $j\to1$ in the same order to form $W$. After $W$, apply rotations about products of $Z$ on supports $\{1,2,4\}$, $\{1,3,5\}$ and $\{1,4,5\}$ with exponent angles $22.5^\circ$, $15^\circ$ and $9^\circ$, respectively. The last angle was selected by a search to avoid ties.

| Output | Fixed | Adaptive | Rank change | Unrestricted |
|:---:|---:|---:|:---:|---:|
| 1 | 0.791200 | 0.959325 | 5 → 1 | 1 |
| 2 | 0.853553 | 0.853553 | 3 → 5 | 1 |
| 3 | 0.933013 | 0.933013 | 1 → 3 | 1 |
| 4 | 0.836249 | 0.945503 | 4 → 2 | 1 |
| 5 | 0.911820 | 0.930323 | 2 → 4 | 1 |

Every choice has mutual information 2 bits, mean OTOC 0.25 and restricted mean 0.50. The operator $UX_1U^\dagger$ has Schmidt rank four across $\{2,3\}$ versus $\{1,4,5\}$.

When the adaptive Choi bound is loose, the script checks the density matrix after base decoding against a mixture of rotated Bell pairs labeled by eigenvalues of commuting auxiliary Paulis. In each branch, transpose the rotation onto the reference. Maximizing the overlap with a Pauli eigenstate gives the upper bound $g(t)$ for the signed angle $t$. A Clifford correcting by the nearest multiple of $45^\circ$ attains the bound branch by branch.

## Reproduce the checks

From the directory containing [hp_nonmovable.py](hp_nonmovable.py), use Python 3.9 or later and NumPy.

~~~sh
python -B hp_nonmovable.py --csv hp_sweep_rebuilt.csv
~~~

The script compares the eight-qubit scores with the earlier baseline, checks the control and the six- and ten-qubit examples, and verifies the completeness of the branch operations. It scans the second angle in increments of $0.125^\circ$ over 121 points for six qubits and 181 for eight. Both adaptive crossings occur at $11.25^\circ$. The absolute tolerance is $2\times10^{-10}$, with zero relative tolerance. Compare the new file with the archived [hp_sweep.csv](hp_sweep.csv), which contains 906 data rows, one per model, angle and candidate output.

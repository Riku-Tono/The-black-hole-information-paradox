# Counting maximum-norm decoding directions for three received qubits

Write $D$ for the candidate output qubit and $B,C$ for the two available qubits of early radiation. Here $D$ denotes a qubit, distinct from the dimension of the Haar unitary. We identify Pauli labels up to global phase but retain phases in actual matrix products.

The two decoder families give the counts below.

| Decoder | Distinct directions of norm $\sqrt{3}$ |
|---|---:|
| Fixed Clifford | $M_F=3,264$ |
| Adaptive Pauli measurements and Cliffords | $M_A=57,767,424$ |

We count **coefficient vectors** whose inner products with the correlation vector give the score. Different circuits or measurement orders yielding the same coefficients count only once. The enumeration applies only to $m=3$. It cannot be used for the large-system limit with all $N-1$ early-radiation qubits available, $m=N$.

## 1. Conditions for attaining the maximum norm

Let $\mathcal D$ denote the decoding channel and $O_i=\mathcal D^\dagger(\sigma_i)$ the pullbacks of its output Paulis. For $i=X,Y,Z$ we distinguish both order and signs in the triple. Define the coefficients by

$$
 v_{i,p}=\tfrac18\operatorname{Tr}(O_i p),
 \qquad p=p_D\otimes p_B\otimes p_C
$$

The nonconstant term in Bell fidelity is the inner product of $v$ with the correlation vector, including the reference-side transpose, multiplied by $1/4$. The initially independent Bell pairs and unitary evolution imply that the reference and early radiation are uncorrelated after tracing out the candidate output $D$. Thus the components with $p_D=I$ have zero correlation, and we remove them from the coefficient vector.

The adjoint channel is unital and completely positive, so $-I\le O_i\le I$. By Pauli orthogonality, the projected vector satisfies

$$
 \|v_{\mathrm{proj}}\|^2
 =\sum_i\sum_{p_D\ne I}v_{i,p}^2
 \le\sum_i\operatorname{Tr}(O_i^2)/8\le3.
$$

Equality holds precisely when, for every $i$, we have both $O_i^2=I$ and $\operatorname{Tr}_D O_i=0$. At equality all discarded coefficients vanish, so distinct triples cannot project to the same direction.

Moreover, if $O_i^2=I$, then $\mathcal D^\dagger$ preserves products. In fact, using an isometry $V$ to write $\mathcal D^\dagger(T)=V^\dagger(T\otimes I)V$, we have

$$
 \big((I-VV^\dagger)(\sigma_i\otimes I)V\big)^\dagger
 \big((I-VV^\dagger)(\sigma_i\otimes I)V\big)=I-O_i^2=0.
$$

Thus $(\sigma_i\otimes I)V=VO_i$. By linearity, products are preserved for all matrices, and the triple obeys the Pauli relations, including $O_Y=iO_XO_Z$.

### Scope of the measurement trees

On the code space defined by earlier measurements, measuring an independent commuting Pauli reduces the number of logical qubits by one. A known eigenvalue requires no further measurement. Suppose the Pauli constraint $S=+1$ holds on the code space and we measure a Pauli $M$ that anticommutes with it. On that space,

$$
 (I\pm M)/2=(I\pm MS)/2
$$

The right side is a Clifford scaled by $1/\sqrt2$. The outcome is a fair random bit independent of the input. Mixing circuits with fixed values of the random bits cannot increase the optimum. For maximum-norm directions, a vector on the boundary of a Euclidean ball is a convex combination of vectors in that ball only if all vectors with positive weight coincide with it. Unused qubits can be measured and their outcomes ignored. These facts reduce protocols with fixed stabilizer ancillas and Cliffords to trees measuring one logical Pauli at a time on each branch.

For maximum norm, the first measurement $P$ commutes with every $O_i$ because the post-measurement effects are block diagonal in the two eigenspaces of $P$. Restricting the triple to either block preserves the Pauli products. Repeating this argument shows that measuring and preparing a new state on the last logical qubit cannot attain maximum norm. Its pullbacks would be simultaneously diagonalizable, violating anticommutation. On the final logical qubit it suffices to consider the 24 Clifford rotations.

## 2. Counting fixed-decoder directions

Logical $X,Z$ must have distinct nonidentity components on $D$. Otherwise equal components would make logical $Y$ act as the identity on $D$. Thus the axes on $D$ admit $3\cdot2$ choices. Since logical $X,Z$ already anticommute on $D$, their two labels on $B,C$ must commute. If the first label is the identity, there are 16 possibilities for the second. Each nonidentity first label permits eight. Multiplying by the four sign choices for $X,Z$ gives

$$
 M_F=3\cdot2\cdot(16+15\cdot8)\cdot4=3264.
$$

The adaptive family contains all these directions.

## 3. Enumerating the two qubits remaining on each branch

Identify an eigenspace of the first measurement $P$ with two qubits via a Clifford isometry. The second measurement $q$ has 15 possible nontrivial two-qubit Paulis. Among Paulis commuting with $q$, identify those differing by multiplication by $q$. Excluding the identity class leaves three logical Pauli classes. For each eigenvalue $s=\pm1$, assign signed representatives of two distinct classes to $L_X^s,L_Z^s$ and set $L_Y^s=iL_X^sL_Z^s$. This gives $3\cdot2\cdot4=24$ choices per outcome. The signs introduced by multiplying representatives by $q$ are already included.

The triple on a branch is

$$
 A_i=\sum_{s=\pm1}\frac{I+s q}{2}L_i^s.
$$

The Pauli coefficients of $2A_i$ are integers. Deduplicating with these 48 integers as a key leaves **7,680 triples** from $15\cdot24^2=8640$ possibilities. In all subsequent combinations of two branches, we use this deduplicated set.

## 4. Types of first measurement and projection conditions

Independent conjugation by Cliffords on $D$ and on $B,C$ preserves both the maximum-norm condition and equality of directions. The actions are transitive on nonidentity Paulis of their respective subsystems. The $4^3-1=63$ first measurements therefore fall into the three types below. We fix one sign for each $P$ and treat the two branches as ordered.

### Type $P=Z_B$ with 15 choices

The remaining variables are $D,C$. The two eigenspaces of $B$ are orthogonal, so $\operatorname{Tr}_D O_i=0$ holds exactly when on each branch $A_i^+,A_i^-$ all coefficients of $I_D$ vanish.

### Type $P=Z_D$ with 3 choices

The remaining variables are $B,C$. We would need $A_i^-=-A_i^+$ for all three axes. This is impossible because both branches must satisfy $A_Y=iA_X A_Z$. The contribution is zero.

### Type $P=Z_D Z_B$ with 45 choices

For eigenvalue $(-1)^s$, use branch coordinates

$$
 W_s|b,c\rangle = |s\mathbin{\oplus} b,b,c\rangle_{D,B,C},\qquad s=0,1
$$

This Clifford isometry prepares $D$ in $|s\rangle$ and applies a CNOT from $B$ to $D$. For $O_i=\sum_s W_s A_i^{(-1)^s}W_s^\dagger$ we have

$$
 \langle b,c|\operatorname{Tr}_D O_i|b',c'\rangle
 =\delta_{b,b'}\langle b,c|A_i^++A_i^-|b',c'\rangle .
$$

Thus for all three axes, the part of $A_i^++A_i^-$ diagonal in $B$ must vanish. In terms of Pauli coefficients, the two branches must have exactly opposite values in the $I_B,Z_B$ components.

## 5. Removing duplicates across first measurements

Let $k$ be the number of nonidentity Paulis that commute with all three $O_i$. Exactly $k$ labels can serve as the first measurement. Necessity follows from the block structure in Section 1. For sufficiency, given one valid first measurement $P$ we show that any other common commuting Pauli $Q$ can be placed first.

* The case $Q=P$ is immediate. If $Q\ne P$ and $Q,P$ commute, measure $Q$ first and $P$ second. Their joint eigenspaces have dimension two, and the restrictions of the three axes preserve Pauli products. Thus the restricted decoder is unitary on one logical qubit. The original decoder is a stabilizer operation, so feeding it a logical Pauli eigenstate in the joint eigenspace produces a mixture of stabilizer states. The unitarity just proved implies the output is pure. Thus every logical Pauli eigenstate maps to a pure Pauli eigenstate. The rotation of the three axes is an orientation-preserving signed permutation, realizable by a Clifford. Perform this operation in each joint eigenspace. Since the three axes commute with $Q,P$, removing coherence between blocks has no effect on decoding.
* If $Q,P$ anticommute, measure $Q$ and, for outcome $s=\pm1$, apply $K_s=(I+sP Q)/\sqrt2$. This Clifford isometrically maps the $Q=s$ eigenspace to the $P=+1$ eigenspace. Indeed, on the former space $K_s|\psi\rangle=(I+P)|\psi\rangle/\sqrt2$. Since $K_s$ commutes with all $O_i$, we can execute the original $P=+1$ branch unchanged on the target space. Summing over both outcomes restores the original effects.

Once $P$ is fixed, restricting $O_i$ to each eigenspace uniquely determines $A_i^\pm$. Duplicates within each branch have already been removed. Hence each triple occurs exactly $k$ times in the sum over all first measurements.

### Computing $k$ from the branches alone

Use Clifford coordinates mapping $P$ to $Z$ on a designated qubit. Denote by $C_+,C_-$ the respective sets of labels commuting with all three axes of each branch. Here the sets include the identity and consist of Paulis on the two remaining qubits. Write $h=|C_+\cap C_-|$.

* Commuting labels with $I,Z$ on the designated qubit must have a Pauli on the remaining two qubits that commutes with both branches. This gives $2h$ labels, including the identity.
* Labels with $X,Y$ exchange the branches. The Pauli $R$ on the other two qubits must satisfy $R A_i^+ R^\dagger=A_i^-$ simultaneously for all three axes. If any such $R$ exists, the set of all solutions is a coset of $C_+$. Since Pauli conjugation changes only the signs of other Paulis, we then have $C_+=C_-$. This gives $2h$ labels when a solution exists and zero otherwise.

Subtracting the identity gives

$$
 k=2h\bigl(1+\mathbf 1\{A^+,A^-\text{ are Pauli-conjugate}\}\bigr)-1.
$$

Here Pauli conjugacy means using the same $R$ for all three axes. The implementation takes the lexicographically least of the 16 images under Pauli conjugation as the representative.

## 6. Integer enumeration

The included [count_dirs.py](count_dirs.py) uses only the Python 3.10 or later standard library. Run it from this directory.

```sh
python count_dirs.py
```

After deduplication over second measurements, we group branches by their coefficients used for the projection test, the bit set of commuting Paulis, and the representative under Pauli conjugation. For a fixed partner, branches with the same keys give the same projection test result and the same $k$. Summing products of the group frequencies therefore gives the result of enumerating all ordered branch pairs. The two columns of branch-pair counts below are **per single first measurement** of each type.

| $k$ | $Z_B$ pairs $a_k$ | $Z_D Z_B$ pairs $b_k$ | $(15a_k+45b_k)/k$ |
|---:|---:|---:|---:|
| 1 | 3,393,792 | 18,432 | 51,736,320 |
| 3 | 1,046,016 | 46,080 | 5,921,280 |
| 7 | 19,776 | 9,984 | 106,560 |
| 15 | 960 | 768 | 3,264 |

The rightmost column sums to **57,767,424**. As an independent check, each fixed triple is generated by two independent anticommuting Paulis. Their common commuting label space has binary dimension 4, hence $k=15$. Conversely, for $k=15$ the labels appearing in the Pauli expansions of the three axes must span a two-dimensional space. The axes do not commute, so this space is nondegenerate. A Clifford coordinate change can thus map it to the Pauli algebra of one qubit. The three axes are therefore a unitary rotation of that logical qubit. Stabilizer preservation forces this rotation to be Clifford. Indeed the 3,264 entries for $k=15$ agree with the independent count in Section 2.

Substituting these counts in the independent Gaussian extreme-value limit for three received qubits gives $1-M_F/M_A=0.9999434975670717$. This is a limiting value for exact rankings before rounding. It gives neither a finite-size estimate nor a prediction for a fixed absolute tie tolerance.

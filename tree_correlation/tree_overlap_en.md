## Main conclusions and notation

**This analysis leaves open whether $\mathcal X_d=O(1)$ or the quantity diverges for fully adaptive measurement trees.** We establish three results. The derivations have yet to undergo external peer review.

1. The leading term of the normalized residual can be obtained from the **overlap of the score coefficients** of optimal trees at a single site, without computing gradients. The relative error tends to zero along any divergent subsequence.
2. The integral of the overlap excluding the nine direct correlations is $O(d/\log d)$. For the full residual, a necessary and sufficient condition is that both the weighted mean square of the direct coefficients and the integral of the remaining overlap obey the required bounds. Equation (15) allows both tests to be performed by optimizing at just one site, without computing a heat coupling.
3. In the comparison model from the preceding note, matching upper and lower bounds give $\mathcal X_d^{\mathrm{sub}}=\Theta(d/\log d)$. The model restricts the choice of trees, so it provides no counterexample to the conjecture for full optimization.

We use $\log$ for the natural logarithm and $C,c$ for positive constants independent of dimension. The symbol $\asymp$ denotes two-sided bounds up to positive constant factors.

## Model and main theorem

Let $d=2^N$ and $m=d/2$. The input consists of one qubit $A$ and the remaining system $B$, maximally entangled with a reference and the early radiation $E$, respectively. The circuit $U$ is Haar distributed. We disregard global phase and work on $SU(d)$. The decoder receives one output qubit at site $j$ and all of $E$. Given $U,j$, it maximizes the Bell fidelity $A_j$ averaged over all branches with their probability weights. It can use adaptive logical Pauli measurements, Clifford operations, stabilizer ancillas, discarding and state preparation. Postselection is forbidden.

Write $\tau=\operatorname{Tr}/d$ and $p=\sigma_a\otimes q$, where $a,i\in\{X,Y,Z\}$ and $q$ is a Pauli string on $B$. Let $P_{ji}$ denote an output Pauli. The linear representation from the preceding note is
$$
 c_{ji,p}=\tau(pU^\dagger P_{ji}U),\quad
 f_{jT}=\langle v_T,c_j\rangle,\quad h_j=4A_j-1=\max_T f_{jT}.
$$
Let $O_a^T$ denote the output Pauli pulled back by the adjoint of protocol $T$. The components of $v_T$ are $\tau[O_a^T(\sigma_i\otimes q^{\mathsf T})]$. Since $\|O_a^T\|_{\mathrm{op}}\le1$, we have $\|v_T\|^2\le3$. We use superscript $0$ for the nine components with $q=I$ and $\perp$ for all others. Two distinct coefficient vectors tie only on a Haar-null set because the score difference is a nontrivial real analytic function. Nontriviality follows from the second moment below.

$$
 H=h_1-h_2,\quad D=\|c_1\|^2-\|c_2\|^2,\quad
 \alpha_d=\frac{\mathbb E HD}{\mathbb E D^2},\quad
 V_d=\mathbb E(H-\alpha_d D)^2 .
$$
Use the unnormalized Hilbert–Schmidt metric with $\Delta\le0$ and $P_t=e^{t\Delta}$. We express gradients in a common invariant orthonormal frame. Starting from $U$, evolve the circuit for **heat time $s/d^2$** to obtain $U_s$. Write $Z=\sqrt d\,\nabla H$ and let $T_j$ be the optimal tree at site $j$.
$$
 \mathcal X_d=\int_0^{6d\log d}
 \mathbb E\big[\mathbf1_{\{T_1(U)\ne T_1(U_s)\}}
 \langle Z(U),Z(U_s)\rangle\big]\,ds .
$$

### Two nonnegative integrals

Use only site 1 and set $v(U)=v_{T_1(U)}$. For each of $\bullet=0,\perp$, define
$$
 \begin{aligned}
 K_\bullet(s)&=\mathbb E\langle v^\bullet(U),v^\bullet(U_s)\rangle
 =\|P_{s/(2d^2)}v^\bullet\|_{L^2}^2,\\
 \kappa_d&=\frac{2d^2}{d^2-1},\qquad
 R_\bullet=2\kappa_d\int_0^\infty e^{-2s/d} K_\bullet(s)\,ds,\quad
 R=R_0+R_\perp .
 \end{aligned}
$$
Individual inner products may be negative, but their average $K_\bullet$ under the heat coupling is nonnegative and nonincreasing. With $z=d c_1^0$, define
$$
 B_* =d\,\mathbb E\frac{\|v^0(U)\|^2}{1+\|z(U)\|^2}
$$
This quantity is distinct from the regression coefficient $b_d$ in the preceding note.

**Main theorem.** For sufficiently large $d$, the following bounds hold.
$$
 \boxed{|\mathcal X_d-R|+|d^3V_d-R|\le C(1+\sqrt R)} \qquad (1)
$$
$$
 \boxed{c\le R_\perp\le C\,\frac d{\log d},\qquad
 d^3V_d\asymp R_\perp+B_* .} \qquad (2)
$$
Thus the two remaining conditions for full optimization are
$$
 \boxed{V_d=\Theta(d^{-3})
 \iff R_\perp=O(1)\ \text{and}\quad
 \mathbb E\frac{\|v^0\|^2}{1+\|z\|^2}=O(d^{-1}).} \qquad (3)
$$
In particular, if $\mathcal X_d/(d/\log d)\to+\infty$, then $R_0\sim\mathcal X_d$ and $B_*\asymp\mathcal X_d$. Conversely, if $B_*=O(1)$ and $\mathcal X_d\to+\infty$, then $R_\perp\sim\mathcal X_d$. These conclusions about the source and rate of divergence are **conditional**. When $R$ is bounded, the error in (1) prevents identification of a limiting value.

## Preliminaries and results from the preceding note

The number of protocols satisfies $M_1\le132$ and $M_k\le(4^k-1)M_{k-1}^2$, so $\log M_N=O(d)$. Each score has the form
$$
 f_{jT}=\sum_i\tau(B_{Ti}U^\dagger P_{ji}U),\quad
 B_{Ti}=\sum_{a,q}v_{T,aiq}\,\sigma_a\otimes q,\quad
 \|B_{Ti}\|_{\mathrm{op}}\le3 .
$$
The last bound follows by taking the output Pauli coefficients of $O_a^T$ by partial trace, transposing and summing. The second moment and the eigenvalue of the conjugation representation give
$$
 \mathbb E c_{ji,p}c_{k i',p'}=\frac{\delta_{jk}\delta_{ii'}\delta_{pp'}}{d^2-1},
 \qquad \Delta c_{ji,p}=-2dc_{ji,p}.
$$
For a fixed protocol, $\|\nabla f\|\le C/\sqrt d$ and the matrix of derivatives in the invariant frame satisfies $\|(\partial_b\partial_a f)_{ab}\|_{\mathrm{op}}\le C/d$. Apply trace Cauchy–Schwarz with one or two insertions of unit Hilbert–Schmidt (HS) directions. In particular, $d\langle\nabla f,\nabla g\rangle$ is $C/\sqrt d$-Lipschitz.

We use the log-Sobolev constant $2/d$ on $SU(d)$ from [Meckes’s lecture notes](https://case.edu/artsci/math/esmeckes/Haar_notes.pdf). For a $K$-Lipschitz function the tail probability of a deviation from the mean is bounded by $2\exp[-dt^2/(4K^2)]$. Hence the preceding gradient inner product multiplied by $d$, after centering and maximizing its absolute value over $\exp(O(d))$ pairs of protocols, has $L^2$ norm $O(d^{-1/2})$. We also have
$$
 \|P_t F\|_q\le\|F\|_p,\qquad q-1=(p-1)e^{dt},\quad p>1 .
$$
We use the projection estimate $d^3\alpha_d^2\mathbb E D^2=O(1)$ from the preceding note. Indeed, with $J=\|c_1^0\|^2-\|c_2^0\|^2$, we have $\Delta D=-4dD+dJ$, $\mathbb E D^2=9(d^2-4)(d^2+12)/[4d^2(d^2-1)(d^2-9)]$ and $\|J\|_2=O(d^{-2})$. We can compute $D$ from $\|c_j\|^2=9/4-\sum_{a,i}\tau(X_aY_{ji}X_aY_{ji})/4$ with $X_a=\sigma_a\otimes I,\ Y_{ji}=U^\dagger P_{ji}U$. Input Pauli sign symmetry gives mean zero for $d\langle\nabla f_{jT},\nabla D\rangle$, to which the same concentration bound applies. Thus
$$
 4d\mathbb E HD=\mathbb E\langle\nabla H,\nabla D\rangle+d\mathbb E HJ
 =O(d^{-3/2}),\qquad \alpha_d=O(d^{-1/2}).
$$
Here $\|H\|_2=O(d^{-1})$ follows by exchanging sites and applying concentration. For the finite-sum calculation of $\mathbb E D^2$, see “The direct correlation term at the lowest degree” in the earlier note.

The integral of the full correlation $C_H(s)=\mathbb E\langle Z(U),Z(U_s)\rangle$ equals $d^3\mathbb EH^2$ because invariant derivatives commute with the heat semigroup. By $\|Z\|_\infty\le C$ and the spectral gap $d/2$, the tail beyond $6d\log d$ is $O(d^{-2})$. To obtain $\mathbb E h_j\ge c/\sqrt d$, measure the early radiation in the computational basis and align the sign of the $Z$ correlation in each branch. Indeed, for two orthogonal Haar columns $u_b$ and $x_b=u_b^\dagger P_{jZ}u_b$, we have $\mathbb E h_j\ge\frac12\mathbb E|x_0-x_1|$ and $\mathbb E[x_1\mid u_0]=-x_0/(d-1)$, while $(1+x_0)/2$ has distribution $\mathrm{Beta}(d/2,d/2)$. Each fixed score has mean zero, so concentration gives $\max_T\Pr(T_1=T)\le Ce^{-cd}$. Applying hypercontractivity to the indicators of the label regions gives
$$
 \Pr(T_1(U)=T_1(U_s))\le
 (\max_T\Pr(T_1=T))^{\tanh(s/(4d))}\le C e^{-c\min(s,d)} .
$$
The integral of the right-hand side over the finite interval is $O(1)$. Thus
$$
 \mathcal X_d=d^3\mathbb EH^2+O(1)=d^3 V_d+O(1). \qquad (4)
$$
This calculation alone gives no upper bound on the contribution of distinct optimal trees.

## Replacing gradients by coefficients

Below, $t$ denotes actual heat time. The argument also applies to $h_1$ at a single site, with the factor of two for the two sites removed. For a fixed vector $x=(x_1,x_2)$, define
$$
 F_x=\langle x_1,c_1\rangle-\langle x_2,c_2\rangle,\qquad
 A(U)x=\sqrt d\,\nabla F_x(U)
$$
With $\xi(U)=(v_{T_1(U)},v_{T_2(U)})$ we obtain $Z=A\xi$. The second moment and integration by parts give $\mathbb E A^*A=\kappa_d I$. This identity holds for deterministic coefficient vectors. Applying it directly to the random optimal trees would be unjustified.

### Conditional probabilities and entropy of optimal trees

Let $\ell$ label a pair of optimal trees, $x_\ell$ its coefficients and $E_\ell$ its label region. Omitting labels of zero probability, set
$$
 p_\ell(t)=P_t\mathbf1_{E_\ell},\quad
 u_t=P_t\xi=\sum_\ell p_\ell(t)x_\ell,\quad
 I(t)=\int\sum_\ell\frac{|\nabla p_\ell(t)|^2}{p_\ell(t)}\,d\mu
$$
Here $\mu$ is Haar probability measure. For $t>0$, $p_\ell$ is positive and the derivative of $\int\sum p_\ell\log p_\ell$ is $-I(t)$. Its initial value is zero and its limiting value is minus the entropy of the label distribution, so
$$
 \int_0^\infty I(t)\,dt=-\sum_\ell\mu(E_\ell)\log\mu(E_\ell)
 \le 2\log M_N\le Cd . \qquad (5)
$$
This same integral controls both errors below.

### From smoothing coefficients to smoothing gradients

Set $W_t=e^{-2dt}A u_t$ and $L_t=P_t Z$. Since $\Delta A=-2dA$,
$$
 (\partial_t-\Delta)W_t=-2e^{-2dt}B_t,\qquad
 B_t=\sum_a(\partial_a A)\partial_a u_t .
$$
For each label, the columns of $\nabla(A x_\ell)$ consist of the derivatives in directions $a$. The operator norm of this matrix is at most $C/\sqrt d$, so
$$
 |B_t|\le C d^{-1/2}\sum_\ell|\nabla p_\ell|,
 \qquad \|B_t\|_2^2\le C I(t)/d .
$$
We used $\sum p_\ell=1$. Since $W_t-L_t$ need not have mean zero, split off its constant component. On the orthogonal complement the initial difference vanishes and the kernel in the integral representation of the heat equation is bounded by $e^{-d(t-r)/2}\mathbf1_{r\le t}$. For the constant component, use $\mathbb EL_t=0$ and $\mathbb EW_\infty=0$ to integrate backward from infinity, obtaining $2\int_t^\infty e^{-2dr}\mathbb E B_r\,dr$. Its kernel is bounded by $2e^{-2d(r-t)}\mathbf1_{r\ge t}$. Both kernels have $L^1$ norm $O(d^{-1})$, so the convolution inequality and (5) give
$$
 d^2\int_0^\infty\|L_t-W_t\|_2^2\,dt\le C. \qquad (6)
$$
Passage to the initial time uses strong continuity of $P_t$ in $L^2$.

### The cost of using second moments for selected coefficients

Set $M(U)=A^*A-\kappa_d I$ and $Q=(-\Delta)^{-1}M$, taking the inverse componentwise on the mean-zero subspace. For every fixed coefficient vector $y$,
$$
 \|\nabla(x_\ell^{\mathsf T}Qy)\|_\infty
 \le C d^{-3/2}\|y\| . \qquad (7)
$$
Indeed, the nonconstant part of $x_\ell^{\mathsf T}My$ contracts the derivatives of two traces, giving a sum of normalized traces of products of commutators. On the $y$ side each matrix has HS norm at most $\sqrt d\|y\|$, and on the $x_\ell$ side the operator norms are bounded. Inserting an arbitrary unit HS direction still allows the HS inequality to be applied to the matrix from $y$ and the inserted matrix. The gradient is therefore bounded by $C\|y\|/\sqrt d$. The Ricci tensor equals $d/2$ times the metric, as follows from $\sum_a\|[E_a,X]\|_{\mathrm{HS}}^2=2d\|X\|_{\mathrm{HS}}^2$ in the curvature formula for a bi-invariant metric. Integrating the gradient contraction $e^{-dt/2}$ of the heat semigroup from Bochner’s formula gives (7).

Applying the inverse operator with $u_t$ held fixed would be incorrect. Differentiating both factors gives
$$
 \begin{aligned}
 \left|\int u_t^{\mathsf T}M u_t\,d\mu\right|
 &=\left|2\sum_{\ell,a}\int(\partial_a p_\ell)
        x_\ell^{\mathsf T}(\partial_a Q)u_t\,d\mu\right|\\
 &\le C d^{-3/2}\|u_t\|_2\sqrt{I(t)} .
 \end{aligned}
$$
The estimate (7) holds pointwise for every $y$. Changing variables to $s=2d^2t$ yields
$$
 R=2\kappa_d d^2\int_0^\infty e^{-4dt}\|u_t\|_2^2\,dt .
$$
The vector $u_t$ on the right concatenates the two sites. Since the sites have the same distribution, the expression agrees with $R$ in the main theorem. Applying Cauchy–Schwarz also in time and using (5) gives
$$
 2d^2\int_0^\infty\left|\|W_t\|_2^2-\kappa_d e^{-4dt}\|u_t\|_2^2\right|dt
 \le C\sqrt R .
$$
Hence $2d^2\int\|W_t\|_2^2\,dt\le R+C\sqrt R$. Factoring the difference of squares and using (6) gives
$$
 \boxed{\int_0^\infty\left|
 C_H(s)-2\kappa_d e^{-2s/d}\big(K_0(s)+K_\perp(s)\big)\right|ds
 \le C(1+\sqrt R).} \qquad (8)
$$
Here we used $C_H(2d^2t)=\|L_t\|_2^2$. Combining this with (4) proves (1). **The absolute value is taken on the difference of the two averaged correlations.** No samplewise absolute inner product is integrated.

## Testing direct correlations using only the original optimal tree

### Upper bound

The resolvent representation gives
$$
 R_0=2\kappa_d d^2\langle v^0,(2d-\Delta)^{-1}v^0\rangle_{L^2}.
$$
For a component $z_a$ of $z$, set $X_a^*=\nabla z_a/(2d)$. In this section $a$ indexes all nine components. We have $\operatorname{div}X_a^*=-z_a$, $\|X_a^*\|\le C/\sqrt d$ and $|X_a^* z_a|\le C$. For a smooth scalar function $g$,
$$
 \mathbb E z_a^2g^2=\mathbb E X_a^*(z_ag^2)
 \le C\mathbb E g^2+\tfrac12\mathbb E z_a^2g^2+C d^{-1}\mathbb E|\nabla g|^2 .
$$
Applying this to all components gives, for a vector-valued function $g$,
$$
 |\mathbb E\langle v^0,g\rangle|^2\le
 \frac{B_*}{d}\mathbb E[(1+\|z\|^2)\|g\|^2]
 \le C\frac{B_*}{d^2}\langle g,(2d-\Delta)g\rangle_{L^2}.
$$
Duality yields $R_0\le CB_*$.

### Reverse bound

Set $F_T=d f_{1T}$, $F=d h_1$ and $p_T=X_a^*F_T$. The uniform concentration estimate above gives
$$
 \left\|\max_T|p_T-v^0_{T,a}|\right\|_2\le C/\sqrt d,\qquad
 \|\nabla p_T\|_\infty\le C/\sqrt d .
$$
Indeed, $\mathbb E p_T=d^2 v^0_{T,a}/(d^2-1)$. Let $w=(1+z_a^2)^{-1/2}$ and write $\Phi_t$ for the flow of the vector field $wX_a^*$. Its divergence $-wz_a+X_a^*w$ is uniformly bounded, so the density of the pushforward of Haar measure is uniformly bounded for $|t|\le1$. Along the flow, $|d\log w/dt|=|X_a^* w|\le C$ and $|dp_T/dt|\le C/d$. Fix the initial optimal tree $T$ and move forward or backward according to the sign of $p_T(U)$. Then
$$
 c w(U)|p_T(U)|\le
 |F(\Phi_1U)-F(U)|+|F(\Phi_{-1}U)-F(U)|+C/d .
$$
The fixed score increases in the chosen direction up to the stated error, and one can optimize again at the endpoint. Center $F$ by its mean and take mean squares. Using the density bound and $(1+\|z\|^2)^{-1}\le w^2$, sum over the nine components to obtain
$$
 B_*\le C(1+d^3\operatorname{Var} h_1).
$$
The one-site version of (8) gives $|d^3\operatorname{Var} h_1-R/2|\le C(1+\sqrt R)$. Hence
$$
 R_0\le CB_*,\qquad B_*\le C(1+R). \qquad (9)
$$
The second estimate in (9) includes $R_\perp$. In general it does not imply $B_*\le C(1+R_0)$.

## High moments of stabilizer states

The next section uses the following lemma to treat individual measurement leaves. Let $m=2^n$ and $\operatorname{tr}_m=\operatorname{Tr}/m$.

**Lemma.** Suppose $W$ is a Hermitian matrix satisfying $\operatorname{tr}_m W^2\le1$ and $\max_q|\operatorname{tr}_m(qW)|\le m^{-1/2}$. For a uniform pure stabilizer state $s$, there exist an even integer $k\asymp\log m$ and an absolute constant $\delta>0$ such that
$$
 \big(\mathbb E_s|\langle s|W|s\rangle|^k\big)^{1/k}\le m^{-\delta}. \qquad (10)
$$

### Applying the known moment formula

By [Theorem 5.3 of Gross, Nezami and Walter](https://doi.org/10.1007/s00220-021-04118-7),
$$
 \mathbb E_s(|s\rangle\langle s|)^{\otimes k}
 =\frac{\sum_T R(T)}{m\prod_{j=0}^{k-2}(m+2^j)},\qquad
 R(T)=\left(\sum_{(x,y)\in T}|x\rangle\langle y|\right)^{\otimes n}.
$$
The tensor factors have been reordered by qubit. Here $T$ denotes a $k$-dimensional subspace of $\mathbb F_2^k\oplus\mathbb F_2^k$, unrelated to the measurement tree. Polarizing the defining quadratic form condition gives $T=T^\perp$ under the standard inner product. This is the only property we will need. Counting descriptions by bases bounds the number of terms by $2^{2k^2}$.

Vectorize $R(T)$ and $W^{\otimes k}$ and divide each by $m^{k/2}$. The first vector has norm one and the second has norm at most one. Treat each of the $k$ input-output pairs as a site. The second vector is a product across these sites. Set $r=\dim\{x+y:(x,y)\in T\}$.

### Case $r\le k/4$

Let $L=\{x+y:(x,y)\in T\}$. By self-orthogonality and dimension counting, the set of $x$ for which $(x,x)\in T$ is $L^\perp$. For one qubit expand the uniform vector on $T$ in the basis of vectorized, normalized Pauli matrices at each site. The bit-flip string $a$ is $x+y$, so $a\in L$. For the phase string $b$, the sum of characters over $L^\perp$ vanishes unless $b\in L$. Each surviving amplitude has magnitude $2^{-k}|L^\perp|=2^{-r}$.

For $n$ qubits the support has size at most $m^{2r}$ and the amplitudes have magnitude $m^{-r}$. Each amplitude of $W^{\otimes k}/m^{k/2}$ has magnitude at most $m^{-k/2}$ by hypothesis. Thus the absolute inner product is at most $m^{r-k/2}\le m^{-k/4}$.

### Case $r>k/4$

We can choose one coordinate from each pair to obtain $k$ independent coordinates on $T$. Indeed, the kernel of projection onto any $j$ pairs is a self-orthogonal subspace on the remaining $2(k-j)$ coordinates, so its dimension is at most $k-j$. Hence the coordinate functionals on those $j$ pairs span at least $j$ dimensions. Independence of representatives follows by induction. If equality holds for a nonempty proper subset, choose representatives there first, then choose the remainder in the quotient by their span. If all proper inequalities are strict, choose a nonzero coordinate from one pair. Quotienting by its direction preserves the condition on the remaining pairs.

Swapping left and right within pairs as needed, write $T=\{(x,Ox)\}$. These swaps are local and preserve $r$ and the Schmidt coefficients across bipartitions of the sites. We have $O^{\mathsf T}O=I$ and $r=\operatorname{rank}(O-I)$. Let $b$ be the largest size of an invertible submatrix $O_{I_1,I_2}$ with disjoint row and column index sets $I_1$ and $I_2$. If $b=0$, then $O$ is invertible and diagonal over the binary field, hence equals $I$. Suppose $b>0$. For distinct $i,j$ in the remaining set $J$, maximality and the Schur complement give
$$
 O_{ij}=O_{i,I_2}(O_{I_1,I_2})^{-1} O_{I_1,j}.
$$
Thus on $J\times J$ we have a diagonal matrix plus a matrix of rank at most $b$. Including the remaining rows and columns gives $\operatorname{rank}(O-D_0)\le5b$ for some diagonal matrix $D_0$. Invertibility implies that $D_0$ has at most $5b$ zero diagonal entries. Since the field is binary, $r\le10b$.

Partition the sites into $I_1$ and its complement. If the two projection dimensions are $a_1,a_2$, then $a_1\ge |I_1|+b$ and $a_2\ge k-|I_1|$. The first bound follows because even with $x_{I_1}$ fixed, varying $x_{I_2}$ allows $(Ox)_{I_1}$ to vary in $b$ dimensions. The uniform vector of a subspace has $2^{a_1+a_2-k}$ equal nonzero Schmidt coefficients. Indeed, quotient $T$ by the direct sum of its two subspaces supported entirely on one side. Each coset gives a product of uniform vectors on the two sides, and different cosets are orthogonal on both sides.

On $n$ qubits the largest Schmidt coefficient is at most $m^{-b/2}$. The absolute inner product with a product vector is therefore at most $m^{-k/80}$.

### Summing the bounds

The denominator is at least $m^k$. Since $k$ is even, the absolute moment is bounded by $2^{2k^2}m^{-k/80}$. For sufficiently large $m$ take the largest even integer at most $(\log_2 m)/320$. This proves (10) with $\delta=1/160$. We have made no attempt to optimize the constants.

## Upper bound for the integral excluding direct correlations

### Weights from a single leaf

Let $v=v_{T_1(U)}$ and fix the axes $a,i$. Each $O_a^T$ can be written as a sum of projectors onto $d$ mutually orthogonal pure stabilizer states with coefficients $0,\pm1$. Indeed, at a terminal code of rank two, split the logical Pauli into its two spectral projectors. On a rank-one preparation branch the output Pauli expectation is $0,\pm1$. These orthogonal decompositions can be chosen separately for each $a$.

Condition the state of each projector on the $\sigma_i$ eigenbasis at output $j$. For every outcome of positive probability, the state of the early radiation is a pure stabilizer state. In a Pauli measurement, replace an anticommuting generator by the measured axis and remove the qubit whose state is now fixed. Select a projector uniformly among the $d$ projectors and then an outcome according to its measurement probability. This defines weights $\mu_s(U)$ on pure stabilizer states $s$ of the early radiation, with $\sum_s\mu_s(U)=1$. Dropping the signs by taking absolute values gives, for any real coefficients $b_q$,
$$
 \left|\sum_{q\ne I}v_{aiq}(U)b_q\right|
 \le\sum_s\mu_s(U)|\langle s|W|s\rangle|,\qquad
 W=\sum_{q\ne I} b_q q^{\mathsf T}. \qquad (11)
$$
The weights $\mu_s$ are independent of $b_q$. The number $M$ of states satisfies $\log M=O(\log^2 m)$ because $n$ signed Pauli generators describe each state.

A right Clifford action on $B$ can be absorbed into a permutation of protocols by transposition onto the early radiation. Thus $\mathbb E|v_{aiq}|^2\le3/(m^2-1)$ for $q\ne I$. If there are multiple representations, average uniformly over the finite set of adjoint Paulis and stabilizer decompositions realizing the same optimal coefficients, or pull (11) back by the Clifford group and average. Transitivity on the states then gives $\mathbb E\mu_s=1/M$. The selected coefficient vector $v$ itself is unique almost everywhere.

### Decay at heat time $C_0/d$

Set $t=C_0/d$ and $u_q=P_t v_{aiq}$ for $q\ne I$. If $C_0\ge\log3$, then $\|u_q\|_4\le\|v_{aiq}\|_2\le C/m$, so
$$
 \mathbb E\sum_{|u_q|>m^{-1/2}}u_q^2
 \le m\sum_{q\ne I}\mathbb E u_q^4\le C/m .
$$
Keep the remaining terms $u'_q=u_q\mathbf1_{\{|u_q|\le m^{-1/2}\}}$. Since $\sum (u'_q)^2\le3$, the matrix $W(U)=\sum u'_q q^{\mathsf T}/\sqrt3$ satisfies the lemma’s assumptions. Fix each $U$ and apply (11) at the endpoint of the heat transition to obtain
$$
 \mathbb E\sum_q(u'_q)^2
 =\mathbb E\sum_q u'_q u_q
 \le\sqrt3\,\mathbb E_{U,s}\big[M(P_t\mu_s)(U)|\langle s|W(U)|s\rangle|\big].
$$
On the right $s$ is independent and uniform. Use Hölder exponents $k$ and $k'=k/(k-1)$. By (10) the second factor has $L^k$ norm at most $m^{-\delta}$. For the first factor, with $p=1+e^{-C_0}/(k-1)$,
$$
 \|M P_t\mu_s\|_{L^{k'}(U)}\le M\|\mu_s\|_{L^p(U)}
 \le M^{1-1/p}.
$$
This estimate is uniform in $s$ and hence holds on the product space as well. Since $\log M\le C\log^2m$ and $k\asymp\log m$, choosing a sufficiently large absolute constant $C_0$ gives $M^{1-1/p}\le m^{\delta/2}$. Summing over the nine pairs of axes yields
$$
 K_\perp(2C_0d)=\|P_{C_0/d}v^\perp\|_2^2\le C d^{-\delta/2} . \qquad (12)
$$

### Integration

The spectral representation of the heat semigroup expresses $K_\perp$ as a positive mixture of exponentials, so it is log-convex. Interpolate between $K_\perp(0)\le3$ and (12), then use monotonicity. For some $c>0$,
$$
 K_\perp(s)\le
 \begin{cases}
 C\exp(-c s\log d/d),&0\le s\le2C_0d,\\
 C d^{-\delta/2},&s>2C_0d .
 \end{cases}
$$
With the weight $e^{-2s/d}$, the first integral is $O(d/\log d)$ and the second is $O(d^{1-\delta/2})$. This proves $R_\perp=O(d/\log d)$. For fixed $s$ the first bound remains of constant order.

The argument also applies to the maximum obtained by replacing $c_1^0$ with any fixed value $y/d$. The constant term that affects selection disappears upon differentiation, and the entropy bound is unchanged. Among protocols with identical $v^\perp$ one may retain only the largest constant term. The one-site version of (8) therefore gives
$$
 \boxed{\sup_y\operatorname{Var}_U
 \max_T\{\langle v_T^\perp,c_1^\perp(U)\rangle
 +\langle v_T^0,y\rangle/d\}\le \frac C{d^2\log d}.} \qquad (13)
$$
This improves the previous bound $\log\log d/(d^2\log d)$. We do not claim that the variance bound still holds upon substituting the actual random value $d c_1^0$ for $y$.

## Lower bounds and completion of the equivalence

### The optimal tree retains components outside the direct sector

With high probability, $h_j\ge c_0/\sqrt d$. The direct term is bounded uniformly over trees by $\sqrt3\|c_j^0\|=O_{\mathbb P}(1/d)$. For $\|v_T^\perp\|\le\varepsilon$, the HS norms of the matrices bound the Lipschitz constant of the indirect score by $C\varepsilon/\sqrt d$. The probability that any such protocol has indirect score above $c_0/(2\sqrt d)$ is at most $\exp(Cd-cd/\varepsilon^2)$. Fixing a sufficiently small $\varepsilon$ gives $K_\perp(0)\ge c$.

### Uniform continuity at short times

For $Z$ we have
$$
 0\le C_H(0)-C_H(s)\le C\sqrt s \qquad (14)
$$
We recall the smoothing argument from the preceding note. Replace $h_j$ by $\beta^{-1}\log\sum_T e^{\beta f_{jT}}$ and denote the corresponding gradient by $Z_\beta$. The second derivative matrix of a fixed score in the invariant frame has operator norm $O(1/d)$ and hence HS norm $O(1)$. Smoothing the maximum adds a positive semidefinite matrix, $\beta$ times the gradient covariance. Since the Laplacian integrates to zero, the integrated trace of this matrix is $2d$ times the average of the weighted fixed scores, with $2d\,\mathbb E\max_T|f_{jT}|\le C\sqrt d$. Hence
$$
 \|Z_\beta\|_\infty\le C,\qquad \mathbb E\|\nabla Z_\beta\|_{\mathrm{HS}}\le Cd .
$$
Nonnegative Ricci curvature gives $2t\|\nabla P_t\psi\|_{\mathrm{HS}}^2\le P_t|\psi|^2-|P_t\psi|^2$. To see this, write the right-hand side as $2\int_0^t P_r\|\nabla P_{t-r}\psi\|_{\mathrm{HS}}^2\,dr$ and apply gradient contraction. Taking $\|\psi\|_\infty\le1$, integrating by parts and then integrating from $0$ to $t$ gives $\|Z_\beta-P_t Z_\beta\|_1\le C d\sqrt t$ by duality. Set $t=s/d^2$ and let $\beta\to\infty$ to obtain (14).

For the fixed differences $x_\ell-x_{\ell'}$, the maximum over all label pairs of the absolute error between $\|A(U)(x_\ell-x_{\ell'})\|^2$ and $\kappa_d\|x_\ell-x_{\ell'}\|^2$ has mean $O(d^{-1/2})$. Also,
$$
 \|(A(U_s)-A(U))x_\ell\|
 \le C\|U_s-U\|_{\mathrm{HS}}/\sqrt d
$$
holds uniformly over labels. Simply expand the difference in $U^\dagger P U$ and use the operator norm of $B_{Ti}$. The eigenvalue $d-1/d$ of the fundamental representation gives
$\mathbb E\|U_s-U\|_{\mathrm{HS}}^2=2d(1-e^{-(d-1/d)s/d^2})\le2s$. Combining these estimates with (14) gives
$$
 \mathbb E\|\xi(U_s)-\xi(U)\|^2\le C(\sqrt s+s/d+d^{-1/2}) .
$$
Thus $K_\perp(0)-K_\perp(s)=\tfrac12\mathbb E\|v^\perp(U_s)-v^\perp(U)\|^2$ is at most $K_\perp(0)/2$ on a sufficiently short fixed interval. This gives $R_\perp\ge c$.

The same uniform concentration estimate and $\mathbb E\|\xi\|^2\ge c$ imply $C_H(0)\ge c$. Furthermore, $\|\sqrt d\,\alpha_d\nabla D\|_\infty\le C/\sqrt d$, so on a fixed short interval as in (14),
$$
 \|P_{s/(2d^2)}\sqrt d\,\nabla(H-\alpha_dD)\|_2\ge c .
$$
Squaring and integrating proves $d^3V_d\ge c$. This order of argument avoids inferring a positive lower bound from the additive error in (1) alone.

### Combining the bounds

Equation (1) gives $d^3 V_d\le C(1+R)$ and $R\le C(1+d^3V_d)$. Their respective positive lower bounds imply $d^3V_d\asymp R$. Using (9) and $R_\perp\ge c$ gives $R\asymp R_\perp+B_*$. This completes the proof of (2) and (3).

## Two tests without a heat coupling

At one site set $F=d h_1$. Replacing only the direct components of the actual circuit gives
$$
 S(U,y)=\max_T\{d\langle v_T^\perp,c_1^\perp(U)\rangle
                  +\langle v_T^0,y\rangle\},\quad
 S_0(U)=S(U,0),\quad g_d(y)=\mathbb E_U S(U,y)
$$
In this section $y$ is an independent standard real Gaussian vector in nine dimensions. The following two formulas hold.
$$
 \boxed{d^3V_d\asymp d\operatorname{Var}_U S_0+B_*},\qquad
 c\le d\operatorname{Var}_U S_0\le C d/\log d . \qquad (15)
$$
$$
 \boxed{\mathcal X_d=2d\operatorname{Var}_y g_d(y)+O(d/\log d).} \qquad (16)
$$
The first term of (15) **optimizes again** after removing the direct correlations. The quantity $B_*$ uses the **original optimal tree** with direct correlations included. If the divergence is much larger than $d/\log d$, (16) gives its leading term through a deterministic mean score function of nine variables.

### Replacement by independent variables

We recall the one-site rotation from the preceding note. This flow differs from the heat semigroup. With $z=d c_1^0$ and $X_a^*=\nabla z_a/(2d)$, use
$$
 \dot U_t=\sum_a y_{t,a}X_a^*(U_t),\quad
 \dot y_t=-z(U_t),\quad (U_0,y_0)=(U,y).
$$
Its divergence with respect to the product measure is $-y\cdot z+y\cdot z=0$, so at each time the joint distribution is the product of Haar and standard Gaussian measures. The second moment and concentration in fixed coordinates give $\|K-I\|_{L^4}\le C/d$ for $K_{ab}=X_b^*z_a$. Integrating the rotation equations $\dot z=y_t+(K-I)y_t$ and $\dot y_t=-z$, we obtain, for $U_*=U_{\pi/2}$,
$$
 \|z(U_*)-y\|_{L^4}\le C/d,\qquad
 \left\|\int_0^{\pi/2}y_t\,dt-(y-z(U))\right\|_{L^4}\le C/d .
$$
Set $F_T=d f_{1T}$ and $p_{T,a}=X_a^* F_T$. The derivative bounds for fixed protocols give
$\max_{T,t\le\pi/2}\|p_T(U_t)-p_T(U)\|\le (C/d)\int_0^{\pi/2}|y_t|dt$. Also $\|\max_T\|p_T(U)-v_T^0\|\|_{L^4}\le C/\sqrt d$. Integrating $\dot F_T=p_T\cdot y_t$ and applying Hölder gives
$$
 \left\|\max_T|F_T(U_*)-F_T(U)-\langle v_T^0,y-z(U)\rangle|\right\|_{L^2}
 \le C/\sqrt d . \qquad (17)
$$
Thus $\|F(U_*)-S(U,y)\|_{L^2}\le C/\sqrt d$. If $\varepsilon(U,y)$ denotes the gap below the maximum $S(U,y)$ when choosing $T=T_1(U_*)$, then $\|\varepsilon\|_2\le C/\sqrt d$.

### Separating the variance

Equation (1) and the one-site version of (8) give $|d^3V_d-2d\operatorname{Var} F|\le C(1+\sqrt R)$. Since $R\le Cd$ and $\operatorname{Var}F\le C$, (17) and (4) imply
$$
 \mathcal X_d=2d\operatorname{Var}_{U,y}S(U,y)+O(\sqrt d).
$$
The law of total variance and the estimate $\mathbb E_y\operatorname{Var}_U S(U,y)\le C/\log d$ from (13) yield (16). Comparing standard deviations in (17) and using the positive lower bound of the preceding section also gives
$$
 d^3V_d\asymp 1+d\operatorname{Var} F
 \asymp 1+d\operatorname{Var}_{U,y} S(U,y).
$$
Now fix $U$ and set $f(y)=S(U,y)$ and $\bar f=\mathbb E_y f$. Convexity gives $0\le\bar f-f(0)\le2(\bar f-f(y))+f(2y)-\bar f$. Square and integrate over the unit ball. Since the Gaussian density ratio for $y\mapsto2y$ is bounded on that ball, we obtain
$$
 |\bar f-f(0)|^2\le C\operatorname{Var}_y f .
$$
Hence the law of total variance gives
$$
 \operatorname{Var}_{U,y} S\asymp
 \operatorname{Var}_U S_0+\mathbb E_U\operatorname{Var}_y S .
$$

### Bounding conditional variance by the slope of the actual optimal tree

For Gaussian measure in fixed dimension we have
$$
 \operatorname{Var}_y f\le C\mathbb E_y\frac{|\nabla f(y)|^2}{1+|y|^2}
$$
To verify this, set $r=|y|$, let $c_R$ be the Gaussian average on a fixed large ball and write $u=f-c_R$. Integration by parts gives
$$
 \mathbb E\left[\left(\frac{r^2-9}{1+r^2}
 +\frac{2r^2}{(1+r^2)^2}\right)u^2\right]
 =2\mathbb E\frac{u\,y\cdot\nabla u}{1+r^2}
 \le\frac14\mathbb E u^2+4\mathbb E\frac{|\nabla u|^2}{1+r^2}.
$$
The coefficient on the left is at least $1/2$ outside a large ball. Inside the ball, control $u^2$ by the Poincaré inequality on the ball, where the density ratio is bounded. This proves the claim.

The vector $b(y)=v^0_{T_1(U_*(U,y))}$ is the slope of an affine function within $\varepsilon(U,y)$ of the maximum defining $f$. Set $t(y)=1/(3\sqrt{1+r^2})$ and $F_\pm(y)=y\pm t(y)e_i$. By convexity, evaluating the affine function chosen at the shifted point back at the original point gives, almost everywhere,
$$
 \pm\partial_i f(y)\le
 \frac{f(F_\pm(y))-f(y)}{t(y)}
 \le\pm b_i(F_\pm(y))+\frac{\varepsilon(U,F_\pm(y))}{t(y)} .
$$
Since $|\partial_i t|\le1/3$ and $\big||F_\pm(y)|^2-r^2\big|\le C$, the Gaussian density ratio under the change of variables is uniformly bounded and the weights are comparable up to constants. Indeed, the derivative in the shifted coordinate is at least $2/3$ and the coordinate tends to opposite infinities at its two ends, giving global invertibility. For both signs square the positive parts, divide by $1+r^2$ and integrate. Use the gap estimate from (17) and $z(U_*)=y+O_{L^4}(1/d)$. The weight is Lipschitz and $b$ is bounded, so
$$
 d\,\mathbb E_U\operatorname{Var}_y S
 \le C d\mathbb E\frac{|b(y)|^2}{1+|y|^2}+C\le C(B_*+1).
$$
Conversely, (2) gives $B_*\le C d^3V_d$. Finally, $d\operatorname{Var} S_0\ge c$ follows from the short-time lower bound of the preceding section applied to $S_0/d$. Removing the direct terms changes the mean score by only $O(1/d)$ and preserves the derivative bounds for fixed protocols. The upper bound is precisely (13), proving (15).

## Constraints on the regression coefficient under large divergence

Return to $B_d=J-28D/(d^2+12)$ and $b_d=\mathbb E HB_d/\mathbb E B_d^2$ from the preceding note. The regression feature is $B_d$, whereas $B_*$ measures the size of the optimal tree’s coefficients. With $b_+=\max(b_d,0)$ and $\log_+x=\max(0,\log x)$, we obtain
$$
 \boxed{d^3V_d\le C\left[
 \frac d{\log d}+\frac{b_+}{(1+\log_+(d/b_+))^{3/2}}\right].} \qquad (18)
$$
Set the second term to zero when $b_+=0$. In particular, if $b_d=O(\sqrt d)$, this gives $V_d=O(1/(d^2\log d))$, which remains too weak to establish $O(d^{-3})$.

### Slope of the mean score

Let $a=\mathbb E_y[y\cdot\nabla g_d(y)]$. Perform the preceding rotation simultaneously on all 18 components at the two sites. The second moments are orthogonal across sites and each protocol’s derivatives in the other site’s directions have zero mean. Thus (17) retains its $O(d^{-1/2})$ accuracy. For independent nine-dimensional Gaussians $y_1,y_2$,
$$
 \begin{aligned}
 d H(U_*)&=S_1(U,y_1)-S_2(U,y_2)+O_{L^2}(d^{-1/2}),\\
 d^2 B_d(U_*)&=\|y_1\|^2-\|y_2\|^2+O_{L^2}(d^{-1}).
 \end{aligned}
$$
Here $S_j$ is $S$ at site $j$. Even with a common $U$, the product of $S_j$ with the centered quadratic at the other site has zero expectation. Using $\|dH\|_2\le C$ and Gaussian integration by parts yields
$$
 d^3\mathbb E HB_d=2\mathbb E_y[(\|y\|^2-9)g_d(y)]+O(d^{-1/2})
 =2a+O(d^{-1/2}).
$$
Similarly, $d^4\mathbb E B_d^2=36+O(d^{-1})$, so $a=18b_d/d+O(d^{-1/2})$.

### Convexity and Gaussian tails

The function $f=g_d-g_d(0)$ is convex and $\sqrt3$-Lipschitz. The four sign transformations from output Pauli conjugation leave $g_d$ invariant, and the transformed arguments average to zero, so $f\ge0$. Convexity gives $\mathbb E f\le a$. We prove
$$
 \operatorname{Var}g_d\le \mathbb E f^2
 \le C a/(1+\log_+(1/a))^{3/2}.
$$
If $a=0$ then $f=0$, and if $a$ is bounded below by a positive constant, the Lipschitz estimate suffices. For small $a$ let $L=\sqrt{\log(1/a)}\ge5$. Convexity applied to the average over a ball of radius one, together with the Gaussian density lower bound, gives $f(x)\le C e^{(L+1)^2/2}a$ when $\|x\|\le L$. Along each ray, $f(r\theta)$ is nondecreasing. Hence the mean square of $f(\min(r,L)\theta)$ is at most $C e^{(L+1)^2/2}a^2\le Ca/L^3$.

For $r\ge L$ set $h(r)=f(r\theta)-f(L\theta)$ and write $p(r)=c r^8 e^{-r^2/2}$ for the radial density. By $-p'\ge(L/2)p$, $0\le h'\le\sqrt3$ and $h(L)=0$, two integrations by parts give
$$
 \int_L^\infty h^2p\,dr\le\frac{4\sqrt3}{L}\int_L^\infty h p\,dr
 \le\frac{8\sqrt3}{L^3}\int_L^\infty r h' p\,dr .
$$
Averaging over directions bounds the final expression by $Ca/L^3$. This proves the variance estimate. Substitute $a\le C(b_+/d+d^{-1/2})$ and, when $b_+\le\sqrt d$, absorb $O(\sqrt d)$ into $O(d/\log d)$. Combining with (4) and (16) gives (18).

## Why the comparison model has a definite divergence rate

Only in this section do we use the restricted family from the end of the preceding note. First measure $Z$ at output $j$ and retain both branches.

- On the $+$ branch, perform adaptive Pauli measurements on all the early radiation down to rank one. Assign eigenstates of $+X,-X$ to half the outcomes each. Optimize the measurements and the assignment.
- On the $-$ branch, measure one nonidentity Pauli on the early radiation and return an eigenstate of $\pm Z$ according to the outcome. Optimize the axis and sign.

Let $Y_j=U^\dagger P_{jZ}U$ and let $B$ be the signed observable on the $+$ branch. Transposition can be absorbed into the choice. Both branches are traceless on the early radiation side, so $v_T^0=0$. The score is
$$
 h_j^{\mathrm{sub}}=\tfrac12(F_j+M_{j,Z}/d),\quad
 F_j=\max_B\tau[(X\otimes B)Y_j],\quad
 M_{j,a}=\max_{q\ne I}|\operatorname{Tr}[(\sigma_a\otimes q)Y_j]|.
$$
This protocol family is closed under Cliffords on the early radiation, and the logarithm of its size is $\Theta(d)$. The mean of $F_j$ is $\Theta(d^{-1/2})$. For the lower bound, pair the outcomes of a fixed basis and choose opposite signs within each pair. Before sign selection each pair’s score has variance $4/[d(d^2-1)]$ and fourth moment $O(d^{-6})$ by the Lipschitz estimate for bounded-rank matrices. Hence the mean absolute value is $\Omega(d^{-3/2})$ per pair and we can sum over $d/4$ pairs. The upper bound follows by concentration. Equations (4) and (13) also apply to this family, giving
$$
 V_d^{\mathrm{sub}}\le C/(d^2\log d),\qquad
 \mathcal X_d^{\mathrm{sub}}\le C d/\log d .
$$

### A maximum that cannot be eliminated

Rotate the input $A$ by 90 degrees around the $X$ axis. This preserves $F_j,D,J$ and takes $M_{j,Z}$ to $M_{j,Y}$. Haar invariance and the triangle inequality give, for any predictor $\phi$,
$$
 \mathbb E(H^{\mathrm{sub}}-\phi(D,J))^2
 \ge\frac1{16d^2}
 \mathbb E(M_{1,Z}-M_{2,Z}-M_{1,Y}+M_{2,Y})^2 .
$$
To identify the leading part of this lower bound, let $p=m^2-1$ and define $2p\Pr(G>u_p)=1$ with $G$ a standard real Gaussian. Then $u_p^2\sim4\log d$. By the Gaussian comparison in the preceding note, the four maxima above, normalized as $u_p(M-u_p)$, converge jointly to four independent standard Gumbel variables.

Indeed, write $x_\alpha$ for all $4p$ traces before taking absolute values. By concentration and the second moment, $K_{\alpha\gamma}=\langle\nabla x_\alpha,\nabla x_\gamma\rangle/(2d)$ satisfies $\mathbb E\max_{\alpha,\gamma}|K_{\alpha\gamma}-\delta_{\alpha\gamma}|\le C\sqrt{\log d}/d$. Interpolate with an independent standard Gaussian vector $g$ using $\sqrt t\,x+\sqrt{1-t}\,g$. Using $\Delta x_\alpha=-2d x_\alpha$ and integrating by parts on both sides, we bound the comparison error for a smooth test function $\psi$ by
$$
 \frac12\mathbb E\max_{\alpha,\gamma}|K_{\alpha\gamma}-\delta_{\alpha\gamma}|
 \ \sup_w\sum_{\alpha,\gamma}|\partial_\alpha\partial_\gamma\psi(w)|
$$
Smooth each maximum using log-sum-exp over $2p$ signed inputs with inverse temperature $\beta=(\log d)^2$. The gradient of the smoothed maximum has 1-norm at most one, and the sum of the absolute Hessian entries is at most $2\beta$. Applying a fixed test function with bounded first and second derivatives to the four normalized quantities gives $O(u_p^2+u_p\beta)$ for the second factor above. Hence both the comparison error and the smoothing error $O(u_p\log(2p)/\beta)$ vanish. For independent Gaussians, joint convergence follows from $2p\Pr(G>u_p+x/u_p)\to e^{-x}$.

The Gumbel variance is $\pi^2/6$. Truncating the square, passing to the limit and then raising the cutoff gives
$$
 \liminf_{d\to\infty}d^2\log d\,\inf_\phi
 \mathbb E(H^{\mathrm{sub}}-\phi(D,J))^2\ge\frac{\pi^2}{96}.
$$
Thus in this model
$$
 \boxed{V_d^{\mathrm{sub}}=\Theta(1/(d^2\log d)),\qquad
 \mathcal X_d^{\mathrm{sub}}=\Theta(d/\log d).}
$$
Selecting the largest absolute value among $m^2-1$ Pauli correlations on a single branch suffices for this divergence. The fluctuations of the $+$ branch could also contribute at the same order.

### Scope of the comparison for full optimization

Restoring all measurement trees can increase the score on each circuit, but neither its variance nor the mean square of the site difference has the same monotonicity. In fact, the probability of using exactly the $-$ branch above in the full search is exponentially small. After the $Z$ measurement, one can measure the early radiation completely on that branch and choose the output $Z$ sign independently for each outcome. This alone gives mean branch score $\Omega(d^{-1/2})$ because each outcome’s score has variance $\Theta(d^{-3})$ and fourth moment $O(d^{-6})$. A branch with a single fixed Pauli and sign, on the other hand, has mean zero. Both Lipschitz constants are $O(d^{-1/2})$, so concentration even after accounting for the $2p$ choices bounds the probability by $Ce^{-cd}$. Thus the source of divergence in the comparison model cannot be carried over directly to the original model.

## What remains to be proved

For $R_\perp$ under full optimization, a gap remains between the current $d/\log d$ upper bound and a positive lower bound. The question is how much overlap persists between the coefficients of different optimal trees beyond the short interval that gives the positive lower bound. For $B_*$, the variance bound (13) with fixed direct correlations alone does not establish that the coefficients of the actual optimal tree are small.

By (3), constant upper bounds on both quantities would prove $\Theta(d^{-3})$. If either tends to infinity, $\mathcal X_d$ diverges to positive infinity, and (1) gives $\mathcal X_d\sim d^3 V_d\sim R$. If one only has an unbounded subsequence, the asymptotic equivalence must itself be read along subsequences tending to infinity. The results here leave these alternatives unresolved for full optimization.

## Conclusions

Let $d=2^N$, $H=4(A_1-A_2)$ and $D=Q_1-Q_2$. We take expectations of differences between two sites in the same Haar circuit.

$$
\alpha_d=\frac{\mathbb E[HD]}{\mathbb E[D^2]},\qquad
\widehat H=\alpha_d D,\qquad V_d=\mathbb E(H-\widehat H)^2 .
$$

**We establish the bounds $c d^{-3}\le V_d\le C d^{-2}$.**
In particular, the lower limit of $d^3 V_d$ is positive. An upper bound of $O(d^{-3})$ would immediately yield $\Theta(d^{-3})$. Any finite limit of the scaled residual must be positive. Improving the upper bound to $O(d^{-3})$, proving convergence and determining the limit all remain open here.

In fact, the lower bound holds for arbitrary nonlinear predictors using $D$ and all 18 direct correlations at the two sites. A single regression coefficient for the sum of squared direct correlations determines whether fluctuations persist at the $d^{-2}$ scale. We prove both statements and isolate components that could decay more slowly than $d^{-3}$.

## What we measure

The input consists of a one-qubit message $A$ and an interior $B$ with $N-1$ qubits. Prepare maximally entangled pairs across the reference $R$ and $A$, and across the early radiation $E$ and $B$. Apply $U\sim{\mathrm{Haar}}(U(d))$ to $AB$, where $d=2^N$. The observer receives **one output qubit $D_j$ and all $N-1$ qubits of the early radiation $E$**. There are $N$ candidate output sites and $2N$ qubits in the entire pure state.

For each circuit $U$ and candidate $j$, choose a protocol $T$ before measuring. The protocol may start with any multiqubit Pauli measurement and choose subsequent Pauli measurements according to outcomes. It can apply Clifford operations, process classical information, discard qubits and prepare stabilizer states. We retain every outcome and maximize the probability that the decoded qubit and reference project onto the target Bell state.

$$
A_j(U)=\max_T\sum_s p(s\mid U,j,T)
  \langle\Phi^+|\rho_{R\widehat A\mid s,U,j,T}|\Phi^+\rangle.
$$

This quantity is the entanglement fidelity. There is no postselection or shot noise. A measurement outcome cannot change operations that preceded its branch. General non-Clifford gates and arbitrary quantum channels lie outside the scope of this analysis.

$$
\bar A=N^{-1}\sum_j A_j,\qquad
s_A(U)^2=N^{-1}\sum_j(A_j-\bar A)^2,\qquad
S_A^2=\mathbb E_U s_A(U)^2=\frac{N-1}{2N}\mathbb E_U(A_1-A_2)^2.
$$

The last equality follows by summing squared differences over all pairs and using the symmetry of the Haar distribution under permutation of outputs. We do not assume independence across sites. The denominator within each circuit is $N$.

### Counting protocols and expressing the score as a linear functional

With $r$ logical qubits left, we can absorb a Clifford operation into the next Pauli measurement. A measurement in the previously measured stabilizer group has a deterministic outcome. If a measurement $P$ anticommutes with a stabilizer $S$, then on the $S=+1$ code space it amounts to choosing one of the Clifford operations $(I\pm PS)/\sqrt2$ with equal probability. We can adopt whichever of the two continuations does at least as well as their average. We can also treat stabilizer ancillas as known stabilizers. Measuring and retaining both outcomes implements discarding. It therefore suffices to consider independent logical Paulis as new measurements. With one logical qubit left we can use one of 24 rotations, or one of three measurements with six possible state preparations for each of the two outcomes. An upper bound $M_r$ on the number of protocols satisfies

$$
 M_1=132,\quad M_r=(4^r-1)M_{r-1}^2,\quad
 \log M_N\le \kappa d,\qquad \kappa=\tfrac12\log132+3\log2.
$$

Write $\tau=\operatorname{Tr}/d$ and $Y_{ji}=U^\dagger P_{ji}U$, where $P_{ji}$ is Pauli $i=X,Y,Z$ at output $j$. Let $p$ run over Pauli strings that act nontrivially on the input $A$. Set $c_{ji,p}=\tau(pY_{ji})$. We absorb signs from transposing $Y$ into the coefficients $v_T$.

$$
 h_j=4A_j-1=\max_T f_{jT},\qquad
 f_{jT}=\langle v_T,c_j\rangle=\sum_i\tau(B_{Ti}Y_{ji}).
$$

Indeed, pull back the output Pauli $\sigma_a$ by the adjoint of the decoding channel to obtain $O_a=T^\dagger(\sigma_a)$. Expanding $O_a=I\otimes K_{a0}+\sum_i\sigma_i\otimes K_{ai}$ gives $B_{Ti}=\sum_a\sigma_a\otimes K_{ai}^{\mathsf T}$ by the Bell-pair transpose identity and $\tau(p)=0$. The adjoint is unital and completely positive, so $\|O_a\|_{\mathrm{op}}\le1$. Taking partial traces and using orthogonality of the Pauli expansion gives

$$
 \|B_{Ti}\|_{\mathrm{op}}\le3,\qquad b_T^2=\|v_T\|^2=\sum_i\tau(B_{Ti}^2)\le3 .
$$

By the second Haar moment, the coordinates of $c$ have mean zero, are pairwise uncorrelated, and each have variance $1/(d^2-1)$. This also follows from irreducibility of the conjugation representation on traceless matrices and the normalization of each $Y$. Joint independence does not follow.

From here on we write a Pauli string as $p=\sigma_a\otimes q$. Denote the nine direct correlations with $q=I_B$ by $c_j^0$ and the rest by $c_j^\perp$. Split the coefficients into $v_T^0,v_T^\perp$ in the same way.

## The direct correlations at the lowest degree

Set $Q_j=\|c_j\|^2,\ J_j=\|c_j^0\|^2,\ J=J_1-J_2$ and $X_a=\sigma_a\otimes I_B$. Projecting away the identity component on $A$ and using Pauli orthogonality gives

$$
 Q_j=\frac94-\frac14\sum_{i,a}\tau(X_aY_{ji}X_aY_{ji}),\qquad
 J_j=\sum_{i,a}\tau(X_aY_{ji})^2 .
$$

The following three identities hold exactly for $d\ge4$.

$$
 q_d=\mathbb E D^2=\frac{9(d^2-4)(d^2+12)}{4d^2(d^2-1)(d^2-9)},\qquad
 \mathbb E DJ=\frac{28q_d}{d^2+12},\quad
 \mathbb E J^2=\frac{16q_d}{d^2}.
$$

We use the [Collins–Śniady formula for unitary integration](https://arxiv.org/abs/math-ph/0402073). Set $\pi=(12)(34)$. For a permutation $\sigma$ form the ordered product of the four Paulis $(P_i,P_i,P'_a,P'_a)$ along each cycle. Multiply the unnormalized traces of these cycle products and sum over $i,a$ to obtain $t_s(\sigma)$. Take $s=1$ for the same site and $s=0$ for distinct sites. A fixed point gives zero. The value for $\pi$ is $9d^2$, and the other double transpositions give $3sd^2$. For a 4-cycle the value is $(9-12s)d$ if the two types alternate and $9d$ otherwise.

Let $W$ be the inverse of $[d^{\#\mathrm{cycles}(\sigma^{-1}\eta)}]_{\sigma,\eta\in S_4}$ and define

$$
 L(x,\gamma)=2x\sum_{\sigma,\eta\in S_4}W_{\sigma\eta}
 [t_1(\sigma)-t_0(\sigma)]t_1(\eta\gamma)
$$

The single trace in $Q$ connects the two corresponding factors by a transposition. The product of traces in $J$ leaves them separate. The three moments above are therefore $L(1/(16d^2),\pi)$, $L(-1/(4d^3),(12))$ and $L(1/d^4,e)$ in that order. We used `sectors.py` to simplify this finite sum symbolically and verify both the three identities and the following formula.

$$
 B_d=J-\frac{28}{d^2+12}D,\quad
 u_d=\mathbb E B_d^2=
 \frac{36(d^2-16)(d^2-4)}{d^4(d^2-1)(d^2+12)}\sim\frac{36}{d^4}.
$$

At $d=4$ we have $B_d=0$. For $d\ge8$ write $b_d=\mathbb E[H B_d]/u_d$. The symbol $B_d$ is distinct from the interior system $B$. Orthogonal projection onto the two directions gives

$$
 \boxed{V_d=b_d^2 u_d+\mathbb E L_d^2},\qquad
 L_d=H-\alpha_d D-b_d B_d .
$$

### Why this exhausts the possibilities at this degree

Consider the space of global-phase-invariant polynomials of degree at most two in each of $U,\bar U$. Using $U^\dagger U=I$, lower degrees can also be expressed at bidegree $(2,2)$. On the left, $h_j$ is invariant under Cliffords on output $j$ and all unitaries on the remaining outputs. On the right it is invariant under independent Cliffords on $A$ and $B$. These actions can be absorbed into the decoder or disappear in the partial trace over unobserved outputs. The orthogonal projection onto this space inherits the invariance.

On two copies of each local system, the commutant of the Clifford group consists of linear combinations of the identity and the swap. Pauli conjugation signs leave only tensor products of a Pauli with itself. Transitivity of the Clifford action on nonidentity Paulis makes their coefficients equal. Averaging on the left and right thus yields linear combinations of the following traces with local swaps $F_S,F_T$.
$\operatorname{Tr}[F_S U^{\otimes2} F_T (U^\dagger)^{\otimes2}]$
The trace is constant if either swap is the identity or the full swap. Replacing both subsets by their complements also leaves the trace unchanged. Thus there are at most two nonconstant directions. Both $Q_j,J_j$ belong to this space, and the Gram matrix of their differences is positive definite for $d\ge8$, so they are independent modulo constants. Site exchange gives common coefficients, hence the projection of $H$ lies in the span of $D,J$. Equivalently, $L_d$ is orthogonal to all polynomials up to this degree.

The direct term alone decays more slowly than the $d^{-3}$ bound precisely when $b_d/\sqrt d$ is unbounded. For example, if $|b_d|\asymp d^\gamma$, this term is $\Theta(d^{2\gamma-4})$. If $b_d=O(\sqrt d)$ and the full residual fails to be $O(d^{-3})$, the cause must lie in $L_d$.

## A lower bound on the residual itself

**Theorem 1.** Let $W=(D,c_1^0,c_2^0)$. There is a constant $c>0$, independent of $d$ and of the predictor, such that for sufficiently large $d$,

$$
 \boxed{\inf_g\ \mathbb E[H-g(W)]^2\ge c d^{-3}} .
$$

The infimum runs over all measurable functions. Thus both $V_d$ and $\mathbb E L_d^2$ are $\Omega(d^{-3})$. The key is to integrate by parts in directions that vary $H$ while preserving $W$. A lower bound on $\mathbb E H^2$ alone cannot establish the claim.

### Estimates on the group

Remove the global phase and work on $SU(d)$ with the unnormalized Hilbert–Schmidt metric. Let $\Delta$ be the nonpositive Laplacian and set $\Gamma(f,g)=\langle\nabla f,\nabla g\rangle$. The logarithmic Sobolev constant $2/d$ bounds the two-sided probability of a deviation of size $t$ for a $K$-Lipschitz function by $2\exp[-dt^2/(4K^2)]$ and its variance by $2K^2/d$. See [Theorems 3.5, 3.8 and 3.9 of Meckes's lecture notes](https://www.math.ias.edu/files/wam/Haar_notes-revised.pdf). The normalized Choi vector is a rearrangement of $\operatorname{vec}(U)/\sqrt d$, and a fixed protocol's fidelity is the expectation of an effect. Trace distance gives a $1/\sqrt d$-Lipschitz bound for $A_j$ even after maximization. Consequently $V_d\le\mathbb E H^2=O(d^{-2})$.

Each $f_{jT}$ and each $W_a$ is a sum of a bounded number of normalized traces of products of matrices of uniformly bounded operator norm. The lengths of the products are also bounded. Differentiate in a direction of unit Hilbert–Schmidt norm, insert one or two matrices and use the trace Cauchy–Schwarz inequality to obtain

$$
 \|\nabla f\|_\infty\le C/\sqrt d,\qquad
 \|\nabla^2 f\|_{\mathrm{op},\infty}\le C/d .
$$

The second estimate follows by differentiating twice along a unit-speed geodesic. Hence $d\,\Gamma(f,g)$ is $O(d^{-1/2})$-Lipschitz. For a deviation of fixed size the probability is at most $\exp[-\Omega(d^2)]$, so the difference from the mean converges in probability to zero uniformly over $\exp[O(d)]$ pairs of protocols.

By the conjugation representation on traceless matrices, $\Delta c=-2dc,\ \Delta f_{jT}=-2df_{jT}$. Explicitly, for an orthonormal basis $K_l$ of $\mathfrak u(d)$, use $\sum_l K_l Z K_l=-\operatorname{Tr}(Z)I$ in the double commutator. The central direction contributes zero. We also have $\Gamma(c,c)=2[1-\tau(pYpY)]/d$. Removing terms with identity on $A$ from the sum of conjugations by all Paulis gives $\sum_p pYp=-(d^2/4)\sum_a\tau(X_aY)X_a$. It follows that

$$
 \Delta D=-4dD+dJ,\qquad \Delta J=-4dJ+16D/d .
$$

Hence $\mathbb E|\Delta W_a|=O(1)$. We also obtain

$$
 d\,\mathbb E\Gamma(D,D)=4d^2q_d-d^2\mathbb E DJ\longrightarrow9.
$$

By the second moment and integration by parts, the matrix of $d\,\mathbb E\Gamma$ between direct correlations is $2d^2 I_{18}/(d^2-1)$. Mixed terms of $D$ with any $f_{jT}$ or direct correlation have mean zero. Averaging over Pauli conjugations of input $A$ leaves $D$ invariant and annihilates each linear term.

### Optimal trees retain a gradient beyond direct correlations

The mean of $h_j$ is $\Theta(d^{-1/2})$. For the upper bound, counting protocols and applying concentration gives $\mathbb E\max_T|f_{jT}|=O(d^{-1/2})$. For the lower bound, measure all early radiation in the $Z$ basis. In each branch choose a rotation aligning the sign of the $Z$ correlation while keeping the sum over the other two axes nonnegative. Let $z_b=u_b^\dagger P_{jZ}u_b$ for the two Haar orthonormal columns $u_0,u_1$ in each branch. Then

$$
 \mathbb E h_j\ge\tfrac12\mathbb E|z_0-z_1|
 \ge\frac{d}{2(d-1)}\mathbb E|z_0|\ge c_1/\sqrt d .
$$

Here $\mathbb E[z_1\mid u_0]=-z_0/(d-1)$. As a ratio of sums of squared absolute values of independent complex Gaussians, $(1+z_0)/2$ follows $\mathrm{Beta}(d/2,d/2)$. The second and fourth moments of $z_0$ are $1/(d+1),3/[(d+1)(d+3)]$. The final inequality uses Hölder's inequality.

With high probability $h_j\ge c_1/(2\sqrt d)$. A common upper bound for the direct term over all protocols is $\sqrt3\|c_j^0\|=O_{\mathbb P}(1/d)$. The Hilbert–Schmidt norm of the commutator bounds the Lipschitz constant of the indirect term by $2\sqrt3\|v_T^\perp\|/\sqrt d$. Even summed over all protocols satisfying $\|v_T^\perp\|\le\varepsilon$, the probability that their indirect term exceeds $c_1/(4\sqrt d)$ is at most $\exp[O(d)-c_2d/\varepsilon^2]$. Fixing $\varepsilon>0$ small enough, the probability that the optimal protocol at each of the two sites has $\|v_T^\perp\|$ exceeding $\varepsilon$ tends to one.

### Differentiation that preserves the direct correlations and the difference of squared norms

Let $P$ be the map with 19 columns $\nabla W_a$, set $K=dP^*P$ and define

$$
 M=\det(K)I-dP\operatorname{adj}(K)P^*
$$

For nonsingular $K$, the operator $M$ is $\det K$ times an orthogonal projection in the tangent space. Its polynomial form remains smooth even for singular $K$, with $M\ge0,\ MP=0$. We have $\|M\|_{\mathrm{op}}\le C$, and $K$ converges in probability to $\operatorname{diag}(9,2I_{18})$.

For the difference $F=f_{1T}-f_{2T'}$ of a fixed pair of protocols, the mean of $d\,\Gamma(F,F)$ is $2d^2(\|v_T\|^2+\|v_{T'}\|^2)/(d^2-1)$. The mean of $dP^*\nabla F$ is $2d^2(0,v_T^0,-v_{T'}^0)/(d^2-1)$. The uniform concentration above and the Schur complement give, uniformly over all pairs of protocols,

$$
 d\langle\nabla F,M\nabla F\rangle
 =\det(K)\big[2(\|v_T^\perp\|^2+\|v_{T'}^\perp\|^2)+o_{\mathbb P}(1)\big].
$$

Distinct real analytic functions tie on a set of measure zero. Identical functions can be grouped together. Substituting the optimal protocols yields, for some $a>0$,

$$
 \Pr\{d\langle\nabla H,M\nabla H\rangle\ge a\}\to1 .
$$

### Integration by parts at the kinks of the maximum

Let $h_{j,\beta}=\beta^{-1}\log\sum_T e^{\beta f_{jT}}$, $H_\beta=h_{1,\beta}-h_{2,\beta}$ and $X=M\nabla H_\beta$. Then

$$
 \mathbb E|\operatorname{div}X|\le C\sqrt d
$$

uniformly in $\beta>0$. This follows from three estimates.

1. The Hessian of each $h_{j,\beta}$ is a weighted average of the fixed-protocol Hessians plus a positive semidefinite matrix, namely $\beta$ times the gradient covariance. Since $\int\Delta h_{j,\beta}=0$, the integral of the trace of the second matrix equals $2d$ times the integral of the weighted average score, at most $2d\,\mathbb E\max_T|f_{jT}|=O(\sqrt d)$. The same order applies to the contraction with $M$.
2. For the contraction of a fixed-protocol Hessian with the identity part of $M$, use $\Delta f=-2df$. The remaining correction has rank at most 19 and bounded operator norm. The Hessian operator norm therefore gives $O(1/d)$.
3. For derivatives of $M$ itself, each component of $\nabla\det K$ and $\nabla\operatorname{adj} K$ is $O(d^{-1/2})$. The divergence of $d\,\nabla W_a\otimes\nabla W_b$ is $d[(\Delta W_a)\nabla W_b+\nabla^2 W_b\,\nabla W_a]$. Using $\|\nabla H_\beta\|\le C/\sqrt d$ and $\mathbb E|\Delta W_a|=O(1)$ bounds the integral of the absolute value of all these terms by $O(1)$.

For smooth $g$ and $\psi_t(x)=\max(-t,\min(t,x))$, integrate $\psi_t(H_\beta-g(W))$ by parts against $X$. Since $Xg(W)=0$, the derivatives of $g$ disappear. Approximate the clipping function by smooth functions and let $\beta\to\infty$ with $d$ fixed. Fatou's lemma on the open interval gives

$$
 \mathbb E\big[\mathbf 1_{\{|H-g(W)|<t\}}\langle\nabla H,M\nabla H\rangle\big]
 \le C t\sqrt d .
$$

Measurable $g$ can be approximated in probability by smooth functions under the law of $W$. First expand the threshold to $t+\delta$, then let $\delta\downarrow0$. This gives

$$
 \Pr\{|H-g(W)|<t\}\le o(1)+C' t d^{3/2}
$$

uniformly over all predictors. Take $t=c_3d^{-3/2}$ with $c_3$ sufficiently small. The right side is then at most $1/2$, so the mean squared error is at least $t^2/2$. This proves Theorem 1. The argument rules out excessive concentration near small errors. An upper bound would require a separate estimate for the probability of large errors.

## A criterion for persistence at the slowest scale $d^{-2}$

**Theorem 2.** For the regression coefficient $b_d$ defined above,

$$
 \boxed{V_d=o(d^{-2})\quad\Longleftrightarrow\quad b_d=o(d)}.
$$

This criterion cannot distinguish intermediate rates below $d^{-2}$. For example, $d^{-5/2}$ and $d^{-3}\log d$ are both compatible with the left side. The proof separates the finite-dimensional direct correlations from the remaining fluctuations.

### An auxiliary function that fixes the nine direct correlations

Fix a site and suppress its index. For $z=d c^0$ and $y\in\mathbb R^9$, set

$$
 h_y(U)=\max_T\{v_T^0\cdot y/d+\langle v_T^\perp,c^\perp(U)\rangle\}.
$$

The subscript $y$ denotes a fixed argument. The actual score is $h_{z(U)}(U)$. The auxiliary function serves only in the proof, with the same full search over measurement trees as before. We first show that

$$
 \sup_y\operatorname{Var}h_y
 \le \frac C{d^2}\,\frac{\log\log d}{\log d}
 \qquad(\text{for sufficiently large }d)
 \qquad (1)
$$

The function $h_y$ is invariant under right multiplication by Cliffords on $B$ and is uniformly $C/\sqrt d$-Lipschitz in $U$.

#### Low eigenvalues on the group

Take a real function $F$ with the same invariance, normalized by $\|F\|_2=1$ and supported in the spectral band $0<\lambda\le k d$ of $-\Delta$, where $1\le k\ll d$. Put $G=(-\Delta)^{-1}F$. Then $\mathbb E\|\nabla G\|^2\le C/d$. Represent the gradient for right variations $U\exp(tK)$ by a skew-Hermitian matrix $K_G$. The matrix $Z_i=[Y_i,K_G]$ is Hermitian and satisfies

$$
 \mathbb E\tau(Z_i^2)\le C/d^2,\qquad
 w_{iaq}=\tau((\sigma_a\otimes q)Z_i)=\Gamma(c_{i,\,\sigma_a\otimes q},G).
$$

Right Clifford invariance makes $Z_i$ transform by conjugation on $B$. For fixed $i,a$, Pauli signs give orthogonality of the $w_{iaq}$ for distinct $q\ne I$, and Clifford transitivity makes their second moments equal. Parseval's identity in the Pauli basis and the count $d^2/4-1$ of nonidentity $q$ yield
$\mathbb E w_{iaq}^2\le C/d^4$.

Here the distinction between the number of protocols and the **number of possibilities for a single leaf** matters. Each protocol's coefficient vector is a sum of at most $d$ leaf vectors $v_\ell$. Each leaf is a logical rotation on a rank-two stabilizer code or a rank-one projection followed by state preparation. The adjoint image of each Pauli at a leaf has rank at most two and operator norm at most one. The sum of squared Pauli coefficients gives $\|v_\ell\|^2\le6/d$. The projections already account for probabilities. Each code can be specified by at most $N$ signed generators and a bounded number of logical Paulis. The total number of distinct leaves is therefore at most $\exp[O(N^2)]=\exp[O(\log^2 d)]$.

Put $X_\ell=\langle v_\ell^\perp,w^\perp\rangle$. Orthogonality across $q$ and the nine choices of $(i,a)$ give $\|X_\ell\|_2\le C d^{-5/2}$. To obtain a uniform bound over the leaves we next estimate the $p$-norm.

#### Eigenvalues and higher moments

Global-phase-invariant functions involve only representations of $U(d)$ with highest weights $\mu_1\ge\cdots\ge\mu_d$ satisfying $\sum_i\mu_i=0$. In the unnormalized Hilbert–Schmidt metric the eigenvalue is

$$
 \lambda(\mu)=\sum_i\mu_i^2+\sum_{i<j}(\mu_i-\mu_j).
$$

Indeed, apply the Casimir $\sum_{i,j}E_{ij}E_{ji}$ to a highest-weight vector and commute the upper triangular generators to the right. If the positive entries sum to $m$, then $\lambda\ge dm$. The differences between the positive, negative and zero groups alone sum to $(d+r)m$, where $r$ counts zeros. Hence $m\le k$. The tensor product of highest-weight vectors for the positive and negative partitions realizes this representation inside $U^{\otimes m}\otimes\bar U^{\otimes m}$. Explicitly, for each column of each partition, take the exterior product of as many initial basis vectors as its length, using the last basis vectors for the dual, then take their tensor product. By the Peter–Weyl expansion and preservation of the coefficient space of each representation under right derivatives, $X_\ell$ is a sum of matrix coefficients of degree at most $k+1$ on each side. Conversely, this degree gives $\lambda\le 2(k+1)d+2(k+1)^2\le Ckd$.

Applying the logarithmic Sobolev inequality to the heat semigroup gives $\|e^{t\Delta}Z\|_p\le\|Z\|_2$ for $p\ge2,\ t=\log(p-1)/d$. Indeed, write $p(s)=1+e^{ds}$ and $u=e^{s\Delta}Z$. The derivative of $\log\|u\|_{p(s)}$ has the same sign as

$$
 p'(s)\operatorname{Ent}(|u|^p)
 -4(p-1)\int|\nabla |u|^{p/2}|^2
$$

The coefficient on the right of the logarithmic Sobolev inequality is $4/d$, making this expression nonpositive. Apply the estimate on the finite spectral band with $Z=e^{-t\Delta}X_\ell$ to obtain

$$
 \|X_\ell\|_p\le (p-1)^{Ck}\|X_\ell\|_2 .
$$

#### Completing the variance estimate

Choose $p=\max(2,\lceil\log^2 d\rceil)$. The number of leaves raised to the power $1/p$ stays bounded. We can differentiate the maximizing protocol almost everywhere, hence

$$
 |\mathbb E h_y F|=|\mathbb E\Gamma(h_y,G)|
 \le d\,\mathbb E\max_\ell|X_\ell|
 \le C d^{-3/2}(\log d)^{C'k}.
$$

For $F$ we may take the normalized nonconstant low-frequency projection of $h_y$. The projection preserves right Clifford invariance. The squared norm in the high band is at most $\mathbb E\|\nabla h_y\|^2/(kd)\le C/(kd^2)$. Taking $k=\lfloor c\log d/\log\log d\rfloor$ with $c>0$ sufficiently small puts the squared norm in the low band within the same bound, proving (1).

### Restoring the random direct correlations

The function $g_d(y)=d(\mathbb E h_y-\mathbb E h_0)$ is convex and $\sqrt3$-Lipschitz with $g_d(0)=0$. It is invariant under the four sign transformations induced by output Pauli conjugation. These transformations average to zero, so $g_d\ge0$. As a function of $y$, $d(h_y-\mathbb E h_y)$ has Lipschitz constant at most $2\sqrt3$. On a ball of fixed radius take a finite $\varepsilon$-net and apply (1) at each point. The supremum over the ball then tends to zero in $L^2$. Outside the ball use the deviation at $y=0$ plus $2\sqrt3\|z\|$ as a bound. Each component of $z$ has mean zero and is $O(\sqrt d)$-Lipschitz, so moments of every fixed order are uniformly bounded. Without assuming independence of $z$ and $U$ we thus obtain

$$
 dH=g_d(z_1)-g_d(z_2)+o_{L^2}(1),\qquad z_j=d c_j^0 .
$$

The pair $(z_1,z_2)$ converges jointly to two independent standard nine-dimensional Gaussian vectors. Indeed, let $Z$ denote the combined 18 variables. From $\Delta Z_i=-2dZ_i$ and integration by parts,

$$
 \mathbb E[Z_i\phi(Z)]
 =\sum_l\mathbb E\!\left[\frac{\Gamma(Z_i,Z_l)}{2d}\partial_l\phi(Z)\right].
$$

Gradient concentration from Theorem 1 shows that the coefficient inside the expectation converges to $\delta_{il}$ in $L^2$. At a subsequential limit, choosing $\phi(x)=e^{it\cdot x}$ shows that the characteristic function satisfies the differential equation of the standard Gaussian. The family $g_d$ is relatively compact in the topology of local uniform convergence and grows at most linearly. From any subsequence we can thus choose a further locally uniformly convergent subsequence. The uniform moment bounds then justify Gaussian replacement in the expectations involving $g_d$ below.

### Bounding the projection coefficient and proving Theorem 2

We show $\alpha_d=O(d^{-1/2})$ independently of asymptotics for the expected maximum. Each $d\Gamma(f_{jT},D)$ has mean zero and is $C/\sqrt d$-Lipschitz, so the expected maximum absolute value over all protocols is $O(d^{-1/2})$. Hence

$$
 4d\,\mathbb E HD=\mathbb E\Gamma(H,D)+d\,\mathbb E HJ
 =O(d^{-3/2})+O(d^{-2}).
$$

Since $q_d\asymp d^{-2}$ this gives the required bound. Thus $d\,\widehat H=o_{L^2}(1)$. We also have $d^2 B_d=\|z_1\|^2-\|z_2\|^2+o_{L^2}(1)$. For a standard nine-dimensional Gaussian $G_9$ we obtain

$$
 d^2 V_d=2\operatorname{Var}g_d(G_9)+o(1),\qquad
 \frac{36b_d}{d}=2\mathbb E[g_d(G_9)(\|G_9\|^2-9)]+o(1).
$$

Here $b_d=O(d)$ follows from projection and $u_d\sim36/d^4$. Gaussian integration by parts and convexity give

$$
 \mathbb E[g_d(G_9)(\|G_9\|^2-9)]
 =\mathbb E[G_9\cdot\nabla g_d(G_9)]\ge\mathbb E g_d(G_9)\ge0 .
$$

If $b_d=o(d)$, then $g_d(G_9)$ tends to zero in $L^1$, and uniform linear growth gives convergence to zero in $L^2$ as well. The converse follows from $V_d\ge b_d^2u_d$. This proves Theorem 2. Furthermore the first-order Hermite component of $g_d$ vanishes by Pauli sign symmetry. Expanding by Gaussian degree gives $2\operatorname{Var}g_d\le \mathbb E\|\nabla g_d\|^2\le3$, and therefore $\limsup d^2V_d\le3$.

Combining Theorem 1 with the present comparison gives the following bounds on the minimum mean squared error allowing arbitrary nonlinear corrections based on direct correlations.

$$
 c d^{-3}\le\inf_f\mathbb E[H-f(W)]^2=o(d^{-2})
$$

For the upper estimate take $f(W)=[g_d(z_1)-g_d(z_2)]/d$. Allowing this correction changes the target from the original error of linear projection onto $D$ alone.

**Limit of the comparison.** The error we can guarantee for $d^2V_d$ is $o(1)$. The required $O(1/d)$ remains out of reach. Even assuming $b_d=O(\sqrt d)$, the argument above cannot establish boundedness of $d^3V_d$.

### A short lower bound proof for linear projection alone

For the original linear projection problem, the lower bound can be proved without constructing the projection matrix of Theorem 1. Set $r=H-\alpha_dD$. The bound $\alpha_d=O(d^{-1/2})$ already proved gives $\|\nabla(\alpha_dD)\|_\infty=O(d^{-1})$. Meanwhile the lower bound on the norm of an optimal protocol and uniform concentration give $\|\nabla H\|\ge c/\sqrt d$ with high probability. Thus $\|\nabla r\|^2\ge c'/d$ also holds with high probability. For the smoothed function $r_\beta=H_\beta-\alpha_dD$ we have $\mathbb E|\Delta r_\beta|\le C\sqrt d$. Integration by parts with a clipping function gives

$$
 \frac{c'}d\big(\Pr(|r|<t)-o(1)\big)
 \le\mathbb E[\mathbf1_{\{|r|<t\}}\|\nabla r\|^2]\le Ct\sqrt d .
$$

Taking $t$ to be a sufficiently small constant times $d^{-3/2}$ ensures $|r|\ge t$ with probability at least one half. This proof also dispenses with the estimate for fixed direct correlations from Theorem 2.

## What remains to prove convergence of $d^3 V_d$

### A term describing changes in the optimal measurement tree

The smoothing argument in Theorem 1 isolates a term present only when maximizing over measurement trees. In the sense of distributions,

$$
 (\Delta+2d)h_j=\nu_j,\qquad \nu_j\ge0,\qquad
 \int d\nu_j=2d\,\mathbb E h_j .
$$

For the smoothed function, the right side is the sum of $\beta$ times the trace of the gradient covariance and $2d/\beta$ times the entropy of the protocol weights. The latter term vanishes as $\beta\to\infty$ for fixed $d$. Since the left side converges in the sense of distributions, the limit is a positive measure. On any open set where one of the distinct linear scores uniquely wins, $\Delta f=-2df$. Thus the measure is supported on ties among optimal protocols. At a regular surface where two scores intersect transversely, the density is the norm of the difference of the gradients on the two sides. The argument also accommodates intersections of higher multiplicity.

Among global-phase-invariant functions, take a real orthonormal eigenbasis $\phi_\ell$ with eigenvalues $\lambda_\ell$ for the subspace orthogonal to polynomials of degree at most two on each side. On this subspace $\lambda_\ell>2d$. Indeed, the components with $m\le2$ in the highest-weight argument above belong to the polynomial space, while $m\ge3$ gives $\lambda_\ell\ge3d$. The definitions and integration by parts give

$$
 \mathbb E L_d^2=
 \sum_\ell
 \frac{\left|\int\phi_\ell\,d(\nu_1-\nu_2)\right|^2}{(\lambda_\ell-2d)^2}.
$$

Thus the remainder after removing terms through degree two is determined by the difference between site measures on the boundaries where the optimal protocol changes. These boundaries can contribute to the residual even though a tie there has probability zero. The bound $O(\sqrt d)$ on the total mass of each measure alone yields no upper bound for this sum of squares.

### Components that could slow the decay and conditions for convergence

Write $L_{d,\lambda}$ for the component with eigenvalue $\lambda>0$ of $-\Delta$ in $L_d$ after subtracting the projection through degree two. Since $\Delta$ preserves the space of degree at most two, subtracting the orthogonal projection cannot increase the integrated squared gradient. Thus

$$
 \sum_\lambda\lambda\|L_{d,\lambda}\|_2^2
 \le\mathbb E\|\nabla H\|^2\le64/d .
$$

Together with Theorem 1 this yields, for any fixed $\eta>0$,

$$
 c\le d^3\mathbb E L_d^2,\qquad
 d^3\sum_{\lambda\ge\eta d^2}\|L_{d,\lambda}\|_2^2\le64/\eta .
$$

Any contribution decaying more slowly than $d^{-3}$ must therefore arise from growth of the direct-correlation coefficient $b_d$ or accumulation of components of $L_d$ with small $\lambda/d^2$. In particular, eigenvalues $\lambda$ at least $d^2$ cannot alone cause divergence. These eigenvalues measure how quickly functions vary on the group as the circuit changes. They have no interpretation here as physical frequencies of the radiation.

Furthermore, with $P_t=e^{t\Delta}$, define

$$
 C_d(s)=d\,\mathbb E\Gamma(L_d,P_{s/d^2}L_d)
 =d\sum_\lambda\lambda e^{-s\lambda/d^2}\|L_{d,\lambda}\|_2^2 .
$$

This function is nonnegative and nonincreasing with $C_d(0)\le64$. Termwise integration gives the exact identity

$$
 \boxed{d^3V_d=
 36\,\frac{(d^2-16)(d^2-4)}{(d^2-1)(d^2+12)}
 \left(\frac{b_d}{\sqrt d}\right)^2
 +\int_0^\infty C_d(s)\,ds .}
$$

The desired upper bound therefore holds if and only if $b_d=O(\sqrt d)$ and the integrals are uniformly bounded. For example, if $b_d/\sqrt d\to b$, $C_d(s)\to C(s)$ almost everywhere and $\lim_{T\to\infty}\limsup_{d\to\infty}\int_T^\infty C_d(s)\,ds=0$, then

$$
 d^3V_d\longrightarrow36 b^2+\int_0^\infty C(s)\,ds>0 .
$$

This is a sufficient condition. Neither boundedness of $C_d(0)$ nor convergence at fixed $s$ controls the tail integral. Gaussian comparison for the expected maximum also leaves this tail uncontrolled.

Even an upper bound by itself would leave convergence of the scaled residual open. For example, the positive sequence $d^{-3}[2+(-1)^N]$ satisfies both bounds and oscillates after normalization. This sequence illustrates the logical distinction. It implies no observed oscillation in this model.

## Circuit data and finite-size slopes

![Residual after full optimization on a logarithmic scale, with its normalized values. R in the figure denotes an estimate of V in the text.](residual_en.png)

| $N$ | Circuits | $\widehat V$ | $d^3\widehat V$ | Scaled 95% interval |
|---:|---:|---:|---:|---:|
| 2 | 50,000 | 0.05135749 | 3.2869 | [3.247, 3.328] |
| 3 | 50,000 | 0.01300424 | 6.6582 | [6.594, 6.722] |
| 4 | 20,000 | 0.002220133 | 9.0937 | [8.979, 9.208] |
| 5 | 1,250 | 0.0002906289 | 9.5233 | [9.120, 9.939] |
| 6 | 4 | 2.771085e-05 | 7.2642 | Pilot |

Allowing only for rounding during storage, the normalized residual for the four six-output circuits lies in [6.798, 7.746]. This numerical error range takes the input correlations as given and excludes population sampling uncertainty.

For $N=2,3,4,5$ we reanalyzed existing full-search samples. The $N=5$ sample includes 250 circuits from an independent series. At $N=6$ we used consecutive independent Haar draws with seed 26617001 and searched the same set of protocols at every output. The analysis excludes controls that optimize only the last few measurements. The $N=6$ table includes 16-bit rounding and has few circuits, so we excluded it from the regression. This analysis contains no full-search estimates at $N\ge7$.

### Regression and checks

For each circuit $i$, write $x_i,y_i,z_i$ for the averages of $H^2,HD,D^2$ over all $\binom N2$ site pairs. By site-pair symmetry, each population mean equals the corresponding mean for two fixed sites. Use a single coefficient $\widehat\alpha=\bar y/\bar z$ for each size.

$$
 \widehat V=\bar x-\bar y^2/\bar z,\qquad
 \widehat\rho^2=\frac{\bar y^2}{\bar x\bar z},\qquad
 d^3\widehat V=\frac{32N}{N-1}d^3\widehat S_A^2(1-\widehat\rho^2).
$$

In particular, square `scaled_residual` from the earlier table and multiply by $32N/(N-1)$. The mean squared residual and the standard deviation across sites are different regression targets.

For each $N$ we resampled entire circuits with replacement and re-estimated the projection coefficient in each replicate. We used the 2.5th and 97.5th percentiles of 10,000 replicates. We fitted $\ln\widehat V=a+sN$ by equally weighted least squares with an intercept. Intervals reflect sampling variation at the specified finite sizes. They exclude extrapolation error and have no multiple-comparison adjustment.

| Range | Natural-log slope | 95% interval |
|---|---:|---:|
| 2–5 | −1.72913 | [−1.74268, −1.71576] |
| 3–5 | −1.90049 | [−1.92274, −1.87860] |
| 2 → 3 | −1.37354 | [−1.38943, −1.35803] |
| 3 → 4 | −1.76771 | [−1.78374, −1.75167] |
| 4 → 5 | −2.03328 | [−2.07865, −1.98870] |

The reference is $-3\ln 2=-2.07944$. In the last interval it lies just below the lower endpoint. This difference over a finite range does not constitute a test rejecting the asymptotic exponent. The main base-2 slope is $-2.4946$.

Estimating the coefficient on the same sample biases the residual downward. Repeatedly fitting the coefficient with one circuit left out and evaluating on that held-out circuit gives a slope of $-1.72902$. With $M$ circuits and the formula for $q_d$ proved above, products across independent circuits yield the bias-corrected estimator

$$
 \widehat V_{\mathrm{U}}=\bar x-
 \frac{(\sum_i y_i)^2-\sum_i y_i^2}{M(M-1)q_d}
$$

Its slope is $-1.73320$. Unbiasedness of the latter estimator assumes exact fidelities. We recomputed $Q$ from seeds for every circuit and compared it with the stored values.

### Why the decay looks slow at finite sizes

$$
 \ln\widehat V=-3N\ln2+\ln(d^3\bar x)+\ln(1-\widehat\rho^2).
$$

From $N=2$ through 5 the slope decomposes as $-2.07944-0.14325+0.49357=-1.72913$. The fraction explained by the projection fell from 85.2% to 33.3%. Although $d^3\bar x$ decreased, the rise in the fraction assigned to the residual more than offset it.

| $N$ | $\widehat b_d/\sqrt d$ | Direct term times $d^3$ | Share of residual | Remainder times $d^3$ |
|---:|---:|---:|---:|---:|
| 2 | Degenerate | 0 | 0% | 3.287 |
| 3 | 0.1995 | 0.859 | 12.91% | 5.799 |
| 4 | 0.2170 | 1.490 | 16.38% | 7.604 |
| 5 | 0.2168 | 1.636 | 17.18% | 7.887 |

We orthogonalized $J$ against $D$ within the sample before refitting, so the two terms sum to the full residual in the sample as well. The coefficients at $N=4,5$ look similar. This establishes neither boundedness nor convergence of $b_d/\sqrt d$. At $N=5$, 82.8% of the residual still lies outside this quadratic explanation.

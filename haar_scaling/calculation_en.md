# How fast does variation across output sites shrink under adaptive decoding?

**The asymptotic scaling of the fully optimized decoder remains open.** We can isolate a component of order $2^{-3N/2}$ that survives optimization. The calculations below leave open whether the remaining variance is at most of order $2^{-3N}$.

> For full optimization, $c\,2^{-3N/2}\le S_A\le1/(2\sqrt{2^N(2^N-1)})$ for sufficiently large $N$. If we prescribe the initial measurements and optimize only the last $k$ qubits, then $S_k\sim\sigma_k\,2^{-N}$ for fixed $k$. Both observers use all the early radiation.

![Orange shows optimization over the full measurement tree. Teal shows optimization over the final three qubits. The dashed line shows the conjecture with coefficient 0.60.](results/Haar_scaling_en.png)

## Results and interpretation

### Full optimization

We added 250 independent circuits at $N=5$ to the original 121,000 circuits for the full search. At $N=6$ we used a compressed representation to evaluate all six sites on two independent circuits. We report these two circuits as a pilot because both the numerical precision and the sample size differ from the earlier runs.

| $N$ | Independent circuits | $S_A$ | 95% interval | $2^{3N/2}S_A$ |
|---:|---:|---:|---:|---:|
| 2 | 50,000 | 0.073575 | 0.073169 to 0.073979 | 0.5886 |
| 3 | 50,000 | 0.026769 | 0.026637 to 0.026898 | 0.6057 |
| 4 | 20,000 | 0.0094968 | 0.0094384 to 0.0095548 | 0.6078 |
| 5 | 1,250 | 0.0032999 | 0.003233 to 0.0033689 | 0.5973 |
| 6 | 2 | 0.00099924 | — | 0.5116 |

Regressing $\ln S_A$ on $N$ for $N=2,3,4,5$ gives a slope of **-1.03496 [-1.04134, -1.02842]**. The 95% interval includes the conjectured value $-1.5\ln 2=-1.03972$. Excluding $N=2$ gives -1.04668 [-1.05707, -1.03600]. Including the pilot gives an equally weighted slope of -1.06915 over $N=2$ through 6. This estimate depends heavily on the two pilot circuits.

Write $C_N=2^{3N/2}S_A$. The 95% interval for $C_3-C_2$ is [0.0127, 0.0215]. This casts doubt on the hypothesis of a single coefficient across all sizes, including small ones. Whether the coefficient converges for large $N$ is a separate question.

The two values of $s_A$ at $N=6$ are 0.00096622 and 0.0010312. A bootstrap with just two circuits poorly represents population uncertainty, so we omit the usual bootstrap interval. For each leaf we evaluated the Walsh sums in single precision. We rounded each maximum to an unsigned 16-bit integer in units of $1/16384$ and rounded branch averages upward. After removing a common shift, the error in the fidelity at each site is bounded by

$$
 \frac7{16\cdot16384}+
 24\max |c|\big[(1+2^{-24})^{10}-1\big]\le 4.11\times10^{-5}.
$$

The input values of the signed Pauli correlations use double precision. Subtracting the mean is an orthogonal projection and cannot increase the norm. The same bound therefore applies to $S_A$. This bound covers numerical error alone. The accompanying `summary.json` gives a tighter estimate using the observed $\max|c|$.

**Uncertainty from two circuits.** A conservative, distribution-free 95% range is **[0.00045257, 0.0078743]**. It is wide. Let $s_1,s_2$ be the true within-circuit standard deviations, $s_i^{\mathrm{num}}$ their numerical estimates, and $l_i=\max(0,s_i^{\mathrm{num}}-4.11\times10^{-5})$. Independence gives $\mathbb E[s_1^2s_2^2]=S_A^4$. By Markov's inequality, the probability that $0.05^{1/4}\sqrt{l_1 l_2}$ exceeds $S_A$ is at most 5%. The deterministic bound in Theorem 1 supplies the upper endpoint. This construction differs from the intervals for the other samples.

### Comparing four larger sizes

The forecasts for the full search use the earlier coefficient $0.60$. The control optimizes the measurement tree only on the last three qubits. It first measures the first $N-3$ of the $N-1$ early radiation qubits in the $Z$ basis. For every outcome it processes the two remaining early radiation qubits jointly with one output qubit.

| $N$ | Full forecast | Full estimate | Control circuits | Control $S_3$ | Control 95% interval |
|---:|---:|---:|---:|---:|---:|
| 6 | 0.0011719 | 0.00099924 (pilot) | 3,000 | 0.0028494 | 0.0028179 to 0.0028816 |
| 8 | 0.00014648 | Unmeasured | 600 | 0.00067914 | 0.00066483 to 0.00069361 |
| 10 | 1.8311e-05 | Unmeasured | 240 | 0.00016452 | 0.00015964 to 0.00016961 |
| 12 | 2.2888e-06 | Unmeasured | 64 | 3.9815e-05 | 3.7447e-05 to 4.2114e-05 |

When one logical qubit remains, the full search has $2^{N-1}\prod_{i=0}^{N-2}(4^{N-i}-1)/(2^{N-1-i}-1)$ signed stabilizer spaces. To obtain this count, divide the number of ordered choices of independent commuting generators by the number of bases for a given space, then assign signs. At the four sizes above this gives approximately $3.31\times10^9,\ 1.78\times10^{15},\ 1.50\times10^{22},\ 2.01\times10^{30}$ spaces per site. The last three sizes are out of reach for this enumeration method, so **there is no four-point slope for full optimization**. This count places no lower bound on the cost of alternative algorithms.

### Controls with prescribed initial measurements

We varied the number $k$ of qubits left for full optimization and used the same Haar circuits for each $k$. For each value of $k$ we estimated the limiting coefficient $\sigma_k$ of Theorem 3 by Monte Carlo integration with 250,000 independent standard Gaussian inputs.

| $k$ | Slope of $\ln S_k$ [95% interval] | Slope of $\log_2 S_k$ | $\sigma_k$ | Standard error |
|---:|---:|---:|---:|---:|
| 1 | -0.69259 [-0.69999, -0.68560] | -0.99920 | 0.23264 | 0.00035923 |
| 2 | -0.69993 [-0.70759, -0.69237] | -1.00979 | 0.20409 | 0.00030775 |
| 3 | -0.71148 [-0.72086, -0.70267] | -1.02645 | 0.17047 | 0.00025299 |

All slopes use $N=6,8,10,12$. Finite-size corrections can shift the four-point slope away from its limit $-\ln 2=-0.69315$. For $k=3$ the 95% regression interval excludes this limit. The asymptotic estimate in the next table, $\sqrt{1-1/N}\,\sigma_3/d$, is an approximation at finite $N$.

| $N$ | Measured $S_3$ | Asymptotic estimate | Independent finite-size Haar range |
|---:|---:|---:|---:|
| 6 | 0.0028494 | 0.0024316 | 0.0026594 to 0.0028698 |
| 8 | 0.00067914 | 0.0006229 | 0.0006667 to 0.00068466 |
| 10 | 0.00016452 | 0.00015793 | 0.00016458 to 0.00016681 |
| 12 | 3.9815e-05 | 3.9848e-05 | 4.069e-05 to 4.1107e-05 |

The rightmost column includes the uncertainty in both endpoints estimated from 60,000 subsamples at each size. For $k=3$ all four ranges overlap the 95% intervals from direct computation. For $k=1,N=12$ in the accompanying data, the lower endpoint of the direct interval slightly exceeds the upper endpoint of the separate calculation ($5.65$ versus $5.59$ in units of $10^{-5}$). The intervals have pointwise coverage. Simultaneous coverage across all $k$ and $N$ is unverified.

### Checking the component that survives full optimization

Let $Q_j$ be the sum of squares of Pauli correlations involving the input message and let $D=Q_1-Q_2$. We subtract the site means of $Q_j$ and $A_j$ within each circuit, then square the pooled correlation to obtain $\rho^2$. This is the fraction of the variance of the difference explained by linear projection along $Q$. The last two columns give the standard deviations of the components multiplied by $d^{3/2}$. The sum of their squares equals the total scaled variance.

| $N$ | Theoretical $\mathbb E D^2$ | Observed | $\rho^2$ | Projection | Residual |
|---:|---:|---:|---:|---:|---:|
| 2 | 0.45 | 0.44905 | 85.2% | 0.5432 | 0.2266 |
| 3 | 0.046266 | 0.046257 | 62.2% | 0.4777 | 0.3724 |
| 4 | 0.0094241 | 0.0094295 | 42.3% | 0.3953 | 0.4617 |
| 5 | 0.0022361 | 0.0022425 | 33.3% | 0.3446 | 0.4879 |

At small $N$ the relative sizes of the projection and the residual change even when the total coefficient varies little. Extending the exponent of the projection to the total requires a further argument.

### Uncertainty and reproduction

We fit logarithms by equally weighted least squares with an intercept. At each size we resampled entire circuits with replacement. For each replicate we recomputed the root mean square of the standard deviations and the slope. The intervals use the 2.5th and 97.5th percentiles of 10,000 replicates. They reflect finite circuit sampling alone and exclude uncertainty from extrapolation or changes of model. We count neither measurement outcomes nor output sites as additional independent samples.

We generated Haar unitaries by QR factorization of standard complex Gaussian matrices with diagonal phase correction. This requires no assumption that finite-depth all-to-all circuits have the Haar distribution. For the controls at $N=10,12$ we used single precision for QR and matrix products, then double precision for optimization and aggregation. Recomputing the first circuit at each size in double precision gave maximum differences of $4.94\times10^{-10}$ and $9.78\times10^{-11}$, respectively, in the standard deviation across sites. These checks give no error guarantee for the other circuits. At small sizes we also checked against direct projection of orthonormal columns. The reproduction archive includes the numerical data, source code and audit records.

## What we measure

The input consists of a one-qubit message $A$ and an interior $B$ with $N-1$ qubits. Prepare maximally entangled pairs across the reference $R$ and $A$, and across the early radiation $E$ and $B$. Apply $U\sim{\mathrm{Haar}}(U(d))$ to $AB$, where $d=2^N$. The observer receives **one output qubit $D_j$ and all $N-1$ qubits of the early radiation $E$**. There are $N$ candidate output sites and $2N$ qubits in the entire pure state.

For each circuit $U$ and candidate $j$, choose a protocol $T$ before measuring. The protocol can choose later measurements based on previous outcomes, apply Clifford operations, process classical information, discard qubits and prepare stabilizer states. We retain every outcome and maximize the probability that the decoded qubit and reference project onto the target Bell state.

$$
A_j(U)=\max_T\sum_s p(s\mid U,j,T)
  \langle\Phi^+|\rho_{R\widehat A\mid s,U,j,T}|\Phi^+\rangle.
$$

This quantity is the entanglement fidelity. There is no postselection or shot noise. A measurement outcome cannot change operations that preceded its branch. Extending the optimization to arbitrary quantum channels would require a new argument for our lower bound.

$$
\bar A=N^{-1}\sum_j A_j,\qquad
s_A(U)^2=N^{-1}\sum_j(A_j-\bar A)^2,\qquad
S_A^2=\mathbb E_U s_A(U)^2=\frac{N-1}{2N}\mathbb E_U(A_1-A_2)^2.
$$

The last equality follows by summing squared differences over all pairs and using the symmetry of the Haar distribution under permutation of outputs. We do not assume independence across sites. The denominator within each circuit is $N$. The data tables also report $\mathbb E s_A$ for comparison.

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

## Bounds for full optimization

**Theorem 1.** For the measurement trees above, there is a constant $c_0>0$ such that, for sufficiently large $N$,

$$
 c_0 d^{-3/2}\ \le S_A\ \le \frac{1}{2\sqrt{d(d-1)}}.
$$

The upper bound holds for $N\ge2$. We derive the result here for this model. The cited references supply the tools, including concentration on groups and invariant integration.

### Upper bound

The normalized Choi vector of $U$ is a rearrangement of $\mathrm{vec}(U)/\sqrt d$. For a fixed protocol the fidelity is the expectation of an effect $0\le M\le I$. The trace distance between pure states therefore gives $|A_j(U)-A_j(V)|\le\|U-V\|_{\mathrm{HS}}/\sqrt d$, since maximizing preserves the Lipschitz bound. Global phase invariance lets us integrate over $SU(d)$ with its unnormalized Hilbert–Schmidt metric. The Poincaré inequality from Ricci curvature $d/2$ alone yields $S_A^2=\operatorname{Var}A_1-\operatorname{Var}\bar A\le 2/d^2$.

In addition, left multiplication by any output Pauli string leaves $A_j$ unchanged. The decoder can undo its action at $j$ as the first step, and the partial trace removes its action elsewhere. This eliminates the adjoint component of the harmonic expansion on the group, because the only traceless matrix invariant under conjugation by every Pauli string is zero.

Explicitly, the highest weights $\lambda_1\ge\cdots\ge\lambda_d$ of $U(d)$ are integers with $\sum_i\lambda_i=0$ by phase invariance. For this metric, the eigenvalue of $-\Delta$ is

$$
 \sum_i\lambda_i^2+\sum_{i<j}(\lambda_i-\lambda_j)
 =\sum_i\lambda_i^2+2\sum_{i=1}^{d-1}\sum_{j\le i}\lambda_j.
$$

To see this, apply the Casimir $\sum_{ij}E_{ij}E_{ji}$ to a highest-weight vector and commute the upper triangular generators to the right. If the positive entries sum to 1, the representation is the adjoint. If they sum to at least 2, the sum of squares is at least 4. The first and last partial sums in the formula are each at least 1, and all the interior partial sums are at least 2 since the entries form a nonincreasing integer sequence. Thus every remaining nonconstant eigenvalue is at least $4(d-1)$. The Peter–Weyl expansion and $\|\nabla A_j\|^2\le1/d$ yield the claim.

### A short proof of the lower bound

Let $m=\mathbb E h_j$. Each fixed protocol has mean-zero score. For an $L$-Lipschitz function, Haar concentration gives $\Pr(F-\mathbb EF>x)\le\exp[-dx^2/(4L^2)]$. The number of protocols and the Lipschitz constant $4/\sqrt d$ of $f$ imply $m=O(d^{-1/2})$. For the converse, consider measuring all early radiation in the $Z$ basis and choosing a rotation for each outcome. For the two Haar orthonormal columns $u_0,u_1$ in a branch, write $z_b=u_b^\dagger P_{jZ}u_b$. We can align the sign of the $Z$ correlation while keeping the sum over the other two axes nonnegative, so

$$
 m\ge\tfrac12\mathbb E|z_0-z_1|\ge \frac{d}{2(d-1)}\mathbb E|z_0|=\Omega(d^{-1/2}).
$$

Here we used $\mathbb E[z_1\mid u_0]=-z_0/(d-1)$ and $(1+z_0)/2\sim{\mathrm{Beta}}(d/2,d/2)$. The final order follows from $\mathbb E z_0^2=1/(d+1)$, $\mathbb E z_0^4=3/[(d+1)(d+3)]$ and Hölder's inequality.

Set $H=h_1-h_2$. Each $f=f_{jT}$ obeys $\Delta f=-2df$ in the adjoint representation. We also have $\operatorname{Lip}(f)\le 2\sqrt3\, b_T/\sqrt d$. For a sufficiently small constant $\epsilon>0$, the probability that every $f$ with $b_T\le\epsilon$ lies below $m/2$ tends to one. Also $h_j\ge m/2$ with high probability. Both statements follow from the concentration inequality above. The first requires a union bound over at most $e^{\kappa d}$ protocols.

For two fixed protocols write $g=f_{1T}-f_{2T'}$. The second moment and integration by parts yield

$$
 \mathbb E[d\|\nabla g\|^2]=\frac{2d^2}{d^2-1}(b_T^2+b_{T'}^2).
$$

The bounds $\|\nabla g\|=O(d^{-1/2})$ and $\|\nabla^2g\|_{\mathrm{op}}=O(d^{-1})$ hold uniformly over protocols. For the latter, take the second derivative in a direction of unit Hilbert–Schmidt norm and apply the trace Cauchy–Schwarz inequality to the two inserted matrices. Thus the quantity inside the expectation is $O(d^{-1/2})$-Lipschitz. The probability of a deviation of fixed size is $\exp[-\Omega(d^2)]$, which still vanishes after summing over all pairs of protocols. Hence for some $a>0$ we have $\|\nabla H\|^2\ge a/d$ with high probability. Distinct real analytic functions tie on a set of measure zero, and identical functions can be grouped together.

To handle the kinks of the maximum, approximate $h_j$ by $\beta^{-1}\log\sum_T\exp(\beta f_{jT})$. Its Laplacian is the weighted average of the $\Delta f_{jT}$ plus a nonnegative gradient variance term. As $\beta\to\infty$, in the sense of distributions,

$$
 \Delta h_j=-2dh_j+\nu_j,\qquad \nu_j\ge0,\qquad \nu_j(SU(d))=2dm
$$

Let $\psi_t(x)=\max(-t,\min(t,x))$. Integrating by parts using smooth approximations gives

$$
 \mathbb E[\mathbf1_{\{|H|<t\}}\|\nabla H\|^2]
 \le t\{2d\,\mathbb E|H|+4dm\}=O(t\sqrt d).
$$

Here $h_j\ge0$. For fixed $d$ the approximations converge uniformly, and the gradients converge almost everywhere and are uniformly bounded. Consequently,

$$
 \Pr(|H|<t)\le o(1)+Ctd^{3/2}.
$$

Taking $t=c\,d^{-3/2}$ with $c$ sufficiently small bounds the right-hand side by $1/2$. Thus $\mathbb E H^2=\Omega(d^{-3})$. The lower bound follows from $S_A^2=(N-1)\mathbb E H^2/(32N)$. This argument rules out differences that are too small. It leaves the probabilities of larger differences uncontrolled.

## Isolating the component with exponent $3/2$

Define the sum of squares of the available Pauli correlations at each site, and the two differences, by

$$
 Q_j=\sum_{i,p}c_{ji,p}^2,\qquad D=Q_1-Q_2,\qquad H=4(A_1-A_2)
$$

Computing $Q_j$ requires no fidelity maximization. Write $\widehat H=(\mathbb E HD/\mathbb E D^2)D$ for the $L^2$ projection of $H$ onto $D$.

**Theorem 2.** Let $G$ have independent standard normal entries on the $9d^2/4$ active coordinates, and let $w_N=\mathbb E\max_T\langle v_T,G\rangle$. Then $m_*=\lim_N w_N/\sqrt d$ exists, is finite and positive, and satisfies

$$
 \sqrt d\,\mathbb E h_1\to m_*,
 \qquad d^3S_A^2=\frac{m_*^2}{288}+o(1)+
 \frac{N-1}{32N}d^3\,\mathbb E(H-\widehat H)^2 .
$$

Thus **the component that depends linearly on the total squared correlation has exponent exactly $3/2$**. The necessary and sufficient condition for the full $\Theta$ bound is a mean squared residual of order $O(d^{-3})$. Asymptotic proportionality additionally requires a finite limit for $d^3\mathbb E(H-\widehat H)^2$. The following steps establish the decomposition.

### Finite-size Haar predictions

Let $X_b$ denote the three Paulis on input $A$. The orthogonal projection $\Pi$ that removes the identity component on $A$ is $\Pi Y=(3Y-\sum_b X_bYX_b)/4$. Hence

$$
 Q_j=\sum_i\tau[(\Pi Y_{ji})^2]=
 \frac94-\frac14\sum_{i,b}\tau(X_b Y_{ji}X_b Y_{ji}).
$$

The second and fourth Haar moments yield the following rational functions for $d\ge4$.

$$
 \mathbb E Q_j=\frac{9d^2}{4(d^2-1)},\qquad
 \mathbb E D^2=\frac{9(d^2-4)(d^2+12)}{4d^2(d^2-1)(d^2-9)}
       \sim\frac9{4d^2}.
$$

Here is a way to verify the calculation. Set $\pi=(12)(34)$. For a permutation $\alpha$ form the ordered product of the four Paulis $(P_i,P_i,P'_a,P'_a)$ along each cycle. Multiply the unnormalized traces of these cycle products and sum over $i,a$ to obtain $t_s(\alpha)$. Take $s=1$ for the same site and $s=0$ for distinct sites. A fixed point gives zero. The value for $\pi$ is $9d^2$, and the other double transpositions give $3sd^2$. For a 4-cycle the value is $(9-12s)d$ if the two types alternate and $9d$ otherwise. Only the anticommutation signs of the Paulis enter. Let $W_{\alpha\beta}$ be the inverse of $[d^{\#\mathrm{cycles}(\alpha^{-1}\beta)}]_{\alpha\beta}$. The Weingarten formula then gives

$$
 \mathbb E D^2=\frac1{8d^2}\sum_{\alpha,\beta\in S_4}
 W_{\alpha\beta}[t_1(\alpha)-t_0(\alpha)]t_1(\beta\pi).
$$

The accompanying `moments.py` uses the five conjugacy classes to compute the inverse and simplify this expression symbolically.

Write $\Gamma(f,g)=\langle\nabla f,\nabla g\rangle$ and $R_j=\sum_{i,b}\tau(X_bY_{ji})^2$. Then

$$
 \Delta Q_j=9d+dR_j-4dQ_j.
$$

Indeed $\Delta c=-2dc$ and $\Gamma(c,c)=2(1-\tau(pYpY))/d$. Removing the terms with identity on $A$ from the conjugation sum over all Paulis gives $\sum_p pYp=-(d^2/4)\sum_b\tau(X_bY)X_b$. Applying the product rule for the Laplacian yields the formula. Each $\tau(X_bY_{ji})$ has mean zero and is $2/\sqrt d$-Lipschitz, so $\|R_j\|_2=O(d^{-2})$. Exchange symmetry and integration by parts now give

$$
 d\,\mathbb E\Gamma(Q_1,D)
 =-\tfrac d2\mathbb E[D\Delta D]
 =2d^2\mathbb E D^2+O(d^{-1})\to9/2 .
$$

### Comparing expected maxima

Define $Z=d\,\Gamma(c_1,D)$ coordinate by coordinate and set $W(t)=\mathbb E\max_T\langle v_T,c_1+tZ\rangle$. Then

$$
 \mathbb E\langle c_1,Z\rangle=\tfrac d2\mathbb E\Gamma(Q_1,D)\to9/4,\qquad
 \mathbb E\|c_1\|^2\to9/4 .
$$

The number of protocols in the maximum grows with dimension, so a fixed-dimensional central limit theorem alone cannot justify the comparison. For $|t|\le1$ let $g_T=\langle v_T,c_1+tZ\rangle$ and let $G_T(t)$ be a centered Gaussian family with the same covariance. We show that the two expected maxima differ by $o(d^{-1/2})$.

1. Each $g_T=f_{1T}+td\,\Gamma(f_{1T},D)$ is a sum of a bounded number of normalized traces of products of matrices with uniformly bounded operator norm. For right variations, the gradient of $\tau(BU^\dagger PU)$ is a commutator divided by $d$. The trace formula for $D$ above also has bounded length. Contracting the gradients and multiplying by $d$ gives another normalized trace. All these lengths are independent of $d$. Rotational symmetry of input $A$ and output 1 gives $\mathbb E g_T=0$. Applying Hilbert–Schmidt inequalities to the first and second derivative insertions gives $\|\nabla g_T\|_\infty\le C/\sqrt d$ and $\|\nabla^2g_T\|_{\mathrm{op},\infty}\le C/d$. The same estimates hold coordinatewise for $Z$, so each variance is $O(d^{-2})$.
2. Write $P_s=e^{s\Delta}$ and $K_{TL}=\int_0^\infty\Gamma(P_sg_T,g_L)\,ds$. Integration by parts gives $\mathbb E[g_T\phi(g)]=\sum_L\mathbb E[K_{TL}\partial_L\phi(g)]$ for any smooth $\phi$. In particular, $\mathbb E K_{TL}=\operatorname{Cov}(g_T,g_L)$. The heat semigroup averages isometries and preserves the Hessian bound. The Bochner formula and Ricci curvature $d/2$ give an additional factor $e^{-ds/2}$ in the gradient bound. Thus the integral beyond $s=6\log d/d$ is $O(d^{-5})$. The integral up to that point is $O((\log d)d^{-5/2})$-Lipschitz by the bound on the product of the gradient and Hessian. Haar concentration over pairs of protocols and $\log M_N=O(d)$ yield $\mathbb E\max_{T,L}|K_{TL}-\mathbb E K_{TL}|=O((\log d)d^{-5/2})$.
3. Apply $\beta^{-1}\log\sum_T e^{\beta x_T}$ to the interpolation $\sqrt u\,g+\sqrt{1-u}\,G(t)$ with an independent Gaussian family. Differentiate the expectation with respect to $u$. Using the integration-by-parts identity above and Gaussian integration by parts gives half the expected contraction of the Hessian with $K-\mathbb EK$. The sum of the absolute values of the Hessian entries is at most $2\beta$. Including the approximation error for the maximum bounds the absolute difference by $2\log M_N/\beta+C\beta(\log d)d^{-5/2}$. Choosing $\beta=d^{7/4}/\sqrt{\log d}$ gives the required $o(d^{-1/2})$.

The product group of rotations on input $A$, arbitrary unitary conjugations on $B$, and rotations on output 1 leaves $D$ invariant. Gradient contraction commutes with these isometries. Consequently, the covariance of $c_1+tZ$ is scalar on each of two blocks, the nine coordinates with identity on $B$ and the remaining coordinates with traceless factors on $B$. Each block is an external tensor product of irreducible representations of separate group factors, and the two blocks are inequivalent. Boundedness of $\|v_T\|$ and the coordinate variance bounds imply that dropping the first block costs $O(1/d)$ in the expected maximum. On the second block the Gaussian family is a scalar multiple of the family at $t=0$. The inner product estimate above and $\mathbb E\|Z\|^2=O(1)$ therefore give

$$
 W(t)=\frac{w_N}{\sqrt{d^2-1}}\sqrt{1+2a_d t+b_d t^2}+o(d^{-1/2}),
 \qquad a_d\to1,\quad 0\le b_d=O(1).
$$

The Gaussian maximum bound yields $w_N=O(\sqrt d)$. If we restrict to protocols that first measure one early radiation qubit in the $Z$ basis, the Gaussian coefficients passed to the child nodes are $(G_I\pm G_Z)/2$. Adding the two branch optima gives $w_N\ge\sqrt2\,w_{N-1}$. Thus $w_N/\sqrt d$ is nondecreasing and converges to a positive finite limit $m_*$. At $t=0$ this yields $\sqrt d\,m\to m_*$. By convexity of $W$, take difference quotients at small fixed positive and negative $t$, send $d$ to infinity first, and then send $|t|$ to zero. This gives $W'(0)/m\to1$. Away from ties, the derivative of the maximum is the derivative of the winning protocol. Duplicate protocols can be grouped together.

### Extracting the residual

We have shown that $d\,\mathbb E\Gamma(h_1,D)=W'(0)\sim m$. Exchanging sites and integrating by parts gives

$$
 \frac{2m}{d}(1+o(1))=-\mathbb E[H\Delta D]
 =4d\,\mathbb E[HD]+O(d^{-2}).
$$

The error uses $\|H\|_2=O(d^{-1})$ and $\|R_j\|_2=O(d^{-2})$. Hence $\mathbb E[HD]\sim m/(2d^2)$ and $\mathbb E\widehat H^2\sim m_*^2/(9d^3)$. Orthogonal decomposition proves Theorem 2.

The Gaussian comparison controls the expected maximum. Its error bound is insufficient to predict the variance. The residual can capture contributions from competition among protocols and changes in which protocol is optimal.

## Why the slope changes in the control experiment

**Theorem 3.** Fix $k$ and measure the first $N-k$ early radiation qubits in the $Z$ basis. For each outcome, perform the full search described above on one output qubit and the remaining $k-1$ early radiation qubits. Denote the resulting standard deviation across sites by $S_k$. Let $G_k$ be the standard Gaussian input of Theorem 2 at $N=k$, put $L_k(x)=\max_T\langle v_T,x\rangle/4$, and write $\sigma_k^2=\operatorname{Var} L_k(G_k)$. Then

$$
 S_k=\frac{\sqrt{1-1/N}}{d}\bigl(\sigma_k+o(1)\bigr),\quad \sigma_k>0.
$$

Prescribing the initial measurements can yield an asymptotic slope of $-\log 2$ even when the decoder uses all early radiation and optimizes later operations conditional on the outcomes. At $k=3$ we still use every branch. This gives the decoder more information than an earlier experiment that kept only two early radiation qubits and discarded the rest. A pointwise ordering of fidelities implies no ordering of standard deviations across sites.

### One branch of a Haar circuit

Set $b=2^k,\ L=d/b$. The designated $N-k$ qubits of $E$ are maximally mixed, so each outcome has probability $1/L$. Let $V\in\mathbb C^{d\times b}$ consist of the columns of $U$ restricted to the corresponding $b$-dimensional input subspace. The branch fidelity is

$$
 F_j(V)=\tfrac14+L_k(x_j),\qquad
 x_{ji,p}=\frac1b\operatorname{Tr}(pV^\dagger P_{ji}V).
$$

Here $p$ denotes a Pauli string on the $k$ input qubits with a nonidentity factor on $A$. By the second Haar moment, each coordinate has variance $d/[b(d^2-1)]$.

For two fixed sites, $\sqrt{bd}\,(x_1,x_2)$ converges jointly to a pair of independent standard Gaussian vectors. To see this, orthonormalize a matrix $Z$ of independent standard complex Gaussians by $V=Z(Z^\dagger Z)^{-1/2}$. We have $Z^\dagger Z/d\to I_b$. Each $Z^\dagger P_{ji} Z/\sqrt d$ is a sum of independent centered matrices obtained by grouping rows in sets of four according to the two output bits. The finite-dimensional central limit theorem applies. The covariance of the Gaussian quadratic forms is the normalized product $\operatorname{Tr}(pp')\operatorname{Tr}(P_{ji}P_{\ell i'})$, giving the identity matrix. The Lipschitz constant of $\sqrt{bd}\,x_{ji,p}$ is at most $2\sqrt d$, so Haar concentration gives uniformly bounded fourth moments. Thus variances also converge.

For $Y=F_1(V)-F_2(V)$ we have $\mathbb E Y=0$ and $v=\mathbb E Y^2/2\sim\sigma_k^2/(bd)$. The limiting variance is positive because $L_k$ is continuous, vanishes at the origin and is positive for some inputs.

### Correlations between branches of the same circuit

For distinct outcomes the column spaces $S,S'$ of $V,V'$ are orthogonal. Treating the branches as independent could lead to an accumulation of errors over the many pairs. Define $a(S)=\mathbb E[Y\mid S]$ and let $K$ average functions over uniformly distributed $b$-dimensional subspaces of $S^\perp$. Conditional on the spaces, the two bases are independent Haar bases. Thus

$$
 \mathbb E[YY']=\langle a,Ka\rangle,\qquad \|a\|_2^2\le \mathbb E Y^2.
$$

Apply the formula for the Radon transform on the complex Grassmannian (Sahi and Zhang, Theorem 6.1) with $r=b,\ r'=d-b,\ n=d$ and real dimension parameter 2. The orthogonal complement map is unitary, so the singular value of $K$ on the component indexed by the partition $\lambda$ is

$$
 \prod_{i=1}^b\prod_{u=0}^{\lambda_i-1}
      \frac{b-i+1+u}{d-b-i+1+u}.
$$

The constant component vanishes because the mean is zero. The component indexed by the single-box partition consists of traceless linear functions of the projection matrix $\Pi_S$. Indeed this space realizes the irreducible adjoint representation, which has multiplicity one on the Grassmannian. Since $a$ is invariant under output Pauli strings, $\mathbb E[a(S)\Pi_S]$ is scalar and has zero trace. Thus the single-box component vanishes too. For partitions with at least two boxes the first two factors have product at most $b(b+1)/[(d-b)(d-b+1)]$, and each remaining factor is at most 1. Hence for $d\ge 2b$,

$$
 \left|S_k^2-\frac{1-1/N}{L}v\right|\le
 \frac{1-1/N}{L}\frac{b+1}{d-b+1}u,\qquad
 u=\tfrac12\mathbb E[a(S)^2]\le v.
$$

Here the square of the average difference has $L$ diagonal terms and $L(L-1)$ cross terms. For fixed $k$ the right-hand side is $O(b/d)$ times the leading term. This proves Theorem 3. At $k=N$ we have $L=1$, and neither the fixed-dimensional central limit theorem nor this correlation estimate proves the conjecture for full optimization.

### An independent check with 60,000 subsamples per size

Take a uniform orthonormal frame $V$ of $b$ columns and an independent basis $VW$ of the same column space, where $W$ is an independent Haar matrix. Use their respective differences $Y,\widetilde Y$ between the two sites. The average of $(Y^2+\widetilde Y^2)/4$ estimates $v$, and the average of $Y\widetilde Y/2$ estimates $u$. We formed the two endpoints from the bound above for each sample, expanded their estimates outward by 1.96 times their respective standard errors, and took square roots. This gives a pointwise asymptotic 95% range including the theoretical error, with 2.5% assigned to each tail. The calculation assumes no rate of convergence to the Gaussian limit.

We generated up to $b=8$ columns and retained the designated columns for smaller $k$. Computing both sites requires only the cross-Gram matrices of the complex Gaussian matrix split into four row groups. We formed the Gram matrix of a standard complex Gaussian matrix with $d/4$ rows and $4b$ columns directly or through the triangular factor of a QR decomposition. The squares of its diagonal entries are independent gamma variables with shape $d/4-i+1$ and scale 1. Its strictly upper triangular entries are independent standard complex Gaussians. These facts follow from isotropy and projection onto the orthogonal complement in Gram–Schmidt orthogonalization. Whitening along the column dimension gives the distribution of Haar orthonormal columns. The 60,000 independent subsamples at each $N$ are counted separately from the circuits evaluated at all $N$ sites.

## Mathematical references

- [E. Meckes, The Random Matrix Theory of the Classical Compact Groups, Chapter 5](https://case.edu/artsci/math/mwmeckes/elizabeth/Haar_book.pdf) covers Ricci curvature on the special unitary group, the logarithmic Sobolev inequality and concentration.
- [B. Collins and P. Śniady, Integration with respect to the Haar measure on unitary, orthogonal and symplectic group](https://arxiv.org/abs/math-ph/0402073) gives the permutation formulas for unitary integration.
- [S. Sahi and G. Zhang, The Capelli identity and Radon transform for Grassmannians, Theorem 6.1](https://arxiv.org/abs/1511.04966) provides the eigenvalue formula used to bound the correlation between orthogonal subspaces.

The model, definition of the standard deviation, measurement trees and small-system samples follow the earlier `size_scan` study and the project notes in `log8`. This note derives the upper and lower bounds on the variance under full optimization, the projection decomposition and the comparison with prescribed initial measurements.

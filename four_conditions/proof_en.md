## Main result

**The four conditions alone do not imply $V_d=O(d^{-3})$.** We keep the Haar circuit distribution and specify a family of admissible measurement trees for which the following bounds hold. Throughout, $d=2^N$ and $\log$ denotes the natural logarithm.

$$
 \boxed{\displaystyle
 \frac{c}{d^2\log d}
 \le \inf_\phi {\mathbb E}\,[(H-\phi(D,J))^2]
 \le V_d
 \le \mathbb E H^2
 \le \frac{C}{d^2\log d}.} \tag{1}
$$

The constants $c,C>0$ are independent of dimension, and the bounds hold for all sufficiently large $d$. The infimum runs over measurable predictors $\phi$. As in the earlier calculations, $V_d$ is the **mean squared residual** after subtracting the linear projection onto $D$. Thus $d^3 V_d=\Theta(d/\log d)$, and the standard deviation of the residual is $\Theta(1/(d\sqrt{\log d}))$.

We verify the four conditions posed in the earlier discussion in the following precise sense.

| Condition | Property established here |
|:---|:---|
| Exponentially many measurement trees | The number of distinct score coefficient vectors is $\exp(\Theta(d))$. |
| Frequent changes of the optimal tree | After heat time $s/d^2$, the probability of matching coefficient vectors is at most $C e^{-c\min(s,d)}$. |
| Clifford symmetry | The family is closed under independent Clifford actions on the entire early radiation, the input message, and the received output. |
| Vanishing direct correlation in the score | $v_T^0=0$ for **every candidate**. |

The gain in mean fidelity also scales as $\Theta(d^{-1/2})$. The symmetry group is the product group just described. It excludes Cliffords that mix the input message with the interior system. What vanishes is the **coefficient** of the direct correlation in the score. The value of the correlation itself fluctuates across Haar circuits.

The [previous comparison model](../tree_correlation/tree_overlap_en.md) fixed the output measurement to $Z$ and fixed the axis of the returned state. A 90° input rotation then canceled one branch. Here we **optimize the first measurement axis and the return axes on both branches**. The 90° rotation preserves the new score itself. We use a different rotation and integration by parts below. The argument requires no independence of extremes, Gumbel limit, or earlier overlap theorem.

> **Scope.** This restricted comparison model uses a subset of the allowed operations. Whether the maximum over the original family of fully adaptive measurement trees obeys the $d^{-3}$ law remains open. This derivation has yet to undergo external peer review.

## 1. Constructing the measurement trees

### Score

The input consists of a single qubit $A$ and a system $B$ of dimension $m=d/2$. We maximally entangle $A$ with the reference $R$ and $B$ with the early radiation $E$, then apply a Haar circuit $U$ to $AB$. The receiver gets one output qubit $j$ and all of $E$. Knowing $U,j$, the receiver chooses a protocol. Let $A_j$ denote the optimized Bell fidelity, averaged over all outcomes with their respective probabilities. Using the [measurement and linear score conventions](../haar_scaling/calculation_en.md), we write

$$
\begin{aligned}
 x_{jiaq}&=\operatorname{Tr}[(\sigma_a\otimes q)U^\dagger P_{ji}U],
 &c_{jiaq}&= x_{jiaq}/d,\qquad h_j=4A_j-1,\\
 Q_j&=\sum_{i,a,q} c_{jiaq}^2,
 &J_j&=\sum_{i,a} c_{jiaI}^2,\\
 H&=h_1-h_2,\quad D=Q_1-Q_2,
 &J&=J_1-J_2,\quad V_d=\min_\alpha\mathbb E(H-\alpha D)^2 .
\end{aligned}
$$

Here $i,a$ range over $X,Y,Z$, $P_{ji}$ is an output Pauli at site $j$, and $q$ ranges over Hermitian Pauli strings on $B$ with overall signs omitted. **The sum defining $Q_j$ includes $q=I$.** Write $Y_{ji}=U^\dagger P_{ji}U$.

### A single tree

First measure $\pm P_{ji}$ on the output, allowing the outcome labels to be exchanged. Keep both branches.

1. **Basis measurement.** Measure all of $E$ in a Clifford basis. Pair the outcomes $(z0,z1)$ whose computational labels differ only in the last bit. Assign opposite signs to the two members of each pair, choosing the assignment separately for each pair. Return the eigenstate of a common axis $a$ specified by that sign.
2. **Single Pauli measurement.** Measure one nonidentity Pauli string on $E$ and return an eigenstate of axis $b$ according to the outcome sign. The correspondence may be reversed, and $a=b$ is allowed.

For a fixed output axis $i$, the maximum **unnormalized** scores of the two branches are

$$
\begin{aligned}
 F_{ji}&=\max_{a,C,s}\operatorname{Tr}[(\sigma_a\otimes B_{C,s})Y_{ji}],\\
 B_{C,s}&=C\operatorname{diag}(s_{z0},s_{z1})_{z} C^\dagger,
 \qquad s_{z0}=-s_{z1}\in\{-1,1\},\\
 M_{ji}&=\max_{b,q\ne I}|x_{jibq}|.
\end{aligned}
$$

Here $C$ ranges over all Cliffords on $B$. Complex conjugation of the basis and changes of sign absorb the transpose induced by the Bell pairs. The identity term of the output projector $(I\pm P_{ji})/2$ contributes zero because $\operatorname{Tr}\sigma_a=0$. Reversing the returned state absorbs the sign on the negative branch. Hence

$$
 \boxed{\displaystyle d h_j=\tfrac12\max_{i\in\{X,Y,Z\}}(F_{ji}+M_{ji}).} \tag{2}
$$

We choose a common $i$ before measuring. Maximizing separately over $i$ on the two branches and then summing would change the protocol. The factor $1/2$ comes from expanding the projector. There is no postselection. On both branches the early-radiation operator is traceless, so $v_T^0=0$. Axis permutations, sign reversals, and Cliffords on the early radiation permute the candidates.

### Coefficient vectors

For a fixed tree we can write $d h_{jT}=\langle v_T,x_j\rangle$. The optimal tree has coefficient vector

$$
 v_j=\tfrac12(u_j+e_j),\qquad
 \|u_j\|_2=\|e_j\|_2=1 .
$$

In the block indexed by the optimal axes $i$ and $a$, $u_j$ contains the Pauli expansion coefficients $\operatorname{Tr}(q B_{C,s})/m$ of $B_{C,s}$. Conjugating the expansion of a diagonal matrix by a Clifford gives at most $m-1$ nonzero components here. The signed unit vector $e_j$ attains $M_{ji}$ for the selected $i$. Every fixed score has the form $x(B',P)=\operatorname{Tr}(B' U^\dagger P U)$, where $B'$ is traceless with operator norm at most 1 and $P$ is an output Pauli.

Up to phase, a Clifford is determined by the images of $2\log_2 m$ Pauli generators. This gives at most $\exp(O(\log^2 d))$ Cliffords. There are $2^{m/2}$ sign assignments. Even if we fix the basis and the other branch, varying only the signs gives distinct coefficient vectors. Thus the logarithm of the number of vectors is $\Theta(d)$. For two distinct vectors, the second-moment identity below shows that the score difference is not identically zero. Its zero set has Haar measure zero by real analyticity. We identify trees that differ only in how they implement the same coefficient vector.

## 2. Integration formulas and changes of optimizer

### Estimates under Haar measure

The global phase cancels, so we work on $SU(d)$ with the unnormalized Hilbert–Schmidt metric. Write $\Delta\le0$, $P_t=\exp(t\Delta)$, $\Gamma(f,g)=\langle\nabla f,\nabla g\rangle$, and $\tau=\operatorname{Tr}/d$. Throughout, the frame uses curves $U\mapsto U\exp(tX)$. For traceless Hermitian matrices $B,B',P,P'$, temporarily using $B$ for a matrix, we have

$$
 \Delta x(B,P)=-2d\,x(B,P),\qquad
 \mathbb E[x(B,P)x(B',P')]=
 \frac{d^2}{d^2-1}\tau(BB')\,\tau(PP').
 \tag{3}
$$

The first identity follows from $\sum_X[X,[X,B]]=-2d B$ for an orthonormal basis of skew-Hermitian generators. Adding the central direction leaves the commutators unchanged, and the full basis satisfies $\sum_X X B X=-\operatorname{Tr}(B) I$. The second identity follows from the irreducibility of conjugation on the traceless subspace of dimension $d^2-1$. The covariance is the same in each direction, and the initial inner product determines its sum over directions.

We use the log-Sobolev constant $2/d$ from [Theorem 3.9 of Meckes’s lecture notes](https://www.math.ias.edu/files/wam/Haar_notes-revised.pdf#page=32). For an $L$-Lipschitz function, the probability of a deviation of size at least $t$ from the mean is at most $2\exp(-dt^2/(4L^2))$. The spectral gap is at least $d/2$. We also have

$$
 \|P_{t/2}f\|_2\le \|f\|_{1+e^{-dt/2}} . \tag{4}
$$

Indeed, differentiating $\log\|P_r f\|_{p(r)}$ with $p'(r)=d(p(r)-1)$ and using $\operatorname{Ent}(f^2)\le(4/d)\mathbb E|\nabla f|^2$ shows that this log norm is nonincreasing. We set $p(t/2)=2$.

For matrices of bounded operator norm, $x$ is $O(\sqrt d)$-Lipschitz. The derivative of its gradient in the chosen frame has operator norm $O(1)$. Inserting one matrix of unit Hilbert–Schmidt norm when differentiating gives $|\operatorname{Tr}(X B_1)|\le\|B_1\|_{\mathrm{HS}}=O(\sqrt d)$, while two such insertions give $|\operatorname{Tr}(X B_1 Y B_2)|\le\|B_1\|_{\mathrm{op}}\|B_2\|_{\mathrm{op}}$. It follows that the function

$$
 K(f,g)=\Gamma(f,g)/(2d)
$$

is $O(1/\sqrt d)$-Lipschitz for fixed traces $f,g$ of this kind. Integration by parts and (3) give $\mathbb E K(f,g)=\mathbb E fg$. Applying a union bound to the concentration tails over candidate pairs and integrating gives an $L^2$ bound on the maximum deviation of $K$ from its mean. The bound is $O(\sqrt{\log d}/d)$ for polynomially many pairs and $O(d^{-1/2})$ for $\exp(O(d))$ pairs. Throughout, **we first obtain uniform bounds for fixed candidate pairs** and only then substitute the optimal trees.

### Mean score and probability of a label match

Fix a basis and let $T_z=x(\sigma_a\otimes(|z0\rangle\langle z0|-|z1\rangle\langle z1|),P_{ji})$ be the contribution of one pair before choosing its sign. By (3), $\mathbb E T_z^2=4d/(d^2-1)$. The coefficient matrix has Hilbert–Schmidt norm 2, so $T_z$ is $O(1)$-Lipschitz and $\mathbb E T_z^4=O(d^{-2})$. Hölder’s inequality gives $\mathbb E|T_z|\ge c/\sqrt d$. Summing over $m/2$ pairs yields $\mathbb E F_{ji}\ge c\sqrt d$. Each fixed tree has mean score zero, and concentration over exponentially many candidates gives $\mathbb E(d h_j)\le C\sqrt d$. This determines the order of the mean score.

The maximum and the score of any fixed tree are both $O(\sqrt d)$-Lipschitz, and their means differ by at least $c\sqrt d$. The region $A_T$ where a particular tree is optimal therefore has probability $p_T$ at most $Ce^{-cd}$. Let $U_s$ be the circuit reached from $U$ after heat time $t=s/d^2$. Applying (4) to the indicator of each region gives

$$
\begin{aligned}
 \Pr(v_j(U)=v_j(U_s))
 &=\sum_T\|P_{t/2}\mathbf{1}_{A_T}\|_2^2\\
 &\le (\max_T p_T)^{\tanh(s/(4d))}
 \le C e^{-c\min(s,d)} .
\end{aligned}
$$

This frequent switching concerns the entire tree. We make no such claim about a single branch or the first choice among three axes.

## 3. Which branch gives the lower bound?

### The basis branch spreads its weight over many coordinates

Fix $j,i,a,C$ and optimize only the signs. Applying a unitary on $B$ that exchanges the two basis vectors of one pair reverses just the corresponding $T_z$. This is a change of variables in the Haar integral. The decoder need not implement the unitary. Since we can swap each pair independently, the optimal signs for the pairs are independent and uniform.

Each Pauli coefficient is a sum of these signs with deterministic weights of magnitude at most $2/m$. Hoeffding’s inequality and a union bound over bases, axes, and coordinates bound the tail of the largest absolute coefficient by $\min(1,\exp(C\log^2d-cmt^2))$. Thus even after optimizing the axes and the basis, we have

$$
 \mathbb E\|u_j\|_\infty=O(\log d/\sqrt d). \tag{5}
$$

This holds for trees maximizing $F$ alone and for those optimized in (2). In contrast, $e_j$ always places weight of magnitude 1 on one coordinate.

### A smooth detector of the largest Pauli correlation

At site 1 only, write $x_i=(x_{1ibq})_{b,q\ne I}$ for each $i$. Set $\beta=L\sqrt{\log d}$ with $L$ a sufficiently large **fixed constant**, and define

$$
 \ell_i(x_i)=\frac{1}{\beta}\log
  \sum_{r,\epsilon=\pm 1}\exp(\beta\epsilon x_{ir}),\quad
 w_i=\nabla_{x_i}\ell_i,\quad
 g(U)=\sum_i\ell_i(x_i),\quad Y=-\Delta g/(2d).
$$

Here $r=(b,q)$ ranges over all $3(m^2-1)$ coordinates and $\epsilon$ over both signs. The vector $w_i$ is a Gibbs average of signed unit vectors, so $\|w_i\|_1\le1$. The Hessian $\mathcal H_i$ of $\ell_i$ is $\beta$ times their covariance matrix. Thus

$$
 \operatorname{Tr}\mathcal H_i=\beta(1-\|w_i\|_2^2),\qquad
 \sum_{r,t}|(\mathcal H_i)_{rt}|\le 2\beta .
$$

Let $K_i$ be the matrix with entries $K(x_{ir},x_{it})$. The chain rule gives the identity in (6), together with the bound justified below.

$$
 Y=\sum_i (x_i\cdot w_i-\mathcal H_i:K_i),
 \qquad \|Y\|_{L^2}\le C_L\sqrt{\log d}. \tag{6}
$$

The colon denotes the sum of entrywise products. Each $K$ is bounded pointwise, and concentration bounds the $L^2$ norm of the largest absolute coordinate by $O(\sqrt{\log d})$. Also, $\mathbb E\Delta\ell_i=0$ for each $\ell_i$. Section 2 and (3) yield $\mathbb E\max_{r,t}|(K_i-I)_{rt}|\le C\sqrt{\log d}/d$, hence

$$
 \mathbb E(1-\|w_i\|_2^2)
 \le \frac{C\sqrt{\log d}}{\beta}
        +\frac{C\sqrt{\log d}}d. \tag{7}
$$

At a coordinate of maximum absolute value, the sign-corrected component of $w_i$ is $\|w_i\|_\infty$, which is at least $\|w_i\|_2^2$. Concatenate the three axis blocks to form $w$. **Even when the optimal axis depends on $U$**, we can bound the loss by summing over all three axes. Taking $L$ sufficiently large gives $\mathbb E\langle e_1,w\rangle\ge 5/6$. We have made no independence assumption about the extremes.

### Removing the predictor by rotating the input

Rotate the input $A$ through angle $\pi$ about the unit vector $n=(1,1,1)/\sqrt3$. Let $S$ be the corresponding single-qubit unitary and set $U'=U(S\otimes I)$. The real matrix $O=2nn^{\mathsf T}-I$ acting on the axis components has diagonal entries $-1/3$ and off-diagonal entries $2/3$. We abbreviate its action for each $i,q$ as $x_i'=O x_i$. We use this rotation only as a **change of variables in the integral**. Both $D$ and $J$ are invariant. Consequently,

$$
 W=Y(U)-Y(U'),\qquad
 \mathbb E[\phi(D,J) W]=0,\qquad
 \|W\|_{L^2}\le 2C_L\sqrt{\log d}.
$$

It suffices to consider predictors $\phi$ with finite mean squared error. Right translation is an isometry and commutes with the Laplacian. Writing $w'=w(U')$, integration by parts gives

$$
 \mathbb E[dH\,W]
 =\frac{d^2}{d^2-1}
     \mathbb E\langle v_1,\,w-O^{\mathsf T} w'\rangle
       +O(d^{-1/2}). \tag{8}
$$

Indeed, the left side is $\mathbb E K(dH,g(U)-g(U'))$. The maximum is Lipschitz, and almost everywhere we can use the derivative of the selected fixed tree. By (3), the expected value of $K$ between a fixed tree and a coordinate $x_{1ir}$ is $d^2/(d^2-1)$ times the corresponding coefficient at site 1, and zero for a tree at site 2. The uniform deviation over all pairs of fixed trees and coordinates is $O_{L^2}(d^{-1/2})$, and the 1-norm of the weights is at most $3+3\sqrt3$. This gives the error in (8).

Every component satisfies $|(O^{\mathsf T}w'_i)_r|\le 2/3$. Combining this with (5) and (7) gives

$$
 \mathbb E[dH\,W]\ \ge\
 \tfrac12(5/6-2/3)-O(\log d/\sqrt d)\ \ge\ c_0>0 .
$$

The Cauchy–Schwarz inequality now yields

$$
 \mathbb E[(H-\phi(D,J))^2]
 \ge \frac{|\mathbb E[dH\,W]|^2}{d^2\,\mathbb EW^2}
 \ge \frac{c}{d^2\log d}.
$$

This is the lower bound in (1). Sites 1 and 2 need not be independent.

## 4. Matching upper bound

We combine the small support of the coefficients with symmetry. Set $f=d h_1$. Let $V$ be the point reached from $U$ after actual heat time $t$. We can write $V=L_t U$, with heat increment $L_t$ independent of $U$. Since differentiation in the chosen frame commutes with the heat semigroup,

$$
 \operatorname{Var} f=\int_0^\infty
  \mathbb E\langle \nabla f(U),\nabla f(V)\rangle\,dt .
$$

This follows by integrating the derivative of $\mathbb E[f P_t f]$. The contribution after $t_*=6\log d/d$ is $O(d^{-3})$ because each component of the derivative has mean zero, $\mathbb E|\nabla f|^2\le Cd$, and the gap is at least $d/2$.

### Comparing two points using fixed pairs of candidates

Fix $L_t=L$. The frame derivative at $V$ equals the derivative of $U\mapsto f(LU)$. For the unnormalized scores $f_T,f_S$ of fixed candidates $T,S$, we have

$$
 \mathbb E_U K(f_T,f_S(L\,\cdot))=
 \frac{d^2}{d^2-1}\!
 \sum_{i,i',a,q} v_{T,iaq}v_{S,i'aq}
 \tau(P_{1i}L^\dagger P_{1i'}L).
$$

The last factor has magnitude at most 1. The concentration estimates in Section 2 hold uniformly in $L$. Taking the expectation of the maximum deviation over all fixed candidate pairs therefore gives the following upper bound on the normalized gradient correlation, even when we use the actual optimal vectors $v(U),v(V)$ on the two sides.

$$
 \frac{\mathbb E\langle\nabla f(U),\nabla f(V)\rangle}{2d}
 \le C\sum_{a,q\ne I,i,i'}\mathbb E|v_{iaq}(U)v_{i'aq}(V)|
        +O(d^{-1/2}). \tag{9}
$$

We first fix $L$ and estimate the expectation over $U$, then average over $L$. This argument allows dependence between $U,V$.

### Probability that a coordinate occurs

Each tree uses at most $m$ coordinates. The optimal coefficient vector is unique almost everywhere, and the Clifford group on the early radiation acts transitively on nonidentity Pauli strings up to sign. Thus for each $k=(i,a,q)$,

$$
 p_k=\Pr(v_k\ne0)\le m/(m^2-1)\le C/d .
$$

With $\theta(t)=\tanh(dt/4)$, equation (4) and Hölder’s inequality give

$$
 \|P_{t/2}|v_k|\|_2^2
 \le\|v_k\|_{1+e^{-dt/2}}^2
 \le p_k^{\theta(t)}\mathbb E v_k^2 .
$$

By symmetry of the heat semigroup, each expected product in (9) equals the inner product of $P_{t/2}|v_k|$ and $P_{t/2}|v_{k'}|$. Bound this by the arithmetic mean of their squared norms. There are three axes and $\sum_k\mathbb E v_k^2\le1$, so the right side of (9) is at most $C(C/d)^{\theta(t)}+O(d^{-1/2})$. For $0\le t\le1/d$, we have $\theta(t)\ge cdt$. Thereafter, it is bounded below by a positive constant. Hence

$$
 \operatorname{Var} f\le
 C\left(\frac{1}{\log d}+d^{-c}\log d+\frac{\log d}{\sqrt d}+d^{-3}\right)
 =O(1/\log d).
$$

The two sites are identically distributed, so $\mathbb EH^2\le4\operatorname{Var} f/d^2$. This proves (1). The upper bound uses the restriction to measurement in a single basis. A general tree can mix many bases adaptively, so we cannot assume the same support bound.

## 5. What the four conditions leave uncontrolled

### Changes of tree and fluctuations of the score

Set $Z=\sqrt d\,\nabla H$ and let $U_s$ correspond to heat time $s/d^2$. The integral representation in Section 4 gives $\int_0^\infty\mathbb E\langle Z(U),Z(U_s)\rangle ds=d^3\mathbb EH^2$. Since $\|Z\|_\infty\le C$, the matching probability in Section 2 shows that the contribution on $0\le s\le 6d\log d$ where the tree at site 1 stays the same is $O(1)$ even in absolute value. Beyond that interval the spectral gap bounds the integral of the **total correlation** by $O(d^{-2})$. Thus the integral for different trees considered in the earlier discussion satisfies

$$
 \mathcal X_d=d^3\mathbb EH^2+O(1)=\Theta(d/\log d).
$$

Even after the entire optimal tree changes, the integrated correlation of the score gradients remains large.

### Contribution from the single Pauli branch

If both branches use basis measurements, the unnormalized score becomes $G_j=\max_i F_{ji}$. Setting $L_j=\max_i(F_{ji}+M_{ji})-G_j$, we obtain

$$
 H=\frac{G_1-G_2}{2d}+\frac{L_1-L_2}{2d}.
$$

The increment $L_j$ includes both the additional Pauli maximum and any resulting change in the first axis. The proof of (8) also applies to $G_1-G_2$, whose coefficients obey (5), yielding $\mathbb E[(G_1-G_2)W]=O(\log d/\sqrt d)$. Thus the signal in direction $W$ responsible for the lower bound **comes from the second term**. The first term could still have variance of the same order in another direction.

### Does the effect survive a weaker Pauli branch?

Use the Pauli branch with probability $\rho$ and otherwise return the maximally mixed state $I/2$ independently of the measurement outcome, preparing the $\pm Z$ states with a fair coin. This replaces $M_{ji}$ by $\rho M_{ji}$ in (2). When $\rho$ is a negative integer power of 2, measuring ancillas implements this choice. Sign selection and sparsity persist, while the lower bound on the left side of (8) becomes $\rho/12-O(\log d/\sqrt d)$. Thus for $\rho=2^{-\lfloor N/4\rfloor}$, for example,

$$
 \mathbb E\|v_1\|_\infty=O(d^{-1/4})\to0,\qquad
 V_d\ge \frac{c}{d^{5/2}\log d}.
$$

**Even requiring the largest coordinate weight to tend to zero is insufficient.** For this variant we claim only a lower bound. Its precise asymptotic order remains undetermined.

### A necessary condition testable in the fully adaptive model

Equation (8) also applies to the original full optimization. The [linear representation](../haar_scaling/calculation_en.md) supplies the required properties. The operator norms for fixed trees are uniformly bounded, the number of protocols is at most $\exp(O(d))$, and the optimal coefficient vectors have uniformly bounded 2-norms. The fixed-tree score now sums traces over three axes, which leaves the concentration estimates unchanged. Supporting $w$ only on coordinates with $q\ne I$ and padding the rest with zeros gives

$$
 \boxed{\displaystyle
 \left|\mathbb E\langle v_1,w-O^{\mathsf T}w'\rangle\right|
 \le C_L\big(d\sqrt{V_d\log d}+d^{-1/2}\big).} \tag{10}
$$

Thus $V_d=O(d^{-3})$ requires the left side to be $O(\sqrt{\log d/d})$. In our counterexample it stays bounded below by a positive constant. We can test this quantity using **the optimal coefficients and the weights of the rotated Pauli maxima from the same circuit**. There is no need to reoptimize the tree after rotation. Whether passing this one directional test suffices remains open.

The same single Pauli branch is unlikely to win unchanged in the original model. After measuring one output axis, one can replace just that branch by $F_{ji}$. At fixed axis, $\mathbb E F_{ji}\ge c\sqrt d$ and $\mathbb E M_{ji}\le C\sqrt{\log d}$. Both are $O(\sqrt d)$-Lipschitz, so even after summing over all three axes the probability that $M_{ji}\ge F_{ji}$ is at most $Ce^{-cd}$. Monotonicity of the score alone cannot order the residuals when full optimization is restored.

## 6. Numerical checks on Haar circuits

![Residuals for the two restricted decoders. The left panel shows the base-2 logarithm and the right panel shows the scaled residual.](scaling_en.png)

### Exhaustive optimization over the trees of the counterexample

We used sites 1 and 2 of the same circuit throughout. We estimated $V$ by $\overline{H^2}-\overline{HD}^{\,2}/\overline{D^2}$. The intervals for $d^3V$ use the 2.5th and 97.5th percentiles of 5,000 bootstrap resamples of whole circuits, refitting the regression each time. The in-sample projection introduces a small downward bias. The Vloo column of the [results file](residual.csv) therefore also reports the prediction error obtained by leaving out one circuit at a time. The intervals quantify finite-sample variation only.

| $N$ | Circuits | $V$ | $d^3 V$ | 95% interval | $d^2\log d\, V$ |
|---:|---:|---:|---:|---:|---:|
| 3 | 10,000 | 0.00384190 | 1.967 | 1.907–2.029 | 0.511 |
| 4 | 10,000 | 0.00054420 | 2.229 | 2.160–2.298 | 0.386 |
| 5 | 5,000 | 0.00013487 | 4.419 | 4.219–4.635 | 0.479 |
| 6 | 512 | 0.00002165 | 5.676 | 4.883–6.511 | 0.369 |

The equally weighted least-squares slope of $\log_2 V$ against $N$ is **−2.443** (95% interval −2.511 to −2.382). The $d^{-3}$ reference slope is −3. Fitting $1/(d^2\log d)$ itself over the same finite range gives −2.332, which also lies outside the four-point interval. At $N=3$, all balanced sign patterns for $m=4$ coincide with Pauli sign patterns, so $F_{ji}=M_{ji}$. Omitting this point gives a slope of −2.326 (−2.436 to −2.225) for $N=4$ through $6$, with a reference value of −2.292 over that range. **Equation (1) gives bounds up to constant factors. It specifies neither finite-range slopes nor convergence of the scaled coefficient.**

### Replacing the single Pauli branch

On the same $U$, the control using basis measurements on both branches gives $d^3V$ values of 1.967, 2.900, 4.406, and 6.239, respectively. At $N=4$ the control is significantly larger. For $N=5,6$ the paired 95% intervals for the difference contain zero. **We find no evidence that removing the single Pauli branch restores $d^{-3}$ scaling.** Basis measurements still constrain all outcomes to share one chosen basis.

Let $r_G,r_L$ be the two terms in the decomposition in Section 5 after subtracting their respective projections onto $D$. The first three numerical columns after $N$ sum to $d^3V$ for the counterexample. The last column is the frequency with which the first axis changes when we switch from optimizing $G_j$ alone to maximizing $F_{ji}+M_{ji}$, averaged over circuits and both sites.

| $N$ | $d^3\overline{r_G^2}$ | $d^3\overline{r_L^2}$ | $2d^3\overline{r_G r_L}$ | Axis changed |
|---:|---:|---:|---:|---:|
| 3 | 0.492 | 0.492 | 0.984 | 0.0% |
| 4 | 0.725 | 1.027 | 0.477 | 27.2% |
| 5 | 1.101 | 1.745 | 1.573 | 21.7% |
| 6 | 1.560 | 2.926 | 1.190 | 30.8% |

The cross term prevents us from adding variances as though the branches were independent. The [decomposition and comparison with the control](decomposition.csv) gives the unrounded values.

### Control using only extreme values

We evaluated only $h_j=\max_i M_{ji}/d$ on a separate independent Haar sample. This control uses a Pauli measurement on both branches. **These larger sizes do not represent equation (2), which has exponentially many candidates.**

| $N$ | Circuits | $d^3V$ | $d^2\log d\,V$ |
|---:|---:|---:|---:|
| 6 | 6,000 | 11.30 | 0.734 |
| 7 | 3,000 | 18.78 | 0.712 |
| 8 | 1,500 | 34.36 | 0.744 |
| 9 | 600 | 64.40 | 0.785 |
| 10 | 240 | 96.31 | 0.652 |

The slope for these five points is −2.204 (−2.265 to −2.148). The slope of $1/(d^2\log d)$ over the same range is −2.184. The [slopes and intervals](slopes.csv) also include slopes for the natural logarithm.

### Enumeration and reproducibility

Set $k=N-1$ and represent Paulis on $B$ by $(x,z)$ in $\mathbb F_2^{2k}$. Joint eigenbases of maximal commuting subgroups exhaust the Clifford bases. To see this, map one independent commuting generator to a single $Z$, remove that $Z$ component from the others, and repeat on the remaining qubits. If $R$ denotes the projection onto $x$, the kernel consisting of pure $z$ vectors is $R^\perp$. Commutativity makes the pairing of the $z$ components of lifts with $R$ a symmetric matrix, and we enumerate all such matrices. The numbers of subgroups for $N=3,4,5,6$ are 15, 135, 2,295, and 75,735, respectively.

For each group, taking the Walsh transform of the Pauli coefficients of the signed products and dividing by $m$ gives the diagonal entries $y_z$ in the eigenbasis. Changing group generators by a Clifford induces an invertible linear transformation of the bit labels, and changing signs induces a translation. Thus the original pairings are exhausted by $z\leftrightarrow z\oplus\delta$ over all nonzero bit strings $\delta$. Conversely, an invertible bit operation can realize any nonzero $\delta$. For each $\delta$, the expression $\frac12\sum_z|y_z-y_{z\oplus\delta}|$ optimizes the signs of all pairs.

At small sizes we checked the [exhaustive enumeration](exact.py) against matrix products and brute-force sign enumeration. At larger sizes we checked the [accelerated implementation](exact_core.cpp) against a separate Walsh transform and all pair differences. The [extreme-value control](peak.py) includes a comparison with explicit Pauli matrices. The code and samples record seeds and batch sizes where applicable. Here “exhaustive enumeration” means finding the maximum over all allowed trees in floating-point arithmetic. The Haar integral is still estimated by sampling. See the [reproduction instructions](README.md).

## 7. Testing the same direction under full optimization

We examined the quantity inside the absolute value on the left of (10). Let $x$ contain all unnormalized traces at site 1. Set $p=w-O^{\mathsf T} w'$ on coordinates with $q\ne I$ and zero elsewhere. For this finite-size test we used $\beta=10\sqrt{\log d}$. The existence of a sufficiently large constant $L$ in the lower-bound proof does not guarantee a quantitative lower bound at this particular value and these finite sizes.

For each decoder, $f(x)=\max_T\langle v_T,x\rangle=d h_1$ is convex. We computed $p$ at the original $x$, held it fixed, and used the following bounds with $\epsilon=10^{-5}$.

$$
 \frac{f(x)-f(x-\epsilon p)}{\epsilon}
 \le \langle v_1,p\rangle
 \le \frac{f(x+\epsilon p)-f(x)}{\epsilon}
$$

These bounds follow from linearity of the candidates. The perturbed $x$ need not come from a physical circuit. We used the average of the left and right differences to estimate the middle quantity.

We reused an initial subset of the circuits generated for the counterexample. We checked the ordering of the input Pauli coordinates and the transpose signs against the representation in the existing exhaustive search code. Each entry gives the sample mean ± standard error. The full optimization column uses all early radiation and allows fully adaptive measurement trees from the first measurement onward.

| $N$ | Shared circuits | Counterexample | Basis on both branches | Full optimization |
|---:|---:|---:|---:|---:|
| 3 | 2,048 | 0.551 ± 0.006 | 0.551 ± 0.006 | 0.076 ± 0.008 |
| 4 | 1,024 | 0.418 ± 0.007 | 0.146 ± 0.007 | 0.031 ± 0.008 |
| 5 | 256 | 0.532 ± 0.016 | 0.317 ± 0.020 | 0.015 ± 0.011 |

The maximum absolute difference between the left and right differences was below $1.5\times10^{-9}$ across all methods and samples. This numerical check gives no rigorous floating-point error bound. See the [test results](probe.csv) and [test code](probe.py) for details.

**Observed difference.** On the same circuits, the score changes less along the direction of the largest Pauli correlations under full optimization. This suggests that full optimization may suppress the specific fluctuation identified in the counterexample. The values are signed directional derivatives. They have no interpretation as probabilities or fractions of the residual. Three points cannot establish the decay rate required by (10) or rule out fluctuations in other directions.

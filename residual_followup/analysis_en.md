## Status of the problem

We consider the same Haar circuits and maximization over all measurement trees as in the previous note. Write $V_d=\mathbb E(H-\widehat H)^2$.

**A proof or disproof of $V_d=\Theta(d^{-3})$ remains open.** These partial results have yet to undergo external peer review. The main advance is a representation of two normalized quantities in terms of measurement-tree scores and their first derivatives, with errors tending to zero.

- The direct correlation coefficient satisfies $b_d\ge-C$. Thus $\liminf b_d/\sqrt d\ge0$. To exclude divergence in the positive direction on the normalized scale requires an $O(d^{-1/2})$ bound on the nonnegative average curvature $\bar a_d$ defined below.
- Let $I_d=\int_0^\infty C_d(s)\,ds$. Then $C_d(s)$ is uniformly positive near the origin and $|C_d(s)-C_d(t)|\le C\sqrt{|s-t|}$. No divergence can arise from a bounded time interval alone.
- The square root of $I_d$ agrees with the square root of a sum of three nonnegative terms below up to an error $O(d^{-1/2})$. This gives a criterion for boundedness and convergence without evaluating the time integral.
- The two quantities obey $I_d=o(d)\iff b_d=o(d)$. Moreover, $I_d=O(1)$ implies $b_d=O(d/\sqrt{\log d})$. This falls short of the required $O(\sqrt d)$.
- **The integral of the contribution from persistence of the same optimal measurement tree is uniformly bounded.** This remains true even when we ignore all choices on the last fixed number of qubits. The unresolved contribution involves gradient correlations between measurement trees with substantially different choices.

The positive constants $C,c$ are independent of dimension and may change from line to line. For fixed $p$, the notation $O_{L^p}(\delta)$ means that the $L^p$ norm is bounded by $C_p\delta$.

## Model and assumptions

Let $d=2^N$. The message $A$ consists of one qubit and the internal system $B$ of $N-1$ qubits. Entangle them maximally with the reference and the early radiation, respectively, and apply a Haar unitary $U$ to $AB$. The observer receives one candidate output qubit $j$ and all $N-1$ qubits of the early radiation. Knowing $U,j$, the observer optimizes the initial multiqubit Pauli measurement, subsequent outcome-dependent measurements, Clifford operations, stabilizer ancillas, discarding and terminal state preparation. We forbid postselection and use the Bell fidelity $A_j$ averaged over all branches with their probability weights. We do not extend the optimization to arbitrary quantum channels.

Let $P_{ji}$ denote an output Pauli and $p=\sigma_a\otimes q$ an input Pauli, where $a=X,Y,Z$ and $q$ is a Pauli string on $B$. Write $\tau=\operatorname{Tr}/d$.
$$
 c_{ji,p}=\tau(pU^\dagger P_{ji}U),\qquad
 h_j=4A_j-1=\max_T f_{jT},\qquad f_{jT}=v_T\cdot c_j .
$$
The nine coordinates with $q=I$ make up $c_j^0$, and the remaining coordinates form $c_j^\perp$. Split $v_T$ in the same way. Set $Q_j=\|c_j\|^2,\ J_j=\|c_j^0\|^2$ and define
$$
 H=h_1-h_2,\quad D=Q_1-Q_2,\quad J=J_1-J_2,\quad
 B_d=J-\frac{28}{d^2+12}D .
$$
Throughout, $d\ge8$. We use the fourth-moment identities from the preceding note, namely $\mathbb E DB_d=0$ and
$$
 q_d=\mathbb E D^2=\frac{9(d^2-4)(d^2+12)}{4d^2(d^2-1)(d^2-9)},\quad
 u_d=\mathbb E B_d^2
 =\frac{36(d^2-16)(d^2-4)}{d^4(d^2-1)(d^2+12)}
$$
See the [previous note](../residual_scan/results/pilot4/residual_proof_en.html) for the finite-sum derivation and [sectors.py](../residual_trials/sectors.py) for the symbolic check. These identities apply the [Collins–Śniady formula for Haar integration](https://arxiv.org/abs/math-ph/0402073) to this model.

$$
 \alpha_d=\frac{\mathbb E HD}{q_d},\quad b_d=\frac{\mathbb E HB_d}{u_d},\quad
 L_d=H-\alpha_dD-b_dB_d,\qquad \widehat H=\alpha_dD .
$$
On $SU(d)$ take the unnormalized Hilbert–Schmidt metric, the nonpositive Laplacian $\Delta$, the heat semigroup $P_t=e^{t\Delta}$ and $\Gamma(f,g)=\langle\nabla f,\nabla g\rangle$. Then
$$
 C_d(s)=d\,\mathbb E\Gamma(L_d,P_{s/d^2}L_d),\qquad
 I_d=d^3\mathbb E L_d^2,\qquad
 d^3V_d=d^4u_d\,(b_d/\sqrt d)^2+I_d .
$$
The eigenfunction expansion of $P_t$ identifies the integral with $I_d$. We have $d^4u_d=36+O(d^{-2})$, and the previous note gives the lower bound $I_d\ge c>0$. Thus it suffices to bound both terms. Convergence of each would be stronger than the $\Theta$ claim.

### Uniform estimates

In the linear representation of the previous note, $f_{jT}=\sum_i\tau(B_{Ti}U^\dagger P_{ji}U)$, $\|B_{Ti}\|_{\mathrm{op}}\le3$ and $\|v_T\|^2\le3$. Each of $f_{jT}$, $c_{ji,p}$ and $D$ is a sum of a constant number of normalized traces of products of bounded matrices of fixed length. For $D$, with $X_a=\sigma_a\otimes I$ and $Y_{ji}=U^\dagger P_{ji}U$, use
$$
 Q_j=\frac94-\frac14\sum_{a,i}\tau(X_aY_{ji}X_aY_{ji})
$$
Thus for each such function $f$,
$$
 \|\nabla f\|_\infty\le C/\sqrt d,\qquad
 \|\nabla^2 f\|_{\mathrm{op},\infty}\le C/d .
$$
Apply trace Cauchy–Schwarz to the one or two matrices inserted by differentiation in unit HS directions. In particular, $d\Gamma(f,g)$ is $C/\sqrt d$-Lipschitz. By [Theorems 3.5 and 3.9 of Meckes’s lecture notes](https://www.math.ias.edu/files/wam/Haar_notes-revised.pdf), the two-sided probability of a deviation $t$ from the mean for a $K$-Lipschitz function is at most $2\exp[-dt^2/(4K^2)]$. Thus the centered $d\Gamma(f,g)$ has norm $O(d^{-1})$ at every fixed order. The maximum absolute value over $\exp[O(d)]$ choices has norm $O(d^{-1/2})$. The number of protocols is in this range by $M_1\le132,\ M_n\le (4^n-1)M_{n-1}^2$.

We also have $\Delta f_{jT}=-2df_{jT}$, $\Delta c=-2dc$ and $\Delta D=-4dD+dJ$. Concentration, exchanging sites and the zero means of the direct coordinates give $\|dH\|_p,\|dD\|_p,\|d^2J\|_p=O(1)$. In particular, $b_d=O(d)$. Input Pauli symmetry gives $d\Gamma(f_{jT},D)$ mean zero, so even after maximizing, $\mathbb E\Gamma(H,D)=O(d^{-3/2})$. Integration by parts gives
$4d\mathbb E HD=\mathbb E\Gamma(H,D)+d\mathbb E HJ$
and hence $\alpha_d=O(d^{-1/2})$.


## A transformation separating direct correlations

### Rotating 18 components

Write $z_j=d c_j^0$ and $z=(z_1,z_2)$. For each coordinate $a=1,\ldots,18$ define
$$
 X_a^*=\frac{\nabla z_a}{2d},\qquad
 K_{ab}=X_b^* z_a=\frac{\Gamma(z_a,z_b)}{2d}
$$
The starred $X_a^*$ is a differential operator. Introduce an independent $y=(y_1,y_2)\sim N(0,I_{18})$ and consider the flow
$$
 \dot U_t=\sum_a y_{t,a}X_a^*(U_t),\qquad
 \dot y_t=-z(U_t),\qquad (U_0,y_0)=(U,y).
$$
For fixed $d$, $z$ is bounded, so the flow exists for all times. The divergence on the $U$ side is $\sum_a y_a\Delta z_a/(2d)=-y\cdot z$, and that on the $y$ side with respect to Gaussian density is $y\cdot z$. Thus **at each time the joint law is exactly the product of Haar measure and standard Gaussian measure**. We make no assumption of independence between times.

The second moment and integration by parts give $\mathbb E K=d^2 I_{18}/(d^2-1)$. Concentration from the previous section gives $\|K-I_{18}\|_p=O(d^{-1})$. Along the flow,
$$
 \frac{d}{dt}z(U_t)=y_t+(K(U_t)-I)y_t,\qquad \dot y_t=-z(U_t).
$$
The last perturbation has $L^p$ norm $O(d^{-1})$ at each time. Variation of constants with the rotation matrix gives, for $t_*=\pi/2$ and $U_*=U_{t_*}$,
$$
 z(U_*)=y+O_{L^p}(d^{-1}),\qquad
 \int_0^{t_*} y_t\,dt=y-z(U)+O_{L^p}(d^{-1}).
 \qquad (1)
$$
The same proof applies to a flow moving only the nine components of one site.

### A first-order correction uniform over all protocols

Set $F_{jT}=d f_{jT}$ and $p_{jT,a}=X_a^*F_{jT}=(d/2)\Gamma(c_a^0,f_{jT})$. Let $p_{jT}^{[k]}$ denote the nine components for site $k$. Then $p$ is bounded, $\|\nabla p\|\le C/\sqrt d$, and
$$
 \sup_{T,\,t\le t_*}|p_{jT}(U_t)-p_{jT}(U)|
 \le \frac C d\int_0^{t_*}|y_t|\,dt .
$$
Combining $\dot F_{jT}(U_t)=p_{jT}(U_t)\cdot y_t$ with (1) gives
$$
 F_{jT}(U_*)=F_{jT}(U)+p_{jT}(U)\cdot(y-z(U))+O_{L^p}(d^{-1}).
 \qquad (2)
$$
The same bound holds if we first maximize the absolute error over all protocols. We bounded each protocol’s gradient change deterministically along the same flow, avoiding any sum over exponentially many approximation errors.

### Why derivatives at the other site can be omitted

Use the following convex function of nine variables.
$$
 G_j(U,w)=\max_T\{F_{jT}(U)+p_{jT}^{[j]}(U)\cdot(w-z_j(U))\}.
$$
It is uniformly $K_0$-Lipschitz in $w$, where $K_0$ is an absolute constant. We claim
$$
 \boxed{d h_j(U_*)=G_j(U,y_j)+O_{L^2}(d^{-1})}. \qquad (3)
$$
Discarding the other site’s derivatives using a uniform bound over all protocols would be too crude for (3). We therefore consider only the protocols actually selected.

Let $T_j(V)$ be the optimal protocol at site $j$ for circuit $V$, with a fixed tie-breaking rule. If $V$ is Haar and $k\ne j$, then
$$
 \|p_{j,T_j(V)}^{[k]}(V)\|_{4}\le C/d . \qquad (4)
$$
Indeed, left-multiply $V$ by $I_2\otimes W$ acting outside output $j$, with $W\sim\mathrm{Haar}(SU(d/2))$. This leaves $Y_{ji}$ and the selected protocol unchanged. With right derivatives, $p^{[k]}$ becomes a normalized trace linear in $W^\dagger P_{ki}^{\mathrm{rest}}W$, where $P_{ki}^{\mathrm{rest}}$ is a traceless Pauli on the remaining system. Thus its mean over $W$ is zero and its Lipschitz constant is at most $C/\sqrt d$, including the embedding factor $\sqrt2$. Concentration proves (4).

Construct the endpoint $U_*$ of the two-site flow and the endpoint $U_*^{(j)}$ of the flow moving only site $j$ from the same initial point. Both endpoints are Haar. The difference of the two maxima lies between the differences of fixed scores obtained using the protocol optimal at each endpoint. By (2) each fixed score difference equals
$p_{jT}^{[k]}(U)\cdot(y_k-z_k)+O_{L^2}(d^{-1})$.
For the two endpoint optimizers, (4) and the uniform estimate along the path show that the derivatives at the other site, evaluated at the initial point, are also $O_{L^4}(d^{-1})$. Hölder gives $O_{L^2}(d^{-1})$ for the difference of the maxima. Applying the one-site version of (2) to the one-site flow proves (3).

Also $X_a^*(dD)=(d/2)\Gamma(c_a^0,D)$ has mean zero and $L^p$ norm $O(d^{-1})$. Hence
$$
 dD(U_*)=dD(U)+O_{L^2}(d^{-1}),\qquad
 d^2 B_d(U_*)=q(y_1)-q(y_2)+O_{L^2}(d^{-1}),
 \qquad (5)
$$
where $q(w)=\|w\|^2-9$. The second estimate uses (1) and $\|D\|_2=O(1/d)$.


## First question — sign and boundedness of the coefficient

Let $w\sim N(0,I_9)$ and let $\mathbb E_w$ denote averaging with $U$ fixed. Since $\mathbb E_w q^2=18$, define
$$
 m_j(U)=\mathbb E_w G_j(U,w),\qquad
 a_j(U)=\frac1{18}\mathbb E_w[q(w)G_j(U,w)],\qquad
 \bar a_d=\mathbb E_U a_j(U)
$$
The last quantity is the same for both sites by exchange symmetry. Gaussian integration by parts and convexity give
$$
 18a_j=\mathbb E_w[w\cdot\nabla_w G_j]
 =\int_{\mathbb R^9}\varphi_9(w)\,d(\Delta_wG_j)(w)\ge0 .
$$
Here $\varphi_9$ is the standard Gaussian density. The Laplacian is Euclidean and we use the distributional derivative of a convex piecewise linear function. For a single affine function with no switching, this quantity would vanish. Also $a_j\le K_0\mathbb E|w|/18$.

By (3), (5) and $\|dH\|_2=O(1)$,
$$
 \begin{aligned}
 d^3\mathbb E HB_d
 &=\mathbb E[(G_1(U,y_1)-G_2(U,y_2))(q(y_1)-q(y_2))]+O(d^{-1})\\
 &=36\bar a_d+O(d^{-1}).
 \end{aligned}
$$
Even though the two sites share $U$, conditional independence of $y_1,y_2$ removes the cross terms. Substituting $d^4u_d=36+O(d^{-2})$ gives
$$
 \boxed{\frac{b_d}{\sqrt d}=\sqrt d\,\bar a_d+O(d^{-1/2})}.
 \qquad (6)
$$
Thus $b_d\ge-C$. Boundedness of the normalized coefficient is equivalent to $\bar a_d=O(d^{-1/2})$, and the existence of a finite limit is equivalent to convergence of $\sqrt d\,\bar a_d$. In this representation the error still tends to zero after normalization.

### An alternative proof through switching of the original measurement trees

Write $h_{j,\beta}=\beta^{-1}\log\sum_T e^{\beta f_{jT}}$ and assign weights to protocols proportional to $e^{\beta f_{jT}}$. Let $\operatorname{Var}_{T,\beta}$ denote the variance under these weights. For fixed $d$ set
$$
 \mathcal K_d=\lim_{\beta\to\infty}\sum_{a=1}^9
 \mathbb E\big[\beta\operatorname{Var}_{T,\beta}\Gamma(c^0_{1a},f_{1T})\big]
$$
Then
$$
 \boxed{\frac{b_d}{\sqrt d}=\frac{d^{3/2}}{72}\mathcal K_d+O(d^{-1/2})}.
 \qquad (7)
$$
In particular, the necessary and sufficient estimate for a uniform upper bound is $\mathcal K_d=O(d^{-3/2})$. The protocol weights here smooth the mathematical maximum. They are distinct from the probabilities of physical measurement outcomes.

For the proof, write $X^*_{ja}$ with explicit site indices. We have $\mathbb E z_{ja}\phi=\mathbb E X^*_{ja}\phi$ and $\sum_a X^*_{ja}z_{ja}=4Q_j$. The latter follows by summing $d\Gamma(c,c)/2=1-\tau(pYpY)$ over the direct coordinates. Integrating by parts twice gives
$$
 d^2\mathbb E J\phi=4\mathbb E D\phi+
 \sum_{a=1}^9 \mathbb E[((X^*_{1a})^2-(X^*_{2a})^2)\phi].
$$
Take $\phi=h_{1,\beta}-h_{2,\beta}$. For the same site, the second derivative equals the mean second derivative of the fixed protocols plus $\beta\operatorname{Var}_{T,\beta}(\Gamma(c^0_{ja},f_{jT}))/4$. By the gradient and Hessian bounds the former is uniformly $O(d^{-2})$. For different sites, apply the averaging argument of (4) to $\mathbb E (X^*_{ka})^2h_{j,\beta}=\mathbb E z_{ka} X^*_{ka}h_{j,\beta}$. The weights are also invariant under rotations of the remaining outputs, giving $O(d^{-2})$. The smoothed scores and weighted averages of the fixed-protocol derivatives have limits at fixed $d$. This identity therefore gives existence of the limit defining $\mathcal K_d$. Site exchange yields
$$
 d^2\mathbb E HJ=4\mathbb E HD+\tfrac12\mathcal K_d+O(d^{-2}).
$$
By $\mathbb E HD=O(d^{-5/2})$ and the definition of $B_d$,
$d^2 b_du_d=\mathcal K_d/2+O(d^{-2})$. Using $b_d=O(d)$ proves (7).


## Second question — splitting the integral into three nonnegative terms

Set $R_j(U,w)=G_j(U,w)-m_j(U)-a_j(U)q(w)$. At fixed $U$, $R_j$ is orthogonal to $1,q$. The following three quantities can all be defined without integrating the heat semigroup over infinite time.
$$
 \begin{aligned}
 M_d&=d\,\mathbb E_U[m_1-m_2-\alpha_d dD]^2,\\
 T_d&=36d\,\operatorname{Var}_U(a_1),\\
 W_d&=2d\,\mathbb E_{U,w}R_1(U,w)^2 .
 \end{aligned}
$$
The term $M_d$ measures the site difference after averaging over direct correlations. The term $T_d$ captures variation across circuits in the coefficient of the quadratic response to direct correlations, and $W_d$ measures the fluctuations left unexplained by that quadratic response. In particular, $W_d$ includes linear responses and directional differences in quadratic response.

**Comparison of square roots**
$$
 \boxed{\left|\sqrt{I_d}-\sqrt{M_d+T_d+W_d}\right|\le C d^{-1/2}} .
 \qquad (8)
$$
Indeed, (3), (5) and (6) give
$$
 d^{3/2}L_d(U_*)=\sqrt d\,[G_1-G_2-\alpha_d dD
 -\bar a_d(q(y_1)-q(y_2))]+O_{L^2}(d^{-1/2}).
$$
Conditioning on $U$ and using orthogonality and the independence of $y_1,y_2$, the squared norm of the leading term on the right is $M_d+T_d+W_d$. The squared norm on the left is $I_d$ because the endpoint is Haar. The reverse triangle inequality proves (8). Without first proving boundedness we cannot remove the square roots and claim additive error $o(1)$.

Thus the integral is bounded if and only if all three terms are bounded. It converges to a finite constant if and only if the **sum of the three terms** converges to a finite constant. Convergence of each term is sufficient but unnecessary. Furthermore,
$$
 \boxed{
 \left|\sqrt{d^3V_d}
 -\sqrt{M_d+2d\,\mathbb E_U\operatorname{Var}_wG_1(U,w)}\right|
 \le C d^{-1/2}} .
 \qquad (9)
$$
This follows from the same calculation without subtracting the $B_d$ direction. We have $2d\,\mathbb E_U\operatorname{Var}_wG_1=36d\bar a_d^2+T_d+W_d$. These comparisons retain the original maximization. They require no assumption that independent Gaussian fields approximate the direct and remaining correlations.

### Uniform short-time bounds

We have the following estimate.
$$
 c\le C_d(0)\le64,\qquad
 0\le C_d(t)-C_d(t+s)\le C\sqrt{s}\quad(s,t\ge0).
 \qquad (10)
$$
The upper bound follows from $\|\nabla H\|\le8/\sqrt d$ and the fact that projection through degree two does not increase gradient energy. For the lower bound we use the proof of Theorem 1 of the previous note. There we constructed a bounded positive semidefinite operator $M$ annihilating the gradients of $D$ and of the 18 direct correlations. We showed that $d\langle\nabla H,M\nabla H\rangle$ is bounded below by a positive constant with high probability. Since $B_d$ is also a function of these features, the same quadratic form can be written using $\langle\nabla L_d,M\nabla L_d\rangle$.

To prove the difference bound, let $Z$ be the gradient of $h_{1,\beta}-h_{2,\beta}$ expressed in an invariant orthonormal frame. Then $\|Z\|_\infty\le C/\sqrt d$ and
$$
 \mathbb E\|\nabla Z\|_{\mathrm{HS}}\le C\sqrt d .
$$
Indeed, the Hessian of a fixed protocol has HS norm $\sqrt{d^2-1}\,O(1/d)=O(1)$. Its positive semidefinite smoothing correction is bounded by the trace. At each site the integrated trace is at most $2d\,\mathbb E\max_T|f_{jT}|=O(\sqrt d)$ by $\int\Delta h_{j,\beta}=0$ and $\Delta f_{jT}=-2df_{jT}$. The connection terms from differentiating the frame are $O(1)$ by $\nabla_{E_i}E_j=[E_i,E_j]/2$ and $\sum_i\|[E_i,K]\|^2=2d\|K\|^2$.

Nonnegative Ricci curvature gives, for any smooth vector-valued function $\psi$,
$$
 2r\|\nabla P_r\psi\|_{\mathrm{HS}}^2
 \le P_r\|\psi\|^2-\|P_r\psi\|^2 .
$$
Write the right-hand side as $2\int_0^r P_u\|\nabla P_{r-u}\psi\|_{\mathrm{HS}}^2\,du$ and apply the gradient contraction from Bochner’s formula componentwise. With $\|\psi\|_\infty\le1$, integrate by parts, integrate from $0$ to $r$ and take the dual to obtain
$$
 \|Z-P_r Z\|_{L^1}\le\sqrt{2r}\,\mathbb E\|\nabla Z\|_{\mathrm{HS}}.
$$
Invariant derivatives commute with the heat semigroup. Set $r=s/d^2$ and bound $d\,\mathbb E\langle Z,Z-P_rZ\rangle$ by the preceding estimate to obtain $C\sqrt{s}$. At fixed $d$ we may take $\beta\to\infty$. Passing from $H$ to $L_d$ does not increase the squared norm at any eigenvalue, and the weight in each difference is $\lambda e^{-t\lambda/d^2}(1-e^{-s\lambda/d^2})\ge0$. This proves (10).

Consequently, a fixed interval near zero has uniformly positive area. Also, every subsequence admits a locally uniformly convergent subsequence. Uniqueness of the limit for the full sequence and control of the infinite-time tail remain separate issues. On the high-eigenvalue side we improve the earlier estimate. For $K>0$,
$$
 d^3\sum_{\lambda\ge Kd^2}\|L_{d,\lambda}\|_2^2\le C K^{-3/2}
$$
Indeed, the relevant weight $1-e^{-\lambda/(Kd^2)}$ in the sum for $C_d(0)-C_d(1/K)$ is at least $1-e^{-1}$. The outstanding difficulty is the regime in which $\lambda/d^2$ approaches zero.


## Quantitative constraints linking the two questions

Set $\epsilon_d=\log\log d/\log d$. For sufficiently large $d$ we have, with absolute constants,
$$
 \boxed{
 c\exp(-C/\bar a_d^2)-\frac C{d^2}
 \ \le\ \frac{I_d}{d}\ \le\
 C(\epsilon_d+\bar a_d)}
 \qquad (11)
$$
Interpret the exponential term as zero when $\bar a_d=0$.

### Upper bound

Let $S_j(U,w)=\max_T\{d\langle v_T^\perp,c_j^\perp(U)\rangle+v_T^0\cdot w\}$. The second moment gives $\mathbb E p_{jT}^{[j]}=d^2v_T^0/(d^2-1)$. Concentration over all protocols and Hölder give
$$
 \|G_j(U,w)-S_j(U,w)\|_{L^2(U,w)}
 \le\|\,\sup_T|p_{jT}^{[j]}-v_T^0|\,\|_{4}\ \|w-z_j\|_4
 \le C/\sqrt d .
$$
For fixed direct correlations the estimate in the proof of Theorem 2 of the preceding note gives
$\sup_w\operatorname{Var}_U S_j(U,w)\le C\epsilon_d$.
The proof decomposed each measurement tree into at most $d$ leaves. It bounded the low-eigenvalue part using the fact that there are at most $\exp[O(\log^2 d)]$ distinct leaves and the Clifford symmetry on $B$, then used a gradient estimate for the remainder. Thus
$$
 \mathbb E_w\operatorname{Var}_U G_j(U,w)\le C\epsilon_d .
$$
The function $g(w)=\mathbb E_U G_j(U,w)$ is convex and $K_0$-Lipschitz. It satisfies $g(w)\ge g(0)$. Indeed, left multiplication by an output Pauli permutes the protocols over which we optimize and induces the same sign changes on $z_j$ and its derivatives. Thus $g$ is invariant under four sign changes, and the transformed values of $w$ average to zero.

Set $f(w)=g(w)-g(0)$. Then $0\le f\le K_0|w|$, and convexity and integration by parts give
$$
 \mathbb E f\le \mathbb E[w\cdot\nabla g(w)]=18\bar a_d,\qquad
 \mathbb E[|w|^2 f]=18\bar a_d+9\mathbb E f .
$$
Thus $f^2\le K_0(1+|w|^2) f$ gives $\operatorname{Var}_w g\le C\bar a_d$. By the law of total variance and (3),
$$
 I_d/d\le d^2 V_d\le d^2\mathbb E H^2\le C(\epsilon_d+\bar a_d).
$$
We make no assumption that $G_1,G_2$ are independent.

### Lower bound

By (8) and conditional Jensen,
$$
 \sqrt{I_d/d}+C/d
 \ge\sqrt{2\operatorname{Var}_w(g(w)-\bar a_d q(w))}.
$$
Indeed, retain just the $W_d$ term and average $R_j$ over $U$. Let $a=\bar a_d>0$ and $r=|w|$. The centered function satisfies
$$
 g(w)-\mathbb E_w g-aq(w)\le K_0 r-a(r^2-9).
$$
Since $a\le K_0\mathbb E|w|/18$, for a sufficiently large absolute constant $K_1$ the right-hand side is at most $-1$ whenever $r\ge K_1/a$. The probability that the first standard Gaussian coordinate alone lies in $[K_1/a,K_1/a+1]$ is at least $c\exp(-C/a^2)$. This also lower-bounds the variance of the centered expression in the preceding estimate, giving the lower bound in (11).

### Consequences

Equations (6) and (11) imply
$$
 \boxed{I_d=o(d)\quad\Longleftrightarrow\quad b_d=o(d)
 \quad\Longleftrightarrow\quad V_d=o(d^{-2})}.
$$
Moreover, if $I_d=O(1)$, then $\exp(-C/\bar a_d^2)\le C'/d$, giving $b_d=O(d/\sqrt{\log d})$. Conversely, $b_d=O(\sqrt d)$ gives $I_d=O(d\log\log d/\log d)$. Even assuming a solution to either question leaves the bound on the other too weak.

For example, the constraints still allow $\bar a_d\asymp d^{-1/4}$ together with $I_d=O(1)$. This illustrates the precision of the inequalities. We make no claim that this combination occurs in the actual optimization.


## Observables excluded as sources of divergence

In the model with all measurement trees, choose a single normalized trace $F$ of fixed length. Specifically, take $\tau$ of a product containing equal numbers of $U,U^\dagger$ and deterministic matrices of bounded operator norm. Mixtures are also allowed if lengths and operator norms are uniformly bounded and the sum of the absolute coefficients stays bounded. Then
$$
 \boxed{|\mathbb E L_d F|\le C d^{-21/8}}. \qquad (12)
$$
Thus if $\operatorname{sd}F\asymp d^{-1}$, the contribution to $I_d$ of projection onto the single direction $F$ is
$$
 d^3\frac{|\mathbb E L_d F|^2}{\operatorname{Var}F}
 =O(d^{-1/4})\longrightarrow0 .
$$
Under these restrictions a single fixed-length trace cannot capture a slow component. This argument does not cover magnifying observables of small variance or summing over a growing number of directions.

### The inverse Laplacian at finite degree

Separate the real and imaginary parts and center $F$. We may average over left and right actions of independent Cliffords on output sites 1 and 2 and independent Cliffords on inputs $A,B$. Inner products with $H,D,J,Q_j,h_j$ remain unchanged. Below $F$ denotes the averaged quantity.

The function $P=d(-\Delta)^{-1}F$ is also a bounded mixture of the same type. To see this, fix the degree $r$ on each side. The positive and absolute negative parts of the highest weight $\mu$ of a global-phase-invariant irreducible representation are partitions of the same integer $m\le r$. Indeed, each weight of the tensor product is a difference of two sums of $r$ standard basis vectors. Thus the number of highest weights is bounded independently of $d$. The eigenvalue formula
$\lambda=\sum_i\mu_i^2+\sum_{i<j}(\mu_i-\mu_j)$
gives $1\le\lambda/d\le C_r$ off the constant subspace. Interpolate $-1/\log x$ by a polynomial at the points $e^{-\lambda/d}$. Their number is bounded, as are the derivatives up to the required order on $[e^{-C_r},e^{-1}]$. Newton divided differences therefore give bounded polynomial coefficients even as points coalesce. Thus $P$ is a linear combination with bounded coefficients of finitely many heat averages $P_{k/d}F$. Each heat average is a probability mixture of isometric group translations, proving the claim.

### Comparing perturbed maxima

Fix site $j$ and set
$$
 Z_j=d\,\Gamma(c_j,P),\qquad
 g_T=f_{jT}+t d\,\Gamma(f_{jT},P),\qquad
 W_j(t)=\mathbb E\max_T g_T
$$
for $|t|\le1$. Right derivatives of normalized traces take commutator form. Contracting two gradients and multiplying by $d$ again produces a bounded mixture of normalized traces of fixed length. Indeed, cycling the right-derivative insertions at $U,U^\dagger$ through the product expresses each differentiated conjugation as a commutator. Central insertions vanish by phase invariance. The same bounds hold for $g_T$ because the operator norms of $B_{Ti}$ are uniformly bounded. Each coordinate of $c_j+tZ_j$ has zero mean by Pauli sign symmetry and variance $O(d^{-2})$.

For smooth $\psi$ we can write
$$
 \mathbb E[g_T\psi(g)]=\sum_S\mathbb E[\mathcal S_{TS}\partial_S\psi(g)],
 \qquad
 \mathcal S_{TS}=\Gamma((-\Delta)^{-1}g_T,g_S)
$$
Here $S,T$ denote measurement protocols. The matrix $\mathbb E\mathcal S$ is the covariance. By the inverse Laplacian estimate above and the first and second derivative bounds, each entry is $O(d^{-5/2})$-Lipschitz. There are at most $\exp[O(d)]$ pairs of protocols, so
$\mathbb E\max_{T,S}|\mathcal S_{TS}-\mathbb E\mathcal S_{TS}|=O(d^{-5/2})$。
Use this estimate with square-root interpolation against a separately sampled Gaussian family of the same covariance. Smooth the maximum by log-sum-exp at inverse temperature $\beta$. The sum of absolute Hessian entries is at most $2\beta$. Differentiating the interpolation and integrating by parts under both laws bounds the difference by
$2\log M_N/\beta+C\beta d^{-5/2}$. Taking $\beta=d^{7/4}$ gives comparison error $O(d^{-3/4})$.

By the left and right symmetries of $F$ and equivariance of the gradient contraction, the covariance of $c_j+tZ_j$ is scalar on each of two blocks, the nine direct coordinates and the rest. Pauli signs make distinct coordinates orthogonal and local Cliffords act transitively on the axes of each block. By $\|v_T\|\le\sqrt3$ and the coordinate variances, dropping the direct coordinates costs $O(d^{-1})$. The remaining Gaussian family has the law of a scalar multiple of the family at $t=0$. With $\bar Q=\mathbb E Q_j$ we have
$$
 \mathbb E\langle c_j,Z_j\rangle
 =\tfrac d2\mathbb E\Gamma(Q_j,P)
 =\tfrac{d^2}2\mathbb E Q_j F,\qquad
 \mathbb E\|Z_j\|^2=O(1).
$$
Including the direct coordinates changes each second moment by $O(d^{-2})$. Hence uniformly on a small fixed interval,
$$
 W_j(t)=m_d\sqrt{1+2A_j^*t+O(t^2)}+O(d^{-3/4}),\quad
 m_d=\mathbb E h_j=O(d^{-1/2}),\quad
 A_j^*=\frac{d^2\mathbb E Q_jF}{2\bar Q}=O(1).
$$
By convexity of $W_j$, the difference quotients at $t=\pm d^{-1/8}$ give
$$
 W_j'(0)=m_d A_j^*+O(d^{-5/8}) .
$$
On the other hand, differentiating the optimal protocol’s score almost everywhere and integrating by parts gives $W_j'(0)=d^2\mathbb E h_jF$. Subtracting the two sites yields
$$
 \mathbb E HF=\frac{m_d}{2\bar Q}\mathbb E DF+O(d^{-21/8}) .
$$
Applying the same formula with $F=D$ and using $q_d\asymp d^{-2}$ and $\mathbb E DF=O(d^{-2})$ lets us replace the coefficient by $\alpha_d$.

Finally, for each direct coordinate $c$,
$\mathbb E[c^2 F]=(2/d)\mathbb E[c\,\Gamma(c,P)]$.
Since $\mathbb E c=0$, $\|c\|_2=O(d^{-1})$ and the centered $\Gamma(c,P)$ has $L^2$ norm $O(d^{-2})$, we get $\mathbb E JF=O(d^{-4})$. This also implies $b_d\mathbb E B_d F=O(d^{-3})$, proving (12).


## Bounded contribution from persistence of the same measurement tree

We now split the correlation integral by labeling each circuit with its actual optimal measurement tree. Let $T_j(U)$ be the uniquely selected optimizer specified above.

### Probability that a particular protocol is optimal

For some $c_0>0$ we have $\mathbb E h_j\ge c_0/\sqrt d$. To see this, measure all early radiation in the $Z$ basis. At each outcome choose a Clifford aligning the sign of the output $Z$ correlation and making the sum for the other two axes nonnegative. For two orthogonal Haar columns $u_0,u_1$ and $x_i=u_i^\dagger P_{jZ}u_i$, the mean is at least $\tfrac12\mathbb E|x_0-x_1|$. The claim follows from $\mathbb E[x_1\mid u_0]=-x_0/(d-1)$ and $(1+x_0)/2\sim\mathrm{Beta}(d/2,d/2)$.

A fixed protocol $T$ has mean score zero. Applying concentration to both scores gives
$$
 \begin{aligned}
 \Pr\{T_j=T\}
 &\le\Pr\{h_j<c_0/(2\sqrt d)\}
 +\Pr\{f_{jT}\ge c_0/(2\sqrt d)\}\\
 &\le C e^{-c d}.
 \end{aligned}
$$
After decreasing the constant, any label grouping $\exp(o(d))$ protocols in advance therefore has probability at most $e^{-cd}$. Protocols with exactly the same score function may be represented by a single protocol from the outset.

### Probability of matching labels under the heat coupling

Let $U$ be Haar and let $V$ evolve from $U$ under the heat semigroup for time $r=s/d^2$. This coupling differs from the flow separating direct correlations above. Write $A_i$ for the label regions and $p_i$ for their probabilities. The log-Sobolev constant $2/d$ gives heat semigroup hypercontractivity,
$\|P_{r/2}f\|_2\le\|f\|_{1+e^{-dr/2}}$.
Indeed, with $p(t)=1+(p(0)-1)e^{dt}$ differentiate $\log\|P_tf\|_{p(t)}$ and apply the log-Sobolev inequality to $|P_tf|^{p(t)/2}$. The derivative is nonpositive. Thus
$$
 \begin{aligned}
 \Pr\{\text{the two labels agree}\}
 &=\sum_i\|P_{r/2}\mathbf1_{A_i}\|_2^2
 \le\sum_i p_i^{2/(1+e^{-dr/2})}\\
 &\le(\max_i p_i)^{\tanh(s/(4d))}
 \le \exp[-c'\min(s,d)] .
 \end{aligned}
$$
This applies when the label is the actual pair of optimal trees $(T_1,T_2)$, since each region has probability bounded above by that for a single site.

### Centering and integration over infinite time

Express $Z=\sqrt d\,\nabla L_d$ in an invariant frame. Each derivative integrates to zero under Haar measure, so $\mathbb E Z=0$ and $C_d(s)=\mathbb E\langle Z(U),Z(V)\rangle$. We have $\|Z\|_{L^4}\le C$. Indeed, $\sqrt d\,\nabla H$ and $\sqrt d\,\nabla D$ are pointwise bounded, and $\sqrt d\,\nabla J$ is a sum of products of direct coordinates and their gradients with the stated scaling, hence has $L^4$ norm $O(d^{-1})$. The bound $b_d=O(d)$ suffices.

With $Z_i=\mathbf1_{A_i}Z$, decompose the correlation as follows.
$$
 \begin{aligned}
 C^{=}_d(s)&=\sum_i\left(\langle Z_i,P_{s/d^2}Z_i\rangle_{L^2}
                   -\|\mathbb E Z_i\|^2\right),\\
 C^{\ne}_d(s)&=C_d(s)-C^{=}_d(s).
 \end{aligned}
$$
The first term is the gradient inner product on matching labels, minus the contribution from two independent samples. The second is the corresponding centered term across different labels. The subtraction is necessary because even at infinite time two independent samples can have the same label.

Each diagonal term is nonnegative by the spectral representation. For $0\le s\le d$ the centering subtracts a nonnegative quantity. Hence Hölder and the matching probability give $0\le C^{=}_d(s)\le Ce^{-c's/2}$. For $s\ge d$ use the spectral gap of at least $d/2$ on each centered term to get
$$
 0\le C^{=}_d(s)\le C^{=}_d(d)e^{-(s-d)/(2d)} .
$$
Consequently,
$$
 \boxed{\int_0^\infty C^{=}_d(s)\,ds\le C,\qquad
 \lim_{S\to\infty}\limsup_{d\to\infty}\int_S^\infty C^{=}_d(s)\,ds=0 .}
$$
The final part is bounded by $2dCe^{-c'd/2}$. Thus if $I_d$ is unbounded, the integral of the centered inner products between distinct optimal trees must be unbounded above. The function $C^{\ne}_d$ itself can have either sign. Rapid switching of optimal trees alone does not establish fast decay of the full $C_d$.

### The same bound for subtrees occupying a constant fraction

Fix a depth $r_0$ and an outcome sign string. Use a representation reducing Pauli measurements to independent logical measurements on the current code space. At depth $r_0$ the code space has rank $m=d/2^{r_0}$. Label the circuit by this space together with the continuation used inside it. In this argument $r_0$ is independent of $d$.

For a fixed code space let $h_{\mathrm{branch}}$ be the maximum unnormalized branch correlation score over continuations. The operator at each leaf is supported on the code space, and the sum defining the adjoint Pauli has operator norm at most one. A fixed protocol has coefficient norm at most $\sqrt{3m/d}$, so both its score and the maximum are $C\sqrt m/d$-Lipschitz. Measuring all logical Paulis down to $m$ rank-one projectors $\Pi_\ell$ and preparing $\pm X$ at each already gives $\mathbb E h_{\mathrm{branch}}\ge c m/d^{3/2}$. Indeed, the squared HS norm of the component of each projector that is nonidentity on output $j$ is
$$
 1-\tfrac12\operatorname{Tr}[(\operatorname{Tr}_{j}\Pi_\ell)^2]\ge1/2.
$$
Thus before sign selection each linear score has variance at least $1/[2d(d^2-1)]$ and fourth moment at most $O(d^{-6})$. The latter follows from concentration and the Lipschitz constant $O(d^{-1})$. Hölder gives mean absolute value $\Omega(d^{-3/2})$, and signs can be chosen separately at each leaf.

A fixed subtree has mean zero, so the preceding two-event bound gives probability at most $Ce^{-cm}$ of being optimal. An optimal tree must also be optimal in each branch it reaches, since otherwise replacing just that branch would improve the whole tree. At fixed depth a specified subtree label therefore has probability at most $e^{-c_{r_0}d}$, and the centered matching contribution has bounded integral. This is not a uniform claim for all small subtrees shrinking with depth.


### Reducing the two open upper bounds to one finite-time test

The matching-label bound also applies to the simpler $Z^H=\sqrt d\,\nabla H$. Set $r_d=6d\log d$ and use the optimal tree at site 1 as the label. The following quantity involves none of $b_d,\alpha_d,L_d$.
$$
 \mathcal X_d=\int_0^{r_d}\mathbb E\!\left[
  \mathbf1_{\{T_1(U)\ne T_1(V_s)\}}
  \langle Z^H(U),Z^H(V_s)\rangle\right]ds ,
 \qquad V_s\mid U\sim P_{s/d^2}(U,\cdot).
$$
Compare gradients in the same invariant frame. The integral of the full correlation for $H$ is $d^3\mathbb E H^2$. By the spectral gap and $\|Z^H\|_\infty\le8$, the tail beyond $r_d$ is at most $128d\,e^{-r_d/(2d)}=O(d^{-2})$. On the finite interval $[0,r_d]$ the matching-label contribution is $O(1)$ by integration of the matching probability. No centering is needed over finite time. Also $d^3\alpha_d^2 q_d=O(1)$. Thus
$$
 \boxed{d^3V_d=\mathcal X_d+O(1),\qquad
 V_d=\Theta(d^{-3})\iff\limsup_{d\to\infty}\mathcal X_d<\infty.}
$$
The integral $\mathcal X_d$ retains the sign of the correlation. Taking absolute values could lose cancellations. The upper bound required by this finite-time test remains unproved, and the $O(1)$ error also prevents us from determining a limit.

### Matching prefixes have bounded contribution even with any fixed number of final qubits unrestricted

Define the *prefix* by specifying measurements on every outcome path until $k$ logical qubits remain. Fix any $k\ge1$. On each branch choose logical coordinates deterministically from the previous measurement record and absorb Cliffords into the measurement axes. A label recording only the prefix can cover exponentially many continuations. Even so,
$$
 \sup_{\sigma}\Pr\{\text{the optimal protocol has prefix }\sigma\}
 \le C_k e^{-c_k d}.
 \qquad (13)
$$
Thus, even if we fully reoptimize the last $k$ qubits on every branch, the centered integral over unchanged prefixes is $O_k(1)$.

**Proof.** Fix a prefix $\sigma$ and let $h_\sigma$ be the maximum score subject to it. Remove the last specified stage of the prefix and denote by $h_{\sigma^-}$ the maximum obtained by optimizing from $k+1$ qubits onward. We show that the gap between the two means is at least $\delta_k/\sqrt d$.

First consider an auxiliary problem with independent $N(0,1/(d^2-1))$ variables on the active coordinates in place of Haar correlations. For any fixed subset of protocols the error in the expected maximum under this substitution is uniformly $O(d^{-3/4})$. Indeed, $\Delta f_T=-2df_T$ gives the integration-by-parts kernel $\Gamma(f_T,f_S)/(2d)$. By concentration as above, after centering the expected absolute maximum over all protocol pairs is $O(d^{-5/2})$. Log-sum-exp smoothing and square-root interpolation give error at most $2\log M_N/\beta+C\beta d^{-5/2}$. Take $\beta=d^{7/4}$. See also the proof of (12) for details of the interpolation. Here we use it only for expectations.

At the stage where the measurement becomes unrestricted, each parent code space has rank $\ell=2^{k+1}$, stabilizer group $S$ and projector $\Pi$. There are $d/\ell$ parents. Let $\widetilde Q$ be a lift of the logical Pauli $Q$. The signed Pauli expansions
$$
 \Pi\widetilde Q=|S|^{-1}\sum_{g\in S}g\widetilde Q,\qquad |S|=d/\ell
$$
have disjoint coset supports for distinct logical Paulis. Thus for each reference axis $a$ and logical Pauli $Q$, including the logical identity, dividing the score coordinate by $\sqrt{\ell/d}/\sqrt{d^2-1}$ gives centered Gaussian variables $\xi_{aQ}$ independent within each parent. The variance is the fraction of the coset whose axis on output $j$ is nonidentity. Transposition and stabilizer signs leave the variance unchanged.

If the image of $S$ on output $j$ is nontrivial, this fraction is at least $1/2$ for every coset. If the image is trivial, $S$ acts only on the early radiation and exactly $1/4$ of the logical Paulis are inactive. In either case we may choose $Q$ anticommuting with the prescribed next nonidentity measurement $P$ and having variance at least $1/2$, since half the logical Paulis anticommute with that measurement.

After measuring $P$, the adjoint observables are block diagonal with respect to $P$ and the anticommuting $Q$ component vanishes. Thus the constrained parent maximum $Y$, in the units above, is independent of this particular $\xi_{aQ}$. Within a parent the coefficient norm of the adjoint Paulis is at most $\sqrt3$ and the logarithm of the number of choices is at most $C\ell$. Hence $\mathbb E Y\le C_0\sqrt\ell$. We have $Y\ge0$ because we can randomize the Pauli output or choose opposite preparation signs. Once we remove the constraint we may measure $Q$ and prepare $\pm a$ eigenstates according to the outcome, so the maximum is at least $\max(Y,|\xi_{aQ}|)$. Thus
$$
 \Pr\{Y\le2C_0\sqrt\ell,\quad|\xi_{aQ}|\ge(2C_0+1)\sqrt\ell\}
 \ge c e^{-C\ell}.
$$
On this event the improvement is at least $\sqrt\ell$. Summing expectations over the parents gives an improvement in the Gaussian problem of at least
$$
 \frac d\ell\frac{\sqrt{\ell/d}}{\sqrt{d^2-1}}\sqrt\ell\, c e^{-C\ell}
 \ge c e^{-C\ell}/\sqrt d .
$$
No independence across parents is necessary. With the prefix fixed we may choose the protocol separately in each parent. For fixed $k$ the two comparison errors together are eventually smaller than this gain, giving the required mean gap also in the Haar problem.

The difference $h_{\sigma^-}-h_\sigma$ is $C/\sqrt d$-Lipschitz. If the optimal protocol has prefix $\sigma$, the difference is zero, so concentration around the mean proves (13). This bounds **the probability of a specified prefix**. It makes no claim that the sum over all prefixes is small.


### Allowing a small number of different measurements in the prefix

Record the measurement axis of each node in the prefix as a string indexed by the outcome bits along the path from the root. Number the axes in each parent’s deterministic logical coordinates. The same index in different parents can represent different physical axes. We use Hamming distance on these records. At the stage with $n$ qubits remaining there are $d/2^n$ addresses and at most $4^n-1$ choices at each.

Let $D_k(U,V_s)$ count the addresses at which the prefix records of $U,V_s$ differ. For each fixed $k$ there exist $\eta_k,\gamma_k>0$ such that
$$
 \boxed{\Pr\{D_k(U,V_s)\le\eta_k\min(s,d)\}
 \le C_k e^{-\gamma_k\min(s,d)}.} \qquad (14)
$$
To prove this, independently hide each address with probability $\delta$. Assign cost $n\log4$ to hiding an address with $n$ qubits and let $B$ be the total cost. For fixed $0<\theta<1/2$,
$$
 \log\mathbb E_{\mathrm{mask}}e^{\theta B}
 \le\delta d\sum_{n\ge1}2^{-n}(4^{\theta n}-1)\le C_\theta\delta d .
$$
Bound the right-hand side of (13) by $e^{-c_0 d}$ for a small positive constant $c_0$. Choose $\delta>0$ sufficiently small that the probability of $B>c_0d/2$ is at most $e^{-c_1d}$. For all other masks, each visible label represents at most $e^{c_0d/2}$ original records, so the largest label probability is at most $e^{-c_0d/2}$. Apply the heat semigroup matching bound to these labels. Conversely, given two records, the probability of matching on their visible parts is $\delta^{D_k}$. Hence
$$
 \mathbb E \delta^{D_k}\le e^{-c_1d}+e^{-c_2\min(s,d)} .
$$
Choosing $\eta_k\log(1/\delta)<\min(c_1,c_2)/2$ and applying Markov’s inequality gives (14).

Thus in the finite-time test $\mathcal X_d$ we may replace the indicator, for any fixed $k$, by $\mathbf1_{\{D_k(U,V_s)>\eta_k\min(s,d)\}}$. Indeed, the absolute integral of the discarded term is bounded by $64 C_k\int_0^{6d\log d} e^{-\gamma_k\min(s,d)}ds=O_k(1)$. Consequently, if the normalized residual is unbounded, the divergence comes from pairs with measurements differing at least this extensively in the records, even after ignoring operations on the last $k$ qubits. A large number of record differences does not ensure a small inner product between decoding channels. This gap remains.

### A bound on close decoder coefficient vectors independent of the records

Since the same measurement tree admits different records, we also compare the score coefficients directly. Fix site $j$ and let $v(U)=v_{T_j(U)}$. For absolute constants $\eta,c>0$,
$$
 \boxed{\Pr\{\|v(U)-v(V_s)\|^2\le\eta\min(s/d,1)\}
 \le C e^{-c\min(s,d)}.} \qquad (15)
$$
This statement requires no choice of which initial measurements count as the same.

First, for any center $a$ the probability that the optimal coefficient vector lies in a ball of sufficiently small fixed radius $\delta>0$ is at most $Ce^{-cd}$. This is trivial if the ball contains no candidate. Otherwise fix a candidate $v_{T_0}$ in it. Each score in the ball equals $f_{jT_0}$ plus a difference with coefficient norm at most $2\delta$. This difference has mean zero and Lipschitz constant at most $C\delta/\sqrt d$. Thus on the event $h_j\ge c_0/(2\sqrt d)$ and $f_{jT_0}<c_0/(4\sqrt d)$, the probability of an optimizer in the ball, even after summing over all protocols, is at most
$\exp(Cd-c'd/\delta^2)$. The complementary event also has probability at most $Ce^{-cd}$, proving the claim.

Let $n$ be the real dimension of the coefficient space and set $g_v(x)=(4d/\pi)^{n/4}\exp(-2d\|x-v\|^2)$. This is a unit vector in $L^2(dx)$ with
$$
 \int g_v(x)g_w(x)\,dx=e^{-d\|v-w\|^2}.
$$
For independent Haar samples $U,U'$ the ball estimate bounds the expectation of this expression by $Ce^{-cd}$. Now set $F_x(U)=g_{v(U)}(x)$ and estimate the expectation for two samples coupled by the heat semigroup. With $p=1+e^{-s/(2d)}$ and $\theta=2/p-1=\tanh(s/(4d))$,
$$
 \begin{aligned}
 \mathbb E e^{-d\|v(U)-v(V_s)\|^2}
 &=\int\|P_{s/(2d^2)}F_x\|_2^2\,dx\\
 &\le\int\|F_x\|_p^2\,dx\\
 &\le\left(\int\|F_x\|_1^2\,dx\right)^\theta
       \left(\int\|F_x\|_2^2\,dx\right)^{1-\theta}
 \le (Ce^{-cd})^\theta .
 \end{aligned}
$$
The penultimate inequality uses interpolation between $L^1,L^2$ and Hölder. Since $g_v$ is nonnegative, the first integral in the last line is the expected inner product for independent samples. The second integral equals one. The constants have no dependence on the dimension $n$. Since $\theta\ge c'\min(s/d,1)$, Markov’s inequality gives (15).

Thus even if we discard every contribution to the finite-time test on which the event in (14) or (15) occurs at either site, the error is $O_k(1)$. Even with this refinement, the lower bound on $\|v(U)-v(V_s)\|^2$ in the range $1\ll s\ll d$ is only of order $s/d$. Integrability of the remaining inner products is still open.

## Supplement — an example where the upper-bound argument fails

**Only this section uses a comparison model restricting the available measurement trees. It gives no counterexample for the unrestricted protocol family.** We show how a branch can produce an intermediate decay rate even when the mean score, protocol count, early-radiation Clifford symmetry and suppression of direct correlations all meet the conditions of the previous note.

Let $m=d/2$. First measure output $j$ in the $Z$ basis, then maximize only over the following protocols.

- On the $+$ branch, measure all the early radiation down to rank one by adaptive Pauli measurements. Assign the $+X,-X$ eigenstates to half of the $m$ orthogonal outcomes each. Optimize both the tree and the assignment.
- On the $-$ branch, measure one nonidentity Pauli $q$ on the early radiation and return an eigenstate of $\pm Z$ according to the outcome. Optimize the measurement axis and sign.

Keep both branches. Write $Y_j=U^\dagger Z_jU$ and let $B$ denote the traceless observable assigning signs to the first branch’s measurement basis. The allowed family absorbs transposition. Since correlations with the identity output Pauli vanish, the optimal score for this family is
$$
 h_j^{\mathrm{sub}}=\frac12(F_j+M_{j,Z}/d),\quad
 F_j=\max_B\tau[(X\otimes B)Y_j],\quad
 M_{j,a}=\max_{q\ne I}|\operatorname{Tr}[(a\otimes q)Y_j]| .
$$
Every protocol has $v_T^0=0$. Cliffords on the early radiation preserve the family and the logarithm of its size is $\Theta(d)$. The original family supplies the upper bound and the sign choices in a fixed basis give the lower bound. The mean score is $\Theta(d^{-1/2})$. Indeed, pair the outcomes of a fixed basis and choose opposite signs. Each pair contributes
$|\tau[(X\otimes(|s\rangle\langle s|-|t\rangle\langle t|))Y_j]|$.
Before sign selection the variance is $4/[d(d^2-1)]$. The coefficient matrix has constant HS norm, so the Lipschitz constant is $O(1/d)$, giving fourth moment $O(d^{-6})$. By Hölder each pair’s mean absolute value is $\Omega(d^{-3/2})$. Summing $d/4$ pairs gives the lower bound. The same concentration estimate as before gives the upper bound.

This model indeed satisfies $b_d^{\mathrm{sub}}=O(\sqrt d)$. Each fixed protocol’s direct derivative $p_{jT}^{[j]}$ has zero mean, and the expected maximum norm over all protocols is $O(d^{-1/2})$. Since the proof of (6) also applies to this family, $\bar a_d^{\mathrm{sub}}=O(d^{-1/2})$.

However, for $H^{\mathrm{sub}}=h_1^{\mathrm{sub}}-h_2^{\mathrm{sub}}$ and any measurable predictor $\phi$,
$$
 \mathbb E(H^{\mathrm{sub}}-\phi(D,J))^2
 \ge \frac1{16d^2}\mathbb E
 (M_{1,Z}-M_{2,Z}-M_{1,Y}+M_{2,Y})^2 .
$$
Right multiplication by a 90-degree rotation around the input $X$ axis leaves $F_j,D,J$ unchanged and takes $M_{j,Z}$ to $M_{j,Y}$. Apply the $L^2$ triangle inequality to the difference between the prediction errors before and after rotation.


### Lower bound for the fluctuations of the maximum

Let $p=m^2-1$ and choose $u_p$ satisfying $2p\Pr\{G>u_p\}=1$, where $G$ is standard normal. Integration by parts in the standard normal tail gives $\Pr(G>u)\sim e^{-u^2/2}/(u\sqrt{2\pi})$, so $u_p^2\sim4\log d$. For the absolute maximum $M$ of $p$ independent standard normals we have $2p\Pr(G>u_p+x/u_p)\to e^{-x}$, hence $\Pr(u_p(M-u_p)\le x)\to\exp(-e^{-x})$.

We now show that the maxima in the four groups of actual Haar inputs also converge jointly under this normalization to four independent Gumbel variables. Denote the $4p$ traces before sign selection by $x_\alpha$. Their covariance is $d^2I/(d^2-1)$, and $\Delta x_\alpha=-2dx_\alpha$. For $K_{\alpha\beta}=\Gamma(x_\alpha,x_\beta)/(2d)$ we have
$$
 \mathbb E\max_{\alpha,\beta}|K_{\alpha\beta}-\delta_{\alpha\beta}|
 \le C\sqrt{\log d}/d .
$$
This follows by applying concentration for fixed-length traces to the centered terms and summing over polynomially many pairs.

Interpolate with an independent standard Gaussian vector $g$ using $\sqrt t x+\sqrt{1-t}g$. Integrating by parts under both Haar and Gaussian measures gives, for smooth test functions $\psi$,
$$
 |\mathbb E\psi(x)-\mathbb E\psi(g)|\le
 \tfrac12\mathbb E\max_{\alpha,\beta}|K_{\alpha\beta}-\delta_{\alpha\beta}|\,
 \sup_v\sum_{\alpha,\beta}|\partial_{\alpha\beta}\psi(v)|.
$$
Smooth the maximum of the $2p$ signed candidates in each group by $\beta^{-1}\log\sum e^{\beta x}$ with $\beta=(\log d)^2$. The gradient of each smoothed maximum has 1-norm at most one and the sum of the absolute Hessian entries is at most $2\beta$. Composing a fixed bounded smooth function with bounded first and second derivatives with the four normalized variables gives $O(u_p^2+\beta u_p)$ for the last supremum. The interpolation error is $O((\log d)^3/d)$ and the smoothing error is $O(u_p\log(2p)/\beta)=o(1)$. This proves joint convergence without assuming independence of the original coordinates.

A Gumbel variable is the negative logarithm of a mean-one exponential variable and has variance $\pi^2/6$. For instance, the moment generating function of the difference of two independent copies is $\Gamma(1+t)\Gamma(1-t)=\pi t/\sin(\pi t)$. Differentiating twice gives variance $\pi^2/3$ for the difference. Truncate the square, pass to the limit and then increase the cutoff to obtain
$$
 \boxed{\liminf_{d\to\infty}d^2\log d\
 \inf_\phi \mathbb E(H^{\mathrm{sub}}-\phi(D,J))^2\ge\frac{\pi^2}{96}} .
$$
Thus in this comparison model the normalized second term diverges at least as fast as $d/\log d$. Maximizing over polynomially many Paulis on just one part of the measurement tree produces slow fluctuations while eliminating the direct correlations entirely.

Under full optimization, however, the probability of selecting precisely the $-$ branch of this example is at most $Ce^{-cd}$. In the subtree estimate above this branch has rank $d/2$, and there are at most $2(m^2-1)$ choices of Pauli and sign. Their summed probability is still exponentially small. Thus the example itself cannot serve as a counterexample for full optimization. We do not rule out combinations of similar fluctuations from other protocols.


## What the proof establishes

Return to the full family of measurement trees. By (9) and the previous lower bound,
$$
 V_d=\Theta(d^{-3})
 \iff
 \begin{cases}
  \mathbb E_U[m_1-m_2-\alpha_d dD]^2=O(d^{-1}),\\
  \mathbb E_U\operatorname{Var}_w G_1(U,w)=O(d^{-1}).
 \end{cases}
$$
To test these two conditions, maximize the scores including first derivatives for each circuit and then average over nine variables. This avoids evaluating the infinite-time integral. Analytic upper bounds on these fluctuations are still needed, and the current estimates do not guarantee either condition. The first question of an upper bound and convergence in the positive direction and the second question of boundedness and convergence over all time remain open. Accordingly, this note leaves both the $\Theta(d^{-3})$ law for full optimization and the existence of a finite limit for the normalized residual unresolved.

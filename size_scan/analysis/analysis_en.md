# Recovery fidelity and rank reversals across radiation sites

## Main experiment and findings

Apply $U\sim{\mathrm{Haar}}(U(d))$, $d=2^N$ to one message qubit and $N-1$ interior qubits. The input forms a Bell pair with the reference, and the interior qubits form Bell pairs with the early radiation. The total system contains $2N$ qubits. For each candidate site we receive one output qubit and the same $m-1$ qubits of early radiation. The main experiment uses $m=N$ and the control uses $m=3$. As in the earlier exhaustive search, we compare fixed Clifford decoding with protocols that allow Pauli measurements and outcome-dependent Cliffords. We score the probability of a Bell projection of the reference and the decoded output, counting all outcomes. The upper bounds below hold even at finite $N$. Asymptotics refer to limits under the stated assumptions.

| Claim | Scope | Basis |
|---|---|---|
| The RMS of each decoder’s standard deviation across sites is at most $\sqrt{2}/d$. | Haar, both access regimes | Section 2 |
| The mean gain from reselecting the site is at most $4\sqrt{\log N}/d$. | Haar, both access regimes | Section 2 |
| The mean gain from allowing measurements scales as $\Theta(d^{-1/2})$. | Haar, all early radiation | Section 3 |
| The switch rate rises, correlation between the decoders falls, and the standard deviation across sites with measurements is about $0.60 d^{-3/2}$. | All early radiation, $N=2,3,4,5$ | Section 4, empirical only. Asymptotics remain open. |
| For Clifford circuits both decoders agree at every site. | Any $N,m$ | Section 5 |
| Non-Clifford circuits with the same amount of magic can differ in whether the winner changes. | All early radiation | Section 5 |
| The limiting switch rate for exact rankings and the asymptotics of the conditional gain can be derived. | **Only for three received qubits** | Section 6 and [integer enumeration](directions_en.md) |

This note presents derivations and numerical checks for this model. It has yet to undergo independent peer review, and we have made no assessment of priority in the literature.

## 1. Identities separating rank from spread

Let $F_j,A_j$ be the optimal fidelities at output $j$ of the same circuit, first for fixed decoding and then with measurements. Let $B_j=A_j-F_j\ge0$ denote the gain from allowing measurements at that site. Set $i=\arg\max F_j,\ k=\arg\max A_j$ and define the gain from reselecting the site as $L=A_k-A_i$. Then

$$
 L=\max_j\{(B_j-B_i)-(F_i-F_j)\}.
$$

For unique winners, $L>0$ is equivalent to a change of winner. A change occurs when a candidate’s **extra gain from measurement relative to the original winner** exceeds its initial deficit. Equal improvements across candidates preserve the ranking. The total improvement decomposes as $A_k-F_i=B_i+L$.

For $X=F,A$, let $\bar X$ be the within-circuit mean, $s_X=(N^{-1}\sum_j(X_j-\bar X)^2)^{1/2}$ the standard deviation across sites, and $Z^X_j=(X_j-\bar X)/s_X$ the standardized values. Then

$$
 \{i\ne k\}=\{\arg\max Z^F\ne\arg\max Z^A\},\qquad
 L=s_A(\max_j Z^A_j-Z^A_i).
$$

These identities hold circuit by circuit whenever both standard deviations are positive. Separate positive rescalings of the two columns leave their rankings unchanged. The standard deviations alone therefore cannot determine the switch rate. Conversely, for the same switch rate, a small $s_A$ can make the gain small. In general, $L\le \max A-\min A\le\sqrt{2N}\,s_A$. We require neither independence between $s_A$ and the standardized gain nor any assumption that multiplying medians gives the median of a product.

## 2. Concentration bounds that also hold with all early radiation

### Optimization preserves the Lipschitz bound

The normalized global state is a rearrangement of $|u\rangle={\mathrm{vec}}(U)/\sqrt d$. For a predetermined site and decoder, fidelity is the expectation of a measurement effect $0\le M\le I$ in that state. This representation includes partial traces and conditional operations once all outcomes are summed. Hence

$$
 |f_M(U)-f_M(V)|\le\sqrt{1-|\langle u|v\rangle|^2}
 \le \|u-v\|_2=\|U-V\|_{\mathrm{HS}}/\sqrt d .
$$

Here HS denotes the unnormalized Hilbert–Schmidt norm. The supremum of a family of functions with a common Lipschitz constant has the same bound. Thus the optimal fidelity $X_j$ at every site is $1/\sqrt d$-Lipschitz regardless of how rapidly the number of candidate decoding protocols grows.

### Bounds under Haar measure

Global phase invariance allows us to work on $SU(d)$. We follow the conventions of [Theorems 3.5 and 3.9 and Lemma 3.12 in Meckes’s lecture notes](https://www.math.ias.edu/files/wam/Haar_notes-revised.pdf). The log-Sobolev constant $2/d$ and the Herbst argument give, for $t\in\mathbb R$,

$$
 \log\mathbb E e^{t(X_j-\mu_X)}\le t^2/d^2,\qquad
 {\mathrm{Var}}(X_j)\le 2/d^2 .
$$

Output exchangeability makes $\mu_X$ independent of the site. We allow dependence among the outputs of the same circuit. The root mean square $S_X=\sqrt{\mathbb E s_X^2}$ satisfies

$$
 S_X^2={\mathrm{Var}}(X_1)-{\mathrm{Var}}(\bar X)\le 2/d^2.
$$

Write $R_X=\max_j X_j-\min_j X_j$. Bounding the exponential of the maximum by the sum of exponentials gives $\mathbb E\max_j(X_j-\mu_X)\le\inf_{t>0}[\log N/t+t/d^2]=2\sqrt{\log N}/d$. The minimum obeys an analogous estimate. Moreover, if $R_X>x$, some absolute deviation exceeds $x/2$, so

$$
 \boxed{\mathbb E L\le\mathbb E R_A\le4\sqrt{\log N}/d},\qquad
 \boxed{\Pr(L>x)\le\Pr(R_A>x)\le 2N\exp(-d^2x^2/16)}.
$$

We use natural logarithms. The probability of exceeding any fixed practical threshold $x>0$ tends to zero. This probabilistic upper bound need not hold for every individual circuit. If the switch rate is $p>0$, the conditional median given a switch is at most $4\sqrt{\log(4N/p)}/d$. This depends on $p$. For example, if $p$ stays bounded below by a positive constant, the conditional median is also $O(2^{-N}\sqrt{\log N})$. For full access to the early radiation we make no uniform positive lower-bound assumption on $p$.

| N | Bound on mean gain | Bound for at least 95% of circuits |
|---:|---:|---:|
| 10 | 0.005928 | 0.009562 |
| 14 | 0.000397 | 0.000615 |
| 20 | 0.00000661 | 0.00000987 |

Values are rounded up. The right column gives $4\sqrt{\log(40N)}/d$. Its interpretation differs from a confidence interval based on a finite sample. For example, at N = 10 with full access, the probability of a gain of at least 0.01 is at most $20e^{-1024^2(0.01)^2/16}\simeq 0.0285$. This bound can inform decisions in applications where absolute differences below 0.01 are negligible. Applications that repeatedly exploit small differences or use special circuits may lead to different conclusions.

## 3. Gains from measurement and site reselection decay at different rates

In this section we assume full access, $m=N$. For the same family of decoders as before, we also have

$$
 \mathbb E(F_j-1/4)=O(\sqrt{N}/d),\qquad
 \mathbb E(A_j-1/4)=\Theta(d^{-1/2})
$$

Thus $\mathbb E(A_j-F_j)=\Theta(d^{-1/2})$, and the gain $\mathbb E B_i$ from allowing measurements at the winner under fixed decoding has the same order. The upper bound on the gain from reselecting the site is asymptotically smaller.

**Upper bound.** Any predetermined decoder gives a Haar mean of $1/4$. After Haar averaging, the reference and the received system are independent and the reference is maximally mixed. By the exponential bound in Section 2, the expected maximum over $M$ protocols is at most $1/4+2\sqrt{\log M}/d$. For fixed decoding, there are $2(d^2-1)d^2$ choices of signed logical $X,Z$.

For decoding with measurements, let $r$ be the number of logical qubits in the code space defined by previously measured Paulis. The first measurement has at most $4^r-1$ choices. Each outcome permits an independent continuation. With one logical qubit left, one can choose among 24 rotations or measure one of three axes and prepare one of six states for each outcome. Hence an upper bound $M_r$ on the number of protocols needed satisfies

$$
 M_1=24+3\cdot6^2,\qquad M_r=(4^r-1)M_{r-1}^2 .
$$

See the [measurement tree argument](directions_en.md) for handling stabilizer ancillas, discarding unused qubits, and measurements that anticommute with previously measured Paulis. Overcounting duplicate branches is harmless. We have $\log M_N\le d[(\log132)/2+\sum_{r\ge2}2^{-r}r\log4]=O(d)$. This bound gives $O(d^{-1/2})$.

**Lower bound.** Measure all early radiation in the computational basis. For each outcome, let $u_0,u_1$ denote the two columns of $U$ corresponding to messages 0 and 1, and set $z_b=\langle u_b|Z_j|u_b\rangle$. The outcomes are equiprobable and the conditional Z correlation with the reference is $(z_0-z_1)/2$. An outcome-dependent Clifford can make this correlation nonnegative. The other two axes admit a simultaneous sign reversal, so we can choose the sign that makes their sum nonnegative. Thus

$$
 \mathbb E A_j-1/4\ \ge\ \tfrac18\mathbb E|z_0-z_1|
 \ \ge\ \tfrac{d}{8(d-1)}\mathbb E|z_0|.
$$

The second inequality uses $\mathbb E[z_1|u_0]=-z_0/(d-1)$, by uniformity on the orthogonal complement. For a uniform column obtained by normalizing a complex Gaussian vector, $(1+z_0)/2$ is the sum of the first half of independent exponential variables divided by the total sum. It follows a Beta $(d/2,d/2)$ distribution. Hence $\mathbb E z_0^2=1/(d+1),\ \mathbb E z_0^4=3/[(d+1)(d+3)]$. Hölder’s inequality gives $\mathbb E|z_0|\ge(\mathbb Ez_0^2)^{3/2}/\sqrt{\mathbb E z_0^4}$. This proves the lower bound. Finally, $|A_i-A_1|\le R_A$ and $|F_i-F_1|\le R_F$ extend the claim to the data-dependent choice $i$.

Switching the decoder among many measurement branches can lead to a large improvement common to all sites. Section 2 bounds the differences between sites that remain after that improvement. This alone cannot prove monotonicity of the switch rate.

## 4. Results of the main experiment

We computed the sample estimate of $S_X=\sqrt{\mathbb E s_X^2}$ and the correlation $\rho=\mathbb E[N^{-1}\sum_j(F_j-\bar F)(A_j-\bar A)]/(S_FS_A)$ after subtracting each circuit’s own mean. Centering once over all circuits would give a different quantity. This correlation also equals the correlation of differences for a uniformly chosen pair of sites.

| N | Circuits | $S_F$ | $S_A$ | $d^{3/2}S_A$ | $\rho$ | Random pair reversal rate | Winner switch rate |
|---:|---:|---:|---:|---:|---:|---:|---:|
|2|50,000|0.061710|0.073575|0.589|0.873|15.57%|15.57%|
|3|50,000|0.020392|0.026769|0.606|0.576|30.61%|42.86%|
|4|20,000|0.008653|0.009497|0.608|0.352|38.31%|60.94%|
|5|1,000|0.003726|0.003300|0.597|0.199|43.17%|69.40%|

The random pair reversal rate is the probability of a reversal for a uniformly chosen pair. It differs from the probability that at least one pair reverses somewhere in a circuit. The correlation measures how the signed deviations line up across sites. The expression $S_A\simeq0.60\,2^{-3N/2}$ describes these four sizes well, but four points cannot determine the large-system exponent. We cannot infer the same scaling for the fixed decoder.

| N | Median $L$ given a switch | Median $L/s_A$ given a switch | Mean $L$ over all circuits | Site average of $A-F$ |
|---:|---:|---:|---:|---:|
|2|0.038795|2.000|0.007341|0.07011|
|3|0.023787|1.650|0.012211|0.11878|
|4|0.010991|1.607|0.007704|0.12838|
|5|0.004536|1.653|0.003398|0.11607|

For $N=3,4,5$, the medians after normalizing each circuit are similar. For two outputs the standardized gain is 2 by definition whenever a switch occurs. The conditional median falls from 2 to 5 outputs, whereas the unconditional mean rises from 2 to 3. The [summary table](results/measurements.csv) includes both to distinguish the occurrence of switches from their contribution to the gain.

### How much of the switch rate does the correlation explain?

As a descriptive model, take the standardized scores at each site to be bivariate standard normal $(X,Y)$, with within-site correlation $\rho$ and independence across sites. This makes no assumption about independence or normality in the actual circuits. Writing the joint cumulative distribution function as $\Phi_\rho$ and integrating over the event that the same site wins under both decoders gives

$$
 p_{\mathrm{model}}=1-N\mathbb E[\Phi_\rho(X,Y)^{N-1}],\qquad
 q_{\mathrm{model}}=\arccos(\rho)/\pi .
$$

For the second expression, compare the signs of the differences between two sites by projecting an isotropic planar Gaussian onto two directions separated by angle $\arccos\rho$. We numerically integrated the first expression in [measure.py](measure.py). The derivative of the normal density with respect to correlation equals the mixed partial derivative with respect to the two coordinates. Thus we added the integral of the density along the correlation parameter to the cumulative distribution at zero correlation.

- Inserting the correlations from the main experiment gives winner switch rates of 16.23%, 42.81%, 61.07%, and 72.71%. At N = 5 the prediction is 3.31 percentage points above the observation. This model estimates correlations from the same data, so it provides a description only. It supplies neither independent validation nor an exact formula.
- Holding the correlation at its N = 3 value of 0.57635 and increasing the number of candidates to 3, 4, and 5 gives 42.81%, 49.90%, and 54.63%. Candidate count alone cannot explain the observed values.
- Restricting the actual experiment to three candidates and averaging over all triples gives 42.86%, 53.08%, and 57.96%. Because the triples overlap, we averaged within each circuit before estimation. The 26.54 percentage point increase from N = 3 to 5 splits into 11.44 points from expanding the candidate set from 3 to 5 at N = 5 and 15.10 points from enlarging the system with three candidates fixed. This decomposition depends on the order of comparisons.

### Numerical and sampling errors

Both decoders use the same unitary in each circuit and weight branches by probability, eliminating shot noise. We checked the identities in Section 1 and the standardized rankings for all candidates. At N = 5 the smallest winning margin was about $1.08\times10^{-7}$. Increasing the tie tolerance from $10^{-10}$ to $10^{-8}$ still leaves 694 switches. Among switches, 388 had winning margins above $10^{-3}$ for both methods, and none had both margins above 0.01. There were 58 cases with gain $L>0.01$, a different criterion. An earlier independent calculation for the first circuit of each size found a maximum error below $2.23\times10^{-16}$. This gives no error guarantee for every trial.

The winner switch rate increased by 8.46 percentage points from N = 4 to 5. The independent two-sample Newcombe 95% interval for the change was +5.46 to +11.32 points. The first and second halves at N = 5 had switch rates of 70.0% and 68.8%. The Wilson 95% interval for N = 5 alone was 66.47% to 72.18%. This precision is useful for assessing the difference. Targeting a margin of one percentage point would require about 9,604 circuits per size in the worst case under the usual binomial approximation. All intervals are pointwise. Increasing the sample count still leaves only four distinct sizes.

## 5. Clifford circuits and magic

### Clifford circuits never produce a strict switch

Applying a Clifford to the collection of Bell pairs yields a stabilizer state. After retaining only the received subsystem and the reference, the Pauli expansion of the density matrix consists of stabilizer group terms supported there. Project this group onto the Pauli labels of the reference and denote the binary dimension of the image by $r=0,1,2$. Any absent reference axis has zero correlation with every operator on the received subsystem. Each present axis contributes at most 1 to the Bell correlations. Thus every decoder has fidelity at most $2^{r-2}$.

For $r=0$ the fidelity is always $1/4$. For $r=1$ we can choose the corresponding signed Pauli on the received subsystem as a logical axis. For $r=2$ the partners of reference X and Z anticommute. Choosing them as logical X and Z also matches Y with the appropriate transpose. A fixed Clifford attains the bound in every case, so

$$
 F_j=A_j=2^{r-2}\in\{1/4,1/2,1\}.
$$

Even with ties, both methods give the same set of winners. The strict switch rate and the gain are both zero.

### The spread across sites persists for uniform Cliffords

In this subsection only, consider a uniform $N$-qubit Clifford with access to all early radiation. Let $P,Q$ be the ordered images of input X and Z. The Clifford group acts transitively on anticommuting pairs up to phase, giving the uniform distribution on all such pairs. At output $j$ the dimension spanned by the local binary labels $P_j,Q_j$ equals the $r_j$ defined above. Indeed, when we pull back a Pauli from output $j$, its message label is determined by its commutation signs with $P_j,Q_j$. Access to all early radiation permits arbitrary partners for the other input labels.

Draw each local pair independently and uniformly from the 16 possibilities, then condition on an odd number of anticommuting sites. This gives the uniform distribution on global anticommuting pairs. Before conditioning, the multiplicities for $r_j=0,1,2$ are $1,9,6$. Write $X$ for the single-site value and $\epsilon=(-1)^{[r=2]}$. The moments are $\mathbb EX=43/64,\ \mathbb EX^2=133/256,\ \mathbb E\epsilon=1/4,\ \mathbb E(\epsilon X)=-5/64,\ \mathbb E(\epsilon X^2)=-59/256$. Conditioning on odd parity introduces the weight $(1-\prod_j\epsilon_j)/(1-4^{-N})$. Multiplying $(1-1/N)(X_1^2-X_1X_2)$ by this weight and averaging gives

$$
 S_X^2=\frac{N-1}{N}\frac{279+261\,4^{2-N}}{4096(1-4^{-N})}
 \longrightarrow \frac{279}{4096}.
$$

The conditioning event has probability bounded away from zero, so the law of large numbers applies as well. Thus $s_X$ converges in probability to $\sqrt{279}/64\simeq0.261$. Large differences between sites cannot produce a switch when the rankings agree. This calculation makes no uniformity assumption about the earlier finite-depth Clifford walk.

### Changing rankings at fixed magic

Set $t=\pi/8,\ h=\pi/12,\ V=e^{it X\otimes Z}e^{ih Z\otimes X}$ and first form $U_0=I\otimes V$. Let $W$ denote the circuit applying CNOTs in the order $1\to2,1\to3,2\to1,3\to1$, and define $U_1=WU_0$. The pure Choi states of these two unitaries are related by a Clifford on the output. All Clifford-invariant measures of state magic therefore agree. The operator $V$ maps a single Pauli to a nontrivial superposition, so it is non-Clifford. If the pure Choi state of a unitary were a stabilizer state, each input Pauli label would have a unique output Pauli partner and the unitary would be Clifford. In this sense both examples have magic.

The circuit $U_0$ passes the input directly to output 1. Both methods give $(1,1/4,1/4)$. For $U_1$ write $u=\cos 2t,\ v=\cos 2h$. The fidelities are

| Site | Fixed | With measurements |
|---|---:|---:|
|1| $(1+uv)/2=0.806186$ | $\cos^2(t-h)=0.982963$ |
|2| $(1+u)/2=0.853553$ | $0.853553$ |
|3| $(1+v)/2=0.933013$ | $0.933013$ |

To check the table, start with $W$ alone. Logical X and Z combine X and Z on the candidate with the respective early-radiation pairs $(XX,ZZ),(IX,ZI),(XI,IZ)$. We can move $V^T=V$ to the early radiation. Of the generators $XZ,ZX$, both anticommute with both elements of the pair at site 1. Only the former does so at site 2 and only the latter at site 3. Y is unchanged. The largest Pauli coefficients for X and Z can be attained simultaneously and equal $uv,u,v$ at the respective sites, giving the fixed-decoder values.

In Clifford coordinates that restore the original logical axes to the first qubit, each active generator is a product of logical Y and an ancillary Pauli. At site 1 the two ancillary Paulis commute and are independent. At sites 2 and 3 only one rotation is effective. Since the ancillas are maximally mixed before the rotation, reading their eigenvalues reduces the problem to rotations of a Bell state by angles $\pm t\pm h,\ \pm t,\ \pm h$, respectively. At angle $x$ the best value is $(1+\max(|\cos 2x|,|\sin 2x|))/2$. Indeed, the normalized Choi state of a stabilizer operation on the remaining qubit is a mixture of pure stabilizer states. Product states have overlap at most $1/2$, while maximally entangled states are bounded by the best among the 24 Cliffords. The nearest Clifford attains this value. Averaging over eigenvalues gives the table.

For any $N\ge3$ take $U_b\otimes I_{2^{N-3}}$. At the original sites this merely adds independent, maximally mixed early radiation. The adaptive decoder can prepare such ancillas itself. For fixed decoding, any nonidentity factor on the ancillas kills the corresponding correlation, so if present it leaves at most one of the three axes. The original system already allows keeping this axis and optimizing the simultaneous sign of the other two. Hence the fixed decoder cannot improve either. Each new candidate is uncorrelated with the reference and has fidelity $1/4$. Thus for $U_1$ the change of winner and the gain

$$
 L=\cos^2(\pi/24)-\cos^2(\pi/12)\simeq0.0499502
$$

persist for every $N$. These are designed examples outside the Haar sample. The [numerical checks](results/magic_examples.csv) cover 3 to 5 outputs. Strict winning margins and continuity give open sets with switches and open sets without switches for every finite $N\ge3$. Hence under Haar measure $0<p_N<1$. This gives no uniform positive lower bound on the probabilities of those open sets.

## 6. Exact ranking limits with three received qubits

This section considers a separate experiment in which we receive **only the candidate output and two early-radiation qubits**. All $N$ outputs remain candidates. The limits below use zero tie tolerance, distinguishing any strictly positive difference. For a fixed absolute tolerance, Section 2 implies that the probability of counting a strict switch tends to zero. The results below do not extend to full access.

### 6.1 High-dimensional approximation by independent normals

Each input Pauli $B$ combines one of the three message axes with one of the 16 transposed Paulis for the early-radiation qubits in use. The remaining wires carry the identity. Each output $P$ is one of the three nonidentity Paulis at one site. We use unnormalized traces.

$$
 X_\ell={\mathrm{Tr}}(P_\ell U B_\ell U^\dagger),\quad
 K=144N,\qquad
 \mathbb E X_\ell X_h=\frac{d^2}{d^2-1}\delta_{\ell h}.
$$

The means are zero. The covariance follows from orthogonality of conjugation on traceless Hermitian matrices. More explicitly, signs under Pauli conjugation give zero covariance for distinct labels, and transitivity of Clifford conjugation makes all variances equal. At fixed $B$, Parseval gives $d^2$ for the sum of squares over all nonidentity output Paulis, yielding the displayed formula. In earlier sections $X$ denoted fidelity. Here $X_\ell$ denotes an unnormalized Pauli correlation.

**Lemma.** Let $G$ have $K$ independent standard normal components. For the 1-Wasserstein distance based on Euclidean distance,

$$
 W_1(X,G)\le 12K/d .
$$

**Proof.** Take a Hilbert–Schmidt orthonormal basis $H$ of Hermitian matrices and construct the Laplacian from derivatives of $U\mapsto e^{itH}U$. The central derivative vanishes. The identity $\sum_H H T H={\mathrm{Tr}}(T)I$ gives $\Delta X_\ell=-2dX_\ell$. Writing $Y_\ell=UB_\ell U^\dagger$, we have

$$
 \Gamma_{\ell h}=\langle\nabla X_\ell,\nabla X_h\rangle
 =-\operatorname{Tr}([Y_\ell,P_\ell][Y_h,P_h]).
$$

By Haar integration by parts, $\tau=\Gamma/(2d)$ satisfies $\mathbb E\tau=\mathbb E XX^T$ and, for smooth test functions $f$, we have $\mathbb E[X\cdot\nabla f(X)]=\mathbb E\langle\tau,\nabla^2f(X)\rangle$. Each commutator has Hilbert–Schmidt norm at most $2\sqrt d$ and is 4-Lipschitz in U. Hence each $\Gamma_{\ell h}$ is $16\sqrt d$-Lipschitz, and Section 2 bounds its variance by 512.

For any 1-Lipschitz function $h$, set $P_t h(x)=\mathbb E h(e^{-t}x+\sqrt{1-e^{-2t}}G)$. A solution of the normal Stein equation $\Delta f-x\cdot\nabla f=h-\mathbb Eh(G)$ is $f=-\int_0^\infty(P_t h-\mathbb E h(G))dt$. By Gaussian integration by parts, $\nabla^2P_t h$ equals $\mathbb E[\nabla h(e^{-t}x+\sqrt{1-e^{-2t}}G)G^T]$ times $e^{-2t}/\sqrt{1-e^{-2t}}$. Applying Bessel’s inequality to each gradient component with the orthonormal family $G_j$ bounds the Hilbert–Schmidt norm of the expectation matrix by 1. The scalar factor integrates to 1, so $\|\nabla^2 f\|_{\mathrm{HS}}\le1$. If necessary, smooth $h$ and take a limit. We have applied the normal equation from [Meckes’s multivariate Stein method](https://arxiv.org/abs/0902.0333) to this conjugation action. We conclude that

$$
 |\mathbb E h(X)-\mathbb E h(G)|\le
 \sqrt{\mathbb E\|I-\tau\|_{\mathrm{HS}}^2}
 \le\sqrt{128K^2/d^2+K/(d^2-1)^2}\le 12K/d.
$$

Lipschitz duality proves the lemma. The bound tends to zero for $K=144N$, but fails to vanish in the full-access case $K=9N4^{N-1}$. It is also loose at finite sizes and cannot guarantee numerical accuracy at N = 10.

### 6.2 Comparing finitely many directions at distinct angles

Collect the 144 coordinates at one site into a vector $x$. The quantities $4d(F_j-1/4),4d(A_j-1/4)$ respectively equal $f(x)=\max_{v\in V_F} v\cdot x,\ a(x)=\max_{v\in V_A} v\cdot x$. For each fixed protocol the nonconstant part of Bell fidelity is linear in the correlations, and we optimize over a finite family of trees. To obtain the coefficient vector $v$, expand the pullbacks of the decoded X, Y, and Z in Paulis and remove terms acting as the identity on the received output. These terms have zero correlation. The maximum norm is $r=\sqrt3$ for both families, and we can take $V_F\subset V_A$.

The standard deviations across sites satisfy $dS_F\to{\mathrm{sd}}(f(G_1))/4$ and $dS_A\to{\mathrm{sd}}(a(G_1))/4$, where $G_1$ is a Gaussian vector for one site. Indeed, the expected variance across sites is the expected squared difference of any two sites times $(N-1)/(2N)$, so we can use the limit of independent normal vectors at two sites. Uniform integrability of the squares follows either from the uniform tail bound for $d(X_j-\mathbb E X_j)$ in Section 2 or from uniform fourth moments of a fixed number of Pauli correlations. Here $X_j$ denotes fidelity. The limiting standard deviations are positive because the functions are nonconstant. Thus the control exhibits **$\Theta(2^{-N})$** scaling.

Denote the numbers of distinct maximum-norm directions by $M_F,M_A$. The [integer enumeration](directions_en.md) and its [implementation](count_dirs.py) give

$$
 M_F=3264,\qquad M_A=57\,767\,424.
$$

A bound is possible even without knowing the larger count. Measuring the two early-radiation qubits in the computational basis and independently choosing one of 24 rotations for each of four outcomes already gives $24^4$ distinct maximum-norm directions, so $M_A\ge24^4$. This gives the independent lower bound $p_\infty\ge 1-3264/24^4\simeq99.0162\%$.

### 6.3 Comparing Gaussian maxima

First take independent standard Gaussian vectors at the $N$ sites. Set $b_N=\Phi^{-1}(1-1/N)\sim\sqrt{2\log N}$. For any one maximum-norm direction, the ratio of standard Gaussian tails gives

$$
 N\Pr(v\cdot G_j>r(b_N+x/b_N))\longrightarrow e^{-x}.
$$

Shorter directions make no contribution in this limit. Distinct maximum-norm directions $v,w$ satisfy $\|v+w\|<2r$. The probability of both exceeding the threshold at the same site is bounded by the Gaussian tail for their sum and is $o(1/N)$. For opposite directions a simultaneous exceedance is impossible. Divide the maximum-norm directions into those in the fixed family and those added by allowing measurements. Let $H_1,H_2$ denote their respective maxima over all sites. The number of directions is independent of N. Finite sums at each site and independence across sites give

$$
 \Pr\{b_N(H_1/r-b_N)\le x,\ b_N(H_2/r-b_N)\le y\}
 \to\exp[-M_F e^{-x}-(M_A-M_F)e^{-y}].
$$

Also, for sufficiently small fixed $\eta>0$ the probability that two different directions simultaneously exceed $r(1-\eta)b_N$ at one site, or that any shorter direction crosses this threshold, is $O(N^{-c})$ after summing over all sites. The constant $c>0$ depends on the finitely many lengths and angles. The maxima of both groups exceed the threshold with probability tending to 1. Thus with high probability the winner under fixed decoding retains the same direction there even with measurements, and whenever the additional group attains the global maximum it must do so at a different site. This quantifies how expanding the candidate set can lead the two decoders to favor different sites in the fixed-reception limit.

### 6.4 Transfer to Haar circuits, exact rankings, and conditional medians

By the lemma, we can couple the inputs so the probability that their Euclidean distance exceeds $d^{-1/2}$ is $O(K/\sqrt d)$. In the Gaussian model, the difference in any comparison of nonzero directions at distinct sites has a bounded continuous density. The number of directions is fixed. Thus the probability of an order change in any comparison is $O_m(N^2/\sqrt d)+o(1)$. Zero directions can be ignored. The maximum over fixed signed directions is almost surely positive for Gaussian inputs, and comparisons with zero admit the same argument. The error in the maximum is at most $r/\sqrt d$, which vanishes even after multiplication by $b_N$. This transfers both the extreme values and the event of a common winner.

$$
 \boxed{\lim_{N\to\infty}p_N=1-\frac{M_F}{M_A}
     \simeq 0.9999434976}\qquad(m=3,\ \text{exact rankings}).
$$

The normalized gain $Y_N=4d b_N L/r$ converges in distribution to the positive part of the difference between the two independent shifted Gumbel variables above. For $x\ge0$, the limiting survival probability is

$$
 \lim\Pr(Y_N>x)=
 \frac{M_A-M_F}{M_A-M_F+M_F e^x}.
$$

Indeed, a standard Gumbel variable is the negative logarithm of a mean-one exponential variable, so one can integrate the ratio of two independent exponentials. The result for $x=0$ follows from the separate analysis of coincident winners. Consequently,

$$
 {\mathrm{med}}(L\mid i\ne k)\sim
 \frac{\sqrt3\,\log(1+M_A/M_F)}{4\,2^N\sqrt{2\log N}}.
$$

This limiting expression should not be evaluated at N = 10. The count alone reaches tens of millions, and N may have to be extremely large before simultaneous exceedances by nearby directions at the same site become negligible. A corresponding full-access claim would require uniform control of overlaps among a growing set of directions and of departures from normality.

### 6.5 Checks distinguishing additional samples from the asymptotic limit

The [measurements file](results/measurements.csv) contains the observations with three received qubits. We added 1,200 and 1,000 independent Haar circuits at N = 9 and 10, respectively. For the first circuit at each size we checked all 19 candidates by direct density-matrix projection. The maximum difference was below $5.56\times10^{-17}$.

| N | Switches | Switch rate | 95% interval | $S_A$ | $2^N S_A$ | Median gain given a switch |
|---:|---:|---:|---:|---:|---:|---:|
|8|1,182 / 2,000|59.10%|56.93–61.24%|0.000633|0.16196|0.000574|
|9|729 / 1,200|60.75%|57.96–63.47%|0.000318|0.16269|0.000292|
|10|633 / 1,000|63.30%|60.27–66.23%|0.000158|0.16201|0.000152|

The 95% interval for the difference from N = 9 to 10 is −1.53 to +6.60 percentage points, which includes zero. This leaves a step-by-step increase unestablished. At N = 10, limiting the candidates to three reduces the switch rate to 39.41%. With three received qubits the correlation is roughly 0.64 from N = 6 onward, and the effect of adding candidates is pronounced.

Separately, [gaussian.py](gaussian.py) passed 512,000 independent standard Gaussian inputs through the same three-qubit optimization. These inputs are excluded from the Haar circuit counts. At one site the standard deviations of $d(F-1/4),d(A-1/4)$ were approximately 0.16164 and 0.17075. Multiplying by $\sqrt{9/10}$ for the across-site standard deviation at N = 10 gives about 0.16199 with measurements, consistent with the observed 0.16201. Grouping the inputs into sets of ten sites gave a switch rate of 63.64%. The control reuses the same sequence of inputs in different groupings, so its results for different N are dependent. The [Gaussian input table](results/gaussian_control.csv) provides a supplementary finite-size comparison. It contains no solution of a Haar circuit at N = 512. This control also differs from the bivariate normal approximation of the fidelities themselves in Section 4.

## 7. Scope of the conclusions

- **Established for full access.** In the Haar ensemble the absolute gain from reselecting a site falls rapidly. Its decay rate differs in order from the mean gain of allowing measurements. Exact examples and tolerance tests rule out rounding error as the sole explanation for switches.
- **Open for full access.** The upper bounds and four sizes studied here cannot determine whether the exact switch rate is monotone for all N, what its limit is, or whether $S_A$ is truly proportional to $2^{-3N/2}$.
- **Analytical result for three received qubits.** We derived the limiting switch rate for rankings compared at infinite precision and the rate of decay of the conditional median. The direction counts are reproducible using integer arithmetic. Combining those counts with the limiting argument is a derivation in this note. The cited publications supply methods and do not establish the conclusion for this model.

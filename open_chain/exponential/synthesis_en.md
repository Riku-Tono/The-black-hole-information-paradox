# What must happen before adaptive decoding first helps?

[Open-chain model](../README.md) · [Phase synthesis in Japanese](synthesis_ja.md) · [Earlier Fourier coefficients and updated bounds in Japanese](onset_bias_ja.md)

On the uniform open Ising chain with $\Omega=J=1$, the receiver collects all early radiation and the far output $N-1$. Let $\Delta_N(t)$ be the optimal Bell fidelity for adaptive stabilizer decoding minus the optimum for a fixed Clifford circuit. Both optima use the same physical evolution time $t$. The first onset is

$$
\tau_N=\inf\{t>0:\Delta_N(t)>0\}.
$$

The gain vanishes throughout $[0,\tau_N]$, including the boundary itself. **The onset forces many earlier times with large Fourier coefficients.** The open question is whether those coefficients force enough structure in the phases to produce positive gain earlier.

For $M=2N+1$ and all sufficiently large $N$, the [lower bound](dilation_ja.md) and [upper bound](sharper_ja.md) give

$$
\exp\!\big(0.14128(\ln M)^{3/2}\big)\le\tau_N<128^{M/2}.
$$

The lower bound grows faster than any fixed power of $N$. Whether $\liminf_{N\to\infty}(\ln\tau_N)/N>0$ remains open. [Exponentially long intervals of zero gain](gaps_ja.md) can occur much later on the same trajectory.

## What the onset forces

On $G=\mathbb Z/M\mathbb Z$, write

$$
w_r(x)=2\cos(2\pi rx/M),\qquad z_t(x)=\exp(itw_1(x)),\qquad
\widehat z_t(k)=\frac1M\sum_{x\in G}z_t(x)e^{-2\pi i kx/M}.
$$

For sufficiently large $N$, the [precursor argument](precursors_ja.md) gives at least $M/5000$ distinct times satisfying

$$
0.0004\tau_N\le t\le0.2\tau_N,\qquad
\left(\sum_{|k|\le720}|\widehat z_t(k)|^2\right)^{1/2}\ge0.02.
$$

For any fixed finite set of frequencies $H$, each such time can be moved back by at most one time unit to obtain

$$
\min_{h\in H}|\widehat z_{t+s}(h)|\ge\delta_H,\qquad -1\le s\le0.
$$

The same shift works for every member of $H$ at that time. The constant $\delta_H>0$ is independent of $N$ and its size is unknown. This applies to $H=\{2,4,6\}$ without assumptions on prime factors or error correlations.

## Combining phases from different times

The exact identity

$$
z_t(x+g)z_t(x-g)=z_{2t\cos(2\pi g/M)}(x)
$$

converts a pair of shifts into a change of physical time. Products add the resulting times. The [synthesis argument](synthesis_ja.md) chooses shifts to adjust three amplitudes at the far end while keeping the combined time smaller than $\tau_N$ in absolute value. If the adjusted amplitudes give strictly positive gain, evenness of $\Delta_N$ yields a contradiction.

To state the restriction on frequencies, take a real phase target $\Theta=\sum_{r\bmod\pm}b_rw_r$ with repeated frequencies combined up to sign. Measure the root mean square error in turns over the $N$ physical modes,

$$
\epsilon^2=\frac1N\sum_{\ell=1}^N
\operatorname{dist}\!\left(
\frac{2t\cos(\pi\ell/M)-(-1)^\ell\Theta(j_\ell)}{2\pi},\mathbb Z
\right)^2,\qquad j_\ell=(M+1)\ell/2\bmod M.
$$

Fix $C\ge a>0$ and $p\ge0$. For any sequence $\delta_N\to0$, count the residues $r$ for which some $t\in[0,M^p\tau_N]$ and some target satisfy

$$
\sum_j|b_j|\le C,\qquad |b_r|\ge a,\qquad \epsilon\le\delta_N.
$$

**Only $o(M)$ residues qualify**, counting both signs. Each frequency may use a different time and target. A positive fraction would allow the doubling map on the odd cycle to select three or four frequencies with the required spacing. This removes the need to [prescribe five particular frequencies](history_ja.md) in advance.

## When the phase error stays positive

The [correlation argument](cubic_ja.md) also excludes certain groups of observations with nonvanishing phase error. Suppose each observation has the form

$$
0\le t_i\le\tau_N,\qquad
z_{t_i}\exp\!\big(-i(s_iw_1+b_iw_{r_i})\big)=c_i+F_i,
\qquad |s_i|\le C,\quad a\le|b_i|\le C.
$$

Take a base frequency $r_0$ with $\operatorname{dist}(jr_0,M\mathbb Z)\to\infty$ for each fixed nonzero integer $j$. Set $r_i=qr_0+h_i\bmod M$ for $i>0$, with a fixed positive integer $q$ and fixed integer offsets $h_i$ of the same parity as $q$. If all residuals satisfy $\|F_i\|_{U^3}\to0$, neither of the following configurations can persist along an infinite sequence of lengths.

- **Four observations** with $0.964\le c_i\le1$ and three distinct absolute offsets, each at least $3$.
- **Three observations** with $0.999\le c_i\le1$, $|h_1|\ge5002$ and $|h_2|\ge2|h_1|$.

The Gowers $U^3$ norm measures correlations among shifted copies of the residual. The linked proof also gives weaker sufficient conditions using the Fourier coefficients of multiplicative differences.

## Can one observation suffice?

[One observation](single_ja.md) up to $\tau_N$ would suffice for a contradiction along an infinite sequence if

$$
\Theta=s_0w_1+b_2w_2+b_4w_4+b_6w_6,\qquad
z_te^{-i\Theta}=c+F,\qquad 0.952\le c\le1,\qquad
\|F\|_{U^3}\to0,
$$

where $|s_0|\le C$ and $a\le|b_j|\le C$ for $j=2,4,6$. Three pairs of shifts can tune the three target coefficients independently.

The precursor result concerns Fourier coefficients of the **exponential** $z_t$. Even a single cosine in the **phase** can produce many of those coefficients. The step from the precursor result to this one-observation condition remains open.

## How much phase error is still possible?

Suppose $\ln\tau_N=o(N)$ along a subsequence. For any fixed $\eta>0$, the [necessary condition for positive gain](coarse_ja.md) extends to the boundary by continuity. It supplies a target with term count and coefficient sum bounded in terms of $\eta$ alone. The [subexponential-time bound](cap_ja.md) applies to that same target and gives

$$
\frac{0.0458-o(1)}{\ln\tau_N}\le\epsilon^2\le D_*+\eta,
\qquad 0.045223<D_*<0.045225.
$$

The lower bound tends to zero, leaving room for a subexponential first onset. [Examples at later boundaries](shift_barrier_ja.md) illustrate the limitations of combining earlier observations. Their construction requires a previous interval of positive gain.

## Scope of verification

These analytical results await external peer review. The upper bound uses a preprint and computer-assisted estimates. The scripts check finite steps, including [local amplitude comparisons](check_synthesis.py), [earlier times and shift angles](check_precursors.py), [residual correlations](check_cubic.py), [the onset constant](check_dilation.py) and [the phase-error constant](check_cap.py). The asymptotic conclusions rely on the arguments in the linked notes.

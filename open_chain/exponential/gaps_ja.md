# 正の利得が出る時間の割合と、利得ゼロが続く最長時間

[本稿](README_ja.md)と同じ一様開放鎖で $M=2N+1$ とし、遠端の適応利得を $\Delta_N(t)$ とする。

$$
 \begin{aligned}
 p_N&=\lim_{X\to\infty}\frac{1}{X}
       \big|\{0\le t\le X:\Delta_N(t)>0\}\big|,\\
 L_N&=\sup\{b-a:0\le a\le b,\quad
                   \Delta_N(t)=0\ \text{for all }t\in[a,b]\}.
 \end{aligned}
$$

$|\cdot|$ は時間軸上の長さである。

**定理**　$p_N$ は存在し、十分大きい全ての $N$ で

$$
 \boxed{\qquad p_N=\exp(-\Theta(N)),\qquad L_N=\exp(\Theta(N)).\qquad}
$$

長いゼロ区間は任意に遅いところにも現れる。したがって、最長の待ち時間については指数の上下界がそろう。時刻 0 から始まる最初の区間については $\tau_N\le L_N$ であり、$L_N$ の下界をそのまま $\tau_N$ に移すことはできない。

## 1　正の区間が必ず現れる側

$\epsilon=10^{-30}$ とする。[本稿](README_ja.md)の一様な到達評価を使う。十分大きい $N$ では、長さ $T_N=\exp(O(M))$ の任意の時間区間で、[全鎖長の構成](../all_lengths/README_ja.md)の目標位相に、$2\pi$ を法としたユークリッド誤差 $0.2\epsilon\sqrt M$ 以下で到達できる。

目標では同じ二段階測定が固定最適値に $7\epsilon$ を超えて勝つ。[位相誤差の評価](../waiting/README_ja.md)第 3.1 節で、実際の忠実度差の損失は高々 $0.2\cdot26\epsilon/4=1.3\epsilon$ である。また物理時間に関するこの差の Lipschitz 定数は $26/4$ 以下である（[全鎖長の構成](../all_lengths/README_ja.md)第 7 節）。従って到達時刻を中心に長さ $\epsilon$ の正の区間がある。長さ $T_N+\epsilon$ の区間の両端を $\epsilon/2$ ずつ除いて適用すると、

$$
 L_N\le T_N+\epsilon,\qquad
 \liminf_{X\to\infty}\frac{|\{t\in[0,X]:\Delta_N(t)>0\}|}{X}
 \ge\frac{\epsilon}{T_N+\epsilon}.
$$

残る向きには、長時間平均で大きな伝播振幅がまれであることを示す。

## 2　時間平均を表す位相

$\mathbb T=\mathbb R/\mathbb Z$、$e(x)=\exp(2\pi i x)$ と書く。整数 $m\ge1$ に対し、$V_m\subset\mathbb R^m$ は巡回 Fourier 周波数 $k$ のうち $\gcd(k,m)=1$ のものからなる実部分空間とする。$V_1=\mathbb R$ とする。$V_m$ は有理部分空間である。実際、各素因数 $p\mid m$ について、添字を $m/p$ ずつ進める長さ $p$ の各列上で和が 0 という条件を同時に課した空間に一致する。この和を取る作用が $p\mid k$ の周波数だけを残すためである。

$z$ を $\mathbb T^M$ 内の部分トーラス $H_M=V_M\bmod\mathbb Z^M$ 上で Haar 一様に取る。
$j_l=(M+1)l/2\bmod M$、$1\le l\le N$ とすると、$j_l$ は非零の対 $\{j,-j\}$ をちょうど 1 回ずつ代表する。次の変数が物理位相 $t\omega_l/(2\pi)$ の長時間分布を与える。

$$
 Y_l=(-1)^l(z_{j_l}+z_{-j_l})\pmod1,\qquad
 \omega_l=2\cos(\pi l/M).
$$

実際、$V_M$ の正弦成分はこの写像で消え、余弦成分からは
$((-1)^l 2\cos(2\pi k j_l/M))_l$ が出る。$k=1$ で $\omega$ になり、全ての単元 $k$ でこれらは $\omega$ の円分体共役である。従って $n\in\mathbb Z^N$ に対し $n\cdot\omega=0$ と、$e(n\cdot Y)$ が恒等的に 1 であることは同値である。各指標の時間平均と Haar 平均が等しいので、三角多項式による一様近似から連続関数の平均も一致する。

[待ち時間の縮約式 (3)](../waiting/README_ja.md)で、絶対値を符号別に展開すると $\Delta_N>0$ は有限個の実三角多項式の厳密不等式の和集合と共通部分で表せる。$H_M$ 上で恒等的に 0 の式は先に真偽を確定する。残る零点集合は Haar 測度 0 である。実際、$V_M\cap\mathbb Z^M$ の基底で座標を付ければ、1 変数の非零三角多項式の零点は有限であり、多変数でも係数への帰納法と Fubini の定理で従う。よって境界の測度は 0 で、連続関数による上下近似から $p_N$ が存在し、対応する Haar 確率に等しい。

## 3　大きい素因数だけの場合の格子評価

ここで使う補題は後の位相の相関を扱うためのものである。$P\ge3$ を固定する。$m$ は平方因子を持たない奇数で、その素因数は全て $P$ 以上とする。$E=V_m^\perp$、$\Gamma=E\cap\mathbb Z^m$ とする。以下の定数を使う。

$$
 C_0=2e^4,\qquad R=P^{1/(2C_0)}.
$$

**補題**　$\Gamma/R$ の全ての部分格子の共体積は 1 以上である。共体積は各部分格子が張る空間内で測る。

$m=1$ なら自明である。[本稿](README_ja.md)の最小共体積の議論により、もし反例があれば、全ての部分格子で共体積を最小にし、その中で階数を最大にするものは一意で、飽和し、巡回シフトで不変になる。これはシフトが $\Gamma/R$ の等長自己同型だからである。従って任意の有理なシフト不変部分空間 $W\subseteq E$ に対し

$$
 \log\det(W\cap\mathbb Z^m)\ \ge\ \dim W\cdot\log R                     \tag{1}
$$

を示せばよい。

**共体積を計算する。**　シフトの複素固有値は全て単純で、$W$ は有理なので位数が同じ根はまとめて選ばれる。$m$ の素因数の部分集合 $S$ に対し $d(S)=m/\prod_{p\in S}p$ とする。$W$ に含まれる位数 $d(S)$ を表す $S$ の族を $\mathcal A$ とすれば $\varnothing\notin\mathcal A$ である。各素因数 $p$ を独立に確率 $1/p$ で選ぶ分布を $\nu$ とすると

$$
 \nu(S)=\frac{\varphi(d(S))}{m},\qquad \nu(\mathcal A)=\frac{\dim W}{m}.
$$

$F=\prod_{S\in\mathcal A}\Phi_{d(S)}$、$G=(X^m-1)/F$ とし、$\Phi_d$ を円分多項式とする。係数ベクトルを多項式で表すと $W\cap\mathbb Z^m$ は $G$ の整数多項式倍で次数 $m$ 未満のもの全体である。これは $G$ の根で消えるという条件とモニック多項式の除法から分かる。直交補空間では $F$ と $G$ が入れ替わる。

この二つの格子は共体積が等しい。実際、片方の基底を $\mathbb Z^m$ の基底に拡張すると、残りを直交補空間に射影した基底の共体積は元の片方の共体積の逆数で、射影格子の双対が他方である。従って二つの基底を並べた行列の行列式の絶対値は $\det(W\cap\mathbb Z^m)^2$ である。同じ行列は $G,XG,\ldots$ と $F,XF,\ldots$ の係数を並べた Sylvester 行列なので、この値は $|\operatorname{Res}(F,G)|$ である。

終結式の積公式で、両側に分かれた各対は非零整数の絶対値を寄与する。特に $p\notin S$ で $S$ と $S\cup\{p\}$ の一方だけが $\mathcal A$ に入るとき、$b=d(S)/p$ として寄与は $p^{\varphi(b)}$ になる（[円分多項式の終結式についての Louboutin の証明](https://publi.math.unideb.hu/paper/348/download/10_5486_PMD_1997_1721.pdf)も参照）。実際、$\Phi_{pb}(X)=\Phi_b(X^p)/\Phi_b(X)$ を原始 $b$ 乗根 $\xi$ で評価すると $p\xi^{p-1}\Phi'_b(\xi^p)/\Phi'_b(\xi)$ であり、全ての $\xi$ にわたる積で導関数が消える。従って、これらの境界を横切る対だけを使っても

$$
 \frac{2}{m}\log\det(W\cap\mathbb Z^m)
 \ \ge\ \sum_{\text{境界 }(S,p)}\nu(S)\frac{\log p}{p-1}.              \tag{2}
$$

**境界を通る確率を使う。**　$\nu$ に従って集合を選び、空集合から始めて選ばれた素数を大きい順に加える。最終集合が $\mathcal A$ に入れば境界を少なくとも 1 回横切る。$p\notin S$ について辺 $S\to S\cup\{p\}$ を通る確率は、$S$ に $p$ より小さい素数があれば 0 で、他の場合は

$$
 \frac{\nu(S)}{p-1}\prod_{\substack{q\mid m,\ q\text{ prime}\\q<p}}(1-1/q)^{-1}
 \ \le\ \frac{\nu(S)}{p-1}\frac{C_0\log p}{\log P}.
$$

この積の評価も初等的に確認できる。全素数 $q\le x$ の積は $\sigma=1+1/\log x$ として
$\prod_{q\le x}(1-1/q)^{-1}\le e^4\zeta(\sigma)\le e^4(1+\log x)$。実際、$1/q$ を $q^{-\sigma}$ に置き換えると対数の差は
$\sum_{q\le x}\log q/((q-1)\log x)\le4$ 以下である。最後の不等式は $\lfloor x/q\rfloor\ge x/(2q)$ と
$\sum_{q\le x}\lfloor x/q\rfloor\log q\le\log(\lfloor x\rfloor!)$ による。一方、$q<P$ の全素数での積は展開により $\sum_{n<P}1/n\ge\log P$ である。

従って (2) の右辺は $\nu(\mathcal A)\log P/C_0$ 以上であり、(1) が従う。$\square$

## 4　一様な独立変数との比較

前節の $m$ に対し、$\Gamma^*$ を $E$ 内での双対格子とする。[Letwin–Reis–Rothvoss、定理 1.2](https://arxiv.org/pdf/2610.29238v2#page=4) を格子 $R\Gamma^*$ とユークリッド球に適用すると、前節の補題が同定理の双対格子への仮定を満たすため、

$$
 \mu(\Gamma^*)\le \delta\sqrt m,\qquad
 \delta=\sqrt{2e/\pi}/R
$$

となる。ここで $\mu$ は被覆半径である。$E=0$ なら左辺を 0 とする。

独立な一様変数からなる $x\in\mathbb T^m$ と、$H_m$ 上で Haar 一様な $z$ を、トーラスのユークリッド距離が $\delta\sqrt m$ 以下になるように同時に作れる。実際、$E$ への直交射影を $Q$ とすると $Q\mathbb Z^m=\Gamma^*$ である。有理部分空間なので射影は格子であり、その双対が $\Gamma$ だからである。$Qx\bmod\Gamma^*$ の最短代表を $h$ とし、同じ剰余には同じ代表を可測に選ぶ。$z=x-h\bmod\mathbb Z^m$ は $H_m$ に入る。$x$ に $H_m$ の任意の元を足しても $h$ は変わらず、$z$ が同じだけ移動する。従って $z$ は Haar 一様である。

**小さい素数と素数冪の処理。**　任意の奇数 $M$ に戻る。各 $p^a\parallel M$ について、中国剰余定理で添字を

$$
 j\bmod p^a=r_p+d_p p^{a-1},\qquad
 0\le r_p<p^{a-1},\quad 0\le d_p<p
$$

と表す。第 2 節の線和条件は各 $d_p$ 方向の和が 0 という条件である。従って $V_M$ は $r=(r_p)_p$ ごとの直和であり、各直和成分は各軸の和が 0 になる空間 $\mathbf 1_p^\perp$ のテンソル積である。これは各軸を定数方向とその直交補空間に分ければ分かる。

$m=\prod_{p\mid M,\ p\ge P}p$ とし、小さい素数 $p<P$ について $d_p$ と $r_p=0$ かどうかを固定して添字を分類する。反転 $j\mapsto-j$ は $r_p$ の零・非零を保ち、$d_p$ を $-d_p-\mathbf 1_{r_p\ne0}\bmod p$ に移す。従って反転で移り合う類をまとめれば、反転で閉じた集合 $C$ に分割できる。その個数 $J$ は $B=\prod_{3\le p<P,\ p\text{ prime}}2p$ 以下である。

各 $C$ で、$H_M$ の Haar 変数を $C$ に制限した分布は、独立な $H_m$ の Haar 変数の積になる。実際、$r$ ごとに小さい素数の $d_p$ の組が 1 種または 2 種だけ指定される。異なる 2 組の評価汎関数は小さい軸のテンソル積上で独立である。各 $p\ge3$ に対し $\mathbf 1_p^\perp$ 上の異なる 2 座標の評価は線形独立で、他の軸でも各評価は非零だからである。従って実部分空間の射影は指定された各組で $V_m$ を独立に動かせる。トーラス上でも対応する積に全射となり、Haar 測度がその積に移る。

以上から **各 $C$ ごとに** $z|_C$ と独立一様座標 $x|_C$ を距離 $\delta\sqrt{|C|}$ 以下で結合できる。異なる $C$ の間の独立性は用いない。

## 5　大きな振幅の確率

$O(t)=e^{tK}$ の任意の成分を考える。[待ち時間の証明](../waiting/README_ja.md)第 5 節の固有ベクトル展開で共役な項を組にし、第 2 節の $(-1)^l$ を必要に応じて係数の複素共役に移す。すると長時間分布において成分は

$$
 \frac4M\sum_C S_C(z),\qquad
 S_C(z)=\sum_{l:j_l\in C}\operatorname{Re}
           \big(b_l e(z_{j_l}+z_{-j_l})\big),\qquad |b_l|\le1
$$

と書ける。添字 0 は使わない。$n_C$ をこの和の項数とし、$\sum_C n_C=N$ である。第 4 節の結合で各座標は高々 1 回しか現れないので、Cauchy–Schwarz により

$$
 |S_C(z)-S_C(x)|\le2\pi\delta|C|.
$$

$S_C(x)$ の項は独立で、平均 0、値域は $[-1,1]$ である。各項 $X$ について凸性より $\mathbb E e^{\lambda X}\le\cosh\lambda\le e^{\lambda^2/2}$。従って $\lambda>0$ について Hölder の不等式により

$$
 \mathbb E\exp\left(\frac{\lambda}{J}\sum_C S_C(z)\right)
 \le\prod_C\big(\mathbb E\exp(\lambda S_C(z))\big)^{1/J}
 \le\exp\left(\frac{2\pi\delta\lambda M+\lambda^2 N/2}{J}\right).
$$

$2\pi\delta\le1/96$ となるように $P$ を一度だけ大きく固定する。成分が $1/12$ 以上なら $\sum_C S_C\ge M/48$ なので、$\lambda=1/48$ と Markov の不等式から確率は $\exp(-M/(9216B))$ 以下になる。符号を反転しても同じである。先頭 2 行の絶対値の最大を $\mu_N$ とすると

$$
 \Pr_{\rm Haar}\{\mu_N\ge1/12\}\ \le\ 8N\exp(-\kappa M),
 \qquad \kappa=1/(9216B)>0.                                             \tag{3}
$$

[待ち時間の必要条件 (4)](../waiting/README_ja.md)から、$\Delta_N>0$ なら $\mu_N>1/6$ である。従って $p_N$ は (3) の右辺以下である。

## 6　長いゼロ区間を得る

$D=\exp(\kappa M/2)$ とする。Haar 一様の開始位相から、物理時間で $k/24$、$0\le k\le\lceil24D\rceil$ だけ進めた各位相も Haar 一様である。どこかの標本で $\mu_N\ge1/12$ となる確率は (3) の右辺の $\lceil24D\rceil+1$ 倍以下で、十分大きい $N$ で 1 未満となる。

従って全標本で $\mu_N<1/12$ となる開始位相は空でない開集合をなす。第 2 節の時間平均により実軌道はそこに任意に遅い時刻にも入る。$\|K\|\le2$ だから、$\mu_N$ の物理時間に関する Lipschitz 定数は 2 以下である。各標本から次の標本まで $\mu_N<1/12+2/24=1/6$ が保たれ、全長 $D$ で利得は 0 である。これで $L_N\ge D$ となり、第 1 節と合わせて定理が従う。$\square$

ここで $P,B$ は存在証明のための大きな定数であり、有限の鎖長に対する実用的な推定値ではない。

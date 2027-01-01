# 少数の余弦で指定した位相に近づくまでの指数下界

[一様開放鎖](README_ja.md)で $M=2N+1$、$\omega_l=2\cos(\pi l/M)$、$1\le l\le N$ とする。時刻 $0$ で全位相を $0$ とし、自然対数を使う。

**定理**　奇数 $r$ を使った目標

$$
\theta_l=\sum_r b_r\,2\cos(\pi rl/M),\qquad
\sum_r |b_r|\le C,\qquad b_r\in\mathbb R
$$

を考える。$C$ は固定し、添字と係数は $N$ ごとに選んでよい。$b_r\ne0$ の添字を $M$ を法として符号まで同一視し、$\pm1$ の類を除いた個数を $s$ とする。位相誤差を **1 周を単位にしたユークリッドノルム** で測る。

$$
\delta^2=\sum_{l=1}^N
\operatorname{dist}\!\left(\frac{t\omega_l-\theta_l}{2\pi},\mathbb Z\right)^2 .
$$

$N\to\infty$、$s=o(M)$、$t\to\infty$ を満たす任意の列で

$$
\boxed{\displaystyle
\liminf_{N\to\infty}\left(\frac{\log t}{N}+\delta^2\right)\ge\frac12 .}
\tag{1}
$$

特に **$\delta\le1/2$ なら $\liminf(\log t)/N\ge1/4$**。$\theta=0$ とした再帰にも、[指数上界の証明](sharper_ja.md)で使った利得が正になる目標にも適用できる。$M$ の素因数に制限はない。

ここでの $\delta$ は二乗和の平方根で、$\sqrt N$ では割っていない。第 5 節では、利得が正でも上記の全目標から遠い実時刻があることを示す。従って (1) は初回時刻 $\tau_N$ 自体の指数下界を与えるところまでは届かない。

## 1　整数列の Fourier 係数の積

$y=(y_j)_{j\in\mathbb Z/M\mathbb Z}$ を整数列とし、

$$
Y(X)=\sum_{j=0}^{M-1}y_jX^j,\quad
\zeta=e^{2\pi i/M},\quad A_k=Y(\zeta^k),\quad
B=\#\{k:A_k\ne0\}
$$

と置く。次の補題では $M\ge3$ を任意の奇数とする。

**補題**　$A_1\ne0$ なら

$$
\sum_{k:A_k\ne0}\log |A_k|\ \ge\ M-B . \tag{2}
$$

証明する。$\Phi_d$ を第 $d$ 円分多項式、$\varphi$ を Euler のトーシェント関数とし、

$$
D=\{d\in\mathbb N:d\mid M,\ \Phi_d\nmid Y\}
$$

と置く。円分多項式の既約性から $A_k\ne0$ は $\zeta^k$ の位数が $D$ に入ることと同値である。従って $M\in D$、$B=\sum_{d\in D}\varphi(d)$。モニック多項式による除法で

$$
Y=Z\prod_{\substack{u\mid M\\u\notin D}}\Phi_u,\qquad Z\in\mathbb Z[X].
$$

$v\in D$ ごとに原始 $v$ 乗根での値の積を取る。$Z$ の寄与も各 $\Phi_u$ の寄与も非零整数となる。実際、各積は整数係数多項式の終結式である。特に $v/u=p^a$ が素数の正の冪のとき

$$
|\operatorname{Res}(\Phi_v,\Phi_u)|=p^{\varphi(u)}. \tag{3}
$$

これは $p\mid u$ の場合も含む。$u=p^h m,\ p\nmid m$ と書けば、根の位数の比較から

$$
\Phi_v(X)=\frac{\Phi_m(X^{p^{h+a}})}{\Phi_m(X^{p^{h+a-1}})} .
$$

原始 $u$ 乗根 $\xi$ では分子・分母がともに単純零点を持つ。微分して比を取ると、絶対値は
$p\,|\Phi'_m(\xi^{p^{h+a}})/\Phi'_m(\xi^{p^{h+a-1}})|$ となる。二つの引数は $\xi$ を動かすといずれも全ての原始 $m$ 乗根を同じ重複度で走るため、積で導関数が消える。終結式の絶対値は引数を交換しても変わらず、(3) を得る。

ここで [時間割合の証明の第 3 節](gaps_ja.md) の議論を素数冪まで広げる。$M$ の約数 $w$ を確率 $\nu(w)=\varphi(w)/M$ で選ぶ。素数ごとの指数は独立で、$p^e\parallel M$ のとき $w$ での指数が $j$ になる確率は $\varphi(p^j)/p^e$ である。特に最大値 $e$ を取る確率は $1-1/p$。

$M$ から始め、素数を大きい順に一つずつ処理し、その素数の指数を一度で $w$ での値に下げる。$w\notin D$ なら途中で $v\in D$ から $u\notin D$ へ移り、$v/u=p^a$ となる。この特定の移動を通る確率は、$p$ 未満の素数での最終値は自由であることから、高々

$$
\nu(u)\prod_{\substack{q\mid M,\ q<p\\q\ {\mathrm{prime}}}}(1-1/q)^{-1}
\ \le\ \nu(u)\log p . \tag{4}
$$

最後の不等式は第 2 節で示す。従って $D$ から出る全ての移動について足すと

$$
\frac{M-B}{M}=\Pr(w\notin D)
\ \le\ \frac{1}{M}\sum_{v\to u}\varphi(u)\log p .
$$

各移動に対応する異なる終結式を (3) で評価し、残りの非零整数には絶対値の下界 $1$ を使えば (2) が従う。$\square$

## 2　奇素数にわたる積

(4) に必要なのは、奇素数 $p$ に対する

$$
\prod_{\substack{3\le q<p\\q\ {\mathrm{prime}}}}(1-1/q)^{-1}\le \log p . \tag{5}
$$

$p\ge23$ では [Rosser–Schoenfeld, *Approximate formulas for some functions of prime numbers*, 定理 8 の系 1、式 (3.30)](https://projecteuclid.org/journals/illinois-journal-of-mathematics/volume-6/issue-1/Approximate-formulas-for-some-functions-of-prime-numbers/10.1215/ijm/1255631807.pdf#page=7) を使う。$x=p$ として素数 2 の因子を取り除くと、左辺は

$$
 \frac{e^\gamma}{2}\log p\left(1+\frac{1}{\log^2 p}\right)
 < \frac{1.8}{2}\left(1+\frac19\right)\log p =\log p
$$

以下である。$\gamma$ は Euler 定数で、$e^\gamma<1.8$ は、例えば $H_{64}=\sum_{i=1}^{64}1/i$ として $e^\gamma\le e^{H_{64}}/64$ から確認できる。$3\le p<23$ では次の各値が $\log p$ 未満である。

| $p$ | 3 | 5 | 7 | 11 | 13 | 17 | 19 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 左辺の上界 | 1 | 1.5 | 1.875 | 2.188 | 2.407 | 2.607 | 2.770 |

[定数の検算](check_first_lower.py)では各有理数の指数関数を Taylor 多項式と等比級数で上から挟む。

## 3　補助座標の切り上げと切り捨て

$w_j^{(r)}=2\cos(2\pi rj/M)$、$j_l=(M+1)l/2\bmod M$ と置く。$r$ は奇数なので $w_{j_l}^{(r)}=(-1)^l\,2\cos(\pi rl/M)$ となり、$j_l$ は非零の対 $\{j,-j\}$ をちょうど一度ずつ代表する。

$$
 f_j=\frac{t w_j^{(1)}-\sum_r b_r w_j^{(r)}}{2\pi},\quad
 y_j=\lfloor f_j+1/2\rfloor\quad(j\ne0),\qquad
 e_j=f_j-y_j\quad(j\ne0),\qquad e_0=0 .
$$

同じ値の丸め方はそろえる。$j=0$ は物理位相にはない。$a=f_0-\lfloor f_0\rfloor$ として $y_0=\lfloor f_0\rfloor+\xi$ を二通り取り、$\xi=0,1$ の評価を重み $1-a,a$ で平均する。この平均を $\mathbb E$ と書く。物理時刻と初期条件は同じままである。偶対称性により、以下の Fourier 係数はすべて実数である。

$$
 \widehat e_k=\sum_j e_j\zeta^{jk},\qquad
 \sum_k|\widehat e_k|^2=2M\delta^2,\qquad
 A_k=\widehat f_k-\widehat e_k+\xi-a .
$$

**丸めの補題。**　全ての実数 $x$ について

$$
 \mathbb E|x+\xi-a|\le \frac{1+x^2}{2}.                               \tag{6}
$$

実際、$x-a,\ x+1-a$ が同符号なら左辺は $|x|$ である。異符号なら左辺は $(2a-1)x+2a(1-a)$ で、右辺との差は $(x-(2a-1))^2/2$ となる。この補題で物理位相に含まれない座標の丸め誤差を除ける。

**対数和。**　$\delta^2\ge1/2$ では (1) に必要な下界は既に満たされるので、以下 $\delta^2<1/2$ とする。$w^{(r)}$ の Fourier 係数は $\pm r$ にそれぞれ $M$ ずつあり、重なるときは加算する。従って $t\ge C+2\pi$ なら、十分大きい $M$ で両方の丸めについて

$$
 |A_1|\ge M(t-C)/(2\pi)-\sqrt M-1>0,\qquad
 |A_{\pm1}|\le M\left(1+\frac{t+C}{2\pi}\right).
$$

$\ell(x)=\log|x|$（$x\ne0$）、$\ell(0)=-1$ と定める。(2) がちょうど $\sum_k\ell(A_k)\ge0$ を保証する。零点も含めて $\ell(x)\le |x|-1$ が成り立つ。

$\pm1$ 以外に目標から現れる周波数は高々 $2s$ 個である。この群の $|A_k|$ のうち 1 未満のものは 1 に上げ、足りないところにも 1 を加えて $2s$ 個にする。$\sum_k|\widehat e_k|\le M$ と $2s\le M$ から合計は高々 $MC/\pi+3M$ である。従ってこの群の $\ell$ の和は相加相乗平均により $2s\log((2+C/(2\pi))M/s)$ 以下である。$s=0$ ならこの項を 0 と読む。

残る少なくとも $M-2s-2$ 個の周波数では $\widehat f_k=0$ なので、(6) により

$$
 \mathbb E\ell(A_k)\le\mathbb E|-\widehat e_k+\xi-a|-1
 \le (|\widehat e_k|^2-1)/2.
$$

全周波数にわたり足し、Parseval の等式を入れると

$$
\begin{aligned}
 \log\!\left(1+\frac{t+C}{2\pi}\right)
 \ \ge\ &
 \frac M4\left(1-2\delta^2\right)-\log M\\
 &-s\log\!\left(\frac{(2+C/(2\pi))M}{s}\right)-\frac{s+1}{2}.
\end{aligned} \tag{7}
$$

$s=o(M)$ なら $s\log(M/s)=o(M)$ である。$M=2N+1$ と $t\to\infty$ により (1) が従う。$\square$

**残りの項を許す拡張。**　$\sum_r|b_r|\le C$ を保ち、$\pm1$ 以外の類のうち任意の $s=o(M)$ 個を選ぶ。選んだ類と $\pm1$ の類に含まれない全項の係数絶対値和を $C_{\mathrm{tail}}$ とする。類の選び方も $C_{\mathrm{tail}}$ も $N$ に依存してよい。このとき項数に制限を課さずに

$$
\boxed{\displaystyle
\liminf_{N\to\infty}\left(\frac{\log t}{N}+\delta^2+
\frac{C_{\mathrm{tail}}}{\pi}\right)\ge\frac12 .}
\tag{8}
$$

実際、$f$ における残りの項の寄与を $f_{\mathrm{tail}}$ とすると $\sum_k|\widehat f_{{\mathrm{tail}},k}|\le MC_{\mathrm{tail}}/\pi$。$\pm1$ と選んだ類以外の周波数に対して

$$
 \mathbb E\ell(A_k)\le\mathbb E|-\widehat e_k+\xi-a|-1+|\widehat f_{{\mathrm{tail}},k}|
 \le\frac{|\widehat e_k|^2-1}{2}+|\widehat f_{{\mathrm{tail}},k}|
$$

を使えば、(7) の右辺から $MC_{\mathrm{tail}}/(2\pi)$ を引いた下界が得られる。これを $N$ で割って (8) が従う。

## 4　利得が正になる目標との関係

[上界の定数を改善した証明の第 1 節](sharper_ja.md)の $B_j$ は $d=M-2j$ とすると固有値 $i^d\,2\cos(\pi dl/M)$ を持つ。従って目標 $O_*=e^H$ の固有位相は、各係数に符号 $i^{d-1}$ を掛けて本稿の形に直せる。六つの項の係数の絶対値の和は $0.71546559$ で、$B_N$ が $d=1$ に当たるため $s\le5$ である。

この目標では、十分大きい $N$ で $\delta\le1/2$ が正の利得を保証する。実際、[位相誤差と行の変化の評価](../waiting/README_ja.md)により、先頭二行の各成分の変化は高々 $4\pi\delta/\sqrt M$。目標での指定測定と固定最適値の忠実度差は $4.9\cdot10^{-7}$ より大きく、各成分が $\epsilon$ 以内で動くと指定得点と固定得点の変化はそれぞれ $5\epsilon,8\epsilon$ 以下である。忠実度差の損失は $13\epsilon/4$ 以下なので、固定した半径なら十分大きい $M$ で利得が残る。

この議論で許される半径自体は小さな定数倍の $\sqrt M$ まで広がる。一方、(7) の指数下界が有効なのは $\delta^2<1/2$ に固定した余裕がある範囲である。従って、(1) が排除するのは、発散する準指数時刻に少数の余弦で指定した目標へこの高精度で接近する構成である。より粗い接近や、別の形の位相で利得が正になる可能性は残る。

## 5　余弦目標への接近は正利得の必要条件か

**補題**　任意の固定 $C>0$ に対し、十分大きい全ての $N$ で、利得が正でありながら、$\sum_r |b_r|\le C$ を満たす全ての目標から同時に $\delta\ge c_*\sqrt M$ 離れた実時刻がある。ここで $c_*>0$ は絶対定数で、目標の項数に制限はない。こうした時刻は任意に遅く取れる。

**実軌道で近似できる位相。**　以下、位相間の距離 $d_{\mathbb T}$ はラジアン単位で、各座標を $2\pi$ を法として測ったユークリッド距離とする。従って $d_{\mathbb T}(t\omega,\theta)=2\pi\delta$ である。

$2M$ の単元を符号まで同一視した代表元を取り、$W$ をそれらの $r$ について列 $(2\cos(\pi rl/M))_{l=1}^N$ を並べた行列とする。列数は $d=\varphi(M)/2\ge\sqrt M/2$ である。最後の不等式は奇素数冪ごとに $\varphi(p^a)^2\ge p^a$ から従う。[余弦列の内積](../waiting/README_ja.md)より

$$
W^{\mathsf T}W=M I_d-2\mathbf1\mathbf1^{\mathsf T}.
$$

実軌道 $t\omega\bmod 2\pi$ は $W$ の像のどの点にも任意に遅い時刻で近づける。実際、整数ベクトル $h$ が $h\cdot\omega=0$ を満たせば、円分体の自己同型により $\omega$ を他のどの列に替えても同じ等式が成り立つ。逆も明らかである。従って軌道の各指標の時間平均は、$W$ の像を $2\pi$ を法として閉包を取った部分トーラス上の Haar 平均に等しい。三角多項式による一様近似から連続関数にも同じことが成り立ち、任意の点の近傍への到達が従う。

**互いに離れた正利得の位相。**　第 4 節の六項目標 $\theta_*$ は $W$ の像に入る。$\alpha=10^{-8}$ とし、符号列 $z\in\{-1,1\}^d$ で摂動する。

$$
\beta(z)=\frac{\alpha}{\sqrt d}Wz,\qquad
\|\beta(z)\|_2\le\alpha\sqrt M .
$$

全ての $\theta_*+\beta(z)$ で先頭二行の成分変化は $2\alpha$ 以下である。$13(2\alpha)/4<4.9\cdot10^{-7}$ なので全てで利得が正である。

位相を $2\pi$ で折り返しても分離が保たれるように符号を選ぶ。$z$ を独立一様符号とし、指数関数を各座標に作用させる。各行の係数の二乗和から $\mathbb E|\beta_l|^4\le3(4\alpha^2)^2$ である。これは四乗を展開し、各符号が偶数回現れる項だけを残せば分かる。従って $|e^{ix}-1-ix|\le x^2/2$ により

$$
\mathbb E\|e^{i\beta(z)}-\mathbf1-i\beta(z)\|_2^2\le12N\alpha^4 .
$$

少なくとも半数の符号でこのノルムは $\alpha\sqrt M/8$ 以下となる。その中に符号の和が同じものが少なくとも $2^{d-1}/(d+1)$ 個ある。任意の符号列と異なる座標が $d/4$ 個以下の符号列は高々 $3^{d/4}(1+1/3)^d$ 個である。これは二項展開から分かり、底は $2$ より小さい。よって一つ選ぶごとにこの範囲を除いても $\exp(\Omega(d))$ 個を選べる。

選ばれた異なる $z,z'$ に対し、符号和が同じなので

$$
\|\beta(z)-\beta(z')\|_2
=\alpha\sqrt{M/d}\,\|z-z'\|_2\ge\alpha\sqrt M .
$$

弦長は弧長以下だから

$$
d_{\mathbb T}(\theta_*+\beta(z),\theta_*+\beta(z'))
\ \ge\ \|e^{i\beta(z)}-e^{i\beta(z')}\|_2
\ \ge\ \frac{3\alpha}{4}\sqrt M .
$$

**係数の絶対値和が有界な目標を覆う。**　単元以外の奇数 $r$ も含め、符号と $M$ を法とする同値な項をまとめる。得られる全列の行列を $U$ とすると $\|U\|\le\sqrt{2M}$ である。実際、第 3 節の巡回表示で $w^{(r)}$ は互いに直交し、各列の二乗ノルムは $4M$ 以下である。非零の各対から一つずつ取り出すと二乗ノルムは半分以下になる。

$\sum_r|b_r|\le C$ なら絶対値の大きい $k$ 項を残した後の残りの二乗和は高々 $C^2/k$。さらに残した各係数を $C/k$ 刻みでゼロ方向に丸めても、係数のユークリッド誤差の合計は $2C/\sqrt k$ 以下である。従って $k$ を $C,\alpha$ だけで十分大きく選べば、全目標は半径 $\alpha\sqrt M/8$ の多項式個の球で覆える。実際、誤差は $2\sqrt{2M}C/\sqrt k$ 以下で、中心は高々 $(M(2k+1))^k$ 個である。

これらの球の半径を $\alpha\sqrt M/4$ に広げても、各球には先ほど選んだ正利得の位相は高々一つしか入らない。$\exp(\Omega(d))$ は任意の多項式を上回るので、全ての目標から $\alpha\sqrt M/8$ 以上離れた正利得の位相がある。利得の連続性と実軌道の到達性から、実時刻でも距離 $\alpha\sqrt M/16$ 以上で正利得を実現できる。これで $c_*=\alpha/(32\pi)$ が使える。$\square$

この補題は正利得の時刻全体についての存在証明で、最初の正利得に向かう軌道がどの位相を通るかは決めていない。

# 大きい Fourier 係数の超過分を使った準指数時間の下界

$M=2N+1$、$L=\log t\to\infty$、$L=o(M)$ とする。物理時刻 $t$ の位相と目標の距離を周単位で測る。

**定理。** 奇数 $r$ を $M$ を法として符号までまとめ、$\sum_r|b_r|\le C$ は固定上限を持ち、
$\pm1$ 以外の非零の類の個数は $s=o(L)$ とする。このとき
$$
 \epsilon^2=\frac1N\sum_{l=1}^N
 \operatorname{dist}\left(\frac{t\cos(\pi l/M)-\sum_r b_r\cos(\pi rl/M)}{\pi},
                     \mathbb Z\right)^2,\qquad
 \boxed{\quad\liminf L\epsilon^2\ge0.0458 .\quad}                         \tag{1}
$$
[前稿](minor_numeric_ja.md)の $0.045$ を引き上げた。正利得や初回性を仮定しない。
証明では二つの損失の和を見積もり、大きな Fourier 係数のうち閾値を超えた分だけを新しい目標に加える。

## 1　小行列の列につく重み

$L\epsilon^2$ が $0.0458$ 以下の値に収束する部分列を仮定する。
[小行列式の評価](coarse_lower_ja.md)と[等号を排除する補題](minor_gap_ja.md)を使う。
$(1-x_*)e^{-x_*}=1/4$、$0<x_*<1$ とし、$a=4/x_*$、$b=e^{-x_*}$、$d=aL$、$p=d/M$。
$j\bmod M$ に対して
$$
 f_j=(t\cos(2\pi j/M)-\sum_r b_r\cos(2\pi rj/M))/\pi,\quad
 y_j=\lfloor f_j+1/2\rfloor,\quad e_j=f_j-y_j,\quad w_j=e_j^2,
 \quad \mathcal R=\sum_j w_j,\quad A=p\mathcal R .
$$
$\mathcal R=2N\epsilon^2+w_0$ だから $A=aL\epsilon^2+o(1)$ である。
行列 $Y=(y_{i+j})$ から各行を確率 $p$ で独立に選ぶ。選んだ行の集合を $R$、
$Y_R$ の行空間への直交射影の対角成分を $\ell_j$、$K=\mathbb E\sum_j\ell_j\sim d$ とする。
$$
 X_j=\sum_{i\in R}w_{i+j},\qquad
 \mathbb E_* Z=K^{-1}\mathbb E\sum_j\ell_j Z_j .
$$
$\phi$ は $\log$ の $b/2$ 未満の部分を $b/2$ での接線に替えたものとし、
$H(x)=b\log b+x-b-b\phi(x)$ とする。$H\ge0$ は凸で、$x\ge b$ で増加する。
[等号を排除する証明の (3)、(4)](minor_gap_ja.md) より、$\gamma_{ij}\ge0$、$\sum\gamma_{ij}\le1$ があり、
任意の非負の列 $v$ について
$$
 \mathbb E_*\sum_{i\in R} v_{i+j}=p\sum_j v_j+\sum_{ij}\gamma_{ij}v_{i+j},
 \qquad \mathbb E_*\phi(X)\ge\log b-o(1).
$$
従って $v=w$ を使うと
$$
 \mathbb E_*H(X)+\underbrace{\left(\tfrac14-\sum_{ij}\gamma_{ij}w_{i+j}\right)}_{\Lambda}
 \le A+\tfrac14-b+o(1) .                                                  \tag{2}
$$
左辺の両項とも非負である。$0.570<b<0.571$ より最終的に $0.32<A<0.327$、
$\limsup(A+1/4-b)<\delta=0.00593$ である。以下の定数比較は全て[有理数検算](check_cap.py)に含めた。

## 2　大きな誤差を含む行の数で条件付ける

$u=0.2267$、$S=\{j:w_j>u\}$、$D_j=\#\{i\in R:i+j\in S\}$ とする。
部分列を取り $p|S|\to\mu\in[0,1.5]$、$\mathbb P_*(D=0)\to P_0$ とする。
$\Gamma=\sum_{i+j\in S}\gamma_{ij}$ とすれば
$$
 \Lambda\ge(1/4-u)(1-\Gamma),\qquad
 \mathbb E_*(D-1)_+=p|S|+\mathbb P_*(D=0)-(1-\Gamma).                    \tag{3}
$$

$\mu$ を含む区間 $[l,v]\subset[0,1.5]$ を取る。$n\ge2$ なら
$$
 \mathbb E_*[X\mid D=n]\ge A-p|S|/4+nu\ge b+nu-(1+v)/4-o(1).
$$
実際、大きな誤差を生む行の選択を固定すると、残りの行の包含について射影の対角成分と
残りの誤差の二乗和はともに単調非減少である。独立な二値変数についての正の相関から、
重みを掛けても残りの和の条件付き平均は減らない。[前稿 (4)](minor_numeric_ja.md) と同じ計算である。
$Y_n=(nu-(1+v)/4)_+$、$h_n=Y_n^2/(2(0.571+2Y_n/3))$ とする。
$H(b+y)=y^2\int_0^1 t/(b+ty)\,dt$ で密度 $2t$ の Jensen を使うと
$H(b+y)\ge y^2/(2(b+2y/3))$ となる。従って条件付き Jensen から
$$
 \mathbb E_*H(X)\ge \mathbb E_*\big[h_D\mathbf1_{D\ge2}\big]-o(1).
$$
$H$ の $[b,\infty)$ での傾きは 1 以下なので、$o(1)$ は $n$ に一様である。

**重みを付けると多い側に寄る。**
$n\ge2$ で $h_n/(n-1)$ は非減少である。$h_n$ は $n$ の凸関数で $h_1=0$ だからである。
重みなしの二項分布 $D\sim\operatorname{Bin}(|S|,p)$ に対する重み付き確率の比も非減少である。
実際、各 $j$ で対象の $|S|$ 行を一様ランダムな順序で並べ、先頭 $n$ 個だけ選び、他の行の選択は固定する。
このとき $\ell_j$ は $n$ について非減少なので、条件付き平均を取り $j$ について足しても非減少である。

従って $(n-1)_+$ を掛けた二項分布を正規化した上で、この二つの単調関数の共分散は非負。
これにより $\mathbb E_*[h_D\mathbf1_{D\ge2}]$ は $\mathbb E_*(D-1)_+$ に
重みなしの $\mathbb E[h_D\mathbf1_{D\ge2}]/\mathbb E(D-1)_+$ を掛けた値以上になる。
後者の比は $n>10$ を両方から除くと小さくなる。$\mu>0$ なら、有限和の極限で
二項確率は Poisson 確率になり、比は $\mu$ について非減少である。
実際、平均を増やすと各 $n$ の重みには $n$ について増加する等比数列が掛かる。
$\mu=0$ なら直接 $h_n/(n-1)\ge h_2$ を使える。分母がゼロの場合も左辺非負で足りる。

以上から、次の量を使って (2)、(3) の二項を**同時に**抑えられる。
$$
 c(l,v)=\min\left(\tfrac14-u,\
 \frac{\sum_{n=2}^{10}(2l^{n-2}/n!)h_n}{\sum_{n=2}^{10}(2l^{n-2}/n!)(n-1)}\right),
 \qquad
 \boxed{\quad c(l,v)(\mu+P_0)\le\delta .\quad}                          \tag{4}
$$
$l=0$ の $n=2$ の重みは 1 である。

## 3　Fourier 係数の超過分の二乗和

$\widehat e_\nu=M^{-1}\sum_j e_j e^{-2\pi i\nu j/M}$、
$z_\nu=d|\widehat e_\nu|$、$V=\sqrt{A+1/4}$ と置く。$d^{-1}\sum_\nu z_\nu^2=A$。
各 Fourier 係数の偏角を保って絶対値を $\min(z_\nu,V)/d$ にした列を $\widehat e'_\nu$ とし、
その逆変換を $e'$ とする。$e$ は実偶なので $e-e'$ も実偶である。
$$
 A'=p\sum_j(e'_j)^2=\frac1d\sum_\nu\min(z_\nu,V)^2 .
$$

元の目標に $e-e'$ を周単位で加える。追加される係数絶対値和は
$\pi\sum_\nu|\widehat e_\nu-\widehat e'_\nu|=(\pi/d)\sum_\nu(z_\nu-V)_+$ である。
これは $\pi A/V$ 以下なので有界である。元と同じ整数を引くだけで新しい残差は $e'$ になる。
新目標に対する最近整数を使えば誤差はこれ以下である。
[小行列の有限評価 (8)](coarse_lower_ja.md) で元の $s$ 類だけを選び、追加分を全て残りの項として上から評価する。
総係数和は有界で、誤差二乗は $O(1/L)$、$s=o(L)$ なので、同稿 (4)、(5) により右辺は
$\exp(-2/a)+o(1)=\sqrt b+o(1)$ である。従って
$$
 \sqrt b-o(1)
 \le\sqrt{1/4+A'}+\frac1d\sum_\nu(z_\nu-V)_+
 \le V-\frac1{2Vd}\sum_\nu(z_\nu-V)_+^2 .
$$
最後は平方根の接線を用い、$z^2-V^2-2V(z-V)=(z-V)^2$ で整理した。これで
$$
 \limsup\frac1d\sum_\nu(z_\nu-V)_+^2
 \le\limsup 2V(V-\sqrt b)\le 1.004\delta .                               \tag{5}
$$
最後は $V^2<0.577$、$b>0.570$ から $2V/(V+\sqrt b)<1.004$ を使った。

## 4　元の誤差行列との積

$E=(e_{i+j})$、$E'=(e'_{i+j})$、$B=E'E^*$、$B_R=E'_R E_R^*$ とする。
巡回 Fourier 基底で $B$ は半正定値で、固有値は $M^2|\widehat e_\nu\widehat e'_\nu|$。
$0\le B_R\le E_R E_R^*$ である。
$f=\sum_\nu z_\nu\min(z_\nu,V)/(dA)$ とすると、(5) と Cauchy–Schwarz から
$$
 \liminf f\ge1-\sqrt{1.004\delta/0.32}>0.863 .
$$
一方、$B$ の対角成分は $f\mathcal R$ であり、
$\operatorname{tr}(B^2)\le M^4(V/d)^2\sum_\nu|\widehat e_\nu|^2$。
従って独立な行選択から
$$
 \mathbb E\operatorname{tr}B_R=fd\mathcal R,\qquad
 \frac{\mathbb E\operatorname{tr}(B_R^2)}{d\mathcal R^2}
 \le f^2+V^2/A\le2.79 .
$$
$J_R=\{j:D_j>0\}$、$Q_R$ をその外への座標射影、$P_R^E$ を $E_R$ の行空間への射影とする。
[特異値分解による評価](minor_gap_ja.md)第 5 節は $0\le B_R\le E_R E_R^*$ だけで適用でき、
$$
 \operatorname{tr}B_R\le\|E_R[:,J_R]\|_{\rm F}^2+
          \sqrt{\operatorname{tr}(B_R^2)\operatorname{tr}(P_R^E Q_R)} .
$$
第一項の期待値は $M(p|S|)(1/4+A)$ 以下である。
実際、$S$ に属する誤差を各 $1/4$ で抑え、他の誤差の和の期待値は $A$ 以下で $D_j$ と独立である。
また $Y_R+E_R$ の階数は $2+2s=o(d)$ 以下なので
$\mathbb E\operatorname{tr}(P_R^E Q_R)\le K\mathbb P_*(D=0)+o(d)$。
以上から
$$
 \limsup f\le 1.79\mu+\sqrt{2.79P_0} .
$$
$[0,1.5]$ を長さ $1/500$ の 750 区間に分ける。[検算](check_cap.py)で全区間について $c(l,v)>0$、
さらに $\delta/c(l,v)\ge l$ なら
$$
 1.79v+\sqrt{2.79(\delta/c(l,v)-l)}<0.856
$$
を有理数で確認した。従って (4) より $\limsup f<0.856$ となり、下限 $0.863$ と矛盾する。$\square$

ここでの計算機検算は有限個の定数比較に限られる。十分大きい $N$ の開始点は与えていない。
(1) の右辺が定数でも $\epsilon$ 自体の下界は $1/\sqrt{\log t}$ の大きさなので、
正利得から得られる[定数の上限](coarse_ja.md)との隔たりは依然として残る。外部査読前の研究ノートである。

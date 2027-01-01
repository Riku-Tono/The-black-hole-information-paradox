# 準指数時間の小行列式下界に明示的な定数を入れる

[等号を排除する証明](minor_gap_ja.md)の変数を用いる。$M=2N+1$、$L=\log t\to\infty$、$L=o(M)$ とする。奇数 $r$ の係数を符号と $M$ を法としてまとめ、$\sum_r|b_r|\le C$ とする。$\pm1$ を除く非零の類の個数を $s$ とする。

**定理。** 固定した任意の $C$ と $s=o(L)$ について
$$
 \boxed{\quad
 \liminf L\epsilon^2\ge0.045,\qquad
 \epsilon^2=\frac1N\sum_{l=1}^N
 \operatorname{dist}\left(
 \frac{t\cos(\pi l/M)-\sum_r b_r\cos(\pi rl/M)}{\pi},\mathbb Z\right)^2 .
 \quad}                                                                  \tag{1}
$$
より一般に、[同証明第 7 節](minor_gap_ja.md)の $C\le\log(M/L)$、$(1+s)\log(2+C)=o(L)$ でも成立する。従って、以前の定数 $2c_*=0.04496953\ldots$ からの改善幅を具体的に取れる。下界の次数は依然として $\epsilon\gg1/\sqrt L$ である。

以下、$L\epsilon^2$ が $0.045$ 以下の値に収束する部分列を仮定する。小さい誤差を含む行と大きい誤差を含む行を分けて条件付き期待値を取り、定性的な等号の排除を定量化する。

## 1　対数の損失と大きな誤差の個数

[等号を排除する証明の第 1、2 節](minor_gap_ja.md)の定義を簡単に振り返る。$(1-x_*)e^{-x_*}=1/4$、$0<x_*<1$、$a=4/x_*$、$b=e^{-x_*}$、$d=aL$、$p=d/M$ とする。$e_j$ は時刻の余弦と目標の差を巡回座標 $j\bmod M$ 上で周単位にし、最近整数を引いたものとする。$w_j=e_j^2\le1/4$、$\mathcal R=\sum_jw_j$、$A=p\mathcal R$ と置く。各行を独立に確率 $p$ で選び、選ばれた行の集合を $R$ とする。列 $j$ の誤差二乗和は $X_j=\sum_{i\in R}w_{i+j}$。最近整数からなる行列を選んだ行に制限し、行空間への直交射影の対角成分を $\ell_j$ とする。$K=\mathbb E\sum_j\ell_j\sim d$ とし、
$$
 \mathbb E_* Z=K^{-1}\mathbb E\sum_j\ell_j Z_j
$$
を重み付き平均とする。同証明の (3)、(4) より、任意の非負の重み $v_j$ に対し、$v$ に依存しない $\gamma_{ij}\ge0$、$\sum_{ij}\gamma_{ij}\le1$ があって
$$
 \begin{aligned}
 \mathbb E_*\sum_{i\in R}v_{i+j}
 &=p\sum_jv_j+\sum_{ij}\gamma_{ij}v_{i+j},\\
 \mathbb E_*\phi(X)&\ge\log b-o(1),\\
 \mathbb E_*H(X)&\le A-(b-1/4)+o(1).
 \end{aligned}                                                           \tag{2}
$$
ここで $\phi$ は $\log x$ の $x<b/2$ の部分を $b/2$ での接線に置き換えたもの、$H(x)=b\log b+x-b-b\phi(x)$ は非負の凸関数である。特に $H$ は $[b,\infty)$ 上で増加し、
$$
 H(b+y)=\int_0^y\frac{z}{b+z}\,dz\ge \frac{y^2}{2(b+y)}\qquad(y\ge0).
$$
また $\phi$ の $b$ での接線から $\mathbb E_*X\ge b-o(1)$。$A=aL\epsilon^2+o(1)$ であり、[有理数による検算](check_minor_numeric.py)より
$$
 \begin{gathered}
 0.570<b<0.571,\qquad 0.32<A<0.322\quad\text{（最終的に）},\\
 \delta:=0.00022,\quad 0.045a-(b-1/4)<\delta,\qquad
 \limsup\mathbb E_* H(X)\le\delta,\\
 \limsup\left(1/4-\sum_{ij}\gamma_{ij}w_{i+j}\right)\le\delta.
 \end{gathered}                                                          \tag{3}
$$

$u=0.23$ とし、大きな誤差の添字集合 $S=\{j:w_j>u\}$、列ごとの大きな誤差の個数 $D_j=\#\{i\in R:i+j\in S\}$、$\mu=p|S|$ とする。重みなしでは $D_j$ は二項分布に従う。$D_j\ge3$ なら $X_j\ge0.69$ なので、[同証明の式 (6)](minor_gap_ja.md) によって
$$
 \mathbb E_*H(X)\ge H(0.69)\Pr\{\operatorname{Bin}(|S|,p)\ge3\}.
$$
従って $\limsup\mu\le0.65$。実際、$\mu\le A/u$ なので、もし $0.65$ 以上の極限値があれば $p\to0$ と二項分布の極限から、右辺のその部分列での下極限は
$$
 \frac{(0.69-0.571)^2}{2\cdot0.69}
 \left(1-e^{-0.65}(1+0.65+0.65^2/2)\right)>\delta
$$
となる。

## 2　大きな誤差が二つ以上入る列の重み

小さい誤差の和を $X'_j=\sum_{i\in R,\ i+j\notin S} w_{i+j}$ とする。$D=n$ となる重み付き確率が正なら
$$
 \mathbb E_*[X'\mid D=n]\ge A-\mu/4 .                                      \tag{4}
$$
実際、各 $j$ ごとに $i+j\in S$ となる行の選択を全て固定する。残りの行の選択は独立であり、その包含について $\ell_j$ と $X'_j$ はともに単調非減少である。従って条件付きで $\mathbb E(\ell_j X'_j)$ は条件付き平均の積以上である。そのうち $X'_j$ の条件付き平均は $p\sum_{i\notin S}w_i\ge A-\mu/4$ であり、大きな誤差の行の選択に依存しない。$D_j=n$ の場合を集めて $j$ について足せばよい。

$\limsup\mu\le v$ が分かっているとし、
$$
 \kappa=2u-1/4-v/4>0
$$
と置く。$A\ge b-1/4-o(1)$ より、$n\ge2$ では (4) により
$$
 \mathbb E_*[X\mid D=n]\ge A-\mu/4+nu
 \ge b+(n-1)\kappa-o(1).
$$
ここでは $u\ge\kappa$ を用いた。任意の固定 $\kappa'<\kappa$、$\kappa'>0$ を取ると、十分大きい $N$ で全ての該当する $n\ge2$ について右辺は $b+(n-1)\kappa'$ 以上になる。条件付き Jensen と $H(b)=0$ から
$$
 \mathbb E_*[H(X)\mid D=n]\ge H(b+(n-1)\kappa')\ge (n-1)H(b+\kappa').
$$
従って $\limsup\mathbb E_*(D-1)_+\le\delta/H(b+\kappa)$ である。

一方 $\Gamma=\sum_{i,j:\,i+j\in S}\gamma_{ij}$ と置くと、(2) より $\mathbb E_*D=\mu+\Gamma$ である。$\sum_{ij}\gamma_{ij}w_{i+j}\le\Gamma/4+(1-\Gamma)u$ と (3) から $\limsup(1-\Gamma)\le50\delta$。$\mathbb E_* D=1-\mathbb P_*(D=0)+\mathbb E_*(D-1)_+$ を使うと
$$
 \limsup\big(\mu+\mathbb P_*(D=0)\big)
 \le\delta\big(50+1/H(b+\kappa)\big)
 \le\delta\left(50+\frac{2(0.571+\kappa)}{\kappa^2}\right).                \tag{5}
$$
まず $v=0.65$ に対し $\kappa=0.0475$ で右辺は $0.14$ 未満。次に $v=0.14$ に対し $\kappa=0.175$ なので
$$
 \limsup\big(\mu+\mathbb P_*(D=0)\big)<0.023 .                              \tag{6}
$$

## 3　Fourier 成分の除去と残るエネルギー

$E_R=(e_{i+j})_{i\in R,\ j\bmod M}$、$J_R=\{j:D_j>0\}$ とする。$D_R$ は $J_R$ の外への座標射影、$P_R^E$ は $E_R$ の行空間への直交射影とする。[同証明第 4、5 節](minor_gap_ja.md)と同じ分解で
$$
 \begin{aligned}
 \frac{\mathbb E\|E_R[:,J_R]\|_{\rm F}^2}{d\mathcal R}
 &\le (1+1/(4A))\mu\le1.8\mu,\\
 \frac{\mathbb E\operatorname{tr}(P_R^E D_R)}d
 &\le\mathbb P_*(D=0)+o(1).
 \end{aligned}
$$
一つ目では、大きい誤差は $M\mu/4$ 以下、小さい誤差は各 $j$ で $X'_j$ と $D_j$ の独立性から $MA\mu$ 以下である。二つ目では、行空間を元の最近整数行列の行空間から高々 $2+2s=o(d)$ 次元広げれば足りる。

$\rho=0.04$ とする。正規化 Fourier 係数 $\hat e_\nu=M^{-1}\sum_j e_j e^{-2\pi i j\nu/M}$ のうち絶対値が大きい順に $\lfloor \rho d\rfloor$ 個を消し、同値のときは $\nu,-\nu$ を隣に並べ、最後の対が分かれるときだけ一つ余分に消す。消した集合を $S'$ とし、残りの周波数への直交射影を $T$、残存比率を
$$
 f=\frac{M}{\mathcal R}\sum_{\nu\notin S'}|\hat e_\nu|^2\in[0,1]
$$
とする。$E=(e_{i+j})$、$B=ETE^*$、$B_R=E_R T E_R^*$ と置く。$B$ の固有値は残した $M^2|\hat e_\nu|^2$ と 0 であり、和は $fM\mathcal R$、最大値は消した分の平均 $(1-f)M\mathcal R/|S'|$ 以下である。各対角成分は $f\mathcal R$ なので
$$
 \begin{aligned}
 \mathbb E\operatorname{tr}B_R&=fd\mathcal R,\\
 \frac{\mathbb E\operatorname{tr}(B_R^2)}{d\mathcal R^2}
 &\le\frac{p^2\operatorname{tr}(B^2)+pM f^2\mathcal R^2}{d\mathcal R^2}
 \le f^2+\frac{f(1-f)}\rho+o(1)\le 7.25+o(1).
 \end{aligned}
$$
ここで消した分と残った分をそれぞれ使うことが効く。[同証明の式 (12) の途中](minor_gap_ja.md)の特異値分解による不等式
$$
 \operatorname{tr} B_R\le \|E_R[:,J_R]\|_{\rm F}^2+
       \sqrt{\operatorname{tr}(B_R^2)\operatorname{tr}(P_R^E D_R)}
$$
に期待値を取り、Cauchy–Schwarz と (6) を使うと
$$
 \limsup f\le 1.8\cdot0.023+\sqrt{7.25\cdot0.023}<0.45 .                     \tag{7}
$$

## 4　目標を変えたときの矛盾

[同証明第 6 節](minor_gap_ja.md)のとおり $S'$ の Fourier 成分を目標に加える。今回は個数が $o(L)$ とは限らないので、元の $s$ 類以外は全て [小行列式の有限評価 (8)](coarse_lower_ja.md) の残りの項として扱う。追加分の係数絶対値和は
$$
 \pi\sum_{\nu\in S'}|\hat e_\nu|\le
 \pi\sqrt{|S'|\mathcal R/M}=\pi\sqrt{(\rho+o(1))A}
$$
以下。新しい誤差 $\epsilon'$ では元の丸めをそのまま使っても $2N(\epsilon')^2\le f\mathcal R$ となる。従って有限評価の左辺の上極限は (3)、(7) より
$$
 \sqrt{1/4+0.322\cdot0.45}+\sqrt{0.04\cdot0.322}<0.75 .
$$
一方、右辺は $\exp(-2/a)=\sqrt b>0.75$ に収束する。実際、総係数和は $C+O(1)$ であり、[等号を排除する証明第 7 節](minor_gap_ja.md) と同じく、階数については $C+O(1)=O(\log(M/L))$、先頭の対数和については $(1+s)\log(2+C+O(1))=o(L)$ で十分である。これは矛盾であり、定理が従う。$\square$

数値の比較は [check_minor_numeric.py](check_minor_numeric.py) で有理数によって確認できる。定数 $0.045$ の最適性は主張しない。以上は外部査読前の導出である。

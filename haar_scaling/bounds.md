## 全探索での上下界

**定理 1.** 上記の測定木に対し、ある定数 $c_0>0$ と十分大きな $N$ で
$$
 c_0 d^{-3/2}\ \le S_A\ \le \frac{1}{2\sqrt{d(d-1)}}.
$$
右辺は $N\ge2$ で成立する。以下はこの模型のための導出である。文献が直接与えるのは群上の集中、不変積分などの道具である。

### 上界

$U$ の正規化 Choi ベクトルは $\mathrm{vec}(U)/\sqrt d$ の並べ替えである。固定手順の忠実度は $0\le M\le I$ の期待値なので、純粋状態間のトレース距離を使うと $|A_j(U)-A_j(V)|\le\|U-V\|_{\mathrm{HS}}/\sqrt d$。最大化で Lipschitz 定数は増えない。全体位相に不変なので、非規格化 Hilbert–Schmidt 計量の $SU(d)$ で積分できる。Ricci 曲率 $d/2$ からの Poincaré 不等式だけでも $S_A^2=\operatorname{Var}A_1-\operatorname{Var}\bar A\le 2/d^2$ である。

さらに左から出力パウリ列を掛けても $A_j$ は変わらない。$j$ 上は復号の最初で打ち消せ、残りは部分トレースで消える。従って群上の調和展開で随伴表現の成分が消える。全パウリ列との共役で不変なトレースゼロ行列はゼロだからである。

具体的に、$U(d)$ の最高ウェイト $\lambda_1\ge\cdots\ge\lambda_d$ は整数で、位相不変性から $\sum_i\lambda_i=0$。この計量で $-\Delta$ の固有値は
$$
 \sum_i\lambda_i^2+\sum_{i<j}(\lambda_i-\lambda_j)
 =\sum_i\lambda_i^2+2\sum_{i=1}^{d-1}\sum_{j\le i}\lambda_j.
$$
これは Casimir $\sum_{ij}E_{ij}E_{ji}$ を最高ウェイトベクトルに作用させ、上三角の生成子を右端へ交換すれば得られる。正の成分の和が 1 なら随伴表現である。2 以上なら二乗和は 4 以上、両端の部分和はそれぞれ 1 以上、内側はすべて 2 以上となる（単調な整数列であることによる）。従って非定数の残りの固有値は $4(d-1)$ 以上。Peter–Weyl 展開と $\|\nabla A_j\|^2\le1/d$ から主張を得る。

### 下界の短い証明

$m=\mathbb E h_j$ とする。固定手順の平均はゼロで、Haar 集中
$\Pr(F-\mathbb EF>x)\le\exp[-dx^2/(4L^2)]$
を $L$-Lipschitz 関数に使う。手順数と $f$ の Lipschitz 定数 $4/\sqrt d$ を考慮すると $m=O(d^{-1/2})$。逆に早期放射をすべて $Z$ 測定し、結果別に回転を選ぶ手順を考える。各枝に対応する Haar 直交 2 列 $u_0,u_1$ について $z_b=u_b^\dagger P_{jZ}u_b$ と書く。$Z$ 相関だけでも符号を合わせて残り 2 軸の和を非負にできるので
$$
 m\ge\tfrac12\mathbb E|z_0-z_1|\ge \frac{d}{2(d-1)}\mathbb E|z_0|=\Omega(d^{-1/2}).
$$
$\mathbb E[z_1\mid u_0]=-z_0/(d-1)$ と $(1+z_0)/2\sim{\mathrm{Beta}}(d/2,d/2)$ を使った。$\mathbb E z_0^2=1/(d+1)$、$\mathbb E z_0^4=3/[(d+1)(d+3)]$ と Hölder 不等式で最後のオーダーが従う。

$H=h_1-h_2$ とする。各 $f=f_{jT}$ は $\Delta f=-2df$ を満たす（随伴表現）。また $\operatorname{Lip}(f)\le 2\sqrt3\, b_T/\sqrt d$。従って定数 $\epsilon>0$ を十分小さく取ると、$b_T\le\epsilon$ のすべての $f$ が $m/2$ 未満である確率が 1 に近づく。一方で $h_j\ge m/2$ が高確率で成立する。いずれも上記の集中不等式で、前者のみ $e^{\kappa d}$ 個以下の和を取る。

固定した二手順について $g=f_{1T}-f_{2T'}$ と置く。二次積分と部分積分から
$$
 \mathbb E[d\|\nabla g\|^2]=\frac{2d^2}{d^2-1}(b_T^2+b_{T'}^2).
$$
$\|\nabla g\|=O(d^{-1/2})$、$\|\nabla^2g\|_{\mathrm{op}}=O(d^{-1})$ は手順に一様である。後者は単位 HS ノルムの方向で二階微分し、挿入した二行列にトレースの Cauchy–Schwarz を使う。従って左辺の括弧内は $O(d^{-1/2})$-Lipschitz。定数幅を外れる確率は $\exp[-\Omega(d^2)]$ で、全手順対を足しても消える。よってある $a>0$ で $\|\nabla H\|^2\ge a/d$ が高確率で成立する。異なる実解析関数の同点集合は測度ゼロで、同一の関数はまとめられる。

最大関数の折れ曲がりを扱うため、$h_j$ を $\beta^{-1}\log\sum_T\exp(\beta f_{jT})$ で近似する。ラプラシアンは各 $\Delta f_{jT}$ の重み付き平均に非負の勾配分散を足したもの。$\beta\to\infty$ で超関数の意味で
$$
 \Delta h_j=-2dh_j+\nu_j,\qquad \nu_j\ge0,\qquad \nu_j(SU(d))=2dm
$$
となる。$\psi_t(x)=\max(-t,\min(t,x))$ として、滑らかな近似を通じて部分積分すれば
$$
 \mathbb E[\mathbf1_{\{|H|<t\}}\|\nabla H\|^2]
 \le t\{2d\,\mathbb E|H|+4dm\}=O(t\sqrt d).
$$
ここで $h_j\ge0$。近似は固定 $d$ で一様収束し、勾配はほとんど至る所で収束して一様有界である。ゆえに
$$
 \Pr(|H|<t)\le o(1)+Ctd^{3/2}.
$$
$t=c\,d^{-3/2}$ で $c$ を小さく取ると右辺は $1/2$ 以下。したがって $\mathbb E H^2=\Omega(d^{-3})$。$S_A^2=(N-1)\mathbb E H^2/(32N)$ から下界が従う。これは小さすぎる差を排除する議論で、より大きな差の確率までは抑えていない。


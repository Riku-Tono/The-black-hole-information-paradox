# 準指数時間の位相誤差　小行列式の下界で等号が残らないこと

[小行列式による下界](coarse_lower_ja.md)の設定で $M=2N+1$、$L=\log t\to\infty$、$L=o(M)$ とする。奇数 $r$ を $M$ を法として符号までまとめ、
$$
 \theta_l=\sum_r 2b_r\cos(\pi rl/M),\qquad
 \epsilon^2=\frac1N\sum_{l=1}^N
 \operatorname{dist}\left(\frac{2t\cos(\pi l/M)-\theta_l}{2\pi},\mathbb Z\right)^2
$$
とする。$\sum_r|b_r|\le C$ は固定上限を持ち、$\pm1$ 以外の非零の係数の類の個数は $s=o(L)$ とする。周波数と係数は $N$ ごとに選んでよい。

**定理。**　$C$ にも依存しない定数 $\eta>0$ があり、上記のすべての列に対し
$$
 \boxed{\quad\liminf L\epsilon^2\ \ge\ 2c_*+\eta,\qquad
  c_*=\max_{x>0}\frac{x}{8}(e^{-x}-1/4)=0.0224847694\ldots .\quad}
$$
従来の定数 $2c_*$ に漸近的に近づく列も排除できる。$\eta$ の値は明示しない。第 3 節には大きな誤差が一定数以上残る場合の定量式も示す。第 7 節では係数の上限が増える場合も扱う。

証明は物理位相が時刻 0 に一斉に 0 であったことを使う。初回性や正利得の仮定は使わない。$\epsilon$ の下界は依然として $1/\sqrt{\log t}$ の定数倍にとどまり、初回時刻の指数下界には達しない。

## 1　ランダムな行に対する二つの平均

$(1-x)e^{-x}=1/4$ の $0<x<1$ にある唯一の解を $x_*$ とし、
$$
 a=4/x_*,\qquad b=e^{-4/a},\qquad c_0=2c_*=(b-1/4)/a,\qquad
 d=aL,\quad p=d/M
$$
とする。以下 $L\epsilon^2$ が有界な部分列で考える。

$j\bmod M$ 上の巡回座標を使う。
$$
 f_j=\frac{t\cos(2\pi j/M)-\sum_r b_r\cos(2\pi rj/M)}{\pi},\qquad
 y_j=\lfloor f_j+1/2\rfloor,\quad e_j=f_j-y_j,\quad
 w_j=e_j^2,\quad \mathcal R=\sum_j w_j .
$$
$Y=(y_{i+j})$、$E=(e_{i+j})$ とする。$0\le w_j\le1/4$ で、$j=(M+1)l/2\bmod M$ は各非零対の代表を一つずつ取るから
$$
 \mathcal R=2N\epsilon^2+w_0,\qquad
 p\mathcal R=aL\epsilon^2+o(1).                                           \tag{1}
$$

行を独立に確率 $p$ で選んだ集合を $R$ とし、行制限を $Y_R,E_R$ と書く。$Y_R$ の行空間の直交射影を $P_R$、その対角成分を $\ell_j$ とする。$k=\operatorname{rank}Y_R=\sum_j\ell_j$、$K=\mathbb E k$ と置く。ここで確率は行を選ぶ操作だけに使っている。[前稿第 1、2 節](coarse_lower_ja.md)の階数評価 (4)、(5) から
$$
 K/d\to1.
$$
各列の誤差の二乗和 $X_j=\sum_{i\in R} w_{i+j}$ に対し二種類の平均を使う。$R,j$ に依存する任意の変数 $Z_j$ について
$$
 \mathbb E_* Z=\frac1K\,\mathbb E\sum_j\ell_j Z_j
$$
を重み付き平均とする。これは確率平均であり、対応する確率を $\mathbb P_*$ と書く。重みなしの $X_j$ の分布は $j$ によらず、これを $X_0$ で代表させる。

**単調性。**　$Z_j$ が $R$ の包含について単調非減少で、分布が $j$ によらなければ
$$
 \mathbb E_* Z\ge\mathbb E Z_0.                                             \tag{2}
$$
実際、行を足すと射影先が広がるので $\ell_j$ も単調非減少である。独立な二値変数の二つの単調非減少関数の共分散は非負である。変数が一つなら共分散は二つの増分の積に $p(1-p)$ を掛けたものになり、一般の場合は一変数で条件付けて共分散を分解すれば帰納法で従う。これを各 $j$ で $\ell_j,Z_j$ に使えば (2) を得る。

**一行を加えたときの増分。**　$\Delta_i\ell_j=\ell_j(R\cup\{i\})-\ell_j(R\setminus\{i\})\ge0$ とする。[前稿第 2 節の (6)](coarse_lower_ja.md)と同じく
$$
 \mathbb E_* X=p\mathcal R+\sum_{ij}w_{i+j}\gamma_{ij},\qquad
 \gamma_{ij}=\frac{p(1-p)}K\mathbb E\Delta_i\ell_j,\qquad
 \sum_{ij}\gamma_{ij}\le1.                                                \tag{3}
$$
実際、$i$ 以外の選択を固定して $\mathbf1_{i\in R}\ell_j$ の平均を取れば第一式が出る。$\sum_j\Delta_i\ell_j=\Delta_i k$ で、選んだ行のうち除去により階数が下がるものはどの基底にも含まれる。従って $p\sum_i\mathbb E\Delta_i k\le K$ となる。(3) 第一式は $w$ を部分集合に制限し、$X,\mathcal R$ を対応して置き換えても同じ $\gamma$ で成立する。

## 2　対数の損失を残す

$x\ge0$ に対し、凹な単調増加関数とその接線からの差を
$$
 \phi(x)=
 \begin{cases}
  \log x & x\ge b/2,\\
  \log(b/2)+2x/b-1 & x<b/2 ,
 \end{cases}
 \qquad
 H(x)=b\log b+x-b-b\phi(x)
$$
と定める。$H\ge0$、零点は $b$ のみであり、無限大では $H(x)/x\to1$ である。

**補題。**　以上の条件で
$$
 \mathbb E_*\phi(X)\ge\log b-o(1),\qquad
 0\le\mathbb E_*H(X)\le a(L\epsilon^2-c_0)+o(1).                            \tag{4}
$$

**証明。**　$X_j$ が小さい順に $Y_R$ の独立な列を選び、$k$ 本の集合 $J$ を取る。[前稿第 2 節](coarse_lower_ja.md)の部分和分は単調な $\phi$ にも使えるため
$$
 \sum_{j\in J}\phi(X_j)\le\sum_j\ell_j\phi(X_j).
$$
さらに $I\subset R$ の $k$ 行を取り、$A=Y[I,J]$ を正則にする。$A$ は整数行列なので $|\det A|\ge1$。$E'=E[I,J]$ とし、特異値は大きい順に並べる。$A+E'$ は余弦から作った階数 $m=2+2s$ 以下の行列である。階数 $m$ の摂動に対する特異値の不等式より
$$
 2\sum_{i>m}\log\sigma_i(A)
 \le \sum_{i=1}^{(k-m)_+}\phi(\sigma_i(E')^2)
 \le \sum_{j\in J}\phi(X_j)+m|\phi(0)| .                                  \tag{5}
$$
最後の不等式では、抜けた高々 $m$ 個の項を足す費用を $m|\phi(0)|$ とし、$(E')^*E'$ の各対角成分が固有値の凸結合であることを使った。結合の重みはユニタリ行列の成分絶対値の二乗で列和も 1 なので、凹性から固有値に $\phi$ を作用させた和は対角成分に作用させた和以下である。対角成分はそれぞれ $X_j$ 以下である。

先頭の高々 $m$ 個の対数の和の期待値は $2L+o(L)$ 以下である。実際、[前稿第 3 節の (8) の証明](coarse_lower_ja.md)によれば
$$
 \mathbb E\sum_{i\le\min(k,m)}\log\sigma_i(A)
 \le 2\log(1+d(1/2+(t+C)/\pi))+
  2s\log\left(1+\frac{d}{2s}
    \left(C/\pi+\sqrt{1/4+2dN\epsilon^2/M}\right)\right).
$$
$s=0$ なら第二項を 0 とする。平方根は有界であり、$s=o(L)$ から第二項は $o(L)$ である。$k=0$ では空の行列式を 1 とする。以上を (5) と合わせると
$$
 0\le2\mathbb E\log|\det A|\le4L+o(L)+K\,\mathbb E_*\phi(X).
$$
$K/d\to1$ と $\log b=-4/a$ から第一式が従う。$H$ の定義、(1)、(3) と $w_j\le1/4$ により第二式を得る。$\square$

## 3　大きい誤差の個数に応じた上積み

任意の固定 $0<u<1/4$ で $S_u=\{j:w_j>u\}$ とする。$X_0$ は $u$ と二項変数 $\#(R\cap S_u)$ の積以上である。任意の正整数 $n$ で $nu>b$ なら、(2) と (4) より
$$
 a(L\epsilon^2-c_0)+o(1)
 \ge H(nu)\,\mathbb P\{\operatorname{Bin}(|S_u|,p)\ge n\}.                   \tag{6}
$$
実際、$x\ge nu$ なら $H(x)\ge H(nu)>0$ であり、$X_j\ge nu$ は単調な事象である。例えば $\liminf p|S_u|\ge v>0$ なら右辺の下極限は
$$
 (nu-b-b\log(nu/b))
 \left(1-e^{-v}\sum_{i=0}^{n-1}\frac{v^i}{i!}\right)>0
$$
以上である。これは $p\to0$ と二項分布の各固定個数の確率の極限から分かる。

以下、$L\epsilon^2\to c_0$ となる列を仮定し、矛盾を導く。このとき
$$
 p\mathcal R\to b-1/4>0,\qquad
 p|S_u|\to0\quad(0<u<1/4),\qquad
 X\to b\quad(\mathbb P_*\text{ で確率収束}) .                               \tag{7}
$$
二番目は (6) で $n>b/u$ とすれば従う。三番目は (4) と $H$ の零点の性質から従う。さらに (4) の第一式と接線による上界で $\liminf\mathbb E_*X\ge b$ だから、(3) より
$$
 \mathbb E_* X\to b,\qquad
 \sum_{ij}w_{i+j}\gamma_{ij}\to1/4,\qquad
 \sum_{i,j:\,w_{i+j}\le u}\gamma_{ij}\to0\quad(0<u<1/4).                    \tag{8}
$$
最後は $\sum\gamma_{ij}\le1$ と各係数が最大でも $1/4$ であることによる。

## 4　大きい誤差を含む列に射影の重みが集中する

ここから $u=1/8$ を固定し、$S=S_u$ と略す。大きい誤差を一つでも含む列の集合と、小さい誤差に限った和を
$$
 J_R=\{j:\exists i\in R,\ i+j\in S\},\qquad
 X'_j=\sum_{i\in R,\ i+j\notin S}w_{i+j}
$$
とする。$J_R$ は第 2 節の独立列の集合 $J$ とは別である。

まず、重みなしでは $X'_0$ が $b-1/4$ に二乗平均で収束する。実際、平均は $p\mathcal R+O(p|S|)$ であり、分散は $p\sum_j w_j^2$ 以下である。任意の固定 $0<v<1/4$ に対し
$$
 p\sum_j w_j^2\le v p\mathcal R+p|S_v|/16
$$
なので、(7) を使ってから $v\downarrow0$ とすれば分散は 0 に向かう。

重み付きでも、(3) の制限版と (8) より $\mathbb E_* X'\to b-1/4$。さらに $(b-1/4-X'_j)_+$ は単調非増加なので、(2) の逆向きが使えて
$$
 \mathbb E_* (b-1/4-X')_+\le\mathbb E (b-1/4-X'_0)_+\to0.
$$
平均の収束と合わせると $X'\to b-1/4$ が重み付きの絶対平均で成り立つ。従って $X-X'\to1/4$ が $\mathbb P_*$ での確率収束として成り立つ。$j\notin J_R$ では $X_j-X'_j=0$ なので
$$
 \mathbb E\sum_{j\notin J_R}\ell_j=o(d).                                  \tag{9}
$$

一方、誤差行列自身については
$$
 \mathbb E\|E_R[:,J_R]\|_{\rm F}^2=o(d\mathcal R).                           \tag{10}
$$
ここで $[:,J_R]$ は列制限を表す。実際、大きな誤差からの寄与は $Mp|S|/4=o(M)$ 以下である。小さな誤差からの寄与については、各 $j$ で $X'_j$ と事象 $j\in J_R$ が互いに異なる行の選択だけに依存するため独立であり、寄与は $M p\mathcal R\,p|S|=o(M)$ 以下となる。$d\mathcal R=M p\mathcal R$ は $M$ と同じオーダーであり、(10) を得る。

## 5　誤差が少数の Fourier 周波数に集中する

$E_R$ の行空間への射影を $P^E_R$ とする。$Y_R+E_R$ の階数は高々 $m=o(d)$ なので、$E_R$ の行空間は $Y_R$ の行空間を高々 $m$ 次元広げた空間に含まれる。$D_R$ を $J_R$ 以外の列に対応する座標射影とすると、(9) より
$$
 \mathbb E\operatorname{tr}(P^E_R D_R)=o(d).                               \tag{11}
$$

$\hat e_\nu=M^{-1}\sum_j e_j e^{-2\pi\mathrm i j\nu/M}$ とする。固定した $0<\rho<1$ に対して、絶対値の大きい順に $\lfloor\rho d\rfloor$ 個の Fourier 周波数を消す直交射影を $T$ とする。同点の選択は固定する。$T$ は $R$ に依存しない。$B_R=E_R T E_R^*$ と置く。次の評価を示す。
$$
 \mathbb E\operatorname{tr}(B_R^2)\le (1+1/\rho)d\mathcal R^2,\qquad
 \mathbb E\operatorname{tr} B_R=o(d\mathcal R).                             \tag{12}
$$

**二乗の評価。**　$B_R$ は $B=ETE^*$ の主小行列である。$E$ は列反転で巡回行列になり、正規直交 Fourier ベクトルを符号反転した周波数のベクトルの $M\hat e_{\pm\nu}$ 倍に移す。よって $B$ の固有値は残った $M^2|\hat e_\nu|^2$ と 0 である。消す前の和は $M\mathcal R$ なので、残った最大値は $M\mathcal R/(\rho d)$ 以下。各対角成分は $\mathcal R$ 以下だから、非対角と対角を分けると
$$
 \mathbb E\operatorname{tr}(B_R^2)
 \le p^2\operatorname{tr}(B^2)+p M\mathcal R^2
 \le p^2\frac{(M\mathcal R)^2}{\rho d}+d\mathcal R^2.
$$

**一次の評価。**　$E_R=U\Sigma V^*$ を正の特異値だけに制限した特異値分解とする。$Z=U^*B_RU$、$Q=V^*D_RV$ と置けば $0\le Z\le\Sigma^2$、$0\le Q\le I$。$\operatorname{tr} Q=\operatorname{tr}(P^E_R D_R)$ であり、$B_R$ の像は $U$ の列空間に含まれる。従って
$$
 \begin{aligned}
 \operatorname{tr} B_R
 &=\operatorname{tr}(Z(I-Q))+\operatorname{tr}(ZQ)\\
 &\le \operatorname{tr}(\Sigma^2(I-Q))
       +\sqrt{\operatorname{tr}(B_R^2)\operatorname{tr}Q}\\
 &=\|E_R[:,J_R]\|_{\rm F}^2
       +\sqrt{\operatorname{tr}(B_R^2)\operatorname{tr}(P^E_R D_R)} .
 \end{aligned}
$$
最初の不等式は正半定値行列の積のトレースの非負性と、$\operatorname{tr}Q^2\le\operatorname{tr}Q$ を用いた Cauchy–Schwarz による。平均を取り、(10)、(11) と二乗の評価を使うと (12) の第二式が従う。

しかし $\mathbb E\operatorname{tr} B_R=p\operatorname{tr}B$ だから、(12) は
$$
 \sum_{\nu\ \text{残存}}|\hat e_\nu|^2=o(\mathcal R/M)
$$
を意味する。これは任意の固定 $\rho>0$ で成立する。$\rho=1/2,1/3,\ldots$ を順に使い、残りの比率がそれぞれ $\rho$ 以下になるほど先で切り替える対角選択により、消す周波数を $o(d)=o(L)$ 個としながら同じ結論を保てる。消す集合を反転対称に拡大して $S'$ とする。

## 6　新しい目標への近似と矛盾

$e_j$ は実数で偶対称なので、$\hat e_\nu$ は実数で $\hat e_\nu=\hat e_{-\nu}$ である。第 5 節の $S'$ に対し
$$
 e^{\rm low}_j=\sum_{\nu\in S'}\hat e_\nu e^{2\pi\mathrm i j\nu/M}
$$
とする。$f$ から $e^{\rm low}$ を差し引くことは、目標に奇数次余弦を加えることと同じである。実際、各非零対の一つに対して奇数 $r\equiv\nu\bmod M$ を取り $b_r$ を $2\pi\hat e_\nu$ 増やし、$0\in S'$ なら $b_M$ を $\pi\hat e_0$ 増やせばよい。係数絶対値和の増加は
$$
 \pi\sum_{\nu\in S'}|\hat e_\nu|
 \le \pi\sqrt{|S'|\mathcal R/M}=o(1)
$$
以下であり、類の数はなお $o(L)$ である。

新しい目標について、丸める整数に同じ $y_j$ を使うだけでも、Parseval の等式により新しい誤差 $\epsilon'$ は
$$
 2N(\epsilon')^2\le\sum_j|e_j-e^{\rm low}_j|^2
 =M\sum_{\nu\notin S'}|\hat e_\nu|^2=o(\mathcal R)
$$
を満たす。(1) により $L(\epsilon')^2\to0$ となる。これは新しい目標に対する[前稿の下界 (1)](coarse_lower_ja.md)の $\liminf L(\epsilon')^2\ge c_0>0$ に矛盾する。

## 7　固定上限の取り方によらない正の差

$C$ を動かし、最終的に
$$
 C\le\log(M/L),\qquad (1+s)\log(2+C)=o(L)                                \tag{13}
$$
を仮定しても、ここまでの議論が通ることを示す。どんな固定上限でも、$s=o(L)$ なら (13) を満たす。以下 $L\epsilon^2$ の有界な部分列で議論する。

1. **階数。**　$\log(2+C)=o(L)$ より $t>C+\pi$ となる。[前稿 (3)](coarse_lower_ja.md) における全行列の階数が $O(L)$ なら、$u=M/L\to\infty$、$\mathcal R=O(u)$、$C\le\log u$ から、同式の右辺は $O(L+\log M+L\log u)=o(M)$ で左辺 $M-O(L)$ と矛盾する。第 1 節の $K/d\to1$ が従う。$C$ を $C+o(1)$ に増やしても同じである。
2. **先頭の対数和。**　第 2 節の第 1 項は $2L+o(L)$、第 2 項は $s>0$ のとき $O(s\log(2+C)+s\log(1+L/s))=o(L)$。従って (4) が保たれ、特に $\liminf L\epsilon^2\ge c_0$ である。第 3〜5 節には $C$ を使う場所がない。
3. **新しい目標。**　第 6 節で追加する $o(L)$ 個を (13) の $s$ に含める必要はない。[前稿の有限評価 (8)](coarse_lower_ja.md) で、元の $s$ 個の類だけを選び、それ以外の係数の絶対値和は $C_{\rm tail}=o(1)$ とする。追加分が元の類に重なる場合は先にまとめる。新しい誤差に対しても上の階数と先頭の対数和の評価が使える。従って $d=aL$ で同式の右辺は $e^{-2/a}=\sqrt b>1/2$ に収束する一方、左辺は $L(\epsilon')^2\to0$ より $1/2$ に収束して矛盾する。

最後に、(13) を満たす列全体に対する一様な正の差 $\eta$ が存在しなければ、各整数 $j\ge1$ に対して下極限が $c_0+1/j$ 未満の列を取れる。それぞれから $N,L>j$、$L/M<1/j$、$C\le\log(M/L)$、$(1+s)\log(2+C)/L<1/j$、$L\epsilon^2<c_0+1/j$ の点を一つずつ取る。これらを並べると (13) を満たし、第 2 項の結論から $L\epsilon^2\to c_0$ となる。直前の矛盾がこの列に適用され、定理が従う。$\square$

この導出は解析的なもので、$\eta$ の数値や評価が有効になる最小の $N$ は求めていない。外部査読前の結果である。

# 位相の平均二乗誤差に対する下界　符号付きの平行移動

[開放鎖](README_ja.md)で $M=2N+1$、$\omega_l=2\cos(\pi l/M)$ とする。[再集束の問題](refocusing_ja.md)と同じく、奇数 $r$ を用いて
$$
 \theta_l=\sum_r b_r\,2\cos(\pi rl/M),\qquad
 \epsilon^2=\frac{1}{N}\sum_{l=1}^N
 \operatorname{dist}\!\left(\frac{t\omega_l-\theta_l}{2\pi},\mathbb Z\right)^2
$$
と置く。$\epsilon$ は 1 周を単位にした二乗平均平方根で、同稿の $\delta/\sqrt N$ である。添字と実係数は $N$ に依存してよい。$C=\sum_r|b_r|$ と置き、項数に制限は課さない。目標が 0 の場合も含む。

**定理**　$\lambda=(\log t)/\log M$ とする。
$$
 \boxed{\quad \lambda\to\infty,\qquad (1+C)\lambda=o(\log M)
 \quad\Longrightarrow\quad
 \liminf_{N\to\infty}\lambda\epsilon\ \ge\ \frac1{64\pi\sqrt{40}} .\quad}    \tag{1}
$$
例えば $C$ が有界で $\log t$ が $(\log M)^{3/2}$ に比例する範囲では $\epsilon\gg 1/\sqrt{\log M}$ である。定理は $\epsilon$ が一定の正数まで許される場合を排除しない。正の適応利得からこの精度の近似が従うとも仮定していない。

**証明の方針**　$O(\lambda^2)$ 個の符号付き平行移動を足し合わせる。誤差には平均で $O(\lambda)$ 倍しか損をしないように符号を選ぶ。一方、主位相には、整数倍率 $h$ を動かすと振幅がほぼ 0 から $M^{1/10}$ 以上に変わる多項式を作用させる。誤差の小さい倍率が各初期区間で十分多くなるように選んであるため、補間で振幅が $M^{1/10}$ から $M^{1/5}$ の間に入る倍率を取れる。その範囲では指数和が小さく、位相が整数に近いことと両立しない。

## 1　巡回群での表現

$j\in\mathbb Z/M\mathbb Z$、$\zeta=\exp(2\pi i/M)$ とし、
$$
 f_j=\frac1\pi\operatorname{Re}\!\left(t\zeta^j-\sum_r b_r\zeta^{rj}\right),
 \qquad e_j=f_j-\lfloor f_j+1/2\rfloor,\qquad
 \|e\|^2=\frac1M\sum_j|e_j|^2 .
$$
$j=(M+1)l/2\bmod M$、$1\le l\le N$ は非零の対 $\{j,-j\}$ を 1 回ずつ代表し、奇数 $r$ に対し $\operatorname{Re}\zeta^{rj}=(-1)^l\cos(\pi rl/M)$。従って
$$
 \|e\|^2\le \epsilon^2+\frac1{4M}.                                      \tag{2}
$$
最後の項は補助座標 $j=0$ の寄与である。平行移動を $(Sx)_j=x_{j+1}$ と書く。

## 2　全ての初期区間で誤差を抑える符号

任意の非負重み $w_\xi$（$\xi\bmod M$）と多項式 $P$ に対し
$$
 B_h(P)=\sum_\xi w_\xi |P(\zeta^{\xi h})|^2
$$
と置く。整数 $p_1,\ldots,p_s\ge0$ と独立一様符号 $\sigma_i=\pm1$ に対して $P_\sigma(U)=\sum_i \sigma_i U^{p_i}$ とすると
$$
 \mathbb E_\sigma\max_{1\le H\le M}\frac1H\sum_{h=1}^H
     B_h(P_\sigma)
 \le 24s\sum_\xi w_\xi .                                                 \tag{3}
$$

まず巡回群上の非負関数 $v$ に対し
$$
 \mathcal Mv(x)=\max_{1\le H\le M}\frac1H\sum_{h=0}^{H-1} v(x+h)
$$
を考える。$\mathcal Mv(x)>u$ となる各点の証拠となる区間を一つずつ取り、長い順に、既に採用した区間と交わらないものを採用する。捨てた区間は交わった採用区間を左右にその長さずつ広げた中に入る。従って $\#\{\mathcal Mv>u\}\le(3/u)\sum_x v(x)$。$u/2$ 以下の値の寄与を取り除いて
$$
 \#\{\mathcal Mv>u\}\le \frac6u\sum_{v(x)>u/2}v(x),\qquad
 \sum_x(\mathcal Mv(x))^2\le24\sum_x v(x)^2 .
$$
後者は前者に $2u$ を掛け、$0<u<\infty$ で積分して得る。

一つの Fourier 周波数 $\xi$ を固定し、複素係数 $a=(a_i)$ の凸関数
$$
 F(a)=\max_{1\le H\le M}\frac1H\sum_{h=1}^H
             \left|\sum_i a_i\zeta^{\xi hp_i}\right|^2
$$
を取る。$G_i=X_i+iY_i$ とし、$X_i,Y_i$ は全て独立な実標準正規変数とする。$X_i$ の符号で条件付けた $G_i$ の平均は $\sqrt{2/\pi}\operatorname{sgn}X_i$ なので、Jensen の不等式から
$\mathbb E F(\sigma)\le(\pi/2)\mathbb E F(G)$。
ここで $v(h)=|\sum_i G_i\zeta^{\xi hp_i}|^2$ は $h$ の平行移動で分布が変わらない。実際、各 $G_i$ に別々の絶対値 1 の定数を掛けても同時分布は保たれる。$F(G)=\mathcal Mv(1)$ だから
$$
 \mathbb E F(G)^2
 =\frac1M\mathbb E\sum_x(\mathcal Mv(x))^2
 \le24\mathbb E v(0)^2=192s^2 .
$$
最後に $\sum_i G_i$ の実部と虚部が独立で分散 $s$ であることを使った。従って $\mathbb E F(\sigma)\le(\pi/2)\sqrt{192}\,s<24s$。周波数和と最大の順を入れ替えて上から抑えると (3) が従う。

以下では $\widehat e_\xi=M^{-1}\sum_j e_j\zeta^{-\xi j}$ とし、
$$
 w_\xi=\frac{|\widehat e_\xi|^2}{\|e\|^2}
          +\frac{\sum_{r\equiv \xi\bmod M}|b_r|}{C}
$$
とする。分母が 0 の項は除く。Parseval の等式により $\sum_\xi w_\xi\le2$ であり、同じ等式と Cauchy–Schwarz から
$$
 \|P(S^h)e\|\le \sqrt{B_h(P)}\,\|e\|,\qquad
 \sum_r|b_r P(\zeta^{rh})|\le C\sqrt{B_h(P)} .
$$
これで誤差と目標の振幅を同時に扱える。

## 3　低次のべき和を消し、高次では違いを残す

以下、(1) の仮定を満たす列を考える。
$$
 m=\lceil\lambda\rceil,\quad g=20m,\quad b=g/10,\quad s=gb=40m^2 .
$$
整数 $0\le i<g,\ 1\le j\le b$ に対し、独立に動かせる整数 $0\le x_{ij}<2^{g/4}$ を使い、
$$
 u_j=2j-1,\qquad p_{ij}=2^i\big(u_j+2^{g/2}x_{ij}\big)
$$
と置く。全ての $p_{ij}$ は十分大きい $m$ で $2^{2g}=M^{o(1)}$ 以下である。符号 $\sigma_{ij}$ を固定し、$V_l(x)=\sum_{ij}\sigma_{ij}p_{ij}^l$ と書く。

**単射性**　どの符号を固定しても、$(V_l)_{g\le l<g+b}$ は $x$ を一意に決める。

実際、同じ値を与える異なる $x,x'$ があるとし、最初に異なる行を $i$ とする。各次数 $l$ の等式を $2^{il}$ で割り、法 $2^g$ で考えると後の行は消える。二項展開で $x_{ij}$ の二次以上の項も消えるので、$d_j=x_{ij}-x'_{ij}$ として
$$
 l\sum_{j=1}^b \sigma_{ij}u_j^{l-1}d_j\equiv0\pmod {2^{g/2}} .
$$
$a=\lceil\log_2(2g)\rceil$ とすると $l$ を除いても法 $2^{g/2-a}$ では合同式が成り立つ。$l=g,\ldots,g+b-1$ の式を、変数 $U$ の多項式 $\prod_{k\ne j}(U-u_k)$ の係数で線形結合すれば
$$
 \sigma_{ij}u_j^{g-1}d_j\prod_{k\ne j}(u_j-u_k)
       \equiv0\pmod {2^{g/2-a}} .
$$
積の絶対値は $2^{b-1}(j-1)!(b-j)!$ で、2 の指数は $2b$ 以下である。$u_j$ は奇数かつ $g/2-a-2b>g/4$ が最終的に成立する。$|d_j|<2^{g/4}$ なので全ての $d_j$ が 0 になり矛盾する。

各 $x$ に (3) を使う。少なくとも半分の符号で、最大を取った後の量が $96s$ 以下である。従ってある共通の符号の下で、少なくとも半分の $x$ がこの不等式を満たす。その個数は $2^{sg/4-1}=2^{200m^3-1}$ 以上。一方、固定符号の下で $V_0$ は一定であり、$V_1,\ldots,V_{2m}$ の取り得る値の組数の 2 進対数は
$$
 \sum_{l=1}^{2m}\log_2(1+2s\,2^{2gl})
 \le 2g\,m(2m+1)+O(m\log m)=(80+o(1))m^3 .
$$
よって上の不等式を満たす相異なる $x,x'$ で、$0\le l\le2m$ のべき和が一致するものがある。これらに対応する整数係数多項式を
$$
 P(U)=\sum_{ij}\sigma_{ij}(U^{p_{ij}}-U^{p'_{ij}})=\sum_p c_p U^p
$$
とする。$\sum_p|c_p|\le2s$ で、単射性により
$$
 \sum_p c_p p^l=0\quad(0\le l\le2m),\qquad
 \left|\sum_p c_p p^\nu\right|\ge1
             \quad\text{となる } g\le \nu<g+b \text{ がある}.                  \tag{4}
$$
さらに任意の $1\le H\le M$ に対し
$$
 \frac1H\sum_{h=1}^H B_h(P)\le384s .
$$
従って $\sqrt{B_h(P)}\le32\sqrt{s}$ を満たす $h$ を良いと呼べば、どの $[1,H]$ にも良い整数が $5H/8$ 個以上ある。

## 4　良い倍率で中間の振幅を取る

実変数 $x$ に対し $A(x)=tP(\exp(2\pi i x/M))$ と置く。
$$
 D=200m,\qquad H_*=\lfloor M^{1-1/60}\rfloor .
$$
$A$ の原点での $D$ 次 Taylor 多項式を $Q$ とする。実軸上の複素指数関数の Taylor 剰余を使うと
$$
 \sup_{0\le x\le H_*}|A(x)-Q(x)|
 \le 2st\,\frac{(2\pi\,2^{2g}H_*/M)^{D+1}}{(D+1)!}
 \le M^{-m}
$$
が十分大きい $M$ で成立する。実際、$2^{2g}=M^{o(1)}$、$t\le M^m$、$D/60>3m$ である。(4) の消失を使い、$2m$ 次で同様に評価すると $0\le x\le100D$ では $|A(x)|=o(1)$ である。

一方、$Q(H_*y)$ における $y^\nu$ の係数の絶対値は (4) により
$$
 \ge \frac{t}{\nu!}\left(\frac{2\pi H_*}M\right)^\nu
 \ge M^{\lambda-\nu/60-o(m)}\ge M^{m/2}.
$$
ここで $\nu<22m$、$\log(\nu!)=o(m\log M)$ を使った。

任意の整数 $100D\le H\le H_*$ で、$[1,H]$ の良い整数を小さい順に並べ、$1+i\lfloor H/(2D)\rfloor$ 番目（$0\le i\le D$）の $D+1$ 点を取る。最後の番号は $1+H/2\le5H/8$ 以下である。これらを $H$ で割った点 $y_0<\cdots<y_D$ の間隔は $1/(4D)$ 以上である。次数 $D$ 以下の多項式 $R$ に対し、各係数の絶対値も、$0\le y\le2$ での $|R(y)|$ も
$$
 (16\mathrm e)^D\max_i |R(y_i)|
$$
以下になる。ここで $\mathrm e$ は自然対数の底。実際、Lagrange 補間の第 $i$ 基底多項式の分母の絶対値は $(4D)^{-D}i!(D-i)!$ 以上、分子の各係数と区間上の絶対値は $2^D$ 以下。和を取り $D!\ge(D/\mathrm e)^D$ を使えばよい。

$H=H_*$ で $R(y)=Q(H_*y)$ に適用する。$(16\mathrm e)^D=M^{o(1)}$ なので、良い $h$ で $|A(h)|\ge M^{1/10}$ となるものがある。その最初のものを $h_0$ とする。今度は $H=h_0-1\ge100D$ として、$R(y)=Q(Hy)$ を $y=h_0/H\le2$ で評価する。補間点では $|R(y_i)|\le M^{1/10}+M^{-m}$ だから、十分大きい $M$ で
$$
 M^{1/10}\le |A(h_0)|\le M^{1/5},\qquad
 \sqrt{B_{h_0}(P)}\le32\sqrt{s}.                                         \tag{5}
$$

## 5　中間の振幅では整数に近づけない

$h=h_0$ と置く。変換後の位相は
$$
 2\pi(P(S^h)f)_j
 =2\operatorname{Re}\!\left(A(h)\zeta^j-\sum_r b_r P(\zeta^{rh})\zeta^{rj}\right).
$$
右辺の第 1 項を $u\cos(2\pi j/M+\gamma)$ と書く。$u=2|A(h)|$ である。この項の複素指数関数の正規化離散 Fourier 係数は、全周波数で $O(u^{-1/3})$ となる。以下に詳細を示す。

連続関数 $\exp(iu\cos(x+\gamma))$ の第 $k$ Fourier 係数は、位相 $\phi=u\cos(x+\gamma)-kx$ で 1 周積分したものである。$|\phi'|\le u^{1/3}$ の部分は長さ $O(u^{-1/3})$。実際、正弦が長さ $2u^{-2/3}$ の区間に入る部分の長さは、逆関数の導関数 $(1-y^2)^{-1/2}$ の積分でこのように抑えられる。残りは $\phi'$ が単調で符号が一定の有限個の区間に分けられ、各区間の積分は $1/\phi'$ を使った部分積分で $O(u^{-1/3})$ である。これで $k$ に一様な連続係数の評価を得る。

指数関数を引数 $iu\cos(x+\gamma)$ について $\lceil 10u\rceil$ 次で打ち切ると、誤差は階乗の下界から $O(\exp(-u))$。得られる三角多項式の次数は $M/2$ 未満なので、格子点上での各離散係数は対応する連続係数に等しい。これで離散係数の評価も従う。

副位相 $v_j=-2\operatorname{Re}\sum_r b_rP(\zeta^{rh})\zeta^{rj}$ については、第 2 節と (5) により
$$
 \sum_\xi|\widehat v_\xi|\le2\sum_r|b_r P(\zeta^{rh})|
 \le64 C\sqrt{s}=o(\log M).
$$
積の正規化 Fourier 係数は係数の巡回畳み込みであり、係数絶対値和は積について劣乗法的である。従って指数関数のべき級数から $\sum_\xi|\widehat{\exp(iv)}_\xi|\le\exp(\sum_\xi|\widehat v_\xi|)=M^{o(1)}$。主項の離散係数の評価と $u\ge2M^{1/10}$ から
$$
 \left|\frac1M\sum_j \exp\big(2\pi i(P(S^h)f)_j\big)\right|
 \le M^{o(1)}O(M^{-1/30})=o(1).
$$

$P$ の係数は整数なので、指数関数の中で $f$ は $e$ に置き換えられる。$|1-\exp(ix)|\le |x|$ と Cauchy–Schwarz、(5) より
$$
 1-o(1)\le 2\pi\|P(S^h)e\|\le64\pi\sqrt{40}\,m\|e\|.
$$
(2) と $m/\lambda\to1$ を使うと (1) が従う。$\square$

この証明では、$\lambda=o(\log M)$ によりシフトの幅 $2^{2g}$ と補間の係数 $(16\mathrm e)^D$ をともに $M^{o(1)}$ と評価した。さらに $C\lambda=o(\log M)$ により副位相の指数関数の Fourier 係数絶対値和も $M^{o(1)}$ に抑えた。時刻が $e^{cN}$ に達する範囲には、この評価を延長していない。

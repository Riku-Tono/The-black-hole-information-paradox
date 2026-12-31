## 指数 $3/2$ を持つ成分の分離

各地点の利用可能なパウリ相関の二乗和を
$$
 Q_j=\sum_{i,p}c_{ji,p}^2,\qquad D=Q_1-Q_2,\qquad H=4(A_1-A_2)
$$
とする。これは忠実度の最大値を計算せずに得られる。$H$ の $D$ 方向への $L^2$ 射影を $\widehat H=(\mathbb E HD/\mathbb E D^2)D$ と置く。

**定理 2.** $G$ を有効な $9d^2/4$ 座標上の独立標準正規ベクトル、$w_N=\mathbb E\max_T\langle v_T,G\rangle$ とする。$m_*=\lim_N w_N/\sqrt d$ は正で有限であり、
$$
 \sqrt d\,\mathbb E h_1\to m_*,
 \qquad d^3S_A^2=\frac{m_*^2}{288}+o(1)+
 \frac{N-1}{32N}d^3\,\mathbb E(H-\widehat H)^2 .
$$

つまり、**相関の総量に線形に連動する部分だけなら指数はちょうど $3/2$** である。全体の $\Theta$ 評価に必要十分なのは残差二乗平均が $O(d^{-3})$ になること。さらに漸近比例には $d^3\mathbb E(H-\widehat H)^2$ の有限極限も必要になる。以下で各段階を示す。

### 有限サイズの Haar 理論値

$X_b$ を入力 $A$ の 3 パウリとする。$A$ 上の恒等成分を除く直交射影を $\Pi$ と置くと $\Pi Y=(3Y-\sum_b X_bYX_b)/4$。従って
$$
 Q_j=\sum_i\tau[(\Pi Y_{ji})^2]=
 \frac94-\frac14\sum_{i,b}\tau(X_b Y_{ji}X_b Y_{ji}).
$$

二次・四次 Haar 積分で、$d\ge4$ に対し次の有理式が得られる。
$$
 \mathbb E Q_j=\frac{9d^2}{4(d^2-1)},\qquad
 \mathbb E D^2=\frac{9(d^2-4)(d^2+12)}{4d^2(d^2-1)(d^2-9)}
       \sim\frac9{4d^2}.
$$

検算手順を記す。$\pi=(12)(34)$ とし、$t_s(\alpha)$ を 4 個のパウリ $(P_i,P_i,P'_a,P'_a)$ の置換 $\alpha$ の各巡回に沿って積を取り、巡回ごとの非規格化トレースを掛けて $i,a$ を足した量とする。$s=1$ は同一地点、$s=0$ は別地点である。固定点があれば 0、$\pi$ なら $9d^2$、他の二重互換なら $3sd^2$。長さ 4 の巡回では二種類が交互なら $(9-12s)d$、それ以外なら $9d$。これはパウリの反交換符号だけで決まる。$W_{\alpha\beta}$ を $[d^{\#\mathrm{cycles}(\alpha^{-1}\beta)}]_{\alpha\beta}$ の逆行列とすると、Weingarten 公式より
$$
 \mathbb E D^2=\frac1{8d^2}\sum_{\alpha,\beta\in S_4}
 W_{\alpha\beta}[t_1(\alpha)-t_0(\alpha)]t_1(\beta\pi).
$$
同封の moments.py は 5 共役類で逆行列を計算し、上の式を記号的に簡約する。

$\Gamma(f,g)=\langle\nabla f,\nabla g\rangle$ とする。$R_j=\sum_{i,b}\tau(X_bY_{ji})^2$ とすると
$$
 \Delta Q_j=9d+dR_j-4dQ_j.
$$
実際 $\Delta c=-2dc$、$\Gamma(c,c)=2(1-\tau(pYpY))/d$。全パウリに対する共役平均から $A$ が恒等の項を引くと $\sum_p pYp=-(d^2/4)\sum_b\tau(X_bY)X_b$ であり、積のラプラシアンを取ればよい。各 $\tau(X_bY_{ji})$ は平均ゼロで $2/\sqrt d$-Lipschitz なので $\|R_j\|_2=O(d^{-2})$。よって交換対称性と部分積分により
$$
 d\,\mathbb E\Gamma(Q_1,D)
 =-\tfrac d2\mathbb E[D\Delta D]
 =2d^2\mathbb E D^2+O(d^{-1})\to9/2 .
$$

### 最適化を含む平均値の比較

$Z=d\,\Gamma(c_1,D)$ を成分ごとに定め、$W(t)=\mathbb E\max_T\langle v_T,c_1+tZ\rangle$ とする。すると
$$
 \mathbb E\langle c_1,Z\rangle=\tfrac d2\mathbb E\Gamma(Q_1,D)\to9/4,\qquad
 \mathbb E\|c_1\|^2\to9/4 .
$$

ここで多数の手順の最大を取るため、固定次元の中心極限定理だけでは足りない。$|t|\le1$ で $g_T=\langle v_T,c_1+tZ\rangle$ の平均最大値と、同じ共分散の中心ガウス族 $G_T(t)$ の平均最大値との差が $o(d^{-1/2})$ であることを示す。

1. $g_T=f_{1T}+td\,\Gamma(f_{1T},D)$ は、作用素ノルムが一様有界な行列の積の規格化トレースを定数個足したもの。実際、$\tau(BU^\dagger PU)$ の右変分は交換子を $d$ で割ったものを勾配に持ち、$D$ も上の長さ一定のトレース表示を持つ。勾配同士を縮約して $d$ 倍すると再び規格化トレースになる。どの長さも $d$ に依存しない。入力 $A$ と出力 1 の回転対称性から $\mathbb E g_T=0$。一階・二階の挿入に HS の不等式を使い $\|\nabla g_T\|_\infty\le C/\sqrt d$、$\|\nabla^2g_T\|_{\mathrm{op},\infty}\le C/d$ を得る。成分ごとの $Z$ にも同じ評価が使え、各分散は $O(d^{-2})$。
2. $P_s=e^{s\Delta}$ として $K_{TL}=\int_0^\infty\Gamma(P_sg_T,g_L)\,ds$ と置く。部分積分により任意の滑らかな $\phi$ に対して $\mathbb E[g_T\phi(g)]=\sum_L\mathbb E[K_{TL}\partial_L\phi(g)]$。特に $\mathbb E K_{TL}=\operatorname{Cov}(g_T,g_L)$。熱半群は等長移動の平均なので Hessian の上界は保たれる。Bochner 公式と Ricci 曲率 $d/2$ から勾配上界にはさらに $e^{-ds/2}$ が掛かる。従って $s=6\log d/d$ 以降の積分は $O(d^{-5})$、そこまでの積分は勾配と Hessian の積の評価で $O((\log d)d^{-5/2})$-Lipschitz。Haar 集中を手順対に適用し $\log M_N=O(d)$ を使うと $\mathbb E\max_{T,L}|K_{TL}-\mathbb E K_{TL}|=O((\log d)d^{-5/2})$。
3. $\beta^{-1}\log\sum_T e^{\beta x_T}$ を独立なガウス族との補間 $\sqrt u\,g+\sqrt{1-u}\,G(t)$ に作用させる。$u$ で微分し、上の部分積分とガウス部分積分を使うと、導関数は Hessian と $K-\mathbb EK$ の縮約の期待値の半分。Hessian の全成分の絶対値和は $2\beta$ 以下。最大値への近似誤差も入れ、差の絶対値は $2\log M_N/\beta+C\beta(\log d)d^{-5/2}$ 以下である。$\beta=d^{7/4}/\sqrt{\log d}$ で所要の $o(d^{-1/2})$ が従う。

入力 $A$ の回転、$B$ の任意のユニタリ共役、出力 1 の回転の積群で $D$ は不変で、勾配縮約はこれらの等長移動と可換である。従って $c_1+tZ$ の共分散は、$B$ 上が恒等の 9 座標とトレースゼロの残りの、二つのブロックごとにスカラーである。各ブロックは独立の群因子に対する既約表現の外部テンソル積で、二つは非同型だからである。前者を落とす費用は有界な $\|v_T\|$ と各分散から平均最大値で $O(1/d)$。後者のガウス族は $t=0$ の族のスカラー倍であり、上の内積評価と $\mathbb E\|Z\|^2=O(1)$ により
$$
 W(t)=\frac{w_N}{\sqrt{d^2-1}}\sqrt{1+2a_d t+b_d t^2}+o(d^{-1/2}),
 \qquad a_d\to1,\quad 0\le b_d=O(1).
$$

$w_N=O(\sqrt d)$ はガウス最大値の上界から従う。一方、早期放射 1 本を先に $Z$ 測定する手順に限ると、子に渡すガウス係数は $(G_I\pm G_Z)/2$ である。両枝の最適値を足せるので $w_N\ge\sqrt2\,w_{N-1}$。従って $w_N/\sqrt d$ は単調非減少で、正の有限極限 $m_*$ を持つ。$t=0$ で $\sqrt d\,m\to m_*$。また $W$ の凸性から、固定した小さい正負の $t$ で差商を取り、先に $d$ を無限大へ、次に $|t|$ をゼロへ送ると $W'(0)/m\to1$。同点を除けば最大値の微分は勝った手順の微分であり、重複はまとめられる。

### 残差までの計算

以上から $d\,\mathbb E\Gamma(h_1,D)=W'(0)\sim m$。場所を入れ替えて部分積分すれば
$$
 \frac{2m}{d}(1+o(1))=-\mathbb E[H\Delta D]
 =4d\,\mathbb E[HD]+O(d^{-2}).
$$
誤差は $\|H\|_2=O(d^{-1})$ と $\|R_j\|_2=O(d^{-2})$ による。従って $\mathbb E[HD]\sim m/(2d^2)$、$\mathbb E\widehat H^2\sim m_*^2/(9d^3)$。直交分解より定理 2 を得る。

ガウス比較で制御したのは平均最大値であり、その誤差を分散の予測に流用できない。残差項が、まさに全手順の競合や最適手順の切り替わりから生じ得る寄与である。

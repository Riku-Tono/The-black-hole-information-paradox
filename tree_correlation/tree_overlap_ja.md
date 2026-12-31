## 結論と読み方

**全適応測定木で $\mathcal X_d=O(1)$ か、発散するかは、この解析でも決まらない。** 今回は次の三点を示す。導出は外部査読前のものである。

1. 勾配を使わず、一地点の最適木の**得点係数の重なり**だけで、規格化残差の主要項を求められる。発散する部分列では相対誤差がゼロに行く。
2. 直接相関 9 成分を除いた重なりの積分は $O(d/\log d)$ 以下。残差全体については、直接相関の係数の重み付き二乗平均と、残りの重なりの積分が、ともに所要の大きさに抑えられることが必要十分となる。式 (15) ではどちらも一地点での最適化だけで判定でき、熱結合を計算する必要がない。
3. 前稿の比較模型では $\mathcal X_d^{\mathrm{sub}}=\Theta(d/\log d)$ と上下が一致する。木の選択肢を制限した場合の結果であり、全最適化への反例にはならない。

$\log$ は自然対数、$C,c$ は次元によらない正の定数である。$\asymp$ は両側を正の定数倍で評価できるという意味で使う。

## 模型と主定理

$d=2^N$、$m=d/2$。入力は 1 量子ビット $A$ と残り $B$ で、参照および早期放射 $E$ とそれぞれ最大もつれにある。$U$ は Haar 回路とし、全体位相を無視して $SU(d)$ を使う。復号器は出力 $j$ の 1 量子ビットと $E$ 全体を受け取る。$U,j$ を知った上で、論理パウリの適応測定、Clifford、スタビライザー補助系、廃棄、状態準備を使い、確率重み付き全枝のベル忠実度 $A_j$ を最大化する。ポストセレクションは禁止する。

$\tau=\operatorname{Tr}/d$、$p=\sigma_a\otimes q$、$a,i\in\{X,Y,Z\}$、$q$ は $B$ のパウリ列、$P_{ji}$ は出力パウリとする。前稿の線形表示は
$$
 c_{ji,p}=\tau(pU^\dagger P_{ji}U),\quad
 f_{jT}=\langle v_T,c_j\rangle,\quad h_j=4A_j-1=\max_T f_{jT}.
$$
手順 $T$ の随伴出力パウリを $O_a^T$ と書くと、$v_T$ の成分は $\tau[O_a^T(\sigma_i\otimes q^{\mathsf T})]$。$\|O_a^T\|_{\mathrm{op}}\le1$ より $\|v_T\|^2\le3$。$q=I$ の 9 成分に上添字 $0$、それ以外に $\perp$ を付ける。異なる係数の同点集合は差が非自明な実解析関数なので Haar 零集合である。非自明性は後述の二次積分から従う。

$$
 H=h_1-h_2,\quad D=\|c_1\|^2-\|c_2\|^2,\quad
 \alpha_d=\frac{\mathbb E HD}{\mathbb E D^2},\quad
 V_d=\mathbb E(H-\alpha_d D)^2 .
$$
非規格化 Hilbert–Schmidt 計量で $\Delta\le0$、$P_t=e^{t\Delta}$。勾配は共通の不変正規直交フレームで表す。$U_s$ は $U$ を出発点に**熱時間 $s/d^2$** だけ進めた回路とする。$Z=\sqrt d\,\nabla H$、$T_j$ は地点 $j$ の最適木である。
$$
 \mathcal X_d=\int_0^{6d\log d}
 \mathbb E\big[\mathbf1_{\{T_1(U)\ne T_1(U_s)\}}
 \langle Z(U),Z(U_s)\rangle\big]\,ds .
$$

### 二つの非負な積分

地点 1 だけを使い、$v(U)=v_{T_1(U)}$ とおく。$\bullet=0,\perp$ のそれぞれについて
$$
 \begin{aligned}
 K_\bullet(s)&=\mathbb E\langle v^\bullet(U),v^\bullet(U_s)\rangle
 =\|P_{s/(2d^2)}v^\bullet\|_{L^2}^2,\\
 \kappa_d&=\frac{2d^2}{d^2-1},\qquad
 R_\bullet=2\kappa_d\int_0^\infty e^{-2s/d} K_\bullet(s)\,ds,\quad
 R=R_0+R_\perp .
 \end{aligned}
$$
各標本の内積は負にもなるが、熱結合で平均した $K_\bullet$ は非負かつ非増加である。$z=d c_1^0$ とし、
$$
 B_* =d\,\mathbb E\frac{\|v^0(U)\|^2}{1+\|z(U)\|^2}
$$
と定める。これは前稿の回帰係数 $b_d$ とは別の量である。

**主定理**　十分大きい $d$ で次が成り立つ。
$$
 \boxed{|\mathcal X_d-R|+|d^3V_d-R|\le C(1+\sqrt R)} \qquad (1)
$$
$$
 \boxed{c\le R_\perp\le C\,\frac d{\log d},\qquad
 d^3V_d\asymp R_\perp+B_* .} \qquad (2)
$$
従って全最適化における残る二条件は
$$
 \boxed{V_d=\Theta(d^{-3})
 \iff R_\perp=O(1)\ \text{かつ}\quad
 \mathbb E\frac{\|v^0\|^2}{1+\|z\|^2}=O(d^{-1}).} \qquad (3)
$$
とくに、仮に $\mathcal X_d/(d/\log d)\to+\infty$ なら $R_0\sim\mathcal X_d$、$B_*\asymp\mathcal X_d$。逆に $B_*=O(1)$ のもとで $\mathcal X_d\to+\infty$ なら $R_\perp\sim\mathcal X_d$。これらは**条件付き**の発散原因と速度である。$R$ が有界な場合、(1) の誤差から極限値は求められない。

## 準備と前稿からの接続

手順数は $M_1\le132$、$M_k\le(4^k-1)M_{k-1}^2$ なので $\log M_N=O(d)$。各得点は
$$
 f_{jT}=\sum_i\tau(B_{Ti}U^\dagger P_{ji}U),\quad
 B_{Ti}=\sum_{a,q}v_{T,aiq}\,\sigma_a\otimes q,\quad
 \|B_{Ti}\|_{\mathrm{op}}\le3 .
$$
最後は $O_a^T$ の出力パウリ係数を部分トレースで取り、転置してから足すことで従う。二次積分と共役表現の固有値から
$$
 \mathbb E c_{ji,p}c_{k i',p'}=\frac{\delta_{jk}\delta_{ii'}\delta_{pp'}}{d^2-1},
 \qquad \Delta c_{ji,p}=-2dc_{ji,p}.
$$
固定手順で $\|\nabla f\|\le C/\sqrt d$、不変フレームの微分行列 $\|(\partial_b\partial_a f)_{ab}\|_{\mathrm{op}}\le C/d$。単位 HS 方向の挿入一つまたは二つについてトレースの Cauchy–Schwarz を使えばよい。$d\langle\nabla f,\nabla g\rangle$ は $C/\sqrt d$-Lipschitz である。

[Meckes の講義録](https://case.edu/artsci/math/esmeckes/Haar_notes.pdf)の $SU(d)$ の対数 Sobolev 定数 $2/d$ を用いる。$K$-Lipschitz 関数の平均からの偏差には $2\exp[-dt^2/(4K^2)]$ の裾評価がある。従って上の勾配の内積に $d$ を掛けた量は、平均との差を $\exp(O(d))$ 個の手順対で最大化しても $L^2$ ノルムが $O(d^{-1/2})$。また
$$
 \|P_t F\|_q\le\|F\|_p,\qquad q-1=(p-1)e^{dt},\quad p>1 .
$$
前稿から使う射影の評価は $d^3\alpha_d^2\mathbb E D^2=O(1)$ である。実際、$J=\|c_1^0\|^2-\|c_2^0\|^2$ として $\Delta D=-4dD+dJ$、$\mathbb E D^2=9(d^2-4)(d^2+12)/[4d^2(d^2-1)(d^2-9)]$、$\|J\|_2=O(d^{-2})$。$D$ は $X_a=\sigma_a\otimes I,\ Y_{ji}=U^\dagger P_{ji}U$ に対する $\|c_j\|^2=9/4-\sum_{a,i}\tau(X_aY_{ji}X_aY_{ji})/4$ から計算できる。$d\langle\nabla f_{jT},\nabla D\rangle$ は入力パウリの符号で平均ゼロ、同じ集中評価が使える。従って
$$
 4d\mathbb E HD=\mathbb E\langle\nabla H,\nabla D\rangle+d\mathbb E HJ
 =O(d^{-3/2}),\qquad \alpha_d=O(d^{-1/2}).
$$
ここで $\|H\|_2=O(d^{-1})$ は地点交換と集中による。$\mathbb E D^2$ の有限和計算は前稿「最低次数に残る直接相関の項」を参照。

全相関 $C_H(s)=\mathbb E\langle Z(U),Z(U_s)\rangle$ の積分は、熱半群と不変微分が可換なので $d^3\mathbb EH^2$ に等しい。$\|Z\|_\infty\le C$ とスペクトルギャップ $d/2$ より、$6d\log d$ より先は $O(d^{-2})$。また $\mathbb E h_j\ge c/\sqrt d$ は早期放射の計算基底測定後に各枝で $Z$ 相関の符号を揃える手順で得る。実際、Haar の直交 2 列 $u_b$ に対する $x_b=u_b^\dagger P_{jZ}u_b$ で $\mathbb E h_j\ge\frac12\mathbb E|x_0-x_1|$、$\mathbb E[x_1\mid u_0]=-x_0/(d-1)$、$(1+x_0)/2$ は $\mathrm{Beta}(d/2,d/2)$ である。固定得点は平均ゼロなので集中から $\max_T\Pr(T_1=T)\le Ce^{-cd}$。ラベル領域の指示関数に超縮小性を適用して
$$
 \Pr(T_1(U)=T_1(U_s))\le
 (\max_T\Pr(T_1=T))^{\tanh(s/(4d))}\le C e^{-c\min(s,d)} .
$$
有限積分区間ではこの右辺の積分が $O(1)$。よって
$$
 \mathcal X_d=d^3\mathbb EH^2+O(1)=d^3 V_d+O(1). \qquad (4)
$$
この計算だけでは異なる最適木の寄与に上界は出ない。

## 勾配を係数に置き換える証明

以下では実際の熱時間を $t$ と書く。本節の証明は一地点の $h_1$ を扱う場合にも通用し、その場合は二地点分の係数 2 を取り除く。固定したベクトル $x=(x_1,x_2)$ に対し
$$
 F_x=\langle x_1,c_1\rangle-\langle x_2,c_2\rangle,\qquad
 A(U)x=\sqrt d\,\nabla F_x(U)
$$
と定義する。$\xi(U)=(v_{T_1(U)},v_{T_2(U)})$ なら $Z=A\xi$。二次積分と部分積分から $\mathbb E A^*A=\kappa_d I$。これは決定論的な二つの係数に対する恒等式であり、最適木にそのまま代入することはできない。

### 最適木の条件付き確率とエントロピー

最適木対のラベルを $\ell$、その係数を $x_\ell$、ラベル領域を $E_\ell$ とする。零確率のラベルを除き
$$
 p_\ell(t)=P_t\mathbf1_{E_\ell},\quad
 u_t=P_t\xi=\sum_\ell p_\ell(t)x_\ell,\quad
 I(t)=\int\sum_\ell\frac{|\nabla p_\ell(t)|^2}{p_\ell(t)}\,d\mu
$$
とおく。$\mu$ は Haar 確率測度。$t>0$ で $p_\ell$ は正であり、$\int\sum p_\ell\log p_\ell$ の微分は $-I(t)$ である。初期値はゼロ、終値はラベル確率のエントロピーの負値なので
$$
 \int_0^\infty I(t)\,dt=-\sum_\ell\mu(E_\ell)\log\mu(E_\ell)
 \le 2\log M_N\le Cd . \qquad (5)
$$
以下の二種類の誤差をこの同じ積分で抑える。

### 係数の平滑化を勾配の平滑化に移す

$W_t=e^{-2dt}A u_t$、$L_t=P_t Z$ とする。$\Delta A=-2dA$ より
$$
 (\partial_t-\Delta)W_t=-2e^{-2dt}B_t,\qquad
 B_t=\sum_a(\partial_a A)\partial_a u_t .
$$
ラベルごとに $a$ 方向の微分を列にした行列 $\nabla(A x_\ell)$ の作用素ノルムは $C/\sqrt d$ 以下である。従って
$$
 |B_t|\le C d^{-1/2}\sum_\ell|\nabla p_\ell|,
 \qquad \|B_t\|_2^2\le C I(t)/d .
$$
ここで $\sum p_\ell=1$ を使った。$W_t-L_t$ は平均ゼロとは限らないので、定数成分とその直交補空間を分ける。直交補空間では初期差がゼロで、熱方程式の積分表示の核は $e^{-d(t-r)/2}\mathbf1_{r\le t}$ により抑えられる。定数成分では $\mathbb EL_t=0$、$\mathbb EW_\infty=0$ より、終端から逆に積分して $2\int_t^\infty e^{-2dr}\mathbb E B_r\,dr$ を使う。こちらの核は $2e^{-2d(r-t)}\mathbf1_{r\ge t}$ 以下。両方の核の $L^1$ ノルムは $O(d^{-1})$ なので、畳み込みの不等式と (5) から
$$
 d^2\int_0^\infty\|L_t-W_t\|_2^2\,dt\le C. \qquad (6)
$$
初期時刻への移行には $P_t$ の $L^2$ 強連続性を使う。

### 選ばれた係数に二次積分を使う費用

$M(U)=A^*A-\kappa_d I$、$Q=(-\Delta)^{-1}M$ とし、逆作用素は各成分の平均ゼロ空間で取る。任意の固定係数 $y$ について
$$
 \|\nabla(x_\ell^{\mathsf T}Qy)\|_\infty
 \le C d^{-3/2}\|y\| . \qquad (7)
$$
実際、$x_\ell^{\mathsf T}My$ の定数以外は、二つのトレースの微分を縮約したもので、交換子の積の規格化トレースの和である。$y$ 側の各行列の HS ノルムは $\sqrt d\|y\|$ 以下、$x_\ell$ 側は作用素ノルム有界である。任意の単位 HS 方向を一つ挿入しても、$y$ の行列と挿入行列の二つに HS の不等式を使える。よって勾配の上限は $C\|y\|/\sqrt d$。この計量の Ricci 曲率は $d/2$ 倍の計量である。実際、両側不変計量の曲率公式で $\sum_a\|[E_a,X]\|_{\mathrm{HS}}^2=2d\|X\|_{\mathrm{HS}}^2$ を使えばよい。Bochner 公式による熱半群の勾配収縮 $e^{-dt/2}$ を積分して (7) を得る。

$u_t$ を固定値として逆作用素を適用するのは誤りになる。積の両辺を微分して
$$
 \begin{aligned}
 \left|\int u_t^{\mathsf T}M u_t\,d\mu\right|
 &=\left|2\sum_{\ell,a}\int(\partial_a p_\ell)
        x_\ell^{\mathsf T}(\partial_a Q)u_t\,d\mu\right|\\
 &\le C d^{-3/2}\|u_t\|_2\sqrt{I(t)} .
 \end{aligned}
$$
(7) は全 $y$ に点ごとに使える。$s=2d^2t$ と変換すると
$$
 R=2\kappa_d d^2\int_0^\infty e^{-4dt}\|u_t\|_2^2\,dt .
$$
右辺の $u_t$ は二地点の連結ベクトルであり、両地点が同分布なので主定理での $R$ と一致する。時間でも Cauchy–Schwarz と (5) を使って
$$
 2d^2\int_0^\infty\left|\|W_t\|_2^2-\kappa_d e^{-4dt}\|u_t\|_2^2\right|dt
 \le C\sqrt R .
$$
従って $2d^2\int\|W_t\|_2^2\,dt\le R+C\sqrt R$。さらに (6) と二乗差の因数分解から
$$
 \boxed{\int_0^\infty\left|
 C_H(s)-2\kappa_d e^{-2s/d}\big(K_0(s)+K_\perp(s)\big)\right|ds
 \le C(1+\sqrt R).} \qquad (8)
$$
$C_H(2d^2t)=\|L_t\|_2^2$ を使った。(4) と合わせて (1) が従う。**絶対値を取った対象は二つの平均相関の差**である。標本ごとに内積の絶対値を積分してはいない。

## 直接相関を元の最適木だけで検査する

### 上からの評価

解作用素表示から
$$
 R_0=2\kappa_d d^2\langle v^0,(2d-\Delta)^{-1}v^0\rangle_{L^2}.
$$
$z_a$ を $z$ の一成分として $X_a^*=\nabla z_a/(2d)$ とおく。この節では $a$ は 9 成分の通し番号である。$\operatorname{div}X_a^*=-z_a$、$\|X_a^*\|\le C/\sqrt d$、$|X_a^* z_a|\le C$。滑らかなスカラー関数 $g$ に対し
$$
 \mathbb E z_a^2g^2=\mathbb E X_a^*(z_ag^2)
 \le C\mathbb E g^2+\tfrac12\mathbb E z_a^2g^2+C d^{-1}\mathbb E|\nabla g|^2 .
$$
これを全成分で使うと、ベクトル関数 $g$ に対して
$$
 |\mathbb E\langle v^0,g\rangle|^2\le
 \frac{B_*}{d}\mathbb E[(1+\|z\|^2)\|g\|^2]
 \le C\frac{B_*}{d^2}\langle g,(2d-\Delta)g\rangle_{L^2}.
$$
双対性より $R_0\le CB_*$ である。

### 逆向きの評価

$F_T=d f_{1T}$、$F=d h_1$、$p_T=X_a^*F_T$ とおく。前述の一様集中から
$$
 \left\|\max_T|p_T-v^0_{T,a}|\right\|_2\le C/\sqrt d,\qquad
 \|\nabla p_T\|_\infty\le C/\sqrt d .
$$
実際 $\mathbb E p_T=d^2 v^0_{T,a}/(d^2-1)$ である。$w=(1+z_a^2)^{-1/2}$ とし、ベクトル場 $wX_a^*$ の流れを $\Phi_t$ と書く。発散は $-wz_a+X_a^*w$ で一様有界なので、$|t|\le1$ の押し出し Haar 密度は一様に有界である。流れに沿って $|d\log w/dt|=|X_a^* w|\le C$、$|dp_T/dt|\le C/d$。出発時の最適木 $T$ を固定して、$p_T(U)$ の符号に応じて正または負に進めると
$$
 c w(U)|p_T(U)|\le
 |F(\Phi_1U)-F(U)|+|F(\Phi_{-1}U)-F(U)|+C/d .
$$
固定得点は選んだ方向に右辺の誤差内で増え、終点では再最適化できるためである。二乗平均を取り $F$ を平均で中心化する。密度の上界と $(1+\|z\|^2)^{-1}\le w^2$ を使って 9 成分を足すと
$$
 B_*\le C(1+d^3\operatorname{Var} h_1).
$$
(8) の一地点版では $|d^3\operatorname{Var} h_1-R/2|\le C(1+\sqrt R)$。ゆえに
$$
 R_0\le CB_*,\qquad B_*\le C(1+R). \qquad (9)
$$
(9) の二つ目には $R_\perp$ も入る。一般にはここから $B_*\le C(1+R_0)$ とまでは言えない。

## スタビライザー状態の高次モーメント

次の補題は、次節で測定の末端を一つずつ扱うために使う。$m=2^n$、$\operatorname{tr}_m=\operatorname{Tr}/m$ とする。

**補題**　$W$ を $\operatorname{tr}_m W^2\le1$、$\max_q|\operatorname{tr}_m(qW)|\le m^{-1/2}$ を満たす Hermite 行列とする。$s$ が一様な純粋スタビライザー状態のとき、ある偶数 $k\asymp\log m$ と絶対定数 $\delta>0$ に対し
$$
 \big(\mathbb E_s|\langle s|W|s\rangle|^k\big)^{1/k}\le m^{-\delta}. \qquad (10)
$$

### 既知の公式とその使い方

[Gross・Nezami・Walter の定理 5.3](https://doi.org/10.1007/s00220-021-04118-7) によれば
$$
 \mathbb E_s(|s\rangle\langle s|)^{\otimes k}
 =\frac{\sum_T R(T)}{m\prod_{j=0}^{k-2}(m+2^j)},\qquad
 R(T)=\left(\sum_{(x,y)\in T}|x\rangle\langle y|\right)^{\otimes n}.
$$
テンソル因子は量子ビットごとに並べ替えてある。ここでの $T$ は測定木と無関係で、$\mathbb F_2^k\oplus\mathbb F_2^k$ の $k$ 次元部分空間である。定義の二次形式の条件を偏極すると標準内積で $T=T^\perp$ が従う。以下ではこの性質だけが必要である。項数は基底の記述から $2^{2k^2}$ 以下。

行列をベクトル化し、$R(T)$ と $W^{\otimes k}$ をそれぞれ $m^{k/2}$ で割る。前者のノルムは 1、後者は 1 以下。$k$ 組の入出力対をそれぞれ一つの場所とする。後者はこれらの場所について積ベクトルである。$r=\dim\{x+y:(x,y)\in T\}$ とおく。

### $r\le k/4$ の場合

$L=\{x+y:(x,y)\in T\}$ とする。$(x,x)\in T$ となる $x$ の集合は $L^\perp$ である。これは自己直交性と次元比較による。1 量子ビット分の $T$ の一様ベクトルを、各場所で規格化したパウリ行列のベクトル化を基底にして展開する。ビット反転の列 $a$ は $x+y$ なので $a\in L$、位相の列 $b$ は $L^\perp$ 上の指標和から $b\in L$ でなければ消える。残る振幅の絶対値は $2^{-k}|L^\perp|=2^{-r}$。

$n$ 本では支持数 $m^{2r}$ 以下、振幅 $m^{-r}$ である。$W^{\otimes k}/m^{k/2}$ 側の各振幅は仮定より $m^{-k/2}$ 以下。内積は絶対値で $m^{r-k/2}\le m^{-k/4}$ となる。

### $r>k/4$ の場合

各対の一方ずつを選び、$T$ 上で独立な $k$ 座標を取れる。実際、任意の $j$ 対への射影の核は残り $2(k-j)$ 座標の自己直交部分空間なので次元は $k-j$ 以下。従ってその $j$ 対の座標汎関数は少なくとも $j$ 次元を張る。この条件から独立代表を取れることは帰納法で分かる。空でない真部分集合で等号があれば、まずその集合で選び、張った空間を割って残りで選ぶ。すべて真に大きければ、一対から非零の一つを選び、その方向を割っても残りで条件が保たれる。

必要な対の中で左右を交換して $T=\{(x,Ox)\}$ と書く。交換は局所的で、$r$ と場所間の Schmidt 係数を変えない。$O^{\mathsf T}O=I$、$r=\operatorname{rank}(O-I)$ である。互いに素な行集合 $I_1$ と列集合 $I_2$ で可逆な部分行列 $O_{I_1,I_2}$ が取れる最大の大きさを $b$ とする。$b=0$ なら $O$ は可逆対角行列ゆえ $I$ となる。$b>0$ として、残りの集合 $J$ の異なる $i,j$ について最大性と Schur 補から
$$
 O_{ij}=O_{i,I_2}(O_{I_1,I_2})^{-1} O_{I_1,j}.
$$
従って $J\times J$ では対角行列とランク $b$ 以下の行列の和である。残りの行と列を含めて、ある対角行列 $D_0$ で $\operatorname{rank}(O-D_0)\le5b$。可逆性から $D_0$ のゼロ対角成分は高々 $5b$ 個である。二元体なので $r\le10b$。

$I_1$ と補集合で場所を二分する。両側への射影次元を $a_1,a_2$ とすると $a_1\ge |I_1|+b$、$a_2\ge k-|I_1|$。前者は $x_{I_1}$ を固定しても $x_{I_2}$ から $(Ox)_{I_1}$ を $b$ 次元変えられることによる。部分空間の一様ベクトルの Schmidt 係数はすべて等しく、個数は $2^{a_1+a_2-k}$。実際、各側だけで支持される部分空間二つの直和で $T$ を割ると、各剰余類は左右の一様ベクトルの積を与え、異なる類は両側で直交する。

$n$ 本で最大 Schmidt 係数は $m^{-b/2}$ 以下。よって積ベクトルとの内積は絶対値で $m^{-k/80}$ 以下である。

### 合算

分母は $m^k$ 以上であり、$k$ が偶数なので絶対モーメントの上界は $2^{2k^2}m^{-k/80}$。十分大きな $m$ で $(\log_2 m)/320$ 以下の最大の偶数を取ると (10) が $\delta=1/160$ で従う。定数の最適化はしていない。

## 直接相関以外の積分の上界

### 一つの末端から作る重み

$v=v_{T_1(U)}$ とし、軸 $a,i$ を固定する。各 $O_a^T$ は、直交する $d$ 個の純粋スタビライザー状態への射影を係数 $0,\pm1$ で足した形にできる。実際、ランク 2 の終端符号では論理パウリをその二つの固有射影に分け、ランク 1 の準備枝では出力のパウリ期待値が $0,\pm1$ である。これらの直交分解は各 $a$ ごとに取ればよい。

各射影の状態を出力 $j$ の $\sigma_i$ 固有基底で条件付ける。確率が正なら早期放射の状態は純粋スタビライザー状態になる。これはパウリ測定で反交換する生成元を測定軸に入れ替えて、確定した 1 本を外す操作である。$d$ 個の射影を一様に選び、さらに測定の確率で結果を選ぶことで、早期放射の純粋スタビライザー状態 $s$ への重み $\mu_s(U)$ を得る。$\sum_s\mu_s(U)=1$。符号を絶対値で捨てると、任意の実数列 $b_q$ に対し
$$
 \left|\sum_{q\ne I}v_{aiq}(U)b_q\right|
 \le\sum_s\mu_s(U)|\langle s|W|s\rangle|,\qquad
 W=\sum_{q\ne I} b_q q^{\mathsf T}. \qquad (11)
$$
ここで $\mu_s$ は $b_q$ に依存しない。状態数を $M$ とすると $\log M=O(\log^2 m)$。$n$ 個の符号付きパウリ生成元で記述できるためである。

$B$ に対する右 Clifford 変換は、早期放射への転置を介して手順の置換として吸収できる。従って $q\ne I$ で $\mathbb E|v_{aiq}|^2\le3/(m^2-1)$。表示が複数ある場合は同じ最適係数を実現する随伴パウリとそのスタビライザー分解の有限集合で一様平均するか、(11) を Clifford 群で引き戻して平均する。この選び方で状態への推移性から $\mathbb E\mu_s=1/M$ を満たせる。選ばれた係数 $v$ そのものはほとんど至る所で一意である。

### 熱時間 $C_0/d$ での減衰

$t=C_0/d$ とし、$u_q=P_t v_{aiq}$、$q\ne I$。$C_0\ge\log3$ なら $\|u_q\|_4\le\|v_{aiq}\|_2\le C/m$ なので
$$
 \mathbb E\sum_{|u_q|>m^{-1/2}}u_q^2
 \le m\sum_{q\ne I}\mathbb E u_q^4\le C/m .
$$
残りを $u'_q=u_q\mathbf1_{\{|u_q|\le m^{-1/2}\}}$ とする。$\sum (u'_q)^2\le3$ だから $W(U)=\sum u'_q q^{\mathsf T}/\sqrt3$ は補題の仮定を満たす。各 $U$ を固定し、熱遷移の終点で (11) を使えば
$$
 \mathbb E\sum_q(u'_q)^2
 =\mathbb E\sum_q u'_q u_q
 \le\sqrt3\,\mathbb E_{U,s}\big[M(P_t\mu_s)(U)|\langle s|W(U)|s\rangle|\big].
$$
右辺の $s$ は独立一様である。Hölder の指数 $k$ と $k'=k/(k-1)$ を使う。後ろの因子の $L^k$ ノルムは (10) から $m^{-\delta}$ 以下。前の因子は $p=1+e^{-C_0}/(k-1)$ について
$$
 \|M P_t\mu_s\|_{L^{k'}(U)}\le M\|\mu_s\|_{L^p(U)}
 \le M^{1-1/p}.
$$
各 $s$ に一様なので積空間でも同じ上界を使える。$\log M\le C\log^2m$、$k\asymp\log m$ より、絶対定数 $C_0$ を十分大きく取れば $M^{1-1/p}\le m^{\delta/2}$。9 組の軸を足して
$$
 K_\perp(2C_0d)=\|P_{C_0/d}v^\perp\|_2^2\le C d^{-\delta/2} . \qquad (12)
$$

### 積分

熱スペクトル表示から $K_\perp$ は指数関数の正結合なので対数凸である。$K_\perp(0)\le3$ と (12) を補間し、それ以後には単調性を使う。ある $c>0$ で
$$
 K_\perp(s)\le
 \begin{cases}
 C\exp(-c s\log d/d),&0\le s\le2C_0d,\\
 C d^{-\delta/2},&s>2C_0d .
 \end{cases}
$$
重み $e^{-2s/d}$ を掛けると、前半の積分は $O(d/\log d)$、後半は $O(d^{1-\delta/2})$。これで $R_\perp=O(d/\log d)$ を得る。$s$ が固定のときには、一行目の上界は定数程度にとどまる。

同じ議論は $c_1^0$ を任意の固定値 $y/d$ で置き換えた最大値にも使える。最適選択を決める定数項は微分で消え、エントロピーの上限も同じだからである。$v^\perp$ が等しい手順は定数項が最大のものだけ残してよい。従って一地点の (8) を使い
$$
 \boxed{\sup_y\operatorname{Var}_U
 \max_T\{\langle v_T^\perp,c_1^\perp(U)\rangle
 +\langle v_T^0,y\rangle/d\}\le \frac C{d^2\log d}.} \qquad (13)
$$
これは前稿の $\log\log d/(d^2\log d)$ を改善する。$y$ に実際のランダムな $d c_1^0$ を代入してもこの分散上界が保たれるという主張はしていない。

## 下界と同値性の仕上げ

### 最適木には直接相関以外の成分が残る

高確率で $h_j\ge c_0/\sqrt d$ である。直接項は全木で一様に $\sqrt3\|c_j^0\|=O_{\mathbb P}(1/d)$。一方、$\|v_T^\perp\|\le\varepsilon$ の間接得点の Lipschitz 定数は、行列の HS ノルムを使えば $C\varepsilon/\sqrt d$ 以下である。このような手順のどれかで間接得点が $c_0/(2\sqrt d)$ を超える確率は $\exp(Cd-cd/\varepsilon^2)$ 以下。$\varepsilon$ を小さく固定して、$K_\perp(0)\ge c$ を得る。

### 短時間の一様連続性

$Z$ について
$$
 0\le C_H(0)-C_H(s)\le C\sqrt s \qquad (14)
$$
である。前稿で扱った平滑化の要点を記す。$h_j$ を $\beta^{-1}\log\sum_T e^{\beta f_{jT}}$ で置き換え、対応する勾配を $Z_\beta$ とする。不変フレームの固定得点の二階微分行列は作用素ノルム $O(1/d)$、従って HS ノルム $O(1)$。最大の平滑化で加わる行列は $\beta$ 倍の勾配共分散で半正定値である。そのトレース積分はラプラシアンの積分がゼロなので $2d$ 倍の重み付き固定得点平均であり、$2d\,\mathbb E\max_T|f_{jT}|\le C\sqrt d$。よって
$$
 \|Z_\beta\|_\infty\le C,\qquad \mathbb E\|\nabla Z_\beta\|_{\mathrm{HS}}\le Cd .
$$
非負 Ricci 曲率から $2t\|\nabla P_t\psi\|_{\mathrm{HS}}^2\le P_t|\psi|^2-|P_t\psi|^2$。これは右辺を $2\int_0^t P_r\|\nabla P_{t-r}\psi\|_{\mathrm{HS}}^2\,dr$ と書き、勾配収縮を使えば得られる。$\|\psi\|_\infty\le1$ とし、部分積分して $0$ から $t$ まで積分すると、双対性により $\|Z_\beta-P_t Z_\beta\|_1\le C d\sqrt t$。$t=s/d^2$、$\beta\to\infty$ で (14) となる。

固定係数 $x_\ell-x_{\ell'}$ に対する $\|A(U)(x_\ell-x_{\ell'})\|^2$ と $\kappa_d\|x_\ell-x_{\ell'}\|^2$ の全ラベル対での最大誤差は平均 $O(d^{-1/2})$。また
$$
 \|(A(U_s)-A(U))x_\ell\|
 \le C\|U_s-U\|_{\mathrm{HS}}/\sqrt d
$$
が全ラベルで成り立つ。これは $U^\dagger P U$ の差を展開して $B_{Ti}$ の作用素ノルムを使うだけである。基本表現の固有値 $d-1/d$ から
$\mathbb E\|U_s-U\|_{\mathrm{HS}}^2=2d(1-e^{-(d-1/d)s/d^2})\le2s$。以上と (14) より
$$
 \mathbb E\|\xi(U_s)-\xi(U)\|^2\le C(\sqrt s+s/d+d^{-1/2}) .
$$
従って $K_\perp(0)-K_\perp(s)=\tfrac12\mathbb E\|v^\perp(U_s)-v^\perp(U)\|^2$ は十分短い固定区間で $K_\perp(0)/2$ 以下。$R_\perp\ge c$ を得る。

同じ一様集中と $\mathbb E\|\xi\|^2\ge c$ により $C_H(0)\ge c$。さらに $\|\sqrt d\,\alpha_d\nabla D\|_\infty\le C/\sqrt d$ なので、(14) の固定短時間区間では
$$
 \|P_{s/(2d^2)}\sqrt d\,\nabla(H-\alpha_dD)\|_2\ge c .
$$
これを二乗して積分すれば $d^3V_d\ge c$ が従う。この順序で示すことで、(1) の加法誤差だけから正の下界を推論せずに済む。

### 結合

(1) から $d^3 V_d\le C(1+R)$、$R\le C(1+d^3V_d)$。それぞれの正の下界により $d^3V_d\asymp R$ となる。(9) と $R_\perp\ge c$ を使えば $R\asymp R_\perp+B_*$。これで (2)、(3) の証明が完了する。

## 熱結合を使わない二つの検査

一地点で $F=d h_1$ とし、実際の回路の直接成分だけを差し替えて
$$
 S(U,y)=\max_T\{d\langle v_T^\perp,c_1^\perp(U)\rangle
                  +\langle v_T^0,y\rangle\},\quad
 S_0(U)=S(U,0),\quad g_d(y)=\mathbb E_U S(U,y)
$$
とおく。この節の $y$ は独立な標準 9 次元実ガウス変数。次の二式が成り立つ。
$$
 \boxed{d^3V_d\asymp d\operatorname{Var}_U S_0+B_*},\qquad
 c\le d\operatorname{Var}_U S_0\le C d/\log d . \qquad (15)
$$
$$
 \boxed{\mathcal X_d=2d\operatorname{Var}_y g_d(y)+O(d/\log d).} \qquad (16)
$$
(15) の最初の項は直接相関を消してから**再び最適化**する。$B_*$ の方は直接相関も含む**元の最適木**を使う。(16) は $d/\log d$ を大きく超える発散があるときの主要項を、決定論的な 9 変数の平均得点関数で与える。

### 独立な変数への置換

前稿の一地点の回転を再掲する。熱半群とは異なる流れである。$z=d c_1^0$、$X_a^*=\nabla z_a/(2d)$ として
$$
 \dot U_t=\sum_a y_{t,a}X_a^*(U_t),\quad
 \dot y_t=-z(U_t),\quad (U_0,y_0)=(U,y).
$$
積測度に対する発散は $-y\cdot z+y\cdot z=0$ なので各時刻の同時分布は Haar と標準ガウスの積である。$K_{ab}=X_b^*z_a$ は二次積分と固定座標の集中で $\|K-I\|_{L^4}\le C/d$。$\dot z=y_t+(K-I)y_t$ と $\dot y_t=-z$ の回転方程式を積分すると、$U_*=U_{\pi/2}$ について
$$
 \|z(U_*)-y\|_{L^4}\le C/d,\qquad
 \left\|\int_0^{\pi/2}y_t\,dt-(y-z(U))\right\|_{L^4}\le C/d .
$$
$F_T=d f_{1T}$、$p_{T,a}=X_a^* F_T$ とすると、固定手順の微分上界より
$\max_{T,t\le\pi/2}\|p_T(U_t)-p_T(U)\|\le (C/d)\int_0^{\pi/2}|y_t|dt$。また $\|\max_T\|p_T(U)-v_T^0\|\|_{L^4}\le C/\sqrt d$。$\dot F_T=p_T\cdot y_t$ を積分し、Hölder を用いれば
$$
 \left\|\max_T|F_T(U_*)-F_T(U)-\langle v_T^0,y-z(U)\rangle|\right\|_{L^2}
 \le C/\sqrt d . \qquad (17)
$$
よって $\|F(U_*)-S(U,y)\|_{L^2}\le C/\sqrt d$。また $T=T_1(U_*)$ を選んだ場合の $S(U,y)$ の最大値からの不足分を $\varepsilon(U,y)$ とすれば、$\|\varepsilon\|_2\le C/\sqrt d$ である。

### 分散の分離

(1) と一地点版の (8) から $|d^3V_d-2d\operatorname{Var} F|\le C(1+\sqrt R)$。$R\le Cd$、$\operatorname{Var}F\le C$ なので、(17) と (4) により
$$
 \mathcal X_d=2d\operatorname{Var}_{U,y}S(U,y)+O(\sqrt d).
$$
全分散公式と (13) による $\mathbb E_y\operatorname{Var}_U S(U,y)\le C/\log d$ から (16) が得られる。また (17) で標準偏差を比較して、前節の正の下界を使うと
$$
 d^3V_d\asymp 1+d\operatorname{Var} F
 \asymp 1+d\operatorname{Var}_{U,y} S(U,y).
$$
以下、$U$ を固定し $f(y)=S(U,y)$、$\bar f=\mathbb E_y f$ とする。凸性から $0\le\bar f-f(0)\le2(\bar f-f(y))+f(2y)-\bar f$。単位球内で二乗して積分すれば、球内で $y\mapsto2y$ のガウス密度比が有界なので
$$
 |\bar f-f(0)|^2\le C\operatorname{Var}_y f .
$$
従って全分散公式で
$$
 \operatorname{Var}_{U,y} S\asymp
 \operatorname{Var}_U S_0+\mathbb E_U\operatorname{Var}_y S .
$$

### 真の最適木の傾きで条件付き分散を抑える

固定次元のガウス測度で
$$
 \operatorname{Var}_y f\le C\mathbb E_y\frac{|\nabla f(y)|^2}{1+|y|^2}
$$
が成り立つ。確認のため $r=|y|$、固定した大球内でのガウス平均を $c_R$、$u=f-c_R$ とする。部分積分により
$$
 \mathbb E\left[\left(\frac{r^2-9}{1+r^2}
 +\frac{2r^2}{(1+r^2)^2}\right)u^2\right]
 =2\mathbb E\frac{u\,y\cdot\nabla u}{1+r^2}
 \le\frac14\mathbb E u^2+4\mathbb E\frac{|\nabla u|^2}{1+r^2}.
$$
左の係数は大球外で $1/2$ 以上であり、球内の $u^2$ は密度比が有界な球上の Poincaré 不等式で処理できる。これで主張が従う。

$b(y)=v^0_{T_1(U_*(U,y))}$ は $f$ の最大値に $\varepsilon(U,y)$ の差で届くアフィン関数の傾きである。$t(y)=1/(3\sqrt{1+r^2})$、$F_\pm(y)=y\pm t(y)e_i$ とする。凸性と、移動先で選んだアフィン関数を元の点で評価することにより、ほとんど至る所で
$$
 \pm\partial_i f(y)\le
 \frac{f(F_\pm(y))-f(y)}{t(y)}
 \le\pm b_i(F_\pm(y))+\frac{\varepsilon(U,F_\pm(y))}{t(y)} .
$$
$|\partial_i t|\le1/3$ かつ $\big||F_\pm(y)|^2-r^2\big|\le C$ なので、変数変換のガウス密度比は一様有界で重みも定数倍以内である。実際、動かす座標の導関数は $2/3$ 以上で、両端でそれぞれ正負の無限大に向かうため大域的に可逆である。両符号の正部分を二乗し、$1+r^2$ で割って積分する。(17) の不足分の評価と $z(U_*)=y+O_{L^4}(1/d)$ を使い、重みが Lipschitz で $b$ が有界であることに注意すると
$$
 d\,\mathbb E_U\operatorname{Var}_y S
 \le C d\mathbb E\frac{|b(y)|^2}{1+|y|^2}+C\le C(B_*+1).
$$
一方、(2) によって $B_*\le C d^3V_d$。最後に $d\operatorname{Var} S_0\ge c$ は前節の短時間の下界を $S_0/d$ に適用すればよい。平均得点は直接項を消しても $O(1/d)$ しか変わらず、固定手順の微分上界も維持される。上界は (13) そのものであり、(15) が得られる。

## 大きな発散がある場合の回帰係数への制約

前稿で用いた $B_d=J-28D/(d^2+12)$、$b_d=\mathbb E HB_d/\mathbb E B_d^2$ に戻る。$B_d$ は回帰の特徴量、$B_*$ は最適木の係数の大きさである。$b_+=\max(b_d,0)$、$\log_+x=\max(0,\log x)$ として
$$
 \boxed{d^3V_d\le C\left[
 \frac d{\log d}+\frac{b_+}{(1+\log_+(d/b_+))^{3/2}}\right].} \qquad (18)
$$
$b_+=0$ のとき第二項はゼロとする。この式は特に、$b_d=O(\sqrt d)$ のもとで $V_d=O(1/(d^2\log d))$ を与える。ただし $O(d^{-3})$ を得るにはなお足りない。

### 平均得点の傾き

$a=\mathbb E_y[y\cdot\nabla g_d(y)]$ とする。前節の回転を両地点の 18 成分に同時に行う。二次積分は地点間でも直交しており、手順ごとの他地点への微分の平均はゼロなので、(17) の $O(d^{-1/2})$ 精度はそのまま成り立つ。独立な 9 次元ガウス $y_1,y_2$ に対し
$$
 \begin{aligned}
 d H(U_*)&=S_1(U,y_1)-S_2(U,y_2)+O_{L^2}(d^{-1/2}),\\
 d^2 B_d(U_*)&=\|y_1\|^2-\|y_2\|^2+O_{L^2}(d^{-1}).
 \end{aligned}
$$
ここで $S_j$ は地点 $j$ の $S$ である。$U$ が共通でも、他地点の中心化した二次式と $S_j$ の積の期待値は消える。$\|dH\|_2\le C$ とガウス部分積分から
$$
 d^3\mathbb E HB_d=2\mathbb E_y[(\|y\|^2-9)g_d(y)]+O(d^{-1/2})
 =2a+O(d^{-1/2}).
$$
同様に $d^4\mathbb E B_d^2=36+O(d^{-1})$ なので、$a=18b_d/d+O(d^{-1/2})$。

### 凸性とガウスの裾

$f=g_d-g_d(0)$ は凸で $\sqrt3$-Lipschitz。出力パウリ共役の四つの符号変換で $g_d$ が不変であり、変換後の引数の平均はゼロなので $f\ge0$。凸性より $\mathbb E f\le a$。以下を示す。
$$
 \operatorname{Var}g_d\le \mathbb E f^2
 \le C a/(1+\log_+(1/a))^{3/2}.
$$
$a=0$ なら $f=0$、$a$ が正の固定値以上なら Lipschitz 上界だけでよい。小さい $a$ に対し $L=\sqrt{\log(1/a)}\ge5$ とする。半径 1 の球の平均による凸性の評価とガウス密度の下界から、$\|x\|\le L$ なら $f(x)\le C e^{(L+1)^2/2}a$。各半直線で $f(r\theta)$ は非減少。従って $f(\min(r,L)\theta)$ の二乗の平均は $C e^{(L+1)^2/2}a^2\le Ca/L^3$ となる。

$r\ge L$ で $h(r)=f(r\theta)-f(L\theta)$、径方向の密度を $p(r)=c r^8 e^{-r^2/2}$ とする。$-p'\ge(L/2)p$、$0\le h'\le\sqrt3$ と $h(L)=0$ を用い、二度の部分積分から
$$
 \int_L^\infty h^2p\,dr\le\frac{4\sqrt3}{L}\int_L^\infty h p\,dr
 \le\frac{8\sqrt3}{L^3}\int_L^\infty r h' p\,dr .
$$
方向について平均すると右端は $Ca/L^3$ 以下である。これで分散評価が従う。$a\le C(b_+/d+d^{-1/2})$ を代入し、$b_+\le\sqrt d$ の場合は $O(\sqrt d)$ を $O(d/\log d)$ に含める。(4)、(16) と合わせて (18) が得られる。

## 比較模型で発散速度が確定する理由

ここだけは前稿末尾の制限された手順集合を使う。最初に出力 $j$ の $Z$ を測り、両枝を採用する。

- $+$ 枝では早期放射全体を適応パウリ測定でランク 1 まで測り、結果の半分ずつに $+X,-X$ の固有状態を対応させる。測定と対応を最適化する。
- $-$ 枝では早期放射の非恒等パウリを一つ測り、結果に応じて $\pm Z$ の固有状態を返す。軸と符号を最適化する。

$Y_j=U^\dagger P_{jZ}U$、$B$ を $+$ 枝の符号付き観測量とする。転置は選択に吸収できる。両枝で早期放射側がトレースゼロなので $v_T^0=0$。得点は
$$
 h_j^{\mathrm{sub}}=\tfrac12(F_j+M_{j,Z}/d),\quad
 F_j=\max_B\tau[(X\otimes B)Y_j],\quad
 M_{j,a}=\max_{q\ne I}|\operatorname{Tr}[(\sigma_a\otimes q)Y_j]|.
$$
この手順集合は早期放射の Clifford で閉じ、個数の対数は $\Theta(d)$。$F_j$ の平均は $\Theta(d^{-1/2})$ である。下界には固定基底の結果を二つずつ組にして各組で逆符号を選ぶ。各組の符号選択前の得点の分散は $4/[d(d^2-1)]$、四次モーメントはランク有界な行列の Lipschitz 評価から $O(d^{-6})$。よって各絶対値の平均が $\Omega(d^{-3/2})$ となり、$d/4$ 組を足せる。上界は集中で従う。(4) と (13) はこの集合にも使えるから
$$
 V_d^{\mathrm{sub}}\le C/(d^2\log d),\qquad
 \mathcal X_d^{\mathrm{sub}}\le C d/\log d .
$$

### 消去できない一つの最大値

入力の $A$ に $X$ 軸周りの 90 度回転を掛ける。$F_j,D,J$ は変わらず、$M_{j,Z}$ は $M_{j,Y}$ に変わる。Haar 不変性と三角不等式から任意の予測関数 $\phi$ について
$$
 \mathbb E(H^{\mathrm{sub}}-\phi(D,J))^2
 \ge\frac1{16d^2}
 \mathbb E(M_{1,Z}-M_{2,Z}-M_{1,Y}+M_{2,Y})^2 .
$$
この下界の主要部分を確認する。$p=m^2-1$、$2p\Pr(G>u_p)=1$ で $G$ は標準実ガウス。$u_p^2\sim4\log d$。前稿のガウス比較により、上記の 4 個の最大値は $u_p(M-u_p)$ に規格化すると独立な標準 Gumbel 変数 4 個に同時収束する。

実際、全 $4p$ 個の絶対値を取る前のトレースを $x_\alpha$ とおく。$K_{\alpha\gamma}=\langle\nabla x_\alpha,\nabla x_\gamma\rangle/(2d)$ は前述の集中と二次積分で $\mathbb E\max_{\alpha,\gamma}|K_{\alpha\gamma}-\delta_{\alpha\gamma}|\le C\sqrt{\log d}/d$ を満たす。独立な標準ガウスベクトル $g$ と $\sqrt t\,x+\sqrt{1-t}\,g$ で補間する。$\Delta x_\alpha=-2d x_\alpha$ を用いて両側で部分積分すると、滑らかなテスト関数 $\psi$ に対する比較誤差は
$$
 \frac12\mathbb E\max_{\alpha,\gamma}|K_{\alpha\gamma}-\delta_{\alpha\gamma}|
 \ \sup_w\sum_{\alpha,\gamma}|\partial_\alpha\partial_\gamma\psi(w)|
$$
以下となる。各最大値を符号付き $2p$ 入力の対数指数和で平滑化し、逆温度 $\beta=(\log d)^2$ を使う。最大値の近似の勾配の 1 ノルムは 1 以下、Hessian の成分絶対値和は $2\beta$ 以下。規格化した四つの量に有界な一階・二階微分を持つ固定テスト関数を適用すると、上式の後半は $O(u_p^2+u_p\beta)$。従って比較誤差と平滑化誤差 $O(u_p\log(2p)/\beta)$ はともに消える。独立ガウスの場合は $2p\Pr(G>u_p+x/u_p)\to e^{-x}$ から同時収束が従う。

Gumbel 分散は $\pi^2/6$ なので、二乗を切断してから極限を取り、切断値を上げれば
$$
 \liminf_{d\to\infty}d^2\log d\,\inf_\phi
 \mathbb E(H^{\mathrm{sub}}-\phi(D,J))^2\ge\frac{\pi^2}{96}.
$$
従ってこの模型では
$$
 \boxed{V_d^{\mathrm{sub}}=\Theta(1/(d^2\log d)),\qquad
 \mathcal X_d^{\mathrm{sub}}=\Theta(d/\log d).}
$$
この発散には一つの枝で $m^2-1$ 個のパウリ相関の絶対最大を選ぶ操作だけで十分である。$+$ 枝の変動も同じ次数で寄与する可能性は残す。

### 全最適化への適用範囲

全測定木に戻すと、得点が各回路で上がっても、その分散や地点差の二乗平均には同じ向きの単調性がない。実際、全探索で上の $-$ 枝をそのまま使う確率は指数的に小さい。$Z$ 測定後のその枝で早期放射を測り切り、各結果で $Z$ の出力符号を独立に選ぶだけで、枝得点の平均は $\Omega(d^{-1/2})$ となる。各結果の得点の分散が $\Theta(d^{-3})$ で四次モーメントが $O(d^{-6})$ だからである。他方、一つの固定パウリと符号の枝は平均ゼロである。双方の Lipschitz 定数は $O(d^{-1/2})$ なので、$2p$ 通りの指定と集中を合わせても確率は $Ce^{-cd}$ 以下である。従って比較模型の発散源をそのまま元の模型で採用することはできない。

## 何を証明すれば決着するか

全最適化の $R_\perp$ には、現在の $d/\log d$ の上界と正の下界の間に隔たりがある。正の下界を与える短時間区間から外れた後も、異なる最適木に含まれる係数がどれだけ共通に残るのかが問題である。$B_*$ についても、直接相関を固定した分散 (13) だけから、実際の最適木の係数の小ささは導けない。

(3) から、両方を一定以下に抑えれば $\Theta(d^{-3})$ が証明される。一方、どちらかが無限大に向かえば $\mathcal X_d$ は正方向に発散し、(1) から $\mathcal X_d\sim d^3 V_d\sim R$ である。非有界な部分列があるだけなら、この漸近式も発散する部分列に限って読む必要がある。今回の結果では、全最適化に対してこの二つの可能性のどちらを選ぶべきかまでは証明できていない。

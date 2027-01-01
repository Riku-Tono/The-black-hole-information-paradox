# 時刻 0 からの初回下界と高精度の再集束

[一様開放鎖](README_ja.md)の $M=2N+1$、$\tau_N=\inf\{t>0:\Delta_N(t)>0\}$ を用い、対数は自然対数とする。時間は $H_N=(\sum_j X_j+\sum_j Z_j Z_{j+1})/2$ の物理時刻である。

**定理 1**　十分大きいすべての $N$ で
$$
 \boxed{\quad 0\le t\le\exp\big(0.115(\log M)^{3/2}\big)
                \quad\Longrightarrow\quad \Delta_N(t)=0.\quad}
$$
従って $\liminf(\log\tau_N)/(\log M)^{3/2}\ge 0.115$。[前稿](lower_ja.md)の係数は $0.100$ だった。開始時刻を動かす操作、時間平均、有限サイズからの外挿は用いない。

**別の結果**　[再集束の下界](refocusing_ja.md)では、少数の余弦から作った目標への接近について、位相誤差の二乗和を周単位で $\delta^2$ として、発散する時刻列で $\liminf((\log t)/N+\delta^2)\ge 1/2$ を示す。同じノートの第 5 節では、この精度で接近せずに利得が正になる実時刻も構成する。初回の指数下界の成否は残る。

## 1　先頭二行と余弦指数和

$K_{j,j+1}=1,\ K_{j+1,j}=-1$ とし、他の成分は 0 とする。$e^{tK}$ の先頭二行を $u,v$ とする。[前稿第 1 節](lower_ja.md)から必要条件
$$
  \Delta_N(t)>0\ \Longrightarrow\
   \rho(t):=\max_{0\le j\le M-2,\ \epsilon=\pm1}|u_j+\epsilon v_j|>1
$$
を使う。$q_n=\pi n/M,\ w_\epsilon(n)=\sin q_n+\epsilon i\sin(2q_n)$ とすると
$$
 u_j+\epsilon v_j=
 \frac{2i^{-j}}M\sum_{n=1}^{M-1} w_\epsilon(n)
      \sin((j+1)q_n)\exp(2it\cos q_n).                                      \tag{1}
$$
以後 $\mathcal E$ は $1\le n<M$ の和を $M$ で割る作用、$\mathrm e(x)=\exp(2\pi i x)$ とする。

定理への反例列 $M\to\infty$ を仮定する。[前稿の下界](lower_ja.md)または[多項式時間の排除](../waiting/README_ja.md)から $\lambda=\log_M t\to\infty$。また $\lambda\le C\sqrt{\log M}$、$C=0.115$ である。

次の評価を示す。$T>0,\ \mu=\log_M T=\lambda+O(1)$ とし、$\gamma,\beta$ は任意の実数とする。複素重み $a_n$ は $|a_n|\ll1,\ |a_{n+1}-a_n|\ll1/M$ を満たすものとする。すると
$$
 \left|\mathcal E\, a_n\mathrm e\big((T/\pi)\cos(q_n+\gamma)+\beta n\big)\right|
 \le Q\,\mathcal E |a_n|+o(1),\qquad
 Q=\exp(-0.00759/C^2)<0.5634 .                                             \tag{2}
$$
定数を固定したこの条件の下で誤差は一様である。後で (1) の正弦を二つの指数に分解する際の損失を避けるため、位相をずらした相関にも (2) を適用する。

## 2　Taylor 展開の次数と区間分け

以下の小数は正確な値である。
$$
\begin{gathered}
 A=0.192,\quad B=0.161,\quad d=1-A-B=0.647,\qquad
 X=\lfloor M^A\rfloor,\quad Y=\lfloor M^B\rfloor,\\
 H=1.182,\quad G=1.249,\quad Z=G-H,\quad
 h=\lfloor H\mu\rfloor,\quad g=\lfloor G\mu\rfloor,\quad z=g-h+1,\\
 P=1.538,\quad R=3.18,\quad L_0=0.341,\qquad
 k=\lceil\mu/d\rceil,\quad k_0=\lceil P\mu\rceil,\quad
 r=\lceil Rk_0^2\rceil,\quad L=\lfloor L_0 h\rfloor,\quad s=zL.
\end{gathered}
$$
$\eta=g^{-3/2}$ とし、$\mathcal B=\mathcal C(Y,Y^\eta)$ は $1\le q\le Y$ のうち全素因数が $(Y^{\eta/2},Y^\eta]$ にある整数の集合とする。

$f(x)=(T/\pi)\cos(\pi x/M+\gamma)+\beta x$ について、[前稿第 2 節](lower_ja.md)と同様に $n$ を $n+pq$ に移し、$1\le p\le X,\ q\in\mathcal B$ で平均する。境界と重みからの誤差は $O(XY/M)$。$f$ の $k$ 次 Taylor 展開の剰余は $O(T(\pi XY/M)^{k+1}/(k+1)!)=O(M^{-d})$。よって
$$
 \left|\mathcal E\,a_n\mathrm e(f(n))\right|
 \le\mathcal E |a_n|\,|S_n|+o(1),\qquad
 S_n=\frac{1}{X|\mathcal B|}\sum_{p,q}
    \mathrm e\left(\sum_{l=1}^k\alpha_l p^lq^l\right),\quad
 \alpha_l=f^{(l)}(n)/l!.
$$
$|\cos(q_n+\gamma)|$ または $|\sin(q_n+\gamma)|$ が $1/M$ 未満の $O(1)$ 点は、$|S_n|\le1$ で処理する。他の点では $2\le l\le k$ に対し一様に
$$
 \log_M|\alpha_l|=\mu-l+O(1)                                                \tag{3}
$$
である。ここで $k\log k=o(\log M)$ を使った。

**高次のべき和を丸める。**　$q$ について Hölder を使って $|S_n|^r$ を $p$ 平均の絶対値の $r$ 乗の $q$ 平均で抑える。各 $q$ に絶対値 1 の係数 $c_q$ を付け、$p$ 平均の $r$ 乗を正の向きにそろえる。展開後に現れる $v_l=\sum_{i=1}^r p_i^l$ のうち $l\le k_0$ は整数のまま保持する。$k_0<l\le k$ は $[0,rX^l]$ を長さ
$$
 \Delta_l=(k^2|\alpha_l|Y^l)^{-1}
$$
以下になるように $\lceil rX^l/\Delta_l\rceil$ 個の区間に等分し、各区間内に代表値を一つ固定する。境界では一方だけに割り当てる。区間の組の総数を $D$ とすると
$$
\begin{aligned}
 \log_M D
 &\le \sum_{k_0<l\le k}\log_M(1+k^2r|\alpha_l|X^lY^l)\\
 &\le \sum_{k_0<l\le k}[\mu-dl]_+ +O(\mu)
  = (D_0+o(1))\mu^2,\qquad D_0=\frac{(1-dP)^2}{2d}.                         \tag{4}
\end{aligned}
$$

高次の代表値を $v_l^*$ として、区間内の位相変化は捨てずに次の絶対収束級数を使う。
$$
 \mathrm e\left(\sum_{l>k_0}\alpha_l(v_l-v_l^*)q^l\right)
 =\sum_{\mathbf m\ge0}
 \prod_{l>k_0}\frac{(2\pi i/k^2)^{m_l}}{m_l!}
 \big(k^2\alpha_l(v_l-v_l^*)Y^l\big)^{m_l}(q/Y)^{lm_l}.
$$
各項で $p$ 側、$q$ 側の追加因子は絶対値 1 以下であり、係数絶対値の合計は $e^{2\pi/k}$ 以下である。ここで単に位相誤差 $O(1/k)$ として切り捨てると、後で $r$ 乗根を取ったときに評価が失われる。

低次ベクトル $v$ と高次の区間の組 $b$ ごとの多重度を $\nu(v,b)$ とする。代表値を入れた高次の位相と級数の $q$ 側因子を $c_q$ に吸収し、各級数項で $p$ 側の追加因子を絶対値で抑えると
$$
 |S_n|^r
 \le\frac{e^{2\pi/k}}{X^r|\mathcal B|}
 \sup_{|c_{q,b}|\le1}\sum_{v,b}\nu(v,b)|U_b(v)|,\qquad
 U_b(v)=\sum_{q\in\mathcal B}c_{q,b}\mathrm e\left(\sum_{l\le k_0}\alpha_l v_l q^l\right).
$$
$\sum\nu=X^r,\ \sum\nu^2\le J_{r,k_0}(X)$ である。後者では区間の一致条件を捨てた。$J$ は以下、指定された次数のべき和が左右で等しい組数を表す。$T_l=2rX^l+1$、
$$
 W_l=\sum_{|u|\le sY^l}\min(1,(2T_l\|\alpha_l u\|)^{-1})
$$
とする。$\|\cdot\|$ は最近整数までの距離で、距離 0 の項は 1 とする。

[前稿第 3 節](lower_ja.md)と同じく $\nu^{1-1/s},\nu^{1/s},|U_b|$ に指数 $s/(s-1),2s,2s$ の Hölder を適用する。各 $b$ につき $|v_l|\le rX^l$ の箱上で $|U_b(v)|^{2s}$ を展開し、等比級数を足す。$h,\ldots,g$ 次のべき和差を固定した組数は、数え上げ関数とその平行移動の内積なので $J_{s,g,h}(\mathcal B)$ 以下。これで
$$
 |S_n|^{2rs}\le e^{4\pi s/k}D\,
 X^{-2r}J_{r,k_0}(X)\prod_{l=1}^{k_0}T_l
 \cdot |\mathcal B|^{-2s}J_{s,g,h}(\mathcal B)\prod_{l=h}^g W_l .             \tag{5}
$$
区間数 $D$ はここで一度だけ現れる。$J_{r,k_0}$ で使う次数を $k$ から $k_0$ に下げられるのが利点である。

## 3　平均値の評価と定数

(5) の右辺の $\log_M$ を取る。以下の $o(1)$ は $\mu\to\infty,\ \mu\le C\sqrt{\log M}+O(1)$ で一様である。

**係数からの節約。**　$h\le l\le g$ で $a=|\alpha_l|\le1/2,\ K'=sY^l$ とする。$au$ の最近整数ごとに分けると群の数は $O(1+aK')$、各群では左右それぞれ最近の項以外を間隔 $a$ で評価できる。従って
$$
 W_l\ll\min\left(K',\ (1+aK')\left(1+\frac{\log(2K'+2)}{aT_l}\right)\right).
$$
$A>B$ と (3) から
$$
 \log_M W_l\le Bl-\min(Bl,l-\mu,\mu-dl)+O(1).
$$
ここで $H>1,\ G<1/d$ を使った。切替点は $1/(1-B),1/(1-A)$ でいずれも $(H,G)$ にある。従って
$$
\begin{aligned}
 \sum_{l=h}^g\log_M W_l
 &\le B\sum_{l=h}^g l-(I+o(1))\mu^2,\\
 I&=\int_H^G\min(Bx,x-1,1-dx)\,dx\\
  &=\frac{B(G^2-H^2)}2-\frac{(1-(1-B)H)^2}{2(1-B)}
     -\frac{((1-A)G-1)^2}{2(1-A)}.
\end{aligned}
$$

**完全なべき和。**　[K. Ford, *Vinogradov’s integral and bounds for the Riemann zeta function*, 定理 3 前半](https://arxiv.org/pdf/1910.08209#page=6)を次数 $k_0$ に使う。$k_0\ge1000$、$2k_0^2\le r\le (k_0^2/2)(1/2+\log(3k_0/8))$ が最終的に成り立つ。定理の係数の対数は $O(k_0^3\log k_0)=o(\mu^2\log M)$、次数による損失は $(3/8)k_0^2\exp(1/2-2r/k_0^2+1.7/k_0)$ である。従って
$$
 \log_M\left(X^{-2r}J_{r,k_0}(X)\prod_{l=1}^{k_0}T_l\right)
 \le(D_1+o(1))\mu^2,\qquad
 D_1=A\,\frac38 P^2\exp(1/2-2R).
$$

**一部の次数のべき和。**　ここでは [Ford 補題 4.2](https://arxiv.org/pdf/1910.08209#page=36)を直接使う。定理 4 の $Y\ge e^{10g^2}$ は今回の範囲では仮定できない。補題の $(k,h,t,L,P,R)$ に $(g,h,z,L,Y,Y^\eta)$ を代入する。

- 条件 (4.9) は $g\to\infty,\ z/g\to Z/G<1/6,\ L/h\to L_0<1/2$ から成立する。
- 条件 (4.10) は $0<\eta\le 2/(3h)$ と $\log(Y^\eta)\gg \sqrt g$ により成立する。
- $Y^{1/3}\le U\le Y$ に対し、[Ford 補題 2.2](https://arxiv.org/pdf/1910.08209#page=9)の $u=\log U/\log(Y^\eta),\ \delta=1/10,\ w=\lfloor u/(1-\delta)\rfloor$ とする。$u\to\infty,\ Y^\eta\ge6^{10}$ であり、
$$
 |\mathcal C(U,Y^\eta)|\ge
 \frac{\delta^w U}{(w+1)!\log(Y^\eta)}=U^{1-o(1)}
$$
が一様に成り立つ。実際、$w=O(g^{3/2})$ で $g^{3/2}\log g=o(\log M)$ である。これが (4.11) を与え、特に $|\mathcal B|=Y^{1-o(1)}$。

$\alpha=1-1/h$ と置く。補題の $Y$ の指数は
$$
 2s-\sum_{l=h}^g l+\frac{z(z-1)}2+hz\alpha^L.
$$
係数のうち $(10\eta)$ のべきは $(1/\eta+h)\alpha^{L-1}-h>0$ なので 1 以下である。$(e^2Y^\eta)^{zL(L-1)/2}$ の対数は $O(g^3+g^{3/2}\log M)=o(\mu^2\log M)$。同補題の $C_L$ については
$$
 F_i=i-(i-1)/h-h+h\alpha^i,\quad F_1=0,\quad F_{i+1}-F_i=\alpha-\alpha^i\ge0
$$
から $-F_i\log Y$ を捨てられる。従って $\log C_L\le4zL\log(g)/\eta=O(g^{7/2}\log g)=o(\mu^2\log M)$。以上より
$$
 \log_M\left(|\mathcal B|^{-2s}J_{s,g,h}(\mathcal B)\right)
 \le -B\sum_{l=h}^g l+(D_2+o(1))\mu^2,\qquad
 D_2=B\left(Z^2/2+HZ e^{-L_0}\right).
$$

**組み合わせ。**　$2rs/\mu^4\to 2RP^2 L_0 HZ$ と (4), (5) を使うと
$$
 |S_n|\le M^{(-b+o(1))/\mu^2},\qquad
 b=\frac{I-D_0-D_1-D_2}{2RP^2 L_0 HZ}>0.00759 .
$$
実際 $I>0.01301823,\ D_0<0.00001867,\ D_1<0.00048561,\ D_2<0.00942754$、分母は $0.406272$ 未満である。従って $\mu\le C\sqrt{\log M}+O(1)$ から (2) を得る。

## 4　列番号を保つずらし方

$J=j+1$ と書く。反例列で $\rho$ を達成する列と符号を取り、部分列を取って $\min(J,M-J)$ が有界か無限大に発散するかのどちらかとする。
$$
 \mathcal E |w_\epsilon|^2=1,\qquad
 \mathcal E |w_\epsilon|=W+o(1),\qquad
 W=\frac1\pi\int_{-1}^1\sqrt{1+4x^2}\,dx
   =\frac{\sqrt5+\tfrac12\operatorname{arsinh}2}{\pi}<0.9416.
$$

**端からの距離が有界な場合。**　$\sin((M-J)q_n)=(-1)^{n+1}\sin(Jq_n)$ なので、必要なら交代符号を $\beta=1/2$ で吸収する。残る正弦と $w_\epsilon$ の積は (2) の重みの条件を満たす。$\mathcal E\sin^2(Jq_n)=1/2$ と Cauchy–Schwarz により
$$
 |u_j+\epsilon v_j|\le\sqrt2 Q+o(1)<1 .
$$

**両端からの距離が発散する場合。**　$0\le h'\le\lfloor\sqrt M\rfloor$ の整数について $Jh'/(2M)$ の小数部分を $\lceil M^{1/4}\rceil$ 個の等長区間に分ける。最も多く入る区間の添字集合から、その要素の一つを一律に引いた集合を $\mathcal H$ とする。$|\mathcal H|\to\infty,\ |a|\le\sqrt M,\ \|Ja/(2M)\|\le M^{-1/4}$ が全 $a\in\mathcal H$ で成り立つ。
$$
 z_n=\exp(2it\cos q_n),\qquad F_n=\frac1{|\mathcal H|}\sum_{a\in\mathcal H}z_{n+a}.
$$
(1) の $z_n$ を $F_n$ で置き換えた誤差は $o(1)$ である。和の添字を戻すと、境界と $w_\epsilon$ の変化は $O(M^{-1/2})$、正弦の変化は $O(M^{-1/4})$ だからである。

$a\ne a'$ の相関 $z_{n+a}\overline{z_{n+a'}}$ は余弦の差の公式から (2) の位相になる。その時刻は
$$
 T=2t\left|\sin\frac{\pi(a-a')}{2M}\right|,\qquad
 2t/M\le T\le2t .
$$
よって $\log_M T=\lambda+O(1)$ が一様に成り立つ。重み $|w_\epsilon|$ で (2) を適用し、対角項の割合 $1/|\mathcal H|$ を加えると
$$
 \mathcal E|w_\epsilon|\,|F_n|^2\le WQ+o(1).
$$
一方、等比級数の部分和は $|\sum_{n=1}^u \mathrm e(Jn/M)|\le M/(2\min(J,M-J))$ である。$|w_\epsilon|$ の全変動は有界なので部分和分により $\mathcal E|w_\epsilon|\sin^2(Jq_n)=W/2+o(1)$。従って重み $|w_\epsilon|$ で Cauchy–Schwarz を用いれば
$$
 |u_j+\epsilon v_j|\le W\sqrt{2Q}+o(1),\qquad
 (0.9416)^2\cdot 2\cdot0.5634<1.
$$
いずれも $\rho>1$ と矛盾し、定理 1 が従う。$\square$

[定数の検算](check_first_lower.py)は標準ライブラリのみで有理数の上界・下界を計算する。解析の漸近記号が有効になる最小の $N$ は求めていない。

## 5　反例列に必要なこと

仮に $\log\tau_{N_k}/N_k\to0$ となる列があるとする。定理 1 から $\tau_{N_k}\to\infty$ なので、[再集束の下界の式 (1)](refocusing_ja.md)に $t=\tau_{N_k}$ を直接代入できる。とくに、上界の証明で使った六項目標 $\theta$ について
$$
 \liminf_{k\to\infty}
 \left(\sum_{l=1}^{N_k}\operatorname{dist}\left(
 \frac{2\tau_{N_k}\cos(\pi l/(2N_k+1))-\theta_l}{2\pi},\mathbb Z
 \right)^2\right)^{1/2}\ge\frac1{\sqrt2}.
$$
初回の境界で利得がまだ 0 であることは、この推論に影響しない。同じ不等式は、境界から $o(N_k^{-1/2})$ 以内で利得が正となる時刻を取っても成立する。定義からそのような時刻は選べる。

この距離を $\sqrt{N_k}$ で割った二乗平均平方根には、正の定数下界は得られていない。六項目標への接近を利用する構成でも、誤差の二乗和が大きければ反例の可能性は残る。

(2) の節約を決める量は $(\log M)^3/(\log T)^2$ である。$\log T$ が $N$ に比例するとこの量は 0 に向かう。従ってこの式で $b$ を大きな固定定数に置き換えても、(1) を 1 未満に抑える結論は出ない。また、[時間割合と最長のゼロ区間](gaps_ja.md)の指数評価は、開始時刻を 0 に固定した最初の区間の長さを保証しない。定理 1 と [再集束の下界](refocusing_ja.md)はいずれも外部査読前の結果である。

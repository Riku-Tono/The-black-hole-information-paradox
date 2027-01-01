# 一つの周波数を保つ平行移動による初回時刻の下界

[一様開放鎖](README_ja.md)で $M=2N+1$、$m=\log M$ とし、時間の原点を固定する。$\Delta_N(t)$ は遠端での適応利得、$\tau_N=\inf\{t>0:\Delta_N(t)>0\}$ である。

**定理。** 十分大きい全ての $N$ に対し
$$
 \boxed{\quad 0\le t\le \exp(0.14128\,m^{3/2})
             \quad\Longrightarrow\quad\Delta_N(t)=0 .\quad}                \tag{1}
$$
従って $\tau_N\ge\exp(0.14128\,m^{3/2})$ である。[前稿](variable_ja.md)の係数 $0.11553$ を約 $22.3\%$ 引き上げた。$\log\tau_N$ に対する下界の次数はまだ $(\log M)^{3/2}$ であり、$N$ に比例する下界は未解決である。

鍵は、勝利に必要な**一つの列**を見てから、その列の正弦がほとんど変わらないように、二重平均の全ての移動幅に共通の整数を掛けることである。列は $N$ ごとに変わってよい。三つ以上の周波数への偏りや、残差に関する仮定は置かない。

## 1　列の正弦を重みに残す

$q_n=\pi n/M$ とし、$\mathcal E$ は $1\le n<M$ の和を $M$ で割る作用とする。時刻列について
$$
 L=\log t,\qquad \lambda=L/m\to\infty,\qquad \lambda=o(m/\log m)
$$
を仮定する。$z_n=\exp(2it\cos q_n)$ と置く。$F$ は $[0,\pi]\times(\mathbb R/2\pi\mathbb Z)$ 上で絶対値と Lipschitz 定数が一様有界な複素関数とする。任意の $1\le J<M$ に対し
$$
 \left|\mathcal E F(q_n,Jq_n)z_n\right|
 \le \exp\left(-b_D m^3/L^2\right)\mathcal E |F(q_n,Jq_n)|
          +O(m^{-3}),\qquad b_D=0.003612 .                              \tag{2}
$$
以下で証明する。線形位相を二項に分解したときの係数の絶対値和を払わず、重みの絶対値の平均を保つことが重要である。

$A_0=0.12075$、$B_0=0.10178$、$V=1+A_0+B_0$、$m_0=m/V$ とする。$T_0=\lceil m^3\exp((A_0+B_0)m_0)\rceil$ と置き、$0\le j\le T_0$ について $jJ/(2M)$ の小数部分を $T_0$ 等分した区間に入れる。同一区間の二点の添字差の絶対値 $D$ は
$$
 1\le D\le T_0,\qquad \left\|\frac{DJ}{2M}\right\|\le T_0^{-1}
$$
を満たす。$\|\cdot\|$ は最近整数までの距離である。次の量を使う。
$$
 M'=M/D,\qquad m'=\log M',\qquad \sigma=m'/m_0,\qquad \mu=L/m'.
$$
$1-o(1)\le\sigma\le V$ である。次の列の隣り合う二数 $u,v$ を選び、$u\le\sigma\le v$ とする。十分大きい $M$ で必ず選べる。
$$
 0.99999,\quad 1.00004,\quad 1.0002,\quad 1.001,\quad
 1.005,\quad 1.02,\quad 1.08,\quad 1.22254 .
$$
$A=A_0/v$、$B=B_0/v$、$d=1-A-B$、$X=\lfloor (M')^A\rfloor$、$Y=\lfloor (M')^B\rfloor$ と置くと
$$
 XY\le\exp((A_0+B_0)m_0),\qquad
 \frac{DXY}{M}\le (M')^{-d},\qquad XY\left\|\frac{DJ}{2M}\right\|\le m^{-3}. \tag{3}
$$
すなわち $1\le p\le X$、$1\le q\le Y$ の全組で $n\mapsto n+Dpq$ としても、二つの角度はそれぞれ $O((M')^{-d})$、$O(m^{-3})$ しか動かない。後者は $2\pi$ を法とした距離である。$D$ が小さいときは $v$ に応じて $A,B$ も小さく取っている。$D$ を選んだ後で (3) が壊れないための調整である。

## 2　二重平均の指数

[二重平均の導出](first_lower_ja.md)第 2、3 節と、[平均値定理の反復](variable_ja.md)第 1、2 節を使う。変更したパラメータは以下である。
$$
\begin{gathered}
 H=\frac1{1-B}-\frac{0.00481}{v},\quad
 G=\frac1{1-A}+\frac{0.00507}{v},\quad
 P=\frac1d-\frac{0.002006}{v},\quad Z=G-H,\\
 R=3.427,\qquad L_0=0.31169,\qquad \theta=0.14742,\qquad U=H+\theta Z,\\
 k=\lceil\mu/d\rceil,\quad K=\lceil P\mu\rceil,\quad
 h=\lfloor H\mu\rfloor,\quad g=\lfloor G\mu\rfloor,\quad z=g-h+1,\\
 r=\lceil R K^2\rceil,\qquad \ell=\lfloor L_0 h\rfloor,\qquad s=z\ell .
\end{gathered}
$$
全ての区間で $0<B<A$、$1<H<1/(1-B)<1/(1-A)<G<P<1/d$、$0<L_0H/U<L_0<1/2$ である。

$\chi=\sqrt{m'/(g\log m')}$、$\eta=1/(g\chi)$ と置く。$\mathcal B$ は $1\le q\le Y$ のうち全素因数が $(Y^{\eta/2},Y^\eta]$ にある整数の集合とする。$f(x)=(t/\pi)\cos(\pi x/M)$、$\alpha_j=D^j f^{(j)}(n)/j!$ とし、$\mathrm e(x)=\exp(2\pi i x)$ と書く。(3) により、各移動で境界の損失と重みの変化は平均で $O(m^{-3})$ である。移動した後の重みを元のものに戻し、位相を Taylor 展開する。剰余は $O(t(\pi XY/M')^{k+1}/(k+1)!)=O((M')^{-d})$。従って
$$
 \left|\mathcal E F(q_n,Jq_n)z_n\right|
 \le \mathcal E\big(|F(q_n,Jq_n)|\,|S_n|\big)+O(m^{-3}),\qquad
 S_n=\frac{1}{X|\mathcal B|}
 \sum_{p=1}^{X}\sum_{q\in\mathcal B}\mathrm e\left(\sum_{j=1}^k\alpha_j p^jq^j\right).
$$
$\mu\to\infty$、$\mu\log\mu=o(m')$ なので、$\min(|\cos q_n|,|\sin q_n|)\ge 1/M$ の点では
$$
 \log_{M'}|\alpha_j|=\mu-j+O(1)\qquad(2\le j\le k).
$$
ここで $M'$ が整数である必要はない。$\log M/\log M'=V/\sigma$ が有界なことにより、$1/M$ までの因子を許容できる。除く点は $O(1)$ 個で、そこでは $|S_n|\le1$ を使う。

念のため指数計算を記す。[二重平均の式 (5)](first_lower_ja.md)で $k_0=K$ とし、対数の底を $M'$ に取る。高次項の区間数の対数、および完全なべき和の因子の対数はそれぞれ
$$
 (D_0+o(1))\mu^2,\qquad(D_1+o(1))\mu^2,\quad
 D_0=\frac{(1-dP)^2}{2d},\qquad D_1=A P^2 e^{-1/2-2R}
$$
以下である。前者は $\sum_{K<j\le k}(\mu-dj)_+$ の評価による。後者では [Ford 補題 3.4](https://arxiv.org/pdf/1910.08209#page=20) を用いた[反復の式 (3)](variable_ja.md)について、停止点の下限 $a$ を $e^{-8}$ から $e^{-9}$ に変更する。そこでの $\Psi(a)\ge(9-\log 2)/2-1/4>3.427$ なので $R$ の変更を許せる。他の条件は $a$ が固定正数であり、$n\le RK$、$K\to\infty$ であれば保たれる。係数の対数 $O(K^3\log K)$ は $o(\mu^2m')$ である。

一部のべき和の因子の対数には
$$
 \begin{aligned}
 S&=(UZ-\theta^2 Z^2/2)(1-\exp(-L_0 H/U)),\\
 E&=\frac12\left(\frac{(1-(1-B)H)^2}{1-B}
        +\frac{((1-A)G-1)^2}{1-A}\right),\\
 \log_{M'}\left(|\mathcal B|^{-2s}J_{s,g,h}(\mathcal B)
             \prod_{j=h}^{g} W_j\right)&\le(-BS+E+o(1))\mu^2
 \end{aligned}
$$
を使う。$W_j$ は同じ[二重平均の式 (5)](first_lower_ja.md)の等比級数の上界である。実際、[Ford 補題 4.1](https://arxiv.org/pdf/1910.08209#page=30) を用いた[反復の式 (6)](variable_ja.md)で $r'=h+\lfloor\theta z\rfloor$ を使い、$J/|\mathcal B|^{2s}$ から $(-BS+o(1))\mu^2$ が得られる。$0<\theta<1$、$g\sim G\mu$、$\ell\sim L_0H\mu$、$\chi\to\infty$、$g\chi\log m'=o(m')$ であり、反復中に残る長さの $Y$ を底とした対数は $e^{-L_0 H/U}-o(1)>1/2$ 以上である。同証明の一様な誤差評価がそのまま通る。残る $\prod W_j$ の係数 $E$ は
$$
 \int_H^G \big(Bx-\min(Bx,x-1,1-dx)\big)\,dx=E
$$
から従う。切り替わる二点はともに $(H,G)$ にある。

$2rs/\mu^4\to 2RP^2 L_0 H Z$ なので、各区間で
$$
 |S_n|\le\exp\left((-b+o(1))\frac{(m')^3}{L^2}\right),\qquad
 b=\frac{BS-E-D_0-D_1}{2RP^2 L_0 HZ}.
$$
[有理数による検算](check_dilation.py)で、七区間の全てで $b(u/V)^3>0.003612$ である。$m'/m=\sigma/V\ge u/V$ だから、固定された正の余裕に $o(1)$ を吸収できる。これで (2) が従う。

## 3　正弦の大きさで二つの評価を使い分ける

(1) への反例列を仮定する。[多項式時刻の排除](../waiting/README_ja.md)により $\lambda\to\infty$。$C=0.14128$ と置けば $\lambda\le C\sqrt m$ なので (2) が使える。さらに[先頭二行の必要条件](lower_ja.md)により、ある列 $1\le J<M$ と符号について
$$
 1<2|\mathcal E\, w_n\sin(Jq_n)z_n|,\qquad
 w_n=\sin q_n\pm i\sin(2q_n).
$$
次の量を使う。
$$
 Q=\exp(-0.00762628/C^2),\qquad Q_D=\exp(-0.003612/C^2),\qquad
 W=\lim\mathcal E|w_n|=\frac{\sqrt5+\tfrac12\log(2+\sqrt5)}{\pi}.
$$
$Q$ は [前稿](variable_ja.md)第 3 節の余弦指数和の上界である。

ある固定正整数 $p$ で $\operatorname{dist}(pJ,M\mathbb Z)$ が部分列上で有界なら、[剰余類による分割](clip_ja.md)第 2 節のとおり $n\bmod 2p$ ごとに元の評価を適用する。正弦は各類で変化の緩やかな重みに延長でき、$\mathcal E|w_n|^2=1$、$\mathcal E\sin^2(Jq_n)=1/2$ なので右辺は $\sqrt2 Q+o(1)<1$ となる。

以下、全ての固定 $p\ge1$ でその距離が発散するとする。このとき $s_n=|\sin(Jq_n)|$ とすれば、[同節の式 (3)](clip_ja.md)により任意の連続関数 $f$ について
$$
 \mathcal E |w_n| f(s_n)\ \longrightarrow\
 W\,\langle f\rangle,\qquad
 \langle f\rangle=\frac2\pi\int_0^{\pi/2} f(\sin x)\,dx .
$$
$a=0.047$ とし、$\sin(Jq_n)$ を符号を残して $\min(s_n,a)$ と $(s_n-a)_+$ の二つに分ける。後者に符号を戻した関数は Lipschitz なので、(2) から対応する和の絶対値は
$$
 WQ_D\langle(s-a)_+\rangle+o(1)
$$
以下である。

前者には [同節](clip_ja.md)の短い平行移動の平均を使う。$0\le j\le\sqrt M$ の $jJ/(2M)$ の小数部分を $\lceil M^{1/4}\rceil$ 等分した一区間に最も多く入る添字を取り、その中の一つを全てから引いた集合を $\mathcal H$ とする。$|\mathcal H|\to\infty$、$|h|\le\sqrt M$、$\|hJ/(2M)\|\le M^{-1/4}$ である。符号を戻した $\min(s_n,a)$ も Lipschitz な角度関数なので、$z_n$ を $F_n=|\mathcal H|^{-1}\sum_{h\in\mathcal H}z_{n+h}$ に置き換えても和の誤差は $o(1)$ となる。異なる二つの移動の相関は $2t|\sin(\pi(h-h')/(2M))|$ を時刻とする余弦位相で、時刻の $M$ を底とする対数は $\lambda+O(1)$。従って [前稿](variable_ja.md)の上界から
$$
 \mathcal E |w_n|\,|F_n|^2\le WQ+o(1).
$$
重み $|w_n|$ の Cauchy–Schwarz と二つの部分の和により
$$
 1\le 2W\left(Q_D\langle(s-a)_+\rangle
               +\sqrt{Q\langle\min(s,a)^2\rangle}\right).                 \tag{4}
$$

$0\le x\le 0.05$ で $\sin x\ge0.999x$、$\sin(0.05)>a$ である。従って $(a-\sin x)_+$ の積分を三角形で上から抑えられる。また $[0,a]$ で $\sin x\le x$ を使えば
$$
 \langle(s-a)_+\rangle\le\frac2\pi-a+\frac{a^2}{0.999\pi},\qquad
 \langle\min(s,a)^2\rangle\le a^2-\frac{4a^3}{3\pi}.
$$
これらを代入した (4) の右辺は $0.99999$ 未満である。矛盾により (1) を得る。$\square$

[check_dilation.py](check_dilation.py) は指数関数の Taylor 多項式による下界と Machin の公式による $\pi$ の上下界を使い、比較を有理数で行う。検算の対象は定数とパラメータの大小関係である。漸近評価が有効になる最小の $N$ は求めていない。以上は外部査読前の導出である。

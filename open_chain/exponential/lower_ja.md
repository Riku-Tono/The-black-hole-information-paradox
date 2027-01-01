# 初回時刻の下界　余弦位相の指数和による評価

**定理**　$M=2N+1$、$\log$ は自然対数とする。一様開放鎖

$$
 H_N=\frac12\left(\sum_{j=0}^{N-1}X_j+\sum_{j=0}^{N-2}Z_jZ_{j+1}\right)
$$

について、[前稿](../waiting/README_ja.md)と同じベル対入力、遠端出力と全早期放射を使う。全結果を採用する適応スタビライザー復号と固定 Clifford 復号の最適ベル忠実度の差を $\Delta_N$ とする。十分大きい全ての $N$ で

$$
 \boxed{\quad \Delta_N(t)=0\quad
  \left(0\le t\le\exp\left(\tfrac1{10}(\log M)^{3/2}\right)\right).\quad}
$$

従って $\tau_N=\inf\{t>0:\Delta_N(t)>0\}$ はこの区間の右端以上である。物理時刻の原点を固定した主張であり、初期位相の無作為化は行わない。

証明の鍵は、必要な振幅を先頭二行の**同じ列**で評価し、指数和を定数倍だけでも小さくできれば足りるようにすることである。指数和には [K. Ford, *Vinogradov’s integral and bounds for the Riemann zeta function*](https://arxiv.org/abs/1910.08209) の平均値定理を使う。対数位相を扱う同論文の定理 2 は使わず、余弦位相に合わせて [第 5 節](https://arxiv.org/pdf/1910.08209#page=42)の二重平均の議論を組み直す。

## 1　利得が正になるための必要条件

$K_{j,j+1}=1,\ K_{j+1,j}=-1$、他はゼロの $2N$ 次行列を $K$ とする。$O=e^{tK}$ の先頭二行を $u,v$ とし、列添字は 0 から始める。$m=2N-2$ と置き、

$$
 \begin{gathered}
 a=u_m=v_{m+1},\quad b=u_{m+1},\quad c=v_m,\quad D=a^2-bc,\\
 x_j=a u_j-bv_j,\qquad y_j=c u_j-a v_j\quad (j<m)
 \end{gathered}
$$

とする。[前稿の式 (3)](../waiting/README_ja.md) で固定得点を $H$ と書くと

$$
 \begin{aligned}
 H&=\max\{2|a|+D,\ |b-c|+D,\ |b+c|-D,\
                    \max_{0\le j,k<m,\ j\ne k}(|x_j|+|y_k|)\},\\
 G&=\max_{\sigma=\pm1}\left\{\max(|a+\sigma c|,|b+\sigma a|)
                    +\max_{j<m}|x_j-\sigma y_j|\right\},\\
 \Delta_N&=\tfrac18 [G-2H]_+.
 \end{aligned}
$$

第 2、第 3 候補の平均を取れば $H\ge\max(|b|,|c|)$。また $H\ge 2|a|,\ H\ge |b-c|$ である。実際 $D\ge0$ なら明らかで、$D<0$ なら $bc>a^2$ なので $|b+c|-D$ がどちらも上回る。

$L=|a+\sigma c|$ に対し、$L+|a-\sigma c|=2\max(|a|,|c|)\le2H$ であり、

$$
 L+|b-\sigma a|
 =\max\{|2a+\sigma(c-b)|,|b+c|\}\le 2H .
$$

$L=|b+\sigma a|$ にも $b,c$ を交換すれば同じ二つの上界が成り立つ。従って

$$
 |x_j-\sigma y_j|\le(2H-L)(|u_j|+|v_j|).
$$

これで次の判定が得られる。

$$
 \rho(t)=\max_{0\le j<2N}(|u_j|+|v_j|)\le1
 \quad\Longrightarrow\quad \Delta_N(t)=0 . \tag{1}
$$

## 2　余弦位相と積による平行移動

定理が破れると仮定し、$M\to\infty$ で指定範囲にある正の利得の時刻 $t$ を取る。[前稿の定理 2](../waiting/README_ja.md) により、任意の固定 $p>0$ について最終的には $t>M^p$ である。従って

$$
 \lambda=\log_M t\to\infty,\qquad
 \lambda\le \tfrac1{10}\sqrt{\log M}. \tag{2}
$$

以後この列での評価を行う。$q_n=\pi n/M,\ \mathrm e(z)=\exp(2\pi i z)$ とする。固有ベクトルの成分 $\sqrt{2/M}\,i^j\sin((j+1)q_n)$ を使うと、$\epsilon=\pm1$ に対して

$$
 u_j+\epsilon v_j=\frac{2i^{-j}}M\sum_{n=1}^{M-1}
 w_\epsilon(n)\sin((j+1)q_n)\exp(2it\cos q_n),
 \quad
 w_\epsilon(n)=\sin q_n+\epsilon i\sin(2q_n).
$$

最後の正弦を指数二項に分けた後の位相を
$f_\beta(x)=(t/\pi)\cos(\pi x/M)+\beta x$ と書く。ここで $\beta=\pm(j+1)/(2M)$ であり、以下の評価は全ての実数 $\beta$ に一様である。

正の整数 $X,Y$、空でない集合 $\mathcal B\subseteq\{1,\ldots,Y\}$ を選び、各和を $n\mapsto n+pq$、$1\le p\le X,\ q\in\mathcal B$ で平行移動して平均する。境界の項数は高々 $2XY$、重みの変化は一項あたり高々 $3\pi XY/M$ なので、$1/M$ で正規化した和での誤差は $O(XY/M)$ となる。位相の $k$ 次 Taylor 展開を用い、

$$
 \begin{aligned}
 \alpha_l&=f_\beta^{(l)}(n)/l!,\\
 S(n,\beta)&=\frac{1}{X|\mathcal B|}
 \sum_{p=1}^{X}\sum_{q\in\mathcal B}
 \mathrm e\left(\sum_{l=1}^k\alpha_l p^l q^l\right)
 \end{aligned}
$$

と置く。展開の定数項は絶対値を取ると消える。$u_j,v_j$ は実数なので $|u_j|+|v_j|=\max_{\epsilon=\pm1}|u_j+\epsilon v_j|$ である。さらに $\sum_{n=1}^{M-1}|w_\epsilon(n)|^2=M$ より $\sum_n|w_\epsilon(n)|\le M$。従って Taylor 剰余も含めて

$$
 \rho(t)\le 2\sup_{n,\beta}|S(n,\beta)|
 +O\left(\frac{XY}{M}+
 \frac{t(\pi XY/M)^{k+1}}{(k+1)!}\right). \tag{3}
$$

ここから第 5 節までのパラメータを次のように定める。有限小数は正確な値とする。

$$
 \begin{gathered}
 A=0.19,\quad B=0.16,\quad X=\lfloor M^A\rfloor,\quad
 Y=\lfloor M^B\rfloor,\quad k=\lceil\lambda/0.65\rceil,\\
 h=\lfloor1.18\lambda\rfloor,\qquad g=\lfloor1.24\lambda\rfloor,
 \qquad z=g-h+1,\\
 r=\lceil3.22k^2\rceil,\qquad s=\lfloor hz/3\rfloor,
 \qquad \eta=g^{-3/2},\\
 \mathcal B=\mathcal C(Y,Y^\eta)
 =\{1\le q\le Y:\text{全ての素因数が }(Y^{\eta/2},Y^\eta]\text{ にある}\}.
 \end{gathered}
$$

$1-A-B=0.65$ と $\pi^{k+1}/(k+1)!\le e^\pi$ より (3) の誤差は $O(M^{-0.65})$。また $M$ は奇数なので $1\le n<M$ で $|\cos q_n|,|\sin q_n|\ge 1/M$。従って $2\le l\le k$ で

$$
 |\alpha_l|=\frac{t\pi^{l-1}}{M^l l!}|\cos(q_n+l\pi/2)|,
 \qquad
 \log_M|\alpha_l|=\lambda-l+O(1). \tag{4}
$$

$k\log k=o(\log M)$ を使った。この一様な誤差なら、和を取った後も必要な $\lambda^2$ の主項が残る。

## 3　二回の Hölder 不等式

$J_{s,g,h}(\mathcal B)$ は $\mathcal B^{2s}$ 内で

$$
 \sum_{i=1}^s(q_i^l-q_{s+i}^l)=0\qquad(h\le l\le g)
$$

を満たす組の数とする。$J_{r,k}(X)=J_{r,k,1}(\{1,\ldots,X\})$ とする。$T_l=2rX^l+1$ と置き、$\|\cdot\|$ を最近整数までの距離として

$$
 W_l=\sum_{|d|\le sY^l}\min\left(1,\frac1{2T_l\|\alpha_l d\|}\right)
$$

と書く。距離ゼロの項は 1 である。必要な不等式は

$$
 |S|^{2rs}\le
 X^{-2r}|\mathcal B|^{-2s}J_{r,k}(X)J_{s,g,h}(\mathcal B)
 \prod_{l=1}^k T_l \prod_{l=h}^g W_l . \tag{5}
$$

実際、$q$ について Hölder を使うと $|S|^r$ は $p$ に関する和の絶対値の $r$ 乗の平均を $X^r$ で割ったもの以下になる。各 $q$ の和の $r$ 乗に絶対値 1 の係数 $c_q$ を掛けて絶対値に揃え、$p$ の $r$ 個組のべき和ベクトル $v=(\sum_i p_i^l)_{l=1}^k$ ごとに集める。その個数を $\nu(v)$ とすると

$$
 |S|^r\le\frac1{X^r|\mathcal B|}
 \sum_v\nu(v)|U(v)|,\qquad
 U(v)=\sum_{q\in\mathcal B}c_q\mathrm e\left(\sum_l\alpha_l v_l q^l\right).
$$

$\nu^{1-1/s},\nu^{1/s},|U|$ に指数 $s/(s-1),2s,2s$ で Hölder を使い、
$\sum_v\nu=X^r,\ \sum_v\nu^2=J_{r,k}(X)$ とすれば

$$
 |S|^{2rs}\le X^{-2r}|\mathcal B|^{-2s}J_{r,k}(X)
 \sum_{|v_l|\le rX^l\ \forall l}|U(v)|^{2s}.
$$

この最後の和を展開し、各 $v_l$ について等比級数を足す。$q$ のべき和の差を $d_l$ とすれば絶対値は各座標で高々 $T_l$、$h\le l\le g$ ではさらに $\min(1,1/(2T_l\|\alpha_l d_l\|))$ を掛けられる。$(d_h,\ldots,d_g)$ を指定した組の数は $J_{s,g,h}(\mathcal B)$ 以下である。実際、$s$ 個のべき和の個数関数とその平行移動の内積に Cauchy–Schwarz を使えばよい。これで (5) が従う。

## 4　係数から得る節約と平均値定理の損失

### 4.1　係数の大きさが効く次数

$h\le l\le g$ とし $a_l=|\alpha_l|,\ K_l=sY^l$ と書く。この範囲で (4) より $0<a_l\le1/2$。$a_l d$ に最も近い整数ごとにまとめると、群の数は $O(1+a_lK_l)$ である。各整数の両側で最も近い項は高々 1、それ以降は間隔 $a_l$ 以上なので調和和の評価から

$$
 W_l\ll (1+a_lK_l)\left(1+\frac{\log(2K_l+2)}{a_lT_l}\right).
$$

$W_l\le2K_l+1$ も使う。積の展開において $K_l/T_l=O(1)$ で、対数因子や $r,s$ のべきは $\log_M$ を取ると $O(1)$ に収まる。従って

$$
 \begin{aligned}
 \log_M W_l
 &\le\min\{Bl,\max(0,\lambda-(1-B)l,(1-A)l-\lambda)\}+O(1)\\
 &= Bl-[\min(Bl,l-\lambda,\lambda-(1-A-B)l)]_++O(1).
 \end{aligned}
$$

$x=l/\lambda$ と置く。$[1.18,1.24]$ 上で $\min(Bx,x-1,1-0.65x)$ は非負で、$1/0.84,1/0.81$ の順に式が切り替わる。この区分線形関数を積分して

$$
 \begin{aligned}
 \sum_{l=h}^g\log_M W_l&\le B\sum_{l=h}^g l-I\lambda^2+O(\lambda),\\
 I&=\int_{1.18}^{1.24}\min(0.16x,x-1,1-0.65x)\,dx\\
 &=1.24+1.18-\frac{1.18^2}{2}
 -\frac{0.65\cdot1.24^2}{2}-\frac{1.65}{2\cdot0.81\cdot0.84}
 >0.01155 .
 \end{aligned} \tag{6}
$$

### 4.2　完全なべき和

[Ford の定理 3、式 (1.7)](https://arxiv.org/pdf/1910.08209#page=6) によれば、$k\ge200$ のとき整数 $r_0\le3.21432k^2$ が存在し、

$$
 J_{r_0,k}(X)\le k^{2.3291 k^3}X^{2r_0-k(k+1)/2+0.001 k^2}.
$$

$r\ge r_0$ なので右辺を $X^{2(r-r_0)}$ 倍すれば $J_{r,k}(X)$ の上界になる。これは追加の変数を固定し、第 3 節と同じくべき和の差を指定した組数を差ゼロの組数で抑えることによる。$\log_M\prod_l T_l=\tfrac{k(k+1)}2\log_M X+O(k\log(2r)/\log M)$ であり、$k^3\log k=o(\lambda^2\log M)$ だから

$$
 \log_M\left(X^{-2r} J_{r,k}(X)\prod_{l=1}^k T_l\right)
 \le \frac{0.001 A}{0.65^2}\lambda^2+o(\lambda^2). \tag{7}
$$

### 4.3　一部の次数だけを指定するべき和

[Ford の定理 4](https://arxiv.org/pdf/1910.08209#page=7) で、同論文の $(k,h,t,P,D)$ にここでの $(g,h,z,Y,10)$ を入れる。$z=g-h+1$ は次数の個数である。仮定を確認する。

- $g\to\infty,\ h/g\to1.18/1.24$ より $g\ge60,\ 0.9g\le h\le g-2$。$s=\lfloor hz/3\rfloor$ は $2z\le s\le \lfloor h/2\rfloor z$ を満たす。
- (2) より $\log Y\ge16\lambda^2+o(1)$ であり $10g^2\le15.376\lambda^2$ なので $Y\ge e^{10g^2}$。
- $\eta=g^{-3/2}$ より $2/g^3<\eta\le1/(2g)$ であり、$4\log g/(10g^2\eta)=0.4\log g/\sqrt g$ は十分大きな $g$ で $18/g$ 以上 $0.4$ 以下である。

よって

$$
 \begin{aligned}
 J_{s,g,h}(\mathcal B)&\le \exp(C_*)Y^{2s-\sum_{l=h}^g l+E},\\
 E&=\frac{z(z-1)}2+\frac{\eta s^2}{2z}+hz\exp(-s/(hz)),\\
 C_*&=\frac{s^2}z+\frac{10.5z(\log g)^2}{10g\eta^2}
 -s\left((\eta^{-1}+h)(1-1/h)^{s/z}-h\right)\log(1/(10\eta)).
 \end{aligned}
$$

ここで $|C_*|=O(\lambda^3(\log\lambda)^2+\lambda^{7/2}\log\lambda)=o(\lambda^2\log M)$。また $\eta s^2/z=O(\lambda^{3/2})$ なので

$$
 E=(E_0+o(1))\lambda^2,\qquad
 E_0=\frac{0.06^2}{2}+1.18\cdot0.06\,e^{-1/3}<0.05257 .
$$

正規化には $|\mathcal B|=Y^{1-o(1)}$ が必要である。$R=Y^\eta$ とすると $R\to\infty$。[Ford の補題 2.2](https://arxiv.org/pdf/1910.08209#page=9) に $u=1/\eta,\ \delta=1/10,\ w=\lfloor u/(1-\delta)\rfloor$ を入れると、$u\ge 2-3\delta,\ R\ge6^{1/\delta}$ が最終的に成り立つので

$$
 |\mathcal B|\ge\frac{\delta^w}{(w+1)!}\frac{Y}{\log R}.
$$

$w=O(\lambda^{3/2})=O((\log M)^{3/4})$ ゆえに $\log(Y/|\mathcal B|)=o(\log M)$。これより

$$
 \log_M\left(|\mathcal B|^{-2s} J_{s,g,h}(\mathcal B)\right)
 \le -B\sum_{l=h}^g l+B E_0\lambda^2+o(\lambda^2). \tag{8}
$$

## 5　定数の確認と結論

(5) に (6)〜(8) を代入すると $\sum_{l=h}^g l$ の項が消える。
$r/\lambda^2\to 3.22/0.65^2,\ s/\lambda^2\to1.18\cdot0.06/3$ を使って

$$
 \begin{aligned}
 |S(n,\beta)|&\le M^{(-b_*+o(1))/\lambda^2},\\
 b_*&=\frac{I-0.001 A/0.65^2-BE_0}
 {2(3.22/0.65^2)(1.18\cdot0.06/3)}>0.007 .
 \end{aligned}
$$

実際、$I>0.01155,\ E_0<0.05257$ だけで分子は $0.00268$ より大きく、分母は $0.36$ 未満である。全ての誤差は $n,\beta$ に一様なので、(2), (3) により

$$
 \limsup \rho(t)\le 2e^{-0.7}<1 .
$$

これは (1) と正の利得の仮定に矛盾する。従って定理が成立する。$\square$

この方法の節約は指数で $(\log M)/\lambda^2=(\log M)^3/(\log t)^2$ の大きさである。$\log t$ が $N$ に比例する領域ではこの量がゼロに向かうので、同じ評価だけでは $\tau_N\ge e^{cN}$ を結論できない。

## 補足　完全なべき和のみで得られる下界

第 4.3 節の不完全なべき和の評価を使わなくても、定理の $1/10$ を $1/25$ に替えた下界を得られる。第 2 節の (2) で $\lambda\le\sqrt{\log M}/25$ とし、

$$
 A=B=1/5,\quad X=Y=\lfloor M^{1/5}\rfloor,\quad
 \mathcal B=\{1,\ldots,Y\},\quad
 k=\lceil5\lambda/3\rceil,\quad h=1,\quad g=k,\quad r=s=2k^2
$$

を使う。(3) の誤差は $O(M^{-3/5})$。第 4.1 節の $\log_M W_l$ の評価は $|\alpha_l|\le1/2,\ l\ge2$ でそのまま使える。$l=1$ は自明な上界 $2K_l+1$ で十分であり、$l\ge2,\ |\alpha_l|>1/2$ なら (4) より $l-\lambda\le O(1)$ なのでやはり自明な上界で足りる。従って (6) に対応する積分は

$$
 I'=\int_1^{5/3}\min(x-1,1-3x/5)\,dx=\frac1{12}
$$

となる。$x/5$ は二直線の小さい方以上である。

両方の平均値には [Ford の定理 3 の前半](https://arxiv.org/pdf/1910.08209#page=6) を使う。$k\ge1000$ かつ $2k^2\le (k^2/2)(1/2+\log(3k/8))$ が最終的に成立し、

$$
 J_{2k^2,k}(X)\le\exp(O(k^3\log k))
 X^{4k^2-k(k+1)/2+\delta_k k^2},\qquad
 \delta_k=\tfrac38\exp(-7/2+1.7/k).
$$

(5) に代入すると、第 5 節の $b_*$ に代わる定数は

$$
 b'=\left(\frac1{12}-\frac{10}{9}\cdot\frac38 e^{-7/2}\right)
 \frac{(3/5)^4}{8}>0.00114 .
$$

実際、二つの平均値からの損失は $\log_M$ で $2\delta_k k^2/5+o(\lambda^2)$、左辺のべきは $2rs=8k^4$ である。従って $\limsup\rho(t)\le2e^{-0.00114\cdot25^2}<1$ となり、再び (1) に矛盾する。

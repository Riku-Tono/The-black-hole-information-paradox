# 準指数時間での位相誤差　整数行列の小行列式による下界

[一様開放鎖](README_ja.md)で $M=2N+1$、$\omega_l=2\cos(\pi l/M)$、$1\le l\le N$ とする。時刻 $0$ で全位相を $0$ とし、対数は自然対数とする。

**定理**　奇数 $r$ と実係数 $b_r$ からなる目標を取り、位相誤差を 1 周を単位にして測る。

$$
\theta_l=\sum_r b_r\,2\cos(\pi rl/M),\qquad
\sum_r |b_r|\le C,\qquad
\delta^2=\sum_{l=1}^N\operatorname{dist}
   \left(\frac{t\omega_l-\theta_l}{2\pi},\mathbb Z\right)^2 .
$$

$C$ は固定し、添字と係数は $N$ ごとに選んでよい。$b_r\ne0$ の添字を $M$ を法として符号まで同一視し、$\pm1$ を除く類の数を $s$ とする。

$$
N\to\infty,\qquad L=\log t\to\infty,\qquad L=o(M),\qquad s=o(L)
$$

を満たす任意の列で

$$
\boxed{\displaystyle
 \liminf\frac{\delta^2 L}{M}\ \ge\
 c_*=\max_{x>0}\frac{x}{8}\left(e^{-x}-\frac14\right)
 =0.0224847694\ldots .}
\tag{1}
$$

最大点は $(1-x)e^{-x}=1/4$ の $0<x<1$ にある唯一の解 $x=0.56162158\ldots$ である。$c_*$ は以下の評価でパラメータを最適化した値で、現象自体の最良定数とは限らない。

[高精度の再集束の下界](refocusing_ja.md)は準指数時間に $\liminf\delta^2\ge1/2$ を与えた。(1) では **$\delta^2$ が少なくとも $M/\log t$ の定数倍まで発散する**。例えば $\log t\le M^\nu$、$0<\nu<1$ なら $\delta\ge(\sqrt{c_*}-o(1))M^{(1-\nu)/2}$。二乗平均平方根では

$$
\liminf \sqrt{\log t}\,\frac{\delta}{\sqrt N}
\ \ge\ \sqrt{2c_*}=0.2120602\ldots .
$$

この下界は $\delta/\sqrt N$ に対する正の定数下界には届かない。利得が正となる全ての時刻への適用については第 6 節で述べる。

**項数の制限を緩めた形。**　$\pm1$ 以外のうち任意の $s=o(L)$ 個の類だけを選び、選んだ類と $\pm1$ 以外の全項の係数絶対値和を $C_{\rm tail}$ とする。総和の上限 $C$ は保つ。任意の固定 $a>0$ に対し

$$
\boxed{\displaystyle
 \liminf\left(\sqrt{\frac14+\frac{2aL\delta^2}{M}}
                  +\frac{C_{\rm tail}}{\pi}\right)
 \ge e^{-2/a}.}
\tag{2}
$$

選択も $C_{\rm tail}$ も $N$ に依存してよい。例えば $\limsup C_{\rm tail}<\pi/2$ なら、$a$ を十分大きく固定すれば $\liminf\delta^2L/M>0$ となる。

**項数を制限しない場合。**　第 5 節では、どんな固定 $C$ に対しても、項数によらず

$$
 \liminf \sqrt L\,\frac{\delta}{\sqrt N}
 \ \ge\ \frac{\log 2-1/(2\mathrm e)}{\sqrt{12\mathrm e}}\,
              e^{-\kappa C/2},\qquad \kappa=1.884429\ldots
$$

を示す。ここで $\mathrm e$ は自然対数の底である。係数の上限 $C$ をゆっくり増やす場合も扱う。

## 1　整数行列と階数の下界

$j\in\mathbb Z/M\mathbb Z$ に対し

$$
\begin{aligned}
w_j^{(r)}&=2\cos(2\pi rj/M),&
f_j&=\frac{t w_j^{(1)}-\sum_r b_r w_j^{(r)}}{2\pi},\\
y_j&=\lfloor f_j+1/2\rfloor,& e_j&=f_j-y_j,\qquad
\mathcal R=\sum_j e_j^2 .
\end{aligned}
$$

$j_l=(M+1)l/2\bmod M$ は非零の各対 $\{j,-j\}$ を一度ずつ代表し、$w_{j_l}^{(r)}=(-1)^l\,2\cos(\pi rl/M)$ である。補助座標 $j=0$ も含めて

$$
 |e_j|\le1/2,\qquad \mathcal R=2\delta^2+e_0^2\le2\delta^2+1/4 .
$$

整数行列 $Y=(y_{i+j})_{0\le i,j<M}$ の階数を $B$ とする。$\zeta=e^{2\pi i/M}$ とし、$A_k=\sum_j y_j\zeta^{jk}$ と置く。$Y$ は列を反転すると巡回行列になるから $B=\#\{k:A_k\ne0\}$ である。

以下の有限評価では $t>C+\pi$ とする。$|A_1|\ge M((t-C)/(2\pi)-1/2)>0$ なので、[高精度の再集束の下界の式 (2)](refocusing_ja.md)を使える。この結果は、消えた Fourier 係数に対応する円分多項式の因子が残りの係数の積を押し上げることを使っている。

$$
 M-B\le\sum_{k:A_k\ne0}\log |A_k| .
$$

一方、$|A_{\pm1}|\le M(1/2+(t+C)/(2\pi))$ である。$\pm1$ 以外では目標の項から来る絶対値の和が $MC/\pi$ 以下である。誤差の Fourier 係数の絶対値の和は Parseval と Cauchy–Schwarz により $M\sqrt{\mathcal R}$ 以下。従って $\pm1$ 以外の非零係数について $\log |A_k|\le\log(1+|A_k|)$ を使い、個数が $B$ になるまで $0$ を補って対数の凹性を適用すれば

$$
 M-B\le 2\log\left(M\left(\frac12+\frac{t+C}{2\pi}\right)\right)
 + B\log\left(1+\frac{M}{B}
                    \left(\frac C\pi+\sqrt{\mathcal R}\right)\right).
\tag{3}
$$

**帰結。**　$L\to\infty,\ L=o(M),\ \delta^2L/M=O(1)$ なら

$$
 B/L\longrightarrow\infty . \tag{4}
$$

実際、$B=O(L)$ の部分列があれば $\mathcal R=O(M/L)$ となる。$b\log(1+u/b)$ は $b>0,u\ge0$ で $b$ について単調非減少なので、(3) の右辺は $O(L+\log M+L\log(M/L))=o(M)$ となり、左辺の $M-o(M)$ と矛盾する。単に $B\ge\varphi(M)$ を使うだけでは $\varphi(M)/M$ が小さい場合を処理できない。

## 2　残差の小さい正則な小行列を選ぶ

$0<d\le M$ を実数とし、$p=d/M$ とする。各行を独立に確率 $p$ で選んだ集合を $R$、$Y$ のこれらの行からなる行列を $Y_R$、その階数を $k$ とする。以下の確率は小行列を選ぶためだけに使い、時刻も位相も固定している。

**平均階数。**　$K=\mathbb E k$ とすると

$$
 K_0:=\frac{d}{1+d/B-d/M}\le K\le d . \tag{5}
$$

実際、$P$ を $Y$ の列空間への直交射影とする。列空間は巡回シフト不変だから $P_{ii}=B/M$。$P$ の主小行列 $P[R,R]$ の階数は $k$ である。これは列空間の正規直交基底を並べた行列 $U$ で $P=UU^{\mathsf T}$ と書き、$U$ と $Y$ を同じ行集合に制限しても列空間が等しいことから分かる。$Q=(M/B)P[R,R]$ について

$$
 \mathbb E\operatorname{tr} Q=d,\qquad
 \mathbb E\operatorname{tr}(Q^2)
 =d+p^2(M/B)^2(B-B^2/M)
 =d(1+d/B-d/M).
$$

二つ目の等式は $\sum_{i,j}P_{ij}^2=B$ から対角の寄与を分けたものである。$(\operatorname{tr}Q)^2\le k\operatorname{tr}(Q^2)$ と期待値についての Cauchy–Schwarz から (5) が従う。

**列に掛ける重み。**　$Y_R$ の行空間への直交射影を $P_R$ とし、対角成分を $\ell_j(R)$ と書く。列 $j$ の誤差の二乗和を $X_j(R)=\sum_{i\in R}e_{i+j}^2$ と置く。鍵となる評価は

$$
 \mathbb E\sum_j \ell_j(R)X_j(R)
 \le K\big(p\mathcal R+(1-p)/4\big)
 \le K V,\qquad V=\frac14+\frac{2d\delta^2}{M} . \tag{6}
$$

行が一つ増えると行空間が広がるので、$\Delta_i\ell_j=\ell_j(R\cup\{i\})-\ell_j(R\setminus\{i\})\ge0$ である。また $\sum_j\ell_j(R)=k$ より $\sum_j\Delta_i\ell_j=\Delta_i k$。$i$ 以外の選択を固定して $i$ を選ぶかどうかで平均すると

$$
 \mathbb E[\mathbf1_{i\in R}\ell_j(R)]
 =p\,\mathbb E\ell_j(R)+p(1-p)\mathbb E\Delta_i\ell_j .
$$

$e_{i+j}^2$ を掛けて $i,j$ で和を取る。第一項は $p\mathcal R K$ である。第二項には $e_{i+j}^2\le1/4$ と

$$
 p\sum_i\mathbb E\Delta_i k
 =\mathbb E\sum_{i\in R}
 \big(\operatorname{rank}Y_R-\operatorname{rank}Y_{R\setminus\{i\}}\big)
 \le K
$$

を使う。取り除くと階数が下がる行は全ての行基底に含まれるので、その個数は高々 $k$ である。これで (6) が示された。行の選択と列の重みの間の依存が $(1-p)/4$ に収まる。

**独立な列と行を選ぶ。**　$X_j(R)$ の小さい順に列を見て、既に選んだ列から独立なものを採る。こうして得る $k$ 列の集合 $J$ は

$$
 \sum_{j\in J}X_j(R)\le\sum_j\ell_j(R)X_j(R)
$$

を満たす。実際、この順序の任意の先頭部分 $S$ において、選ばれた列数は $Y_R$ の $S$ への列制限の階数に等しい。これは $P_R[S,S]$ の階数でもあり、同じ行空間の正規直交基底を使えば確認できる。$P_R[S,S]$ の固有値は $[0,1]$ にあるから、この階数は $\sum_{j\in S}\ell_j(R)$ 以上である。全体では両者とも $k$ となるので、部分和分で所望の不等式を得る。

最後に $R$ から $k$ 行の集合 $I$ を選んで $Y[I,J]$ を正則にする。$E=(e_{i+j})_{i\in I,j\in J}$、$X=\|E\|_{\rm F}^2$ とすると

$$
 |\det Y[I,J]|\ge1,\qquad
 \mathbb E X\le K V . \tag{7}
$$

行列式の下界は整数性による。$k=0$ のときは空行列の行列式を $1$、$X=0$ とする。同点の場合も含め、各 $R$ で選び方は一つ固定すればよい。

## 3　有限の $M,t$ で成り立つ不等式

第 2 節の $d,p,K_0,V$ を用いる。第 1 節の $t>C+\pi$ と合わせて $K_0>m:=2+2s$ を仮定する。$s$ と $C_{\rm tail}$ は (2) のように任意の類の選択から定める。次を置く。

$$
\begin{aligned}
 H&=\frac12+\frac{t+C}{\pi},\\
 D&=2\log(1+dH)
 +2s\log\left(1+\frac{d}{2s}
                 \left(\frac C\pi+\sqrt V\right)\right).
\end{aligned}
$$

$s=0$ なら第二項を $0$ とする。このとき

$$
\boxed{\displaystyle
 \sqrt V+\frac{C_{\rm tail}}{\pi}
 \ \ge\
 \left(1-\frac m{K_0}\right)
 \exp\!\left(-\frac{D}{K_0-m}\right) .}
\tag{8}
$$

$K_0$ を求める際は、(3) から得た $B$ の下界を代入してもよい。その場合にも代入後の $K_0>m$ を仮定する。

**証明。**　$Y[I,J]=(f_{i+j})_{i\in I,j\in J}-E$ の特異値を大きい順に $\sigma_i$ と書く。各余弦の行列 $(w_{i+j}^{(r)})$ は二つの複素指数関数の外積の和である。従って階数は高々 $2$、特異値の和である核ノルムは高々 $2k$ となる。これは各外積の二つのベクトルの長さがともに $\sqrt k$ だからである。誤差の核ノルムは Cauchy–Schwarz で $\sqrt{kX}$ 以下となる。

階数 $h$ 以下の行列を足すと、第 $i+h$ 特異値は元の第 $i$ 特異値以下となる。特異値の最小最大原理で、元の第 $i$ 特異値を与える余次元 $i-1$ の部分空間と足す行列の核との共通部分を取ればよい。時刻の項と $\pm1$ の類を合わせた行列は階数 $2$ 以下である。選んだ $s$ 類まで合わせても階数は $m$ 以下である。以上と成分の上界から

$$
 \sigma_1\le kH\quad(k>0),\qquad
 \sum_{i>2}\sigma_i\le kC/\pi+\sqrt{kX},\qquad
 \sum_{i>m}\sigma_i\le kC_{\rm tail}/\pi+\sqrt{kX}.
$$

(7) と Cauchy–Schwarz により $\mathbb E\sqrt{kX}\le K\sqrt V$。ここで $0\le\mathbb E\log|\det Y[I,J]|=\mathbb E\sum_i\log\sigma_i$ を三つに分ける。

- 最初の二つまでの寄与は $2\mathbb E\log(1+kH)\le 2\log(1+dH)$ 以下である。
- $3\le i\le m$ では $\log\sigma_i\le\log(1+\sigma_i)$ を使い、足りない特異値を $0$ で補って $2s$ 個にする。対数の凹性と $K\le d$ から、期待値は $D$ の第二項以下である。
- $i>m$ の個数の期待値を $U_0=\mathbb E(k-m)_+$ とする。$U_0\ge K-m>0$ なので、各 $R$ と $m<i\le k$ の対に確率 $\Pr(R)/U_0$ を与えられる。この確率で対数の凹性を使うと、最後の寄与は $U_0\log(K(\sqrt V+C_{\rm tail}/\pi)/U_0)$ 以下である。

従って

$$
 \sqrt V+C_{\rm tail}/\pi
 \ \ge\ (U_0/K)\exp(-D/U_0).
$$

$U_0/K\ge1-m/K_0$、$U_0\ge K_0-m$ より (8) を得る。$\square$

## 4　準指数時間への帰結

(2) を示すには、左辺の括弧内が有界な部分列を考えればよい。$\delta^2L/M=O(1)$ なので (4) が使える。$d=aL$ と置けば

$$
 K_0/d\to1,\qquad m=o(d),\qquad D=2L+o(L).
$$

最後の式では $V=O(1)$ と $s\log(1+d/s)=o(d)$ を使った。よって (8) の右辺は $e^{-2/a}$ に収束する。これで (2) が示された。

$C_{\rm tail}=0$ なら、両辺の二乗から

$$
 \liminf\frac{\delta^2L}{M}\ge
 \frac{e^{-4/a}-1/4}{2a}.
$$

任意の固定 $a>0$ について成立するので、$x=4/a$ を使って最大化すると (1) が従う。$\square$

**係数の上限を動かす場合。**　固定 $A\ge0$ に対し $C=O(L^A)$ まで許しても、$s=o(L/\log L)$ なら (1), (2) は成り立つ。実際、(2) の左辺が有界な部分列では $C_{\rm tail}=O(1)$ である。(3) の導出において、$\pm1$ とは別に選んだ高々 $2s$ 個の周波数の対数和を $2s\log(M(1+C/\pi))$ で上から抑える。そこには時刻の項がなく、丸めの誤差は各 Fourier 係数で高々 $M/2$ だからである。残りについて (3) の最後の項で $C$ を $C_{\rm tail}$ に替えられる。追加した上界は $O(s\log M)=o(M)$ である。ここでは $L/\log L\le M/\log M$ を使った。よって (4) は保たれる。有限評価 (8) はそのまま有効であり、$D$ の第二項は $O(s\log L)=o(L)$ なので結論は変わらない。

**位相の Fourier 係数への応用。**　$t w_j^{(1)}/(2\pi)$ を $1$ を法として $[-1/2,1/2)$ に取った値を $v_j$ とし、$a_k=M^{-1}\sum_j v_j\zeta^{jk}$ と置く。$v_j$ は偶対称で $a_k$ は実数、$\sum_k|a_k|^2\le1/4$ である。$\pm1$ と、ほかに任意の $s=o(L/\log L)$ 個の符号まで同一視した類を合わせた周波数集合を $S$ とすると

$$
 \liminf L\sum_{k\notin S}|a_k|^2\ \ge\ 2c_* . \tag{9}
$$

実際、$S$ の各非零対 $\{k,-k\}$ に奇数 $r\equiv k\bmod M$ を対応させ、$b_r=2\pi a_k$ とする。$0\in S$ なら $b_M=\pi a_0$ も加える。係数絶対値和は Cauchy–Schwarz により $O(\sqrt{s+1})$。この目標は $v$ の $S$ への Fourier 射影を物理位相に戻したものである。非零対から一つずつ取ることと Parseval の等式から、$\delta^2\le(M/2)\sum_{k\notin S}|a_k|^2$。従って (1) と直前の拡張から (9) を得る。$S$ は係数を見て絶対値が大きい順に選んでもよい。

## 5　項数に依存しない下界

ここでは $L=\log t\to\infty$、$L=o(M)$ とし、$s$ の制限を外す。$C$ を固定する場合を含め、

$$
 0\le C\le \tfrac12\log(M/L),\qquad t>C+\pi
$$

を最終的に満たす可変の上限を許す。次の定数を使う。

$$
\begin{aligned}
 D_0&=\log 2-\frac1{2\mathrm e},\\
 H_*&=\frac{9}{\mathrm e\pi^2}
      +\frac13\log(1+6/\pi)
      +\frac2\pi\log(1+\pi/6),\qquad
 \kappa=\frac{H_*}{D_0}=1.884429\ldots <2 .
\end{aligned}
$$

このとき

$$
\boxed{\displaystyle
 \liminf e^{\kappa C/2}\sqrt L\,\frac{\delta}{\sqrt N}
 \ \ge\ \frac{D_0}{\sqrt{12\mathrm e}}=0.089157\ldots .}
\tag{10}
$$

証明の要点は、各 $d$ で絶対値が $6/d$ 以上の係数を行列式に直接入れ、小さい係数は位相誤差に含めることにある。$d$ を変えて評価を積分すると、各係数の損失がその絶対値の定数倍に収まる。

### 5.1　階数 1 の行列を足す費用

正方複素行列 $Z$ と同じ大きさの階数 1 以下の行列 $T_j$ に対して

$$
 \log\left|\det\left(Z+\sum_j T_j\right)\right|
 \le\sum_i\log\max(1,\sigma_i(Z))+\sum_j\log(1+\|T_j\|) . \tag{11}
$$

$\|\cdot\|$ は作用素ノルムである。実際、特異値分解 $Z=U\Sigma V^*$ で $G=U\max(I,\Sigma)U^*$ と置く。対角成分ごとの最大を使った。$Z=GQ$ と書けて $\|Q\|,\|G^{-1}\|\le1$ である。階数 1 以下の $T$ を足すと $Z+T=G(Q+G^{-1}T)$。括弧内の第 1 特異値は $1+\|T\|$ 以下、第 2 以降は第 3 節の最小最大原理により $1$ 以下である。従って括弧内を同様に分解すれば、新しい左因子の行列式は絶対値で高々 $1+\|T\|$ で、逆のノルムも $1$ 以下である。左因子を掛け合わせて繰り返すと (11) を得る。

まず任意の目標に対し、第 2 節で選んだ小行列の $2$ 倍に (11) を適用する。$Z=-2E$ とし、各余弦を二つの階数 1 の行列に分ける。$\log\max(1,2x)\le (2/\mathrm e)x^2$ は $x\ge0$ で成立する。従って (7) から

$$
 k\log 2\le \frac2{\mathrm e}X+
      2\log(1+kt/\pi)+2\sum_r\log(1+k|b_r|/\pi).
$$

期待値を取り、対数の凹性と $K_0\le K\le d$ を使い、$K$ で割る。(6) の $1/4$ の寄与を左辺に移すと

$$
 D_0\le \frac4{\mathrm e}\frac{d\delta^2}{M}
   +\frac2{K_0}\left(\log(1+dt/\pi)+\sum_r\log(1+d|b_r|/\pi)\right).
\tag{12}
$$

### 5.2　各 $d$ で目標を切り分ける

符号まで同じ剰余類の係数は先にまとめる。$r\equiv0\bmod M$ の類の係数は $b_M$ とし、$\pi$ を法として $|b_M|\le\pi/2$ に取る。この変更は物理位相に $2\pi$ の整数倍しか加えず、係数の絶対値和を増やさない。

$r\not\equiv0\bmod M$ の類のうち $|b_r|<6/d$ の項を除いた目標を作り、この目標に対し整数への丸めをやり直す。新しい誤差を $\delta_d$ とする。非零の異なる類の巡回余弦は直交し、各二乗ノルムは $2M$ である。物理位相では非零対から一つずつを取り、さらに $2\pi$ で割る。従って

$$
 \frac{\delta_d}{\sqrt M}
 \le\frac{\delta}{\sqrt M}
       +\frac1{2\pi}\left(\sum_{0<|b_r|<6/d,\ r\ne M}|b_r|^2\right)^{1/2}.
$$

以下、和の添字 $r$ は非零類について一つずつ取る。$(u+v)^2\le3u^2+(3/2)v^2$ により

$$
 \frac4{\mathrm e}\frac{d\delta_d^2}{M}
 \le \frac{12}{\mathrm e}\frac{d\delta^2}{M}
     +\frac{3d}{2\mathrm e\pi^2}\sum_{|b_r|<6/d}|b_r|^2 . \tag{13}
$$

$u=M/L$ と書き、$d$ を次の範囲で動かす。

$$
 a=\frac2{D_0},\qquad d_-=aL,\qquad
 d_+=aL\exp(2+\kappa C),\qquad d_-\le d\le d_+ .
$$

仮定から $d_+/M=O(u^{\kappa/2-1})=o(1)$。以下、(10) 左辺の $\liminf$ の中が有界な部分列を考えれば十分なので、$d_+\delta^2/M=O(1)$ とする。

丸め直した各整数行列に対し (3) を使う。$\sum_{|b_r|<6/d}|b_r|^2\le6C/d$ と (13) より $\mathcal R_d\le2\delta_d^2+1/4=O(u(1+\log u))$ である。このとき各階数 $B_d$ は一様に $M/(10\log u)$ 以上となる。実際、これ以下なら (3) の最後の項に $M/(10\log u)$ を入れて上から評価でき、その値は $(1/20+o(1))M$ 以下である。最初の項は $o(M)$ で、左辺の $M-o(M)$ と矛盾する。従って (12) に現れる $K_0=K_0(d)$ について

$$
 1\le d/K_0\le 1+O(u^{\kappa/2-1}\log u)
              =1+o(1/(1+C)) \tag{14}
$$

が一様に成立する。

### 5.3　対数目盛での積分

各 $d$ の丸め直した目標について (12) を使い、$z=\log d$ と置いて $\log d_-$ から $\log d_+$ まで $\mathrm d z$ で積分する。左辺の積分は $D_0(2+\kappa C)$ である。(13) 右辺の第一項の積分は $(12/\mathrm e)d_+\delta^2/M$ 以下。第二項で各非零係数の寄与は高々

$$
 \frac{3|b_r|^2}{2\mathrm e\pi^2}
       \int_0^{6/|b_r|}\mathrm d v
 =\frac9{\mathrm e\pi^2}|b_r| .
$$

次に (12) の $2/K_0$ を (14) により一旦 $2/d$ として計算する。時刻の項と $b_M$ の項の積分は、高々

$$
 2\int_{d_-}^{\infty}\frac{L+\log(1+v/\pi)+\log(1+v/2)}{v^2}\,\mathrm d v
 =\frac2a+o(1).
$$

残る各係数は $d|b_r|\ge6$ のときだけ現れる。$v=d|b_r|$ と置き、部分積分すると、その寄与は高々

$$
 2|b_r|\int_6^\infty \frac{\log(1+v/\pi)}{v^2}\,\mathrm d v
 =|b_r|\left(\frac13\log(1+6/\pi)
                  +\frac2\pi\log(1+\pi/6)\right).
$$

これらの積分は合わせて $O(1+C)$ なので、(14) により $2/K_0$ を戻す費用は $o(1)$ である。以上を足して

$$
 D_0(2+\kappa C)
 \le \frac{12}{\mathrm e}\frac{d_+\delta^2}{M}
       +H_* C+\frac2a+o(1).
$$

$D_0\kappa=H_*$、$2/a=D_0$ なので

$$
 \liminf e^{\kappa C}\frac{L\delta^2}{M}
 \ \ge\ \frac{D_0^2}{24\mathrm e}.
$$

$M/N\to2$ から (10) が従う。$\square$

### 5.4　位相の Fourier 係数の絶対値和

(9) と同じく、周単位の主値位相の Fourier 係数を $a_k$、$\pm1$ と他の $s=o(L/\log L)$ 個の類を合わせた集合を $S$ とする。このとき十分大きい $N$ で

$$
 \boxed{\displaystyle
 \pi\sum_{k\notin S}|a_k|>\frac12\log(M/L) .} \tag{15}
$$

実際、(9) の目標を全類で作れば $\delta=0$ である。各非零対の係数は $b_r=2\pi a_k$、零類は $b_M=\pi a_0$ なので、$S$ の外に対応する係数絶対値和はちょうど $C'=\pi\sum_{k\notin S}|a_k|$。さらに全ての係数は絶対値で $\pi$ 以下である。

$C'\le\frac12\log(M/L)$ となる部分列があると仮定する。第 5.2、5.3 節で $C$ を $C'$ に替え、$S$ の項は大きさにかかわらず常に目標に残す。これが許されることを確認する。

- $\pm1$ で効く目標係数は $|b_1|\le\pi$ なので $t>2\pi$ で $A_1\ne0$ となる。(3) の最初の項は $C$ を $\pi$ に替えられる。第 4 節の可変上限の場合と同様に、$S$ の他の周波数を $O(s\log M)=o(M)$ で別に評価し、(3) の最後の項では $C'$ を使えば (14) が保たれる。
- (12) における $S$ の全目標項を $2/K_0$ から $2/d$ に替えて積分した寄与は、高々 $2(s+1)\int_{d_-}^\infty v^{-2}\log(1+v)\,\mathrm d v=O((s+1)\log L/L)=o(1)$。残りの係数に対する (13) と積分の評価は変わらない。

従って $\delta=0$ にもかかわらず $D_0(2+\kappa C')\le H_*C'+2/a+o(1)$ となる。これは $D_0>0$ と矛盾し、(15) が従う。

## 6　初回時刻に対する意味

仮に $\log\tau_N/N\to0$ の部分列があれば、[既知の初回下界](first_lower_ja.md)から $\tau_N\to\infty$ である。従ってその部分列で (1) が $t=\tau_N$ に適用できる。境界の直後で利得が正となる時刻を $t\in(\tau_N,\tau_N+1)$ に選んでも同じ結論である。対象には $\theta=0$ の再帰と、[上界の証明](sharper_ja.md)の六項目標が含まれる。

ただし、例えば $\delta/\sqrt N$ が小さな正定数である近似は (1) と両立する。さらに [高精度の再集束の下界の第 5 節](refocusing_ja.md) では、係数絶対値和が有界な全目標から離れた実時刻にも正の利得が生じることを示している。従って、(1) だけから時刻 $0$ を起点とする $\tau_N$ の指数下界は結論できない。

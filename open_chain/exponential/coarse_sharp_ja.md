# 粗い位相一致の限界　正の利得を保ったまま目標から離す

[本稿](coarse_ja.md)の $J=2$ の変分値を $D_*$ と書く。ここでは**周単位の距離の二乗平均**を用いる。$M=2N+1$、$q_l=\pi l/M$、$\omega_l=2\cos q_l$ とし、

$$
 d_N^2(x,\theta)=\frac1N\sum_{l=1}^N
 \operatorname{dist}\!\left(\frac{x_l-\theta_l}{2\pi},\mathbb Z\right)^2,
 \qquad
 \mathcal T_M(C)=
 \left\{\left(\sum_{r\ {\rm odd}}2b_r\cos(rq_l)\right)_{l=1}^N:
              \sum_r|b_r|\le C,\ b_r\in\mathbb R\right\}.
$$

**定理**　$M$ を奇素数に沿って無限大にし、$0\le C_M=o(\sqrt M)$ とする。任意の $\eta>0$ について、十分大きい全てのこのような $M$ と任意の $t_0\ge0$ に対し、次の二条件を同時に満たす実時刻 $t>t_0$ が存在する。

$$
 \boxed{\quad \Delta_N(t)>0,\qquad
 \inf_{\theta\in\mathcal T_M(C_M)}d_N^2(t\omega,\theta)\ge D_*-\eta .\quad}
 \tag{1}
$$

目標の項数は制限しない。特に、正の利得だけを条件として全ての鎖長に通用する距離上界を求める場合、固定した係数予算をどれだけ大きくしても、$D_*$ より小さい定数を一様には保証できない。ここで取る時刻の大きさには上限を設けていない。初回時刻 $\tau_N$ に至る軌道だけを対象にした改善の可能性は残る。

## 1　角度の分布と平均の向き

$\langle\cdot\rangle$ は $0\le q\le\pi/2$ 上の一様平均を表す。本稿の記号を次のように使う。

$$
\begin{gathered}
 B(q)=\sqrt{1+4\cos^2q},\qquad F(q)=2\sin(2q)\sin q\,B(q),\\
 m(a)=a-\frac{\sin(\pi a)}{\pi},\qquad V(a)=\frac{1-a^3}{12},\\
 s(q)\in\mathop{\rm arg\,max}_{0\le a\le1}
      \{V(a)+\lambda_* F(q)m(a)\},\qquad
 \langle Fm(s)\rangle=1,\qquad D_*=\langle V(s)\rangle .
\end{gathered}
$$

具体的に $\lambda_* F(q)\le1/(2\pi^2)$ では $s=0$、$\lambda_* F(q)\ge1/8$ では $s=1$、間では $s^2/4=\lambda_*F(q)(1-\cos(\pi s))$ の内部解である。$a^2/(4(1-\cos(\pi a)))$ は $0<a<1$ で狭義増加するので $s$ は連続になる。

角度はラジアンで表し、$\ell(y)=\operatorname{dist}(y/(2\pi),\mathbb Z)^2$ とする。$0\le a\le1$ に対し、$[-\pi,\pi]$ 上の一様分布から $[-\pi a,\pi a]$ にある質量を全て $0$ に移した確率分布を $\nu_a$ とする。$Z\sim\nu_a$ なら

$$
 \mathbb E e^{iZ}=m(a),\qquad
 \min_b \mathbb E \ell(Z-b)=\mathbb E \ell(Z)=V(a).               \tag{2}
$$

第一式と $b=0$ での値は積分で分かる。任意の $b$ に対して、$-b$ を絶対値が $\pi$ 以下の代表に取り直すと、$\ell(y-b)$ はその代表に $y$ を加えて二乗し $4\pi^2$ で割った値以下になる。これを $[-\pi a,\pi a]$ で積分して $2\pi$ で割ると $a\ell(b)+a^3/12$ 以下である。一様分布からの変化を引き算すれば $\mathbb E \ell(Z-b)\ge 1/12-a^3/12$ を得る。

中心角 $\psi(q)$ を

$$
 e^{i\psi(q)}=\frac{-2\cos q+i}{B(q)}
$$

で指定し、まず各位相を $x_l=\psi(q_l)+Z_l$、$Z_l\sim\nu_{s(q_l)}$ とする。この向きで大きくなるのは先頭二行の $u_1-v_1$ である。最終的には第 3 節でこの分布を少し変える。

## 2　固定復号の全ての列を抑える

任意の位相 $x$ に対して、$e^{tK}$ の固有位相 $t\omega_l$ を $x_l$ に置き換え、残りを共役にした伝播行列を考える。ここでの行列 $K$ は[待ち時間の証明](../waiting/README_ja.md)の実反対称行列である。以下、先頭二行を $u,v$、その平均を $U,V_{\rm row}$ と書き、平均した行 $U-V_{\rm row}/2$ を $Y$ とする。スカラー関数 $V(a)$ と区別するために行には添字を付けた。

位相の複素平均 $z_l=\mathbb E e^{ix_l}$ によって

$$
\begin{aligned}
 U_j&=\frac4M\sum_{l=1}^N\sin q_l\sin((j+1)q_l)
                       \operatorname{Re}(i^{-j}z_l),\\
 (V_{\rm row})_j&=\frac4M\sum_{l=1}^N\sin(2q_l)\sin((j+1)q_l)
                       \operatorname{Re}(i^{1-j}z_l).
\end{aligned}                                                       \tag{3}
$$

これは[固有ベクトル展開](../all_lengths/README_ja.md)で共役な項をまとめた式である。第 1 節の分布なら $z_l=m(s(q_l))e^{i\psi(q_l)}$ となる。(3) に代入し、$4N/M\to2$ を使うと

$$
 U_1=-U_0\to P=\left\langle\frac{F m(s)}{B^2}\right\rangle,\qquad
 U_1-(V_{\rm row})_1\to\langle Fm(s)\rangle=1,\qquad
 Y_1\to\frac{1+P}{2}.
$$

また、固有ベクトル行列のユニタリ性から

$$
\begin{aligned}
 \|U\|_2^2
 &=\frac4M\sum_{l=1}^N\sin^2 q_l\,|z_l|^2
 \ \longrightarrow\ R=\langle 2\sin^2q\,m(s)^2\rangle,\\
 \|Y\|_2^2
 &=\frac4M\sum_{l=1}^N(\sin^2 q_l+\tfrac14\sin^2(2q_l))|z_l|^2
 \ \longrightarrow\ S=\langle 2\sin^2q(1+\cos^2q)\,m(s)^2\rangle .
\end{aligned}                                                       \tag{4}
$$

$Y$ の二乗ノルムでは、行 0 と行 1 に由来する係数の位相が $\pi/2$ ずれているので交差項が消える。[本稿の数値積分の検算](check_coarse.py)から、次の緩めた範囲を使う。

$$
 .38<P<.40,\qquad R<.48,\qquad S<.66.                              \tag{5}
$$

$U$ の添字 $0,1$ 以外の各成分の絶対値は $\sqrt{.48-2(.38)^2}+o(1)<.44$ で抑えられ、$Y$ の添字 $1$ 以外は $\sqrt{.66-(.69)^2}+o(1)<.44$ で抑えられる。従って

$$
 \limsup_{M\to\infty}\max_j|U_j|\le.44,\qquad
 \limsup_{M\to\infty}\max_j|Y_j|\le.70.                             \tag{6}
$$

この評価は列数が増えても同時に成り立つ。特に $\max_{i\ne j}(|U_i|/2+|Y_j|)$ の上極限は $.92$ 以下であり、後で端の振幅を調整する余裕がある。

## 3　利得を正にする二つの調整

以下 $m_0=M-3$ を遠端の最初の列番号とする。最初に、小さな定数 $\alpha>0$ を固定し、各 $l$ で確率 $\alpha$ だけ位相を $\psi(q_l)$ そのものにする。複素平均は

$$
 z_l^{(\alpha)}=[(1-\alpha)m(s(q_l))+\alpha] e^{i\psi(q_l)} .
$$

この分布での $U_1-(V_{\rm row})_1$ は $1+\alpha c$ に収束する。ここで

$$
 c=\langle F(1-m(s))\rangle>0
$$

であり、$q=0$ のすぐ右に $s=0,\ F>0$ の区間があることを使った。端の $U_{m_0-1},U_{m_0},U_{m_0+1}$ はいずれも $o(1)$ である。実際、対応する正弦は $(-1)^{l+1}\sin(kq_l)$、$k=3,2,1$ であり、連続関数に交代符号を掛けた和を $M$ で割れば、隣接二項を組にして一様連続性を使える。$i^{-j}$ の符号や偶奇が $M$ とともに変わっても評価は変わらない。$(V_{\rm row})_{m_0}$ も同じ理由で $o(1)$ である。

次に、$\beta=\alpha^2$ とし、今の分布を確率 $\beta$ で別の分布に置き換える。この別の分布での先頭行の平均を

$$
 W_{m_0}=\tfrac18,\qquad W_{m_0-1}=\tfrac14,\qquad
 W_j=0\quad(j\notin\{m_0,m_0-1\})
$$

としたい。各位相の複素平均を

$$
 z_l^W=\sum_j i^j W_j\,\frac{\sin((j+1)q_l)}{\sin q_l}
$$

とすればよい。実際、固有ベクトルを右から掛けたときに行 $W$ が与える成分は、同じ固有ベクトルの先頭成分の $z_l^W$ 倍であり、共役な列でも対応する等式が成り立つ。従って平均した伝播行列の先頭行は $W$ になる。$|\sin(kq)|\le k\sin q$ と上の折り返しから $|z_l^W|\le 2/8+3/4=1$ なので、この平均は単位円上の二点の混合で実現できる。第 2 行の平均は $W_{j-1}-W_{j+1}$ である。これは伝播行列と実反対称行列 $K$ が可換なことから従う。

最終的な分布は各 $l$ で独立に選ぶ。以後 $U',V'_{\rm row}$ をこの分布での平均行とする。$h_0=\beta/4$ と置くと

$$
\begin{aligned}
 U'_{m_0}&=h_0/2+o(1),&
 U'_{m_0+1}&=o(1),&
 (V'_{\rm row})_{m_0}&=h_0+o(1),\\
 U'_1-(V'_{\rm row})_1&=(1-\beta)(1+\alpha c)+o(1).
\end{aligned}                                                       \tag{7}
$$

各成分の絶対値は 1 以下なので、二度の分布の変更による各平均成分の変化は高々 $2(\alpha+\beta)$ である。(6) の右辺には一様に $O(\alpha+\beta)$ が加わるだけである。

ここで、実現した二行 $u,v$ が $U',V'_{\rm row}$ に成分ごとに一様に $o(1)$ 以内で近い場合を考える。[待ち時間の比較式 (3)](../waiting/README_ja.md)に合わせ

$$
\begin{gathered}
 a=u_{m_0},\quad b=u_{m_0+1},\quad c_0=v_{m_0},\quad D=a^2-bc_0,\\
 x_j^{\rm sc}=a u_j-b v_j,\qquad y_j^{\rm sc}=c_0u_j-a v_j
 \quad (j<m_0)
\end{gathered}
$$

と書く。以下の $o(1)$ は $\alpha$ を固定して $M\to\infty$ としたものである。(7) により $D/h_0=h_0/4+o(1)$、また

$$
 x_j^{\rm sc}/h_0=u_j/2+o(1),\qquad
 y_j^{\rm sc}/h_0=u_j-v_j/2+o(1)
$$

が全ての $j<m_0$ で一様に成り立つ。従って十分小さい $\alpha$ で、固定得点の異なる二列を使う候補は $h_0$ で割ると $.92+O(\alpha+\beta)+o(1)<1$ となる。残り三候補 $2|a|+D,\ |b-c_0|+D,\ |b+c_0|-D$ の最大値から、固定最適得点 $H$ は

$$
 H/h_0=1+h_0/4+o(1).
$$

一方、適応側の二倍得点 $G$ には、列 $1$ での候補がある。

$$
\begin{aligned}
 G/h_0
 &\ge \frac{|a+c_0|+|x_1^{\rm sc}-y_1^{\rm sc}|}{h_0}\\
 &=\frac32+\frac12(1-\beta)(1+\alpha c)+o(1),\\
 (G-2H)/h_0
 &\ge\frac12\{\alpha c-\beta(1+\alpha c)-h_0\}+o(1).
\end{aligned}                                                       \tag{8}
$$

中括弧は $\beta=\alpha^2,\ h_0=\alpha^2/4,\ c>0$ から十分小さい $\alpha>0$ で正となる。これで $\Delta_N=[G-2H]_+/8>0$ である。

## 4　全目標から同時に離す

第 3 節の独立な位相で、$u,v$ が平均に近いことと、距離の二乗平均が大きいことを同時に実現する。まず (3) の各成分は $N$ 個の独立な実確率変数の和であり、各項の絶対値は $4/M$ 以下である。従って全成分の誤差が $M^{-1/4}$ 以下になる確率は $1-o(1)$ である。ここで使う集中評価は、独立な $|X_i|\le L$ に対して

$$
 \Pr\!\left(\left|N^{-1}\sum_i (X_i-\mathbb E X_i)\right|\ge u\right)
 \le 2\exp(-Nu^2/(8L^2)).
$$

実際、独立コピー $X_i'$ と Jensen の不等式を使うと中心化した項の指数モーメントは $\mathbb E\cosh(\lambda(X_i-X_i'))\le \exp(2L^2\lambda^2)$ 以下となる。積を取り指数型 Markov 不等式を使えばよい。行に対しては各項を $N$ 倍して適用し、$2(M-1)$ 個の確率を足した。

一方、どの固定した $\theta$ に対しても、(2) と変更後にも残る元の分布の割合から

$$
 \mathbb E d_N^2(x,\theta)\ge
 (1-\beta)(1-\alpha)\,\frac1N\sum_{l=1}^N V(s(q_l))
 =(1-\beta)(1-\alpha)D_*+o(1).                                      \tag{9}
$$

右辺の誤差は目標によらない。$\ell$ は $0$ 以上 $1/4$ 以下なので、任意の固定 $\epsilon>0$ に対し $d_N^2(x,\theta)$ が期待値を $\epsilon$ 以上下回る確率は $\exp(-\Omega_\epsilon(N))$ 以下である。

**目標の被覆。**　奇数の添字を $M$ を法として符号まで同一視すると、列数は高々 $M$ になる。列を並べた行列を $T$ とすると $\|T\|\le\sqrt{2M}$ である。[再集束の証明の第 5 節](refocusing_ja.md)のとおり、巡回余弦列は互いに直交して各列の二乗ノルムが $4M$ 以下であり、非零の各対から片方ずつ取り出すと二乗ノルムが半分以下になるからである。

$C_M>0$ の場合、$k=\max(1,\lceil 100 C_M^2/\epsilon^2\rceil)$ とする。係数の絶対値の大きい順に $k$ 個までを残し、$C_M/k$ 刻みでゼロの方向へ丸める。捨てる部分の二乗和は $C_M^2/k$ 以下であり、丸める部分も同じ上界を持つ。係数ベクトルの変化のノルムは $2C_M/\sqrt k$ 以下となる。従って目標から得られた中心 $\theta'$ までの距離は

$$
 d_N(\theta,\theta')\le
 \frac{\sqrt{2M}}{2\pi\sqrt N}\frac{2C_M}{\sqrt k}\le\epsilon.
$$

丸めた係数を刻み幅で割った整数列の絶対値和は高々 $k$ である。よって中心の数は高々 $2^k\binom{M+k}{k}$ である。実際、非負整数を和が $k$ 以下となるように $M$ 個の場所へ分配してから、非零の場所で符号を選べばよい。$k=o(M)$ よりこの個数の対数は $O(k\log(e(M+k)/k))=o(M)$ である。$C_M=0$ では中心を原点だけとする。

全中心について (9) の下側の逸脱確率を足しても $o(1)$ である。$d_N$ は距離の三角不等式を満たし、値が高々 $1/2$ なので $|d_N^2(x,\theta)-d_N^2(x,\theta')|\le d_N(\theta,\theta')$。従って、十分大きい $M$ で行の条件と

$$
 \inf_{\theta\in\mathcal T_M(C_M)} d_N^2(x,\theta)
 \ge (1-\beta)(1-\alpha)D_*-2\epsilon+o(1)
$$

を同時に満たす位相がある。$\alpha$ を (8) を満たしつつ十分小さく固定し、次に $\epsilon$ を十分小さく固定すれば、右辺を $D_*-\eta/2$ より大きくできる。

## 5　実時刻で実現する

$M$ が奇素数なら、[再集束の証明の第 5 節](refocusing_ja.md)の単元の余弦列からなる行列は列数 $\varphi(M)/2=N$ であり、Gram 行列 $MI_N-2\mathbf1\mathbf1^{\mathsf T}$ は正定値である。従って実軌道 $t\omega\bmod 2\pi$ は位相トーラス全体の任意の点に任意に遅く近づける。ここで初めて素数の仮定を使う。

第 4 節で選んだ位相での利得は厳密に正である。利得は連続で、目標集合までの二乗距離の下限も $x$ について $d_N$ に関して Lipschitz 定数 1 を持つ。十分近い実軌道の点を取れば (1) が従う。$\square$

## 6　補足　最小素因数が発散する列と到達時刻

この節では [Letwin–Reis–Rothvoss のプレプリント第 2 版、定理 1.2](https://arxiv.org/pdf/2610.29238v2#page=4) を使う。**$M$ の最小素因数が無限大に向かう任意の列**で (1) は成立する。さらに $\eta$ だけで決まる $A_\eta>0$ が存在し、十分大きい $M$ では長さ $\exp(A_\eta N)$ の任意の時間区間内で (1) が成立する。第 5 節までの素数に関する定理はこの被覆結果に依存しない。

まず第 4 節までに選んだ位相 $x$ は、$\eta$ だけで決まる半径 $\rho>0$ で $d_N(x,x')<\rho$ なら (1) の二つの不等式を $x'$ でも満たす。実際、(8) の正の余裕と距離の余裕は $\alpha,\epsilon$ を決めれば十分大きな $M$ で一様である。[位相の摂動評価](../waiting/README_ja.md)により先頭二行の各成分の変化は $4\pi\sqrt{N/M}\,d_N(x,x')$ 以下である。各成分の変化が $\xi$ 以下なら二次小行列式の変化は $4\xi$ 以下、$G$ と $H$ の変化はそれぞれ $10\xi,8\xi$ 以下となる。

次に $j_l=(M+1)l/2\bmod M$ とし、$z_{\pm j_l}=(-1)^l x_l/(4\pi)$、$z_0=0$ として周単位で $M$ 個の座標を作る。$H_M$ を $M$ と互いに素な Fourier 周波数が張る実部分空間を $\mathbb Z^M$ で還元した部分トーラスとする。最小素因数を $p_0$ と書くと、[時間割合の証明の第 3、4 節](gaps_ja.md)により、ある $z'\in H_M$ までのユークリッド距離は

$$
 \operatorname{dist}_{\mathbb R^M/\mathbb Z^M}(z,z')
 \le \sqrt{2e/\pi}\,p_0^{-1/(4e^4)}\sqrt M=o(\sqrt M)
$$

である。ここで使うのは任意の点に対する被覆半径の評価である。平方因子がある場合は、同証明の中国剰余分解で $m=\prod_{p\mid M}p$ とすると、$H_M$ は添字の並べ替えで $M/m$ 個の $H_m$ の直積となる。各ブロックに同じ評価を使って距離の二乗を足せばよい。

この $z'$ に対し $x'_l=2\pi(-1)^l(z'_{j_l}+z'_{-j_l})$ とすると、対ごとの加算の作用素ノルムが $\sqrt2$ なので $d_N(x,x')=o(1)$ である。また $x'$ は $2\pi$ を法として、$2M$ の単元に対応する余弦列の実線形結合である。実際、$z'$ を元の部分空間に持ち上げて Fourier 展開すれば正弦は対ごとの加算で消える。余弦では各周波数に対し $M$ を法として同じ奇数の代表 $r$ を選ぶと $(-1)^l\cos(2\pi rj_l/M)=\cos(rq_l)$ となる。

従って [指数上界の証明の式 (6)](README_ja.md)を目標 $x'$ と定数 $B_0>24$ に適用できる。長さ $B_0^{M/2}$ の任意の区間に

$$
 d_N(t\omega,x')\le \frac{12\sqrt M}{2\pi B_0\sqrt N}
$$

となる時刻がある。$B_0$ を $\eta$ に応じて十分大きくすれば、三角不等式から $d_N(t\omega,x)<\rho$ となる。$B_0^{M/2}\le\exp(2N\log B_0)$ なので主張が従う。$\square$

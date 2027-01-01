# 初回時刻の一般下界　平均値定理の反復で指数の損失を減らす

[一様開放鎖](README_ja.md)について $M=2N+1$、$m=\log M$、$\Delta_N$ を遠端での適応利得、$\tau_N=\inf\{t>0:\Delta_N(t)>0\}$ とする。対数は自然対数である。

**定理。** 十分大きい全ての $N$ に対し
$$
 \boxed{\quad 0\le t\le \exp(0.11553\,m^{3/2})\quad\Longrightarrow\quad
                    \Delta_N(t)=0 .\quad}                                  \tag{1}
$$
[前稿](clip_ja.md)の係数 $0.1153$ を改善する。さらに $L=\log t\to\infty$、$L=o(m^2/\log m)$ とすると、奇数次の余弦目標 $\theta$ の係数絶対値和が一様有界であれば、項数に制限を付けず、周単位の二乗平均平方根について
$$
 \epsilon(t,\theta)\ge\frac{1-o(1)}{2\pi}
 \arccos\!\left(\exp\!\left[-\frac{b_*m^3}{2L^2}\right]\right),
 \qquad b_*=0.00762628 .                                                     \tag{2}
$$
距離の定義は[前稿の定理 2](clip_ja.md)と同じである。

二重平均を使って余弦位相の指数和を抑えるとき、二種類のべき和の解数が現れる。ここでは [K. Ford の論文](https://arxiv.org/abs/1910.08209)の補題 3.4 と 4.1 に戻り、前者で反復ごとに変数を選び、後者でも元の選択を少し変える。ここでの改善は定数であり、$\log\tau_N$ の下界の $m^{3/2}$ という次数は変わらない。初回の指数下界を得るには、さらに別の議論が必要である。

## 1　完全なべき和の反復

$J_{s,K}(X)$ は $1\le x_i,y_i\le X$ の整数で $\sum_{i=1}^s(x_i^j-y_i^j)=0$ が $1\le j\le K$ の全てで成立する組数とする。$K\to\infty$ とし、$R=3.18$、$s_*=\lceil RK^2\rceil$ と置く。以下を示す。
$$
 J_{s_*,K}(X)\le \exp(O(K^3\log K))\,
 X^{2s_*-K(K+1)/2+(e^{-1/2-2R}+o(1))K^2}
 \qquad(X\ge1).                                                           \tag{3}
$$
[先の証明](first_lower_ja.md)で使った損失の係数は $(3/8)e^{1/2-2R}$ である。

### 1.1　反復式とパラメータの条件

[Ford 補題 3.4](https://arxiv.org/pdf/1910.08209#page=20) の $k$ を $K$ と書く。$s=nK$ とし、
$$
 J_{s,K}(X)\le C_n X^{2s-K(K+1)/2+\Delta_n}\quad(X\ge1)
$$
を順に示す。$n=1$ は Newton の恒等式で二組が順列まで一致するので $C_1=K!$、$\Delta_1=K(K-1)/2$ でよい。$\Delta=\Delta_n$、$\delta=\Delta/K^2$、$a=e^{-8}$ とし、まず
$$
 a\le\delta\le(1-1/K)/2
$$
の間だけ反復する。途中で下端に達しないことは次節で示す。

Ford が補題 3.5 の直前で述べた $r$ の目安に沿って
$$
 u=\sqrt{1-2\delta},\qquad r=\lceil Ku\rceil,\quad v=r/K,\qquad
 j=\lfloor K^{1/4}\rfloor
$$
と取る。$\sqrt K\le r\le K$、$2\le j\le9r/10$ が最終的に成立する。さらに
$$
 2\Delta-(K-r)(K-r+1)=2K^2u(1-u)+O(K)\gg_a K^{3/2}
$$
なので $(j-1)(j-2)$ を上回り、同補題の (3.8) を満たす。ここでは $u\ge K^{-1/2}$ と $1-u\ge a$ を使った。

同補題の $\phi_i$ を $y_i=r\phi_i$ に変換すると、漸化式は
$$
 \begin{aligned}
 y_j&=1,\qquad y_i=\tfrac12+c_i y_{i+1}\quad(1\le i<j),\\
 c_i&=\frac{K^2+K+r^2-r+i^2-i-2\Delta}{4Kr}
 =\frac u2+\frac{(v-u)^2+(1-v)/K+(i^2-i)/K^2}{4v}.
 \end{aligned}                                                             \tag{4}
$$
$u/2\le c_i\le u/2+O(K^{-1/2})$ が一様に成り立つ。よって $y_i\ge1/(2-u)$ である。$v(2-u)\le 1-(1-u)^2+2/K<1$ より、全ての $i$ で $K\phi_i=y_i/v\ge1$。これで $\phi_i\ge 1/(K+1)$ の条件が確認できた。また $c_i\le 3/4$ としてよいので、(4) と $1/(2-u)=1/2+(u/2)/(2-u)$ の差を取り等比級数で評価すれば
$$
 y_1=\frac1{2-u}+O(K^{-1/2}) .
$$

$1\le n\le\lfloor RK\rfloor$ では $K\le s\le K^3$。補題の $\omega=1/2$ とし、同補題の閾値を $X_0=V^{K+1}$ と置くと $\log X_0=O(K\log K)$ である。$X\ge X_0$ では補題により
$$
 \Delta_{n+1}=\Delta(1-\phi_1)-K+
                       \tfrac{\phi_1}2(K^2+K+r^2-r)
$$
とでき、必要な定数は $K^{3K}(3/2)^{4s+K^2} C_n$ 以下。$1\le X<X_0$ では自明な $J_{s+K,K}(X)\le X^{2(s+K)}$ を使うと、別途 $X_0^{K(K+1)/2}$ を定数に取ればよい。実際、下の (5) よりこの段階で $\Delta_{n+1}>0$。これら二定数の大きい方を $C_{n+1}$ に選ぶ。小さい $X$ 用の定数は毎回掛け合わせる必要がない。反復が $O(K)$ 回なので $\log C_n=O(K^3\log K)$ となる。

### 1.2　微分方程式の積分と一様な誤差

(4) から
$$
 \frac{\Delta_n-\Delta_{n+1}}K=1-2c_1y_1
  =\frac{2(1-u)}{2-u}+O(K^{-1/2}).                                      \tag{5}
$$
右辺の主項は正で $a$ 以上である。従って $\delta_n=\Delta_n/K^2$ はこの範囲で減少し、一歩あたりの減少量は $O(1/K)$ である。

連続変数 $x=n/K$ での微分方程式 $d\delta/dx=-2(1-u)/(2-u)$、$u=\sqrt{1-2\delta}$ の積分に対応する関数を
$$
 \Psi(\delta)=-\tfrac12\log(1-u)-\tfrac u2+\tfrac{u^2}4
$$
とする。$\Psi'(\delta)=-(2-u)/(2(1-u))$ は $[a/2,1/2]$ で連続であり、右端では片側微分とする。平均値の定理とこの導関数の一様連続性により、(5) は
$$
 \Psi(\delta_{n+1})-\Psi(\delta_n)=\frac{1+o(1)}K
$$
を一様に与える。最後の一歩が $a$ を下回ったとしても、$a/2$ 以上に留まるので同じ評価が使える。$\Psi(\delta_1)\to0$ であり、$1-\sqrt{1-2a}\le2a$ より
$$
 \Psi(a)\ge(8-\log 2)/2-1/4>3.18=R .
$$
従って $n\le\lfloor RK\rfloor$ のうちに $a$ に達することはない。$n=\lfloor RK\rfloor$ で $\Psi(\delta_n)=R+o(1)$ を得る。

$w=1-u$ と置くと $\delta=w(1-w/2)$ かつ $2\Psi=-\log w-1/2+w^2/2$ である。$0\le w\le1$ では $1-w/2\le e^{-w^2/2}$ なので
$$
 \delta_n\le e^{-1/2-2\Psi(\delta_n)}=e^{-1/2-2R}+o(1).
$$
$s_*\ge nK$ への移行では、べき和の指数和の絶対値が $X$ 以下であることから $J_{s_*,K}(X)\le X^{2(s_*-nK)}J_{nK,K}(X)$ を使う。これで (3) が従う。$\square$

## 2　一部の次数のべき和の反復

[二重平均の記号](first_lower_ja.md)に戻る。$\mu\to\infty$、$\mu=o(m/\log m)$ とし、
$$
 \begin{gathered}
 B=0.161,\quad Y=\lfloor M^B\rfloor,\quad H=1.182,\quad G=1.249,\quad Z=G-H,\\
 h=\lfloor H\mu\rfloor,\qquad g=\lfloor G\mu\rfloor,\qquad z=g-h+1,\qquad
 L_0=0.341,\quad \ell=\lfloor L_0 h\rfloor,\quad s=z\ell,\\
 \chi=\sqrt{m/(g\log m)},\qquad \eta=1/(g\chi),\qquad D=Y^\eta .
 \end{gathered}
$$
$\mathcal C(X,D)$ は $1\le q\le X$ で全素因数が $(\sqrt D,D]$ にある整数の集合、$\mathcal B=\mathcal C(Y,D)$ とする。$J_{s,g,h}$ は両側の変数を指定集合に取り、べき和の次数を $h,\ldots,g$ に限った解数とする。ここでは
$$
 \begin{gathered}
 \theta=0.16,\quad U=H+\theta Z,\qquad
 S=(UZ-\theta^2 Z^2/2)(1-\exp(-L_0H/U)),\\
 \log_M\left(\frac{J_{s,g,h}(\mathcal B)}{|\mathcal B|^{2s}}\right)
 \le(-BS+o(1))\mu^2
 \end{gathered}                                                         \tag{6}
$$
を示す。前稿の選択は $\theta=0$ に対応する。この節だけの $\theta$ は位相目標とは別の実数である。

### 2.1　補題を適用する範囲

[Ford 補題 4.1](https://arxiv.org/pdf/1910.08209#page=30) の $(k,t,r,P,R)$ に
$$
 (g,z,r',X,D),\qquad
 r'=h+\lfloor\theta z\rfloor,\qquad
 d'=(r'-h)(r'-h+1)/2
$$
を対応させ、同補題の $s$ には $iz$ を入れる。$i=\ell$、$X=Y$ から始め、$i\ge2$ なら次に $i-1$、$X/q$ を使い、$X^{1/r'}<q\le X^{1/r'}D$ を動かす。この際 $D$ は固定する。$j$ 回の反復後には
$$
 \log_Y X\ge(1-1/r')^j-j\eta\ge e^{-L_0 H/U}-o(1)>1/2 .
$$
実際、各段階で $\log_Y X$ は元の値の $1-1/r'$ 倍から高々 $\eta$ を引いた値以上である。[前稿第 1 節](clip_ja.md)の [Ford 補題 2.2](https://arxiv.org/pdf/1910.08209#page=9) を用いた評価から $\mathcal C(X,D)$ の個数は $X^{1-o(1)}$ であり、この範囲で一様である。また $g\ge h\ge8$、$h\le r'\le g$、$iz\ge z+1$、$X>(8iz)^{20}$、$D>g^2$ も最終的に成立する。これで補題 4.1 の (4.3) を満たす。

### 2.2　反復による節約

$S_1=0$ とし、
$$
 S_i=z-d'/r'+(1-1/r')S_{i-1}
     =(r'z-d')\big(1-(1-1/r')^{i-1}\big)
$$
と置く。$0\le S_i\le iz$ である。全ての該当する $i,X$ に対し
$$
 J_{iz,g,h}(\mathcal C(X,D))\le
 X^{2iz-S_i}\exp(E_0+(i-1)E_1),                                        \tag{7}
$$
ただし $E_0=o(\mu^2m)$、$E_1=o(\mu m)$ は非負で $i,X$ に依存しないものとしてよい。$i=1$ は自明である。以下、補題 4.1 の二つの候補を評価する。同補題の $\eta$ に当たるのは $\eta_X=\log D/\log X\ge\eta$ である。

第一候補は
$$
 \left((8iz)^2(22z^2)^{2/\eta_X} X^{1/r'}\right)^{iz-z}
 g^z|\mathcal C(X,D)|^{iz}\le X^{iz}\exp(E_0)
$$
となる。実際、$E_0$ は $O(\mu^2(\eta^{-1}\log\mu+m/\mu))$ で足りる。$\eta^{-1}\log\mu=o(m)$ なので所要の大きさであり、$iz\le 2iz-S_i$ である。

第二候補は $b=2(i-1)z$ として
$$
 4g^{2z(1/(r'\eta_X)+1)}
 |\mathcal C(X,D)|^z(X^{1/r'}D)^{d'}
 \left(\sum_{X^{1/r'}<q\le X^{1/r'}D}
 J_{(i-1)z,g,h}(\mathcal C(X/q,D))^{1/b}\right)^b
$$
である。(7) の帰納仮定を入れ、$X/q\le X^{1-1/r'}$ と項数の上限 $X^{1/r'}D$ を使うと、最後の括弧の $b$ 乗は
$$
 \le D^b X^{b-(1-1/r')S_{i-1}}\exp(E_0+(i-2)E_1).
$$
よって $X$ の指数は $z+d'/r'+b-(1-1/r')S_{i-1}=2iz-S_i$ でよい。前の係数と $D^{b+d'}$ のために必要な対数誤差は
$$
 E_1=O\big((\eta^{-1}+\mu)\log\mu+\mu^2\eta m\big)=o(\mu m)
$$
で抑えられる。これで (7) の帰納法が閉じる。第一候補を使うとその枝の反復は終わるので、$E_0$ は一度だけである。

$i=\ell$、$X=Y$ とすると $S_\ell/\mu^2\to S$。$\ell=O(\mu)$ と $|\mathcal B|=Y^{1-o(1)}$ から (6) が従う。$\square$

## 3　余弦指数和と列の振幅へ戻す

[二重平均の式 (5)](first_lower_ja.md) と[時間範囲の拡張](clip_ja.md)を使い、平均値定理の二箇所だけを (3)、(6) に替える。$A=0.192$、$d=1-A-B$、$P=1.538$、$K=\lceil P\mu\rceil$、$X=\lfloor M^A\rfloor$ とする。完全なべき和で使う変数の個数は $s_*=\lceil RK^2\rceil$、一部の次数のべき和では $s=z\ell$ である。$\mu\log\mu=o(m)$ なので (3) の定数の対数は $o(\mu^2m)$。前稿の高次項の丸めと係数の評価はそのまま使える。
$$
 \begin{aligned}
 I&=\tfrac12\left(B(G^2-H^2)
       -\frac{(1-(1-B)H)^2}{1-B}-\frac{((1-A)G-1)^2}{1-A}\right),\\
 D_0&=(1-dP)^2/(2d),\qquad D_1=AP^2e^{-1/2-2R},\\
 D_2&=B\left((G+H)Z/2-S\right),\\
 b&=\frac{I-D_0-D_1-D_2}{2RP^2 L_0 HZ}>0.00762628=b_* .
 \end{aligned}
$$
実際、二重平均の $2s_*s$ 乗に対する上界の $\log_M$ は $(D_0+D_1+D_2-I+o(1))\mu^2$ 以下となる。$2s_*s/\mu^4\to2RP^2L_0HZ$ で割り戻すと内側の和には $\exp((-b+o(1))m/\mu^2)$ が使える。

これで[前稿の式 (2)](clip_ja.md)の指数の $b_0$ を $b_*$ に置き換えられる。係数に厳密な余裕があるので $\mu=\lambda+O(1)$、$\lambda=L/m\to\infty$ の時刻の変化も吸収できる。特に $L\le0.11553\,m^{3/2}$ なら
$$
 Q\le \exp(-b_*/0.11553^2)<0.564747.
$$
初回までの下界 (1) に違反する時刻列があれば、既存の下界から $\lambda\to\infty$ が必要である。一方、前稿第 2 節の列ごとの場合分けでは、ある固定した整数倍で列番号が $M$ の倍数に有界な距離まで近づく列は $\sqrt2 Q<1$ で排除される。残る列で正利得が起こるには同節の積分下界から $Q$ の上極限が $0.564758$ を超える必要がある。従ってどちらも不可能であり、(1) が従う。前稿第 3 節を同様に適用すれば (2) を得る。

定数の不等式は [check_variable.py](check_variable.py) をこのディレクトリで実行して確認できる。計算には有理数と指数関数の Taylor 下界を使う。漸近評価が有効になる最小の $N$ は求めていない。

## 4　二重平均のこの評価で越えられない時間の桁

最後に [二重平均の式 (5)](first_lower_ja.md) の右辺自体を下から評価する。同式の記号で、$X,Y$ は $1\le X,Y\le M$ の整数、$1\le h\le g\le k_0$ とし、$r,s$ は任意の正整数とする。同式の $D$ と指数関数の係数は共に 1 以上なので、その右辺 $\mathscr R$ は
$$
 \mathscr R\ge
 X^{-2r}J_{r,k_0}(X)\prod_{l=1}^{k_0}T_l\,
 |\mathcal B|^{-2s}J_{s,g,h}(\mathcal B)\prod_{l=h}^{g}W_l ,
 \qquad T_l=2rX^l+1
$$
を満たす。まず $s$ 個のべき和の組は高々 $\prod_{l=h}^g(sY^l+1)$ 通りなので、各組の出現数に Cauchy–Schwarz を使うと
$$
 J_{s,g,h}(\mathcal B)\ge|\mathcal B|^{2s}/\prod_{l=h}^g(sY^l+1).
$$
$W_l$ の各項は最近整数までの距離が $1/2$ 以下であることから $1/T_l$ 以上であり、従って $W_l\ge(sY^l+1)/T_l$。さらに $J_{r,k_0}(X)\ge X^r$ を対角解から得る。合わせると
$$
 \mathscr R\ge X^{-r}\prod_{l<h} T_l\ge X^{h(h-1)/2-r}.
$$
逆に完全なべき和の組数が $\prod_{l=1}^{k_0}T_l$ 以下であることに Cauchy–Schwarz を使い、残りは $J_{s,g,h}(\mathcal B)\ge|\mathcal B|^s$ と $W_l\ge1$ で抑えれば $\mathscr R\ge|\mathcal B|^{-s}$ となる。

このため $h\ge\mu+1$、$\mu>0$ で $\mathscr R<1$ を得るには $r>\mu^2/2$ が必要であり、
$$
 \mathscr R^{1/(2rs)}\ge |\mathcal B|^{-1/(2r)}
                       \ge \exp(-m/\mu^2).
$$
$L/m^{3/2}\to\infty$、$\mu=L/m+O(1)$ なら最後の下界は 1 に近づく。従って、この次数範囲で同じ式を使う限り、べき和の解数を厳密に数えても、内側の平均の絶対値を 1 から一定幅だけ下げる評価は得られない。$h$ を小さくして低次の係数も活用する方法や、別の不等式の可能性は残る。以上は外部査読前の導出である。

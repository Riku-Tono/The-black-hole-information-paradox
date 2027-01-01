# 初回時刻の係数の改善と、全目標に対する位相誤差

[一様開放鎖](README_ja.md)で $M=2N+1$、$m=\log M$、$q_n=\pi n/M$ とする。$\Delta_N(t)$ は遠端での適応利得、$\tau_N$ は時刻 0 からの初回境界である。対数は自然対数とする。

**定理 1**　十分大きい全ての $N$ に対し
$$
 \boxed{\quad 0\le t\le\exp(0.1153\,m^{3/2})
                  \ \Longrightarrow\ \Delta_N(t)=0 .\quad}
$$
[前稿](first_lower_ja.md)の係数は $0.115$ だった。相関を平均した複素数の絶対値が 1 を超えないことを使い、Cauchy–Schwarz の等号に近い場合にも損失を定量化する。

**定理 2**　[前回と同じ距離](coarse_ja.md)を使う。固定された任意の $C\ge0$ に対し、奇数 $r$ による目標
$$
 \theta_n=\sum_r 2b_r\cos(rq_n),\qquad \sum_r|b_r|\le C,\qquad
 \epsilon(t,\theta)^2=\frac1N\sum_{n=1}^N
   \operatorname{dist}\left(\frac{2t\cos q_n-\theta_n}{2\pi},\mathbb Z\right)^2
$$
を全て考える。項数に制限はなく、添字と実係数は $N$ に依存してよい。
$L=\log t\to\infty$、$L=o(m^2/\log m)$ なら、$b_0=0.00759699$ として一様に
$$
 \boxed{\quad
 \epsilon(t,\theta)\ \ge\ (1-o(1))\,
 \frac{1}{2\pi}\arccos\!\left(\exp\!\left[-\frac{b_0m^3}{2L^2}\right]\right).
 \quad}                                                        \tag{1}
$$
以下の三つはそれぞれ同じ全目標についての主張である。

- $L=o(m^{3/2})$ なら、さらに $\epsilon^2\to 1/12$。
- $L\le 0.1153\,m^{3/2}$ なら $\liminf\epsilon>0.11477$ 周。
- $m^{3/2}=o(L)$、$L=o(m^2/\log m)$ なら
  $\epsilon\ge(\sqrt{b_0}/(2\pi)-o(1))m^{3/2}/L$ である。この範囲では[符号付き平行移動の下界](coarse_shifts_ja.md)よりも $\sqrt m$ の定数倍だけ改善する。

定理 2 は利得の有無を仮定しない。定理 1 には利得が正になるための列ごとの必要条件を直接使う。位相誤差の上界と下界だけを比較して定理 1 を導くわけではない。$L=o(N)$ 全域での正定数下界と $\tau_N$ の指数下界は、いずれもここからは出ない。

## 1　余弦指数和を使える時間の範囲

$\mathcal E$ は $1\le n<M$ の和を $M$ で割る作用とする。$\lambda=L/m\to\infty$、$\lambda=o(m/\log m)$ と仮定する。$T>0$、$\mu=(\log T)/m=\lambda+O(1)$、$\gamma,\beta$ を任意の実数、$a_n$ を $|a_n|\ll1,\ |a_{n+1}-a_n|\ll 1/M$ なる複素重みとする。
$d=0.647$ として
$$
 \left|\mathcal E\,a_n\exp\big(2iT\cos(q_n+\gamma)+2\pi i\beta n\big)\right|
 \le Q\,\mathcal E|a_n|+O(M^{-d}),\qquad Q=\exp(-b_0 m/\lambda^2).       \tag{2}
$$
定数を固定した上の条件のもとで一様である。任意の**固定した**正整数 $D$ と剰余類 $n\equiv v\bmod D$ への制限を両辺の平均に入れてもよい。

**証明。**　[前稿第 2、3 節](first_lower_ja.md)の二重平均、記号、定数を使う。前稿で $L$ と書いた平均値定理の整数は、ここでは $\ell=\lfloor 0.341 h\rfloor$ とする。変更点は以下である。

1. 剰余類を保つときは $n\mapsto n+Dpq$ とし、Taylor 係数を $D^j f^{(j)}(n)/j!$ とする。$D$ が固定なので $k\log k=o(m)$ と合わせ、前稿 (3) の $\log_M|\alpha_j|=\mu-j+O(1)$ は不変である。重みと境界の誤差は $O_D(XY/M)$。Taylor 剰余は $T(D\pi XY/M)^{k+1}/(k+1)!=O_D(M^{-d})$ である。除外する正弦・余弦の小さい点は $O(1)$ 個のままである。
2. 平滑数を選ぶパラメータを
   $$
    \chi=\sqrt{\frac{m}{g\log m}},\qquad \eta=\frac1{g\chi}
   $$
   とする。$\chi\to\infty$、$g\chi\log m=o(m)$ なので $\log(Y^\eta)\gg\chi\log m$。したがって [Ford 補題 4.2](https://arxiv.org/pdf/1910.08209#page=36) の (4.10) が成立する。同論文の[補題 2.2](https://arxiv.org/pdf/1910.08209#page=9)において前稿と同様に $Y^{1/3}\le U\le Y$ とし、$w=O(g\chi)$ とすれば $w\log(w+1)=o(m)$。従って $|\mathcal C(U,Y^\eta)|=U^{1-o(1)}$ であり (4.11) も成立する。(4.9) は前稿と同一である。
3. Ford 補題 4.2 の係数のうち $(10\eta)$ の指数は $(1/\eta+h)(1-1/h)^{\ell-1}-h>0$ に正の因子を掛けたものである。残る二つの係数の対数は前稿と同じ評価で、それぞれ $O(g^3+g^2m/\chi)$、$O(g^3\chi\log g)$ となり、いずれも $o(\mu^2m)$。[Ford 定理 3](https://arxiv.org/pdf/1910.08209#page=6) の係数の対数 $O(k_0^3\log k_0)$ も $o(\mu^2m)$ である。

以上により前稿の (4)、(5) とその後の評価から、除外点以外の内側の平均について
$$
 |S_n|\le \exp\left((-b+o(1))m/\mu^2\right),\quad
 b=\frac{I-D_0-D_1-D_2}{2RP^2 L_0 HZ}>b_0
$$
となる。最後の厳密な不等式は[有理数による検算](check_clip.py)を参照。$\mu/\lambda\to1$ なので、$b-b_0$ の正の余裕で $o(1)$ と時刻の変更を吸収できる。これで (2) が従う。$\square$

## 2　列ごとの振幅に対する上界

定理 1 への反例列を仮定すると、[既存の下界](first_lower_ja.md)により $\lambda\to\infty$。$\lambda\le0.1153\sqrt m$ なので (2) の $Q$ は $Q_0=\exp(-b_0/0.1153^2)<0.564703$ 以下である。
[前稿第 1 節](first_lower_ja.md)の必要条件により、ある $1\le J<M$、$\sigma=\pm1$ について
$$
 1<2|\mathcal E\, w_n\sin(Jq_n)z_n|,\quad
 w_n=\sin q_n+\sigma i\sin(2q_n),\quad z_n=\exp(2it\cos q_n).
$$
$\mathcal E|w_n|^2=1$、$\mathcal E\sin^2(Jq_n)=1/2$ であり
$$
 \mathcal E|w_n|\longrightarrow W=
 \frac{\sqrt5+\tfrac12\log(2+\sqrt5)}{\pi}<0.94153 .
$$

**ある固定した $p\ge1$ で $\operatorname{dist}(pJ,M\mathbb Z)$ が部分列上で有界な場合。**
$pJ=k'M+r'$、$|r'|=O(1)$ と書くと
$\sin(Jq_n)=\sin(\pi k'n/p+(r'/p)q_n)$ である。$n\bmod 2p$ を固定すれば最初の項を定数とみなせる。その定数を全 $n$ に使って重みを延長し、(2) の剰余類版を使って足す。すると上の右辺は
$2Q_0\mathcal E|w_n\sin(Jq_n)|+o(1)\le\sqrt2 Q_0+o(1)<1$ となる。

**全ての固定した $p\ge1$ で $\operatorname{dist}(pJ,M\mathbb Z)\to\infty$ の場合。**
任意の連続な $\pi$ 周期関数 $f$ に対し
$$
 \mathcal E|w_n|f(Jq_n)\longrightarrow
            \frac W\pi\int_0^\pi f(x)\,dx .                            \tag{3}
$$
実際、$e^{2ipJq_n}$ の部分和の絶対値は $M/(2\operatorname{dist}(pJ,M\mathbb Z))$ 以下であり、$|w_n|$ の全変動は有界なので、部分和分と三角多項式近似で従う。

[前稿第 4 節](first_lower_ja.md)と同様、$0\le u\le\lfloor\sqrt M\rfloor$ について $Ju/(2M)$ の小数部分を $\lceil M^{1/4}\rceil$ 等分した一つの区間から最も多くの $u$ を選び、その一つを全てから引いた集合を $\mathcal H$ とする。$F_n=|\mathcal H|^{-1}\sum_{a\in\mathcal H}z_{n+a}$ と置く。正弦と重みの変化および境界の誤差から
$$
 1\le 2\mathcal E\,|w_n|\,|\sin(Jq_n)|\,|F_n|+o(1).
$$
異なる $a,a'\in\mathcal H$ について $z_{n+a}\overline{z_{n+a'}}$ の位相は、(2) の
$T=2t|\sin(\pi(a-a')/(2M))|\in[2t/M,2t]$ に対応する。従って
$$
 \mathcal E |w_n|\,|F_n|^2\le Q_0 W+o(1).
$$

ここで $c=1.1$ とする。$0\le v\le1$、$s\ge0$ なら $(v-cs)^2\ge(cs-1)_+^2$。$v=|F_n|$、$s=|\sin(Jq_n)|$ を代入し、(3) を使うと
$$
 Q_0\ge\frac cW-\frac{c^2}2+
     \frac2\pi\int_0^{\pi/2}(c\cos x-1)_+^2\,dx .
$$
$a=0.42$ とし $[0,a]$ で $\cos x\ge1-x^2/2$ を使うと、積分項は
$$
 \frac2\pi\left[(c-1)^2a-\frac{c(c-1)a^3}3+\frac{c^2 a^5}{20}\right]
 >0.0014477
$$
以上である。従って $Q_0>0.564758$ となって矛盾する。これで定理 1 が従う。$\square$

## 3　係数の絶対値和だけを制限した位相誤差

まず $\lambda\to\infty$ の場合を考える。各周波数を符号と $2M$ を法としてまとめ、$1,3,\ldots,M$ の範囲に取る。
$k_*=\lfloor m/(16\log m)\rfloor$ とし、$|b_r|$ が大きい順に高々 $k_*$ 項を残した目標を $\theta'$ とする。残した周波数の集合を $I$ とすると
$$
 \sum_{r\notin I}b_r^2\le C^2/k_*,\qquad
 \left(\frac1N\sum_{n=1}^N|\theta_n-\theta'_n|^2\right)^{1/2}
 \ll C/\sqrt{k_*}.
$$
二つ目は $2M$ 点に延長した余弦の直交性から従う。$r=M$ の余弦もその二乗平均が 1 以下である。距離の三角不等式から $\epsilon(t,\theta)\ge\epsilon(t,\theta')-O(C/\sqrt{k_*})$ を得る。

$0\le a\le\lfloor\sqrt M\rfloor$ について $(ra/(2M)\bmod1)_{r\in I}$ を考え、各軸を $\lceil m^3\rceil$ 等分する。箱の個数は $M^{3/16+o(1)}$ 以下なので、同じ箱に入る $a$ の集合 $\mathcal A$ を $|\mathcal A|\ge M^{1/4}$ と取れる。その一つを $a_0$ として $h=a-a_0$ とすれば
$$
 |\theta'_{n+h}-\theta'_n|\le 4\pi C m^{-3}.
$$
ここで $F_n=|\mathcal A|^{-1}\sum_{a\in\mathcal A} z_{n+a-a_0}$ と定義し直すと、添字の移動と Cauchy–Schwarz により
$$
 \left|\mathcal E z_n e^{-i\theta'_n}\right|
 \le(\mathcal E |F_n|^2)^{1/2}+O_C(m^{-3}+M^{-1/2})
 \le\sqrt Q+O_C(m^{-3}+M^{-1/8}).
$$
最後は第 2 節と同じく異なるシフトの相関に (2) を使い、対角項を $1/|\mathcal A|$ 以下とした。$r$ が奇数なので $n\mapsto M-n$ で位相が反転する。従って左辺の絶対値の中は、$1\le n\le N$ での位相差の余弦の平均の $2N/M$ 倍である。

$0\le y\le1/4$ において $\cos(2\pi\sqrt y)$ は凸である。実際 $0\le x\le\pi$ で $\sin x-x\cos x\ge0$ である。Jensen の不等式により
$$
 \cos(2\pi\epsilon(t,\theta'))\le\sqrt Q+O_C(m^{-3}).
$$
$1-\sqrt Q\gg\min(1,m/\lambda^2)$ であり、$\lambda=o(m/\log m)$ より
$m^{-3}=o(1-\sqrt Q)$、$k_*^{-1/2}=o(\sqrt{1-\sqrt Q})$ である。$\arccos(1-u)\sim\sqrt{2u}$ と連続性を用いれば、切り捨て誤差も含めて (1) が従う。

**一様分布に近づく範囲。**　$L=o(m^{3/2})$ なら、全ての固定整数 $p\ne0$ で
$$
 \mathcal E\,\exp\!\big(ip(2t\cos q_n-\theta_n)\big)\to0 .
$$
$\lambda\to\infty$ なら、上の議論を $|p|t,|p|\theta$ に使えばよい。この場合 $Q\to0$ であり、切り捨てを戻す誤差も $o(1)$ である。$\lambda$ が有界な部分列なら、[多項式時刻での一様評価 (7)](../waiting/README_ja.md) で $|p|t$ を使う。実際、$e^{-ip\theta_n}$ は余弦を指数二項で表して指数関数をべき級数展開すれば、線形位相の絶対収束和になり、係数絶対値和は $\exp(2|p|C)$ 以下である。これで全ての列を覆う。

最後に $\operatorname{dist}(x,\mathbb Z)^2$ を連続な偶周期関数として三角多項式で一様近似し、反転対称性を使えば $\epsilon^2\to\int_0^1\operatorname{dist}(x,\mathbb Z)^2\,dx=1/12$ となる。$1/\sqrt{12}>1/4$ なので (1) の残りの場合も含まれる。$\square$

## 4　第 1、第 9 Fourier 係数を使った定数の改善

$L\le0.1153\,m^{3/2}$ とする。$x_n=\operatorname{dist}((2t\cos q_n-\theta_n)/(2\pi),\mathbb Z)$ と置く。第 3 節の相関評価を $pt,p\theta$ に使うと、固定した正整数 $p$ について
$$
 \limsup\frac1N\sum_{n=1}^N\cos(2\pi p x_n)
 \le \exp(-b_0/(2\cdot0.1153^2))<q:=0.75147 .
$$
$\log(pt)=L+O_p(1)$ なので指数の上極限は変わらない。第 1 係数だけの (1) からは $\liminf\epsilon>0.11467$ が出る。二つの係数を併用するため
$$
 v(x)=x^2+0.05511(\cos(2\pi x)-q)+0.000111(\cos(18\pi x)-q)
$$
と置く。$|v''|<5$ なので、区間 $[0,1/2]$ 上の最小値は、$x=i/1024$、$0\le i\le512$ での最小値から $5/(8\cdot1024^2)$ を引いた値以上である。これは隣接二点間を線形補間した誤差の上界による。[有理数検算](check_clip.py)で、この下限は $0.11477^2$ より大きい。$v(x_n)$ を平均し、$p=1,9$ の上界を使うと主張が従う。

数値の厳密な比較は同じディレクトリで `python -B check_clip.py` を実行して確認できる。解析的な漸近評価の開始点となる最小の $N$ は求めていない。これらの導出は外部査読前である。

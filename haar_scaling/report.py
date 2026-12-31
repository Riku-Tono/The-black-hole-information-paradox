"""Typeset the notes locally. No remote scripts or fonts."""
import csv,subprocess,math,re,json
from pathlib import Path
from html.parser import HTMLParser
root=Path(__file__).resolve().parent
R=root/'results'
def read(f):
    with (R/f).open(encoding='utf8') as a:return list(csv.DictReader(a))
def num(x):return f'{float(x):.5g}'
def intv(r):
    if r['lo95']=='':return '—'
    return f"{num(r['lo95'])} ～ {num(r['hi95'])}"
def rows(r):return '\n'.join(r)+'\n'
def fit(r):
    return f"{float(r['ln_slope']):.5f} ［{float(r['lo95']):.5f}, {float(r['hi95']):.5f}］"
def pilottext():
    if not (R/'pilot_interval.csv').exists():return ''
    row=read('pilot_interval.csv')[0]
    return r"""
**2 回路の不確かさ。** 分布を仮定せずに与えられる保守的な 95% 範囲は **["""+num(row['conservative95_lower'])+", "+num(row['deterministic_upper'])+r"""]** である。これはかなり広い。真の回路内標準偏差を $s_1,s_2$、数値を $s_i^{\mathrm{num}}$ とし、$l_i=\max(0,s_i^{\mathrm{num}}-4.11\times10^{-5})$ とする。独立性から $\mathbb E[s_1^2s_2^2]=S_A^4$ なので、Markov 不等式により $0.05^{1/4}\sqrt{l_1 l_2}$ が $S_A$ を超える確率は高々 5%。上端は定理 1 の確定上界を使った。下記の他の標本の区間とは作り方が異なる。
"""
def source():
    sd=read('SD.csv');sl=read('slopes.csv');pr=read('projection.csv');f=read('frame_band.csv')
    full=[r for r in sd if r['model']=='global']
    ctl=[r for r in sd if r['model']=='k3']
    frames=[r for r in f if r['k']=='3']
    pilot=read('pilot6.csv')
    a,b=json.loads((R/'C3_minus_C2.json').read_text())
    tables=r"""**全探索の漸近比例は未確定。** ただし、最適化後にも必ず残る $2^{-3N/2}$ の成分を分離できる。残りの分散がそれ以下のオーダーになるかは、今回の計算からは決まらない。

> 全探索では $c\,2^{-3N/2}\le S_A\le1/(2\sqrt{2^N(2^N-1)})$ が十分大きな $N$ で成立する。最初の測定を指定して最後の $k$ 本だけを完全に最適化すると、固定 $k$ では $S_k\sim\sigma_k\,2^{-N}$ になる。どちらの観測者も全早期放射を使う。

![橙は測定木全体の最適化、青緑は最後の3本の最適化。破線は係数0.60の予想。](results/Haar_scaling.png)

## 結果と読み方

### 全手順を最適化した場合

元の全探索データ 121,000 回路に、$N=5$ で独立な 250 回路を追加した。$N=6$ では新しい圧縮計算で独立な 2 回路の全 6 地点を調べた。計算精度と回路数が異なるため、$N=6$ は予備値として別扱いとした。

| $N$ | 独立回路 | $S_A$ | 95% 区間 | $2^{3N/2}S_A$ |
|---:|---:|---:|---:|---:|
"""
    tables+=rows(f"| {r['N']} | {int(r['circuits']):,} | {num(r['S'])} | {intv(r)} | {float(r['d32S']):.4f} |" for r in full)
    tables+=f"""
$N=2,3,4,5$ の 4 点で $\\ln S_A$ を $N$ に回帰した傾きは **{fit(sl[0])}**。予想 $-1.5\\ln 2=-1.03972$ は区間内にある。$N=2$ を除くと {fit(sl[2])}。予備値を含めた $N=2$ から 6 の等重み傾きは {float(sl[1]['ln_slope']):.5f} で、2 回路の値に強く左右される。

$C_N=2^{{3N/2}}S_A$ とすると、$C_3-C_2$ の 95% 区間は [{a:.4f}, {b:.4f}]。小さなサイズを含む全点で同じ係数という仮説にはずれが見える。大きな $N$ での収束の可否は別問題である。

$N=6$ の各回路の $s_A$ は """+"、".join(num(r['s']) for r in pilot)+r"""。2 回路からのブートストラップは母集団の不確かさを十分に表せないため、通常のブートストラップ区間は掲げていない。計算では各終端に対する Walsh 和を単精度で求め、最大値を単位 $1/16384$ の符号なし 16 ビット整数に丸め、枝の平均を切り上げた。共通シフトを取り除くと各地点の忠実度の誤差上限は
$$
 \frac7{16\cdot16384}+
 24\max |c|\big[(1+2^{-24})^{10}-1\big]\le 4.11\times10^{-5}.
$$
符号付きパウリ相関の入力値は倍精度。平均を引く直交射影はノルムを増やさないので、同じ上限が $S_A$ にも使える。これは数値誤差のみの上限である。実際の $\max|c|$ による、より狭い評価は付属の summary.json にある。

"""+pilottext()+r"""
### 指定の 4 サイズ

全探索の予想欄は前回の係数 $0.60$ を代入した値である。最後の 3 本に限って測定木を最適化する比較実験では、全 $N-1$ 本の早期放射のうち最初の $N-3$ 本を必ず $Z$ 測定する。その結果を全て使い、結果別に残りの早期放射 2 本と出力 1 本を共同処理する。

| $N$ | 全探索の予想 | 全探索の実測 | 比較の独立回路 | 比較 $S_3$ | 比較 95% 区間 |
|---:|---:|---:|---:|---:|---:|
"""
    tables+=rows(f"| {n} | {num(.6/2**(1.5*n))} | {num(full[-1]['S'])+'（予備）' if n==6 else '未測定'} | {int(r['circuits']):,} | {num(r['S'])} | {intv(r)} |" for n,r in zip([6,8,10,12],ctl))
    tables+=r"""
全探索で論理 1 本を残す時点の符号付き安定化子空間の数は $2^{N-1}\prod_{i=0}^{N-2}(4^{N-i}-1)/(2^{N-1-i}-1)$。独立可換な生成子を順に選ぶ方法の数を同一空間内の基底数で割り、符号を付けると得られる。1 地点あたり順に約 $3.31\times10^9,\ 1.78\times10^{15},\ 1.50\times10^{22},\ 2.01\times10^{30}$。この全列挙法では後半 3 点を計算できず、**全探索の指定 4 点の傾きは未算出**。他のアルゴリズムの計算量に対する下限を主張するものではない。

### 最初の測定を固定した比較

最後に最適化する本数 $k$ を変えた。各 $k$ の実測には同じ Haar 回路を使った。$\sigma_k$ は独立標準正規入力を各 25 万標本使って求めた、定理 3 の極限係数の数値積分である。

| $k$ | $\ln S_k$ の傾き［95% 区間］ | $\log_2 S_k$ の傾き | $\sigma_k$ | 標準誤差 |
|---:|---:|---:|---:|---:|
"""
    tables+=rows(f"| {k} | {fit(l)} | {float(l['log2_slope']):.5f} | {num(g['sigma'])} | {num(g['sigma_se'])} |" for k,l,g in zip((1,2,3),sl[3::2],read('gaussian.csv')))
    tables+=r"""
いずれも $N=6,8,10,12$ の傾き。有限サイズの補正があるので 4 点の回帰係数と極限傾き $-\ln 2=-0.69315$ は異なり得る。特に $k=3$ では回帰の 95% 区間と極限傾きに差がある。次表の漸近式は $\sqrt{1-1/N}\,\sigma_3/d$ で、有限 $N$ の厳密値ではない。

| $N$ | $S_3$ 実測 | 漸近式 | 別の Haar 計算による有限サイズ範囲 |
|---:|---:|---:|---:|
"""
    tables+=rows(f"| {r['N']} | {num(r['S_direct'])} | {num(r['gaussian_limit_at_N'])} | {num(r['lo_with_SE'])} ～ {num(r['hi_with_SE'])} |" for r in frames)
    tables+=r"""
右端は各 6 万個の部分標本による両端の推定誤差も含めた範囲で、ここに示した $k=3$ の全 4 点で直接計算の 95% 区間と重なる。一方、同封の $k=1,N=12$ では直接計算の下端が別計算の上端をわずかに上回った（$5.65$ 対 $5.59$、単位 $10^{-5}$）。各区間は点ごとのもの。全 $k$ と全 $N$ の同時被覆を保証しない。

### 全探索に残る成分を検算する

$Q_j$ を、入力メッセージを含むパウリ相関の二乗和とする。$D=Q_1-Q_2$。$\rho^2$ は回路ごとに地点平均を引いた $Q_j$ と $A_j$ の全体相関の二乗。差の分散のうち $Q$ 方向への線形射影が説明する割合に当たる。最後の 2 列は各成分の標準偏差に $d^{3/2}$ を掛けたもの。二乗して足すと全体の規格化した分散になる。

| $N$ | $\mathbb E D^2$ 理論 | 実測 | $\rho^2$ | 射影 | 残差 |
|---:|---:|---:|---:|---:|---:|
"""
    tables+=rows(f"| {r['N']} | {num(r['meanD2_theory'])} | {num(r['meanD2'])} | {float(r['rho2']):.1%} | {float(r['scaled_projection']):.4f} | {float(r['scaled_residual']):.4f} |" for r in pr[:4])
    tables+=r"""
小さな $N$ で、全体の係数がほぼ一定でも射影と残差の内訳は変化している。従って、射影の指数を全体へ移すには追加の議論が必要になる。

### 誤差と再現条件

対数回帰は切片ありの等重み最小二乗法。各サイズで回路を丸ごと復元抽出し、標準偏差の二乗平均平方根と傾きを毎回求め直した。10,000 反復の 2.5% 点と 97.5% 点を使う。この区間は回路の有限抽出に関するもので、外挿の不確かさやモデル変更は含まない。測定結果や出力地点を追加の独立標本には数えない。

標準複素ガウス行列の QR 分解で、対角位相を補正して Haar ユニタリを生成。全結合の有限深さ回路が Haar と一致するとの仮定は置いていない。比較実験の $N=10,12$ は単精度 QR と行列積を使い、最適化と集計は倍精度。先頭の回路の倍精度再計算では、地点標準偏差の最大差はそれぞれ $4.94\times10^{-10}$ と $9.78\times10^{-11}$。全回路の誤差保証ではない。小規模系では直交列の直接射影とも照合した。数値データ、計算コード、検算ログは再現用 ZIP に収録した。
"""
    refs=r"""
## 参照した数学的道具

- [E. Meckes, The Random Matrix Theory of the Classical Compact Groups, 第 5 章](https://case.edu/artsci/math/mwmeckes/elizabeth/Haar_book.pdf) — 特殊ユニタリ群の Ricci 曲率、対数 Sobolev 不等式と集中。
- [B. Collins & P. Śniady, Integration with respect to the Haar measure on unitary, orthogonal and symplectic group](https://arxiv.org/abs/math-ph/0402073) — ユニタリ積分と置換の公式。
- [S. Sahi & G. Zhang, The Capelli identity and Radon transform for Grassmannians, Theorem 6.1](https://arxiv.org/abs/1511.04966) — 直交する部分空間の相関を評価する固有値公式。

模型、標準偏差の定義、従来の測定木と小規模標本は提供された size_scan と log8 に従った。全探索の分散の上下界、射影の分解、測定の一部を固定した比較は本稿での導出である。
"""
    return '\n\n'.join([tables]+[(root/f'{k}.md').read_text(encoding='utf8') for k in ('model','bounds','component','fixed')]+[refs])
def main():
    s=source()
    (root/'calculation.md').write_text(s,encoding='utf8')
    cmd=['pandoc','-f','markdown','--standalone','-t','html5','--mathml','--toc','--toc-depth=2','--css=theme.css','--embed-resources','-M','lang=ja','-M','title=適応復号の場所間標準偏差は、どこまで縮むか','--wrap=none']
    r=subprocess.run(cmd,creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0),input=s.encode('utf8'),cwd=root,stdout=subprocess.PIPE,stderr=subprocess.PIPE,check=True)
    html=r.stdout.decode('utf8')
    if r.stderr:print(r.stderr.decode('utf8'))
    assert 'data:image/png' in html and html.count('<math ')>180
    assert not [a for a in re.findall(r'href="#([^"]+)"',html) if 'id="'+a+'"' not in html]
    print('equations',html.count('<math '),'tables',html.count('<table'),'unparsed',len(re.findall(r'(?<!\\)\$',html)),'bytes',len(r.stdout))
    (R/'Haar_proof_ja.html').write_bytes(r.stdout)
if __name__=='__main__':main()


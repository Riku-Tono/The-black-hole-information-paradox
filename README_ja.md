# Hayden–Preskill 型の情報回収で、どの出力を選ぶか

**v1.2.0** [![DOI 10.5281/zenodo.25857595](https://zenodo.org/badge/DOI/10.5281/zenodo.25857595.svg)](https://doi.org/10.5281/zenodo.25857595) · [全版共通 DOI](https://doi.org/10.5281/zenodo.25849224)

[English](README.md) · **日本語** · [検証手順](VERIFICATION_ja.md) · [オフライン用 HTML](VERIFICATION_ja.html) · [再現一式の ZIP](https://github.com/Riku-Tono/The-black-hole-information-paradox/releases/download/v1.2.0/reproduction.zip) · [SHA-256](reproduction.zip.sha256)

早期放射に加えて、新しい出力を **1 量子ビットだけ** 受け取れるとする。復号の途中で測定できると、どの出力を選ぶべきかが変わるのだろうか。6 量子ビットの例では、参照系との相互情報量はどちらも 2 ビットなのに、最良の選択が出力 3 から出力 1 に入れ替わる。

| 復号に使える操作 | 出力 1 | 出力 3 | 最良の選択 |
|---|---:|---:|---|
| 固定 Clifford 回路 | 0.750000 | **0.853553** | 出力 3 |
| パウリ測定と結果に応じた Clifford 補正 | **1.000000** | 0.853553 | 出力 1 |
| 制限なし | 1.000000 | 1.000000 | 同点 |

表の値は元のベル対を回収できる確率。同じ回路について候補を一つずつ評価し、**すべての測定結果**を確率で重み付けする。[導出と検証例](log/verification/HP_recovery_notes.pdf) · [検証コード](log/verification/hp_recovery.py)

## 手元で再現する

ZIP を展開するかリポジトリを取得し、Python 3.13 の環境で、この README があるディレクトリから実行する。

```sh
python -m pip install -r requirements.txt
python -B verify.py
python -B verify.py --recompute
```

通常の検算に必要な外部パッケージは NumPy のみ。`--recompute` は通常の検算に加え、一時フォルダでブートストラップ区間を含む **27 個の CSV** を再生成して照合し、SymPy でモーメントの式も検算する。成功すると最後に `PASS  All requested numerical checks completed.` と表示される。依存パッケージの導入後はオフラインで動き、コンパイラ・GPU・フォントは不要。

展開したファイルの整合性だけを確認するには `python -B verify.py --manifest-only` を使う。[検証手順](VERIFICATION_ja.md)に期待値、ZIP の再作成法、回路を乱数から再生成する方法をまとめた。

**`python -B verify.py --bounds-only`** で今回の待ち時間と位相に関する検算 15 本をまとめて実行できる。Python 標準ライブラリのみで動く。

**開放鎖の結果をまとめて検証する場合**は、C++17 のコンパイラを用意して `python -B verify.py --open-chain` を実行する。4 量子ビットでの受信先の比較、鎖長の分類に用いた有限計算、初回時刻 6 件を検証する。[手順と必要な環境](VERIFICATION_ja.md)

## 首位はどのくらい入れ替わるか

$N$ 量子ビット上の Haar ユニタリーごとに、全 $N-1$ 本の早期放射を使い、$N$ 個の出力のベル忠実度を比較する。両方式とも首位と次点の差が $10^{-10}$ を超え、首位の出力が異なる場合を交代と数える。

| $N$ | 独立な回路数 | 交代数 | 交代率 |
|---:|---:|---:|---:|
| 2 | 50,000 | 7,786 | 15.572% |
| 3 | 50,000 | 21,428 | 42.856% |
| 4 | 20,000 | 12,188 | 60.940% |
| 5 | 1,000 | 694 | 69.400% |

これらは有限サイズでの実測値。首位が替わっても、選び直しによる忠実度の改善幅は小さいことがある。[件数と区間](size_scan/output/HP_size_summary.csv) · [順位と忠実度差の解析](size_scan/analysis/analysis_ja.md)

## 残差はどこまで小さくなるか

$d=2^N$ とし、地点 $j$ で最適化した適応復号のベル忠実度を $A_j$、メッセージに関わるパウリ相関の二乗和を $Q_j$ とする。$H=4(A_1-A_2)$ を $D=Q_1-Q_2$ で線形予測し、残る二乗平均を調べる。

$$
V_d = \min_{\alpha\in\mathbb R}\mathbb E[(H-\alpha D)^2].
$$

**全適応復号では未解決。** 研究ノートでは $d^{-3}$ のオーダーの下界を導いた。同じオーダーの上界が成立するかは未確定である。$N=6$ の全探索は完了した 4 回路を予備値として扱い、主回帰から除いた。

**提案した 4 条件をすべて満たす制限付きの測定木には反例がある。** 最初の測定軸を最適化し、一方の枝で Clifford 基底、もう一方の枝でパウリ相関を一つ選ぶ。この模型の残差は[解析的な導出](four_conditions/proof_ja.md)によれば $\Theta(1/(d^2\log d))$。図はこの模型と対照を、同じ 25,512 回路で比較した有限サイズの推定値である。

![制限付き測定木の残差と規格化残差。区間は回路単位のブートストラップによる](four_conditions/scaling.png)

[残差データ](four_conditions/residual.csv) · [同一回路での方向微分の比較](four_conditions/probe.csv) · [反例の再現手順](four_conditions/README_ja.md)

## 一様な Ising 開放鎖では、どの出力を選ぶか

[4 量子ビットの直線と輪の比較](https://github.com/Riku-Tono/four-qubit-open-vs-ring-dynamics/blob/v0.3.0/experiments/uniform-coupling-sweep-2026-11-10/REPORT_ja.md)（[Zenodo](https://doi.org/10.5281/zenodo.25770010)）から、開放鎖の時間発展（$\Omega=J=1$）を取り入れた。入力 0 は参照系と、残りの入力はそれぞれ早期放射とベル対を作る。受信者は全ての早期放射に加え、出力を 1 本だけ受け取る。

4 量子ビット、時刻 $t=4$ でのベル対回収確率は次のとおり。各出力を別々に評価し、測定結果は全て採用した。

| 復号に使える操作 | 出力 0 | 出力 1 | 出力 2 | 出力 3（遠端） |
|---|---:|---:|---:|---:|
| 固定 Clifford 回路 | 51.77% | 46.77% | 54.22% | **56.50%** |
| 適応スタビライザー復号 | 51.77% | 57.13% | **72.68%** | 56.50% |

**遠端での測定の利得はゼロでも、最良の出力は 3 から 2 に替わる。** 適応復号で出力 3 を選ぶ場合に比べ、出力 2 を選ぶと回収確率が約 16.18 ポイント上がる。

受信先を遠端 $N-1$ に固定した場合はどうか。時刻ごとに両方式を最適化すると、$N=2,3,4$ では全時刻で回収確率が一致する。**$N\ge 5$ では、どの鎖長でも適応復号が固定復号を上回る時刻がある。** この分類は一様開放鎖についてのもので、小さい鎖長の証明には計算機を用いた（外部査読前）。

[4 量子ビットの計算](open_chain/example.py) · [遠端での等号の証明](open_chain/README_ja.md) · [全鎖長の分類](open_chain/all_lengths/README_ja.md)

### 遠端で測定が役立つまで、どれだけ待つか

遠端での適応利得を $\Delta_N=A_{N-1}-F_{N-1}$ とし、初めて正になる境界を $\tau_N=\inf\{t>0:\Delta_N(t)>0\}$ とする。ここで $t$ は**ハミルトニアンによる発展の物理時刻**で、境界そのものでは利得はまだゼロである。[区間検証](open_chain/exponential/onsets_ja.md)で $N=5,\ldots,10$ の各境界を幅 $10^{-20}$ に絞った。7 量子ビットでは約 356 万、8 量子ビットでは約 5.23 万と、鎖を長くしても待ち時間は短くなり得る。

$M=2N+1$ とすると、[最新の研究ノート](open_chain/exponential/onset_bias_ja.md)では十分大きい全ての $N$ に対して次の評価を導いた。

$$
\exp\!\left(0.14128\,(\ln M)^{3/2}\right)\le \tau_N < 128^{M/2}< e^{5N}.
$$

どの固定次数の多項式時間でも足りない。**初回の待ち時間に指数下界が成り立つかは未解決**である。[利得ゼロが続く区間の長さの上限](open_chain/exponential/gaps_ja.md)は指数オーダーだが、その区間は時刻 0 から離れたところにも現れる。上界にはプレプリントの定理を、定数の改善には計算機援用を用いた。いずれも外部査読前の結果である。

### 初回より前に何が起きるか

十分大きい $N$ では、$0.0004\tau_N$ から $0.2\tau_N$ までの間に、低い周波数に偏りが現れる時刻が少なくとも $M/5000$ 個ある。それぞれの時刻から高々 1 だけ遡ると、周波数 2、4、6 の Fourier 係数の絶対値が同時に一定以上になる。位相に余弦が一つしかなくても、複素指数を取ると多数の Fourier 係数が現れる。この三つの偏りから、より早く正の利得を生むために必要な位相の条件が従うかは分かっていない。

[最新の結果と証明](open_chain/exponential/onset_bias_ja.md) · [全 7 編の HTML](open_chain/exponential/onset_bias_ja.html) · [下界の導出](open_chain/exponential/dilation_ja.md) · [English overview](open_chain/exponential/synthesis_en.md)

## 研究ノート

| 問い | 日本語 | English |
|---|---|---|
| メッセージと結合する回転でも順位は逆転するか | [検証ノート](log/verification/HP_nonmovable.pdf) | [Circuit tests](log/verification/HP_nonmovable_en.md) |
| 受信を 3 量子ビットに固定すると何が変わるか | [整数計数](size_scan/analysis/directions.md) | [Direction counts](size_scan/analysis/directions_en.md) |
| 忠実度の場所による差はどう変わるか | [Haar 回路](haar_scaling/calculation.md) | [Haar scaling](haar_scaling/calculation_en.md) |
| 線形射影の後に何が残るか | [残差](residual_scan/results/pilot4/residual_proof.md) | [Residual](residual_scan/results/pilot4/residual_proof_en.md) |
| 最適な測定木の切り替わりはどう影響するか | [切り替わり](residual_followup/analysis_ja.md) | [Switching](residual_followup/analysis_en.md) |
| 測定木同士の重なりから何が分かるか | [重なり](tree_correlation/tree_overlap_ja.md) | [Overlap](tree_correlation/tree_overlap_en.md) |
| 提案した 4 条件で十分か | [反例](four_conditions/proof_ja.md) | [Counterexample](four_conditions/proof_en.md) |

本資料は有限次元の量子情報模型に関する研究ノートで、解析的な導出は外部査読前である。ブラックホール情報パラドックスそのものの解決は主張していない。

## 引用と再利用

Tono, R. (2027). *Which output should a Hayden–Preskill decoder collect?* (v1.2.0) [Computer software]. Zenodo. [10.5281/zenodo.25857595](https://doi.org/10.5281/zenodo.25857595)

[GitHub リリース v1.2.0](https://github.com/Riku-Tono/The-black-hole-information-paradox/releases/tag/v1.2.0) · [全版共通 DOI](https://doi.org/10.5281/zenodo.25849224) · [旧版 v1.1.0 の DOI](https://doi.org/10.5281/zenodo.25855042) · [旧版 v1.0.1 の DOI](https://doi.org/10.5281/zenodo.25849225)

著者（Riku Tono）が作成したコードには MIT、研究ノート・図表・データには CC BY 4.0 を適用します。詳細は[ライセンス](LICENSE.md)をご覧ください。

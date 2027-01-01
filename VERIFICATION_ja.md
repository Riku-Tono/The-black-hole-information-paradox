# 検証と再現の手順

[日本語の概要](README_ja.md) · [English verification guide](VERIFICATION.md) · [検証スクリプト](verify.py)

## 検証範囲を選ぶ

以下はこのファイルがあるディレクトリで実行する。確認環境は Windows x64、CPython 3.13.17、NumPy 2.5.5、SymPy 1.14.0。依存パッケージは `python -m pip install -r requirements.txt` で導入できる。検算で使う assert を有効にするため、Python の最適化オプション `-O` は外す。

| コマンド | 確認する内容 |
|---|---|
| `python -B verify.py --manifest-only` | ZIP の展開後に、各ファイルを `SHA256SUMS` と照合する。標準ライブラリのみ。 |
| `python -B verify.py --bounds-only` | 初回時刻の下界と位相の相関に関する検算 15 本を実行する。標準ライブラリのみ。 |
| `python -B verify.py` | 一覧があればハッシュを確認し、6 量子ビットの例、順位の集計、方向の整数計数、全適応復号の回帰、制限付き模型の射影と方向微分を検算する。外部パッケージは NumPy のみ。 |
| `python -B verify.py --recompute` | 通常の検算に加え、保存標本とコードからブートストラップ区間を含む 27 個の CSV を再生成して照合する。式の検算に SymPy を使う。 |

下の 2 通りは成功すると最後に `PASS  All requested numerical checks completed.` と表示される。ファイルの欠落や数値の不一致、検算の失敗があれば終了コードが 0 以外になる。再集計は以前のキャッシュや比較元の CSV を置かない一時フォルダで実行する。列名、行数、各値を照合し、浮動小数点数には相対誤差 $10^{-9}$ または絶対誤差 $10^{-12}$ を許す。パス区切りは Windows と他の環境の違いを許容する。式ごとにさらに厳しい検査もある。

集計には保存済みの最適得点を利用する。すべての全探索や探索的なプログラムの再実行、解析的な証明の正しさの保証までは含まない。乱数からの再生成は末尾を参照。

## 一様開放鎖の検証

今回の[初回時刻と位相の偏り](open_chain/exponential/onset_bias_ja.md)に関する検算は `python -B verify.py --bounds-only` で実行する。成功すると最後に `PASS  15 checks of onset bounds and phase correlations.` と表示される。有理数による不等式の比較、有限群の恒等式、数値例を確認する。[初回時刻の係数 $0.14128$](open_chain/exponential/check_dilation.py) と[位相誤差の下界 $0.0458$](open_chain/exponential/check_cap.py) は個別に実行すると途中の値も確認できる。[証明 7 編の HTML](open_chain/exponential/onset_bias_ja.html) · [English overview](open_chain/exponential/synthesis_en.md)

追加で `python -B verify.py --open-chain` を実行すると、通常の検算に続いて次を確認する。`--recompute` と併用できる。C++17 コンパイラが必要で、ビルドは一時フォルダ内で行う。Windows では MSVC x64 を使い、必要なら `VCVARS64` に `vcvars64.bat` のパスを指定する。他の環境では `CXX` に符号付き 128 ビット整数と負数の算術右シフトに対応した 64 ビットの GCC または Clang を指定する。既定値は `c++`。

| ルートから個別に実行するコマンド | 確認する結果 |
|---|---|
| `python -B open_chain/example.py` | 時刻 4 の全出力。開放鎖での受信先変更は約 16.18 ポイント、半分の強さで両端をつないだ場合の出力 3 での適応利得は約 16.60 ポイント。 |
| `python -B open_chain/run_verify.py --small` と `python -B open_chain/run_verify.py` | [2、3 量子ビット](open_chain/general/small_ja.md)と [4 量子ビット](open_chain/README_ja.md)の全角度の検証で未判定 0 件。 |
| `python -B open_chain/all_lengths/certificate.py` と `python -B open_chain/all_lengths/crosscheck.py` | [全鎖長の証明](open_chain/all_lengths/README_ja.md)に関する有理時刻の例と目標位相、係数の独立検算。 |
| `python -B open_chain/exponential/target.py` | [指数上界の定数の改善](open_chain/exponential/sharper_ja.md)に使う 4 つの剰余類。 |
| `python -B open_chain/exponential/onsets.py` | [初回の境界](open_chain/exponential/onsets_ja.md)を鎖長 5〜10 で幅 $10^{-20}$ の区間に特定。 |
| `python -B verify.py --bounds-only` | 上記 15 本をすべて実行。[初回時刻の下界](open_chain/exponential/dilation_ja.md)、[初回以前の偏り](open_chain/exponential/precursors_ja.md)、[位相誤差](open_chain/exponential/cap_ja.md)などの有限計算。 |

[初回の待ち時間の上下界](open_chain/exponential/README_ja.md)は物理時刻の評価である。初回の指数下界は未解決。これらの検算は一般の解析証明の査読に代わるものではない。

## 照合する結果

### 1. 具体的な回路での順位逆転

```sh
python -B log/verification/hp_recovery.py
python -B log/verification/hp_nonmovable.py
```

- 等角 $\pi/8$ では出力 1 が 0.75 から 1 に改善し、出力 3 は 0.8535533906 のまま。最初のコードでは等角 101 点、独立角 11 × 11 点、可換パウリの順序を区別しない 45 組を検査する。厳密な逆転は 6 組、少なくとも一方で同点が 15 組、順位維持が 24 組。`--en` を付けると英語で表示する。[6 量子ビットの研究ノート](log/verification/HP_recovery_notes.pdf)
- 2 本目では 6、8、10 量子ビットの例を検査する。6、8 量子ビットの角度走査ではいずれも $11.25^\circ$ が適応復号の首位交代の境界。[走査表](log/verification/hp_sweep.csv)はデータ 906 行。[投入情報と結合する回転の例](log/verification/HP_nonmovable.pdf)
- [スクランブリング比較](log/verification/hp_scrambling.py)は複数の後期放射を受け取る別実験で、1 出力の順位比較とは復号器や評価量が異なる。単独実行は `python -B log/verification/hp_scrambling.py scrambling.json`。

### 2. Haar 回路での順位比較

[サイズ比較](size_scan/output/HP_size_summary.csv)には、全早期放射を使う 121,000 回路と、受信 3 本固定の追加対照 17,000 回路の計 138,000 回路を使った。同じユニタリーの再評価は一度だけ数える。[拡張解析](size_scan/analysis/results/measurements.csv)では $N=9,10$ の対照 2,200 回路を追加した。受信 3 本固定では新しい出力 1 本に早期放射 2 本を加える。

`python -B size_scan/analysis/count_dirs.py` で最大ノルムの方向を数えると固定 3,264、適応 57,767,424。これを使った極限の議論は受信 3 本固定かつ無限精度での順位に限る。[順位と忠実度差](size_scan/analysis/proof.html) · [整数計数](size_scan/analysis/directions.md)

### 3. 全適応復号と制限付き測定木の反例

全探索では回路ごとに全地点対で平均し、$H=4(A_j-A_k)$ を $D=Q_j-Q_k$ で切片なしに回帰する。制限付き模型では固定した 2 地点を使う。係数はサイズごとに一つ。区間推定では回路単位で復元抽出し、毎回係数を求め直す。左右は別の実験である。

| $N$ | 全探索の回路数 | 全探索の $d^3\widehat V$ | 制限付きの回路数 | 制限付きの $d^3\widehat V$ |
|---:|---:|---:|---:|---:|
| 2 | 50,000 | 3.2869 | — | — |
| 3 | 50,000 | 6.6582 | 10,000 | 1.9671 |
| 4 | 20,000 | 9.0937 | 10,000 | 2.2290 |
| 5 | 1,250 | 9.5233 | 5,000 | 4.4195 |
| 6 | 4（予備） | 7.2642 | 512 | 5.6757 |

- **全探索**では $N=5$ の順位表の 1,000 回路に、独立な 250 回路を追加した。[残差表](residual_scan/results/pilot4/residual.csv)の `R` が標本内の二乗平均、`d3R` が規格化残差。$N=2$ から 5 の[自然対数の傾き](residual_scan/results/pilot4/slopes.csv)は −1.72913、10,000 回の復元抽出による 95% 区間は [−1.74268, −1.71576]。[最初の 2 回路](residual_scan/results/pilot2/residual_proof.html)は[予備 4 回路](residual_scan/results/pilot4/residual_proof.html)に含まれる。4 回路の範囲 [6.798, 7.746] は丸め誤差のみ。いずれの予備値も主回帰には使わない。
- **制限付き模型**では[残差表](four_conditions/residual.csv)の `paired` が反例。$N=3$ から 6 の[底 2 の対数の傾き](four_conditions/slopes.csv)は −2.44262、5,000 回の復元抽出による 95% 区間は [−2.51127, −2.38215]。`both_F` は同じ回路、`peak_only` は別標本の対照。[検査量](four_conditions/probe.csv)は 1 地点の方向微分の推定値で、標準誤差は標本変動を表す。[4 条件の反例](four_conditions/proof_ja.html)

残差の上下界と方向微分の検査は別の量を扱う。有限サイズの傾きだけから漸近指数は決まらない。[Haar 積分](haar_scaling/results/Haar_proof_ja.html) · [測定木の切り替わり](residual_followup/analysis_ja.html) · [最適木の重なり](tree_correlation/tree_overlap_ja.html)

## 回路や資料を作り直す

まず展開直後のファイルを検証する。個別のスクリプトで表・標本・図を上書きする場合は別の作業コピーを使う。乱数種が同じでも線形代数ライブラリによって QR 分解の丸めが変わり得る。

- 初期のサイズ比較は [size_scan の手順](size_scan/README.md)に従って同ディレクトリで `stabilizer.cpp` をビルドし、`python -B run.py --out regenerated`、`python -B summarize.py --data regenerated --out regenerated_tables` の順に実行する。PCG64 の種は [27010581, N, m]。バッチ数を元の設定に合わせる。
- ほかの再生成方法は [Haar 回路](haar_scaling/README.md)、[6 出力の実装](N6exact/README_ja.md)、[残差解析](residual_scan/README_ja.md)、[制限付き模型](four_conditions/README_ja.md)を参照。元の全適応復号の 6 出力用全探索には Windows x64、AVX-512、BMI2 と表だけで約 9 GB のメモリが必要。`four_conditions` で `python -B exact.py --sizes` を実行すると、新規標本を保存せず C++ 実装を照合できる。
- 英語図の再生成には Pillow 12 以降と標準の場所にある Arial または DejaVu Sans を使う。ルートで `python -B haar_scaling/figure.py --en`、`python -B residual_scan/plot_residual.py`、`python -B four_conditions/figure.py --lang en` を実行する。日本語の図にはメイリオまたは Noto Sans CJK を使う。
- `python -B release.py` で[配布ファイル一覧](release-files.txt)から ZIP とチェックサムを作る。`--html` を付けると、先に Pandoc で英語の HTML を再生成する。数式は MathML、図は埋め込み。初期の日本語 PDF 2 本については、英語版で図の比較を数値表にまとめた。本文中の数値は配布標本に対応する。実験条件を変えた場合は再計算した CSV を参照する。

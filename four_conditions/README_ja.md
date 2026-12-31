# 4 条件と測定木の残差

[English](README.md) · [日本語原稿](proof_ja.md) · [English note](proof_en.md)

[証明と数値](proof_ja.html) の式 (2) が反例。Haar 回路を変えず、許す測定手順を制限した。全適応復号の反証ではない。各図表は新たに生成した標本からの推定値であり、式 (1) の証明は標本を必要としない。

## 手早い検算

Python 3.13、NumPy 2.5、Pillow 12 系以降での実行を想定。ここにあるファイルはすべてこのディレクトリを基準に読み書きする。Windows では起動済みの端末から実行できる。元の標本や CSV を手元に残す場合は展開先のコピーで再計算する。

```
python -B statistics_haar.py
python -B figure.py
python -B check.py
```

統計は NumPy のみで実行できる。図の生成には Pillow とメイリオ、または Linux の Noto Sans CJK を使う。区間は回路単位の復元抽出 5,000 回。出力は次の通り。

- [residual.csv](residual.csv) は残差と 95% 区間。paired が反例、both_F が両枝とも基底測定、peak_only が単一パウリの最大値だけを使う対照。Vloo は 1 回路ずつ除外して回帰後に評価した平均二乗誤差。
- [slopes.csv](slopes.csv) は各 N で等重みとした傾き。d2_log_reference_slope は同じ範囲に 1/(d² ln d) を置いた場合の比較値。
- [decomposition.csv](decomposition.csv) は回帰を引いた基底部分・増分・交差項、軸の変更率、同じ回路で比較した反例と両枝基底測定の差。
- [scaling.png](scaling.png) は反例と両枝基底測定だけを重ねた図。

## 標本から生成し直す場合

```
python -B exact.py --sizes 3 4 5 6 --threads 3
python -B peak.py --counts 6000 3000 1500 600 240
python -B statistics_haar.py
python -B figure.py
```

厳密列挙の高速化には C++17 が必要。Windows では Visual Studio 2022 の C++ ツールを使い、一時フォルダ内で DLL を生成し、終了時に解放する。必要なら環境変数 VCVARS64 に vcvars64.bat のパスを設定する。Windows 以外では c++ を使用。コンパイル済みの実行ファイルは同梱していない。

- exact_N*.npz は式 (2) 用。F と M は回路数 × 2 地点 × 3 出力軸の**非規格化トレース**。Q は回路数 × 2 地点。Q のみ直接相関を含む。seed と batch を保存。N=3,4,5,6 に対し 10000,10000,5000,512 回路。
- peak_N*.npz は別標本の極値対照。M、Q、seed を保存。1 回路ずつ生成。N=6,7,8,9,10 に対し 6000,3000,1500,600,240 回路。式 (2) と混ぜない。
- 同じ乱数種でも QR 分解の丸めは数値ライブラリで変わり得る。N=3,4 の明示的行列との照合や N=5,6 の別実装の検算のみを行うには python -B exact.py --sizes を使う。

## 全適応測定木との比較

式 (10) の検査は python -B probe.py で再現できる。Windows で対応 CPU を使う場合は末尾に --avx512 を追加できる。解凍時に four_conditions と haar_scaling を同じ階層に置く。旧計算の engine.py と stabilizer.cpp を使い、一時フォルダでビルドする。標本は exact_N3～5 の先頭部分を種とバッチから再生するため、これらの NPZ も必要。

- [probe.csv](probe.csv) は検査量の標本平均、標準誤差と左右の差分の平均。左右の差分は有限ステップによる数値誤差の検査に使う。統計的な信頼区間とは異なる。
- probe_N*.npz の low, high は各回路の左・右差分で、列順は反例・両枝基底・元の全適応測定木。地点 1 だけの方向微分を測っており、全最適化の残差推定には使っていない。

## 原稿と再配布用ファイル

[Markdown](proof_ja.md) と HTML は同内容。日英両版を同梱。HTML の数式は MathML で、図は埋め込み。再生成には Pandoc が必要。元の作業場所では Markdown から旧ノートを参照できる。配布版は以前の資料の相対リンクをファイル名の表示に変えてあり、今回の証明は単独で読める。

```
python -B build.py
```

build.py は HTML と再現一式の ZIP を作り直す。表の本文は本実験の固定値を掲載している。別の標本数・乱数種で再計算した場合は集計 CSV を参照する。

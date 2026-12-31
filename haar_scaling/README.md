# 全早期放射を使う適応復号

[English](README_en.md) · [日本語原稿](calculation.md) · [English note](calculation_en.md)

まず results/Haar_proof_ja.html を MathML 対応のブラウザーで開いてください。数式と図は埋め込み済みです。全探索の N=8,10,12 の実測値はありません。N=6 の全探索は 2 回路の予備計算です。

## 保存標本からの再集計

Python 3.13、NumPy 2.5.5 で確認しました。展開したディレクトリで以下を実行します。集計には C++ のビルドは不要です。cache 内のブートストラップ値は同じ試行数なら再利用するので、データを差し替える場合は新しい場所で実行してください。

    python analysis.py
    python moments.py
    python figure.py
    python report.py

2 行目は SymPy による有理式の検算です。3 行目は Pillow とメイリオまたは Noto Sans CJK を、4 行目は Pandoc を使います。図を作り直さない場合は 3 行目を省略できます。HTML を作る際は results/Haar_scaling.png が必要です。

- results/SD.csv は回路単位の標準偏差の二乗平均平方根とその 95% 区間。global が元の最大化、k1～k3 は測定を先に固定した比較。mean_sd は回路内標準偏差の単純平均。mean_score は回路・場所を通した忠実度の平均で、N=6 の global は丸め後の保存値を使いました。
- results/slopes.csv は自然対数と底 2 の等重み回帰。予備点を含めた参考値の nan は未推定です。pilot6.csv は全探索の各地点の丸め後の値、pilot_interval.csv は保守的な 95% 範囲です。
- results/projection.csv は相関二乗和の理論値との比較。results/frame_band.csv は 2 地点対の圧縮計算から得た範囲。results/gaussian.csv は極限係数の数値積分です。
- data/full_N*.npz は提供された全探索の A と同じ乱数から再計算した Q です。projection.py は保存済みデータを読み、無い場合のみ元プロジェクトの隣接フォルダー size_scan/data を参照します。data/extra_N5.npz は別系列の全探索 250 回路です。
- data/k123_Nn_i.npy は試行、場所、k の順。i は試行の開始番号です。frames_N*.npy は試行、k、同一部分空間の 2 基底の順に保存した地点差。normal_k*.npy はガウス入力に対する最大相関和の 1/4 です。
- data/audit.json は先頭回路の単精度・倍精度の差と、小規模直接計算の差です。

## 乱数から再計算するとき

大きな計算を始める際は data と cache が空の別の展開先を使い、保存済みデータを保持してください。比較実験にはプロジェクトから同梱した engine.py と stabilizer.cpp を使用します。実行ファイルは同梱していません。C++17 の例は以下です。

    cl /nologo /LD /EHsc /O2 /std:c++17 /fp:precise stabilizer.cpp /link /OUT:stabilizer.dll
    g++ -O3 -std=c++17 -fPIC -shared stabilizer.cpp -o stabilizer.so

Windows での実験では AVX-512 対応 CPU を使用し、cl に /arch:AVX512 /DVECTOR512 を付けました。OpenBLAS のスレッド数は 1～3。乱数は NumPy の PCG64 で、サイズ、試行またはバッチごとにスクリプト記載のシードを使います。

    python more5.py
    python run_haar.py 12,0,24 10,0,120 8,0,600 6,0,3000 12,24,64 10,120,240
    python frame.py 240
    python controls.py
    python verify.py

全探索の N=6 は N6exact/README_ja.md を参照してください。N=6 の全列挙コードは x86-64 の AVX-512、BMI2 等を使い、メモリを約 9 GB 使います。N=2～5 の元の測定値を乱数から作り直すには提供済み size_scan/run.py の --sizes 2 3 4 5 と同じ設定を使います。保存データによる統計と証明の確認には再生成は不要です。


# 放射の場所と順位逆転の解析資料

ZIP を展開した上で、概要は **analysis/results/pdf/HP_rank_mechanism.pdf**、数式を含む詳しい導出は **analysis/proof.html** を参照してください。後者は MathML を表示できるブラウザでオフライン閲覧できます。本文と付録は Markdown でも収録しました。作業ディレクトリは analysis フォルダの一つ上とします。

## 手元の数値だけで検算する

    python analysis/measure.py
    python analysis/count_dirs.py

1 行目は保存した全 140,200 回路を NumPy で再集計します。2 行目は受信 3 本の最大長の係数ベクトルを整数で数えます。2 行目は Python 標準ライブラリだけで動作します。

- data/nN_mM.npz は前回の主実験 121,000 回路と追加対照 17,000 回路、analysis/data/nN_m3.npz は今回追加した N=9,10 の 2,200 回路です。scores の軸は回路、出力、方式（固定、測定あり）の順です。前回の N=4,5 の受信 3 本の対照は同じ回路の restricted から読みます。一つの回路を二度数えません。
- analysis/results/measurements.csv は受信条件と N 別の測定結果です。full は全早期放射、m3 は受信 3 本固定。p は首位交代率、p_lo, p_hi は Wilson 95% 区間、rms_sd_* は回路内の場所間標準偏差の二乗平均平方根、rms_se_* はデルタ法の標準誤差、mean_sd_* は標準偏差の単純平均、d_rms_* は前者に 2^N を掛けたものです。
- centered_r は場所平均を回路ごとに引いた相関、pair_reversal は一様なペアの逆転率、random_3 は全三つ組内の首位交代率の平均です。gaussian_p, gaussian_pair は相関から得た記述モデルの値で、Haar 回路の測定値と区別してください。
- mean_decoder_gain は全候補での A−F の平均、mean_best_difference は各方式の最高値の差の平均、mean_reselect は場所の選び直しによる利益 L の全例平均、conditional_mean と conditional_median は交代時に限った L の平均と中央値です。median_lo, median_hi は二項分布の正規近似に基づく順位統計量での概算 95% 区間です。conditional_median_in_site_sd は交代時の L/s_A の中央値です。conditional_median_over_rms は L の条件付き中央値を全回路での S_A で割ったもので、両者の定義が異なります。
- min_lead は両方式・全試行で最小の首位と次点の差です。tolerance_1e8 は許容差 10 の −8 乗での交代件数。gap_gt_1e4 と gap_gt_1e3 は両首位差が 10 の −4 乗、−3 乗を超える交代件数。gain_gt_1e3 と gain_gt_1e2 は L が 10 の −3 乗、−2 乗を超える件数です。
- differences.csv はサイズを一つ増やしたときの交代率の差と個別 95% 区間、bounds.csv は理論上界と一様 Clifford の厳密値。gaussian_control.csv は測定あり・固定の復号を独立な正規相関ベクトルで評価した追加対照で、回路標本ではありません。magic_examples.csv と matrix_check.csv は解析例および追加 Haar 標本の別計算による検算です。

## 回路を生成し直す

前回のビルド方法、乱数、復号木の説明は親フォルダの README.md を参照してください。今回の ZIP では前回の主な計算ソースと結果を収録しました。前回の PDF、以前の集計表、旧標本の検算資料の完全な再現一式は、前回の配布 ZIP に収録されています。

今回の Python 3.13.17、NumPy 2.5.5、MSVC の実行では OpenBLAS、OpenMP、MKL をそれぞれ 1 スレッドに設定しました。親フォルダで stabilizer.cpp をビルドした後に以下を使います。

    python analysis/checks.py
    python analysis/checks.py larger
    python analysis/gaussian.py

analysis/larger.py は追加の N=9,10 を生成します。既存結果があると停止する設計なので、再生成する場合は別の展開先にデータ未格納の analysis/data を用意してください。回路 i ごとに PCG64 の SeedSequence([457901,N,i])、i は 0 始まり、複素ガウス行列を QR 分解し対角位相を補正しています。照合対象は各サイズの先頭回路です。analysis/gaussian.py は 512,000 行を一度作り、同じ行を異なる候補数で組み直します。二変量正規の記述モデルとは別の検査です。

レポートの再作成には python analysis/overview.py（ReportLab と Windows のメイリオ、Segoe UI）および python analysis/proof_html.py（Pandoc）を使えます。数値の解説文はここで配布する標本について記述しています。


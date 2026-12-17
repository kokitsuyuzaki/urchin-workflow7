# CLAUDE.md

## プロジェクト概要

バフンウニ（*Hemicentrotus pulcherrimus*）72h胚のバルクRNA-seq（Macrogen HN00293361、5サンプル、ペアエンド、レプリケートなし）を対象とした細胞型デコンボリューション。urchin-workflow4（48h cad/cont）の構成を流用している。

サンプル: `72h_gly`（対照）, `72h_BMP-MO`, `72h_BMP-RNA`, `72h_Nodal-MO`, `72h_Lefty-MO`

## ワークフロー実行

```bash
./run_all.sh   # qc → quantification → summary → deconvolution を順に実行
```

- download.smk: FASTQ（`data/sample_sheet.csv`）は取得済み。HPBase参照と STAR/Salmon インデックスは urchin-workflow4 の `data/hpbase*` へのシンボリックリンクで再利用しているため、index.smk は実行不要
- コンテナから urchin-workflow3/4 を参照するため `--singularity-args "-B /home/koki/urchin-workflow3,/home/koki/urchin-workflow4"` が必要

## workflow4 からの変更点

- `src/reference.R`（deconvolution.smk の `reference` ルール）: 参照 scRNA-seq から `sample == "cont-72h"` の細胞を抽出し `data/ref/{ref}/seurat_annotated.RData`（`seurat.obj`）を作成。最低細胞数未満の細胞型は除外
- 参照はワイルドカード `{ref}` で切り替え（出力は `output/hpbase/{ref}/{type}/`, `plot/hpbase/{ref}/{type}/`）
  - `integrated`: urchin-workflow3 `output/hpbase/integrated/seurat_annotated.RData`（Neuronsは1細胞型）、最低10細胞（Stomach_Intestine 除外）
  - `integrated_n`: urchin-workflow3n の `seurat_integrated_n.RData`（Neuronsを15サブタイプに分割）、`data/ref/` にコピー、最低3細胞
  - `integrated_n_min1`: integrated_n と同じだが細胞数で除外しない（最低1細胞）
  - `integrated_n_96h`: 少数4神経サブタイプ（Dorsal_esophagus, Cholinergic, Histaminergic, Ventral_esophagus）だけ cont-96h の細胞を追加（`src/reference.R` の第5・6引数）
  - `integrated_n_dapt`: 同じ4サブタイプだけ DAPT-72h の細胞を追加
  - 1〜3（min1/96h/dapt）は trim × dwls/bayesprism/scdc のみ実行（`TARGETS` で指定）。min1 は後に raw も追加
  - `integrated_n_min1_ver{1,2,3}` / `integrated_n_min1_ver{1,2,3}_mergeNonNeurons`（2026-12-07 追加）: 共同研究者の対応表 `data/261207 celltype修正版.xlsx`（ASCII 名のシンボリックリンク `data/celltype_merge.xlsx` 経由）で、min1 の神経15サブタイプを 10/7/3 分類に統合。`_mergeNonNeurons` は非神経細胞も `non-neurons` 1つに統合。`src/relabel.R`（rule `relabel`）が min1 参照のラベルだけを書き換え（細胞数・発現行列は不変であることを assert）、`data/ref/{ref}/celltype_map.tsv` に元ラベル→新ラベル→細胞数を出力。raw/trim × dwls/bayesprism/scdc
    - コンテナは C ロケールなので、日本語のファイル名・列名を読むため `src/relabel.sh` で `LC_ALL=C.UTF-8` を設定。列は位置（1列目）と `version{N}` で選ぶ
    - スペースや `/` を含むラベルは計算用に `_` に置換（例 `CBN-1_esophagus_and_lower_lip_neurons`）。表示名は celltype_map.tsv の `label` 列
    - SCDC はバルク2検体以上が必須なので、検体ごとの個別実行はできない（5検体まとめて推定）
    - 実行: `./run_neuron_merge.sh`（nohup で夜間実行、再実行すれば続きから）。最後に rule `collect`（`output/deconvolution_all.csv`）と rule `neuron_merge_report`（`src/neuron_merge_report.py` + `src/neuron_merge_report_template.html` → `report/neuron_merge_72h.html`）まで自動で走る。考察は `report/neuron_merge_findings.html` に手書きし、`python3 src/neuron_merge_report.py` を再実行すると差し込まれる
  - 神経のみの参照 `neurons_n` は、胚全体のバルクに対して不適切（Query は胚全体）なので削除した。元データ `data/ref/seurat_annotated_neurons_n.RData` は細胞数確認用に残している
  - Snakefile の params を変えると既存結果が再計算されるので、`--rerun-triggers mtime` を付けて実行する（run_all.sh には設定済み）
- `src/bulk.R`: サンプル数・名前を featureCounts のカラム名から自動取得するよう汎用化（全サンプルで非ゼロの遺伝子のみ使用）
- `src/Functions.R`: workflow4 に残っていた別プロジェクトのサンプル定義を削除
- `src/collect.R`: 全デコンボ結果を `output/deconvolution_all.csv` に集約

## 解析結果の要点（2026-12-04 時点）

- 外胚葉組成（integrated, DWLS, trim）は DV 摂動の既知表現型どおり（BMP-RNA で反口側外胚葉 74%、BMP-MO/Lefty-MO で口側外胚葉増、Nodal-MO で口側外胚葉 0%・繊毛帯 51%）。マーカー CPM も同方向
- DWLS / BayesPrism / SCDC は raw と trim でほぼ一致（r≈1）。MOMF は検体間差が出ず再現性も低い（raw/trim r=0.48–0.90）ため解釈対象外
- 神経サブタイプ参照（integrated_n）では、サブタイプ別の比率は信頼性が低い
  - BayesPrism/SCDC で Uncharacterized-1/2 が胚の 30〜50% と過大。Uncharacterized-1 は口側化胚、-2 は反口側化胚で増え、外胚葉の DV シグナルを拾っていると考えられる
  - 少数4サブタイプ（共同研究者 谷口先生の依頼で 1. 除外なし / 2. +cont-96h / 3. +DAPT-72h を比較、2026-12-04）:
    - Dorsal_esophagus: 多くの組み合わせで BMP-MO・Lefty-MO（・Nodal-MO）で増え、BMP-RNA でほぼ0。ただし値は 0〜47% と参照・手法依存。+DAPT では過大（SCDC で対照でも15%、BayesPrism は全検体 10〜14% で差なし）
    - Ventral_esophagus: SCDC で BMP-MO・Lefty-MO 6〜8%（対照2%、BMP-RNA/Nodal-MO ≈0）。+DAPT 以外で共通
    - Cholinergic・Histaminergic: ほぼ1%未満で判断不能
  - 外胚葉組成はどの integrated_n 系参照でも integrated と同じ傾向
- **採用: `integrated_n_min1`**（2026-12-04 ユーザー判断）。共同研究者向けには min1 の結果だけを見せ、96h/DAPT 補完は「うまくいかなかった」と一言添える方針。共有用 zip: `plot/hpbase/urchin72h_deconvolution_20261204.zip`（レポート HTML ＋比率の xlsx）
- 共同研究者は in situ で背腹摂動胚の遺伝子発現を見ており、デコンボ結果と比較したい意向。in situ の遺伝子リストがあればバルク CPM の表を追加すると比較しやすい（未着手）
- ../urchin-workflow4（48h）でも integrated_n 系 1〜3 参照での追加解析を予定（プロンプトはユーザーに渡し済み）。ただし参照は72h細胞なので段階がずれる

## 神経サブタイプ統合（ver1〜3）の結果（2026-12-07）

- 6参照 × raw/trim × 3手法 = 36件を実行し、全件成功（`deconv_merge.log`、約1時間10分）。レポート `report/neuron_merge_72h.html`（考察は `report/neuron_merge_findings.html`）
- 推奨は **ver2（7分類、非神経は統合しない）**。ver1 とは3クラスにそろえるとほぼ同値
- `_mergeNonNeurons` は破綻（SCDC で神経100%、BayesPrism 63〜75%）。解釈対象外
- ver3 は CBN-1 系をまとめすぎて DWLS/SCDC で 0% になり、増減が消える
- 分類を減らしても手法間のばらつき（神経全体で約36ポイント）は減らない
- CBN-2 は BayesPrism/SCDC で 13〜51%、反口側外胚葉と強く逆相関（Uncharacterized-1/2 の問題を持ち越し）
- 一致した傾向: CBN-1 系と Esophagus_neurons が BMP-MO・Lefty-MO で増え、BMP-RNA で減る（DWLS と SCDC、BayesPrism は小さい）
- 対照 gly の期待値（参照中の細胞割合）との比較では DWLS が最も近い（神経全体 期待4.9% に対し DWLS 2.4%、BayesPrism 32.6%、SCDC 27.5%）。レポートの「対照での期待値との比較」節
- Anterior_serotonergic_neurons（参照9細胞）が対照で0%になる問題は未解決（ver1 でも gly は全手法0%）。マーカー（TPH 等）の CPM 比較が代替案

## 階層的デコンボリューション（2026-12-10）

- `workflow/hdeconvolution.smk`（`./run_hdeconvolution.sh`）。コンテナ `docker://koki/hierarchical-deconv:20261208`（R 4.6.2: HiDecon 0.3.2, MuSiC 1.0.0, ADAPTS 1.0.22 / Python 3.14: hide-deconv 0.4.5 in /opt/hide-venv、Seurat なし）。イメージは再構築しない
- 参照は integrated_n_min1 を rule `hdecon_export`（omnideconv コンテナ、`src/hdecon_export.R`）で疎行列 `data/hdecon/ref/`（counts.mtx, genes.tsv, cells.tsv）に書き出して使う。Level1 = 非神経16＋Neurons（17、予測表と同名）、Level2 = 非神経16＋神経15サブタイプ
- 手法: HiDecon（`src/hidecon.R`）、HIDE-deconv（`src/hdecon_hide.py`、細胞数割合と RNA割合 `*_rna.tsv` の両方）、ADAPTS（`src/adapts.R`、learned/specified tree × DCQ/nnls）。MuSiC は参照が1サンプル（cont-72h）のみで実行不可（music_basis が2サンプル以上を要求）。個体情報は捏造しない
- 出力 `output/hpbase/hdecon/{type}/{method}/`（level1, level2, neuron_conditional, params, versions）、比較 `.../comparison/`（`src/hdecon_compare.py`）、図 `plot/hpbase/hdecon/{type}/fig1〜4`。動作確認の記録は `test/hdeconvolution/README.md`
- 共同研究者（谷口先生）の予測（gly=1 の相対比、NA と 0 は区別、確認中2型は評価対象外）: `data/hdecon/expected_17.tsv`, `expected_neuron13.tsv`。13分類は15サブタイプのうち13と1対1、Uncharacterized-1/2 は予測なし（統合・除外しない）。**誤り（2026-12-17 共同研究者から指摘）**：13分類の Ciliary band neurons は Ciliary_band_neurons ＋ Uncharacterized-1 ＋ Uncharacterized-2 の統合（12/07 の対応表の CBN-2 と同じ、参照 131 細胞＝胚の 2.8%、神経の 57%）。既存結果は再計算しない（共同研究者の了承済み）。96h の解析では統合して比較する
- 結果: HIDE-deconv のみ予測と比較可能（17分類 MAE 0.37、方向一致 0.70、DWLS と同程度。Anterior serotonergic が gly 0.36% と初めて非0）。HiDecon は破綻（外胚葉0%、神経30%）、ADAPTS は5検体が2パターンにしか分かれない。神経13分類はどの手法も弱い。HIDE-deconv は1スレッドで約2時間
- 遺伝子名: Seurat は feature 名の "_" を "-" に変換するため、既存 omnideconv 結果はバルク遺伝子の約6割（9,261）しか使っていなかった。hdecon 系は bulk 側を変換して使う。既存結果は上書きせず、`workflow/deconvolution_harmonized.smk`（`./run_deconvolution_harmonized.sh`、`src/harmonize_bulk.py`）で integrated_n_min1 × {trim,raw}_harmonized × DWLS/BayesPrism/SCDC（celltype のみ）を別途実行（約16,100遺伝子）
  - 2026-12-11 に integrated と ver1〜3 ± mergeNonNeurons にも拡張（計 48 件）。修正版レポート `report/neuron_merge_72h_harmonized.html`（`python3 src/neuron_merge_report.py <out> _harmonized report/neuron_merge_findings_harmonized.html`）、xlsx は `src/neuron_merge_xlsx.py <out> _harmonized`。修正版では 12/07 の「CBN-1 系が口側化胚で増える」は再現せず、「食道神経が増える」は SCDC/BayesPrism で残った
  - 共同研究者（谷口先生）への送付物: `plot/hpbase/urchin72h_update_20261211.zip`（README.txt、1_gene_fix/ 修正版レポートと xlsx、2_hierarchical/ 図1〜4 と `src/hdecon_xlsx.py` の xlsx）。結果の要約は `docs/results_20261211.md`（公開リポジトリなので予測表そのものは載せない）
  - gly = 0 の組の向きの補完判定（2026-12-11、`src/hdecon_compare.py` の `relative_pseudo`・`*_dir` 列、fig4 の灰色の棒）: gly = 0 のときだけ参照1細胞ぶん（胚全体 1/4,615、神経内 1/228）を足して増減の向きを判定。判定できる組は増える（修正版 DWLS 12→19/44）が、方向一致は上がらない（0.58→0.47）。gly 0 の型は「減少」と判定できないため
  - 結果（2026-12-11）: 既存行は不変（collect 後に照合済み）。DWLS は gly の口側外胚葉 4.6→12.7%、神経全体 4.2→5.3%（期待 4.9%）となり、予測との一致が改善（17分類 MAE 0.70→0.37、方向一致はほぼ同じ）。BayesPrism は改善せず（神経 39〜46%）。セロトニン神経は DWLS で gly 0% のまま

## 出力

- `output/deconvolution_all.csv`: 全結果（ref × type × method × level）。`src/collect.R` を omnideconv コンテナ内で実行して作成（ホストの R では Seurat が読めない）
- `plot/hpbase/{ref}/{type}/{method}_{celltype,cluster}.html`: omnideconv の plotly 図
- `report/deconvolution_72h.html`: まとめレポート（単体 HTML、共同研究者に渡せる。神経サブタイプ節は参照1〜3・手法・胚全体%/神経内%を切り替え可能）。claude.ai artifact `W6Lm8bz469Vc6mGxvoiU1A` にも公開
- `report/*.html`（qc, quantification, summary, deconvolution 等）: `workflow/report.sh` による Snakemake レポート。DAG 図は `workflow/dag.sh`

## RareDeconv PoC（2026-12-11）

- `workflow/raredeconv_poc.smk`（`./run_raredeconv_poc.sh`、127 ジョブで約 10 分）。報告書 `docs/raredeconv_poc.md`、中核の関数 `src/raredeconv_functions.R`、単体テスト `test/raredeconv_poc/test_functions.R`（射影、α の両端、FWL、正則化つき回帰、QR で縮約した NNLS の一致を確認）。コンテナは `koki/hierarchical-deconv:20261208`（Matrix・irlba・nnls・quadprog）。図はホストの python3（`src/raredeconv_plot.py`）。`plot/raredeconv_poc/fig4*` は予測を含むので gitignore 対象
- モデル：M0 NNLS / M1 重み付き / M2 平均 Deflation / M3 部分空間 Deflation（平均 + 細胞型内 PCA の軸）/ M4 Soft / M5 重み付き Soft / R 正則化つき同時回帰。H は RNA fraction
- Phase 2 は細胞の 3 分割（ref/eval、ref 内で inner_ref/tune）で選択と評価を分離。セロトニン神経は評価用に 3〜6 細胞しかない
- 結論は **No-Go（再検討）**。同じプラットフォーム上の主要型の変動に対しては、Deflation で RMSE が約半分になる。しかし偽陽性は減らず、遺伝子ごとのプラットフォーム差には逆効果。実データでは再構成誤差が 0.76〜0.90（gly バルクと参照の合計の相関 r = 0.46）で、推定値は解釈できなかった。次の候補は、遺伝子ごとの倍率の同時推定、または gly を基準とした比で推定する方法
- `src/raredeconv_pseudobulk.R` で、R の `sample(x)` が長さ 1 のとき 1:x から抽出してしまう問題を踏んだ（修正済み）。`pkill -f` は自分のシェルにも当たるので使わない

## RareDeconv PoC2（2026-12-11）

- `workflow/raredeconv_poc2.smk`（`./run_raredeconv_poc2.sh`、164 ジョブで約 25 分）。報告書 `docs/raredeconv_poc2.md`、関数 `src/raredeconv2_functions.R`（PoC1 の関数を読み込む）、テスト `test/raredeconv_poc2/`（15 項目 PASS）。図 `plot/raredeconv_poc2/fig1〜3`（ホストの python3 `src/raredeconv2_plot.py`）、fig4 は予測を含むので gitignore
- プラットフォーム差の原因：gly と参照の合計の log2 比の IQR 2.1（バルク間は 0.5〜0.7）、遺伝子ごとの倍率で組成ではない。exon 長は R² 0.07（傾き 0.35）で TPM は補正しすぎ。候補は featureCounts のマルチマップ除外（Rpl30 など）、未検証
- 補正 P2（gly / 参照の比を遺伝子ごとの g とする）+ M5（Deflation）が pseudo-bulk の platform 条件で RMSE 0.74 → 0.41（Oracle 0.37）。実データで gly 以外の再構成誤差 0.8〜0.9 → 0.2〜0.4、係数の合計 0.2〜0.4 → 0.9。ただし gly が学習データなので gly 以外の希少型が 0 に寄る偏りがある。FPR は 0.27 に悪化
- P2 の g は切り詰めない（clip 8 は実データで失敗、`output/raredeconv_poc2/firstrun_clip8/`）
- P3（g と H の同時推定）は No-Go（罰則で希少型 50%、罰則なしでも状態変動を g が吸収）。比のモデルは R1 が補正なし R0 より大幅に良く、R3・R2 は効果なし
- 判断：A 補正 条件付き Go、B Deflation 条件付き Go、C 比のモデル R1 部分的に Go。予測との一致は DWLS・HIDE と同程度で上回らない

## RareDeconv PoC3（2026-12-11）

- `workflow/raredeconv_poc3.smk`（`./run_raredeconv_poc3.sh`）。報告書 `docs/raredeconv_poc3.md`、関数 `src/raredeconv3_functions.R`（PoC1・PoC2 の関数を読み込む、変更なし）、テスト `test/raredeconv_poc3/`（33 項目 PASS）。図 `plot/raredeconv_poc3/fig1〜4`（`src/raredeconv3_plot.py`）、fig5 は予測を含むので gitignore
- 評価はホストの python3：`src/raredeconv3_eval.py`（検出の指標、cal 部分の null で閾値を較正＝F2）→ `src/raredeconv3_select.py`（tune で選択、eval で報告）、`src/raredeconv3_boot_eval.py`（F4）、`src/raredeconv3_real_compare.py`（実データと予測の一致）
- pseudo-bulk は新しい種（tune 300 + 分割、eval 400 + 分割）、12 条件、主要型の細胞を cal と test で分けた。1 ジョブ 3〜7 分（run）、combo（hdefl）は約 17 分
- 結果：Deflation（M5 cum80）＋ P2 / P4 補正＋較正した閾値で、検出限界は RNA fraction 約 1%（FPR ≤ 5%、感度 0.8）。0.2% のセロトニン神経は検出不能。P6（特徴量で g を予測）、F3、F4（参照細胞 bootstrap）は不要
- 外れ値遺伝子では射影を固定した M5 が破綻する（射影が外れ値を全遺伝子に広げる）。重みで射影を組み直す Huber（`huber_defl`、σ は外側ループで再推定）で回復するが、P2 と組み合わせると較正 FPR が 8〜9%
- 実データ：P2 の gly 残差 0 は循環（自分を除く P5 では 0.47）。M5 の神経全体は 4〜7% で安定。予測との一致は DWLS・HIDE と同程度で、No-Go。パッケージ化はしない
- Phase 8：バルク（`src/bulk.R`）は同名の遺伝子座を `make.unique` で分け、参照（workflow3 `src/seurat.R`）は合計している（Hp-Odadc3L3-like など）。バルクは鎖非特異的で、逆鎖の重なり（Hp-Rpl30）は featureCounts が ambiguous で捨てる。Cell Ranger は Include introns = True。どれを直しても log2 比の IQR は 2.06 → 1.9 程度で、ずれは少数の高発現遺伝子に集中（Hp-Odadc3L3-like の 10x リードは 18S rRNA 様の配列）
- Snakemake は `--rerun-triggers mtime` なので、スクリプトを変えたときは `-R {rule}` で再実行する。`type_pca3` は bootstrap で同じ細胞ばかり引くと PC が 0 本になる（`paste0("PC", integer(0))` が "PC" を返す問題を修正済み）

## RareDeconv PoC4（2026-12-12）

- `workflow/raredeconv_poc4.smk`（`./run_raredeconv_poc4.sh`、並行実行は `--nolock`）。報告書 `docs/raredeconv_poc4.md`、関数 `src/raredeconv4_functions.R`（`huber_defl4` = Huber deflation、`huber_joint` = Huber 同時回帰）、テスト `test/raredeconv_poc4/test_functions.R`（19 PASS）。図 `plot/raredeconv_poc4/fig1〜6`（`src/raredeconv4_plot.py`）、fig7 は予測を含むので gitignore
- 前処理：Q1X1（遺伝子座ごとの合計 ＋ rRNA 様リードの Hp-Odadc3L3-like を除外）を基準。集計方法の変更（全長、マルチマップ）は効果なし
- 最終候補 C0〜C7（`fit/final/`、`summary_final/`）。C5（Huber deflation ＋型内 PCA）と C7（Huber 同時回帰）は FWL で同じ解、時間・メモリも同じ。C1 ≈ C4。推奨は C6（Huber deflation ＋発現上位の遺伝子の除外、C5 と同精度で 3〜4 倍速い）
- FPR 5% はどの較正（T0〜T5、T4 bootstrap）でも Huber では未達（cal と test の陰性のずれ、細胞のサンプリング由来）。統計的検出は No-Go、パッケージ化も No-Go
- PBMC（Kang 2018）：外れ値遺伝子のない条件では DWLS・BayesPrism・HIDE と同程度、外れ値遺伝子の条件で Huber だけが崩れない。plat_stim の DC FPR 100% は SCDC・HIDE（P2）でも起きる。BayesPrism・SCDC には整数でない P2 補正値を入れない
- 実データ：P2 では gly が補正の学習データなので gly の値は参照の組成そのもの（循環）。gly との比は P4 で見る。セロトニン神経（約 0.2%）は検出限界（0.5〜2%）の外
- pandas で tsv を読むときは `keep_default_na=False, na_values=["NA", ""]`（role の "null" が NaN になる）。ホストの R には nnls がないので、R スクリプトは `singularity exec .snakemake/singularity/a7baee9584f237365eb5a65b7bb2a2d5.simg src/raredeconv.sh script.R ...` で実行

## RareDeconv PoC5（2026-12-13）

- `workflow/raredeconv_poc5.smk`（`./run_raredeconv_poc5.sh`）。報告書 `docs/raredeconv_poc5.md`、関数 `src/raredeconv5_functions.R`（J・Schur 補行列・勾配・重みの最適化）、テスト `test/raredeconv_poc5/test_functions.R`（43 PASS）。図 `src/raredeconv5_plot.py`、fig7 は予測を含むので gitignore
- 公開データ：Baron 2016（GSE84133）、Tabula Muris droplet の Kidney・Marrow（figshare 5968960）を `data/raredeconv_poc5/public/` に取得。`src/raredeconv5_prep_public.R` で Kang・ウニと共通形式に
- Phase 2〜3（`src/raredeconv5_ident.R`）：leave-one-donor-out の pseudo-bulk で、誤差は細胞サンプリング＋組成×mismatch＋ドナーの偏り c'δW h に完全に分解できた。参照だけの理論 SD は順位の予測（C 0.74〜0.82）には使えるが、GLS では絶対値を 2.4〜5.5 倍過小評価
- 幾何的な識別性の最大化（D6・D9）は No-Go。GLS（誤差分散の逆数）＋ Huber deflation（G3〜G5、`src/raredeconv5_kang_bench.R`）が PBMC で C5・C6 と同等以上、30〜250 倍速い。参照ドナーのジャックナイフ閾値で FPR は下がるが制御は未達。ウニ実データは改善なし。パッケージ化は No-Go

## RareDeconv PoC6（2026-12-13）

- `workflow/raredeconv_poc6.smk`（`./run_raredeconv_poc6.sh`）。報告書 `docs/raredeconv_poc6.md`、関数 `src/raredeconv6_functions.R`（構造化共分散 Σ = D + LL^T を Woodbury で扱う `lr_cov` など、潜在変動係数つき Huber）、テスト `test/raredeconv_poc6/`（PoC5 の誤差モデル 20 PASS、関数 35 PASS）。図 `src/raredeconv6_plot.py`、fig7 は予測を含むので gitignore
- R スクリプトは `src/raredeconv6.sh`（`Rscript -e "source(...)"`）で実行する。`Rscript file.R` は実行中にファイルを少しずつ読むので、実行中に編集すると壊れる
- 多ドナーの公開データ（CELLxGENE）：OneK1K 300 ドナー、Perez 2022 SLE 218 ドナー（`data/raredeconv_poc6/public/`、22 GB、gitignore）。評価・較正・参照のドナーを分ける。1 ジョブ約 40 分・約 10 GB。MuSiC は計数行列を密にするので OneK1K は n_ref 20 まで
- 結果：型ごとの低ランク共分散（V4、Ledoit–Wolf 版 V4lw）は参照ドナー 10 人以上で V1・V2（PoC5 GLS8）より良い。R3（潜在変動係数つき Huber）は PoC5 G4 より RMSE 20〜46% 小さい。理論 SD は依然 2〜3 倍過小（原因はドナー間変動の高次元性と、組成 × 不一致の項の欠落）。ドナー単位の split conformal（T5、較正ドナー 19 人以上）で健常の FPR ≤ 5%、未知の条件（SLE）では 9〜17%
- 既存手法：MuSiC は AUROC 0.72〜0.78 で明確に劣る。DWLS・BayesPrism・HIDE は OneK1K の 1 設定だけ（1 回 3 時間前後）で、0.5% の感度が低い
- ウニ：ドナーがないので条件間（時間・DAPT）の発現差を部分空間に使った。改善は誤差の範囲
- 判定：A 条件付き Go、B 部分的、C Go、D Go、E No-Go、F 条件付き Go、G 保留、H 部分的。パッケージ化は No-Go（保留）

## RareDeconv PoC7（2026-12-14）

- `workflow/raredeconv_poc7.smk`（`./run_raredeconv_poc7.sh`）。報告書 `docs/raredeconv_poc7.md`、関数 `src/raredeconv7_functions.R`（組成依存共分散 Σ(h)、低ランク＋残差対角 `type_blocks7`・`assemble7`、FGLS `fgls7`、`huber_outer7`、細胞射影の分散、交差適合の τ²(h)、κ、重み付き conformal）、テスト `test/raredeconv_poc7/test_functions.R`（31 PASS）。図 `src/raredeconv7_plot.py`（fig1〜6、figS1）、fig7 は予測を含むので gitignore
- **重い計算はログインノード（elwood）で実行しない。** 2026-12-14 に PoC7 のジョブで elwood のメモリが枯渇し、管理者が強制再起動した。`run_raredeconv_poc7.sh` は Snakemake の `--cluster "sbatch -p mem ..."` で Slurm の `mem` パーティション（n010、32 コア、1.5 TB）に投げる。ログインノードでは Snakemake 本体と数秒の集計（localrule）だけ。`srun` の対話実行は `mem` では拒否される（`sbatch` は可）
- メモリ：多ドナー評価 1 ジョブ 28〜65 GB（OneK1K 96 GB、腎臓 64 GB を要求）、DWLS・BayesPrism 32 GB
- 公開データ：膵島・腎臓（CELLxGENE）、Monaco 2019 の PBMC バルク（GSE107011）＋フローサイトメトリー（補足表 S13）を `data/raredeconv_poc7/` に（gitignore）
- 結果：組成依存（A）・細胞射影の分散（C）・新しい Huber（R5・R7、D）は No-Go。低ランク＋残差対角は人工データで理論 SD の過小評価を解消するが、実データでは 2〜4 倍が残る（B 部分的）。交差適合の予測 SD ＋ κ 較正（較正ドナーだけ）で SD 0.8〜1.0 倍、検出限界 2 倍以内（E 条件付き Go）。同じ組織のアトラス（OneK1K）から型ブロックを移植すると参照 1 人で AUROC 0.86 → 0.95（G 条件付き Go）。DWLS・BayesPrism・HIDE より 5/6 設定で AUROC、全設定で感度が上（H 条件付き Go）。実バルクで pDC・cDC の相関の順位は再現、閾値は較正できない（I 部分的）。未知の条件の FPR は条件別の較正で 6〜8%（F 部分的）。ウニは改善なし（J No-Go）
- 推奨：多ドナーは S8t k10（構造化 GLS）、外れ値・実バルクは PoC6 R3、少数ドナーはアトラス移植 S8x_tx、検出は S8t ＋ T5、事前診断は交差適合の予測 SD ＋ κ。パッケージ化は No-Go（保留）、論文化は条件付き
- BayesPrism の出力は RNA fraction（2.0 のコードで θ はリードの割り当て）。`rmultinom` は整数でない値を切り捨てるので、TPM は round(TPM × 20) で渡した

## RareDeconv バルクのレプリケイト数の検証（2026-12-16）

- `workflow/raredeconv_replicate.smk`（`./run_raredeconv_replicate.sh`、Slurm `mem` に sbatch、同時 4 ジョブ、`--nolock`）。報告書 `docs/raredeconv_replicate.md`、実験研究者向け要約 `docs/raredeconv_replicate_wet_summary.md`（数式なし、scRNA-seq 追加を前提にしない）。関数 `src/rdrep_functions.R`、テスト `test/raredeconv_replicate/`（17 PASS）。集計 `src/rdrep_summary.py`、図 `src/rdrep_plot.py`（fig1〜7、fig2・fig3 はウニのパネルを含むので gitignore）
- 方法：M1 個別、M2 推定値の平均、M3 平均プロファイル、M4 同時 Huber、M5 部分プーリング、M6 中央値など。閾値は同じ R・方法の較正 null の 95%。公開データの較正は較正ドナー ≥ 5R のときだけ有効
- 結論：レプリケイトが減らすのは独立な誤差だけ（参照の偏り・共通のプラットフォーム差は減らない）。ウニ 72h 参照のセロトニン神経 0.3% の感度は R = 1 で 0.4〜0.5、独立な変動が主なら R = 3 で約 0.8、R = 5 で 0.9 超、共通の変動が主なら R = 10 でも 0.6 前後。96h 参照は 72h より悪い。条件間の 3 倍変化は R = 5〜6 で検出力 0.8。3 本は最低限、比較目的なら 5〜6 本。M4/M5 は M2/M3 と同程度、中央値は外れ検体で崩れる
- Snakemake の `--cluster` は scancel したジョブを検知できず本体が待ち続ける。その場合は本体を PID 指定で止める
- PoC8 の SCDC ENSEMBLE は omnideconv 内の `utils_big_as.matrix` がリストで無限ループするため実行しない（2026-12-16、`workflow/raredeconv_poc8.smk` にコメント）

## RareDeconv 参照の補強（Reference Augmentation、2026-12-16）

- `workflow/raredeconv_augmentation.smk`（`./run_raredeconv_augmentation.sh`、Slurm `mem` に sbatch、同時 8 ジョブ、`--nolock`）。報告書 `docs/raredeconv_augmentation.md`、関数 `src/rdaug_functions.R`（`rdrep_functions.R` 経由で PoC1〜8 を読み込む。S1 細胞のプール、S2 サンプル等重み、S3 縮小 λ）、テスト `test/raredeconv_augmentation/`（17 PASS）。pseudo-bulk `src/rdaug_urchin.R`（1 ジョブ約 10 分・2.4 GB）、類似度 `src/rdaug_similarity.R`、実バルク `src/rdaug_realbulk.R`、集計 `src/rdaug_summary.py`、図 `src/rdaug_plot.py`（fig5 は予測を含むので gitignore）
- 対象は 96h（主）・72h（補助）。参照の半分の細胞を評価用に分け、同じ bulk を全構成で推定。ell と事前の h0 は対象時点だけから作る
- 結論：cellsamp では補強の効果なし。セロトニン神経 2 型だけを cont-72h（+48h）の S2 で補強すると時間ずれの誤差モデル（mid/opt）で 0.3% の感度が約 2 倍（ただしその誤差モデルは 96h–72h の差から作っているので一部循環）。全細胞型の統合（B2_S1）、神経 15 型の補強（C3/D3）、DAPT 主体の補強は悪化。96h は 72h 並みにならない。推奨は A（cont-96h のみ）を主、C1_S2/C2_S2 を併記
- Snakemake 本体を `--nolock` で 2 つ起動すると同じジョブを重複投入する。1 つだけにする

## RareDeconv PoC9（階層的な縮小 H1・頑健な遺伝子選択 H2、2026-12-17）

- `workflow/raredeconv_poc9.smk`（`./run_raredeconv_poc9.sh`、Slurm `mem`、同時 12 ジョブ、`--nolock`）。報告書 `docs/raredeconv_poc9.md`、関連研究 `docs/raredeconv_poc9_literature.md`、総括 `docs/raredeconv_final_summary.md`。関数 `src/raredeconv9_functions.R`、構成 `src/raredeconv9_configs.R`（44 構成＋事後のアブレーション `CFG9_ABL`）、テスト `test/raredeconv_poc9/`（21 PASS）。集計 `src/raredeconv9_summary.py`、図 `src/raredeconv9_plot.py`（fig6 は gitignore）
- 結論：H1 は No-Go（効果は無関係な型・置換細胞への縮小で再現）。神経全体の過大推定（+8〜12 ポイント）は、細胞数の少ない型の標本分散に下限 v_eff を入れるだけ（VF、λ = 0）で約 0〜2 ポイントに減る（セロトニン神経の感度と引き換え）。H2 は公開データで 0.5% の感度 +0.03〜+0.16 だが、特異性だけ・安定性だけと同等で、ウニ・プラットフォーム差では効かない。組み合わせは悪化。DAPT 補正（Phase 9）も No-Go。96h の対象には 72h の全細胞の参照の方が 96h の半分より良い（細胞数の効果、cellsamp の場合）
- **`-R rule` は使わない。** `--rerun-triggers mtime` の下で関数ファイルを編集した後に `-R test9` を実行すると、下流の 86 ジョブが再実行対象になり出力が削除された。失敗したジョブは出力ファイルを明示して再実行し、dry-run の総数を確認してから起動する。単体テストは sbatch で直接実行する
- Snakemake のワイルドカードが `_` を含む値で曖昧になる（`72h_other_all` → t = `72h_other`）。`wildcard_constraints` を付ける
- DWLS（`DWLS::solveDampenedWLS`）は 4,000 遺伝子で 1 構成約 30 分（1 ジョブ 14 構成で約 4 時間・5.7 GB）。DWLS でも H1・H2 は BASE を上回らない。神経全体の過大推定は DWLS では +1 ポイント前後で、GLS 固有

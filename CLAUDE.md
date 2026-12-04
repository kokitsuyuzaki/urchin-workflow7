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
  - 1〜3（min1/96h/dapt）は trim × dwls/bayesprism/scdc のみ実行（`TARGETS` で指定）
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

## 出力

- `output/deconvolution_all.csv`: 全結果（ref × type × method × level）。`src/collect.R` を omnideconv コンテナ内で実行して作成（ホストの R では Seurat が読めない）
- `plot/hpbase/{ref}/{type}/{method}_{celltype,cluster}.html`: omnideconv の plotly 図
- `report/deconvolution_72h.html`: まとめレポート（単体 HTML、共同研究者に渡せる。神経サブタイプ節は参照1〜3・手法・胚全体%/神経内%を切り替え可能）。claude.ai artifact `W6Lm8bz469Vc6mGxvoiU1A` にも公開
- `report/*.html`（qc, quantification, summary, deconvolution 等）: `workflow/report.sh` による Snakemake レポート。DAG 図は `workflow/dag.sh`

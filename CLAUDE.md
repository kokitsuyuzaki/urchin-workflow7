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

- `src/reference.R`（deconvolution.smk の `reference` ルール）: urchin-workflow3 の `output/hpbase/integrated/seurat_annotated.RData` から `sample == "cont-72h"` の細胞を抽出し `data/seurat_annotated.RData`（`seurat.obj`）を作成。10細胞未満の細胞型（Stomach_Intestine, 1細胞）は除外
- `src/bulk.R`: サンプル数・名前を featureCounts のカラム名から自動取得するよう汎用化（全サンプルで非ゼロの遺伝子のみ使用）
- `src/Functions.R`: workflow4 に残っていた別プロジェクトのサンプル定義を削除
- `src/collect.R`: 全デコンボ結果を `output/deconvolution_all.csv` に集約

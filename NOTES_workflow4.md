# urchin-workflow4 コンテキストまとめ

## 概要
- 目的: バフンウニ（*H. pulcherrimus*）バルクRNA-seqを、scRNA-seqアノテーション結果を参照に細胞型デコンボリューション
- データ: Macrogen ペアエンドFASTQ 2サンプル（`48h_cad`, `48h_cont`、レプリケートなし）
  - URLは `data/sample_sheet.csv`（列: sample, filename, URL）

## パイプライン（Snakemake 6本、Singularity）
| smk | 内容 |
|---|---|
| download | FASTQ、HPBase参照（scaffold/gff3/transcriptome/annot.xlsx等）、アダプタfa取得 |
| qc | Trimmomatic + FastQC（`trim` / `raw` 両方） |
| index | STAR（hpbase）、Salmon（hpbase, hpbase_nucl） |
| quantification | STAR→featureCounts と Salmon の2系統 |
| summary | MultiQC、マッピング率、featureCounts統合、tximport |
| deconvolution | `bulk.R` → omnideconv（dwls / bayesprism / momf / scdc）→ celltype / cluster のHTMLレポート |

実行順:
```
snakemake -s workflow/download.smk -j 4 --use-singularity
snakemake -s workflow/qc.smk -j 4 --use-singularity
snakemake -s workflow/index.smk -j 4 --use-singularity
snakemake -s workflow/quantification.smk -j 4 --use-singularity
snakemake -s workflow/summary.smk -j 4 --use-singularity
# seurat_annotated.RData を data/ にコピーしてから
snakemake -s workflow/deconvolution.smk -j 4 --use-singularity
```

## デコンボリューション部分の要点
- 参照: urchin-workflow3 の `output/hpbase/cont-48h_stratified/seurat_annotated.RData` を手動で `data/` にコピー
  - オブジェクト名 `seurat.obj`、`$celltype` と `$seurat_clusters` を使用
- `bulk.R`: FeatureCounts を入力に、`-mRNA-.*` を除去して annot.xlsx で HPU_gene_id → HPU_gene_name に変換。いずれかのサンプルで0の遺伝子は除外
- cluster レベルは直接デコンボせず、celltype 結果 × (celltype×cluster 構成比行列) で換算
- コンテナ:
  - `docker://koki/urchin_workflow_bioconda:20220527`（STAR, Salmon, Trimmomatic, FastQC 等）
  - `docker://koki/urchin_workflow_r:20220531`（tximport, edgeR, DESeq2, xlsx 等）
  - `docker://koki/omnideconv:20250110`
  - `docker://quay.io/biocontainers/multiqc:1.12--pyhdfd78af_0`
- `src/*.sh` は SGE/Slurm ヘッダ付きで、中で Rscript を呼ぶ構成

## 流用時の注意点
1. **`src/bulk.R` がこのデータ専用に書かれている**: `data_bulk[, 6:7]` と `colnames <- c("cad","cont")` が固定 → サンプル数・名前が変わると壊れる
2. **`src/Functions.R` に別プロジェクトの27サンプル設計**（11h〜24h の cont/half）が残っている。デコンボでは未使用だが、tximport.R と bulk.R がこのファイルを source しており、xlsx 等のライブラリ読み込みもここで行っている
3. **参照scRNA-seqは 48h の cont**。新データの発生段階が違えば、合う参照（workflow3 の別出力など）を選ぶ必要あり
4. `signature.R/.sh` は全てコメントアウトされた未使用ファイル（どの smk からも呼ばれない）
5. 細かい点: `output/hpbase/raw/` に `*_cluster.RData` が残っていない（HTMLはある）

## 新データについて確認したいこと
- FASTQ の場所/URL（Macrogen か手元か）、サンプル名・条件、レプリケートの有無
- 参照 scRNA-seq（workflow4 と同じ `seurat_annotated.RData` でよいか、別段階か）
- workflow4 の構成をそのまま複製し、上記1・2を汎用化してよいか

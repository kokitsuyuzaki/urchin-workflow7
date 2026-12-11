# RareDeconv PoC3 の単体テスト

`test_functions.R` は `src/raredeconv3_functions.R`（PoC2・PoC1 の関数を読み込む）を小さな合成データで確認します。Snakemake の rule `tests`（`workflow/raredeconv_poc3.smk`）で実行され、結果は `output/raredeconv_poc3/tests.txt` に出ます。1 項目でも失敗すると停止します。

```bash
singularity exec .snakemake/singularity/a7baee9584f237365eb5a65b7bb2a2d5.simg ./src/raredeconv.sh test/raredeconv_poc3/test_functions.R
```

確認項目（33、2026-12-11 にすべて PASS）

- 細胞型内 PCA：密な SVD = irlba = PoC1 の `type_pca`、全分散 = 固有値の合計、スコアの分散 = 固有値
- 主角度：回転・符号反転で 1、直交補空間で 0
- 置換帰無分布で 1 つの共発現プログラムを検出し、純粋なノイズでは検出しない。Poisson 帰無分布で純 Poisson の型の PC1 が超えない
- `prepare_reference3`：W が PoC1 と同じ、1 細胞の型でも動く、プログラムを検出する
- `fit_defl3`：PoC1 の M5 / M3（k = 5）と一致、ノイズなしで h_r を復元
- `resid_obs` がスケール不変
- `nnls_l1`：罰則 0 で NNLS と一致、quadprog と一致、罰則で係数が縮む
- `huber_nnls`：c = ∞ / 1e6 で NNLS、外れ値の影響を減らす、目的関数が単調減少
- `fit3`：M1・Deflation・l1 = 0 で既存の関数と一致、存在する希少型を除くと RSS が増える（F3）
- `rep_profile`、`g_stable`（特徴量に線形な g を CV R² で回復）、`marker_genes`
- `huber_defl`（重みで射影を組み直す Huber）：c = ∞ / 1e6 で M5 と一致、3 遺伝子の外れ値で LS・射影固定の Huber より真値に近い（誤差 0.0015 対 0.030）、重みつき射影が `lm.wfit` と一致

pseudo-bulk・実データの評価は単体テストではなく、`docs/raredeconv_poc3.md` にまとめています。

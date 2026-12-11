# RareDeconv PoC2 の単体テスト

`test_functions.R` は `src/raredeconv2_functions.R`（PoC1 の `src/raredeconv_functions.R` を読み込む）の小さな行列での確認です。Snakemake の rule `tests`（`workflow/raredeconv_poc2.smk`）で実行され、結果は `output/raredeconv_poc2/tests.txt` に出ます。1 項目でも失敗すると停止します。

```bash
./src/raredeconv.sh Rscript test/raredeconv_poc2/test_functions.R
```

確認項目（15、2026-12-11 にすべて PASS）

- g = 1、定数の g で `apply_g` が X を変えない
- 真の g で補正すると M0 が H を完全に復元し、補正しないと外れる
- PoC1 の重み（none/spec など）が上書きで変わらない。`rel` の重みは平均 1、範囲 100 以内
- ノイズなしのコントロールから `g_control` が g を（定数倍を除いて）復元する
- 遺伝子ごとの比の応答が g によらない。R1 が h_s/h_c を完全に復元する
- R3（比の空間の Deflation）が U a_s を含むバルクで希少型の比を復元する
- `joint_gh`（P3）：目的関数が単調減少、λ → ∞ で M0 と一致、1 検体・λ = 0 で完全に当てはまる（識別不能）、真値が不動点
- `g_length` が β を復元する

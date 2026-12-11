# Tests for workflow/raredeconv_poc.smk

```bash
docker run --rm -e OPENBLAS_NUM_THREADS=1 -v $PWD:/work -w /work koki/hierarchical-deconv:20261208 \
    Rscript test/raredeconv_poc/test_functions.R
```

The same test runs as rule `tests` (output `output/raredeconv_poc/tests.txt`), which every model run depends on.
All 23 checks passed (2026-12-11): signature sums, PC orthonormality and rank cap, irlba = dense SVD span,
QR/SVD projection = explicit (I - alpha QQ^T), rank deficiency, exact recovery on noiseless data (M0, M2),
M4(alpha = 0) = M0, M4(alpha = 1) = M3/M2, M5(alpha = 0) = M1, M2 = joint regression with free H_m (FWL, quadprog),
ridge model with A profiled out = direct QP, gene weights bounded, QR-reduced NNLS = direct NNLS.
Phase 1 positive control (synthetic Exp1): all models recover the truth (RMSE < 1e-14); see docs/raredeconv_poc.md.

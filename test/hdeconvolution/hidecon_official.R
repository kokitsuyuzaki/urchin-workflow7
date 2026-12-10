# Positive control: HiDecon official example (README of randel/HiDecon)
# Expected (README): lambda = 40, sample1 Mono 0.490 DC 0.011 B_1 0.148 ... CD8_5 0.172
suppressMessages(library(HiDecon))
data("B", "bulk.dat", "order.type", "ref.dat", "ref.type", package = "HiDecon")
t0 <- Sys.time()
res <- select_HiDecon(bulk = bulk.dat, ref = ref.dat, B = B, cell_type = ref.type,
    type_order = order.type, normalized = TRUE)
cat("\nlambda:", res$lambda, "\n")
print(round(res$mCCC, 3))
print(round(head(res$res), 3))
exp1 <- c(Mono=0.490, DC=0.011, B_1=0.148, B_2=0.037, B_3=0, NK_1=0, CD4_1=0.003, CD8_1=0.140, CD8_5=0.172, CD8_7=0)
cat("max |diff| sample1 vs README:", max(abs(round(res$res[1, names(exp1)], 3) - exp1)), "\n")
print(Sys.time() - t0)

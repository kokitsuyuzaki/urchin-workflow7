# Compare an output directory with the synthetic truth
args <- commandArgs(trailingOnly=TRUE)  # synthetic dir, output dir
truth <- read.delim(file.path(args[1], "truth.tsv"), row.names=1, check.names=FALSE)
est <- read.delim(file.path(args[2], "level2.tsv"), row.names=1, check.names=FALSE)
est <- est[rownames(truth), colnames(truth)]
cat("Level 2: truth / estimate\n")
print(round(cbind(truth, est), 4))
cat("Pearson r (all):", round(cor(unlist(truth), unlist(est)), 4), "  MAE:", round(mean(abs(unlist(truth) - unlist(est))), 4), "\n")
n3 <- unlist(est["N3", ]); cat("N3 truth:", unlist(truth["N3", ]), "\nN3 est  :", round(n3, 4), "\n")
l1 <- read.delim(file.path(args[2], "level1.tsv"), row.names=1, check.names=FALSE)
cat("Neurons truth:", colSums(truth[c("N1","N2","N3"), ]), "\nNeurons est  :", round(unlist(l1["Neurons", ]), 4), "\n")
print(round(read.delim(file.path(args[2], "neuron_conditional.tsv"), row.names=1, check.names=FALSE), 3))

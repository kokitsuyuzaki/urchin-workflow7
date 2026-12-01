# Collect all deconvolution results into one long-format CSV
files <- Sys.glob("output/hpbase/*/*_*.RData")
res <- do.call(rbind, lapply(files, function(f){
    load(f)
    key <- sub("\\.RData$", "", basename(f))
    out <- as.matrix(out)
    data.frame(type=basename(dirname(f)),
        method=sub("_.*", "", key), level=sub(".*_", "", key),
        sample=rep(sub("^X", "", gsub("\\.", "-", rownames(out))), ncol(out)),
        label=rep(colnames(out), each=nrow(out)),
        proportion=as.vector(out))
}))
write.csv(res, "output/deconvolution_all.csv", row.names=FALSE)
print(head(res)); print(dim(res))

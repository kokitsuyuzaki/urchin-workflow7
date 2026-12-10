source("src/hdecon_functions.R")
suppressMessages(library("ADAPTS"))

# ADAPTS (Celgene) hierarchical deconvolution, single-cell workflow of the
# ADAPTS vignettes #3/#4: scSample -> buildSeed (random-forest seed signature)
# -> hierarchicalSplit -> hierarchicalClassify (method DCQ, the default).
#   tree = "learned"  : clusters of cell types learned by ADAPTS from the
#                       spill-over matrix (clustWspillOver), the ADAPTS default
#   tree = "specified": clusters given by the level 1 / level 2 hierarchy
#                       (each non-neuronal type alone, the 15 neuron subtypes
#                       together); the per-cluster signature matrices are built
#                       with the same steps as in ADAPTS::hierarchicalSplit
# decon: "DCQ" (ADAPTS default) or "nnls" (estCellPercent option; DCQ failed on
# the synthetic test data, see test/hdeconvolution/README.md)
# Sequential: whole signature first, then the cells of each cluster are split.
# Input: counts per cell scaled to CPM (choice of this workflow; the vignettes
# use counts (#3) or log(x+1) (#4)); the bulk is quantile normalized to the
# signature inside estCellPercent. Fraction: no cell-size correction, i.e.
# signature-based (RNA-like) fraction. Output in %, "others" = unexplained.

# Parameter
refdir <- commandArgs(trailingOnly=TRUE)[1]
bulkfile <- commandArgs(trailingOnly=TRUE)[2]
outdir <- commandArgs(trailingOnly=TRUE)[3]
harmonize <- as.logical(commandArgs(trailingOnly=TRUE)[4])
tree <- commandArgs(trailingOnly=TRUE)[5]                 # learned / specified
genesInSeed <- as.integer(commandArgs(trailingOnly=TRUE)[6])  # vignettes: 100
seed <- as.integer(commandArgs(trailingOnly=TRUE)[7])
decon <- commandArgs(trailingOnly=TRUE)[8]                # DCQ (ADAPTS default) / nnls
stopifnot(tree %in% c("learned", "specified"), decon %in% c("DCQ", "nnls"))

# Loading
ref <- read_ref(refdir)
bulk <- read_bulk(bulkfile, harmonize)
h <- hierarchy(ref$meta)
genes <- intersect(rownames(ref$counts), rownames(bulk))
cat("Genes: ref", nrow(ref$counts), "bulk", nrow(bulk), "common", length(genes), "\n")
# ADAPTS identifies cell types by column names (".<number>" suffixes are stripped)
stopifnot(!any(grepl("\\.[0-9]+$", h$level2)))
cpm <- ref$counts[genes, ]
cpm <- cpm %*% Diagonal(x=1e6 / colSums(ref$counts))  # library size on all genes
trainSet <- as.matrix(cpm)
colnames(trainSet) <- ref$meta$celltype

# Signature (as in the vignettes)
set.seed(seed)
trainSet.30sam <- scSample(RNAcounts=trainSet, groupSize=30, randomize=TRUE)
trainSet.3sam <- scSample(RNAcounts=trainSet, groupSize=3, randomize=TRUE)
seedMat <- buildSeed(trainSet=trainSet, trainSet.3sam=trainSet.3sam,
    trainSet.30sam=trainSet.30sam, genesInSeed=genesInSeed, groupSize=30,
    randomize=TRUE, num.trees=1000, plotIt=FALSE)
cat("Seed matrix:", dim(seedMat), "\n")
rm(trainSet); gc()

# Hierarchy
pdfdir <- file.path(outdir, "pdf"); dir.create(pdfdir, recursive=TRUE, showWarnings=FALSE)
if(tree == "learned"){
    hierarchData <- hierarchicalSplit(sigMatrix=seedMat, geneExpr=trainSet.3sam, method=decon)
}else{
    allClusters <- c(as.list(h$level2[h$parent != "Neurons"]), list(h$level2[h$parent == "Neurons"]))
    # same as the loop in ADAPTS::hierarchicalSplit (useRF = TRUE, incNonCluster = TRUE)
    geneExpr <- trainSet.3sam
    sigMatList <- list()
    for(i in seq_along(allClusters)){
        if(length(allClusters[[i]]) == 1){ sigMatList[[i]] <- as.matrix(seedMat); next }
        curGeneExpr <- geneExpr[, colnames(geneExpr) %in% allClusters[[i]]]
        other <- geneExpr[, !(colnames(geneExpr) %in% allClusters[[i]])]
        colnames(other) <- rep("nonCluster", ncol(other))
        curGeneExpr <- cbind(curGeneExpr, other)
        curGeneExpr <- curGeneExpr[!apply(curGeneExpr, 1, function(x) any(is.na(x))), ]
        gList <- gListFromRF(trainSet=curGeneExpr)
        origMatrix <- seedMat[, allClusters[[i]]]
        origMatrix.sm <- origMatrix[names(utils::tail(sort(apply(origMatrix, 1, stats::var)),
            ceiling(nrow(seedMat) / 10))), ]
        newMat <- try(AugmentSigMatrix(origMatrix=origMatrix.sm, fullData=curGeneExpr,
            newData=curGeneExpr, gList=gList, nGenes=1:100, plotToPDF=FALSE, imputeMissing=TRUE,
            condTol=1.01, postNorm=FALSE, minSumToRem=NA, autoDetectMin=TRUE,
            calcSpillOver=FALSE, pdfDir=pdfdir), silent=TRUE)
        sigMatList[[i]] <- if(inherits(newMat, "try-error")) as.matrix(origMatrix.sm) else newMat
    }
    hierarchData <- list(allClusters=allClusters, sigMatList=sigMatList)
}
cat("Clusters:\n"); for(x in hierarchData$allClusters) cat("  ", paste(x, collapse=", "), "\n")

# Deconvolution (percent, rows: cell types + "others", columns: samples)
est <- hierarchicalClassify(sigMatrix=seedMat, geneExpr=trainSet.3sam, toPred=bulk[genes, ],
    hierarchData=hierarchData, pdfDir=pdfdir, method=decon)
print(round(est, 2))
stopifnot(identical(make.names(colnames(bulk)), colnames(est)) || identical(colnames(bulk), colnames(est)))
colnames(est) <- colnames(bulk)
others <- est["others", ] / 100
level2 <- t(est[h$level2, , drop=FALSE] / 100)  # fraction of the embryo incl. "others"

# Save
write_outputs(level2, h, outdir)
write.table(data.frame(sample=colnames(bulk), others=others), file.path(outdir, "others.tsv"),
    sep="\t", quote=FALSE, row.names=FALSE)
write_params(list(method="ADAPTS", functions="scSample,buildSeed,hierarchicalSplit,hierarchicalClassify",
    tree=tree, clusters=sapply(hierarchData$allClusters, paste, collapse="+"),
    decon_method=decon, genesInSeed=genesInSeed, num.trees=1000, groupSize="30 (RF), 3 (signature)",
    seed=seed, input="counts per cell scaled to CPM; bulk quantile normalized inside ADAPTS",
    harmonize_gene_names=harmonize, n_genes_common=length(genes),
    estimation="sequential (whole signature, then within cluster)",
    fraction="signature-based (RNA-like) fraction, no cell-size correction; 'others' (others.tsv) not redistributed"),
    file.path(outdir, "params.tsv"))
write_versions(c("ADAPTS", "ComICS", "ranger", "missForest", "preprocessCore"), file.path(outdir, "versions.tsv"))

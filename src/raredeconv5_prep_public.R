# RareDeconv PoC5, Phase 2: datasets in a common format
#   list(counts = genes x cells dgCMatrix (integer UMI counts), meta = data.frame(cell, donor, celltype),
#        info = list(dataset, source, platform, unit))
# Usage: Rscript src/raredeconv5_prep_public.R {dataset} {out.rds}
#   baron   : Baron et al. 2016 human pancreas (GEO GSE84133, inDrop, 4 donors), the authors' labels
#   tm_kidney, tm_marrow : Tabula Muris droplet (figshare 5968960, 10x v2), mice as donors,
#             cell_ontology_class labels from annotations_droplet.csv (unannotated cells dropped)
#   kang    : Kang et al. 2018 PBMC control cells (PoC4 data/raredeconv_poc4/public/kang2018.rds)
#   urchin  : cont-72h reference (data/hdecon/ref, 15 neuron subtypes = level2 labels);
#             one embryo pool, so "donor" = NA (cells are split at random downstream)
suppressMessages(library(Matrix))
args <- commandArgs(trailingOnly=TRUE); ds <- args[1]; out <- args[2]
P <- "data/raredeconv_poc5/public"
if(ds == "baron"){
    fs <- sort(list.files(file.path(P, "baron2016"), "human[0-9]_umifm_counts.csv.gz$", full.names=TRUE))
    parts <- lapply(fs, function(f){
        d <- data.table::fread(cmd=paste("zcat", shQuote(f)), data.table=FALSE)
        m <- as.matrix(d[, -(1:3)]); storage.mode(m) <- "double"
        cnt <- Matrix(t(m), sparse=TRUE); colnames(cnt) <- d[[1]]
        list(cnt=cnt, meta=data.frame(cell=d[[1]], donor=sub("^(human[0-9]).*", "\\1", d[[1]]), celltype=d$assigned_cluster))
    })
    stopifnot(length(unique(lapply(parts, function(p) rownames(p$cnt)))) == 1)
    counts <- do.call(cbind, lapply(parts, `[[`, "cnt")); meta <- do.call(rbind, lapply(parts, `[[`, "meta"))
    info <- list(dataset="baron", source="GEO GSE84133 (Baron et al. 2016 Cell Syst)", platform="inDrop", unit="UMI")
}else if(ds %in% c("tm_kidney", "tm_marrow")){
    tis <- c(tm_kidney="Kidney", tm_marrow="Marrow")[ds]
    ann <- read.csv(file.path(P, "tabulamuris/annotations_droplet.csv"), stringsAsFactors=FALSE)
    ann <- ann[ann$tissue == tis & ann$cell_ontology_class != "" & !is.na(ann$cell_ontology_class), ]
    dirs <- list.files(file.path(P, "tabulamuris/droplet"), paste0("^", tis, "-"), full.names=TRUE)
    parts <- lapply(dirs, function(d){
        ch <- sub(paste0("^", tis, "-"), "", basename(d))
        m <- readMM(file.path(d, "matrix.mtx")); g <- read.delim(file.path(d, "genes.tsv"), header=FALSE)[[1]]
        b <- paste0(ch, "_", sub("-1$", "", readLines(file.path(d, "barcodes.tsv"))))
        dimnames(m) <- list(g, b); as(m, "CsparseMatrix")
    })
    stopifnot(length(unique(lapply(parts, rownames))) == 1)
    counts <- do.call(cbind, parts)
    stopifnot(all(ann$cell %in% colnames(counts)))
    counts <- counts[, ann$cell]
    meta <- data.frame(cell=ann$cell, donor=ann$mouse.id, celltype=ann$cell_ontology_class)
    info <- list(dataset=ds, source="Tabula Muris droplet, figshare 5968960 (Tabula Muris Consortium 2018 Nature)", platform="10x v2", unit="UMI")
}else if(ds == "kang"){
    k <- readRDS("data/raredeconv_poc4/public/kang2018.rds")
    keep <- k$meta$stim == "ctrl"
    counts <- k$counts[, keep]; meta <- data.frame(cell=k$meta$cell[keep], donor=k$meta$donor[keep], celltype=k$meta$celltype[keep])
    info <- list(dataset="kang", source="GEO GSE96583 batch 2, control cells (Kang et al. 2018 Nat Biotechnol)", platform="10x v1", unit="UMI")
}else if(ds == "urchin"){
    counts <- readMM("data/hdecon/ref/counts.mtx")
    g <- read.delim("data/hdecon/ref/genes.tsv", header=FALSE)[[1]]; cl <- read.delim("data/hdecon/ref/cells.tsv")
    dimnames(counts) <- list(g, cl$cell); counts <- as(counts, "CsparseMatrix")
    meta <- data.frame(cell=cl$cell, donor=NA_character_, celltype=cl$celltype)
    info <- list(dataset="urchin", source="collaborator (unpublished), cont-72h", platform="10x", unit="UMI")
}else stop("unknown dataset ", ds)
counts <- counts[Matrix::rowSums(counts) > 0, ]
counts <- counts[, Matrix::colSums(counts) > 0]; meta <- meta[match(colnames(counts), meta$cell), ]
stopifnot(all(counts@x == round(counts@x)), !anyNA(meta$celltype))
meta$celltype <- gsub("[^A-Za-z0-9]+", "_", meta$celltype)
cat(ds, ": cells", ncol(counts), "; genes", nrow(counts), "; donors", length(unique(meta$donor)), "\n")
print(table(meta$celltype, meta$donor, useNA="ifany"))
saveRDS(list(counts=counts, meta=meta, info=info), out)

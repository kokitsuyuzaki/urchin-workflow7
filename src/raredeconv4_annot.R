# RareDeconv PoC4, Phase 1: annotation tables for the bulk recount
# Inputs : HPBase GFF3, the gene-name table of the reference (urchin-workflow3
#          data/geneid_to_genename.csv, the table src/seurat.R uses), and the
#          Cell Ranger features.tsv.gz of the reference sample (cont-72h).
# Outputs: {outdir}/exon.saf  exons with GeneID = HPU locus (all isoforms of a locus
#                             form one meta-feature: no isoform ambiguity)
#          {outdir}/gene.saf  gene spans (exons + introns)
#          {outdir}/loci.tsv  locus, name, harmonized name ("_" -> "-"), n_loci of the
#                             name, in_10x (the locus is a gene-level feature of the
#                             Cell Ranger reference)
# Why in_10x: in the GTF given to cellranger mkref (urchin-workflow3
# data/hpbase/trim.HpulGenome_v1.gtf) the exon lines of 307 loci have no gene_id, so
# Cell Ranger reports them as "-mRNA-" features without a gene-level ID; src/seurat.R
# then drops them (convertRowID keeps only IDs in the table). The reference therefore
# sums only the in_10x loci of a name; the bulk must do the same.
# Usage: Rscript src/raredeconv4_annot.R {gff3} {geneid_to_genename.csv} {features.tsv.gz} {outdir}
args <- commandArgs(trailingOnly=TRUE)
gff <- read.delim(args[1], header=FALSE, comment.char="#", quote="",
    col.names=c("chr", "src", "type", "start", "end", "score", "strand", "phase", "attr"))
tab <- read.csv(args[2], row.names=1)
feat <- read.delim(args[3], header=FALSE)
outdir <- args[4]; dir.create(outdir, showWarnings=FALSE, recursive=TRUE)
attr1 <- function(a, key) sub(paste0(".*", key, "=([^;]+).*"), "\\1", a)

gene <- gff[gff$type == "gene", ]; gene$id <- attr1(gene$attr, "ID")
mrna <- gff[gff$type == "mRNA", ]; mrna$id <- attr1(mrna$attr, "ID"); mrna$parent <- attr1(mrna$attr, "Parent")
exon <- gff[gff$type == "exon", ]; exon$parent <- attr1(exon$attr, "Parent")
# shared exons list several mRNAs ("Parent=A-mRNA-1,A-mRNA-2"); they must be of one locus
pl <- strsplit(exon$parent, ",")
exon$locus <- sapply(pl, function(p){ l <- unique(mrna$parent[match(p, mrna$id)]); if(length(l) == 1) l else NA })
cat("exons with > 1 parent mRNA:", sum(lengths(pl) > 1), "\n")
stopifnot(!any(is.na(exon$locus)), all(mrna$parent %in% gene$id), !any(duplicated(gene$id)))
cat("GFF3: genes", nrow(gene), "; mRNAs", nrow(mrna), "; exons", nrow(exon), "\n")

# Exons: one row per distinct interval of a locus (featureCounts merges overlapping
# features of a meta-feature, duplicates only add work)
ex <- unique(exon[, c("locus", "chr", "start", "end", "strand")])
names(ex)[1] <- "GeneID"
write.table(ex, file.path(outdir, "exon.saf"), sep="\t", quote=FALSE, row.names=FALSE)
gs <- data.frame(GeneID=gene$id, Chr=gene$chr, Start=gene$start, End=gene$end, Strand=gene$strand)
write.table(gs, file.path(outdir, "gene.saf"), sep="\t", quote=FALSE, row.names=FALSE)

# Loci and names
stopifnot(setequal(tab$HPU_gene_id, gene$id), !any(duplicated(tab$HPU_gene_id)))
ids <- feat[[1]]
gfeat <- ids[!grepl("-mRNA-", ids)]
mfeat <- sub("-mRNA-.*", "", ids[grepl("-mRNA-", ids)])
loci <- data.frame(locus=tab$HPU_gene_id, name=trimws(tab$HPU_gene_name))
loci$gene <- gsub("_", "-", loci$name)
# the harmonization must not merge two different names
stopifnot(all(tapply(loci$name, loci$gene, function(x) length(unique(x))) == 1))
loci$n_loci <- as.integer(table(loci$gene)[loci$gene])
loci$in_10x <- loci$locus %in% gfeat
loci$mrna_feature_10x <- loci$locus %in% mfeat
loci$n_loci_10x <- as.integer(tapply(loci$in_10x, loci$gene, sum)[loci$gene])
stopifnot(all(loci$in_10x | loci$mrna_feature_10x))
write.table(loci, file.path(outdir, "loci.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
cat("loci", nrow(loci), "; names", length(unique(loci$gene)), "; names with > 1 locus",
    sum(tapply(loci$n_loci, loci$gene, max) > 1), "\n")
cat("loci without a gene-level 10x feature", sum(!loci$in_10x), "; names lost entirely",
    sum(tapply(loci$n_loci_10x, loci$gene, max) == 0), "; names that lose some loci",
    length(unique(loci$gene[!loci$in_10x & loci$n_loci_10x > 0])), "\n")

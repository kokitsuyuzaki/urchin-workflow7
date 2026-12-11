# RareDeconv PoC2, Phase 0: gene structure of the bulk genes
# Usage: Rscript src/raredeconv2_annot.R {gff3} {bulk.csv} {outfile.tsv} {fc_sample1} ...
#   gff3     : data/hpbase/HpulGenome_v1.gff3 (also the source of the 10x reference
#              GTF of urchin-workflow3, without 3'-UTR extension)
#   bulk.csv : data/hpbase/{type}/bulk.csv (gene names; src/bulk.R)
#   fc_*     : data/hpbase/{type}/{sample}/featurecounts/featurecounts.summary
# bulk.csv has lost the mRNA IDs (HPU_gene_id -> HPU_gene_name, make.unique), so each
# bulk.csv row is matched to the featureCounts row with the identical count vector of
# the five samples; rows that do not match uniquely are reported and left NA.
# Output per bulk gene (harmonized name, "_" -> "-"):
#   mrna, exon_len (featureCounts Length = union of exons), n_exon, span (mRNA
#   start-end, pre-mRNA; Cell Ranger 7 also counts intronic reads), intron_len,
#   utr3_len, utr5_len (0 = not annotated), cds_len
args <- commandArgs(trailingOnly=TRUE)
gff <- args[1]; bulkfile <- args[2]; outfile <- args[3]; fcs <- args[-(1:3)]
source("src/hdecon_functions.R")

g <- read.delim(gff, header=FALSE, comment.char="#", quote="",
    col.names=c("seq", "src", "type", "start", "end", "score", "strand", "phase", "attr"),
    colClasses=c("character", "character", "character", "integer", "integer",
        "character", "character", "character", "character"))
g$len <- g$end - g$start + 1L
attr1 <- function(a, key) sub(paste0(".*", key, "=([^;]+).*"), "\\1", a)
m <- g[g$type == "mRNA", ]
m$id <- attr1(m$attr, "ID")
sub_len <- function(type){
    x <- g[g$type == type, ]
    s <- tapply(x$len, attr1(x$attr, "Parent"), sum)
    v <- s[m$id]; v[is.na(v)] <- 0; as.vector(v)
}
ann <- data.frame(mrna=m$id, span=m$len, exon_sum=sub_len("exon"), cds_len=sub_len("CDS"),
    utr3_len=sub_len("3-utr"), utr5_len=sub_len("5-utr"),
    n_exon=as.vector(table(factor(attr1(g$attr[g$type == "exon"], "Parent"), levels=m$id))))

# featureCounts tables: Geneid (mRNA), Length, counts
fc <- NULL
for(f in fcs){
    x <- read.delim(f, comment.char="#", check.names=FALSE)
    s <- basename(dirname(dirname(f)))
    y <- data.frame(mrna=x$Geneid, exon_len=x$Length, cnt=x[[7]]); names(y)[3] <- s
    fc <- if(is.null(fc)) y else merge(fc, y[, c("mrna", s)], by="mrna")
}
bulk <- read_bulk(bulkfile, harmonize=FALSE)
smp <- colnames(bulk)
stopifnot(all(smp %in% colnames(fc)))
key_fc <- do.call(paste, c(fc[, smp], sep="_"))
key_bk <- do.call(paste, c(as.data.frame(bulk), sep="_"))
dup <- key_fc[duplicated(key_fc)]
i <- match(key_bk, key_fc)
i[key_bk %in% dup] <- NA
cat("bulk genes:", nrow(bulk), " matched uniquely:", sum(!is.na(i)),
    " ambiguous:", sum(key_bk %in% dup), " unmatched:", sum(is.na(match(key_bk, key_fc))), "\n")
out <- data.frame(gene=gsub("_", "-", rownames(bulk)), gene_orig=rownames(bulk),
    mrna=fc$mrna[i], exon_len=fc$exon_len[i])
out <- cbind(out, ann[match(out$mrna, ann$id <- ann$mrna), c("span", "exon_sum", "cds_len",
    "utr3_len", "utr5_len", "n_exon")])
out$intron_len <- pmax(out$span - out$exon_len, 0)
cat("exon_len == sum of exon widths:", mean(out$exon_len == out$exon_sum, na.rm=TRUE), "\n")
cat("3'-UTR annotated:", mean(out$utr3_len > 0, na.rm=TRUE), "\n")
out$exon_sum <- NULL
dir.create(dirname(outfile), showWarnings=FALSE, recursive=TRUE)
write.table(out, outfile, sep="\t", quote=FALSE, row.names=FALSE, na="NA")

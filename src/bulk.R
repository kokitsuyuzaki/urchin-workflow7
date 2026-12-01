source("src/Functions.R")

# Parameter
infile1 <- commandArgs(trailingOnly=TRUE)[1]
infile2 <- commandArgs(trailingOnly=TRUE)[2]
outfile <- commandArgs(trailingOnly=TRUE)[3]

# Loading
data_xlsx <- read.xlsx(infile1, sheetIndex=1)
data_xlsx <- data_xlsx[, c("HPU_gene_id", "HPU_gene_name")]

# featureCounts: Geneid(rownames), Chr, Start, End, Strand, Length, samples...
data_bulk <- read.table(infile2, header=TRUE, row.names=1, check.names=FALSE)
data_bulk <- data_bulk[, 6:ncol(data_bulk), drop=FALSE]
# data/hpbase/trim/{sample}/star/Aligned.out.sam => {sample}
colnames(data_bulk) <- basename(dirname(dirname(colnames(data_bulk))))
idx <- which(apply(data_bulk != 0, 1, all))
data_bulk <- data_bulk[idx, , drop=FALSE]
rownames_bulk <- gsub("-mRNA-.*", "", rownames(data_bulk))

# Preprocess（HPU_gene_id => HPU_gene_name）
merged_data <- merge(cbind(rownames_bulk, data_bulk), data_xlsx,
    by.x="rownames_bulk", by.y="HPU_gene_id")
outdata <- merged_data[, colnames(data_bulk), drop=FALSE]
rownames(outdata) <- make.unique(merged_data$HPU_gene_name)

# Save
write.csv(outdata, file=outfile)

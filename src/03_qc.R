library(Matrix)
# run from the repository root

x <- readRDS("pd1.rds")
mat <- x$mat; meta <- x$meta; rm(x); gc()

# genes detected in each cell
meta$nGene <- colSums(mat > 0)

# percentage of mitochondrial gene expression
tpm <- mat
tpm@x <- 2^tpm@x - 1                     # undo the log transformation
mt <- grep("^MT-", rownames(tpm))
length(mt)                               # number of mitochondrial genes found
meta$percent_mt <- 100 * colSums(tpm[mt, ]) / colSums(tpm)
rm(tpm); gc()

summary(meta$nGene)
summary(meta$percent_mt)

par(mfrow = c(1, 2))
hist(meta$nGene, breaks = 50, main = "Genes per cell", xlab = "Genes")
hist(meta$percent_mt, breaks = 50, main = "Mitochondrial %", xlab = "%")

saveRDS(list(mat = mat, meta = meta), "pd1_qc.rds")

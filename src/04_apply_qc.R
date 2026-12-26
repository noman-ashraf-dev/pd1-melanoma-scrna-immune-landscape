library(Matrix)
# run from the repository root
x <- readRDS("pd1_qc.rds")
mat <- x$mat; meta <- x$meta; rm(x); gc()

# mark poor-quality cells
low  <- meta$nGene < 1000
high <- meta$nGene > 7000
mito <- meta$percent_mt > 30
keep <- !(low | high | mito)            # ! means NOT, | means OR

qc_table <- data.frame(
  reason = c("Too few genes", "Too many genes", "High mitochondrial", "Total removed"),
  cells  = c(sum(low), sum(high), sum(mito), sum(!keep)))
qc_table

table(meta$response, keep)              # FALSE = removed

mat  <- mat[, keep]
meta <- meta[keep, ]
mat  <- mat[rowSums(mat > 0) >= 3, ]    # drop genes seen in fewer than 3 cells
dim(mat)

write.csv(qc_table, "qc_removed_cells.csv", row.names = FALSE)
saveRDS(list(mat = mat, meta = meta), "pd1_filtered.rds")

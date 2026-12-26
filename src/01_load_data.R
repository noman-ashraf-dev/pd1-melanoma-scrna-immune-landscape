library(Matrix)
# run from the repository root

# 1. Expression matrix: select the large TPM file
con <- gzfile("data/GSE120575_Sade_Feldman_melanoma_single_cells_TPM_GEO.txt.gz", "r")
read_header <- function() {
  x <- strsplit(readLines(con, 1), "\t")[[1]]
  x[nzchar(x)]
}
cells   <- read_header()
samples <- read_header()
n <- length(cells)
chunks <- list()

repeat {
  lines <- readLines(con, 500)           # 500 genes at a time
  if (length(lines) == 0) break
  parts <- strsplit(lines, "\t", fixed = TRUE)
  m <- do.call(rbind, lapply(parts, function(p) as.numeric(p[2:(n + 1)])))
  rownames(m) <- vapply(parts, `[`, "", 1)
  chunks[[length(chunks) + 1]] <- Matrix(m, sparse = TRUE)
  rm(lines, parts, m); gc()
  cat(".")
}
close(con)
mat <- do.call(rbind, chunks); rm(chunks); gc()
colnames(mat) <- cells
rownames(mat) <- make.unique(rownames(mat))

# 2. Metadata: select the patient ID file
txt <- iconv(readLines("data/GSE120575_patient_ID_single_cells.txt.gz"), "latin1", "UTF-8")
start <- grep("^Sample name", txt)
rows  <- c(txt[start], grep("^Sample [0-9]", txt[-(1:start)], value = TRUE))
meta  <- read.delim(text = rows, check.names = FALSE, quote = "")

dim(mat)
dim(meta)
max(mat)
names(meta)
table(meta[[grep("therapy", names(meta))]])

saveRDS(list(mat = mat, meta = meta, samples = samples), "loaded.rds")

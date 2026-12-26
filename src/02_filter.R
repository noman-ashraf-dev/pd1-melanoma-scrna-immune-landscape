library(Matrix)
# run from the repository root

# load the saved data
x <- readRDS("loaded.rds")
mat <- x$mat; meta <- x$meta; samples <- x$samples
rm(x); gc()

meta <- meta[, names(meta) != ""]               # remove blank columns

# put metadata rows in the same order as matrix columns
stopifnot(all(colnames(mat) %in% meta$title))
meta <- meta[match(colnames(mat), meta$title), ]

# make short, clear columns
meta$sample    <- samples
meta$timepoint <- sub("_.*", "", samples)       # Pre or Post
meta$patient   <- sub("^(Pre|Post)_(P[0-9]+).*", "\\2", samples)
meta$response  <- meta[[grep("response", names(meta))]]
meta$therapy   <- meta[[grep("therapy", names(meta))]]

# keep anti-PD1 cells only
keep <- meta$therapy == "anti-PD1"
mat  <- mat[, keep]
meta <- meta[keep, ]
rownames(meta) <- colnames(mat)

# count samples and patients
info <- unique(meta[, c("sample", "patient", "timepoint", "response")])
table(info$timepoint, info$response)
length(unique(info$patient))
dim(mat)

saveRDS(list(mat = mat, meta = meta), "pd1.rds")

library(Seurat); library(harmony); library(Matrix)
# run from the repository root
x <- readRDS("pd1_filtered.rds")
mat <- x$mat; meta <- x$meta; rm(x); gc()

# convert log2(TPM+1) to Seurat's usual natural-log scale
mat@x <- log1p((2^mat@x - 1) / 100)

obj <- CreateSeuratObject(counts = mat, meta.data = meta)
LayerData(obj, layer = "data") <- mat     # already normalised
rm(mat); gc()

obj <- FindVariableFeatures(obj, selection.method = "dispersion", nfeatures = 2000)
obj <- ScaleData(obj)
obj <- RunPCA(obj, npcs = 30)
obj <- RunHarmony(obj, group.by.vars = "patient")
obj <- RunUMAP(obj, reduction = "harmony", dims = 1:20)
obj <- FindNeighbors(obj, reduction = "harmony", dims = 1:20)
obj <- FindClusters(obj, resolution = c(0.4, 1.0), algorithm = 4)  # Leiden

DimPlot(obj, group.by = c("RNA_snn_res.0.4", "RNA_snn_res.1", "response"), label = TRUE)

saveRDS(obj, "pd1_clustered.rds")

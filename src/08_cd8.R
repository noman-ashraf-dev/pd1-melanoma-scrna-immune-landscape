library(Seurat); library(harmony); library(ggplot2)
# run from the repository root
obj <- readRDS("pd1_annotated.rds")

cd8 <- subset(obj, subset = celltype == "CD8 T")
cd8 <- FindVariableFeatures(cd8, selection.method = "dispersion", nfeatures = 2000)
cd8 <- ScaleData(cd8)
cd8 <- RunPCA(cd8, npcs = 20)
cd8 <- RunHarmony(cd8, group.by.vars = "patient")
cd8 <- RunUMAP(cd8, reduction = "harmony", dims = 1:15)
cd8 <- FindNeighbors(cd8, reduction = "harmony", dims = 1:15)
cd8 <- FindClusters(cd8, resolution = 0.5, algorithm = 4, random.seed = 42)

# gene-set scores (average activity of a gene list)
sets <- list(
  Exhaustion   = c("PDCD1", "HAVCR2", "LAG3", "TIGIT", "TOX", "CTLA4", "ENTPD1"),
  Cytotoxicity = c("GZMB", "GZMA", "GZMH", "PRF1", "NKG7", "GNLY", "IFNG"),
  Memory       = c("TCF7", "IL7R", "SELL", "CCR7", "LEF1"),
  Interferon   = c("ISG15", "IFIT1", "IFIT3", "MX1", "STAT1", "IRF7"))
sets <- lapply(sets, function(g) intersect(g, rownames(cd8)))
cd8 <- AddModuleScore(cd8, features = sets, name = "score")
names(cd8@meta.data)[grep("^score", names(cd8@meta.data))] <- names(sets)

p1 <- DimPlot(cd8, label = TRUE)
p2 <- VlnPlot(cd8, features = names(sets), pt.size = 0, ncol = 2)
p1; p2
dir.create("figures", showWarnings = FALSE)
ggsave("figures/cd8_umap.png", p1, width = 7, height = 6, bg = "white")
ggsave("figures/cd8_scores.png", p2, width = 10, height = 8, bg = "white")

saveRDS(cd8, "cd8.rds")

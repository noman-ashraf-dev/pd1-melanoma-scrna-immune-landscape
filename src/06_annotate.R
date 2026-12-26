library(Seurat); library(ggplot2)
# run from the repository root
obj <- readRDS("pd1_clustered.rds")
dir.create("figures", showWarnings = FALSE)

markers <- list(
  T_cell    = c("CD3D", "CD3E"),
  CD8       = c("CD8A", "CD8B"),
  CD4_Treg  = c("CD4", "IL7R", "FOXP3"),
  NK        = c("NCAM1", "GNLY", "KLRD1"),
  B_cell    = c("CD19", "MS4A1", "CD79A"),
  Plasma    = c("MZB1", "IGHG1"),
  Myeloid   = c("LYZ", "CD68", "CD14"),
  Dendritic = c("CD1C", "CLEC9A", "LILRA4"),
  Cycling   = c("MKI67", "TOP2A"),
  Exhausted = c("PDCD1", "HAVCR2", "LAG3", "TOX"))

p <- DotPlot(obj, features = markers, group.by = "RNA_snn_res.0.4") + RotatedAxis()
p
ggsave("figures/dotplot_markers.png", p, width = 16, height = 6, bg = "white")

u <- DimPlot(obj, group.by = c("RNA_snn_res.0.4", "response"))
ggsave("figures/umap_clusters_response.png", u, width = 14, height = 6, bg = "white")

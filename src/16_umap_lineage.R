library(Seurat); library(ggplot2); library(patchwork)
# run from the repository root
obj <- readRDS("pd1_annotated.rds")
p1 <- DimPlot(obj, group.by = "celltype", label = TRUE, repel = TRUE) + ggtitle("Cell type")
p2 <- DimPlot(obj, group.by = "response") + ggtitle("Response")
p <- p1 + p2
p
ggsave("figures/umap_celltype_response.png", p, width = 14, height = 6, bg = "white")

library(Seurat); library(ggplot2); library(dplyr)
# run from the repository root
cd8 <- readRDS("cd8.rds")

# 1. top marker genes for each subcluster
mk <- FindAllMarkers(cd8, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.5)
top <- mk %>% group_by(cluster) %>% slice_max(avg_log2FC, n = 8)
print(as.data.frame(top[, c("cluster", "gene", "avg_log2FC")]), row.names = FALSE)
write.csv(mk, "cd8_markers.csv", row.names = FALSE)

# 2. key genes by subcluster
g <- c("TCF7", "SELL", "IL7R", "GZMK", "GZMB", "PRF1", "NKG7",
       "PDCD1", "HAVCR2", "LAG3", "TOX", "ISG15", "MX1")
d <- DotPlot(cd8, features = intersect(g, rownames(cd8))) + RotatedAxis()
d
ggsave("figures/cd8_dotplot.png", d, width = 9, height = 5, bg = "white")

# 3. cells per patient and subcluster (for patient-level proportions)
tab <- table(cd8$patient, cd8$seurat_clusters)
write.csv(as.data.frame.matrix(tab), "cd8_counts_per_patient.csv")

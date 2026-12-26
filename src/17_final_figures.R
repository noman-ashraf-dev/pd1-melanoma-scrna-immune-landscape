library(Seurat); library(ggplot2); library(dplyr); library(CellChat)
# run from the repository root
dir.create("figures", showWarnings = FALSE)

# A. Key figure: four CD8 states at baseline, one dot = one patient
long <- read.csv("cd8_state_proportions.csv")
keep <- c("Exhausted (CXCL13+)", "Exhausted-like (CTLA4+)",
          "Naive/memory (TCF7+)", "Effector memory-like")
fA <- ggplot(filter(long, timepoint == "Pre", state %in% keep),
             aes(response, prop, colour = response)) +
  geom_boxplot(outlier.shape = NA) + geom_jitter(width = 0.12, size = 2.5) +
  facet_wrap(~state, scales = "free_y", nrow = 1) +
  theme_classic(base_size = 14) + theme(legend.position = "none") +
  labs(x = NULL, y = "Proportion of CD8 T cells\n(one dot = one patient)")
ggsave("figures/FIG_key_cd8_states.png", fA, width = 14, height = 4.5, dpi = 300, bg = "white")

# B. Marker dot plot with cell-type names
obj <- readRDS("pd1_annotated.rds")
markers <- list(T_cell = c("CD3D","CD3E"), CD8 = c("CD8A","CD8B"),
                CD4_Treg = c("CD4","IL7R","FOXP3"), NK = c("NCAM1","GNLY","KLRD1"),
                B_cell = c("CD19","MS4A1","CD79A"), Plasma = c("MZB1","IGHG1"),
                Myeloid = c("LYZ","CD68","CD14"), Dendritic = c("CD1C","CLEC9A","LILRA4"),
                Cycling = c("MKI67","TOP2A"), Exhausted = c("PDCD1","HAVCR2","LAG3","TOX"))
fB <- DotPlot(obj, features = markers, group.by = "celltype") + RotatedAxis()
ggsave("figures/FIG_markers_celltype.png", fB, width = 16, height = 6, dpi = 300, bg = "white")

# C. CD8 UMAP with state names
cd8 <- readRDS("cd8.rds")
states <- c("1"="Effector memory-like","2"="Naive/memory (TCF7+)","3"="Exhausted (CXCL13+)",
            "4"="Exhausted-like (CTLA4+)","5"="Stress-response","6"="Cytotoxic effector",
            "7"="Interferon-responsive","8"="Cytotoxic effector-memory","9"="GZMK+ effector memory",
            "10"="Resident-like (ZNF683+)","11"="XCL1+ GNG4+")
cd8$state <- unname(states[as.character(cd8$seurat_clusters)])
fC <- DimPlot(cd8, group.by = "state", label = FALSE) + ggtitle("CD8 T-cell states")
ggsave("figures/FIG_cd8_umap_states.png", fC, width = 9, height = 6, dpi = 300, bg = "white")

# D. CellChat heatmap and pathways, larger
cclist <- readRDS("cellchat_list.rds")
cc_all <- mergeCellChat(cclist, add.names = names(cclist))
png("figures/FIG_cellchat_heatmap.png", width = 2000, height = 1500, res = 250)
print(netVisual_heatmap(cc_all, measure = "weight")); dev.off()
r1 <- rankNet(cc_all, mode = "comparison", stacked = TRUE, do.stat = FALSE)
r2 <- rankNet(cc_all, mode = "comparison", stacked = FALSE, do.stat = FALSE)
png("figures/FIG_cellchat_pathways.png", width = 3000, height = 2000, res = 250)
print(r1 + r2); dev.off()

library(CellChat); library(patchwork); library(ggplot2)
# run from the repository root
cclist <- readRDS("cellchat_list.rds")
cc_all <- mergeCellChat(cclist, add.names = names(cclist))

# 1. pathways ranked by information flow (total communication)
r1 <- rankNet(cc_all, mode = "comparison", stacked = TRUE, do.stat = FALSE)
r2 <- rankNet(cc_all, mode = "comparison", stacked = FALSE, do.stat = FALSE)
png("figures/cellchat_pathways.png", width = 1200, height = 700)
print(r1 + r2); dev.off()

# 2. table of pathway-level differences
df <- r2$data
write.csv(df, "cellchat_pathway_flow.csv", row.names = FALSE)

# 3. heatmap of differential interaction strength between cell types
png("figures/cellchat_diff_heatmap.png", width = 800, height = 600)
netVisual_heatmap(cc_all, measure = "weight")
dev.off()
netVisual_heatmap(cc_all, measure = "weight")

# 4. myeloid signalling to T cells, by ligand-receptor pair
src <- grep("Mono", levels(cclist[[1]]@idents), value = TRUE)
tgt <- grep("CD8", levels(cclist[[1]]@idents), value = TRUE)
p <- netVisual_bubble(cc_all, sources.use = src, targets.use = tgt,
                      comparison = c(1, 2), angle.x = 45)
png("figures/cellchat_myeloid_to_cd8.png", width = 900, height = 700)
print(p); dev.off()
p

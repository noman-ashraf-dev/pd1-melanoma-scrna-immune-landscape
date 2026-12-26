# Macrophage-to-T-cell ligand-receptor pairs, responder vs non-responder (CellChat)
# Run from the repository root. Input: cellchat_list.rds (from 11_cellchat.R)
library(CellChat); library(ggplot2)
cclist <- readRDS("cellchat_list.rds")
cc_all <- mergeCellChat(cclist, add.names = names(cclist))

src <- "Mono/Macrophage"
tgt <- c("CD8 T", "Naive/memory T", "Memory-like T", "Treg", "NK")

# several receiver types are needed; a single sender-receiver pair makes
# netVisual_bubble fail with "wrong sign in 'by' argument"
res <- netVisual_bubble(cc_all, sources.use = src, targets.use = tgt,
                        comparison = c(1, 2), angle.x = 45,
                        return.data = TRUE)
p <- res$gg.obj
p
dir.create("figures", showWarnings = FALSE)
ggsave("figures/cellchat_myeloid_to_T.png", p, width = 10, height = 8, bg = "white")

write.csv(res$communication, "cellchat_myeloid_to_T_pairs.csv", row.names = FALSE)
head(res$communication[, c("source", "target", "interaction_name_2", "dataset", "prob")], 15)

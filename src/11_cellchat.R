library(Seurat); library(CellChat); library(patchwork)
# run from the repository root
obj <- readRDS("pd1_annotated.rds")

pre <- subset(obj, subset = timepoint == "Pre")
pre <- subset(pre, subset = celltype != "Unresolved T")

# keep cell types with at least 15 cells in BOTH groups
tb  <- table(pre$celltype, pre$response)
ok  <- rownames(tb)[apply(tb, 1, min) >= 15]
print(ok)
pre <- subset(pre, subset = celltype %in% ok)
pre$celltype <- factor(pre$celltype)

run_cc <- function(seu) {
  seu$celltype <- droplevels(seu$celltype)
  data <- LayerData(seu, layer = "data")
  cc <- createCellChat(object = data, meta = seu@meta.data, group.by = "celltype")
  cc@DB <- CellChatDB.human
  cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(cc, do.fast = FALSE)   # standard Wilcoxon test
  cc <- identifyOverExpressedInteractions(cc)
  cc <- computeCommunProb(cc, type = "triMean")
  cc <- filterCommunication(cc, min.cells = 10)
  cc <- computeCommunProbPathway(cc)
  cc <- aggregateNet(cc)
  cc
}

cc_R  <- run_cc(subset(pre, subset = response == "Responder"))
cc_NR <- run_cc(subset(pre, subset = response == "Non-responder"))

cclist <- list(Responder = cc_R, NonResponder = cc_NR)
saveRDS(cclist, "cellchat_list.rds")

cc_all <- mergeCellChat(cclist, add.names = names(cclist))
g1 <- compareInteractions(cc_all, show.legend = FALSE, group = c(1, 2))
g2 <- compareInteractions(cc_all, show.legend = FALSE, group = c(1, 2),
                          measure = "weight")
dir.create("figures", showWarnings = FALSE)
png("figures/cellchat_overall.png", width = 1000, height = 500)
print(g1 + g2); dev.off()
g1 + g2

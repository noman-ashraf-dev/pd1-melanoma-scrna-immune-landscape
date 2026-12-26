library(Seurat); library(SingleR); library(celldex)
# run from the repository root
obj <- readRDS("pd1_clustered.rds")

labels <- c("1"="CD8 T", "2"="Naive/memory T", "3"="Treg", "4"="Cycling T",
            "5"="Mono/Macrophage", "6"="NK", "7"="B cell", "8"="Memory-like T",
            "9"="CD8 T", "10"="Unresolved T", "11"="pDC", "12"="Plasma",
            "13"="CD8 T")
obj$celltype <- unname(labels[as.character(obj$RNA_snn_res.0.4)])
table(obj$celltype)
saveRDS(obj, "pd1_annotated.rds")

# independent check with a reference dataset (needs internet)
ref  <- celldex::MonacoImmuneData()
pred <- SingleR(test = LayerData(obj, layer = "data"),
                ref = ref, labels = ref$label.main)
obj$singler <- pred$labels
table(obj$celltype, obj$singler)
saveRDS(obj, "pd1_annotated.rds")

library(Seurat)
# run from the repository root
obj <- readRDS("pd1_annotated.rds")

pre <- subset(obj, subset = timepoint == "Pre" & celltype == "Mono/Macrophage")
table(pre$patient, pre$response)

#load(file ="isthmus.Robj")
#load(file ="Epi_cluster_pp.Robj")

intestine.integrated <- Epi_cluster_pp
intestine.query <- isD

intestine.integrated <- NormalizeData(intestine.integrated)
intestine.integrated <- FindVariableFeatures(intestine.integrated)
intestine.integrated <- ScaleData(intestine.integrated)

intestine.query <- NormalizeData(intestine.query)
intestine.query <- FindVariableFeatures(intestine.query)
intestine.query <- ScaleData(intestine.query)

intestine.anchors <- FindTransferAnchors(reference = intestine.integrated, query = intestine.query,
                                         dims = 1:30, reference.reduction = "pca")

predictions <- TransferData(anchorset = intestine.anchors, refdata = intestine.integrated$seurat_clusters,
                            dims = 1:30)
intestine.query <- AddMetaData(intestine.query, metadata = predictions)

intestine.query$prediction.match <- intestine.query$predicted.id == intestine.query$seurat_clusters
table(intestine.query$prediction.match)
table(intestine.query$predicted.id)
intestine.integrated <- RunUMAP(intestine.integrated, dims = 1:50, reduction = "harmony", return.model = TRUE)
intestine.query <- MapQuery(anchorset = intestine.anchors, reference = intestine.integrated, query = intestine.query,
                            refdata = list(celltype = "seurat_clusters"), reference.reduction = "harmony", reduction.model = "umap")
intestine.integrated$seurat_clusters
intestine.query$seurat_clusters

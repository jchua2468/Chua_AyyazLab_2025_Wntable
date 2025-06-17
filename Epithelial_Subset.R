Epi_cluster <- subset(total_All, idents = c(3,11,10,12), invert = TRUE)

Epi_cluster <- NormalizeData(object = Epi_cluster)
Epi_cluster <-FindVariableFeatures(Epi_cluster,selection.method = "vst", nfeatures = 2000, verbose = TRUE)
Epi_cluster <- ScaleData(object = Epi_cluster)
Epi_clusterPCA <- RunPCA(object = Epi_cluster, features = rownames(Epi_cluster), pc.genes =  rownames(Epi_cluster@data), do.print = TRUE, pcs.print = 1:5, genes.print = 5, pcs.compute = 50)

png(filename ="EPI/not_corrected_paper.png", units = "in",  res = 300, width = 10, height = 8)
options(repr.plot.height = 5, repr.plot.width = 12)
p1 <- DimPlot(object = Epi_clusterPCA, reduction = "pca", pt.size = 1, group.by = "Paper")
p2 <- VlnPlot(object = Epi_clusterPCA, features = "PC_1", group.by = "Paper",  pt.size = 1)
(p1+p2)
dev.off()

options(repr.plot.height = 2.5, repr.plot.width = 6)
epi_total_All <- Epi_clusterPCA %>%
  RunHarmony("Paper", plot_convergence = TRUE, sigma = 0.04)

harmony_embeddings <- Embeddings(epi_total_All, 'harmony')
harmony_embeddings[1:5, 1:5]


epi_total_All <- epi_total_All %>% 
  RunUMAP(reduction = "harmony", dims = 1:50) %>% 
  FindNeighbors(reduction = "harmony", dims = 1:35) %>% 
  FindClusters(resolution = 0.5) %>% 
  identity()

png(file = "EPI/Elbow.png",units = "in",width = 8, height =8, res = 300)
ElbowPlot(epi_total_All)
dev.off()

png(filename ="EPI/corrected_paper.png", units = "in",  res = 300, width = 10, height = 8)
options(repr.plot.height = 5, repr.plot.width = 12)
p1 <- DimPlot(object = epi_total_All, reduction = "harmony", pt.size = 1, group.by = "Paper")
p2 <- VlnPlot(object = epi_total_All, features = "harmony_1", group.by = "Paper",  pt.size = 1)
(p1+p2)
dev.off()

### Further Streamline ####

Epi_cluster <- subset(Epi_cluster_pp1, idents = c(33,22), invert = TRUE)

Epi_cluster <- NormalizeData(object = Epi_cluster)
Epi_cluster <-FindVariableFeatures(Epi_cluster,selection.method = "vst", nfeatures = 2000, verbose = TRUE)
Epi_cluster <- ScaleData(object = Epi_cluster)
Epi_clusterPCA <- RunPCA(object = Epi_cluster, features = rownames(Epi_cluster), pc.genes =  rownames(Epi_cluster@data), do.print = TRUE, pcs.print = 1:5, genes.print = 5, pcs.compute = 50)

png(filename ="EPI_FR/not_corrected_paper.png", units = "in",  res = 300, width = 10, height = 8)
options(repr.plot.height = 5, repr.plot.width = 12)
p1 <- DimPlot(object = Epi_clusterPCA, reduction = "pca", pt.size = 1, group.by = "Paper")
p2 <- VlnPlot(object = Epi_clusterPCA, features = "PC_1", group.by = "Paper",  pt.size = 1)
(p1+p2)
dev.off()

options(repr.plot.height = 2.5, repr.plot.width = 6)
epi_total_All <- Epi_clusterPCA %>%
  RunHarmony("Paper", plot_convergence = TRUE, sigma = 0.08)

harmony_embeddings <- Embeddings(epi_total_All, 'harmony')
harmony_embeddings[1:5, 1:5]


epi_total_All <- epi_total_All %>% 
  RunUMAP(reduction = "harmony", dims = 1:20, return.model = TRUE) %>% 
  FindNeighbors(reduction = "harmony", dims = 1:20) %>% 
  FindClusters(resolution = 0.4) %>% 
  identity()

png(file = "EPI_FR/Elbow.png",units = "in",width = 8, height =8, res = 300)
ElbowPlot(epi_total_All)
dev.off()

png(filename ="EPI_FR/corrected_paper.png", units = "in",  res = 300, width = 10, height = 8)
options(repr.plot.height = 5, repr.plot.width = 12)
p1 <- DimPlot(object = epi_total_All, reduction = "harmony", pt.size = 1, group.by = "Paper")
p2 <- VlnPlot(object = epi_total_All, features = "harmony_1", group.by = "Paper",  pt.size = 1)
(p1+p2)
dev.off()



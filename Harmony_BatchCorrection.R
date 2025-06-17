merge_pc = total.merge
merge_pc <- NormalizeData(object = merge_pc)
merge_pc <-FindVariableFeatures(merge_pc,selection.method = "vst", nfeatures = 2000, verbose = TRUE)
merge_pc <- ScaleData(object = merge_pc)
merge_pc <- RunPCA(object = merge_pc, features = rownames(merge_pc), pc.genes =  rownames(merge_pc@data), 
                   do.print = TRUE, pcs.print = 1:5, genes.print = 5, pcs.compute = 50)

png(filename ="TOTAL/not_corrected_paper.png", units = "in",  res = 300, width = 10, height = 8)
options(repr.plot.height = 5, repr.plot.width = 12)
p1 <- DimPlot(object = merge_pc, reduction = "pca", pt.size = 1, group.by = "Paper")
p2 <- VlnPlot(object = merge_pc, features = "PC_1", group.by = "Paper",  pt.size = 1)
(p1+p2)
dev.off()

options(repr.plot.height = 2.5, repr.plot.width = 6)
total_All <- merge_pc %>%
  RunHarmony("Paper", plot_convergence = TRUE, sigma = 0.12)

harmony_embeddings <- Embeddings(total_All, 'harmony')
harmony_embeddings[1:5, 1:5]

total_All <- total_All %>% 
  RunUMAP(reduction = "harmony", dims = 1:35) %>% 
  FindNeighbors(reduction = "harmony", dims = 1:20) %>% 
  FindClusters(resolution = 0.1) %>% 
  identity()

png(filename ="TOTAL/corrected_paper.png", units = "in",  res = 300, width = 10, height = 8)
options(repr.plot.height = 5, repr.plot.width = 12)
p1 <- DimPlot(object = total_All, reduction = "harmony", pt.size = 1, group.by = "Paper")
p2 <- VlnPlot(object = total_All, features = "harmony_1", group.by = "Paper",  pt.size = 1)
(p1+p2)
dev.off()
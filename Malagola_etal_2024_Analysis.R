TE001 <- Read10X_h5("QUERY/Isthmus/TE001_filtered_feature_bc_matrix.h5", use.names = TRUE, unique.features = TRUE)
TE001_seurat <- CreateSeuratObject(counts = TE001, project = "TE001",min.cells = 3, min.features = 200)
TE001_seurat@meta.data$sample_info <- "Normal"
TE001_seurat@meta.data$Day <- "Day0"

TE002 <- Read10X_h5("QUERY/Isthmus/TE002_filtered_feature_bc_matrix.h5", use.names = TRUE, unique.features = TRUE)
TE002_seurat <- CreateSeuratObject(counts = TE002, project = "TE002", min.cells = 3, min.features = 200)
TE002_seurat@meta.data$sample_info <- "Radiation"
TE002_seurat@meta.data$Day <- "Day2.5"

TE005 <- Read10X_h5("QUERY/Isthmus/TE005_filtered_feature_bc_matrix.h5", use.names = TRUE, unique.features = TRUE)
TE005_seurat <- CreateSeuratObject(counts = TE005, project = "TE005",min.cells = 3, min.features = 200)
TE005_seurat@meta.data$sample_info <- "Normal"
TE005_seurat@meta.data$Day <- "Day0"

TE006 <- Read10X_h5("QUERY/Isthmus/TE006_filtered_feature_bc_matrix.h5", use.names = TRUE, unique.features = TRUE)
TE006_seurat <- CreateSeuratObject(counts = TE006, project = "TE006",min.cells = 3, min.features = 200)
TE006_seurat@meta.data$sample_info <- "DT_Treated"
TE006_seurat@meta.data$Day <- "Day0"

merged_seurat <- merge(TE001_seurat, y = c(TE002_seurat,TE005_seurat,TE006_seurat), 
                       add.cell.ids = c("TE001_seurat","TE002_seurat","TE005_seurat","TE006_seurat"))
merged_seurat@meta.data$Paper <- "Isthmus"
saveRDS(merged_seurat, file = "QUERY_PROCESSED/Isthmus_seurat.RDS")

isD <- readRDS(file = "QUERY_PROCESSED/Isthmus_seurat.RDS")
DefaultAssay(isD) <- "RNA"
isD[["percent.mt"]] <- PercentageFeatureSet(isD, pattern = "^mt-")
VlnPlot(isD, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
isD <- subset(isD, subset = nFeature_RNA > 200 & nFeature_RNA < 7500 & percent.mt < 25)

isD <- NormalizeData(object = isD)
isD <- FindVariableFeatures(isD, selection.method = "vst", nfeatures = 2000, assay = "RNA")
isD <- ScaleData(object = isD)
isD <- RunPCA(object = isD, features = rownames(isD), pc.genes =  rownames(isD@data), 
              do.print = TRUE, pcs.print = 1:5, genes.print = 5, pcs.compute = 50)

options(repr.plot.height = 2.5, repr.plot.width = 6)
isD <- isD %>%
  RunHarmony("orig.ident", plot_convergence = TRUE, sigma = 0.03)

harmony_embeddings <- Embeddings(isD, 'harmony')
harmony_embeddings[1:5, 1:5]

isD <- isD %>% 
  RunUMAP(reduction = "harmony", dims = 1:35) %>% 
  FindNeighbors(reduction = "harmony", dims = 1:50) %>% 
  FindClusters(resolution = 0.5) %>% 
  identity()

cell_counts <- table( isD$orig.ident)
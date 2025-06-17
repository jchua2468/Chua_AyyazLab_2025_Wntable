### AYYAZ 2019 ####
C04 <- Read10X(data.dir = "Raw_Data/Ayyaz_2019/C04/")
C04_seurat <- CreateSeuratObject(counts = C04, project = "C04", min.cells = 3, min.features = 200)
C04_seurat@meta.data$sample_info <- "full intestine no radiation"
C04_seurat@meta.data$Day <- "Day0"

C05 <- Read10X(data.dir = "Raw_Data/Ayyaz_2019/C05/")
C05_seurat <- CreateSeuratObject(counts = C05, project = "C05", min.cells = 3, min.features = 200)
C05_seurat@meta.data$sample_info <- "crypts only no radiation"
C05_seurat@meta.data$Day <- "Day0"

C06 <- Read10X(data.dir = "Raw_Data/Ayyaz_2019/C06/")
C06_seurat <- CreateSeuratObject(counts = C06, project = "C06", min.cells = 3, min.features = 200)
C06_seurat@meta.data$sample_info <- "full intestine with radiation"
C06_seurat@meta.data$Day <- "Day3"

C07 <- Read10X(data.dir = "Raw_Data/Ayyaz_2019/C07/")
C07_seurat <- CreateSeuratObject(counts = C07, project = "C07", min.cells = 3, min.features = 200)
C07_seurat@meta.data$sample_info <- "crypts only with radiation"
C07_seurat@meta.data$Day <- "Day3"

merged_seurat <- merge(C04_seurat, y = c(C05_seurat,C06_seurat,C07_seurat), add.cell.ids = c("C04_seurat","C05_seurat", "C06_seurat","C07_seurat"))
merged_seurat@meta.data$Paper <- "Ayyaz_2019"

DefaultAssay(merged_seurat) <- "RNA"
merged_seurat[["percent.mt"]] <- PercentageFeatureSet(merged_seurat, pattern = "^mt-")
merge_pc <- subset(merged_seurat, subset = nFeature_RNA > 200 & nFeature_RNA < 7000 & percent.mt < 25)

saveRDS(merged_seurat, file = "PROCESSED/Ayyaz_2019_seurat.RDS")

### MULTIOMICS ####
### Loading in Data A09_C3###
A09_C1_data <- Read10X(data.dir = "Raw_Data/Multomics/A09_C1/filtered_feature_bc_matrix /")

rna_counts <- A09_C1_data$`Gene Expression`
atac_counts <- A09_C1_data$Peaks

int_09 <- CreateSeuratObject(counts = rna_counts)
int_09@meta.data$Day <- "Day0"
int_09[["percent.mt"]] <- PercentageFeatureSet(int_09, pattern = "^mt-")

grange.counts <- StringToGRanges(rownames(atac_counts), sep = c(":", "-"))
grange.use <- seqnames(grange.counts) %in% standardChromosomes(grange.counts)
atac_counts <- atac_counts[as.vector(grange.use), ]
annotations <- GetGRangesFromEnsDb(ensdb = EnsDb.Mmusculus.v79)
seqlevelsStyle(annotations) <- 'UCSC'
genome(annotations) <- "mm39"

frag.file <- "Raw_Data/Multomics/A09_C1/atac_fragments.tsv.gz"
chrom_assay <- CreateChromatinAssay(
  counts = atac_counts,
  sep = c(":", "-"),
  genome = 'mm39',
  fragments = frag.file,
  min.cells = 10,
  annotation = annotations)
int_09[["ATAC"]] <- chrom_assay

### Loading in Data A10_C2###
A10_C2_data <- Read10X(data.dir = "Raw_Data/Multomics/A10_C2/filtered_feature_bc_matrix/")

rna_counts <- A10_C2_data$`Gene Expression`
atac_counts <- A10_C2_data$Peaks

int_10 <- CreateSeuratObject(counts = rna_counts)
int_10@meta.data$Day <- "Day1"
int_10[["percent.mt"]] <- PercentageFeatureSet(int_10, pattern = "^mt-")

grange.counts <- StringToGRanges(rownames(atac_counts), sep = c(":", "-"))
grange.use <- seqnames(grange.counts) %in% standardChromosomes(grange.counts)
atac_counts <- atac_counts[as.vector(grange.use), ]
annotations <- GetGRangesFromEnsDb(ensdb = EnsDb.Mmusculus.v79)
seqlevelsStyle(annotations) <- 'UCSC'
genome(annotations) <- "mm39"

frag.file <- "Raw_Data/Multomics/A10_C2/atac_fragments.tsv.gz"
chrom_assay <- CreateChromatinAssay(
  counts = atac_counts,
  sep = c(":", "-"),
  genome = 'mm39',
  fragments = frag.file,
  min.cells = 10,
  annotation = annotations)
int_10[["ATAC"]] <- chrom_assay

### Loading in Data A11_C3###
A11_C3_data <- Read10X(data.dir = "Raw_Data/Multomics/A11_C3/filtered_feature_bc_matrix 2/")

rna_counts <- A11_C3_data$`Gene Expression`
atac_counts <- A11_C3_data$Peaks

int_11 <- CreateSeuratObject(counts = rna_counts)
int_11@meta.data$Day <- "Day2"
int_11[["percent.mt"]] <- PercentageFeatureSet(int_11, pattern = "^mt-")

grange.counts <- StringToGRanges(rownames(atac_counts), sep = c(":", "-"))
grange.use <- seqnames(grange.counts) %in% standardChromosomes(grange.counts)
atac_counts <- atac_counts[as.vector(grange.use), ]
annotations <- GetGRangesFromEnsDb(ensdb = EnsDb.Mmusculus.v79)
seqlevelsStyle(annotations) <- 'UCSC'
genome(annotations) <- "mm39"

frag.file <- "Raw_Data/Multomics/A11_C3/atac_fragments.tsv.gz"
chrom_assay <- CreateChromatinAssay(
  counts = atac_counts,
  sep = c(":", "-"),
  genome = 'mm39',
  fragments = frag.file,
  min.cells = 10,
  annotation = annotations)
int_11[["ATAC"]] <- chrom_assay

### Loading in Data A12_C4###
A12_C4_data <- Read10X(data.dir = "Raw_Data/Multomics/A12_C4/filtered_feature_bc_matrix 2/")

rna_counts <- A12_C4_data$`Gene Expression`
atac_counts <- A12_C4_data$Peaks

int_12 <- CreateSeuratObject(counts = rna_counts)
int_12@meta.data$Day <- "Day4"
int_12[["percent.mt"]] <- PercentageFeatureSet(int_12, pattern = "^mt-")

grange.counts <- StringToGRanges(rownames(atac_counts), sep = c(":", "-"))
grange.use <- seqnames(grange.counts) %in% standardChromosomes(grange.counts)
atac_counts <- atac_counts[as.vector(grange.use), ]
annotations <- GetGRangesFromEnsDb(ensdb = EnsDb.Mmusculus.v79)
seqlevelsStyle(annotations) <- 'UCSC'
genome(annotations) <- "mm39"

frag.file <- "Raw_Data/Multomics/A12_C4/atac_fragments.tsv.gz"
chrom_assay <- CreateChromatinAssay(
  counts = atac_counts,
  sep = c(":", "-"),
  genome = 'mm39',
  fragments = frag.file,
  min.cells = 10,
  annotation = annotations)
int_12[["ATAC"]] <- chrom_assay

crypt.big <- merge(int_09, y = c(int_10,int_11,int_12))
crypt.big$Paper <- "Multiomics"

DefaultAssay(crypt.big) <- "RNA"
crypt.big[["percent.mt"]] <- PercentageFeatureSet(crypt.big, pattern = "^mt-")

# Visualize pre-quality control data
png(file = "Pre_qc/Multiomics_preqc.png", units = "in", width = 20, height = 10, res = 300)
VlnPlot(crypt.big, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
dev.off()

# Subset the data for quality control
crypt.big <- subset(crypt.big, subset = nFeature_RNA > 200 & nFeature_RNA < 5000 & percent.mt < 40)

# Visualize post-quality control data
png(file = "Post_qc/Multiomics_post_qc.png", units = "in", width = 20, height = 10, res = 300)
VlnPlot(crypt.big, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
dev.off()

saveRDS(crypt.big, file = "PROCESSED/Multiomics.RDS")

### MORRAL_2024 ####
#WT NR DAY 0#
WTNRD0 <- Read10X(data.dir = "Raw_Data/Morral_2024/WTNRD0/")
WTNRD0_seurat <- CreateSeuratObject(counts = WTNRD0, project = "WTNRD0", min.cells = 3, min.features = 200)
WTNRD0_seurat@meta.data$sample_info <- "noradiation"
WTNRD0_seurat@meta.data$Day <- "Day0"

#WT IR DAY 0#
WTIRD0 <- Read10X(data.dir = "Raw_Data/Morral_2024/WTIRD0/")
WTIRD0_seurat <- CreateSeuratObject(counts = WTIRD0, project = "WTIRD0", min.cells = 3, min.features = 200)
WTIRD0_seurat@meta.data$sample_info <- "radiation"
WTIRD0_seurat@meta.data$Day <- "Day2"

#WT NR DAY 2#
WTNRD2 <- Read10X(data.dir = "Raw_Data/Morral_2024/WTNRD2/")
WTNRD2_seurat <- CreateSeuratObject(counts = WTNRD2, project = "WTNRD2", min.cells = 3, min.features = 200)
WTNRD2_seurat@meta.data$sample_info <- "noradiation"
WTNRD2_seurat@meta.data$Day <- "Day0"

#WT IR DAY 2#
WTIRD2 <- Read10X(data.dir = "Raw_Data/Morral_2024/WTIRD2/")
WTIRD2_seurat <- CreateSeuratObject(counts = WTIRD2, project = "WTIRD2", min.cells = 3, min.features = 200)
WTIRD2_seurat@meta.data$sample_info <- "radiation"
WTIRD2_seurat@meta.data$Day <- "Day2"

merged_seurat <- merge(WTNRD0_seurat, y = c(WTIRD0_seurat, WTNRD2_seurat, WTIRD2_seurat), 
                       add.cell.ids = c("WTNRD0_seurat", "WTIRD0_seurat", "WTNRD2_seurat", "WTIRD2_seurat"))
merged_seurat@meta.data$Paper <- "Morral_2024"

DefaultAssay(merged_seurat) <- "RNA"
merged_seurat[["percent.mt"]] <- PercentageFeatureSet(merged_seurat, pattern = "^mt-")

png(file = "Pre_qc/Morral_preqc.png", units = "in", width = 20, height = 10, res = 300)
VlnPlot(merged_seurat, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
dev.off()

merged_seurat <- subset(merged_seurat, subset = nFeature_RNA > 200 & nFeature_RNA < 8000 & percent.mt < 15)

png(file = "Post_qc/Morral_post_qc.png", units = "in", width = 20, height = 10, res = 300)
VlnPlot(merged_seurat, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
dev.off()

saveRDS(merged_seurat, file = "PROCESSED/Morral_2024_seurat.RDS")

### Zwick_2023 ####
TI <- Read10X(data.dir = "Raw_Data/Zwick_2023/")
TI_seurat <- CreateSeuratObject(counts = TI, project = "TI", min.cells = 3, min.features = 200)
TI_seurat@meta.data$Day <- "Day0"
TI_seurat@meta.data$Paper <- "Zwick_2023"

TI_seurat <- NormalizeData(TI_seurat)
TI_seurat <- FindVariableFeatures(TI_seurat)
TI_seurat <- ScaleData(TI_seurat)

DefaultAssay(TI_seurat) <- "RNA"
TI_seurat[["percent.mt"]] <- PercentageFeatureSet(TI_seurat, pattern = "^mt-")

TI_seurat <- subset(TI_seurat, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & percent.mt < 15)

saveRDS(TI_seurat, file = "PROCESSED/Zwick_2023_seurat.RDS")

### HABER_2017 ####
main_folder <- "Raw_Data/Haber_2017/" 
subfolders <- list.dirs(main_folder, recursive = FALSE)
seurat_objects <- list()
for (folder in subfolders) {
  data <- Read10X(data.dir = folder)
  seurat_object <- CreateSeuratObject(counts = data)
  seurat_objects[[folder]] <- seurat_object
}
merged_seurat <- Reduce(function(x, y) merge(x, y), seurat_objects)

merged_seurat@meta.data$Paper <- "Haber_2017"
merged_seurat@meta.data$Day <- "Day0"

merged_seurat <- NormalizeData(merged_seurat)
merged_seurat <- FindVariableFeatures(merged_seurat)
merged_seurat <- ScaleData(merged_seurat)

DefaultAssay(merged_seurat) <- "RNA"
merged_seurat[["percent.mt"]] <- PercentageFeatureSet(merged_seurat, pattern = "^mt-")
merged_seurat <- subset(merged_seurat, subset = nFeature_RNA > 200 & nFeature_RNA < 3500 & percent.mt < 20)

saveRDS(merged_seurat, file = "PROCESSED/Haber_2017_seurat.RDS")

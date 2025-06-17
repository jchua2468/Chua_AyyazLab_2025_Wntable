objects <- list()
seurat_objs <- list.files("PROCESSED/") 
for (p_obj in seurat_objs){
  file <- readRDS(paste("PROCESSED/", p_obj, sep = ""))
  objects <- append(objects, file)
}
total.merge <- Reduce(merge,objects)

save(total.merge, file = "total.merge.Robj")
#load(file ="total.merge.Robj")

total.merge_metadata <- total.merge@meta.data

average_nUMI <- int_metadata %>%
  dplyr::group_by(Celltypes2, Paper2) %>%
  dplyr::summarise(Average_nUMI = mean(nUMI, na.rm = TRUE), .groups = 'drop')
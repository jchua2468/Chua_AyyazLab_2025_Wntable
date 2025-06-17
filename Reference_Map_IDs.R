new_cluster_ids <- c(
  "Lgr5", "Enterocytes", "Enterocytes", "Goblet", "TA", 
  "Paneth", "Enteroendocrine", "Enteroendocrine", "Tuft", "revSC", 
  "Goblet"
)
names(new_cluster_ids) <- levels(Epi_cluster_pp)
Epi_cluster_pp <- RenameIdents(Epi_cluster_pp, new_cluster_ids)
Epi_cluster_pp$New_Labels <- Idents(Epi_cluster_pp)
head(Epi_cluster_pp@meta.data)
table(Epi_cluster_pp$New_Labels)

p1 <- DimPlot(Epi_cluster_pp, reduction = "umap", split.by = "Paper", raster=FALSE)
p2 <- DimPlot(Epi_cluster_pp, reduction = "umap", label = TRUE, repel = TRUE, raster=FALSE)
png(file = "EPI_FR/Epi_UMAP.png",units = "in",width = 14, height =6, res = 300)
p1 + p2
dev.off()

contingency_table <- table(Epi_cluster_pp$New_Labels, Epi_cluster_pp$Day)
contingency_table
contingency_table <- prop.table(contingency_table, margin = 2) * 100 
contingency_table <- prop.table(contingency_table, margin = 1) * 100
contingency_table
long_data <- melt(contingency_table)
colnames(long_data) <- c("Type", "Day", "Percentage")

ggplot(long_data, aes(x = Type, y = Percentage, fill = Day)) +
  geom_bar(stat = "identity", position = "dodge") +
  labs(x = "Type", y = "Day", fill = "Percentage") +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5),
    axis.text.y = element_text(size = 5))
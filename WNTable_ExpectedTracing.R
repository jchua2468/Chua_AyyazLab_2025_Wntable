
### Lineage tracing overlap modelling


library(ggplot2)
library(dplyr)
library(tidyr)
library(stringr)


# Define expression bins (no VeryHigh or _Neg categories)
categorize_expression <- function(expr_vector, gene_name) {
  expr_vector <- as.numeric(expr_vector)  # convert sparse to dense
  out <- rep(NA, length(expr_vector))  # default to NA (used to detect double-negatives)
  is_pos <- expr_vector > 0
  out[is_pos] <- as.character(cut(
    expr_vector[is_pos],
    breaks = c(0, 0.75, 1.5, 3),
    labels = paste0(gene_name, c("_Low", "_Med", "_High")),
    right = FALSE
  ))
  return(out)
}

# Categorize Lgr5 and Fgfbp1 expression
Epi_cluster_pp4_Day0BB@meta.data$Lgr5_Level <- categorize_expression(expr_data["Lgr5", ], "Lgr5")
Epi_cluster_pp4_Day0BB@meta.data$Fgfbp1_Level <- categorize_expression(expr_data["Fgfbp1", ], "Fgfbp1")

# Optional: Check how many are NA
table(Epi_cluster_pp4_Day0BB@meta.data$Lgr5_Level, useNA = "always")
table(Epi_cluster_pp4_Day0BB@meta.data$Fgfbp1_Level, useNA = "always")

# Combine into unified label (include "Double_Neg" for double-negative)
meta <- Epi_cluster_pp4_Day0BB@meta.data
Epi_cluster_pp4_Day0BB@meta.data$CombinedLabel <- ifelse(
  !is.na(meta$Lgr5_Level) & !is.na(meta$Fgfbp1_Level),
  "Double_Pos",
  ifelse(
    !is.na(meta$Lgr5_Level),
    meta$Lgr5_Level,
    ifelse(!is.na(meta$Fgfbp1_Level),
           meta$Fgfbp1_Level,
           "Double_Neg")
  )
)

# Tabulate and convert to percentage per CellType
label_table <- table(Epi_cluster_pp4_Day0BB@meta.data$CombinedLabel,
                     Epi_cluster_pp4_Day0BB@meta.data$Celltypes2)
label_pct <- prop.table(label_table, margin = 2) * 100
label_df <- as.data.frame(label_pct)
colnames(label_df) <- c("Label", "CellType", "Percentage")

# Define ordered levels for plotting (remove _Neg)
color_levels <- c(
  "Lgr5_High", "Lgr5_Med", "Lgr5_Low",
  "Fgfbp1_High", "Fgfbp1_Med", "Fgfbp1_Low",
  "Double_Pos", "Double_Neg"
)
label_df$Label <- factor(label_df$Label, levels = color_levels)



# Restrict to assumed tissue-generating compartments
stem_df <- label_df %>%
  filter(CellType %in% c("CBC1", "CBC2", "TA"))

# Define label classes
lgr5_only_labels <- c("Lgr5_High", "Lgr5_Med", "Lgr5_Low")
fgfbp1_only_labels <- c("Fgfbp1_High", "Fgfbp1_Med", "Fgfbp1_Low")
double_pos_labels <- c("Lgr5_Pos/Fgfbp1_High", "Lgr5_Pos/Fgfbp1_Med", "Lgr5_Pos/Fgfbp1_Low")

# Summarize per compartment
comp_summary <- stem_df %>%
  group_by(CellType) %>%
  summarise(
    Lgr5_total = sum(Percentage[Label %in% c(lgr5_only_labels, double_pos_labels)], na.rm = TRUE),
    Fgfbp1_total = sum(Percentage[Label %in% c(fgfbp1_only_labels, double_pos_labels)], na.rm = TRUE),
    Double_pos_total = sum(Percentage[Label %in% double_pos_labels], na.rm = TRUE),
    .groups = "drop"
  )

print(comp_summary)

# Primary analysis: equal-weight pooled CBC1 + CBC2 + TA model
pooled <- comp_summary %>%
  summarise(
    Lgr5_total = sum(Lgr5_total),
    Fgfbp1_total = sum(Fgfbp1_total),
    Double_pos_total = sum(Double_pos_total)
  )

coverage_F_given_L <- pooled$Double_pos_total / pooled$Lgr5_total
coverage_L_given_F <- pooled$Double_pos_total / pooled$Fgfbp1_total

cat("If Lgr5+ cells generate 100% of tissue,\n")
cat("predicted percentage also attributable to Fgfbp1+ cells = ",
    round(100 * coverage_F_given_L, 2), "%\n\n", sep = "")

cat("If Fgfbp1+ cells generate 100% of tissue,\n")
cat("predicted percentage also attributable to Lgr5+ cells = ",
    round(100 * coverage_L_given_F, 2), "%\n\n", sep = "")

# Compartment-specific values and plausible range
comp_specific <- comp_summary %>%
  mutate(
    F_given_L = Double_pos_total / Lgr5_total,
    L_given_F = Double_pos_total / Fgfbp1_total
  )

print(comp_specific)

cat("Range for Fgfbp1 coverage if Lgr5 is the full stem pool: ",
    round(100 * min(comp_specific$F_given_L), 2), "% to ",
    round(100 * max(comp_specific$F_given_L), 2), "%\n", sep = "")

cat("Range for Lgr5 coverage if Fgfbp1 is the full stem pool: ",
    round(100 * min(comp_specific$L_given_F), 2), "% to ",
    round(100 * max(comp_specific$L_given_F), 2), "%\n\n", sep = "")

# FINAL: weighted model if CBC1, CBC2, and TA contribute
# Weights: equally assigned
weights_df <- tibble(
  CellType = c("CBC1", "CBC2", "TA"),
  weight = c(1/3, 1/3, 1/3)   # equal weighting
)

weighted_summary <- comp_summary %>%
  left_join(weights_df, by = "CellType") %>%
  summarise(
    weighted_Lgr5 = sum(weight * Lgr5_total),
    weighted_Fgfbp1 = sum(weight * Fgfbp1_total),
    weighted_Double = sum(weight * Double_pos_total)
  )

weighted_F_given_L <- weighted_summary$weighted_Double / weighted_summary$weighted_Lgr5
weighted_L_given_F <- weighted_summary$weighted_Double / weighted_summary$weighted_Fgfbp1

cat("Weighted model:\n")
cat("Fgfbp1 coverage if Lgr5 defines full stem pool = ",
    round(100 * weighted_F_given_L, 2), "%\n", sep = "")
cat("Lgr5 coverage if Fgfbp1 defines full stem pool = ",
    round(100 * weighted_L_given_F, 2), "%\n\n", sep = "")

# FINAL2: expression-strength-weighted model
# Allows High / Med / Low to contribute differently

# Example potency weights
w_expr <- c(
  "Lgr5_High" = 1.0,
  "Lgr5_Med" = 0.5,
  "Lgr5_Low" = 0.25,
  "Fgfbp1_High" = 1.0,
  "Fgfbp1_Med" = 0.5,
  "Fgfbp1_Low" = 0.25,
  "Lgr5_Pos/Fgfbp1_High" = 1.0,
  "Lgr5_Pos/Fgfbp1_Med" = 0.5,
  "Lgr5_Pos/Fgfbp1_Low" = 0.25,
  "Double_Neg" = 0
)

weighted_expr <- stem_df %>%
  mutate(weight_expr = unname(w_expr[Label])) %>%
  group_by(CellType) %>%
  summarise(
    Lgr5_weighted = sum(
      Percentage[Label %in% c(lgr5_only_labels, double_pos_labels)] *
        weight_expr[Label %in% c(lgr5_only_labels, double_pos_labels)],
      na.rm = TRUE
    ),
    Fgfbp1_weighted = sum(
      Percentage[Label %in% c(fgfbp1_only_labels, double_pos_labels)] *
        weight_expr[Label %in% c(fgfbp1_only_labels, double_pos_labels)],
      na.rm = TRUE
    ),
    Double_weighted = sum(
      Percentage[Label %in% double_pos_labels] *
        weight_expr[Label %in% double_pos_labels],
      na.rm = TRUE
    ),
    .groups = "drop"
  )

print(weighted_expr)

weighted_expr_pooled <- weighted_expr %>%
  summarise(
    Lgr5_weighted = sum(Lgr5_weighted),
    Fgfbp1_weighted = sum(Fgfbp1_weighted),
    Double_weighted = sum(Double_weighted)
  )

cat("Expression-strength-weighted model:\n")
cat("Fgfbp1 coverage if Lgr5 defines full stem pool = ",
    round(100 * weighted_expr_pooled$Double_weighted / weighted_expr_pooled$Lgr5_weighted, 2),
    "%\n", sep = "")
cat("Lgr5 coverage if Fgfbp1 defines full stem pool = ",
    round(100 * weighted_expr_pooled$Double_weighted / weighted_expr_pooled$Fgfbp1_weighted, 2),
    "%\n", sep = "")

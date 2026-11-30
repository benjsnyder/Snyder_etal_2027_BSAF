# ============================================
# Interneuron DEG Analysis: ACC vs LPFC
# Comparing regions within each InN subtype
# ============================================

library(Seurat)
library(tidyverse)
library(openxlsx)

# Load interneuron data
seurat_inn <- readRDS("InN_cluster.rds")



#####################################################
# DEG analysis
#####################################################
cat("========================================\n")
cat("INTERNEURON DEG ANALYSIS: ACC vs LPFC\n")
cat("========================================\n\n")

# ============================================
# Data preparation
# ============================================

# Subset to only ACC and LPFC (exclude V1)
seurat_subset <- subset(seurat_inn, subset = region %in% c("ACC", "LPFC"))

cat("Total cells after filtering to ACC and LPFC:", ncol(seurat_subset), "\n")
cat("  - ACC:", sum(seurat_subset@meta.data$region == "ACC"), "\n")
cat("  - LPFC:", sum(seurat_subset@meta.data$region == "LPFC"), "\n\n")

# Check cluster distribution
cat("Cluster distribution across regions:\n")
cluster_region_table <- table(seurat_subset@meta.data$seurat_clusters, 
                              seurat_subset@meta.data$region)
print(cluster_region_table)
cat("\n")

all_genes <- data.frame(rownames(seurat_inn[["RNA"]]@data))

# Show UMAP with clusters
DimPlot(seurat_inn, label = T)

# # Show UMAP with GABRA1 expressing highlighted
# positive_cells <- WhichCells(object = seurat_inn, expression = GABRA1 > 0)
# DimPlot(
#   object = seurat_inn,
#   cells.highlight = positive_cells,
#   cols.highlight = "red",
#   cols = "grey"
# )
# 
# # Show UMAP with GABRA3 expressing highlighted
# positive_cells <- WhichCells(object = seurat_inn, expression = GABRA3 > 0)
# DimPlot(
#   object = seurat_inn,
#   cells.highlight = positive_cells,
#   cols.highlight = "red",
#   cols = "grey"
# )
# 
# # Show UMAP with GABRA5 expressing highlighted
# positive_cells <- WhichCells(object = seurat_inn, expression = GABRA5 > 0)
# DimPlot(
#   object = seurat_inn,
#   cells.highlight = positive_cells,
#   cols.highlight = "red",
#   cols = "grey"
# )


# Show UMAP with PVALB expressing highlighted
positive_cells_PV <- WhichCells(object = seurat_inn, expression = PVALB > 0)
DimPlot(
  object = seurat_inn,
  cells.highlight = positive_cells_PV,
  cols.highlight = "red",
  cols = "grey"
)

# Show UMAP with CB expressing highlighted
positive_cells_CB <- WhichCells(object = seurat_inn, expression = CALB1 > 0)
DimPlot(
  object = seurat_inn,
  cells.highlight = positive_cells_CB,
  cols.highlight = "red",
  cols = "grey"
)

# # Show UMAP with SST expressing highlighted
# positive_cells_SST <- WhichCells(object = seurat_inn, expression = SST > 0)
# DimPlot(
#   object = seurat_inn,
#   cells.highlight = positive_cells_SST,
#   cols.highlight = "red",
#   cols = "grey"
# )

# Show UMAP with CCK expressing highlighted
positive_cells_CCK <- WhichCells(object = seurat_inn, expression = CCK > 0)
DimPlot(
  object = seurat_inn,
  cells.highlight = positive_cells_CCK,
  cols.highlight = "red",
  cols = "grey"
)
# 
# # Show UMAP with CR expressing highlighted
# positive_cells_CR <- WhichCells(object = seurat_inn, expression = CALB2 > 0)
# DimPlot(
#   object = seurat_inn,
#   cells.highlight = positive_cells_CR,
#   cols.highlight = "red",
#   cols = "grey"
# )
# 
# # Show UMAP with VIP expressing highlighted
# positive_cells_VIP <- WhichCells(object = seurat_inn, expression = VIP > 0)
# DimPlot(
#   object = seurat_inn,
#   cells.highlight = positive_cells_VIP,
#   cols.highlight = "red",
#   cols = "grey"
# )

# ============================================
# Generic DEG function for interneurons
# ============================================

run_DEG_comparison <- function(seurat_obj, 
                               comparison_name,
                               logfc_threshold = 0.10,
                               min_pct = 0.1,
                               test_method = "wilcox",
                               min_cells = 10) {
  
  # Set identity to region
  Idents(seurat_obj) <- "region"
  
  # Check cell counts
  cell_counts <- table(Idents(seurat_obj))
  cat("\n========================================\n")
  cat("Comparison:", comparison_name, "\n")
  cat("========================================\n")
  print(cell_counts)
  
  # Perform DEG analysis (ACC vs LPFC)
  if (all(c("ACC", "LPFC") %in% names(cell_counts)) && 
      cell_counts["ACC"] >= min_cells && cell_counts["LPFC"] >= min_cells) {
    
    deg_results <- FindMarkers(
      seurat_obj,
      ident.1 = "ACC",
      ident.2 = "LPFC",
      logfc.threshold = logfc_threshold,
      min.pct = min_pct,
      test.use = test_method,
      verbose = TRUE
    )
    
    # Add gene names and metadata
    deg_results$gene <- rownames(deg_results)
    deg_results$comparison <- comparison_name
    deg_results$ACC_cells <- cell_counts["ACC"]
    deg_results$LPFC_cells <- cell_counts["LPFC"]
    
    # Reorder columns
    deg_results <- deg_results %>%
      select(gene, comparison, ACC_cells, LPFC_cells, everything())
    
    # Print summary
    sig_genes <- sum(deg_results$p_val_adj < 0.05)
    sig_up_ACC <- sum(deg_results$p_val_adj < 0.05 & deg_results$avg_log2FC > 0)
    sig_down_ACC <- sum(deg_results$p_val_adj < 0.05 & deg_results$avg_log2FC < 0)
    
    cat("\nTotal genes tested:", nrow(deg_results), "\n")
    cat("Significant DEGs (padj < 0.05):", sig_genes, "\n")
    cat("  - Upregulated in ACC:", sig_up_ACC, "\n")
    cat("  - Downregulated in ACC (higher in LPFC):", sig_down_ACC, "\n")
    
    return(deg_results)
  } else {
    cat("ERROR: Insufficient cells for comparison\n")
    cat("Minimum required:", min_cells, "cells per region\n")
    return(NULL)
  }
}

# ============================================
# Comparison strategies
# ============================================

all_deg_results <- list()

# --------------------------------------------
# (i) Overall comparison: All InN ACC vs LPFC
# --------------------------------------------

cat("\n\n*** RUNNING COMPARISON (i): Overall InN ACC vs LPFC ***\n")
deg_overall <- run_DEG_comparison(
  seurat_subset,
  comparison_name = "Overall_AllInN_ACC_vs_LPFC",
  logfc_threshold = 0.10,
  min_pct = 0.1,
  test_method = "wilcox",
  min_cells = 10
)

if (!is.null(deg_overall)) {
  all_deg_results[["i_Overall_AllInN_ACC_vs_LPFC"]] <- deg_overall
}

# --------------------------------------------
# (ii) Per-cluster comparisons: ACC vs LPFC
# --------------------------------------------

cat("\n\n*** RUNNING COMPARISON (ii): Per-Cluster ACC vs LPFC ***\n")

# Get all unique clusters
clusters <- sort(unique(seurat_subset@meta.data$seurat_clusters))

for (cluster_id in clusters) {
  cat("\n\n+++ Processing Cluster", cluster_id, "+++\n")
  
  # Subset to specific cluster
  seurat_cluster <- subset(seurat_subset, subset = seurat_clusters == cluster_id)
  
  # Run DEG analysis
  deg_cluster <- run_DEG_comparison(
    seurat_cluster,
    comparison_name = paste0("Cluster_", cluster_id, "_ACC_vs_LPFC"),
    logfc_threshold = 0.10,
    min_pct = 0.1,
    test_method = "wilcox",
    min_cells = 10
  )
  
  if (!is.null(deg_cluster)) {
    all_deg_results[[paste0("ii_Cluster_", cluster_id, "_ACC_vs_LPFC")]] <- deg_cluster
  }
}

# # ============================================
# # Optional: Group clusters if you know subtypes
# # ============================================
# 
# # Example: If clusters 0,1,2 are PV-like, clusters 3,4 are SST-like, etc.
# # Uncomment and modify if you want to group clusters by known marker expression
# 
# cat("\n\n*** RUNNING COMPARISON (iii): Grouped by InN subtype ***\n")
# 
# # Example groupings (MODIFY BASED ON YOUR MARKER ANALYSIS)
# cluster_groups <- list(
#   "PV_like" = c(1, 5),
#   "SST_like" = c(0),
#   "CCK_like" = c(2)
# )
# 
# for (group_name in names(cluster_groups)) {
#   cluster_ids <- cluster_groups[[group_name]]
# 
#   cat("\n\n+++ Processing", group_name, "group (clusters:",
#       paste(cluster_ids, collapse=", "), ") +++\n")
# 
#   # Subset to grouped clusters
#   seurat_group <- subset(seurat_subset,
#                          subset = seurat_clusters %in% cluster_ids)
# 
#   # Run DEG analysis
#   deg_group <- run_DEG_comparison(
#     seurat_group,
#     comparison_name = paste0(group_name, "_ACC_vs_LPFC"),
#     logfc_threshold = 0.10,
#     min_pct = 0.1,
#     test_method = "wilcox",
#     min_cells = 10
#   )
# 
#   if (!is.null(deg_group)) {
#     all_deg_results[[paste0("iii_", group_name, "_ACC_vs_LPFC")]] <- deg_group
#   }
# }

# ============================================
# Group by marker gene expression (not clusters)
# ============================================

cat("\n\n*** RUNNING COMPARISON (iii): Grouped by marker gene expression ***\n")

# Define cell subsets based on gene expression
# Using WhichCells to identify cells expressing each marker

marker_groups <- list(
  "PVALB_positive" = WhichCells(seurat_subset, expression = PVALB > 0),
  "CALB1_positive" = WhichCells(seurat_subset, expression = CALB1 > 0),
  # "SST_positive" = WhichCells(seurat_subset, expression = SST > 0),
  # "CB_SST_positive" = WhichCells(seurat_subset, expression = CALB1 > 0 & SST > 0),
  "CCK_positive" = WhichCells(seurat_subset, expression = CCK > 0)
)

# Create "all others" group - cells that don't express any of the above markers
all_marker_cells <- unique(unlist(marker_groups))
all_cells <- colnames(seurat_subset)
other_cells <- setdiff(all_cells, all_marker_cells)
marker_groups[["Others"]] <- other_cells

# Print summary of cell counts per group
cat("\nCell counts per marker group:\n")
for (group_name in names(marker_groups)) {
  cat("  -", group_name, ":", length(marker_groups[[group_name]]), "cells\n")
}
cat("\n")

# Run DEG analysis for each marker-defined group
for (group_name in names(marker_groups)) {
  
  cell_ids <- marker_groups[[group_name]]
  
  # Skip if too few cells
  if (length(cell_ids) < 20) {  # Need at least 20 cells total (10 per region minimum)
    cat("\n\n+++ SKIPPING", group_name, "- insufficient cells (n =", 
        length(cell_ids), ") +++\n")
    next
  }
  
  cat("\n\n+++ Processing", group_name, "group (n =", 
      length(cell_ids), "cells) +++\n")
  
  # Subset to cells expressing this marker
  seurat_group <- subset(seurat_subset, cells = cell_ids)
  
  # Check regional distribution
  region_counts <- table(seurat_group@meta.data$region)
  cat("Regional distribution:\n")
  print(region_counts)
  
  # Run DEG analysis
  deg_group <- run_DEG_comparison(
    seurat_group,
    comparison_name = paste0(group_name, "_ACC_vs_LPFC"),
    logfc_threshold = 0.10,
    min_pct = 0.1,
    test_method = "wilcox",
    min_cells = 10
  )
  
  if (!is.null(deg_group)) {
    all_deg_results[[paste0("iii_", group_name, "_ACC_vs_LPFC")]] <- deg_group
  }
}

# ============================================
# Save results
# ============================================

cat("\n\n========================================\n")
cat("SAVING RESULTS\n")
cat("========================================\n\n")

# Save as RDS
saveRDS(all_deg_results, "DEG_InN_ACC_vs_LPFC_all_comparisons.rds")
cat("✓ Saved: DEG_InN_ACC_vs_LPFC_all_comparisons.rds\n")

# Save as Excel (one sheet per comparison)
wb <- createWorkbook()

for (comp_name in names(all_deg_results)) {
  addWorksheet(wb, sheetName = comp_name)
  writeData(wb, sheet = comp_name, x = all_deg_results[[comp_name]])
}

saveWorkbook(wb, "DEG_InN_ACC_vs_LPFC_all_comparisons.xlsx", overwrite = TRUE)
cat("✓ Saved: DEG_InN_ACC_vs_LPFC_all_comparisons.xlsx\n")

# ============================================
# Save each comparison as separate CSV files
# ============================================

dir.create("DEG_InN_CSV_files", showWarnings = FALSE)

for (comp_name in names(all_deg_results)) {
  filename <- paste0("DEG_InN_CSV_files/", comp_name, ".csv")
  write.csv(all_deg_results[[comp_name]], 
            file = filename, 
            row.names = FALSE)
}
cat("✓ Saved: CSV files in DEG_InN_CSV_files/ directory\n")

# ============================================
# Create summary table
# ============================================

summary_df <- data.frame()

for (comp_name in names(all_deg_results)) {
  deg_data <- all_deg_results[[comp_name]]
  
  sig_up <- sum(deg_data$p_val_adj < 0.05 & deg_data$avg_log2FC > 0, na.rm = TRUE)
  sig_down <- sum(deg_data$p_val_adj < 0.05 & deg_data$avg_log2FC < 0, na.rm = TRUE)
  
  summary_df <- rbind(summary_df, data.frame(
    Comparison = comp_name,
    ACC_cells = unique(deg_data$ACC_cells)[1],
    LPFC_cells = unique(deg_data$LPFC_cells)[1],
    Total_genes_tested = nrow(deg_data),
    Sig_upregulated_in_ACC = sig_up,
    Sig_downregulated_in_ACC = sig_down,
    Total_significant = sig_up + sig_down,
    Percent_significant = round((sig_up + sig_down) / nrow(deg_data) * 100, 2)
  ))
}

cat("\n========================================\n")
cat("SUMMARY OF ALL COMPARISONS\n")
cat("========================================\n\n")
print(summary_df)

write.csv(summary_df, "DEG_InN_summary_all_comparisons.csv", row.names = FALSE)
cat("\n✓ Saved: DEG_InN_summary_all_comparisons.csv\n")

# ============================================
# Save top 50 DEGs for each comparison
# ============================================

top_degs_list <- lapply(all_deg_results, function(deg_data) {
  deg_data %>%
    filter(p_val_adj < 0.05) %>%
    arrange(p_val_adj) %>%
    head(50)
})

wb_top <- createWorkbook()
for (comp_name in names(top_degs_list)) {
  if (nrow(top_degs_list[[comp_name]]) > 0) {
    addWorksheet(wb_top, sheetName = comp_name)
    writeData(wb_top, sheet = comp_name, x = top_degs_list[[comp_name]])
  }
}
saveWorkbook(wb_top, "Top50_DEGs_InN_all_comparisons.xlsx", overwrite = TRUE)
cat("✓ Saved: Top50_DEGs_InN_all_comparisons.xlsx\n")

# ============================================
# Create visualization of results
# ============================================

cat("\n========================================\n")
cat("CREATING SUMMARY VISUALIZATIONS\n")
cat("========================================\n\n")

# Plot: Number of DEGs per cluster
library(ggplot2)

plot_data <- summary_df %>%
  filter(grepl("Cluster_", Comparison)) %>%
  mutate(Cluster = gsub("ii_Cluster_|_ACC_vs_LPFC", "", Comparison),
         Cluster = factor(Cluster, levels = sort(as.numeric(unique(Cluster)))))

p1 <- ggplot(plot_data, aes(x = Cluster, y = Total_significant)) +
  geom_bar(stat = "identity", fill = "steelblue") +
  geom_text(aes(label = Total_significant), vjust = -0.5, size = 3) +
  labs(title = "Number of Significant DEGs per InN Cluster",
       subtitle = "ACC vs LPFC comparison (padj < 0.05)",
       x = "Interneuron Cluster",
       y = "Number of Significant DEGs") +
  theme_minimal() +
  theme(plot.title = element_text(face = "bold"))

ggsave("DEG_InN_per_cluster_barplot.pdf", p1, width = 10, height = 6)
cat("✓ Saved: DEG_InN_per_cluster_barplot.pdf\n")

# Plot: Up vs Down regulated genes per cluster
plot_data_long <- plot_data %>%
  select(Cluster, Sig_upregulated_in_ACC, Sig_downregulated_in_ACC) %>%
  pivot_longer(cols = c(Sig_upregulated_in_ACC, Sig_downregulated_in_ACC),
               names_to = "Direction",
               values_to = "Count") %>%
  mutate(Direction = ifelse(grepl("up", Direction), "Up in ACC", "Down in ACC"))

p2 <- ggplot(plot_data_long, aes(x = Cluster, y = Count, fill = Direction)) +
  geom_bar(stat = "identity", position = "dodge") +
  scale_fill_manual(values = c("Up in ACC" = "#E74C3C", "Down in ACC" = "#3498DB")) +
  labs(title = "Direction of DEGs per InN Cluster",
       subtitle = "ACC vs LPFC comparison",
       x = "Interneuron Cluster",
       y = "Number of DEGs",
       fill = "Direction") +
  theme_minimal() +
  theme(plot.title = element_text(face = "bold"))

ggsave("DEG_InN_direction_per_cluster.pdf", p2, width = 10, height = 6)
cat("✓ Saved: DEG_InN_direction_per_cluster.pdf\n")

# ============================================
# Analysis complete
# ============================================

cat("\n========================================\n")
cat("ANALYSIS COMPLETE!\n")
cat("========================================\n\n")
cat("Files saved:\n")
cat("  - DEG_InN_ACC_vs_LPFC_all_comparisons.rds\n")
cat("  - DEG_InN_ACC_vs_LPFC_all_comparisons.xlsx\n")
cat("  - DEG_InN_summary_all_comparisons.csv\n")
cat("  - Top50_DEGs_InN_all_comparisons.xlsx\n")
cat("  - DEG_InN_CSV_files/ (directory with individual CSVs)\n")
cat("  - DEG_InN_per_cluster_barplot.pdf\n")
cat("  - DEG_InN_direction_per_cluster.pdf\n\n")

cat("Number of comparisons performed:", length(all_deg_results), "\n")
cat("Total significant DEGs across all comparisons:", 
    sum(summary_df$Total_significant), "\n\n")
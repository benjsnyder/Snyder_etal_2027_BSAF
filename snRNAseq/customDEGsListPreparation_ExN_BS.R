# ---
# title: "BS_customDEGsList"
# output: html_document
# ---
#   
#   
# 4 subject: 2 young 2 old
# 3 regions
# total samples 12: 3 regions from each subject
# the ExN subset only after integration and removing batch effect
# here we will start the analysis for comparing different things


# Load package dependencies 
# ```{r}
library(Seurat)
library(tidyverse)
library(dittoSeq)
library(RColorBrewer)
library(singleCellTK)
library(cowplot)
library(patchwork)
library(harmony)

# ``````
# read rds file of all samples (ExN only after integration and annotating layers)
# ```{r}
seurat_main <- readRDS("ExN_cluster.rds")

# seurat_main <- subset(seurat_main, subset = age == "Old")

Idents(seurat_main) <- "Layer"

# Subset to only ACC and LPFC
seurat_subset <- subset(seurat_main, subset = region %in% c("ACC", "LPFC"))
cat("Total cells after filtering to ACC and LPFC:", ncol(seurat_subset), "\n")
cat("  - ACC:", sum(seurat_subset@meta.data$region == "ACC"), "\n")
cat("  - LPFC:", sum(seurat_subset@meta.data$region == "LPFC"), "\n\n")

seurat_subset_ACC <- subset(seurat_main, subset = region %in% c("ACC"))
seurat_subset_LPFC <- subset(seurat_main, subset = region %in% c("LPFC"))

umap_plot = DimPlot(seurat_subset, label = T)
# Save as PNG
ggsave("ExN_UMAP_LayerLabels.png", plot = umap_plot, width = 12, height = 8, units = "in", dpi = 300)

# Save as PDF
ggsave("ExN_UMAP_LayerLabels.pdf", plot = umap_plot, width = 12, height = 8, units = "in", dpi = 300)

# Save as EPS
ggsave("ExN_UMAP_LayerLabels.eps", plot = umap_plot, width = 12, height = 8, units = "in", dpi = 300)


# # Show UMAP with CALB1 (CB) expressing highlighted
# positive_cells <- WhichCells(object = seurat_subset, expression = CALB1 > 0)
# DimPlot(
#   object = seurat_subset,
#   cells.highlight = positive_cells,
#   cols.highlight = "red",
#   cols = "grey"
# )
# 
# # Show UMAP with expressing highlighted - ACC
# positive_cells <- WhichCells(object = seurat_subset_ACC, expression = CALB1 > 0)
# DimPlot(
#   object = seurat_subset_ACC,
#   cells.highlight = positive_cells,
#   cols.highlight = "red",
#   cols = "grey"
# )
# 
# # Show UMAP with expressing highlighted - ACC
# positive_cells <- WhichCells(object = seurat_subset_LPFC, expression = CALB1 > 0)
# DimPlot(
#   object = seurat_subset_LPFC,
#   cells.highlight = positive_cells,
#   cols.highlight = "red",
#   cols = "grey"
# )

# Assuming 'seurat_obj' is your Seurat object
# Replace 'layer' with the actual name of your metadata column

# Check the unique values in the 'layer' column
unique_layers <- unique(seurat_main@meta.data$Layer)

# Create a table to store the counts for each layer
layer_counts <- table(seurat_main@meta.data$Layer)

# Display the counts for each layer
print(layer_counts)

# pie(layer_counts, labels = sprintf("%s\n%d", unique_layers, layer_counts), main = "Cell Distribution Across Layers")


# ```

# ============================================
# Custom DEG Analysis: ACC vs LPFC 
# Multiple comparison strategies
# ============================================

# Subset to only ACC and LPFC
seurat_subset <- subset(seurat_main, subset = region %in% c("ACC", "LPFC"))

# Check what we have
table(seurat_subset@meta.data$Layer, seurat_subset@meta.data$region)

# ============================================
# Generic DEG function
# ============================================

run_DEG_comparison <- function(seurat_obj, 
                               comparison_name,
                               logfc_threshold = 0.10,
                               min_pct = 0.1,
                               test_method = "wilcox") {
  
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
      cell_counts["ACC"] >= 3 && cell_counts["LPFC"] >= 3) {
    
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
    
    # Reorder columns
    deg_results <- deg_results %>%
      select(gene, everything())
    
    # Print summary
    sig_genes <- sum(deg_results$p_val_adj < 0.05)
    sig_up_ACC <- sum(deg_results$p_val_adj < 0.05 & deg_results$avg_log2FC > 0)
    sig_down_ACC <- sum(deg_results$p_val_adj < 0.05 & deg_results$avg_log2FC < 0)
    
    cat("\nTotal DEGs tested:", nrow(deg_results), "\n")
    cat("Significant DEGs (padj < 0.05):", sig_genes, "\n")
    cat("  - Upregulated in ACC:", sig_up_ACC, "\n")
    cat("  - Downregulated in ACC (higher in LPFC):", sig_down_ACC, "\n")
    
    return(deg_results)
  } else {
    cat("ERROR: Insufficient cells for comparison\n")
    return(NULL)
  }
}

# ============================================
# (i) Overall ACC vs LPFC comparison
# ============================================

cat("\n\n*** RUNNING COMPARISON (i): Overall ACC vs LPFC ***\n")
deg_overall <- run_DEG_comparison(
  seurat_subset,
  comparison_name = "Overall_ACC_vs_LPFC",
  logfc_threshold = 0.10,
  min_pct = 0.1,
  test_method = "wilcox"
)

# ============================================
# (ii) Upper layer (2-3) ACC vs LPFC
# ============================================

cat("\n\n*** RUNNING COMPARISON (ii): Upper layer (2-3) ACC vs LPFC ***\n")

# Subset to Upper layer (2-3)
seurat_upper <- subset(seurat_subset, subset = Layer == "Upper layer (2-3)")
cat("Upper layer (2-3) cell counts by region:\n")
table(seurat_upper@meta.data$region)

deg_upper <- run_DEG_comparison(
  seurat_upper,
  comparison_name = "Upper_layer_2-3_ACC_vs_LPFC",
  logfc_threshold = 0.10,
  min_pct = 0.1,
  test_method = "wilcox"
)

# ============================================
# L3b ACC vs LPFC
# ============================================

cat("\n\n*** RUNNING COMPARISON: L3b ACC vs LPFC ***\n")

# Subset to Layer 3b
seurat_3b <- subset(seurat_subset, subset = Layer == "Layer 3b")
cat("Layer 3b cell counts by region:\n")
table(seurat_3b@meta.data$region)

deg_3b <- run_DEG_comparison(
  seurat_3b,
  comparison_name = "L3b_ACC_vs_LPFC",
  logfc_threshold = 0.10,
  min_pct = 0.1,
  test_method = "wilcox"
)
# ============================================
# (iii) Deep layer (5-6) ACC vs LPFC
# ============================================

cat("\n\n*** RUNNING COMPARISON (iii): Deep layer (5-6) ACC vs LPFC ***\n")

# Subset to Deep layer (5-6)
seurat_deep <- subset(seurat_subset, subset = Layer == "Deep layer (5-6)")
cat("Deep layer (5-6) cell counts by region:\n")
table(seurat_deep@meta.data$region)

deg_deep <- run_DEG_comparison(
  seurat_deep,
  comparison_name = "Deep_layer_5-6_ACC_vs_LPFC",
  logfc_threshold = 0.10,
  min_pct = 0.1,
  test_method = "wilcox"
)

# ============================================
# (iv) Pooled Upper layer (2-3) & Layer 3b
# ============================================

cat("\n\n*** RUNNING COMPARISON (iv): Pooled Upper layer (2-3) & Layer 3b ACC vs LPFC ***\n")

# Check if "Layer 3b" exists in the dataset
if ("Layer 3b" %in% unique(seurat_subset@meta.data$Layer)) {
  cat("Layer 3b found in dataset! Proceeding with pooled analysis.\n")
  
  # Subset to Upper layer (2-3) OR Layer 3b
  seurat_pooled_upper <- subset(seurat_subset, 
                                subset = Layer %in% c("Upper layer (2-3)", "Layer 3b"))
  
  cat("Pooled Upper layer + Layer 3b cell counts by region:\n")
  print(table(seurat_pooled_upper@meta.data$Layer, seurat_pooled_upper@meta.data$region))
  
  deg_pooled_upper <- run_DEG_comparison(
    seurat_pooled_upper,
    comparison_name = "Pooled_ULs_ACC_vs_LPFC",
    logfc_threshold = 0.10,
    min_pct = 0.1,
    test_method = "wilcox"
  )
  
} else {
  cat("WARNING: 'Layer 3b' not found in current dataset.\n")
  cat("Available layers:", paste(unique(seurat_subset@meta.data$Layer), collapse = ", "), "\n")
  cat("Setting deg_pooled_upper to NULL. Please run with updated RDS file that contains Layer 3b.\n")
  deg_pooled_upper <- NULL
}







# ============================================
# Compile all results
# ============================================

all_deg_results <- list(
  "i_Overall_ACC_vs_LPFC" = deg_overall,
  "ii_Upper_layer_ACC_vs_LPFC" = deg_upper,
  "L3b_ACC_vs_LPFC" = deg_3b,
  "iii_Deep_layer_ACC_vs_LPFC" = deg_deep,
  "iv_Pooled_ULs_ACC_vs_LPFC" = deg_pooled_upper
)

# Remove NULL entries
all_deg_results <- all_deg_results[!sapply(all_deg_results, is.null)]

# ============================================
# Save results
# ============================================

# Save as RDS
saveRDS(all_deg_results, "DEG_ACC_vs_LPFC_custom_comparisons.rds")

# Save as Excel (one sheet per comparison)
library(openxlsx)
wb <- createWorkbook()

for (comp_name in names(all_deg_results)) {
  addWorksheet(wb, sheetName = comp_name)
  writeData(wb, sheet = comp_name, x = all_deg_results[[comp_name]])
}

saveWorkbook(wb, "DEG_ACC_vs_LPFC_custom_comparisons.xlsx", overwrite = TRUE)

# ============================================
# Save each comparison as separate CSV files
# ============================================

# Create a directory for CSV files (optional but organized)
dir.create("DEG_CSV_files", showWarnings = FALSE)

for (comp_name in names(all_deg_results)) {
  filename <- paste0("DEG_CSV_files/", comp_name, ".csv")
  write.csv(all_deg_results[[comp_name]], 
            file = filename, 
            row.names = FALSE)
  cat("Saved:", filename, "\n")
}

cat("\nAll CSV files saved in DEG_CSV_files/ directory\n")

# ============================================
# Create summary table
# ============================================

summary_df <- data.frame()

for (comp_name in names(all_deg_results)) {
  deg_data <- all_deg_results[[comp_name]]
  
  sig_up <- sum(deg_data$p_val_adj < 0.05 & deg_data$avg_log2FC > 0)
  sig_down <- sum(deg_data$p_val_adj < 0.05 & deg_data$avg_log2FC < 0)
  
  summary_df <- rbind(summary_df, data.frame(
    Comparison = comp_name,
    Total_genes_tested = nrow(deg_data),
    Sig_upregulated_in_ACC = sig_up,
    Sig_downregulated_in_ACC = sig_down,
    Total_significant = sig_up + sig_down,
    Percent_significant = round((sig_up + sig_down) / nrow(deg_data) * 100, 2)
  ))
}

print("\n\n========================================")
print("SUMMARY OF ALL COMPARISONS")
print("========================================")
print(summary_df)

write.csv(summary_df, "DEG_summary_custom_comparisons.csv", row.names = FALSE)

# ============================================
# Save top 50 DEGs for each comparison
# ============================================

top_degs_list <- lapply(all_deg_results, function(deg_data) {
  deg_data %>%
    filter(p_val_adj < 0.05) %>%
    arrange(p_val_adj) %>%
    head(50)
})

# Save top DEGs
wb_top <- createWorkbook()
for (comp_name in names(top_degs_list)) {
  if (nrow(top_degs_list[[comp_name]]) > 0) {
    addWorksheet(wb_top, sheetName = comp_name)
    writeData(wb_top, sheet = comp_name, x = top_degs_list[[comp_name]])
  }
}
saveWorkbook(wb_top, "Top50_DEGs_custom_comparisons.xlsx", overwrite = TRUE)

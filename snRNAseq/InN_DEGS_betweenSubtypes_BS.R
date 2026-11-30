# ============================================
# Interneuron Subtype DEG Analysis
# Comparing InN subtypes to each other
# ============================================
# 
# This script compares different interneuron subtypes:
# (i)   CB+ (CALB1+ & SST+) vs PVALB+
# (ii)  CCK+ vs PVALB+
# (iii) SST+ vs PVALB+
#
# Goal: Identify cell adhesion molecule differences between
# InN subtypes that might explain differential connectivity
# with pyramidal neurons in ACC vs LPFC

library(Seurat)
library(tidyverse)
library(openxlsx)

# ============================================
# Load data
# ============================================

cat("========================================\n")
cat("INTERNEURON SUBTYPE COMPARISON ANALYSIS\n")
cat("========================================\n\n")

# Load interneuron data
seurat_inn <- readRDS("InN_cluster.rds")

# Optional: subset to only ACC and LPFC if needed
# Uncomment if you want to restrict to these regions:
seurat_inn <- subset(seurat_inn, subset = region %in% c("LPFC"))

cat("Total cells:", ncol(seurat_inn), "\n")
if ("region" %in% colnames(seurat_inn@meta.data)) {
  cat("Region distribution:\n")
  print(table(seurat_inn@meta.data$region))
}
cat("\n")

# ============================================
# Define interneuron subtype groups
# ============================================

cat("Defining interneuron subtype groups...\n\n")

# Define cell subsets based on marker gene expression
subtype_groups <- list(
  "PVALB_positive" = WhichCells(seurat_inn, expression = PVALB > 0),
  "CB_positive" = WhichCells(seurat_inn, expression = CALB1 > 0),  # CB = CALB1+ & SST+
  "CCK_positive" = WhichCells(seurat_inn, expression = CCK > 0)
  # "SST_positive" = WhichCells(seurat_inn, expression = SST > 0)
)

# Print cell counts per subtype
cat("Cell counts per subtype:\n")
for (subtype_name in names(subtype_groups)) {
  cat("  -", subtype_name, ":", length(subtype_groups[[subtype_name]]), "cells\n")
}
cat("\n")

# Optional: Visualize subtypes on UMAP
cat("Creating UMAP visualizations...\n")

# Show overall clusters
p_clusters <- DimPlot(seurat_inn, label = TRUE) + 
  ggtitle("Interneuron Clusters")
ggsave("InN_subtypes_UMAP_clusters.pdf", p_clusters, width = 8, height = 6)

# Highlight PVALB+ cells
p_pv <- DimPlot(
  object = seurat_inn,
  cells.highlight = subtype_groups[["PVALB_positive"]],
  cols.highlight = "red",
  cols = "grey",
  sizes.highlight = 0.5
) + ggtitle("PVALB+ Interneurons")
ggsave("InN_subtypes_UMAP_PVALB.pdf", p_pv, width = 8, height = 6)

# Highlight CB+ cells
p_cb <- DimPlot(
  object = seurat_inn,
  cells.highlight = subtype_groups[["CB_positive"]],
  cols.highlight = "blue",
  cols = "grey",
  sizes.highlight = 0.5
) + ggtitle("CB+ (CALB1+ & SST+) Interneurons")
ggsave("InN_subtypes_UMAP_CB.pdf", p_cb, width = 8, height = 6)

# Highlight CCK+ cells
p_cck <- DimPlot(
  object = seurat_inn,
  cells.highlight = subtype_groups[["CCK_positive"]],
  cols.highlight = "green",
  cols = "grey",
  sizes.highlight = 0.5
) + ggtitle("CCK+ Interneurons")
ggsave("InN_subtypes_UMAP_CCK.pdf", p_cck, width = 8, height = 6)

# Highlight SST+ cells
p_sst <- DimPlot(
  object = seurat_inn,
  cells.highlight = subtype_groups[["SST_positive"]],
  cols.highlight = "orange",
  cols = "grey",
  sizes.highlight = 0.5
) + ggtitle("SST+ Interneurons")
ggsave("InN_subtypes_UMAP_SST.pdf", p_sst, width = 8, height = 6)

cat("✓ UMAP visualizations saved\n\n")








# ============================================
# Combined visualization of all three subtypes
# ============================================

# Create a metadata column to label each cell by subtype
# Priority order: PVALB > CCK > CALB1 (cells can express multiple markers)
seurat_inn$subtype_marker <- "Other"

# Label cells (in order of priority - last one wins if cell expresses multiple)
seurat_inn$subtype_marker[subtype_groups[["CB_positive"]]] <- "CALB1+"
seurat_inn$subtype_marker[subtype_groups[["CCK_positive"]]] <- "CCK+"
seurat_inn$subtype_marker[subtype_groups[["PVALB_positive"]]] <- "PVALB+"

# Check the distribution
cat("\nCombined subtype distribution:\n")
print(table(seurat_inn$subtype_marker))
cat("\n")

# Create combined UMAP with all three subtypes highlighted (LARGER POINTS)
p_combined <- DimPlot(
  object = seurat_inn,
  group.by = "subtype_marker",
  cols = c("PVALB+" = "red", 
           "CALB1+" = "blue", 
           "CCK+" = "green", 
           "Other" = "grey90"),
  pt.size = 3,  # Increased from 0.5 to 1.5
  order = c("PVALB+", "CCK+", "CALB1+")  # Plot positive cells on top
) + 
  ggtitle("Interneuron Subtypes") +
  theme(legend.position = "right")
p_combined

ggsave("InN_subtypes_UMAP_combined.pdf", p_combined, width = 9, height = 6)
ggsave("InN_subtypes_UMAP_combined.png", p_combined, width = 9, height = 6, dpi = 300)

cat("Combined UMAP saved!\n\n")





# ============================================================================















# ============================================
# Generic DEG function for subtype comparisons
# ============================================

run_subtype_comparison <- function(seurat_obj,
                                   cells_group1,
                                   cells_group2,
                                   group1_name,
                                   group2_name,
                                   logfc_threshold = 0.10,
                                   min_pct = 0.1,
                                   test_method = "wilcox",
                                   min_cells = 10) {
  
  cat("\n========================================\n")
  cat("Comparison:", group1_name, "vs", group2_name, "\n")
  cat("========================================\n")
  
  # Check cell counts
  n_group1 <- length(cells_group1)
  n_group2 <- length(cells_group2)
  
  cat("Cell counts:\n")
  cat("  -", group1_name, ":", n_group1, "cells\n")
  cat("  -", group2_name, ":", n_group2, "cells\n")
  
  # Check if sufficient cells
  if (n_group1 < min_cells || n_group2 < min_cells) {
    cat("ERROR: Insufficient cells for comparison\n")
    cat("Minimum required:", min_cells, "cells per group\n")
    return(NULL)
  }
  
  # Create temporary identity based on group membership
  cell_idents <- rep("other", ncol(seurat_obj))
  names(cell_idents) <- colnames(seurat_obj)
  cell_idents[cells_group1] <- group1_name
  cell_idents[cells_group2] <- group2_name
  
  # Subset to only cells in the two groups
  cells_to_keep <- c(cells_group1, cells_group2)
  seurat_subset <- subset(seurat_obj, cells = cells_to_keep)
  
  # Set identities
  seurat_subset$comparison_group <- cell_idents[colnames(seurat_subset)]
  Idents(seurat_subset) <- "comparison_group"
  
  # Verify identities
  cat("\nVerifying cell identities:\n")
  print(table(Idents(seurat_subset)))
  
  # Perform DEG analysis
  cat("\nRunning FindMarkers...\n")
  deg_results <- FindMarkers(
    seurat_subset,
    ident.1 = group1_name,
    ident.2 = group2_name,
    logfc.threshold = logfc_threshold,
    min.pct = min_pct,
    test.use = test_method,
    verbose = TRUE
  )
  
  # Add gene names and metadata
  deg_results$gene <- rownames(deg_results)
  deg_results$comparison <- paste0(group1_name, "_vs_", group2_name)
  deg_results$group1_name <- group1_name
  deg_results$group2_name <- group2_name
  deg_results$group1_cells <- n_group1
  deg_results$group2_cells <- n_group2
  
  # Reorder columns
  deg_results <- deg_results %>%
    select(gene, comparison, group1_name, group2_name, 
           group1_cells, group2_cells, everything())
  
  # Print summary
  sig_genes <- sum(deg_results$p_val_adj < 0.05)
  sig_up_group1 <- sum(deg_results$p_val_adj < 0.05 & deg_results$avg_log2FC > 0)
  sig_down_group1 <- sum(deg_results$p_val_adj < 0.05 & deg_results$avg_log2FC < 0)
  
  cat("\nResults Summary:\n")
  cat("Total genes tested:", nrow(deg_results), "\n")
  cat("Significant DEGs (padj < 0.05):", sig_genes, "\n")
  cat("  - Upregulated in", group1_name, ":", sig_up_group1, "\n")
  cat("  - Downregulated in", group1_name, "(higher in", group2_name, "):", sig_down_group1, "\n")
  
  return(deg_results)
}

# ============================================
# Run subtype comparisons
# ============================================

all_deg_results <- list()

# --------------------------------------------
# (i) CB+ vs PVALB+
# --------------------------------------------

cat("\n\n*** RUNNING COMPARISON (i): CB+ vs PVALB+ ***\n")

deg_cb_vs_pv <- run_subtype_comparison(
  seurat_obj = seurat_inn,
  cells_group1 = subtype_groups[["CB_positive"]],
  cells_group2 = subtype_groups[["PVALB_positive"]],
  group1_name = "CB_positive",
  group2_name = "PVALB_positive",
  logfc_threshold = 0.10,
  min_pct = 0.1,
  test_method = "wilcox",
  min_cells = 10
)

if (!is.null(deg_cb_vs_pv)) {
  all_deg_results[["i_CB_vs_PVALB"]] <- deg_cb_vs_pv
}

# --------------------------------------------
# (ii) CCK+ vs PVALB+
# --------------------------------------------

cat("\n\n*** RUNNING COMPARISON (ii): CCK+ vs PVALB+ ***\n")

deg_cck_vs_pv <- run_subtype_comparison(
  seurat_obj = seurat_inn,
  cells_group1 = subtype_groups[["CCK_positive"]],
  cells_group2 = subtype_groups[["PVALB_positive"]],
  group1_name = "CCK_positive",
  group2_name = "PVALB_positive",
  logfc_threshold = 0.10,
  min_pct = 0.1,
  test_method = "wilcox",
  min_cells = 10
)

if (!is.null(deg_cck_vs_pv)) {
  all_deg_results[["ii_CCK_vs_PVALB"]] <- deg_cck_vs_pv
}

# --------------------------------------------
# (iii) SST+ vs PVALB+
# --------------------------------------------

cat("\n\n*** RUNNING COMPARISON (iii): SST+ vs PVALB+ ***\n")

deg_sst_vs_pv <- run_subtype_comparison(
  seurat_obj = seurat_inn,
  cells_group1 = subtype_groups[["SST_positive"]],
  cells_group2 = subtype_groups[["PVALB_positive"]],
  group1_name = "SST_positive",
  group2_name = "PVALB_positive",
  logfc_threshold = 0.10,
  min_pct = 0.1,
  test_method = "wilcox",
  min_cells = 10
)

if (!is.null(deg_sst_vs_pv)) {
  all_deg_results[["iii_SST_vs_PVALB"]] <- deg_sst_vs_pv
}

# ============================================
# Optional: Additional comparisons
# ============================================
# Uncomment if you want to compare other subtype pairs:

# CB+ vs CCK+
deg_cb_vs_cck <- run_subtype_comparison(
  seurat_obj = seurat_inn,
  cells_group1 = subtype_groups[["CB_positive"]],
  cells_group2 = subtype_groups[["CCK_positive"]],
  group1_name = "CB_positive",
  group2_name = "CCK_positive",
  logfc_threshold = 0.10,
  min_pct = 0.1,
  test_method = "wilcox",
  min_cells = 10
)

if (!is.null(deg_cb_vs_cck)) {
  all_deg_results[["iv_CB_vs_CCK"]] <- deg_cb_vs_cck
}

# # CB+ vs SST+
# deg_cb_vs_sst <- run_subtype_comparison(
#   seurat_obj = seurat_inn,
#   cells_group1 = subtype_groups[["CB_positive"]],
#   cells_group2 = subtype_groups[["SST_positive"]],
#   group1_name = "CB_positive",
#   group2_name = "SST_positive",
#   logfc_threshold = 0.10,
#   min_pct = 0.1,
#   test_method = "wilcox",
#   min_cells = 10
# )
# 
# if (!is.null(deg_cb_vs_sst)) {
#   all_deg_results[["v_CB_vs_SST"]] <- deg_cb_vs_sst
# }

# # CCK+ vs SST+
# deg_cck_vs_sst <- run_subtype_comparison(
#   seurat_obj = seurat_inn,
#   cells_group1 = subtype_groups[["CCK_positive"]],
#   cells_group2 = subtype_groups[["SST_positive"]],
#   group1_name = "CCK_positive",
#   group2_name = "SST_positive",
#   logfc_threshold = 0.10,
#   min_pct = 0.1,
#   test_method = "wilcox",
#   min_cells = 10
# )
# 
# if (!is.null(deg_cck_vs_sst)) {
#   all_deg_results[["vi_CCK_vs_SST"]] <- deg_cck_vs_sst
# }

# ============================================
# Save results
# ============================================

cat("\n\n========================================\n")
cat("SAVING RESULTS\n")
cat("========================================\n\n")

# Save as RDS
saveRDS(all_deg_results, "DEG_InN_subtype_comparisons.rds")
cat("✓ Saved: DEG_InN_subtype_comparisons.rds\n")

# Save as Excel (one sheet per comparison)
wb <- createWorkbook()

for (comp_name in names(all_deg_results)) {
  addWorksheet(wb, sheetName = comp_name)
  writeData(wb, sheet = comp_name, x = all_deg_results[[comp_name]])
}

saveWorkbook(wb, "DEG_InN_subtype_comparisons.xlsx", overwrite = TRUE)
cat("✓ Saved: DEG_InN_subtype_comparisons.xlsx\n")

# ============================================
# Save each comparison as separate CSV files
# ============================================

dir.create("DEG_InN_subtype_CSV_files", showWarnings = FALSE)

for (comp_name in names(all_deg_results)) {
  filename <- paste0("DEG_InN_subtype_CSV_files/", comp_name, ".csv")
  write.csv(all_deg_results[[comp_name]], 
            file = filename, 
            row.names = FALSE)
}
cat("✓ Saved: CSV files in DEG_InN_subtype_CSV_files/ directory\n")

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
    Group1 = unique(deg_data$group1_name)[1],
    Group2 = unique(deg_data$group2_name)[1],
    Group1_cells = unique(deg_data$group1_cells)[1],
    Group2_cells = unique(deg_data$group2_cells)[1],
    Total_genes_tested = nrow(deg_data),
    Sig_upregulated_in_Group1 = sig_up,
    Sig_downregulated_in_Group1 = sig_down,
    Total_significant = sig_up + sig_down,
    Percent_significant = round((sig_up + sig_down) / nrow(deg_data) * 100, 2)
  ))
}

cat("\n========================================\n")
cat("SUMMARY OF ALL COMPARISONS\n")
cat("========================================\n\n")
print(summary_df)

write.csv(summary_df, "DEG_InN_subtype_summary.csv", row.names = FALSE)
cat("\n✓ Saved: DEG_InN_subtype_summary.csv\n")

# ============================================
# Extract cell adhesion genes of interest
# ============================================

cat("\n========================================\n")
cat("EXTRACTING CELL ADHESION GENES\n")
cat("========================================\n\n")

# Define cell adhesion gene lists
adhesion_genes <- c(
  # Teneurins
  "TENM1", "TENM2", "TENM3", "TENM4",
  # Cadherins
  "CDH1", "CDH2", "CDH4", "CDH6", "CDH8", "CDH9", "CDH10", "CDH11", "CDH13",
  # Protocadherins
  "PCDH9", "PCDH15", "PCDH17", "PCDH19",
  # Neuroligins/Neurexins
  "NLGN1", "NLGN2", "NLGN3", "NLGN4X", "NLGN4Y",
  "NRXN1", "NRXN2", "NRXN3",
  # Cell adhesion molecules
  "CADM1", "CADM2", "NCAM1", "NCAM2",
  # Contactins
  "CNTN1", "CNTN2", "CNTN3", "CNTN4", "CNTN5", "CNTN6",
  "CNTNAP2", "CNTNAP5",
  # IgLON family
  "LSAMP", "NTM", "OPCML",
  # Others
  "LRRTM3", "SDK2", "CHL1", "ROBO1", "ROBO2", "SLIT2", "SLIT3",
  "ALCAM", "IGSF21", "GPHN", "DLG2", "DSCAML1", "MDGA1"
)

# Extract adhesion genes from each comparison
adhesion_results <- list()

for (comp_name in names(all_deg_results)) {
  deg_data <- all_deg_results[[comp_name]]
  
  # Filter to adhesion genes
  adhesion_degs <- deg_data %>%
    filter(gene %in% adhesion_genes) %>%
    arrange(p_val_adj)
  
  if (nrow(adhesion_degs) > 0) {
    adhesion_results[[comp_name]] <- adhesion_degs
    
    cat("\n", comp_name, "\n")
    cat("Found", nrow(adhesion_degs), "cell adhesion genes\n")
    
    # Show significant ones
    sig_adhesion <- adhesion_degs %>% filter(p_val_adj < 0.05)
    if (nrow(sig_adhesion) > 0) {
      cat("Significant (padj < 0.05):", nrow(sig_adhesion), "\n")
      cat("Top genes:\n")
      print(sig_adhesion %>% select(gene, avg_log2FC, p_val_adj) %>% head(10))
    }
  }
}

# Save adhesion gene results
wb_adhesion <- createWorkbook()

for (comp_name in names(adhesion_results)) {
  addWorksheet(wb_adhesion, sheetName = comp_name)
  writeData(wb_adhesion, sheet = comp_name, x = adhesion_results[[comp_name]])
}

saveWorkbook(wb_adhesion, "DEG_InN_subtype_ADHESION_GENES.xlsx", overwrite = TRUE)
cat("\n✓ Saved: DEG_InN_subtype_ADHESION_GENES.xlsx\n")

# ============================================
# Create visualization of adhesion genes
# ============================================

cat("\n========================================\n")
cat("CREATING VISUALIZATIONS\n")
cat("========================================\n\n")

library(ggplot2)

# Heatmap of teneurin expression across subtypes
if (length(adhesion_results) > 0) {
  
  teneurin_genes <- c("TENM1", "TENM2", "TENM3", "TENM4")
  
  # Combine all comparisons
  all_adhesion <- bind_rows(adhesion_results, .id = "Comparison")
  
  # Filter to teneurins
  teneurin_data <- all_adhesion %>%
    filter(gene %in% teneurin_genes) %>%
    mutate(Comparison = gsub("i_|ii_|iii_", "", Comparison))
  
  if (nrow(teneurin_data) > 0) {
    p_teneurin <- ggplot(teneurin_data, 
                         aes(x = Comparison, y = gene, fill = avg_log2FC)) +
      geom_tile(color = "white") +
      scale_fill_gradient2(low = "blue", mid = "white", high = "red", 
                           midpoint = 0, name = "log2FC") +
      geom_text(aes(label = ifelse(p_val_adj < 0.05, "*", "")), 
                size = 6, color = "black") +
      labs(title = "Teneurin Expression Across InN Subtypes",
           subtitle = "* = padj < 0.05",
           x = "Comparison",
           y = "Gene") +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1),
            plot.title = element_text(face = "bold"))
    
    ggsave("InN_subtype_teneurin_heatmap.pdf", p_teneurin, width = 8, height = 5)
    cat("✓ Saved: InN_subtype_teneurin_heatmap.pdf\n")
  }
  
  # Bar plot of number of significant adhesion genes per comparison
  adhesion_summary <- data.frame()
  for (comp_name in names(adhesion_results)) {
    n_sig <- sum(adhesion_results[[comp_name]]$p_val_adj < 0.05)
    adhesion_summary <- rbind(adhesion_summary, data.frame(
      Comparison = gsub("i_|ii_|iii_", "", comp_name),
      Significant_adhesion_genes = n_sig
    ))
  }
  
  p_adhesion_bar <- ggplot(adhesion_summary, 
                           aes(x = Comparison, y = Significant_adhesion_genes)) +
    geom_bar(stat = "identity", fill = "steelblue") +
    geom_text(aes(label = Significant_adhesion_genes), vjust = -0.5) +
    labs(title = "Significant Cell Adhesion DEGs Between InN Subtypes",
         subtitle = "padj < 0.05",
         x = "Comparison",
         y = "Number of Significant Adhesion Genes") +
    theme_minimal() +
    theme(plot.title = element_text(face = "bold"))
  
  ggsave("InN_subtype_adhesion_barplot.pdf", p_adhesion_bar, width = 8, height = 6)
  cat("✓ Saved: InN_subtype_adhesion_barplot.pdf\n")
}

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
saveWorkbook(wb_top, "Top50_DEGs_InN_subtype_comparisons.xlsx", overwrite = TRUE)
cat("✓ Saved: Top50_DEGs_InN_subtype_comparisons.xlsx\n")

# ============================================
# Analysis complete
# ============================================

cat("\n========================================\n")
cat("ANALYSIS COMPLETE!\n")
cat("========================================\n\n")

cat("Files saved:\n")
cat("  - DEG_InN_subtype_comparisons.rds\n")
cat("  - DEG_InN_subtype_comparisons.xlsx\n")
cat("  - DEG_InN_subtype_summary.csv\n")
cat("  - DEG_InN_subtype_ADHESION_GENES.xlsx (KEY FILE!)\n")
cat("  - Top50_DEGs_InN_subtype_comparisons.xlsx\n")
cat("  - DEG_InN_subtype_CSV_files/ (directory)\n")
cat("  - InN_subtypes_UMAP_*.pdf (visualizations)\n")
cat("  - InN_subtype_teneurin_heatmap.pdf\n")
cat("  - InN_subtype_adhesion_barplot.pdf\n\n")

cat("Number of comparisons performed:", length(all_deg_results), "\n")
if (nrow(summary_df) > 0) {
  cat("Total significant DEGs across all comparisons:", 
      sum(summary_df$Total_significant), "\n")
}

cat("\n========================================\n")
cat("NEXT STEPS:\n")
cat("========================================\n")
cat("1. Review DEG_InN_subtype_ADHESION_GENES.xlsx for teneurins and other adhesion molecules\n")
cat("2. Look for patterns in TENM1/2/3 expression across subtypes\n")
cat("3. Check if CB+, CCK+, or SST+ show distinct adhesion profiles vs PVALB+\n")
cat("4. Consider running region-specific analyses (ACC vs LPFC within each subtype)\n\n")
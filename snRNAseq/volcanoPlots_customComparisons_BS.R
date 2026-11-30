# ============================================
# Volcano Plots for DEG Analysis
# Multiple ExN populations: ACC vs LPFC
# ============================================

# Load required packages
library(Seurat)
library(tidyverse)
library(ggplot2)
library(ggrepel)
library(patchwork)

# Read the main Seurat object
seurat_main <- readRDS("ExN_cluster.rds")
Idents(seurat_main) <- "Layer"

# Subset to only ACC and LPFC
seurat_subset <- subset(seurat_main, subset = region %in% c("ACC", "LPFC"))

# ============================================
# Function to run DEG analysis
# ============================================

run_DEG_comparison <- function(seurat_obj, 
                               comparison_name,
                               logfc_threshold = 0.10,
                               min_pct = 0.1,
                               test_method = "wilcox") {
  
  Idents(seurat_obj) <- "region"
  
  cell_counts <- table(Idents(seurat_obj))
  cat("\n========================================\n")
  cat("Comparison:", comparison_name, "\n")
  cat("Cell counts:", paste(names(cell_counts), "=", cell_counts, collapse = ", "), "\n")
  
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
    
    deg_results$gene <- rownames(deg_results)
    deg_results$comparison <- comparison_name
    deg_results <- deg_results %>% select(gene, everything())
    
    return(deg_results)
  } else {
    cat("ERROR: Insufficient cells for comparison\n")
    return(NULL)
  }
}

# ============================================
# Run DEG analyses for all populations
# ============================================

cat("\n\n*** Running DEG analyses for all populations ***\n")

# (i) Total ExNs
deg_total <- run_DEG_comparison(
  seurat_subset,
  comparison_name = "Total_ExNs_ACC_vs_LPFC"
)

# (ii) Upper Layer (2-3) ExNs
seurat_UL <- subset(seurat_subset, subset = Layer %in% c("Upper layer (2-3)"))
deg_UL <- run_DEG_comparison(
  seurat_UL,
  comparison_name = "Upper_Layer_ExNs_ACC_vs_LPFC"
)

# (iii) Deep Layer (5-6) ExNs
seurat_DL <- subset(seurat_subset, subset = Layer %in% c("Deep layer (5-6)"))
deg_DL <- run_DEG_comparison(
  seurat_DL,
  comparison_name = "Deep_Layer_ExNs_ACC_vs_LPFC"
)

# (iv) GABRA1-expressing UL23 ExNs
seurat_UL_GABRA1 <- subset(seurat_subset, 
                           subset = Layer %in% c("Upper layer (2-3)") & GABRA1 > 0)
deg_UL_GABRA1 <- run_DEG_comparison(
  seurat_UL_GABRA1,
  comparison_name = "GABRA1_UL23_ACC_vs_LPFC"
)

# (v) GABRA5-expressing UL23 ExNs
seurat_UL_GABRA5 <- subset(seurat_subset, 
                           subset = Layer %in% c("Upper layer (2-3)") & GABRA5 > 0)
deg_UL_GABRA5 <- run_DEG_comparison(
  seurat_UL_GABRA5,
  comparison_name = "GABRA5_UL23_ACC_vs_LPFC"
)

# (vi) GABRA1- and GABRA5-expressing UL23 ExNs
seurat_UL_GABRA1_5 <- subset(seurat_subset, 
                             subset = Layer %in% c("Upper layer (2-3)") & GABRA1 > 0 & GABRA5 > 0)
deg_UL_GABRA1_5 <- run_DEG_comparison(
  seurat_UL_GABRA1_5,
  comparison_name = "GABRA1_GABRA5_UL23_ACC_vs_LPFC"
)

# ============================================
# Function to create enhanced volcano plot
# ============================================

create_volcano_plot <- function(deg_data, 
                                title,
                                padj_threshold = 0.05,
                                fc_threshold = 0.1,
                                top_n_label = 15,
                                label_size = 3) {
  
  if (is.null(deg_data) || nrow(deg_data) == 0) {
    cat("No data available for:", title, "\n")
    return(NULL)
  }
  
  # Add significance category
  deg_data <- deg_data %>%
    mutate(
      neg_log10_padj = -log10(p_val_adj),
      sig_category = case_when(
        p_val_adj >= padj_threshold ~ "Not Sig",
        p_val_adj < padj_threshold & avg_log2FC > fc_threshold ~ "Up in ACC",
        p_val_adj < padj_threshold & avg_log2FC < -fc_threshold ~ "Up in LPFC",
        TRUE ~ "Sig but small FC"
      )
    )
  
  # Select top genes to label (by p-value)
  top_genes <- deg_data %>%
    filter(p_val_adj < padj_threshold) %>%
    arrange(p_val_adj) %>%
    head(top_n_label) %>%
    pull(gene)
  
  deg_data <- deg_data %>%
    mutate(label = ifelse(gene %in% top_genes, gene, ""))
  
  # Count significant genes
  n_up_ACC <- sum(deg_data$sig_category == "Up in ACC")
  n_up_LPFC <- sum(deg_data$sig_category == "Up in LPFC")
  
  # Color palette
  colors <- c("Up in ACC" = "#E41A1C", 
              "Up in LPFC" = "#377EB8", 
              "Sig but small FC" = "#984EA3",
              "Not Sig" = "grey70")
  
  # Create plot
  p <- ggplot(deg_data, aes(x = avg_log2FC, y = neg_log10_padj)) +
    geom_point(aes(color = sig_category), alpha = 0.6, size = 1.5) +
    scale_color_manual(values = colors) +
    geom_vline(xintercept = c(-fc_threshold, fc_threshold), 
               linetype = "dashed", color = "black", alpha = 0.5) +
    geom_hline(yintercept = -log10(padj_threshold), 
               linetype = "dashed", color = "black", alpha = 0.5) +
    geom_text_repel(aes(label = label), 
                    size = label_size,
                    max.overlaps = 20,
                    box.padding = 0.5,
                    point.padding = 0.3,
                    segment.color = "grey50",
                    segment.size = 0.3,
                    min.segment.length = 0) +
    labs(
      title = title,
      subtitle = sprintf("Up in ACC: %d | Up in LPFC: %d", n_up_ACC, n_up_LPFC),
      x = "Log2 Fold Change (ACC vs LPFC)",
      y = "-Log10(Adjusted P-value)",
      color = "Significance"
    ) +
    theme_bw() +
    theme(
      plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
      plot.subtitle = element_text(size = 10, hjust = 0.5),
      axis.title = element_text(size = 11),
      legend.position = "right",
      legend.title = element_text(face = "bold"),
      panel.grid.minor = element_blank()
    )
  
  return(p)
}

# ============================================
# Generate all volcano plots
# ============================================

cat("\n\n*** Generating volcano plots ***\n")

# Create plots
p1 <- create_volcano_plot(deg_total, "Total ExNs: ACC vs LPFC")
p2 <- create_volcano_plot(deg_UL, "Upper Layer (L2/3) ExNs: ACC vs LPFC")
p3 <- create_volcano_plot(deg_DL, "Deep Layer (L5/6) ExNs: ACC vs LPFC")
p4 <- create_volcano_plot(deg_UL_GABRA1, "GABRA1+ UL2/3 ExNs: ACC vs LPFC")
p5 <- create_volcano_plot(deg_UL_GABRA5, "GABRA5+ UL2/3 ExNs: ACC vs LPFC")
p6 <- create_volcano_plot(deg_UL_GABRA1_5, "GABRA1+/GABRA5+ UL2/3 ExNs: ACC vs LPFC")

# ============================================
# Save individual plots
# ============================================

dir.create("volcano_plots", showWarnings = FALSE)

ggsave("volcano_plots/01_Total_ExNs.pdf", p1, width = 10, height = 8)
ggsave("volcano_plots/02_Upper_Layer_ExNs.pdf", p2, width = 10, height = 8)
ggsave("volcano_plots/03_Deep_Layer_ExNs.pdf", p3, width = 10, height = 8)
ggsave("volcano_plots/04_GABRA1_UL23_ExNs.pdf", p4, width = 10, height = 8)
ggsave("volcano_plots/05_GABRA5_UL23_ExNs.pdf", p5, width = 10, height = 8)
ggsave("volcano_plots/06_GABRA1_GABRA5_UL23_ExNs.pdf", p6, width = 10, height = 8)

# Also save as PNG
ggsave("volcano_plots/01_Total_ExNs.png", p1, width = 10, height = 8, dpi = 300)
ggsave("volcano_plots/02_Upper_Layer_ExNs.png", p2, width = 10, height = 8, dpi = 300)
ggsave("volcano_plots/03_Deep_Layer_ExNs.png", p3, width = 10, height = 8, dpi = 300)
ggsave("volcano_plots/04_GABRA1_UL23_ExNs.png", p4, width = 10, height = 8, dpi = 300)
ggsave("volcano_plots/05_GABRA5_UL23_ExNs.png", p5, width = 10, height = 8, dpi = 300)
ggsave("volcano_plots/06_GABRA1_GABRA5_UL23_ExNs.png", p6, width = 10, height = 8, dpi = 300)

# ============================================
# Create combined multi-panel figure
# ============================================

combined_plot <- (p1 | p2 | p3) / (p4 | p5 | p6) +
  plot_annotation(
    title = "Differential Gene Expression: ACC vs LPFC Across ExN Populations",
    theme = theme(plot.title = element_text(size = 16, face = "bold", hjust = 0.5))
  )

ggsave("volcano_plots/00_Combined_All_Populations.pdf", 
       combined_plot, width = 20, height = 12)
ggsave("volcano_plots/00_Combined_All_Populations.png", 
       combined_plot, width = 20, height = 12, dpi = 300)

# ============================================
# Save DEG results
# ============================================

all_deg_results <- list(
  "Total_ExNs" = deg_total,
  "Upper_Layer_L23" = deg_UL,
  "Deep_Layer_L56" = deg_DL,
  "GABRA1_UL23" = deg_UL_GABRA1,
  "GABRA5_UL23" = deg_UL_GABRA5,
  "GABRA1_GABRA5_UL23" = deg_UL_GABRA1_5
)

# Remove NULL entries
all_deg_results <- all_deg_results[!sapply(all_deg_results, is.null)]

# Save as RDS
saveRDS(all_deg_results, "DEG_results_volcano_plots.rds")

# Save as Excel
library(openxlsx)
wb <- createWorkbook()
for (comp_name in names(all_deg_results)) {
  addWorksheet(wb, sheetName = comp_name)
  writeData(wb, sheet = comp_name, x = all_deg_results[[comp_name]])
}
saveWorkbook(wb, "DEG_results_volcano_plots.xlsx", overwrite = TRUE)

# ============================================
# Create summary statistics
# ============================================

summary_df <- data.frame()

for (comp_name in names(all_deg_results)) {
  deg_data <- all_deg_results[[comp_name]]
  
  sig_up_ACC <- sum(deg_data$p_val_adj < 0.05 & deg_data$avg_log2FC > 0.5)
  sig_down_ACC <- sum(deg_data$p_val_adj < 0.05 & deg_data$avg_log2FC < -0.5)
  
  summary_df <- rbind(summary_df, data.frame(
    Population = comp_name,
    Total_genes_tested = nrow(deg_data),
    Sig_up_in_ACC = sig_up_ACC,
    Sig_up_in_LPFC = sig_down_ACC,
    Total_significant = sig_up_ACC + sig_down_ACC
  ))
}

print("\n========================================")
print("SUMMARY OF DEG ANALYSES")
print("========================================")
print(summary_df)

write.csv(summary_df, "volcano_plots/DEG_summary_statistics.csv", row.names = FALSE)

cat("\n\n========================================\n")
cat("Volcano plot analysis complete!\n")
cat("========================================\n")
cat("All plots saved in 'volcano_plots/' directory\n")
cat("  - Individual PDFs and PNGs for each population\n")
cat("  - Combined multi-panel figure\n")
cat("  - DEG results Excel file\n")
cat("  - Summary statistics CSV\n")
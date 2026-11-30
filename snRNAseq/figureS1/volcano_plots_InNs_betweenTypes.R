# ============================================
# Volcano Plot Generation for InN Subtype Comparisons
# ============================================
# 
# This script creates volcano plots for:
# (i)   CB+ (CALB1+ & SST+) vs PVALB+
# (ii)  CCK+ vs PVALB+
# (iii) SST+ vs PVALB+
#
# Requires: DEG results from the InN subtype comparison analysis

library(Seurat)
library(tidyverse)
library(ggplot2)
library(ggrepel)

# ============================================
# Load DEG results
# ============================================

cat("========================================\n")
cat("GENERATING VOLCANO PLOTS\n")
cat("========================================\n\n")

# Load interneuron data
seurat_inn <- readRDS("InN_cluster.rds")

# Optional: subset to only ACC and LPFC if needed
# Uncomment if you want to restrict to these regions:
# seurat_inn <- subset(seurat_inn, subset = region %in% c("ACC", "LPFC"))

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
  )

# Print cell counts per subtype
cat("Cell counts per subtype:\n")
for (subtype_name in names(subtype_groups)) {
  cat("  -", subtype_name, ":", length(subtype_groups[[subtype_name]]), "cells\n")
}
cat("\n")

# Load the DEG results
cat("Loading DEG results...\n")
all_deg_results <- readRDS("DEG_InN_subtype_comparisons.rds")

cat("Loaded", length(all_deg_results), "comparisons\n")
cat("Comparisons available:\n")
for (name in names(all_deg_results)) {
  cat("  -", name, "\n")
}
cat("\n")

# ============================================
# Volcano plot function
# ============================================

create_volcano_plot <- function(deg_data, 
                                comparison_name,
                                padj_threshold = 0.05,
                                log2fc_threshold = 0.1,
                                top_n_genes = 15) {
  
  cat("Creating volcano plot for:", comparison_name, "\n")
  
  # Prepare data
  plot_data <- deg_data %>%
    mutate(
      neg_log10_padj = -log10(p_val_adj),
      sig_status = case_when(
        p_val_adj < padj_threshold & avg_log2FC > log2fc_threshold ~ "Upregulated",
        p_val_adj < padj_threshold & avg_log2FC < -log2fc_threshold ~ "Downregulated",
        TRUE ~ "Not significant"
      )
    )
  
  # Identify top genes to label
  top_genes_up <- plot_data %>%
    filter(sig_status == "Upregulated") %>%
    arrange(p_val_adj) %>%
    head(top_n_genes)
  
  top_genes_down <- plot_data %>%
    filter(sig_status == "Downregulated") %>%
    arrange(p_val_adj) %>%
    head(top_n_genes)
  
  genes_to_label <- bind_rows(top_genes_up, top_genes_down)
  
  # Count significant genes
  n_up <- sum(plot_data$sig_status == "Upregulated")
  n_down <- sum(plot_data$sig_status == "Downregulated")
  
  cat("  - Upregulated:", n_up, "\n")
  cat("  - Downregulated:", n_down, "\n")
  
  # Extract group names for labels
  group1 <- unique(deg_data$group1_name)[1]
  group2 <- unique(deg_data$group2_name)[1]
  
  # Create clean comparison label
  comparison_label <- gsub("_", " ", comparison_name)
  comparison_label <- gsub("i |ii |iii ", "", comparison_label)
  comparison_label <- paste0(group1, " vs ", group2)
  
  # Create the volcano plot
  p <- ggplot(plot_data, aes(x = avg_log2FC, y = neg_log10_padj)) +
    # Add points
    geom_point(aes(color = sig_status), 
               alpha = 0.6, 
               size = 1.5) +
    # Color scheme
    scale_color_manual(
      values = c(
        "Upregulated" = "#d73027",
        "Downregulated" = "#4575b4", 
        "Not significant" = "gray70"
      ),
      name = "Differential Expression"
    ) +
    # Add threshold lines
    geom_hline(yintercept = -log10(padj_threshold), 
               linetype = "dashed", 
               color = "black", 
               alpha = 0.5) +
    geom_vline(xintercept = c(-log2fc_threshold, log2fc_threshold), 
               linetype = "dashed", 
               color = "black", 
               alpha = 0.5) +
    # Add gene labels
    geom_text_repel(
      data = genes_to_label,
      aes(label = gene),
      size = 3,
      max.overlaps = 20,
      box.padding = 0.5,
      point.padding = 0.3,
      segment.color = "black",
      segment.size = 0.3,
      min.segment.length = 0
    ) +
    # Labels and theme
    labs(
      title = paste("Volcano Plot:", comparison_label),
      subtitle = paste0(
        n_up, " upregulated, ", 
        n_down, " downregulated genes\n",
        "(padj < ", padj_threshold, ", |log2FC| > ", log2fc_threshold, ")"
      ),
      x = paste0("log2 Fold Change\n← Higher in ", group2, " | Higher in ", group1, " →"),
      y = "-log10(adjusted p-value)"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
      plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray30"),
      axis.title = element_text(face = "bold", size = 11),
      legend.position = "right",
      legend.title = element_text(face = "bold", size = 10),
      panel.grid.major = element_line(color = "gray90"),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, size = 0.5)
    )
  
  return(p)
}

# ============================================
# Generate volcano plots for all comparisons
# ============================================

cat("\n========================================\n")
cat("CREATING VOLCANO PLOTS\n")
cat("========================================\n\n")

# Create output directory
dir.create("volcano_plots", showWarnings = FALSE)

# Generate plots for each comparison
for (comp_name in names(all_deg_results)) {
  
  cat("\n", comp_name, "\n")
  cat("----------------------------------------\n")
  
  # Get DEG data
  deg_data <- all_deg_results[[comp_name]]
  
  # Create volcano plot
  p <- create_volcano_plot(
    deg_data = deg_data,
    comparison_name = comp_name,
    padj_threshold = 0.05,
    log2fc_threshold = 0.1,
    top_n_genes = 15
  )
  
  # Save as PDF
  pdf_filename <- paste0("volcano_plots/", comp_name, "_volcano.pdf")
  ggsave(
    filename = pdf_filename,
    plot = p,
    width = 10,
    height = 8,
    device = "pdf"
  )
  cat("  ✓ Saved PDF:", pdf_filename, "\n")
  
  # Save as PNG
  png_filename <- paste0("volcano_plots/", comp_name, "_volcano.png")
  ggsave(
    filename = png_filename,
    plot = p,
    width = 10,
    height = 8,
    dpi = 300,
    device = "png"
  )
  cat("  ✓ Saved PNG:", png_filename, "\n")
}

# ============================================
# Create combined multi-panel volcano plot
# ============================================

cat("\n========================================\n")
cat("CREATING COMBINED MULTI-PANEL PLOT\n")
cat("========================================\n\n")

library(patchwork)

# Create individual plots without legends for combining
plot_list <- list()

for (comp_name in names(all_deg_results)) {
  deg_data <- all_deg_results[[comp_name]]
  
  # Prepare data
  plot_data <- deg_data %>%
    mutate(
      neg_log10_padj = -log10(p_val_adj),
      sig_status = case_when(
        p_val_adj < 0.05 & avg_log2FC > 0.5 ~ "Upregulated",
        p_val_adj < 0.05 & avg_log2FC < -0.5 ~ "Downregulated",
        TRUE ~ "Not significant"
      )
    )
  
  # Top genes
  top_genes_up <- plot_data %>%
    filter(sig_status == "Upregulated") %>%
    arrange(p_val_adj) %>%
    head(10)
  
  top_genes_down <- plot_data %>%
    filter(sig_status == "Downregulated") %>%
    arrange(p_val_adj) %>%
    head(10)
  
  genes_to_label <- bind_rows(top_genes_up, top_genes_down)
  
  # Extract group names
  group1 <- unique(deg_data$group1_name)[1]
  group2 <- unique(deg_data$group2_name)[1]
  
  # Simplified title for multi-panel
  simple_title <- paste0(group1, " vs ", group2)
  simple_title <- gsub("_positive", "+", simple_title)
  
  # Count stats
  n_up <- sum(plot_data$sig_status == "Upregulated")
  n_down <- sum(plot_data$sig_status == "Downregulated")
  
  # Create plot
  p <- ggplot(plot_data, aes(x = avg_log2FC, y = neg_log10_padj)) +
    geom_point(aes(color = sig_status), alpha = 0.6, size = 1) +
    scale_color_manual(
      values = c(
        "Upregulated" = "#d73027",
        "Downregulated" = "#4575b4", 
        "Not significant" = "gray70"
      ),
      name = "Status"
    ) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", 
               color = "black", alpha = 0.5, size = 0.3) +
    geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", 
               color = "black", alpha = 0.5, size = 0.3) +
    geom_text_repel(
      data = genes_to_label,
      aes(label = gene),
      size = 2.5,
      max.overlaps = 15,
      box.padding = 0.3,
      point.padding = 0.2,
      segment.color = "black",
      segment.size = 0.2,
      min.segment.length = 0
    ) +
    labs(
      title = simple_title,
      subtitle = paste0("↑", n_up, "  ↓", n_down),
      x = "log2 Fold Change",
      y = "-log10(adj. p-value)"
    ) +
    theme_minimal(base_size = 10) +
    theme(
      plot.title = element_text(face = "bold", size = 11, hjust = 0.5),
      plot.subtitle = element_text(size = 9, hjust = 0.5),
      axis.title = element_text(size = 9),
      legend.position = "none",
      panel.grid.major = element_line(color = "gray90"),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, size = 0.5)
    )
  
  plot_list[[comp_name]] <- p
}

# Combine plots
if (length(plot_list) == 3) {
  combined_plot <- plot_list[[1]] + plot_list[[2]] + plot_list[[3]] +
    plot_layout(ncol = 3, guides = "collect") +
    plot_annotation(
      title = "Interneuron Subtype Comparisons - Volcano Plots",
      subtitle = "Differential gene expression between InN subtypes (padj < 0.05, |log2FC| > 0.5)",
      theme = theme(
        plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
        plot.subtitle = element_text(size = 12, hjust = 0.5, color = "gray30")
      )
    )
  
  # Save combined plot
  ggsave(
    "volcano_plots/combined_volcano_plots.pdf",
    combined_plot,
    width = 18,
    height = 6
  )
  cat("✓ Saved combined PDF: volcano_plots/combined_volcano_plots.pdf\n")
  
  ggsave(
    "volcano_plots/combined_volcano_plots.png",
    combined_plot,
    width = 18,
    height = 6,
    dpi = 300
  )
  cat("✓ Saved combined PNG: volcano_plots/combined_volcano_plots.png\n")
}





# ============================================
# Regional Comparison Within InN Subtypes
# ACC vs LPFC for each InN population
# ============================================

cat("\n========================================\n")
cat("REGIONAL COMPARISONS (ACC vs LPFC)\n")
cat("========================================\n\n")

# Check if region metadata exists
if (!"region" %in% colnames(seurat_inn@meta.data)) {
  cat("WARNING: 'region' column not found in metadata. Skipping regional comparisons.\n")
} else {
  
  # Create output directory for regional comparisons
  dir.create("volcano_plots/regional", showWarnings = FALSE, recursive = TRUE)
  
  # Define InN subtypes for regional comparison
  regional_subtypes <- list(
    "PVALB+" = WhichCells(seurat_inn, expression = PVALB > 0),
    "CB+" = WhichCells(seurat_inn, expression = CALB1 > 0),
    "CCK+" = WhichCells(seurat_inn, expression = CCK > 0)
  )
  
  # Store regional DEG results
  regional_deg_results <- list()
  
  # Loop through each InN subtype
  for (subtype_name in names(regional_subtypes)) {
    
    cat("\n", subtype_name, " cells\n")
    cat("----------------------------------------\n")
    
    # Get cells for this subtype
    subtype_cells <- regional_subtypes[[subtype_name]]
    
    # Check if we have cells in both regions
    subtype_meta <- seurat_inn@meta.data[subtype_cells, ]
    acc_cells <- sum(subtype_meta$region == "ACC")
    lpfc_cells <- sum(subtype_meta$region == "LPFC")
    
    cat("  ACC cells:", acc_cells, "\n")
    cat("  LPFC cells:", lpfc_cells, "\n")
    
    # Require minimum 10 cells in each region
    if (acc_cells < 10 | lpfc_cells < 10) {
      cat("  ⚠ Insufficient cells in one or both regions. Skipping.\n")
      next
    }
    
    # Subset Seurat object to this InN subtype
    seurat_subtype <- seurat_inn[, subtype_cells]
    
    # Set identity to region
    Idents(seurat_subtype) <- "region"
    
    cat("  Running FindMarkers (ACC vs LPFC)...\n")
    
    # Run differential expression
    deg_result <- tryCatch({
      FindMarkers(
        seurat_subtype,
        ident.1 = "ACC",
        ident.2 = "LPFC",
        test.use = "wilcox",
        min.pct = 0.1,
        logfc.threshold = 0,
        verbose = FALSE
      )
    }, error = function(e) {
      cat("  ERROR:", e$message, "\n")
      return(NULL)
    })
    
    if (is.null(deg_result)) {
      cat("  ⚠ FindMarkers failed. Skipping.\n")
      next
    }
    
    # Add gene names and metadata
    deg_result <- deg_result %>%
      rownames_to_column("gene") %>%
      mutate(
        group1_name = "ACC",
        group2_name = "LPFC",
        subtype = subtype_name,
        comparison = paste0(subtype_name, "_ACC_vs_LPFC")
      )
    
    # Count significant genes
    n_sig_up <- sum(deg_result$p_val_adj < 0.05 & deg_result$avg_log2FC > 0.1)
    n_sig_down <- sum(deg_result$p_val_adj < 0.05 & deg_result$avg_log2FC < -0.1)
    
    cat("  ✓ DEGs found:\n")
    cat("    - ACC-enriched:", n_sig_up, "\n")
    cat("    - LPFC-enriched:", n_sig_down, "\n")
    
    # Store results
    comparison_key <- paste0(subtype_name, "_ACC_vs_LPFC")
    regional_deg_results[[comparison_key]] <- deg_result
  }
  
  # Save regional DEG results
  if (length(regional_deg_results) > 0) {
    saveRDS(regional_deg_results, "DEG_InN_regional_comparisons.rds")
    cat("\n✓ Saved: DEG_InN_regional_comparisons.rds\n")
    
    # Export to Excel
    library(openxlsx)
    wb <- createWorkbook()
    
    for (comp_name in names(regional_deg_results)) {
      addWorksheet(wb, sheetName = comp_name)
      writeData(wb, sheet = comp_name, x = regional_deg_results[[comp_name]])
    }
    
    saveWorkbook(wb, "DEG_InN_regional_comparisons.xlsx", overwrite = TRUE)
    cat("✓ Saved: DEG_InN_regional_comparisons.xlsx\n")
  }
  
  # ============================================
  # Generate volcano plots for regional comparisons
  # ============================================
  
  cat("\n========================================\n")
  cat("CREATING REGIONAL VOLCANO PLOTS\n")
  cat("========================================\n\n")
  
  for (comp_name in names(regional_deg_results)) {
    
    cat("\n", comp_name, "\n")
    cat("----------------------------------------\n")
    
    deg_data <- regional_deg_results[[comp_name]]
    
    # Create volcano plot
    p <- create_volcano_plot(
      deg_data = deg_data,
      comparison_name = comp_name,
      padj_threshold = 0.05,
      log2fc_threshold = 0.1,
      top_n_genes = 15
    )
    
    # Save as PDF
    pdf_filename <- paste0("volcano_plots/regional/", comp_name, "_volcano.pdf")
    ggsave(
      filename = pdf_filename,
      plot = p,
      width = 10,
      height = 8,
      device = "pdf"
    )
    cat("  ✓ Saved PDF:", pdf_filename, "\n")
    
    # Save as PNG
    png_filename <- paste0("volcano_plots/regional/", comp_name, "_volcano.png")
    ggsave(
      filename = png_filename,
      plot = p,
      width = 10,
      height = 8,
      dpi = 300,
      device = "png"
    )
    cat("  ✓ Saved PNG:", png_filename, "\n")
  }
  
  # ============================================
  # Create combined regional multi-panel plot
  # ============================================
  
  if (length(regional_deg_results) > 1) {
    
    cat("\n========================================\n")
    cat("CREATING COMBINED REGIONAL PLOT\n")
    cat("========================================\n\n")
    
    regional_plot_list <- list()
    
    for (comp_name in names(regional_deg_results)) {
      deg_data <- regional_deg_results[[comp_name]]
      
      # Prepare data
      plot_data <- deg_data %>%
        mutate(
          neg_log10_padj = -log10(p_val_adj),
          sig_status = case_when(
            p_val_adj < 0.05 & avg_log2FC > 0.5 ~ "ACC-enriched",
            p_val_adj < 0.05 & avg_log2FC < -0.5 ~ "LPFC-enriched",
            TRUE ~ "Not significant"
          )
        )
      
      # Top genes
      top_genes_acc <- plot_data %>%
        filter(sig_status == "ACC-enriched") %>%
        arrange(p_val_adj) %>%
        head(10)
      
      top_genes_lpfc <- plot_data %>%
        filter(sig_status == "LPFC-enriched") %>%
        arrange(p_val_adj) %>%
        head(10)
      
      genes_to_label <- bind_rows(top_genes_acc, top_genes_lpfc)
      
      # Extract subtype name
      subtype <- unique(deg_data$subtype)[1]
      
      # Count stats
      n_acc <- sum(plot_data$sig_status == "ACC-enriched")
      n_lpfc <- sum(plot_data$sig_status == "LPFC-enriched")
      
      # Create plot
      p <- ggplot(plot_data, aes(x = avg_log2FC, y = neg_log10_padj)) +
        geom_point(aes(color = sig_status), alpha = 0.6, size = 1) +
        scale_color_manual(
          values = c(
            "ACC-enriched" = "#e08214",
            "LPFC-enriched" = "#8073ac", 
            "Not significant" = "gray70"
          ),
          name = "Status"
        ) +
        geom_hline(yintercept = -log10(0.05), linetype = "dashed", 
                   color = "black", alpha = 0.5, size = 0.3) +
        geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", 
                   color = "black", alpha = 0.5, size = 0.3) +
        geom_text_repel(
          data = genes_to_label,
          aes(label = gene),
          size = 2.5,
          max.overlaps = 15,
          box.padding = 0.3,
          point.padding = 0.2,
          segment.color = "black",
          segment.size = 0.2,
          min.segment.length = 0
        ) +
        labs(
          title = paste(subtype, "cells"),
          subtitle = paste0("ACC: ", n_acc, " | LPFC: ", n_lpfc),
          x = "log2 FC (ACC vs LPFC)",
          y = "-log10(adj. p-value)"
        ) +
        theme_minimal(base_size = 10) +
        theme(
          plot.title = element_text(face = "bold", size = 11, hjust = 0.5),
          plot.subtitle = element_text(size = 9, hjust = 0.5),
          axis.title = element_text(size = 9),
          legend.position = "none",
          panel.grid.major = element_line(color = "gray90"),
          panel.grid.minor = element_blank(),
          panel.border = element_rect(color = "black", fill = NA, size = 0.5)
        )
      
      regional_plot_list[[comp_name]] <- p
    }
    
    # Combine plots
    n_plots <- length(regional_plot_list)
    combined_regional <- wrap_plots(regional_plot_list, ncol = min(n_plots, 2)) +
      plot_layout(guides = "collect") +
      plot_annotation(
        title = "Regional Differences Within InN Subtypes",
        subtitle = "ACC vs LPFC comparison for each interneuron population (padj < 0.05, |log2FC| > 0.5)",
        theme = theme(
          plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
          plot.subtitle = element_text(size = 12, hjust = 0.5, color = "gray30")
        )
      )
    
    # Save combined plot
    ggsave(
      "volcano_plots/regional/combined_regional_volcano_plots.pdf",
      combined_regional,
      width = 12,
      height = 6 * ceiling(n_plots / 2)
    )
    cat("✓ Saved: volcano_plots/regional/combined_regional_volcano_plots.pdf\n")
    
    ggsave(
      "volcano_plots/regional/combined_regional_volcano_plots.png",
      combined_regional,
      width = 12,
      height = 6 * ceiling(n_plots / 2),
      dpi = 300
    )
    cat("✓ Saved: volcano_plots/regional/combined_regional_volcano_plots.png\n")
  }
  
  # # ============================================
  # # Regional adhesion gene-focused plots
  # # ============================================
  # 
  # cat("\n========================================\n")
  # cat("REGIONAL ADHESION GENE PLOTS\n")
  # cat("========================================\n\n")
  # 
  # for (comp_name in names(regional_deg_results)) {
  #   
  #   deg_data <- regional_deg_results[[comp_name]]
  #   
  #   # Prepare data
  #   plot_data <- deg_data %>%
  #     mutate(
  #       neg_log10_padj = -log10(p_val_adj),
  #       is_adhesion = gene %in% adhesion_genes,
  #       sig_status = case_when(
  #         p_val_adj < 0.05 & avg_log2FC > 0.1 ~ "ACC-enriched",
  #         p_val_adj < 0.05 & avg_log2FC < -0.1 ~ "LPFC-enriched",
  #         TRUE ~ "Not significant"
  #       )
  #     )
  #   
  #   # Get adhesion genes to label
  #   adhesion_to_label <- plot_data %>%
  #     filter(is_adhesion, p_val_adj < 0.05)
  #   
  #   # Extract subtype
  #   subtype <- unique(deg_data$subtype)[1]
  #   
  #   # Count adhesion genes
  #   n_adhesion_sig <- nrow(adhesion_to_label)
  #   
  #   cat("\n", comp_name, "\n")
  #   cat("  - Significant adhesion genes:", n_adhesion_sig, "\n")
  #   
  #   if (n_adhesion_sig > 0) {
  #     # Create plot
  #     p <- ggplot(plot_data, aes(x = avg_log2FC, y = neg_log10_padj)) +
  #       # Background points
  #       geom_point(
  #         data = plot_data %>% filter(!is_adhesion),
  #         color = "gray80",
  #         alpha = 0.3,
  #         size = 1
  #       ) +
  #       # Adhesion genes
  #       geom_point(
  #         data = plot_data %>% filter(is_adhesion),
  #         aes(color = sig_status),
  #         alpha = 0.8,
  #         size = 2.5
  #       ) +
  #       scale_color_manual(
  #         values = c(
  #           "ACC-enriched" = "#e08214",
  #           "LPFC-enriched" = "#8073ac", 
  #           "Not significant" = "#fdae61"
  #         ),
  #         name = "Adhesion Genes"
  #       ) +
  #       geom_hline(yintercept = -log10(0.05), linetype = "dashed", 
  #                  color = "black", alpha = 0.5) +
  #       geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", 
  #                  color = "black", alpha = 0.5) +
  #       geom_text_repel(
  #         data = adhesion_to_label,
  #         aes(label = gene),
  #         size = 3,
  #         max.overlaps = 30,
  #         box.padding = 0.5,
  #         point.padding = 0.3,
  #         segment.color = "black",
  #         segment.size = 0.3,
  #         fontface = "bold"
  #       ) +
  #       labs(
  #         title = paste("Cell Adhesion:", subtype, "cells (ACC vs LPFC)"),
  #         subtitle = paste0(n_adhesion_sig, " significant adhesion genes highlighted"),
  #         x = "log2 Fold Change\n← LPFC-enriched | ACC-enriched →",
  #         y = "-log10(adjusted p-value)"
  #       ) +
  #       theme_minimal(base_size = 12) +
  #       theme(
  #         plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
  #         plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray30"),
  #         axis.title = element_text(face = "bold", size = 11),
  #         legend.position = "right",
  #         panel.grid.major = element_line(color = "gray90"),
  #         panel.grid.minor = element_blank(),
  #         panel.border = element_rect(color = "black", fill = NA, size = 0.5)
  #       )
  #     
  #     # Save plots
  #     pdf_filename <- paste0("volcano_plots/regional/", comp_name, "_adhesion_volcano.pdf")
  #     ggsave(pdf_filename, p, width = 11, height = 8, device = "pdf")
  #     cat("  ✓ Saved:", pdf_filename, "\n")
  #     
  #     png_filename <- paste0("volcano_plots/regional/", comp_name, "_adhesion_volcano.png")
  #     ggsave(png_filename, p, width = 11, height = 8, dpi = 300, device = "png")
  #     cat("  ✓ Saved:", png_filename, "\n")
  #   }
  # }
  
  cat("\n========================================\n")
  cat("REGIONAL COMPARISON COMPLETE!\n")
  cat("========================================\n\n")
}











# 
# # ============================================
# # Generate adhesion gene-focused volcano plots
# # ============================================
# 
# cat("\n========================================\n")
# cat("CREATING ADHESION GENE-FOCUSED PLOTS\n")
# cat("========================================\n\n")
# 
# # Define cell adhesion genes
# adhesion_genes <- c(
#   "TENM1", "TENM2", "TENM3", "TENM4",
#   "CDH1", "CDH2", "CDH4", "CDH6", "CDH8", "CDH9", "CDH10", "CDH11", "CDH13",
#   "PCDH9", "PCDH15", "PCDH17", "PCDH19",
#   "NLGN1", "NLGN2", "NLGN3", "NLGN4X", "NLGN4Y",
#   "NRXN1", "NRXN2", "NRXN3",
#   "CADM1", "CADM2", "NCAM1", "NCAM2",
#   "CNTN1", "CNTN2", "CNTN3", "CNTN4", "CNTN5", "CNTN6",
#   "CNTNAP2", "CNTNAP5",
#   "LSAMP", "NTM", "OPCML",
#   "LRRTM3", "SDK2", "CHL1", "ROBO1", "ROBO2", "SLIT2", "SLIT3",
#   "ALCAM", "IGSF21", "GPHN", "DLG2", "DSCAML1", "MDGA1"
# )
# 
# # Create adhesion-focused volcano plots
# for (comp_name in names(all_deg_results)) {
#   
#   deg_data <- all_deg_results[[comp_name]]
#   
#   # Prepare data
#   plot_data <- deg_data %>%
#     mutate(
#       neg_log10_padj = -log10(p_val_adj),
#       is_adhesion = gene %in% adhesion_genes,
#       sig_status = case_when(
#         p_val_adj < 0.05 & avg_log2FC > 0.1 ~ "Upregulated",
#         p_val_adj < 0.05 & avg_log2FC < -0.1 ~ "Downregulated",
#         TRUE ~ "Not significant"
#       )
#     )
#   
#   # Get adhesion genes to label
#   adhesion_to_label <- plot_data %>%
#     filter(is_adhesion, p_val_adj < 0.05)
#   
#   # Get group names
#   group1 <- unique(deg_data$group1_name)[1]
#   group2 <- unique(deg_data$group2_name)[1]
#   comparison_label <- paste0(group1, " vs ", group2)
#   
#   # Count adhesion genes
#   n_adhesion_sig <- sum(adhesion_to_label$p_val_adj < 0.05)
#   
#   cat("\n", comp_name, "\n")
#   cat("  - Significant adhesion genes:", n_adhesion_sig, "\n")
#   
#   if (n_adhesion_sig > 0) {
#     # Create plot
#     p <- ggplot(plot_data, aes(x = avg_log2FC, y = neg_log10_padj)) +
#       # Background points
#       geom_point(
#         data = plot_data %>% filter(!is_adhesion),
#         color = "gray80",
#         alpha = 0.3,
#         size = 1
#       ) +
#       # Adhesion genes
#       geom_point(
#         data = plot_data %>% filter(is_adhesion),
#         aes(color = sig_status),
#         alpha = 0.8,
#         size = 2.5
#       ) +
#       scale_color_manual(
#         values = c(
#           "Upregulated" = "#d73027",
#           "Downregulated" = "#4575b4", 
#           "Not significant" = "#fdae61"
#         ),
#         name = "Adhesion Genes"
#       ) +
#       geom_hline(yintercept = -log10(0.05), linetype = "dashed", 
#                  color = "black", alpha = 0.5) +
#       geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", 
#                  color = "black", alpha = 0.5) +
#       geom_text_repel(
#         data = adhesion_to_label,
#         aes(label = gene),
#         size = 3,
#         max.overlaps = 30,
#         box.padding = 0.5,
#         point.padding = 0.3,
#         segment.color = "black",
#         segment.size = 0.3,
#         fontface = "bold"
#       ) +
#       labs(
#         title = paste("Cell Adhesion Genes:", comparison_label),
#         subtitle = paste0(n_adhesion_sig, " significant adhesion genes highlighted"),
#         x = paste0("log2 Fold Change\n← Higher in ", group2, " | Higher in ", group1, " →"),
#         y = "-log10(adjusted p-value)"
#       ) +
#       theme_minimal(base_size = 12) +
#       theme(
#         plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
#         plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray30"),
#         axis.title = element_text(face = "bold", size = 11),
#         legend.position = "right",
#         panel.grid.major = element_line(color = "gray90"),
#         panel.grid.minor = element_blank(),
#         panel.border = element_rect(color = "black", fill = NA, size = 0.5)
#       )
#     
#     # Save plots
#     pdf_filename <- paste0("volcano_plots/", comp_name, "_adhesion_volcano.pdf")
#     ggsave(pdf_filename, p, width = 11, height = 8, device = "pdf")
#     cat("  ✓ Saved:", pdf_filename, "\n")
#     
#     png_filename <- paste0("volcano_plots/", comp_name, "_adhesion_volcano.png")
#     ggsave(png_filename, p, width = 11, height = 8, dpi = 300, device = "png")
#     cat("  ✓ Saved:", png_filename, "\n")
#   }
# }
# 
# # ============================================
# # Summary
# # ============================================
# 
# cat("\n========================================\n")
# cat("VOLCANO PLOT GENERATION COMPLETE!\n")
# cat("========================================\n\n")
# 
# cat("Files saved in volcano_plots/ directory:\n")
# cat("  - Individual volcano plots (PDF + PNG) for each comparison\n")
# cat("  - Combined multi-panel plot\n")
# cat("  - Adhesion gene-focused plots\n\n")
# 
# cat("Plot features:\n")
# cat("  - Red points: Upregulated genes (padj < 0.05, log2FC > 0.5)\n")
# cat("  - Blue points: Downregulated genes (padj < 0.05, log2FC < -0.5)\n")
# cat("  - Gray points: Not significant\n")
# cat("  - Top genes are labeled for easy identification\n")
# cat("  - Dashed lines show significance thresholds\n\n")
# 
# cat("Next steps:\n")
# cat("  - Review volcano_plots/*.pdf files\n")
# cat("  - Check adhesion gene-specific plots for key differences\n")
# cat("  - Look for teneurins and other adhesion molecules in labeled genes\n\n")
# Load required libraries
library(Seurat)
library(dplyr)
library(ggplot2)

# Assuming seurat_main is already loaded
# If not, load it with: seurat_main <- readRDS("path/to/your/ExN_cluster.rds")

seurat_main <- readRDS("ExN_cluster.rds")
seurat_main <- subset(seurat_main, subset = age == "Old")

Idents(seurat_main) <- "Layer"

# Set default assay to RNA
DefaultAssay(seurat_main) <- "RNA"

# Function to compute GABRA1 and GABRA5 expression categories for Upper layer (2-3)
compute_gabra1_gabra5_expression <- function(seurat_obj, region_name = NULL) {
  
  # Subset to Upper layer (2-3) only
  layer_obj <- subset(seurat_obj, subset = Layer == "Upper layer (2-3)")
  
  # Further subset by region if specified
  if (!is.null(region_name)) {
    layer_obj <- subset(layer_obj, subset = region == region_name)
    lab <- region_name
  } else {
    lab <- "Combined"
  }
  
  # Fetch expression data for GABRA1 and GABRA5
  expr <- FetchData(layer_obj, vars = c("GABRA1", "GABRA5"))
  
  # Create expression categories
  df <- expr %>%
    mutate(
      g1_pos = (GABRA1 > 0),
      g5_pos = (GABRA5 > 0),
      Category = case_when(
        g1_pos & g5_pos   ~ "GABRA1+GABRA5 Co-expression",
        g1_pos & !g5_pos  ~ "GABRA1 only",
        !g1_pos & g5_pos  ~ "GABRA5 only",
        TRUE              ~ "None"
      )
    )
  
  # Count cells in each category
  summary <- df %>%
    group_by(Category) %>%
    summarize(Count = n(), .groups = "drop") %>%
    mutate(
      Total = sum(Count),
      Percent = Count / Total * 100,
      Region = lab
    )
  
  return(summary)
}

# Compute expression for ACC, LPFC, and Combined
acc_summary  <- compute_gabra1_gabra5_expression(seurat_main, region_name = "ACC")
lpfc_summary <- compute_gabra1_gabra5_expression(seurat_main, region_name = "LPFC")
comb_summary <- compute_gabra1_gabra5_expression(seurat_main, region_name = NULL)

# Function to create pie chart
create_pie_chart <- function(data, title) {
  # Order categories for consistent plotting
  data$Category <- factor(data$Category, 
                          levels = c("None", "GABRA1 only", "GABRA5 only", 
                                     "GABRA1+GABRA5 Co-expression"))
  
  # Create pie chart with custom colors
  ggplot(data, aes(x = "", y = Percent, fill = Category)) +
    geom_bar(stat = "identity", width = 1, color = "white") +
    coord_polar("y", start = 0) +
    scale_fill_manual(values = c(
      "None" = "gray90",
      "GABRA1 only" = "#E41A1C",
      "GABRA5 only" = "#377EB8",
      "GABRA1+GABRA5 Co-expression" = "#984EA3"
    )) +
    theme_void() +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = 14),
      legend.position = "right",
      legend.title = element_text(face = "bold")
    ) +
    labs(title = title, fill = "Expression Category") +
    geom_text(aes(label = paste0(round(Percent, 1), "%")),
              position = position_stack(vjust = 0.5),
              size = 4, fontface = "bold")
}

# Create pie charts for each region
pie_acc  <- create_pie_chart(acc_summary, "ACC - Upper Layer (2-3)")
pie_lpfc <- create_pie_chart(lpfc_summary, "LPFC - Upper Layer (2-3)")
pie_comb <- create_pie_chart(comb_summary, "Combined - Upper Layer (2-3)")

# Display the plots
print(pie_acc)
print(pie_lpfc)
print(pie_comb)

# Optional: Arrange all three plots together using patchwork
library(patchwork)
combined_pie <- pie_lpfc | pie_acc | pie_comb
print(combined_pie)

# Optional: Save the plots
out_dir <- getwd()
if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE)
}

ggsave(
  filename = file.path(out_dir, "GABRA1_GABRA5_pie_charts_upper_layer_2-3.png"),
  plot = combined_pie,
  width = 18,
  height = 6,
  dpi = 300
)

ggsave(
  filename = file.path(out_dir, "GABRA1_GABRA5_pie_charts_upper_layer_2-3.eps"),
  plot = combined_pie,
  device = "eps",
  dpi = 300,
  width = 7, # Optional: specify width in units
  height = 5, # Optional: specify height in units
  units = "in" # Optional: specify units (e.g., "in", "cm", "mm")
)

# Print summary tables
cat("\n=== ACC Summary ===\n")
print(acc_summary)
cat("\n=== LPFC Summary ===\n")
print(lpfc_summary)
cat("\n=== Combined Summary ===\n")
print(comb_summary)

# Optional: Save summary data to CSV
write.csv(
  bind_rows(acc_summary, lpfc_summary, comb_summary),
  file = file.path(out_dir, "GABRA1_GABRA5_summary_upper_layer_2-3.csv"),
  row.names = FALSE
)
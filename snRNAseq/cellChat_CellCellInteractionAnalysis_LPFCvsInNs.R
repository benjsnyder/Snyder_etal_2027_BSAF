################################################################################
# CellChat Analysis: ExN and Interneuron Interactions
# Analysis of cell-cell communication in snRNA-seq data from LPFC
################################################################################

# This script provides a complete workflow for analyzing cell-cell interactions
# between Layer 2/3 and 5/6 Excitatory Neurons and interneurons
# using CellChat v2

################################################################################
# PART 1: Installation and Setup
################################################################################

# Can reset github creds if needed using this plus option 2
# gitcreds::gitcreds_set()

# Install CellChat v2 from GitHub (if not already installed)
if (!requireNamespace("CellChat", quietly = TRUE)) {
  # Install dependencies first
  if (!requireNamespace("NMF", quietly = TRUE)) {
    install.packages('NMF')
  }
  
  if (!requireNamespace("circlize", quietly = TRUE)) {
    devtools::install_github("jokergoo/circlize")
  }
  
  if (!requireNamespace("ComplexHeatmap", quietly = TRUE)) {
    devtools::install_github("jokergoo/ComplexHeatmap")
  }
  
  # Install CellChat v2
  devtools::install_github("jinworks/CellChat")
}

# Load required libraries
library(CellChat)
library(Seurat)
library(patchwork)
library(ggplot2)
library(dplyr)
options(stringsAsFactors = FALSE)

################################################################################
# PART 2: Data Preparation - EXPANDED VERSION
################################################################################

# Load both Seurat objects
seurat_exn <- readRDS("ExN_cluster.rds")
seurat_inn <- readRDS("InN_cluster.rds")

# Subset ExN population (same as before)
seurat_UL_exn_LPFC <- subset(seurat_exn, 
                         subset = Layer %in% c("Upper layer (2-3)") & region == "LPFC")
seurat_UL_exn_LPFC$cell_type <- "L2/3 ExN"

# Subset ExN population (same as before)
seurat_DL_exn_LPFC <- subset(seurat_exn, 
                          subset = Layer %in% c("Deep layer (5-6)") & region == "LPFC")
seurat_DL_exn_LPFC$cell_type <- "L5/6 ExN"

# Subset PVALB interneurons
seurat_inn_pv_LPFC <- subset(seurat_inn, 
                            subset = PVALB > 0 & region == "LPFC")
seurat_inn_pv_LPFC$cell_type <- "PVALB"

# Subset CALB1 interneurons
seurat_inn_calb1_LPFC <- subset(seurat_inn, 
                               subset = CALB1 > 0 & region == "LPFC")
seurat_inn_calb1_LPFC$cell_type <- "CALB1"

# Subset CCK interneurons
seurat_inn_cck_LPFC <- subset(seurat_inn, 
                             subset = CCK > 0 & region == "LPFC")
seurat_inn_cck_LPFC$cell_type <- "CCK"

# Check how many cells you have in each population
print("Cell counts per type:")
print(paste("L2/3 ExN cells:", ncol(seurat_UL_exn_LPFC)))
print(paste("L5/6 ExN cells:", ncol(seurat_DL_exn_LPFC)))
print(paste("PVALB cells:", ncol(seurat_inn_pv_LPFC)))
print(paste("CALB1 cells:", ncol(seurat_inn_calb1_LPFC)))
print(paste("CCK cells:", ncol(seurat_inn_cck_LPFC)))

# Merge all objects together
seurat_combined <- merge(x = seurat_UL_exn_LPFC, 
                         y = list(seurat_DL_exn_LPFC,
                                  seurat_inn_pv_LPFC, 
                                  seurat_inn_calb1_LPFC,
                                  seurat_inn_cck_LPFC),
                         add.cell.ids = c("L2/3 ExN", "L5/6 ExN", "PVALB", "CALB1", "CCK"),
                         project = "LPFC_ExN_Interneurons")

# Verify the merge
print("\nCombined dataset:")
print(seurat_combined)
print("\nCell type distribution:")
table(seurat_combined$cell_type)

################################################################################
# PART 3: Create CellChat Object
################################################################################

# Create CellChat object from the merged Seurat object
cellchat <- createCellChat(object = seurat_combined, 
                           group.by = "cell_type")

# Verify CellChat object
print("\nCellChat object:")
print(cellchat)
print("\nCell groups in CellChat:")
table(cellchat@idents)

# Quality check - make sure you have enough cells
if (any(table(cellchat@idents) < 10)) {
  warning("⚠ Some cell types have fewer than 10 cells!")
  print(table(cellchat@idents))
}

################################################################################
# PART 4: Set up CellChat Database
################################################################################

# Load the CellChat database for human (change to mouse if needed)
CellChatDB <- CellChatDB.human  # Use CellChatDB.mouse for mouse data

# Show database categories
showDatabaseCategory(CellChatDB)

# Preview the interaction database structure
dplyr::glimpse(CellChatDB$interaction)

# IMPORTANT: Choose which interactions to analyze
# Option 1: Use only secreted signaling (paracrine)
# CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling")

# Option 2: Use only cell-cell contact signaling
# CellChatDB.use <- subsetDB(CellChatDB, search = "Cell-Cell Contact")

# Option 3: Use both secreted and ECM-Receptor signaling
# CellChatDB.use <- subsetDB(CellChatDB, search = c("Secreted Signaling", "ECM-Receptor"))

# Option 4: Use entire database (recommended for comprehensive analysis)
CellChatDB.use <- CellChatDB

# Set the database in the object
cellchat@DB <- CellChatDB.use

################################################################################
# PART 5: Preprocessing
################################################################################

# Subset expression data to save computational cost
cellchat <- subsetData(cellchat)

# This step identifies overexpressed genes and interactions
future::plan("multisession", workers = 4)  # Enable parallel processing

cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)

# Optional: Project gene expression onto Protein-Protein Interaction (PPI) network
# This can help strengthen weak signals
# cellchat <- projectData(cellchat, PPI.human)

################################################################################
# PART 6: Infer Cell-Cell Communication Network
################################################################################

# Compute communication probability
# This is the core step where CellChat infers L-R interactions
cellchat <- computeCommunProb(cellchat, 
                              type = "triMean",  # Use trimean for robust estimation
                              trim = 0.1,        # Trim parameter
                              population.size = TRUE)  # Consider cell population size

# Filter out communications with few cells
cellchat <- filterCommunication(cellchat, min.cells = 10)

################################################################################
# PART 7: Infer Signaling Pathways
################################################################################

# Compute communication probability at pathway level
cellchat <- computeCommunProbPathway(cellchat)

# Aggregate cell-cell communication network
cellchat <- aggregateNet(cellchat)

# Show the number and strength of interactions
groupSize <- as.numeric(table(cellchat@idents))
par(mfrow = c(1,2), xpd=TRUE)

# Visualize number of interactions
netVisual_circle(cellchat@net$count, 
                 vertex.weight = groupSize, 
                 weight.scale = TRUE, 
                 label.edge = FALSE,
                 title.name = "Number of interactions")

# Visualize interaction strength/weights
netVisual_circle(cellchat@net$weight, 
                 vertex.weight = groupSize, 
                 weight.scale = TRUE, 
                 label.edge = FALSE,
                 title.name = "Interaction weights/strength")

# Bubble plot comparing all interactions
netVisual_bubble(cellchat,
                 sources.use = c("L2/3 ExN", "PVALB", "CALB1", "CCK"),
                 targets.use = c("L2/3 ExN", "PVALB", "CALB1", "CCK"),
                 remove.isolate = FALSE)

# Compare interneuron subtypes specifically
netVisual_bubble(cellchat,
                 sources.use = c("L2/3 ExN"),
                 targets.use = c("PVALB", "CALB1", "CCK"),
                 remove.isolate = FALSE,
                 angle.x = 45)

# Compare interneuron subtypes specifically
netVisual_bubble(cellchat,
                 sources.use = c("PVALB", "CALB1", "CCK"),
                 targets.use = c("L2/3 ExN"),
                 remove.isolate = FALSE,
                 angle.x = 45)



# Test interaction strengths 

################################################################################
# BETTER METHOD: Use Aggregated Network Directly
################################################################################

# Get the aggregated network (already computed)
net_count <- cellchat@net$count  # Number of interactions
net_weight <- cellchat@net$weight  # Total communication probability

print("Network by COUNT (number of interactions):")
print(net_count)

print("\nNetwork by WEIGHT (communication strength):")
print(net_weight)

# Extract specific comparisons
print("\n=== Signaling TO L2/3 ExN ===")
print(paste("From PVALB (count):", net_count["PVALB", "L2/3 ExN"]))
print(paste("From PVALB (weight):", round(net_weight["PVALB", "L2/3 ExN"], 3)))
print(paste("From CCK (count):", net_count["CCK", "L2/3 ExN"]))
print(paste("From CCK (weight):", round(net_weight["CCK", "L2/3 ExN"], 3)))
print(paste("From CALB1 (count):", net_count["CALB1", "L2/3 ExN"]))
print(paste("From CALB1 (weight):", round(net_weight["CALB1", "L2/3 ExN"], 3)))

# Calculate fold differences
pv_weight <- net_weight["PVALB", "L2/3 ExN"]
cck_weight <- net_weight["CCK", "L2/3 ExN"]
calb1_weight <- net_weight["CALB1", "L2/3 ExN"]

print("\n=== Fold Differences (signaling to ExN) ===")
print(paste("PVALB vs CCK:", round(pv_weight / cck_weight, 2)))
print(paste("PVALB vs CALB1:", round(pv_weight / calb1_weight, 2)))
print(paste("CCK vs CALB1:", round(cck_weight / calb1_weight, 2)))

# Extract specific comparisons FROM ExN
print("\n=== Signaling FROM L2/3 ExN ===")
print(paste("To PVALB (weight):", round(net_weight["L2/3 ExN", "PVALB"], 3)))
print(paste("To CCK (weight):", round(net_weight["L2/3 ExN", "CCK"], 3)))
print(paste("To CALB1 (weight):", round(net_weight["L2/3 ExN", "CALB1"], 3)))

# Visualize as barplot
interneuron_to_exn <- c(
  PVALB = net_weight["PVALB", "L2/3 ExN"],
  CCK = net_weight["CCK", "L2/3 ExN"],
  CALB1 = net_weight["CALB1", "L2/3 ExN"]
)

exn_to_interneuron <- c(
  PVALB = net_weight["L2/3 ExN", "PVALB"],
  CCK = net_weight["L2/3 ExN", "CCK"],
  CALB1 = net_weight["L2/3 ExN", "CALB1"]
)

par(mfrow = c(1, 2))
barplot(interneuron_to_exn,
        main = "Interneuron → L2/3 ExN",
        ylab = "Total Communication Strength",
        col = c("#E64B35", "#4DBBD5", "#00A087"),
        las = 2)

barplot(exn_to_interneuron,
        main = "L2/3 ExN → Interneuron",
        ylab = "Total Communication Strength",
        col = c("#E64B35", "#4DBBD5", "#00A087"),
        las = 2)



################################################################################
# SAVE ALL OUTPUTS AND GENERATE HIGH-QUALITY PLOTS
################################################################################

# Create output directory
dir.create("CellChat_outputs", showWarnings = FALSE)

################################################################################
# 1. SAVE THE CELLCHAT OBJECT (Most Important!)
################################################################################

# Save the entire CellChat object - you can reload this to skip re-running analysis
saveRDS(cellchat, "CellChat_outputs/cellchat_LPFC_UL_DL_ExNs_InNs.rds")

# To reload later:
# cellchat <- readRDS("CellChat_outputs/cellchat_ExN_Interneurons.rds")

################################################################################
# 2. EXTRACT AND SAVE ALL INTERACTION DATA
################################################################################

# Get all significant interactions
df.net <- subsetCommunication(cellchat)
write.csv(df.net, "CellChat_outputs/all_interactions.csv", row.names = FALSE)

# Save aggregated network matrices
write.csv(cellchat@net$count, "CellChat_outputs/network_count.csv")
write.csv(cellchat@net$weight, "CellChat_outputs/network_weight.csv")

# Extract specific directional interactions
exn_to_pvalb <- df.net[df.net$source == "L2/3 ExN" & df.net$target == "PVALB", ]
exn_to_cck <- df.net[df.net$source == "L2/3 ExN" & df.net$target == "CCK", ]
exn_to_calb1 <- df.net[df.net$source == "L2/3 ExN" & df.net$target == "CALB1", ]

pvalb_to_exn <- df.net[df.net$source == "PVALB" & df.net$target == "L2/3 ExN", ]
cck_to_exn <- df.net[df.net$source == "CCK" & df.net$target == "L2/3 ExN", ]
calb1_to_exn <- df.net[df.net$source == "CALB1" & df.net$target == "L2/3 ExN", ]

# Save directional interactions
write.csv(exn_to_pvalb, "CellChat_outputs/ExN_to_PVALB_interactions.csv", row.names = FALSE)
write.csv(exn_to_cck, "CellChat_outputs/ExN_to_CCK_interactions.csv", row.names = FALSE)
write.csv(exn_to_calb1, "CellChat_outputs/ExN_to_CALB1_interactions.csv", row.names = FALSE)
write.csv(pvalb_to_exn, "CellChat_outputs/PVALB_to_ExN_interactions.csv", row.names = FALSE)
write.csv(cck_to_exn, "CellChat_outputs/CCK_to_ExN_interactions.csv", row.names = FALSE)
write.csv(calb1_to_exn, "CellChat_outputs/CALB1_to_ExN_interactions.csv", row.names = FALSE)

################################################################################
# 3. CREATE COMPREHENSIVE SUMMARY STATISTICS
################################################################################

# Summary statistics
net_count <- cellchat@net$count
net_weight <- cellchat@net$weight

summary_stats <- data.frame(
  Direction = c(
    "PVALB → L2/3 ExN",
    "CCK → L2/3 ExN",
    "CALB1 → L2/3 ExN",
    "L2/3 ExN → PVALB",
    "L2/3 ExN → CCK",
    "L2/3 ExN → CALB1"
  ),
  Count = c(
    net_count["PVALB", "L2/3 ExN"],
    net_count["CCK", "L2/3 ExN"],
    net_count["CALB1", "L2/3 ExN"],
    net_count["L2/3 ExN", "PVALB"],
    net_count["L2/3 ExN", "CCK"],
    net_count["L2/3 ExN", "CALB1"]
  ),
  Total_Weight = c(
    net_weight["PVALB", "L2/3 ExN"],
    net_weight["CCK", "L2/3 ExN"],
    net_weight["CALB1", "L2/3 ExN"],
    net_weight["L2/3 ExN", "PVALB"],
    net_weight["L2/3 ExN", "CCK"],
    net_weight["L2/3 ExN", "CALB1"]
  ),
  N_Interactions = c(
    nrow(pvalb_to_exn),
    nrow(cck_to_exn),
    nrow(calb1_to_exn),
    nrow(exn_to_pvalb),
    nrow(exn_to_cck),
    nrow(exn_to_calb1)
  ),
  N_Pathways = c(
    length(unique(pvalb_to_exn$pathway_name)),
    length(unique(cck_to_exn$pathway_name)),
    length(unique(calb1_to_exn$pathway_name)),
    length(unique(exn_to_pvalb$pathway_name)),
    length(unique(exn_to_cck$pathway_name)),
    length(unique(exn_to_calb1$pathway_name))
  )
)

write.csv(summary_stats, "CellChat_outputs/summary_statistics.csv", row.names = FALSE)

# Calculate fold differences
fold_differences <- data.frame(
  Comparison = c(
    "PVALB vs CCK (to ExN)",
    "PVALB vs CALB1 (to ExN)",
    "CCK vs CALB1 (to ExN)",
    "ExN to PVALB vs CCK",
    "ExN to PVALB vs CALB1",
    "ExN to CCK vs CALB1"
  ),
  Fold_Change = c(
    net_weight["PVALB", "L2/3 ExN"] / net_weight["CCK", "L2/3 ExN"],
    net_weight["PVALB", "L2/3 ExN"] / net_weight["CALB1", "L2/3 ExN"],
    net_weight["CCK", "L2/3 ExN"] / net_weight["CALB1", "L2/3 ExN"],
    net_weight["L2/3 ExN", "PVALB"] / net_weight["L2/3 ExN", "CCK"],
    net_weight["L2/3 ExN", "PVALB"] / net_weight["L2/3 ExN", "CALB1"],
    net_weight["L2/3 ExN", "CCK"] / net_weight["L2/3 ExN", "CALB1"]
  )
)

write.csv(fold_differences, "CellChat_outputs/fold_differences.csv", row.names = FALSE)

# Pathway summary by cell type
pathway_summary <- df.net %>%
  filter(source %in% c("L2/3 ExN", "PVALB", "CALB1", "CCK") & 
           target %in% c("L2/3 ExN", "PVALB", "CALB1", "CCK")) %>%
  group_by(source, target, pathway_name) %>%
  summarise(
    n_interactions = n(),
    total_prob = sum(prob),
    mean_prob = mean(prob),
    .groups = 'drop'
  ) %>%
  arrange(desc(total_prob))

write.csv(pathway_summary, "CellChat_outputs/pathway_summary.csv", row.names = FALSE)

################################################################################
# 4. GENERATE HIGH-QUALITY PLOTS
################################################################################

# Set up for high-quality output
groupSize <- as.numeric(table(cellchat@idents))

# Plot 1: Circle plots
pdf("CellChat_outputs/circle_plots.pdf", width = 14, height = 7)
par(mfrow = c(1,2), xpd=TRUE)

netVisual_circle(cellchat@net$count, 
                 vertex.weight = groupSize, 
                 weight.scale = TRUE, 
                 label.edge = FALSE,
                 title.name = "Number of interactions")

netVisual_circle(cellchat@net$weight, 
                 vertex.weight = groupSize, 
                 weight.scale = TRUE, 
                 label.edge = FALSE,
                 title.name = "Interaction weights/strength")
dev.off()

# Also save as PNG for presentations
png("CellChat_outputs/circle_plots.png", width = 1400, height = 700, res = 150)
par(mfrow = c(1,2), xpd=TRUE)
netVisual_circle(cellchat@net$count, 
                 vertex.weight = groupSize, 
                 weight.scale = TRUE, 
                 label.edge = FALSE,
                 title.name = "Number of interactions")
netVisual_circle(cellchat@net$weight, 
                 vertex.weight = groupSize, 
                 weight.scale = TRUE, 
                 label.edge = FALSE,
                 title.name = "Interaction weights/strength")
dev.off()

# Plot 2: Bubble plot - all interactions
pdf("CellChat_outputs/bubble_plot_all.pdf", width = 12, height = 10)
netVisual_bubble(cellchat,
                 sources.use = c("L2/3 ExN", "PVALB", "CALB1", "CCK"),
                 targets.use = c("L2/3 ExN", "PVALB", "CALB1", "CCK"),
                 remove.isolate = FALSE)
dev.off()

png("CellChat_outputs/bubble_plot_all.png", width = 1200, height = 1000, res = 150)
netVisual_bubble(cellchat,
                 sources.use = c("L2/3 ExN", "PVALB", "CALB1", "CCK"),
                 targets.use = c("L2/3 ExN", "PVALB", "CALB1", "CCK"),
                 remove.isolate = FALSE)
dev.off()

# Plot 3: Bubble plot - ExN to interneurons
pdf("CellChat_outputs/bubble_plot_ExN_to_interneurons.pdf", width = 10, height = 8)
netVisual_bubble(cellchat,
                 sources.use = c("L2/3 ExN"),
                 targets.use = c("PVALB", "CALB1", "CCK"),
                 remove.isolate = FALSE,
                 angle.x = 45)
dev.off()

png("CellChat_outputs/bubble_plot_ExN_to_interneurons.png", width = 1000, height = 800, res = 150)
netVisual_bubble(cellchat,
                 sources.use = c("L2/3 ExN"),
                 targets.use = c("PVALB", "CALB1", "CCK"),
                 remove.isolate = FALSE,
                 angle.x = 45)
dev.off()

# Plot 4: Bubble plot - interneurons to ExN
pdf("CellChat_outputs/bubble_plot_interneurons_to_ExN.pdf", width = 10, height = 8)
netVisual_bubble(cellchat,
                 sources.use = c("PVALB", "CALB1", "CCK"),
                 targets.use = c("L2/3 ExN"),
                 remove.isolate = FALSE,
                 angle.x = 45)
dev.off()

png("CellChat_outputs/bubble_plot_interneurons_to_ExN.png", width = 1000, height = 800, res = 150)
netVisual_bubble(cellchat,
                 sources.use = c("PVALB", "CALB1", "CCK"),
                 targets.use = c("L2/3 ExN"),
                 remove.isolate = FALSE,
                 angle.x = 45)
dev.off()

# Plot 5: Bar plots comparing interaction strength
interneuron_to_exn <- c(
  PVALB = net_weight["PVALB", "L2/3 ExN"],
  CCK = net_weight["CCK", "L2/3 ExN"],
  CALB1 = net_weight["CALB1", "L2/3 ExN"]
)

exn_to_interneuron <- c(
  PVALB = net_weight["L2/3 ExN", "PVALB"],
  CCK = net_weight["L2/3 ExN", "CCK"],
  CALB1 = net_weight["L2/3 ExN", "CALB1"]
)

pdf("CellChat_outputs/barplot_comparison.pdf", width = 12, height = 6)
par(mfrow = c(1, 2))
barplot(interneuron_to_exn,
        main = "Interneuron → L2/3 ExN",
        ylab = "Total Communication Strength",
        col = c("#E64B35", "#4DBBD5", "#00A087"),
        las = 2,
        ylim = c(0, max(interneuron_to_exn) * 1.2))
text(x = 1:3 * 1.2 - 0.5, 
     y = interneuron_to_exn + max(interneuron_to_exn) * 0.05,
     labels = round(interneuron_to_exn, 2),
     pos = 3)

barplot(exn_to_interneuron,
        main = "L2/3 ExN → Interneuron",
        ylab = "Total Communication Strength",
        col = c("#E64B35", "#4DBBD5", "#00A087"),
        las = 2,
        ylim = c(0, max(exn_to_interneuron) * 1.2))
text(x = 1:3 * 1.2 - 0.5, 
     y = exn_to_interneuron + max(exn_to_interneuron) * 0.05,
     labels = round(exn_to_interneuron, 2),
     pos = 3)
dev.off()

png("CellChat_outputs/barplot_comparison.png", width = 1200, height = 600, res = 150)
par(mfrow = c(1, 2))
barplot(interneuron_to_exn,
        main = "Interneuron → L2/3 ExN",
        ylab = "Total Communication Strength",
        col = c("#E64B35", "#4DBBD5", "#00A087"),
        las = 2,
        ylim = c(0, max(interneuron_to_exn) * 1.2))
text(x = 1:3 * 1.2 - 0.5, 
     y = interneuron_to_exn + max(interneuron_to_exn) * 0.05,
     labels = round(interneuron_to_exn, 2),
     pos = 3)

barplot(exn_to_interneuron,
        main = "L2/3 ExN → Interneuron",
        ylab = "Total Communication Strength",
        col = c("#E64B35", "#4DBBD5", "#00A087"),
        las = 2,
        ylim = c(0, max(exn_to_interneuron) * 1.2))
text(x = 1:3 * 1.2 - 0.5, 
     y = exn_to_interneuron + max(exn_to_interneuron) * 0.05,
     labels = round(exn_to_interneuron, 2),
     pos = 3)
dev.off()

# Plot 6: Heatmap of all interactions
library(pheatmap)

pdf("CellChat_outputs/heatmap_weight.pdf", width = 8, height = 7)
pheatmap(cellchat@net$weight,
         main = "Total Communication Strength",
         display_numbers = TRUE,
         number_format = "%.2f",
         cluster_rows = FALSE,
         cluster_cols = FALSE,
         color = colorRampPalette(c("white", "red"))(100),
         angle_col = 45)
dev.off()

png("CellChat_outputs/heatmap_weight.png", width = 800, height = 700, res = 150)
pheatmap(cellchat@net$weight,
         main = "Total Communication Strength",
         display_numbers = TRUE,
         number_format = "%.2f",
         cluster_rows = FALSE,
         cluster_cols = FALSE,
         color = colorRampPalette(c("white", "red"))(100),
         angle_col = 45)
dev.off()

pdf("CellChat_outputs/heatmap_count.pdf", width = 8, height = 7)
pheatmap(cellchat@net$count,
         main = "Number of Interactions",
         display_numbers = TRUE,
         cluster_rows = FALSE,
         cluster_cols = FALSE,
         color = colorRampPalette(c("white", "blue"))(100),
         angle_col = 45)
dev.off()

################################################################################
# 5. PRINT SUMMARY TO CONSOLE AND TEXT FILE
################################################################################

# Create a text report
sink("CellChat_outputs/analysis_summary.txt")

cat(rep_len("=",80), "\n")
cat("CELLCHAT ANALYSIS SUMMARY\n")
cat("L2/3 ExN - Interneuron Interactions\n")
cat(rep_len("=",80), "\n\n")

cat("CELL TYPES ANALYZED:\n")
print(table(cellchat@idents))
cat("\n")

cat("TOTAL INTERACTIONS:\n")
cat(paste("Total significant interactions:", nrow(df.net), "\n"))
cat(paste("Total signaling pathways:", length(unique(df.net$pathway_name)), "\n\n"))

cat("NETWORK STATISTICS (by count):\n")
print(net_count)
cat("\n")

cat("NETWORK STATISTICS (by weight):\n")
print(net_weight)
cat("\n")

cat(rep_len("=",80), "\n")
cat("SIGNALING TO L2/3 ExN\n")
cat(rep_len("=",80), "\n")
cat(paste("From PVALB - Count:", net_count["PVALB", "L2/3 ExN"], 
          "Weight:", round(net_weight["PVALB", "L2/3 ExN"], 3), "\n"))
cat(paste("From CCK - Count:", net_count["CCK", "L2/3 ExN"], 
          "Weight:", round(net_weight["CCK", "L2/3 ExN"], 3), "\n"))
cat(paste("From CALB1 - Count:", net_count["CALB1", "L2/3 ExN"], 
          "Weight:", round(net_weight["CALB1", "L2/3 ExN"], 3), "\n\n"))

cat("FOLD DIFFERENCES (signaling to ExN):\n")
cat(paste("PVALB vs CCK:", 
          round(net_weight["PVALB", "L2/3 ExN"] / net_weight["CCK", "L2/3 ExN"], 2), "\n"))
cat(paste("PVALB vs CALB1:", 
          round(net_weight["PVALB", "L2/3 ExN"] / net_weight["CALB1", "L2/3 ExN"], 2), "\n"))
cat(paste("CCK vs CALB1:", 
          round(net_weight["CCK", "L2/3 ExN"] / net_weight["CALB1", "L2/3 ExN"], 2), "\n\n"))

cat(rep_len("=",80), "\n")
cat("SIGNALING FROM L2/3 ExN\n")
cat(rep_len("=",80), "\n")
cat(paste("To PVALB - Count:", net_count["L2/3 ExN", "PVALB"], 
          "Weight:", round(net_weight["L2/3 ExN", "PVALB"], 3), "\n"))
cat(paste("To CCK - Count:", net_count["L2/3 ExN", "CCK"], 
          "Weight:", round(net_weight["L2/3 ExN", "CCK"], 3), "\n"))
cat(paste("To CALB1 - Count:", net_count["L2/3 ExN", "CALB1"], 
          "Weight:", round(net_weight["L2/3 ExN", "CALB1"], 3), "\n\n"))

cat(rep_len("=",80), "\n")
cat("TOP 10 INTERACTIONS: L2/3 ExN → PVALB\n")
cat(rep_len("=",80), "\n")
print(head(exn_to_pvalb[order(-exn_to_pvalb$prob), 
                        c("ligand", "receptor", "prob", "pval", "pathway_name")], 10))
cat("\n")

cat(rep_len("=",80), "\n")
cat("TOP 10 INTERACTIONS: PVALB → L2/3 ExN\n")
cat(rep_len("=",80), "\n")
print(head(pvalb_to_exn[order(-pvalb_to_exn$prob), 
                        c("ligand", "receptor", "prob", "pval", "pathway_name")], 10))
cat("\n")

cat(rep_len("=",80), "\n")
cat("TOP 10 PATHWAYS (by total probability)\n")
cat(rep_len("=",80), "\n")
pathway_totals <- pathway_summary %>%
  group_by(pathway_name) %>%
  summarise(total_prob = sum(total_prob)) %>%
  arrange(desc(total_prob))
print(head(pathway_totals, 10))
cat("\n")

cat("Analysis completed:", date(), "\n")

sink()

# Also print to console
cat("\n\n")
cat(rep_len("=",80), "\n")
cat("ANALYSIS COMPLETE!\n")
cat(rep_len("=",80), "\n")
cat("All outputs saved to: CellChat_outputs/\n\n")
cat("Files generated:\n")
cat("  - cellchat_ExN_Interneurons.rds (main object - reload this!)\n")
cat("  - all_interactions.csv\n")
cat("  - summary_statistics.csv\n")
cat("  - fold_differences.csv\n")
cat("  - pathway_summary.csv\n")
cat("  - Multiple PDF and PNG plots\n")
cat("  - analysis_summary.txt\n\n")

cat("To reload the analysis later:\n")
cat("  cellchat <- readRDS('CellChat_outputs/cellchat_ExN_Interneurons.rds')\n\n")

################################################################################
# 6. QUICK RELOAD SCRIPT (save this for later use)
################################################################################

# Save a quick reload script
writeLines(c(
  "# Quick reload script for CellChat analysis",
  "# Run this to load saved results without re-running analysis",
  "",
  "library(CellChat)",
  "library(dplyr)",
  "",
  "# Load CellChat object",
  "cellchat <- readRDS('CellChat_outputs/cellchat_ExN_Interneurons.rds')",
  "",
  "# Load interaction data",
  "df.net <- read.csv('CellChat_outputs/all_interactions.csv')",
  "summary_stats <- read.csv('CellChat_outputs/summary_statistics.csv')",
  "fold_differences <- read.csv('CellChat_outputs/fold_differences.csv')",
  "pathway_summary <- read.csv('CellChat_outputs/pathway_summary.csv')",
  "",
  "# Load network matrices",
  "net_count <- as.matrix(read.csv('CellChat_outputs/network_count.csv', row.names = 1))",
  "net_weight <- as.matrix(read.csv('CellChat_outputs/network_weight.csv', row.names = 1))",
  "",
  "# View summary",
  "print('CellChat object loaded!')",
  "print(cellchat)",
  "print(summary_stats)"
), "CellChat_outputs/reload_analysis.R")

cat("Quick reload script saved to: CellChat_outputs/reload_analysis.R\n")
cat(rep_len("=",80), "\n\n")


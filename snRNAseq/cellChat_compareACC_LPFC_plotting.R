#===============================================================================
# Load required libraries
#===============================================================================
library(CellChat)
library(Seurat)
library(patchwork)
library(ggplot2)
library(dplyr)
library(wordcloud)
options(stringsAsFactors = FALSE)
options(device = "RStudioGD")  # Force RStudio graphics device
source('cellChat_compareACC_LPFC_plotting.R',echo=TRUE)
#===============================================================================
# Load rds objects 
#===============================================================================

# cellchat_acc <- readRDS("cellchat_ACC_UL_DL_ExNs_InNs.rds")
# cellchat_lpfc <- readRDS("cellchat_LPFC_UL_DL_ExNs_InNs.rds")

# Define the folder once
data_dir <- "cellChat_withOtherInNs_20260220"

# Then load the files
cellchat_acc  <- readRDS(file.path(data_dir, "cellchat_ACC_UL_DL_ExNs_InNs_other.rds"))
cellchat_lpfc <- readRDS(file.path(data_dir, "cellchat_LPFC_UL_DL_ExNs_InNs_other.rds"))


cellchat_acc <- netAnalysis_computeCentrality(cellchat_acc)
cellchat_lpfc <- netAnalysis_computeCentrality(cellchat_lpfc)

cellchat_lpfc <- netAnalysis_computeCentrality(cellchat_lpfc, slot.name = "netP") ## dataset 1
cellchat_acc <- netAnalysis_computeCentrality(cellchat_acc, slot.name = "netP") ## dataset2

# List your CellChat objects
object.list <- list(lpfc = cellchat_lpfc, acc = cellchat_acc)

#==============================================================================
# Plotting comparisons by area
#==============================================================================

# Merge into a CellChat merged object
cellchat_merged <- mergeCellChat(object.list, add.names = names(object.list))


# Compare the number and strength of interactions
compareInteractions(cellchat_merged, show.legend = TRUE, group = c(1,2), measure = "count")
compareInteractions(cellchat_merged, show.legend = TRUE, group = c(1,2), measure = "weight")

#===============================================================================
# Circle plots
#===============================================================================
groupSize <- as.numeric(table(c(as.character(cellchat_lpfc@idents), as.character(cellchat_acc@idents))))
# Count
par(mfrow = c(1,2), xpd=TRUE)
netVisual_circle(cellchat_merged@net$acc$count, weight.scale = T, title.name = "Number of interactions - ACC")
netVisual_circle(cellchat_merged@net$lpfc$count, weight.scale = T, title.name = "Number of interactions - LPFC")

# Strength
par(mfrow = c(1,2), xpd=TRUE)
netVisual_circle(cellchat_merged@net$acc$weight, weight.scale = T, title.name = "Interaction weights - ACC")
netVisual_circle(cellchat_merged@net$lpfc$weight, weight.scale = T, title.name = "Interaction weights - LPFC")

#===============================================================================
# Calculate differential interactions (ACC - LPFC)
#===============================================================================
par(mfrow = c(1,2), xpd=TRUE)

# Differential number of interactions
weight.max <- getMaxWeight(object.list, attribute = c("idents","count"))
netVisual_diffInteraction(cellchat_merged, 
                          weight.scale = TRUE, 
                          measure = "count",
                          margin = c(1,1,1,1,1,1,1,1))

# Differential interaction strength
weight.max <- getMaxWeight(object.list, attribute = c("idents","weight"))
netVisual_diffInteraction(cellchat_merged, 
                          weight.scale = TRUE, 
                          measure = "weight",
                          margin = c(1,1,1,1,1,1,1))


#===============================================================================
# Relative information flow plots
#===============================================================================
gg1 <- rankNet(cellchat_merged, mode = "comparison", measure = "weight", sources.use = "PVALB", targets.use = "L2/3 ExN", stacked = T, do.stat = TRUE) + ggtitle("PVALB -> L2/3 ExN")
gg2 <- rankNet(cellchat_merged, mode = "comparison", measure = "weight", sources.use = "CCK", targets.use = "L2/3 ExN", stacked = T, do.stat = TRUE) + ggtitle("CCK -> L2/3 ExN")
gg3 <- rankNet(cellchat_merged, mode = "comparison", measure = "weight", sources.use = "CALB1", targets.use = "L2/3 ExN", stacked = T, do.stat = TRUE) + ggtitle("CALB1 -> L2/3 ExN")
gg4 <- rankNet(cellchat_merged, mode = "comparison", measure = "weight", sources.use = "Other InN", targets.use = "L2/3 ExN", stacked = T, do.stat = TRUE) + ggtitle("Other InN -> L2/3 ExN")

gg1 + gg2 + gg3 + gg4

# Relative information flow plots
gg1 <- rankNet(cellchat_merged, mode = "comparison", measure = "weight", sources.use = "PVALB", targets.use = "L5/6 ExN", stacked = T, do.stat = TRUE) + ggtitle("PVALB -> L5/6 ExN")
gg2 <- rankNet(cellchat_merged, mode = "comparison", measure = "weight", sources.use = "CCK", targets.use = "L5/6 ExN", stacked = T, do.stat = TRUE) + ggtitle("CCK -> L5/6 ExN")
gg3 <- rankNet(cellchat_merged, mode = "comparison", measure = "weight", sources.use = "CALB1", targets.use = "L5/6 ExN", stacked = T, do.stat = TRUE) + ggtitle("CALB1 -> L5/6 ExN")
gg4 <- rankNet(cellchat_merged, mode = "comparison", measure = "weight", sources.use = "Other InN", targets.use = "L5/6 ExN", stacked = T, do.stat = TRUE) + ggtitle("Other InN -> L5/6 ExN")

gg1 + gg2 + gg3 + gg4

#===============================================================================
# Bubble plots for specific signaling pathways - broken into L-R pairs
#===============================================================================

# Interneurons to excitatory neurons - all signaling
p0 <- netVisual_bubble(cellchat_merged,
                       sources.use = c("PVALB","CCK","CALB1"),
                       targets.use = c("L2/3 ExN"),
                       comparison = c(1, 2),
                       remove.isolate = FALSE,
                       angle.x = 30,
                       thresh = 0.05)
p0

# Interneurons to excitatory neurons - GABAAR signaling
p1 <- netVisual_bubble(cellchat_merged,
                       sources.use = c("PVALB","CCK","CALB1"),
                       targets.use = c("L5/6 ExN"),
                       signaling = c("GABA-A"),
                       comparison = c(1, 2),
                       remove.isolate = FALSE,
                       angle.x = 45,
                       thresh = 0.05)
p1

# Interneurons to excitatory neurons - NRXN signaling
p2 <- netVisual_bubble(cellchat_merged,
                       sources.use = c("PVALB","CCK","CALB1"),
                       targets.use = c("L2/3 ExN"),
                       signaling = c("NRXN"),
                       comparison = c(1, 2),
                       remove.isolate = FALSE,
                       angle.x = 45,
                       thresh = 0.05)
p2

# Interneurons to excitatory neurons - ADGRL signaling
p3 <- netVisual_bubble(cellchat_merged,
                       sources.use = c("PVALB","CCK","CALB1"),
                       targets.use = c("L2/3 ExN"),
                       signaling = c("ADGRL"),
                       comparison = c(1, 2),
                       remove.isolate = FALSE,
                       angle.x = 45,
                       thresh = 0.05)
p3

# Interneurons to excitatory neurons - NCAM signaling
p4 <- netVisual_bubble(cellchat_merged,
                       sources.use = c("PVALB","CCK","CALB1"),
                       targets.use = c("L2/3 ExN"),
                       signaling = c("NCAM"),
                       comparison = c(1, 2),
                       remove.isolate = FALSE,
                       angle.x = 45,
                       thresh = 0.05)
p4

# Interneurons to excitatory neurons - IGF signaling
p5 <- netVisual_bubble(cellchat_merged,
                       sources.use = c("PVALB","CCK","CALB1"),
                       targets.use = c("L2/3 ExN"),
                       signaling = c("IGF"),
                       comparison = c(1, 2),
                       remove.isolate = FALSE,
                       angle.x = 45,
                       thresh = 0.05)
p5

# Interneurons to excitatory neurons - UNC5 signaling
p6 <- netVisual_bubble(cellchat_merged,
                       sources.use = c("PVALB","CCK","CALB1"),
                       targets.use = c("L2/3 ExN"),
                       signaling = c("UNC5"),
                       comparison = c(1, 2),
                       remove.isolate = FALSE,
                       angle.x = 45,
                       thresh = 0.05)
p6

# Interneurons to excitatory neurons - NGL signaling
p7 <- netVisual_bubble(cellchat_merged,
                       sources.use = c("PVALB","CCK","CALB1"),
                       targets.use = c("L2/3 ExN"),
                       signaling = c("NGL"),
                       comparison = c(1, 2),
                       remove.isolate = FALSE,
                       angle.x = 45,
                       thresh = 0.05)
p7

# Interneurons to excitatory neurons - PCDH signaling
p8 <- netVisual_bubble(cellchat_merged,
                       sources.use = c("PVALB","CCK","CALB1"),
                       targets.use = c("L2/3 ExN"),
                       signaling = c("PCDH"),
                       comparison = c(1, 2),
                       remove.isolate = FALSE,
                       angle.x = 45,
                       thresh = 0.05)
p8

# Interneurons to excitatory neurons - SLITRK signaling
p9 <- netVisual_bubble(cellchat_merged,
                       sources.use = c("PVALB","CCK","CALB1"),
                       targets.use = c("L2/3 ExN"),
                       signaling = c("SLITRK"),
                       comparison = c(1, 2),
                       remove.isolate = FALSE,
                       angle.x = 45,
                       thresh = 0.05)
p9

# Interneurons to excitatory neurons - FLRT signaling
p10 <- netVisual_bubble(cellchat_merged,
                       signaling = c("FLRT"),
                       comparison = c(1, 2),
                       remove.isolate = FALSE,
                       angle.x = 45,
                       thresh = 0.05)
p10

# Interneurons to excitatory neurons - CNTN signaling
p11 <- netVisual_bubble(cellchat_merged,
                        sources.use = c("PVALB","CCK","CALB1"),
                        targets.use = c("L2/3 ExN"),
                        signaling = c("CNTN"),
                        comparison = c(1, 2),
                        remove.isolate = FALSE,
                        angle.x = 45,
                        thresh = 0.05)
p11

# Interneurons to excitatory neurons - Netrin signaling
p12 <- netVisual_bubble(cellchat_merged,
                        sources.use = c("PVALB","CCK","CALB1"),
                        targets.use = c("L2/3 ExN"),
                        signaling = c("Netrin"),
                        comparison = c(1, 2),
                        remove.isolate = FALSE,
                        angle.x = 45,
                        thresh = 0.05)
p12

# Interneurons to excitatory neurons - EPHA signaling
p13 <- netVisual_bubble(cellchat_merged,
                        sources.use = c("PVALB","CCK","CALB1"),
                        targets.use = c("L2/3 ExN"),
                        signaling = c("EPHA"),
                        comparison = c(1, 2),
                        remove.isolate = FALSE,
                        angle.x = 45,
                        thresh = 0.05)
p13

#===============================================================================
# UMAP of related pathways
#===============================================================================
cellchat <- computeNetSimilarityPairwise(cellchat_merged, type = "functional")
cellchat <- netEmbedding(cellchat, type = "functional")
cellchat <- netClustering(cellchat, type = "functional")
# Visualization in 2D-space
netVisual_embeddingPairwise(cellchat, type = "functional", label.size = 3.5)
# netVisual_embeddingZoomIn(cellchat, type = "functional", nCol = 2)



#===============================================================================
# Differential circle plots for InNs to L2/3 ExNs
#===============================================================================
# This shows which has MORE signaling (red = ACC, blue = LPFC)

# InN to L2/3 ExN
par(mfrow = c(1, 2), xpd = TRUE)
# Get proper weight max for comparison
weight.max <- getMaxWeight(object.list, attribute = c("idents", "count"))

# Differential Count
netVisual_diffInteraction(cellchat_merged,
                          weight.scale = TRUE,
                          measure = "count",
                          sources.use = c("PVALB","CCK","CALB1"),
                          targets.use = "L2/3 ExN",
                          title.name = "InNs → L2/3 ExN\n(Count Difference: ACC - LPFC)")

# Differential Weight
weight.max <- getMaxWeight(object.list, attribute = c("idents", "weight"))
netVisual_diffInteraction(cellchat_merged,
                          weight.scale = TRUE,
                          measure = "weight",
                          sources.use = c("PVALB","CCK","CALB1"),
                          targets.use = "L2/3 ExN",
                          title.name = "InNs → L2/3 ExN\n(Weight Difference: ACC - LPFC)")
# Add custom legend
legend("bottom",
       legend = c("Higher in ACC", "Higher in LPFC"),
       col = c("red", "blue"),
       lwd = 3,
       bty = "n",
       cex = 0.9)


# InNs to L5/6 ExN
par(mfrow = c(1, 2), xpd = TRUE)
# Get proper weight max for comparison
weight.max <- getMaxWeight(object.list, attribute = c("idents", "count"))

# Differential Count
netVisual_diffInteraction(cellchat_merged,
                          weight.scale = TRUE,
                          measure = "count",
                          sources.use = c("PVALB","CCK","CALB1"),
                          targets.use = "L5/6 ExN",
                          title.name = "InNs → L5/6 ExN\n(Count Difference: ACC - LPFC)")

# Differential Weight
weight.max <- getMaxWeight(object.list, attribute = c("idents", "weight"))
netVisual_diffInteraction(cellchat_merged,
                          weight.scale = TRUE,
                          measure = "weight",
                          sources.use = c("PVALB","CCK","CALB1"),
                          targets.use = "L5/6 ExN",
                          title.name = "InNs → L5/6 ExN\n(Weight Difference: ACC - LPFC)")
# Add custom legend
legend("bottom",
       legend = c("Higher in ACC", "Higher in LPFC"),
       col = c("red", "blue"),
       lwd = 3,
       bty = "n",
       cex = 0.9)





#===============================================================================
# Extract pathway-level information for each interaction
#===============================================================================
lpfc_interactions <- subsetCommunication(cellchat_lpfc,
                                         sources.use = c("PVALB", "CCK", "CALB1"),
                                         targets.use = c("L2/3 ExN","L5/6 ExNs"))

acc_interactions <- subsetCommunication(cellchat_acc,
                                        sources.use = c("PVALB", "CCK", "CALB1"),
                                        targets.use = c("L2/3 ExN","L5/6 ExNs"))

# Add dataset identifier
lpfc_interactions$dataset <- "LPFC"
acc_interactions$dataset <- "ACC"

# Combine for comparison
all_interactions <- rbind(lpfc_interactions, acc_interactions)

print("=== INTERACTIONS EXTRACTED ===")
print(paste("LPFC interactions:", nrow(lpfc_interactions)))
print(paste("ACC interactions:", nrow(acc_interactions)))

# Save raw data
write.csv(lpfc_interactions, "LPFC_InN_to_ExN_pathways.csv", row.names = FALSE)
write.csv(acc_interactions, "ACC_InN_to_ExN_pathways.csv", row.names = FALSE)
write.csv(all_interactions, "Combined_InN_to_ExN_pathways.csv", row.names = FALSE)


























#=================================================================================

# This is the proper CellChat method for statistical comparison
# Must be done BEFORE calling subsetCommunication

# Set which dataset is "positive" (the one you're comparing TO)
pos.dataset <- "acc"
features.name <- pos.dataset

# Identify over-expressed genes
cellchat_merged <- identifyOverExpressedGenes(cellchat_merged,
                                              group.dataset = "datasets",
                                              pos.dataset = pos.dataset,
                                              features.name = features.name,
                                              only.pos = FALSE,
                                              thresh.pc = 0.1,
                                              thresh.fc = 0.1,
                                              thresh.p = 0.05)

# Identify over-expressed interactions
cellchat_merged <- identifyOverExpressedInteractions(cellchat_merged,
                                                     features.name = features.name,
                                                     return.object = TRUE)

# Now extract the over-expressed interactions
# Access the stored results
if(!is.null(cellchat_merged@LR)) {
  overexpressed_LR <- cellchat_merged@LR
  
  # Filter for InN to ExN interactions
  inn_to_exn_overexpressed <- overexpressed_LR %>%
    (source %in% c("PVALB", "CCK", "CALB1") & 
             target == "L2/3 ExN")
  
  print("\n=== STATISTICALLY SIGNIFICANT OVER-EXPRESSED INTERACTIONS ===")
  print(inn_to_exn_overexpressed)
  
  write.csv(inn_to_exn_overexpressed, 
            "InN_to_ExN_overexpressed_pathways.csv", 
            row.names = FALSE)
}

# ==============================================================================
# METHOD 4: Visualize Pathway Differences
# ==============================================================================

# Filter for substantial differences (>0.05 probability change)
significant_diff <- pathway_comparison %>%
  filter(abs(prob_diff) > 0.05) %>%
  arrange(desc(abs(prob_diff)))

print(paste("\n=== PATHWAYS WITH SUBSTANTIAL DIFFERENCES (|diff| > 0.05) ==="))
print(paste("Number of substantially different pathways:", nrow(significant_diff)))

# Bar plot of top differences
if(nrow(significant_diff) > 0) {
  plot_data <- head(significant_diff, 20)
  
  p_diff <- ggplot(plot_data, 
                   aes(x = reorder(paste(source, "→", pathway_name), prob_diff),
                       y = prob_diff,
                       fill = prob_diff > 0)) +
    geom_bar(stat = "identity") +
    coord_flip() +
    scale_fill_manual(values = c("TRUE" = "#D6604D", "FALSE" = "#4393C3"),
                      labels = c("Higher in LPFC", "Higher in ACC"),
                      name = "") +
    labs(title = "Top 20 Differential Pathways: InNs → L2/3 ExN",
         subtitle = "Ranked by probability difference",
         x = "Interaction",
         y = "Communication Probability Difference\n(ACC - LPFC)") +
    theme_minimal() +
    theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 14),
          plot.subtitle = element_text(hjust = 0.5),
          legend.position = "top",
          axis.text.y = element_text(size = 8))
  
  print(p_diff)
  
  ggsave("InN_to_ExN_pathway_differences_barplot.pdf", 
         plot = p_diff, 
         width = 12, 
         height = 10)
}


# Extract pathway-level information for each interaction
lpfc_interactions <- subsetCommunication(cellchat_lpfc,
                                         sources.use = c("PVALB", "CCK", "CALB1"),
                                         targets.use = c("L2/3 ExN","L5/6 ExNs"))

acc_interactions <- subsetCommunication(cellchat_acc,
                                        sources.use = c("PVALB", "CCK", "CALB1"),
                                        targets.use = c("L2/3 ExN","L5/6 ExNs"))

# Add dataset identifier
lpfc_interactions$dataset <- "LPFC"
acc_interactions$dataset <- "ACC"

# Combine for comparison
all_interactions <- rbind(lpfc_interactions, acc_interactions)

print("=== INTERACTIONS EXTRACTED ===")
print(paste("LPFC interactions:", nrow(lpfc_interactions)))
print(paste("ACC interactions:", nrow(acc_interactions)))

# Save raw data
write.csv(lpfc_interactions, "LPFC_InN_to_ExN_pathways.csv", row.names = FALSE)
write.csv(acc_interactions, "ACC_InN_to_ExN_pathways.csv", row.names = FALSE)
write.csv(all_interactions, "Combined_InN_to_ExN_pathways.csv", row.names = FALSE)



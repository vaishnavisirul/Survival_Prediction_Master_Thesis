# Import Libraries
library(readr)
library(dplyr)
library(ggplot2)
library(pheatmap)
library(WGCNA)
library(GEOquery)
library(tidyverse)
library(gridExtra)
if (!requireNamespace("igraph", quietly = TRUE)) install.packages("igraph")
library(igraph)
library(clusterProfiler)
library(org.Hs.eg.db)
library(survival)
library(survminer)
library(dplyr)
library(cluster)
library(factoextra)
library(VennDiagram)

# WGCNA Analysis on the Univariate Cox significant Genes Data
# Get significant data
data <- read_csv("/Users/vaishnavisirulvelaga/Desktop/Survival_Prediction/Data/tcga_norm_vst_mean.csv")
ncol(t(data))
data <- t(data[ , -((ncol(data)-1):ncol(data))])
#tcga_complete_clinical_info
clinical_data <- read_csv("/Users/vaishnavisirulvelaga/Desktop/Master_Thesis/Data/TCGA_encoded_clinical_info.csv")
clinical_data <- clinical_data[, !names(clinical_data) %in% c("Overall Survival Status")]

clinical_data <- as.data.frame(clinical_data)
rownames(clinical_data) <- clinical_data[, 1]  
clinical_data <- clinical_data[, -1]  
clinical_data
names(clinical_data)
data <- as.data.frame(data)
rownames(data) <- data[, 1] 
colnames(data)
data <- data[, -1]  
head(data)
head(clinical_data)
#################################################################################
# WGCNA (Weighted Gene Coexpression Network Analysis)

# Choose a set of soft-thresholding powers
power = c(1:20)

# Network topology analysis for signed networks
sft = pickSoftThreshold(data, powerVector = powers, networkType = "signed", verbose = 5)

sft.data <- sft$fitIndices
# Maximize R^2 and minimize mean connecnrows()# Maximize R^2 and minimize mean connectivity
a1_signed <- ggplot(sft.data, aes(power, SFT.R.sq, label = power)) + 
  geom_line() +
  geom_point() +
  geom_text(nudge_y = 0.1) + 
  geom_hline(yintercept = 0.80, color = 'red') + 
  labs(x = 'Power', y = 'Scale-Free Topology Model Fit, signed R^2')+
  ggtitle("Scale Independece ") +
  theme_classic()
dev.off()
a2_signed <- ggplot(sft.data, aes(power, mean.k., label = power)) + 
  geom_line() +
  geom_point() + 
  geom_text(nudge_y = 0.03, vjust = 1.5) + 
  labs(x = 'Power', y = 'Mean Connectivity') + 
  ggtitle("Mean Connectivity ") +
  theme_classic()
dev.off()

grid.arrange(a1_signed, a2_signed, ncol=2)# 0.85

###########################################################################################################################################################################
# 9

# select a power where the scale-free topology fit index is higher than threshold(0.9)
softPower <- 13
colnames(data)
adjacency = adjacency(data, power = softPower, type = "signed")
TOM = TOMsimilarity(adjacency)
dissTOM  = 1 - TOM

# Signed Network
geneTree= hclust(as.dist(dissTOM), method = "average")
dynamicMods = cutreeDynamic(dendro = geneTree, distM=dissTOM, deepSplit = 2, pamRespectsDendro = FALSE, minClusterSize = 30)

dynamicColors = labels2colors(dynamicMods)

clinical_dist <- dist(clinical_data, method = "euclidean")
clinical_hc <- hclust(clinical_dist, method = "complete")

plot(clinical_hc, main = "Dendrogram of Sample Expression Profiles",
     xlab = "Samples", sub = "", ylab = "Height")

# Generate a heatmap with sample clustering
pheatmap(clinical_data, 
         clustering_distance_rows = "euclidean", 
         clustering_method = "complete", 
         main = "Heatmap of Sample Expression Profiles")

###################################################################################
# Heatmap plot of the topological overlap matrix (Unsigned Network)
#png("/Users/vaishnavisirulvelaga/Desktop/Survival_Prediction/WGCNA_plots/signed_topology_overlap.png", width = 1000, height = 700)
TOMplot(dissTOM, geneTree, dynamicColors,
        main = "Heatmap of Topological Overlap Matrix (Signed Network)",
        col = Palette(20))
dev.off()
# DO 
###################################################################################
png("/Users/vaishnavisirulvelaga/Desktop/Master_Thesis/WGCNA_plots/signed_cluster_dendrogram.png", width = 900, height = 700)
plotDendroAndColors(geneTree, dynamicColors, "Dynamic Tree Cut", dendroLabels = FALSE, hang = 0.03, addGuide = TRUE, guideHang = 0.05)
dev.off()

###################################################################################

# Hierarchical Clustering of Module Eigengenes - Signed
MEs = moduleEigengenes(data, colors = dynamicColors)$eigengenes
MEDiss = 1 - cor(MEs)
METree = hclust(as.dist(MEDiss), method = "average")

###################################################################################
png("/Users/vaishnavisirulvelaga/Desktop/Survival_Prediction/WGCNA_plots/signed_clustering_eigengenes.png", width = 900, height = 700)
cluster_module <- plot(METree, main = "Clustering of Module Eigengenes", xlab = "", sub = "")
dev.off()

###################################################################################

###################################################################################

# Create a heatmap of the module eigengenes (signed network)
png("/Users/vaishnavisirulvelaga/Desktop/Survival_Prediction/WGCNA_plots/signed_heatmap_eigengenes.png", width = 900, height = 700)
module_eigengene <- pheatmap(cor(MEs), 
                             main = "Heatmap of Module Eigengenes",
                             clustering_distance_rows = as.dist(1 - cor(MEs)),
                             clustering_distance_cols = as.dist(1 - cor(MEs)),
                             clustering_method = "average",
                             show_rownames = TRUE,
                             show_colnames = TRUE,
                             fontsize = 14,
                             display_numbers = TRUE,
                             color = colorRampPalette(c("pink", "white", "green"))(50))

dev.off()


###################################################################################

# Correlate module eigengenes with traits (unsigned)
moduleTraitCor <- cor(MEs, clinical_data, use = "p")
moduleTraitPvalue <- corPvalueStudent(moduleTraitCor, nSamples =nrow(data))
genesInModules= split(names(data), dynamicColors)
genesInModules

# Number of genes in each module
moduleSizes = table(dynamicColors)

# Print number of genes in each module
print(moduleSizes)
# List of genes in each module
genesInModules= split(names(data), dynamicColors)
textMatrix <- paste(signif(moduleTraitCor, 2), "\n(", signif(moduleTraitPvalue, 1), ")", sep = "")
dim(textMatrix) <- dim(moduleTraitCor)
#gender, TMN 
#
###################################################################################
png("/Users/vaishnavisirulvelaga/Desktop/Survival_Prediction/WGCNA_plots/unsigned_module_clinical_corr.png", width = 1000, height = 700)
par(las = 2)  
labeledHeatmap(Matrix = moduleTraitCor,
               xLabels = names(clinical_data),
               yLabels = names(MEs),
               ySymbols = names(MEs),
               colorLabels = FALSE,
               colors = blueWhiteRed(50),
               textMatrix = textMatrix,
               setStdMargins = FALSE,
               cex.text = 0.4,
               zlim = c(-1, 1),
               main = paste("Module-Clinical relationships"))
dev.off()
#par(las = 0)
#4e-04, 2e-04, 1e-05, 2e-05, 7e-04
# YELLOW, BLUE, BROWN, TURQUIOSE, GREY
###################################################################################
# moffit: blue, brown and yellow
# COLLISION: Yellow:
###################################################################################
moduleColors <- dynamicColors
moduleColors


# Visualize the overlap as a heatmap

grey <- moduleColors == "grey"
brown <- moduleColors== "brown"
blue <- moduleColors == "blue"
green <- moduleColors == "green"
turquoise <- moduleColors== "turquoise"
yellow <- moduleColors == "yellow"

brown
geneTraitSignificance <- as.data.frame(cor(data, survival_data, use = "p"))
colnames(geneTraitSignificance) <- "GS.Survival"
MEs
geneTraitSignificance
###################################################################################
# Calculate ModuleMembership (MM) for modules 
greyMM <- as.data.frame(cor(data[, grey], MEs$MEgrey, use = "p"))
colnames(redMM) <- "MM.red"

brownMM <- as.data.frame(cor(data[, brown], MEs$MEbrown, use = "p"))
colnames(brownMM) <- "MM.brown"

blueMM <- as.data.frame(cor(data[, blue], MEs$MEblue, use = "p"))
colnames(blueMM) <- "MM.blue"

turquoiseMM <- as.data.frame(cor(data[, turquoise], MEs$MEturquoise, use = "p"))
colnames(turquoiseMM) <- "MM.turquoise"
yellowMM <- as.data.frame(cor(data[, yellow], MEs$MEyellow, use = "p"))
colnames(yellowMM) <- "MM.yellow"

greenMM <- as.data.frame(cor(data[, green], MEs$MEgreen, use = "p"))
colnames(greenMM) <- "MM.green"

# Combine GS and MM for grey module genes
greyData <- data.frame(GS.Survival = geneTraitSignificance[grey, ],
                       MM.grey = greyMM)
greyData
turquoiseData <- data.frame(GS.Survival = geneTraitSignificance[turquoise, ],
                            MM.turquoise = turquoiseMM)

brownData <- data.frame(GS.Survival = geneTraitSignificance[brown, ],
                        MM.brown = brownMM)

blueData <- data.frame(GS.Survival = geneTraitSignificance[blue, ],
                       MM.blue = blueMM)

yellowData <- data.frame(GS.Survival = geneTraitSignificance[yellow, ],
                         MM.yellow = yellowMM)

greenData <- data.frame(GS.Survival = geneTraitSignificance[green, ],
                         MM.green = greenMM)

mean_green <- mean(geneTraitSignificance[green, ],na.rm=TRUE)
mean_grey <- mean(geneTraitSignificance[grey, ],na.rm=TRUE)
mean_turquoise <- mean(geneTraitSignificance[turquoise, ],na.rm=TRUE)
mean_brown <- mean(geneTraitSignificance[brown, ],na.rm=TRUE)
mean_blue <- mean(geneTraitSignificance[blue, ],na.rm=TRUE)
mean_yellow <- mean(geneTraitSignificance[yellow, ],na.rm=TRUE)

mean_gs <- c(mean_green,mean_grey, mean_turquoise, mean_brown, mean_blue, mean_yellow)
module
mean <- barplot(mean_gs, names.arg = c("Green","Red","Turquoise","Brown","Blue","Yellow"),
                col = c("green","grey","turquoise","brown","blue","yellow"),
                main = "Mean Gene Significance Across Modules", 
                xlab = "Modules",
                ylabl = "Mean Gene Significance",
                boarder = "black",
                cex.names = 0.8, 
                las = 2)

grid.arrange(cluster_module,module_eigengene,mean,ncol = 3, nrow = 1)

cluster_module

# Plot GS vs. MM for module genes
grey_plot <- ggplot(greyData, aes(x = MM.grey, y = GS.Survival)) +
  geom_point(color = "grey") +
  geom_smooth(method = "lm", se = FALSE, color = "black") +
  xlab("Module Membership in Red Module") +
  ylab("Gene Significance for Survival") +
  ggtitle("Red Module") +
  theme_minimal()

green_plot <- ggplot(greenData, aes(x = MM.green, y = GS.Survival)) +
  geom_point(color = "green") +
  geom_smooth(method = "lm", se = FALSE, color = "black") +
  xlab("Module Membership in Green Module") +
  ylab("Gene Significance for Survival") +
  ggtitle("Green Module") +
  theme_minimal()


blue_plot <- ggplot(blueData, aes(x = MM.blue, y = GS.Survival)) +
  geom_point(color = "blue") +
  geom_smooth(method = "lm", se = FALSE, color = "black") +
  xlab("Module Membership in Blue Module") +
  ylab("Gene Significance for Survival") +
  ggtitle("Blue Module") +
  theme_minimal()

yellow_plot <- ggplot(yellowData, aes(x = MM.yellow, y = GS.Survival)) +
  geom_point(color = "yellow") +
  geom_smooth(method = "lm", se = FALSE, color = "black") +
  xlab("Module Membership in Yellow Module") +
  ylab("Gene Significance for Survival") +
  ggtitle("Yellow Module") +
  theme_minimal()

brown_plot <- ggplot(brownData, aes(x = MM.brown, y = GS.Survival)) +
  geom_point(color = "brown") +
  geom_smooth(method = "lm", se = FALSE, color = "black") +
  xlab("Module Membership in Brown Module") +
  ylab("Gene Significance for Survival") +
  ggtitle("Brown Module") +
  theme_minimal()

turquoise_plot <- ggplot(turquoiseData, aes(x = MM.turquoise, y = GS.Survival)) +
  geom_point(color = "turquoise") +
  geom_smooth(method = "lm", se = FALSE, color = "black") +
  xlab("Module Membership in Turquoise Module") +
  ylab("Gene Significance for Survival") +
  ggtitle("Turquoise Module") +
  theme_minimal()

png("/Users/vaishnavisirulvelaga/Desktop/Survival_Prediction/WGCNA_plots/signed_GS_MM.png", width = 1000, height = 700)
grid.arrange(grey_plot,green_plot, blue_plot, yellow_plot, brown_plot, turquoise_plot, 
             ncol = 3, nrow = 3)
dev.off()
# module memberships-> eigengene
#positive-negative relationship with EigenGenes 
# 
###################################################################################

###################################################################################
## In signed and unsigned network: All modules are significant with Overall Sruvival (Months) data.
# Hub Genes

green_hubGenes <- chooseTopHubInEachModule(data, green)
red_hubGenes <- chooseTopHubInEachModule(data, red)
blue_hubGenes <- chooseTopHubInEachModule(data, blue)
turquious_hubGenes <- chooseTopHubInEachModule(data, turquoise)
yellow_hubGenes <- chooseTopHubInEachModule(data, yellow)
brown_hubGenes <- chooseTopHubInEachModule(data, brown)

red_hubGenes#PIP5K1B
green_hubGenes# HINT1
blue_hubGenes# C16orf74 
turquious_hubGenes# ATP8B2
yellow_hubGenes# KRT19
brown_hubGenes# DLGAP5
turquoise_
## GO ENRICHMENT ANALYSIS ON EACH MODULES

red_genes <- rownames(redData)
green_genes <- rownames(greenData)
blue_genes <- rownames(blueData)
turquoise_genes <- rownames(turquoiseData)
brown_genes <- rownames(brownData)
yellow_genes <- rownames(yellowData)


write.csv(red_genes, file = "/Users/vaishnavisirulvelaga/Desktop/Master_Thesis/Data/common_red_module.csv")
write.csv(green_genes, file = "/Users/vaishnavisirulvelaga/Desktop/Master_Thesis/Data/common_green_module.csv")
write.csv(blue_genes, file = "/Users/vaishnavisirulvelaga/Desktop/Master_Thesis/Data/common_blue_module.csv")
write.csv(turquoise_genes, file = "/Users/vaishnavisirulvelaga/Desktop/Master_Thesis/Data/common_turquoise_module.csv")
write.csv(brown_genes, file = "/Users/vaishnavisirulvelaga/Desktop/Master_Thesis/Data/common_brown_module.csv")
write.csv(yellow_genes, file = "/Users/vaishnavisirulvelaga/Desktop/Master_Thesis/Data/common_yellow_module.csv")

cox_genes_entrez <- bitr(cox_genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)

# GREY MODULE :: COX PH model
# 

red_entrez <- bitr(red_genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
turquois_entrez <- bitr(turquoise_genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
blue_entrez <- bitr(blue_genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
yellow_entrez <- bitr(yellow_genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
brown_entrez <- bitr(brown_genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
green_entrez <- bitr(green_genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)



turquoise_go_enrichment <- enrichGO(gene = turquois_entrez$ENTREZID,
                                    OrgDb = org.Hs.eg.db,
                                    ont = "ALL", 
                                    pAdjustMethod = "BH",
                                    pvalueCutoff = 0.05,
                                    qvalueCutoff = 0.05,
                                    readable = TRUE)

red_go_enrichment <- enrichGO(gene = red_entrez$ENTREZID,
                                    OrgDb = org.Hs.eg.db,
                                    ont = "ALL", 
                                    pAdjustMethod = "BH",
                                    pvalueCutoff = 0.05,
                                    qvalueCutoff = 0.05,
                                    readable = TRUE)

green_go_enrichment <- enrichGO(gene = green_entrez$ENTREZID,
                                    OrgDb = org.Hs.eg.db,
                                    ont = "ALL", 
                                    pAdjustMethod = "BH",
                                    pvalueCutoff = 0.05,
                                    qvalueCutoff = 0.05,
                                    readable = TRUE)

#turquoise_kegg_enrichment <- enrichKEGG(gene = turquois_entrez$ENTREZID, organism = 'hsa', keyType = "kegg",  pvalueCutoff = 0.05)
#head(turquoise_kegg_enrichment)
#grey_kegg_enrichment <- enrichKEGG(gene = grey_entrez$ENTREZID, organism = 'hsa', keyType = "kegg",  pvalueCutoff = 0.05)
#yellow_kegg_enrichment <- enrichKEGG(gene = yellow_entrez$ENTREZID, organism = 'hsa', keyType = "kegg",  pvalueCutoff = 0.05)
#brown_kegg_enrichment <- enrichKEGG(gene = brown_entrez$ENTREZID, organism = 'hsa', keyType = "kegg",  pvalueCutoff = 0.05)
#blue_kegg_enrichment <- enrichKEGG(gene = blue_entrez$ENTREZID, organism = 'hsa', keyType = "kegg",  pvalueCutoff = 0.05)

#head(grey_kegg_enrichment)
#head(turquoise_kegg_enrichment)
#head(yellow_kegg_enrichment)
#head(brown_kegg_enrichment)
#head(blue_kegg_enrichment)

#dotplot(grey_kegg_enrichment, showCategory = 10) + ggtitle("KEGG Enrichment - Grey Module (Signed Network)")
#barplot(grey_kegg_enrichment, showCategory = 10) + ggtitle("KEGG Enrichment - Grey Module (Signed Network)")
#cnetplot(grey_kegg_enrichment, showCategory = 10, foldChange = grey_genes_entrez$ENTREZID) + ggtitle("Cnetplot - Grey Module (Signed Network)")

#dotplot(blue_kegg_enrichment, showCategory = 10) + ggtitle("KEGG Enrichment - Blue Module (Signed Network)")
#barplot(blue_kegg_enrichment, showCategory = 10) + ggtitle("KEGG Enrichment - Blue Module (Signed Network)")
#cnetplot(blue_kegg_enrichment, showCategory = 10, foldChange = grey_genes_entrez$ENTREZID) + ggtitle("Cnetplot - Blue Module (Signed Network)")

# KEGG 
# there might not be an enriched GO terms
# eigengene 
# 

yellow_go_enrichment <- enrichGO(gene = yellow_entrez$ENTREZID,
                                 OrgDb = org.Hs.eg.db,
                                 ont = "ALL", 
                                 pAdjustMethod = "BH",
                                 pvalueCutoff = 0.05,
                                 qvalueCutoff = 0.05,
                                 readable = TRUE)

blue_go_enrichment <- enrichGO(gene = blue_entrez$ENTREZID,
                               OrgDb = org.Hs.eg.db,
                               ont = "ALL", 
                               pAdjustMethod = "BH",
                               pvalueCutoff = 0.05,
                               qvalueCutoff = 0.05,
                               readable = TRUE)

brown_go_enrichment <- enrichGO(gene = brown_entrez$ENTREZID,
                                OrgDb = org.Hs.eg.db,
                                ont = "ALL", 
                                pAdjustMethod = "BH",
                                pvalueCutoff = 0.05,
                                qvalueCutoff = 0.05,
                                readable = TRUE)

print(head(turquoise_go_enrichment))
print(head(red_go_enrichment))
print(head(green_go_enrichment))
print(head(yellow_go_enrichment))
print(head(brown_go_enrichment))

# SIGNED GENES ENRICHMENT ANALYSIS
turquoise_go = dotplot(turquoise_go_enrichment, showCategory = 10) + ggtitle("Turquoise Module")
barplot(turquoise_go_enrichment, showCategory = 10) + ggtitle("Turquoise Module")
turquoise_go_cnet = cnetplot(turquoise_go_enrichment, showCategory = 10, foldChange = grey_genes_entrez$ENTREZID) + ggtitle("Cnetplot - Turquoise Module ")
dev.off()# membership to the GO label. (cnet)


brown_go = dotplot(brown_go_enrichment, showCategory = 10) + ggtitle("Brown Module")
barplot(brown_go_enrichment, showCategory = 10) + ggtitle("Brown Module ")
brown_go_cnet = cnetplot(brown_go_enrichment, showCategory = 10, foldChange = grey_genes_entrez$ENTREZID) + ggtitle("Cnetplot - Brown Module")
dev.off()
# blue captures the best pathways related to pancreatic cancer. Turquoise goes well will 
# influence the survival outcomes (DNA, cell cycle)

blue_go = dotplot(blue_go_enrichment, showCategory = 10) + ggtitle("Blue Module ")
barplot(blue_go_enrichment, showCategory = 10) + ggtitle("Blue Module")
blue_go_cnet = cnetplot(blue_go_enrichment, showCategory = 10, foldChange = grey_genes_entrez$ENTREZID) + ggtitle("Cnetplot - Blue Module")

green_go = dotplot(green_go_enrichment, showCategory = 10) + ggtitle("Green Module")
barplot(green_go_enrichment, showCategory = 10) + ggtitle("Green Module")
green_go_cnet = cnetplot(green_go_enrichment, showCategory = 10, foldChange = grey_genes_entrez$ENTREZID) + ggtitle("Cnetplot - Green Module")

yellow_go = dotplot(yellow_go_enrichment, showCategory = 10) + ggtitle("Yellow Module")
barplot(yellow_go_enrichment, showCategory = 10) + ggtitle("Yellow Module")
yellow_go_cnet = cnetplot(yellow_go_enrichment, showCategory = 10, foldChange = grey_genes_entrez$ENTREZID) + ggtitle("Cnetplot - Yellow Module")

grid.arrange(blue_go, blue_go_cnet, 
             ncol = 2, nrow = 1)
dev.off()
grid.arrange(green_go, green_go_cnet, 
             ncol = 2, nrow = 1)

grid.arrange(yellow_go, yellow_go_cnet, 
             ncol = 2, nrow = 1)

grid.arrange(turquoise_go, turquoise_go_cnet, 
             ncol = 2, nrow = 1)

grid.arrange(brown_go, brown_go_cnet, 
             ncol = 2, nrow = 1)

grid.arrange(green_go, blue_go,yellow_go,brown_go, turquoise_go,
             ncol=3, nrow=2, heights=c(4,3))

grid.arrange(green_go_cnet, blue_go_cnet,yellow_go_cnet,brown_go_cnet, turquoise_go_cnet,
             ncol=3, nrow=2, heights=c(5,5))

red_genes
# bown module has cancer related pathways : like DNA replication, .... SMAD4
# 

#https://bmcbioinformatics.biomedcentral.com/articles/10.1186/1471-2105-9-559


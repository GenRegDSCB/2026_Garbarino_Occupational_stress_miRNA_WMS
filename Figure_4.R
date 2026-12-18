### Figure 4 results ----

library(mixOmics)
library(caret)
library(readxl)
library(RColorBrewer)
library(tidyverse)
library(ComplexHeatmap)
library(circlize)
library(MASS)

path <- dirname(rstudioapi::getSourceEditorContext()$path)
setwd(path)


### DIABLO analysis -------
# Import
miRNA <- read.delim("0_Input_miRNAs.txt_DESeq2_Normalized.tsv", row.names=1, check.names = F)
pathway <- read.delim("0_Input_Metagenomic_pathways.tsv", row.names=1, check.names = F)
phenoData <- read.delim("0_Input_Metadata.txt", check.names = F) %>% 
  filter(Toexclude != "Yes") %>%
  column_to_rownames(var = "ID")
de <- read_excel("2.1_Table_Salivary_miRNA_analyses.xlsx",sheet = 2, skip = 1)
path <- read.delim("2_Pathway_DE_summary.txt")

# Filter
de <- de %>% filter(`Median > 15`== "Yes" & `adj. p < 0.05`=="Yes")
de <- de$ID
path <- path %>% filter(padj <0.05)
path <- unique(path$Pathway)
tofilter <- Reduce(intersect, list(names(miRNA), names(pathway),row.names(phenoData)))

miRNA <- miRNA[de,tofilter]
pathway <- pathway[path,tofilter]

row.names(miRNA) <- gsub("hsa-","",as.character(row.names(miRNA)))
pathway <- pathway[!grepl("unclassified", row.names(pathway)),]

# Check sample order
phenoData <- phenoData[tofilter,]
miRNA <- miRNA[,row.names(phenoData)]
pathway <- pathway[,row.names(phenoData)]
rm(path,de,tofilter)

# DIABLO set
X <- list(miRNA = t(miRNA), 
          pathway = t(pathway)
          )
Y <- phenoData$Stress_class

# Run analysis
res_diablo <- block.splsda(X, Y,ncomp = 5)

# Color palette
col <- colorRampPalette(brewer.pal(12,"Paired"))(12)[c(7,8,6)]
class.c <-colorRampPalette(RColorBrewer::brewer.pal(9,"YlOrRd"))(9)
col_class <- c("High"=class.c[8], "Intermediate"=class.c[6], "Low"=class.c[4])
col_omic <- c(miRNA="royalblue",pathway="purple2")


### Figure 4A -- scatter plots DIABLO components -------
plotIndiv(res_diablo,
          ind.names = FALSE,
          legend=TRUE,
          cex=c(2,2,2),
          col = col_class
          )


### Figure 4B -- bar plots feature loadings -------
for (i in 1:length(X)) {
  p <- plotLoadings(res_diablo,
                    block = i,
                    comp = 1,
                    contrib="max",
                    method = "mean",
                    ndisplay = 15,
                    title = "",
                    legend.color = col_class,
                    border = T
                    ) +
    print(p)
}


### Figure 4C -- heat map top informative features -------
# Extract loadings
m <- selectVar(res_diablo)[1]
m <- abs(m["miRNA"]$miRNA$value)
p <- selectVar(res_diablo)[2]
p <- abs(p["pathway"]$pathway$value)

m <- head(m, n = 15) # Top 15 miRNAs
p <- head(p, n=6) # All pathways

### Heatmap
# Extract features
miRNA <- miRNA[row.names(m),]
pathway <- pathway[row.names(p),]

# Z-score
features_miRNA <- scale(log10(t(miRNA)+1))
features_path <- scale(log10(t(pathway)+1))
features <- data.frame(rbind(t(features_miRNA),t(features_path)),check.names = F)
row.names(features) <- gsub("_"," ",as.character(row.names(features)))

# Set omic metadata
omic_metadata <- data.frame(ID = row.names(features))
row.names(omic_metadata) <- omic_metadata$ID
omic_metadata$Omic <- c(rep("miRNA",15),rep("Pathway",6))

# Color palettes
colorh <- rev(colorRampPalette(RColorBrewer::brewer.pal(11,"RdBu"))(256))
class.c <- colorRampPalette(RColorBrewer::brewer.pal(9,"YlOrRd"))(9)
col_omic <- c(miRNA="royalblue",SGB="forestgreen",Pathway="purple2")
col_stress <- c("High"=class.c[8], "Intermediate"=class.c[6], "Low"=class.c[4])
age.c <- colorRampPalette(RColorBrewer::brewer.pal(9,"Greys"))(128)

col_age <- colorRamp2(breaks=c(25,30,35,40,45),
                      colors=c(age.c[36],
                               age.c[57],
                               age.c[78],
                               age.c[99],
                               age.c[120]))
bmi.c <- colorRampPalette(RColorBrewer::brewer.pal(9,"RdPu"))(128)
col_bmi <- colorRamp2(breaks=c(20,25,30,35,40),
                      colors=c(bmi.c[36],
                               bmi.c[57],
                               bmi.c[78],
                               bmi.c[99],
                               bmi.c[120]))

# Heatmap annotations
column_ha <- HeatmapAnnotation(Stress = phenoData$Stress_class,
                               Age = phenoData$Age,
                               BMI = phenoData$BMI,
                               col = list(Stress = col_stress,
                                          Age = col_age,
                                          BMI = col_bmi
                                          ),
                               border = TRUE,
                               annotation_name_gp = gpar(fontsize = 12),
                               annotation_legend_param = list(border="black",
                                                              legend_direction="vertical"))

row_ha <-rowAnnotation(Omic = omic_metadata$Omic,
                       col = list(Omic = col_omic),
                       border = TRUE,
                       annotation_name_gp = gpar(fontsize = 12),
                       annotation_legend_param = list(border="black",
                                                      legend_direction="vertical"))

# Heatmap
Heatmap(as.matrix(features),
        top_annotation = column_ha,
        left_annotation = row_ha,
        row_names_gp = gpar(fontsize = 8),
        column_names_gp = gpar(fontsize = 5),
        cluster_columns = T,
        cluster_rows = T,
        name = "Z-score",
        border = "black",
        column_names_rot = 45,
        col=colorRamp2(breaks=c(-4,-2,0,2,4),
                       colors=c(colorh[1],
                                colorh[64],
                                "white",
                                colorh[192],
                                colorh[256])),
        heatmap_legend_param = list(border = "black",
                                    legend_direction = "vertical"),
        clustering_method_rows =  "ward.D2",
        clustering_method_columns =  "ward.D2",
        clustering_distance_rows = "spearman",
        clustering_distance_columns = "spearman",
        column_title = NULL,
        row_title = NULL)

### Figure 4D -- circos plot feature similarity -------
# Extrat  correlations
cutoff <- 0.8 # cutoff for pairwise associations
cor_mat <- circosPlot(res_diablo,
                      cutoff=cutoff,
                      comp = 1)
circos.clear()
cor_mat <- ifelse(abs(as.data.frame(cor_mat))>cutoff,cor_mat,NA)
cor_dat <- as.data.frame(cor_mat,check.names=F) %>%
  rownames_to_column("row") %>%
  gather(col,rho,-row) %>%
  filter(rho!="NA" & row != col)

# Set pairs and corr. table
cor_dat$feature_A <- ifelse(grepl("miR",cor_dat$row),"miRNA","Pathway")
cor_dat$feature_A <- ifelse(grepl("let",cor_dat$row),"miRNA",cor_dat$feature_A)
cor_dat$feature_B <- ifelse(grepl("miR",cor_dat$col),"miRNA","Pathway")
cor_dat$feature_B <- ifelse(grepl("let",cor_dat$col),"miRNA",cor_dat$feature_B)
cor_dat$Pair <- paste0(cor_dat$row,"_",cor_dat$col)
cor_dat <- cor_dat[!duplicated(cor_dat[,"rho"]),] %>% filter(feature_A != feature_B)
cor_dat <- cor_dat[,c(6,1,2,3)]

# Define circos plot parameters
sectors <- unique(c(cor_dat$row, cor_dat$col))
sector_type <- ifelse(grepl("miR",sectors),"miRNA","Pathway")
sector_type <- ifelse(grepl("let",sectors),"miRNA",sector_type)
sector_type <- factor(sector_type, levels = rev(c("miRNA", "Pathway")))
sectors     <- sectors[order(sector_type, sectors)]
sector_type <- sector_type[order(sector_type, sectors)]
group <- setNames(as.character(sector_type), sectors)
width <- abs(cor_dat$rho)>0.85

# Color palette
col_feat <- c(miRNA = "steelblue", Pathway = "purple2")
grid_col <- setNames(col_feat[as.character(sector_type)], sectors)
colorh <- rev(colorRampPalette(RColorBrewer::brewer.pal(11,"BrBG"))(256))
col_fun <- colorRamp2(range(abs(cor_dat$rho)), c(colorh[155], colorh[256]))

# Circos plot
chordDiagram(data.frame(from = cor_dat$row,
                        to   = cor_dat$col,
                        w    = abs(cor_dat$rho)),
             col=col_fun,
             group = group,
             grid.col = grid_col,
             big.gap = 10,
             small.gap = 1,
             transparency = 0,
             link.lwd = ifelse(width, 1.75, 0.5),            
             link.border = ifelse(width, "black", NA),     
             link.zindex = rank(abs(cor_dat$rho)),  
             order = sectors,
             annotationTrack = "grid",
             preAllocateTracks = list(track.height = max(strwidth(unlist(dimnames(cor_dat))))))

circos.track(track.index = 1, panel.fun = function(x, y) {
  circos.text(CELL_META$xcenter, CELL_META$ylim[1], CELL_META$sector.index,cex = 0.55,facing = "clockwise", niceFacing = TRUE, adj = c(0, 0.5))
}, bg.border = NA)

# Add legend
lg_cor  <- Legend(title = "Similarity score", col_fun = col_fun,
                  at = c(0.8, 0.9), direction = "horizontal")
lg_feat <- Legend(title = "Feature", labels = names(col_feat),
                  legend_gp = gpar(fill = col_feat))
draw(packLegend(lg_cor, lg_feat, direction = "horizontal"),
     x = unit(1, "npc") - unit(5, "mm"), y = unit(5, "mm"),
     just = c("right", "bottom"))
circos.clear()


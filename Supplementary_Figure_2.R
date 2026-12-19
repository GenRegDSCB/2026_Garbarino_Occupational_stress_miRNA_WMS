### Supplementary Figure 2 results ----
path <- dirname(rstudioapi::getSourceEditorContext()$path)
setwd(path)


### Figure S2B -- Bar plot TaxSEA ----
library(TaxSEA)
library(bugsigdbr)
library(tidyverse)

# Import
da <- read.delim("0_SIAMCAT_results_Genus.txt")
bsdb <- importBugSigDB()

# Filter
da <- da %>% filter(Taxa == "Species")

# Set taxonomic level
da$ID <- gsub("\\ .*", "", da$ID)

# Extract FC
FC <- da$fc
names(FC) <- da$ID

# Perform TAXSea analysis
res <- TaxSEA(taxon_ranks = FC)

# Extract results
metabolites <- res$Metabolite_producers
disease <- res$Health_associations
bsdb <- res$BugSigDB
gutbrain <- res$Gut_Brain_Modules_VallesColomer2019
phis <- res$BacDive_bacterial_physiology

# Merge
metabolites$Class <- "Metabolites"
phis$Class <- "Physiology"
metabolites <-  head(metabolites,n=10)
phis <- head(phis,n=10)
merged <- rbind(metabolites,phis)

# Plot
ggplot(merged, aes(y=-log10(PValue),x=reorder(taxonSetName,PValue),fill=Class))+
  geom_bar(position = "dodge",stat = "identity")+
  geom_hline(yintercept = -log10(0.05),linetype="dashed")+
  scale_fill_manual("Set",values = c("Metabolites"="brown","Physiology"="forestgreen"))+
  theme_bw()+
  theme(axis.text.x = element_text(angle=45,hjust=1))+
  labs(y=expression("-log"[10]*"(pvalue)"), x="")

# Save
write.table(merged, "1.2_Table_TaxSEA.txt",sep = "\t",quote = F, row.names = F)


### Figure S2C -- Heat map altered SGBs ----
library("ComplexHeatmap")
library("circlize")
library("RColorBrewer")

# Import
sgb_countdata <- read.delim("0_Input_Metagenomic_SGB.txt", row.names=1, check.names = F)
data <- read.delim("2_SIAMCAT_results_summary.txt") %>% 
  filter(Level == "SGB")
phenoData <-read.delim("0_Input_Metadata.txt", check.names = F) %>% 
  filter(ToexcludeM != "Yes") %>%
  column_to_rownames(var = "ID")

# Check order
sgb_countdata <- sgb_countdata[,row.names(phenoData)]
phenoData <- phenoData[names(sgb_countdata),]

# Set levels
phenoData$Stress_class <- factor(phenoData$Stress_class, levels = c("Low","Intermediate","High"))

# Filter
da <- data %>% filter(p.val <0.05)
tofilter <- unique(da$ID)
sgb_countdata <- sgb_countdata[tofilter,]
data <- data  %>% filter(ID %in% row.names(sgb_countdata))

# Color palette
colorh <-rev(colorRampPalette(brewer.pal(11,"BrBG"))(256))
col_fc <-rev(colorRampPalette(brewer.pal(11,"RdBu"))(256))

colclass <- c("Low"="#FEB24C", "Intermediate"="#F03B20", "High"="darkred")

### Z-score heatmap
# Z-score
sgb_scale <- t(scale(log10(t(sgb_countdata+1))))

# Heatmap annotation
column_ha <- HeatmapAnnotation(SR_category = phenoData$Stress_class,
                               col = list(SR_category = colclass),
                               border = TRUE,
                               simple_anno_size = unit(0.3, "cm"),
                               annotation_name_gp = gpar(fontsize =9),
                               annotation_legend_param = list(border="black")
)

# Heatmap
hz <- Heatmap(sgb_scale,
              top_annotation = column_ha,
              row_names_gp = gpar(fontsize = 4,fontface="italic"),
              column_names_gp = gpar(fontsize = 2),
              cluster_columns = T,
              cluster_rows = F,
              name = "Z-score",
              border = "black",
              column_names_rot = 45,
              col=colorRamp2(breaks=c(-2,-1,0,1,2), colors=c(colorh[1], colorh[64], "white", colorh[192], colorh[255])), 
              heatmap_legend_param = list(border = "black"),
              width = 50,
              clustering_method_rows = "ward.D2",
              clustering_method_columns = "ward.D2",
              clustering_distance_rows = "spearman",
              clustering_distance_columns = "spearman"
)

### log2FC heatmap
# Extract log2FC
log2FC <- data[,c(1,2,11)] %>%
  filter(ID %in% unique(tofilter)) %>%
  pivot_wider(values_from = fc,names_from = Test) %>%
  column_to_rownames(var="ID") %>% 
  as.matrix()

# Extract pvalues
pval <- data[,c(1,3,11)] %>%
  filter(ID %in% unique(tofilter) ) %>%
  pivot_wider(values_from = p.val,names_from = Test) %>%
  column_to_rownames(var="ID") %>%
  as.matrix()

# Heatmap
hfc <- Heatmap(log2FC,
               row_names_gp = gpar(fontsize = 4,fontface="italic"),
               column_names_gp = gpar(fontsize = 6 ),
               cluster_columns = F,
               cluster_rows = T,
               name = "log2FC",
               width = 10,
               border = "black",
               column_names_rot = 45,
               col=colorRamp2(breaks=c(-2,-1,0,1,2), colors=c(col_fc[1], col_fc[64], "white", col_fc[192], col_fc[255])),
               heatmap_legend_param = list(border = "black"),
               clustering_method_rows = "ward.D2",
               clustering_method_columns = "ward.D2",
               clustering_distance_columns = "spearman",
               clustering_distance_rows = "spearman",
               cell_fun = function(j,i,x,y,w,h,fill) {
                 if(pval[i, j] < 0.001) {
                   grid.text("***", x, y, vjust = 0.75)
                 } else if(pval[i, j] < 0.01) {
                   grid.text("**", x, y, vjust = 0.75)
                 } else if(pval[i, j] < 0.05) {
                   grid.text("*", x, y, vjust = 0.75)
                 }})

# Extract row order
ro <- row.names(log2FC)[row_order(hfc)]

# Merge heatmaps
draw(hfc+hz)





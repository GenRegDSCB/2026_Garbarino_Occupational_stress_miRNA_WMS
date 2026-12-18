### Figure 1 results ----

### DESeq2 analyisis ----
library("DESeq2")
library("dplyr")

path <- dirname(rstudioapi::getSourceEditorContext()$path)
setwd(path)

# Table containing the count data
cdata <- "0_Table_miRNAs.txt"

# Table containing the covariates
pdata <- "0_Table_Metadata.txt"

#### Read the input files
countData <- read.delim(cdata, row.names=1, check.names=FALSE)
phenoData <- read.delim(pdata, row.names=1, check.names=FALSE)

# Identifier of the reference covariate
refcov <- "Stress_class"

# List of covariate to add to the LRT model
covtomodel <- c("Age", "Pool")

# Definition of the models
fullmodel <- formula(paste("~", paste(refcov, paste(covtomodel, collapse = "+"), sep="+")))
reducedmodel <- formula(paste("~", paste(covtomodel,covtomodel2, collapse="+")))

#### Count pre-processing
phenoData <- subset(phenoData, phenoData$Toexclude == "No")
phenoData <- subset(phenoData, phenoData$ID != "184")
phenoData <- subset(phenoData, phenoData$ID != "114")

countData <- countData[, row.names(phenoData)]

#### Identification of the levels of the reference covariate
cov_class <- levels(as.factor(phenoData[,refcov]))

# Creation of a DESeq2 object
dds <- DESeqDataSetFromMatrix(countData = countData, colData = phenoData, design= fullmodel)

# DESeq2 analysis
dds <- DESeq(dds, betaPrior=FALSE, test = "LRT", full= fullmodel, 
             reduced= reducedmodel)

# Count normalization
norm_counts <- counts(dds, normalized=T)

write.table(round(norm_counts, 3), "0_Table_Read_count_miRNAs.txt_DESeq2_Normalized.tsv", sep="\t", quote=F)

# Computation of the average and the median number of reads in each sample class
medt <- matrix(NA, ncol=length(cov_class), nrow=nrow(norm_counts)) 

avgt <- matrix(NA, ncol=length(cov_class), nrow=nrow(norm_counts))
 
colnames(medt) <- cov_class
colnames(avgt) <- cov_class
 
for(i in 1:length(cov_class)){
   
   subp <- subset(phenoData, phenoData[,refcov] == cov_class[i])
   subc <- norm_counts[,which(colnames(norm_counts) %in% rownames(subp))]
   
   medt[,i] <- rowMedians(subc)
   avgt[,i] <- rowMeans(subc)
   
   colnames(medt)[i] <- paste0("Median ", cov_class[i])
   colnames(avgt)[i] <- paste0("Average ", cov_class[i])
   
 }
 
 out <- cbind(medt, avgt)
 row.names(out) <- rownames(norm_counts)
 
# Write the table reporting the average and the median read counts
write.table(data.frame("ID"=rownames(out), out), paste0(cdata, "_Median_Average.tsv"), sep="\t", quote=FALSE, row.names=F)

#### Definition of all possible combinations of the reference covariate levels
comparisons <- combn(cov_class, m=2)

#### The analysis is cycled on each pair of the reference covariate levels
for(i in 1:ncol(comparisons)){

  cov1 = comparisons[1,i]
  cov2 = comparisons[2,i]
  
  # Data subsetting
  subp <- subset(phenoData, phenoData[refcov] == cov1 | phenoData[refcov] == cov2)
  subc <- countData[,which(names(countData) %in% rownames(subp))]

  #### Creation of a DESeq objects for LRT
  dds.sub <- DESeq(dds, betaPrior=FALSE, test = "LRT", full=fullmodel, reduced=reducedmodel)
  
  dds.sub <- DESeq(dds.sub)
  
  ### DE analysis
  res_sub <- results(dds.sub, contrast=c(refcov, cov1, cov2), cooksCutoff=FALSE)
  
  write.table(data.frame("ID"= rownames(res_sub), res_sub), file=paste("DE_results_", cov1, "_vs_", cov2, ".tsv", sep=""), sep="\t", quote=FALSE, row.names=F)

}

### Figure 1B -- Heatmap log2FC -------
library("dplyr")
library("ComplexHeatmap")
library("circlize")

a <- read.delim("0_Input_DE_miRNAs.txt", row.names=1, check.names = F)

colorh<-rev(colorRampPalette(RColorBrewer::brewer.pal(11,"RdBu"))(256))


Heatmap(a,
        row_names_gp = gpar(fontsize = 7),
        column_names_gp = gpar(fontsize = 7),
        column_title_gp = gpar(fontsize = 8),
        cluster_columns = F,
        cluster_rows = T,
        name = "log2FC",
        border = "black",
        column_names_rot = 45,
        col=colorRamp2(breaks=c(-4,-2,0,2,4), 
                       colors=c(colorh[1], colorh[64], "white", colorh[192], colorh[256])),
        heatmap_legend_param = list(border = "black"),
        clustering_method_rows = "ward.D2",
        clustering_method_columns = "ward.D2",
        clustering_distance_columns =  "euclidean", 
        clustering_distance_rows =  "euclidean",
        cell_fun = function(j,i,x,y,w,h,fill) {
          if(b[i, j] < 0.001) {
            grid.text("***", x, y, vjust = 0.75)
          } else if(b[i, j] < 0.01) {
            grid.text("**", x, y, vjust = 0.75)
          } else if(b[i, j] < 0.05) {
            grid.text("*", x, y, vjust = 0.75)
          }})

### Figure 1C -- Heatmap log2FC -------
library("ComplexHeatmap")
library("circlize")
library("RColorBrewer")

# Table containing the count data
cdata <- "0_Input_miRNAs.txt_DESeq2_Normalized.tsv"

# Table containing the covariates
pdata <- "0_Input_Metadata.txt"

#### Read the input files
countData <- read.delim(cdata, row.names=1, check.names=FALSE)
phenoData <- read.delim(pdata, check.names=FALSE)

DE <- read.delim("0_Input_DE_miRNAs.txt", check.names=F)

phenoData <- subset(phenoData, phenoData$Toexclude == "No")
phenoData <- subset(phenoData, phenoData$ID != "184")
phenoData <- subset(phenoData, phenoData$ID != "114")

phenoData$Stress_class <- factor(phenoData$Stress_class, levels=c("Low", "Intermediate", "High"))

countData <- countData[DE$ID, as.character(phenoData$ID)]

colorh<-rev(colorRampPalette(brewer.pal(11,"RdBu"))(256))

class.c<-colorRampPalette(RColorBrewer::brewer.pal(9,"YlOrRd"))(9)

class <- c("High"=class.c[8], "Intermediate"=class.c[6], "Low"=class.c[4])

expression <- scale(t(log10(countData+1)))

column_ha = HeatmapAnnotation(Class=phenoData$Stress_class,
                              col = list(Class = class),
                              border = TRUE,
                              simple_anno_size = unit(0.3, "cm"),
                              annotation_name_gp = gpar(fontsize =5),
                              annotation_legend_param = list(border="black"))

Heatmap(t(expression),
        col=colorh,
        top_annotation = column_ha,
        row_names_gp = gpar(fontsize = 6),
        column_names_gp = gpar(fontsize = 2),
        cluster_columns = T,
        cluster_rows = T,
        name = "Z-score",
        border = "black",
        column_names_rot = 45,
        col=colorRamp2(breaks=c(-4,-2,0,2,4), colors=c(colorh[1], colorh[64], "white", colorh[192], colorh[255])),
        clustering_method_rows = "ward.D2",
        clustering_method_columns = "ward.D2",
        clustering_distance_columns = "spearman",
        clustering_distance_rows = "spearman"
)

### Figure 1C GLM -------
# Import
countData <- read.delim("0_Input_miRNAs.txt_DESeq2_Normalized.tsv", row.names = 1,check.names = F)
DE <- read.delim("0_Table_DE_miRNA.tsv", check.names=F)

# Filter
countData <- countData[DE$ID,row.names(phenoData)]
row.names(countData) <- gsub(":Novel","",row.names(countData))

# Set data
data <- data.frame(phenoData, t(countData),check.names = F)

# General variables
feature <- unique(DE$ID)

# Result tables
res_JS <- data.frame(miRNA = row.names(countData),
                     Estimate = NA,
                     pvalue = NA)
row.names(res_JS) <- row.names(countData)

res_eri <- data.frame(miRNA = row.names(countData),
                      Estimate = NA,
                      pvalue = NA)
row.names(res_eri) <- row.names(countData)

res_rank <- data.frame(miRNA = row.names(countData),
                       Estimate = NA,
                       pvalue = NA)
row.names(res_rank) <- row.names(countData)

# Cycle for each feature
for (feat in feature) {
  
  # Subset
  temp <- data[,c("Age","Pool","JS","ERI","OSP",feat)]
  names(temp) <- c("Age","Pool","JS","ERI","Rank","feat")
  
  # GLM
  g_JS <- glm(log10(feat+1) ~ JS+Age+Pool,data=temp,na.action = "na.omit")
  g_eri <- glm(log10(feat+1) ~ ERI+Age+Pool,data=temp,na.action = "na.omit")
  g_rank <- glm(log10(feat+1) ~ Rank+Age+Pool,data=temp,na.action = "na.omit")
  
  # Add results
  res_JS[feat,"Estimate"] <- coef(summary(g_JS))[2,"Estimate"]
  res_JS[feat,"pvalue"] <- coef(summary(g_JS))[2,"Pr(>|t|)"]
  res_JS$Score <- "JS"
  
  res_eri[feat,"Estimate"] <- coef(summary(g_eri))[2,"Estimate"]
  res_eri[feat,"pvalue"] <- coef(summary(g_eri))[2,"Pr(>|t|)"]
  res_eri$Score <- "ERI"
  
  res_rank[feat,"Estimate"] <- coef(summary(g_rank))[2,"Estimate"]
  res_rank[feat,"pvalue"] <- coef(summary(g_rank))[2,"Pr(>|t|)"]
  res_rank$Score <- "OSP rank"
}

# Merge results
res <- rbind(res_JS,res_eri,res_rank)

# Adjust p-value
res <- res %>% 
  group_by(Score) %>% 
  mutate(padj = p.adjust(pvalue,method = "BH")) %>%
  relocate(padj, .after="pvalue")

res$Estimate <- ifelse(res$Score == "OSP rank",res$Estimate*100,res$Estimate)

# Save
write.table(res, "1.1_Table_GLM_DE_OSP.txt",sep = "\t",quote = F, row.names = F)

## Heatmap
# Set tables
coefficient <- res[, c("miRNA", "Score", "Estimate")]
pval <- res[, c("miRNA", "Score", "pvalue")]
coefficient_spread <- spread(coefficient, miRNA, Estimate)
pval_spread <- spread(pval, miRNA, "pvalue")
pval_spread <- column_to_rownames(pval_spread, var="Score")
coefficient_spread <- column_to_rownames(coefficient_spread, var="Score")
pval_spread <- t(pval_spread)
coefficient_spread <- t(coefficient_spread)
coefficient_spread <- coefficient_spread[feature,]
pval_spread <- pval_spread[feature,]

# Plot
colorh <-rev(colorRampPalette(RColorBrewer::brewer.pal(11,"BrBG"))(256))
Heatmap(coefficient_spread,
        row_names_gp = gpar(fontsize = 8),
        column_names_gp = gpar(fontsize = 8),
        column_title_gp = gpar(fontsize = 8),
        cluster_columns = F,
        cluster_rows = F,
        name = "Estimate",
        border = "black",
        column_names_rot = 45,
        col=colorRamp2(breaks=c(-0.5,-0.25,0,0.25,0.5), 
                       colors=c(colorh[1], colorh[64], "white", colorh[192], colorh[256])),
        heatmap_legend_param = list(border = "black"),
        clustering_method_rows = "ward.D2",
        clustering_method_columns = "ward.D2",
        clustering_distance_columns =  "spearman", 
        clustering_distance_rows =  "spearman",
        cell_fun = function(j,i,x,y,w,h,fill) {
          if(pval_spread[i, j] < 0.001) {
            grid.text("***", x, y, vjust = 0.75)
          } else if(pval_spread[i, j] < 0.01) {
            grid.text("**", x, y, vjust = 0.75)
          } else if(pval_spread[i, j] < 0.05) {
            grid.text("*", x, y, vjust = 0.75)
          }}
)


### Figure 1D Boxplot example DE miRNAs -------
library("ggpubr")

countData <- read.delim("0_Table_miRNAs.txt_DESeq2_Normalized.tsv", row.names=1, check.names = F)

phenoData <- read.delim("0_Table_Metadata.txt", row.names=1, check.names=FALSE)

phenoData <- dplyr::filter(phenoData, Toexclude=="No")

phenoData <- column_to_rownames(phenoData, "ID")

miRNA <- c("hsa-miR-10400-5p", "hsa-miR-203a-3p", "hsa-miR-27a-3p", "hsa-miR-21-5p")

countData <- countData[,row.names(phenoData)]

dat <- data.frame(t(countData[miRNA,]), Class=phenoData$Stress_class, check.names=F)

class.c<-colorRampPalette(RColorBrewer::brewer.pal(9,"YlOrRd"))(9)

class <- c("High"=class.c[8], "Intermediate"=class.c[6], "Low"=class.c[4])

dat <- gather(dat, miRNA, Level, -Class)

dat$Class <- factor(dat$Class, levels=c("Low", "Intermediate", "High"))

ggplot(dat, aes(x=Class, y=log10(Level+1), col=Class))+
  geom_boxplot(width=0.5, outlier.alpha = 0)+
  geom_jitter(width=0.15, size=0.5, alpha=0.4)+
  theme_bw()+
  geom_pwc(label.size=2)+
  scale_color_manual(values = class)+
  facet_grid(rows=vars(miRNA))+
  labs(x="OSP quartiles", y="log10(miRNA level)", col="OSP quartiles")+
  theme(text = element_text(size = 8))
### Supplementary Figure 1 results ----

### PCA ----
cdata <- "0_Table_miRNAs.txt_DESeq2_Normalized.tsv"
pdata <- "0_Table_Metadata.txt"

countData <- read.delim(cdata, row.names=1, check.names=FALSE)
phenoData <- read.delim(pdata, row.names=1, check.names=FALSE)

#### Count pre-processing
phenoData <- subset(phenoData, phenoData$ID != "184")
phenoData <- subset(phenoData, phenoData$ID != "114")
countData <- countData[, row.names(phenoData)]

cdatat <- data.frame(t(countData), check.names = F)

cdata.pca<-prcomp(log(cdatat+0.1,2), center=T, scale=T)

dat <- data.frame(cbind(phenoData, cdatat, ID=row.names(phenoData)), check.names=F)

phenoData$Stress_class <- factor(phenoData$Stress_class, levels=c("Low", "Intermediate", "High"))

colorh<-colorRampPalette(RColorBrewer::brewer.pal(9,"YlOrRd"))(9)[c(8,6,4)]

autoplot(cdata.pca, data = dat, colour = "Stress_class", size=2, alpha=2, label=T, label.vjust=2, label.size=2) + 
  theme_bw()+
  theme(legend.position="right")+labs(col="Stress level")+
  scale_color_manual(values=colorh)
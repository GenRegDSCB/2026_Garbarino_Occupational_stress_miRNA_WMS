### Figure 3 results ----
library("tidyverse")
library("RColorBrewer")
library("vegan")
library("ComplexHeatmap")
library("ggpubr")
library("circlize")
library("caret")
library("cowplot")
library("Hmisc")
library("MLP")

path <- dirname(rstudioapi::getSourceEditorContext()$path)
setwd(path)


### Figure 3A -- Box plot microbial richness  -----
### Alpha diversity
# Import
WMS <- read.delim("0_Relative_abundance_metaphlan_4_vJun23_q0.1.tsv",row.names = 1,check.names = F)
SGB <- read.delim("0_Input_Metagenomic_SGB.txt",row.names = 1, check.names = F)
phenoData <- read.delim("0_Input_Metadata.txt",  check.names = F)
oral <- read.delim("0_Input_oral_species.txt")
species <- read.delim("0_Relative_abundance_metaphlan_4_vJun23_q0.1.tsv", row.names = 1, check.names = F, strip.white = T)

# Filter &sample check
phenoData <- phenoData %>% 
  filter(Toexclude != "Yes") %>%
  column_to_rownames(var = "ID")

species <- species[,row.names(phenoData)]
SGB <- SGB[,row.names(phenoData)]
WMS <- WMS[,row.names(phenoData)]

# Order relative abundance as sample data
SGB_oral <- SGB[oral$SGB,]
SGB_oral <- na.omit(SGB_oral)
SGB_oral <- as.data.frame(t(SGB_oral))
rm(oral)

# Compute microbial load
species <- species[grep("s__", row.names(species)),]
species <- species[grep("t__", row.names(species), invert=T),]
species <- data.frame(t(species),check.names = F,check.rows = F)
ml <- MLP(species,
          profiler = "metaphlan4.mpa_vJun23_CHOCOPhlAnSGB_202403",
          output = "load")

# Compute Firmicutes/Bacteroides ratio
phyla <- WMS %>% rownames_to_column(var="ID")
phyla <- phyla[grep("p__", phyla$ID),]
phyla <- phyla[!grepl("\\|c__", phyla$ID), ] 
phyla$ID <- sub(".*p__","",phyla$ID)
phyla <- phyla %>% filter(ID %in% c("Firmicutes","Bacteroidota"))
row.names(phyla) <- NULL
phyla <- data.frame(t(column_to_rownames(phyla, var="ID")))
FBR <- phyla %>%
  rownames_to_column(var="ID") %>%
  group_by(ID) %>%
  summarise(FB_ratio = Firmicutes/Bacteroidota) %>%
  column_to_rownames(var="ID")

FBR <- as.data.frame(FBR[row.names(phenoData),])

# Creation of the output table
output <- dplyr::select(phenoData, c(Stress_class,Age,BMI))

# Extract diversity metrics
output$Richness <- colSums(SGB>0)
output$Diversity_Inverse_Simpson <- diversity(SGB, MARGIN = 2, index = "invsimpson")
output$Diversity_Shannon <- diversity(SGB, MARGIN = 2, index = "shannon")
output$Evenness_Simpson <- diversity(SGB, MARGIN = 2, index = "shannon") / log(output$Richness)
output$Oral_abundance <- rowSums(SGB_oral)
output$Oral_richness <- rowSums(SGB_oral>0)
output$FBR <- FBR$`FBR[row.names(phenoData), ]`
output$Microbial_load <- ml$load
output <- tibble::rownames_to_column(output, "ID")

# Write of the output
write.table(output, "1.2_Table_WMS_diversity.tsv", quote=F, sep="\t", row.names=F)

# Levels
resg <- output[-1] %>% gather(Metric, Level, -c(Stress_class,Age,BMI))
resg <- resg %>%
  filter(Metric %in% c("Richness","Diversity_Shannon","Diversity_Inverse_Simpson","Evenness_Simpson")) %>%
  mutate(
    Metric = case_when(
      Metric == "Richness" ~ "Richness",
      Metric == "Diversity_Shannon" ~ "Shannon",
      Metric == "Diversity_Inverse_Simpson" ~ "Inv. Simpson",
      Metric == "Evenness_Simpson" ~ "Evenness"))
resg$Metric <- factor(resg$Metric, levels=c("Richness", "Shannon", "Inv. Simpson", "Evenness"))
resg$Stress_class <- factor(resg$Stress_class, levels=c("Low","Intermediate","High"))

# Plot
colclass <- c("orange2", "#F03B20", "darkred")

resg %>% 
  ggplot(aes(x = Stress_class, y = log10(Level), col = Stress_class)) +
  geom_boxplot(width=0.4, outlier.alpha = 0) +
  geom_jitter(width = 0.1, alpha = 0.4, size=0.9) +
  scale_color_manual("OSP quartiles",values = colclass) +
  facet_wrap(~Metric, nrow=1, scale="free_y")+
  geom_pwc(method = "wilcox_test", hide.ns = F, size = 0.1, label = "p.signif") +
  ylab(expression("log"[10]*"(Metric levels)")) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1))

# Significant
resg %>% 
  filter(Class != "Intermediate") %>%
  group_by(Metric) %>%
  do(w = wilcox.test(Level~Class,data=.)) %>%
  summarise(Metric = Metric,Wilcox = w$p.value)

# Save diversity table
res$Subject <- row.names(phenoData)
res <- res %>% relocate(Subject, .before = Stress_class)
write.table(res, "1_Table_Diversity_SGB.tsv", sep="\t", quote=F)


### Figure 3B -- Beta diversity ------
sgb_nzv <- nearZeroVar(t(SGB))
sgb_filtered <- SGB[-sgb_nzv, ]
beta_dist <- vegdist(t(sgb_filtered), method = "bray")

mds <- metaMDS(beta_dist)
mds_data <- as.data.frame(mds$points)
mds_data$SampleID <- rownames(mds_data)
mds_data <- cbind(mds_data, res)

ggplot(mds_data, aes(x = MDS1, y = MDS2, color = Stress_class)) +
  geom_point(cex=2)+
  labs(color="OSP quartiles")+
  stat_ellipse(aes(group=Stress_class))+
  theme_test()+
  scale_color_manual(values=rev(colclass))

# Permanova
y_permanova <- adonis2(beta_dist ~ Stress_class,
                       data= phenoData, permutations=999,
                       method="bray",
                       parallel=4)


### Figure 3C -- Box plot Lachnospiraceae unclassified levels ----
# Import
WMS <- read.delim("0_Relative_abundance_metaphlan_4_vJun23_q0.1.tsv", row.names=1, check.names = F)
phenoData <- read.delim("0_Input_Metadata.txt", check.names = F) %>% 
  filter(ToexcludeM != "Yes") %>%
  column_to_rownames(var = "ID")

# Convert to rel. abundance
WMS <- WMS/100

# Check
WMS <- WMS[,row.names(phenoData)]
phenoData <- phenoData[names(WMS),]

# Extract SGB
temp <- WMS[grep("s__", row.names(WMS)),]
WMS <- temp[grep("t__", row.names(temp), invert=F),]
row.names(WMS) <- str_extract(row.names(WMS), 's__.*$')
row.names(WMS) <- sub("t__", "", row.names(WMS))
row.names(WMS) <- sub("s__", "", row.names(WMS))

# Extract Species
WMS <- WMS[grepl("s__", row.names(WMS)) & !grepl("t__", row.names(WMS)), ]
row.names(WMS) <- str_extract(row.names(WMS), "s__.*$")
row.names(WMS) <- sub("s__", "", row.names(WMS))

# Extract Genus
WMS <- WMS[grepl("g__", row.names(WMS)) & !grepl("s__", row.names(WMS)), ]
row.names(WMS) <- str_extract(row.names(WMS), "g__.*$")
row.names(WMS) <- sub("g__", "", row.names(WMS))

# Filter
WMS_nzv <- WMS[rowSums(WMS)>0, ]
tofilt <- nearZeroVar(t(WMS_nzv))
WMS_nzv <- WMS_nzv[-tofilt, ]

comparison <- matrix(c("High", "Low",
                       "Intermediate", "Low",
                       "High","Intermediate"), 
                     ncol=2, byrow = T)

# SIAMCAT analysis on multiple comparisons
reslist <- list()

for(i in 1:nrow(comparison)){
  
  case <- comparison[i,1]
  control <- comparison[i,2]
  
  id <- paste0(case, "_vs_", control)
  
  # Label creation
  label.phenoData <- create.label(meta = phenoData,
                                  label = "Stress_class",
                                  case =  case,
                                  control = control)
  
  # Create Siamcat Object
  sc.obj <- siamcat(feat = WMS_nzv,
                    label = label.phenoData,
                    meta = phenoData)
  
  # Filtering
  sc.obj <- filter.features(sc.obj,
                            filter.method = 'abundance',
                            cutoff = 0)
  
  # Association test
  sc.obj <- check.associations(
    sc.obj,
    test = "lm",
    formula = "feat~label+(Age+PoolM)",
    alpha = 0.1, 
    mult.corr = "BH")
  
  association.table <- sc.obj@associations$assoc.results %>% 
    tibble::rownames_to_column("ID") %>% 
    tibble::as_tibble() %>% 
    dplyr::mutate(Test = paste0(case, "_vs_", control))
  
  association.plot(sc.obj,
                   sort.by = "fc",
                   fn.plot = paste0("Metagenome_SIAMCAT_", case, "_vs_", control, ".pdf"),
                   max.show = 30,
                   panels = c("fc", "prevalence"))
  
  reslist[[id]] <- association.table
}

# Join files
df <- Reduce(rbind, reslist)

# Summary
genus <- read.delim("0_SIAMCAT_results_Genus.txt")
species <- read.delim("0_SIAMCAT_results_Species.txt")
sgb <- read.delim("0_SIAMCAT_results_SGB.txt")

genus_fc <- genus[,c(1,2,11)] %>% pivot_wider(names_from = Test, values_from = fc)
genus_p <-  genus[,c(1,3,11)] %>% pivot_wider(names_from = Test, values_from = p.val)
genus_padj <-   genus[,c(1,10,11)] %>% pivot_wider(names_from = Test, values_from = p.adj)
genus_pr <-   genus[,c(1,7,11)] %>% pivot_wider(names_from = Test, values_from = pr.shift)
summary_genus <- cbind(genus_fc,genus_p[-1],genus_padj[-1],genus_pr[-1])

species_fc <- species[,c(1,2,11)] %>% pivot_wider(names_from = Test, values_from = fc)
species_p <-  species[,c(1,3,11)] %>% pivot_wider(names_from = Test, values_from = p.val)
species_padj <-   species[,c(1,10,11)] %>% pivot_wider(names_from = Test, values_from = p.adj)
species_pr <-   species[,c(1,7,11)] %>% pivot_wider(names_from = Test, values_from = pr.shift)
summary_species <- cbind(species_fc,species_p[-1],species_padj[-1],species_pr[-1])

sgb_fc <- sgb[,c(1,2,11)] %>% pivot_wider(names_from = Test, values_from = fc)
sgb_p <-  sgb[,c(1,3,11)] %>% pivot_wider(names_from = Test, values_from = p.val)
sgb_padj <-   sgb[,c(1,10,11)] %>% pivot_wider(names_from = Test, values_from = p.adj)
sgb_pr <-   sgb[,c(1,7,11)] %>% pivot_wider(names_from = Test, values_from = pr.shift)
summary_sgb <- cbind(sgb_fc,sgb_p[-1],sgb_padj[-1],sgb_pr[-1])

genus$Level <- "Genus"
species$Level <- "Species"
sgb$Level <- "SGB"

summary <- rbind(genus,species,sgb)

write.table(summary_genus,"~/Desktop/genus.txt",row.names = F, sep="\t",quote = F)
write.table(summary_species,"~/Desktop/species.txt",row.names = F, sep="\t",quote = F)
write.table(summary_sgb,"~/Desktop/sgb.txt",row.names = F, sep="\t",quote = F)
write.table(summary,"2_SIAMCAT_results_summary.txt",row.names = F, sep="\t",quote = F)


WMS <- read.delim("0_Relative_abundance_metaphlan_4_vJun23_q0.1.tsv",row.names = 1,check.names = F)
phenoData <- read.delim("0_Input_Metadata.txt",  check.names = F)

# Filter &sample check
phenoData <- phenoData %>% 
  filter(Toexclude != "Yes") %>%
  column_to_rownames(var = "ID")
WMS <- WMS[,row.names(phenoData)]

# Setting
data <- data.frame(phenoData, t(WMS),check.names = F)  
data$Stress_class <- factor(data$Stress_class, levels= c("Low","Intermediate","High"))

class.c <- colorRampPalette(RColorBrewer::brewer.pal(9,"YlOrRd"))(9)
col_stress <- c("High"=class.c[8], "Intermediate"=class.c[6], "Low"=class.c[4])

# Plot
ggplot(temp, aes(x=Stress_class,y=data$`k__Bacteria|p__Firmicutes|c__Clostridia|o__Eubacteriales|f__Lachnospiraceae|g__Lachnospiraceae_unclassified|s__Lachnospiraceae_unclassified_SGB3810`,col=Stress_class))+
    geom_boxplot(outliers = F)+
    geom_jitter(width=0.2,alpha=0.4)+
    scale_color_manual("OSP quartiles",values = col_stress)+
    geom_pwc(method = "wilcox.test",label = "p.signif",hide.ns = T, tip.length = 0)+
    theme_bw()+
    theme(axis.text.x = element_text(angle=45,hjust=1))+
    labs(x="OSP quartiles",y=paste0(i,"levels"))


### Figure 3D -- Box plot example DA SGBs ----
# Import
da <- read.delim("2_SIAMCAT_results_summary.txt")
da <- da %>% 
  filter(Level == "SGB" & p.val <0.05 & Test == "High_vs_Low")

# Extract taxa and setting
temp <- WMS[grep("s__", row.names(WMS)),]
WMS <- temp[grep("t__", row.names(temp), invert=F),]
row.names(WMS) <- str_extract(row.names(WMS), 's__.*$')
row.names(WMS) <- sub("t__", "", row.names(WMS))
row.names(WMS) <- sub("s__", "", row.names(WMS))
WMS <- WMS[,row.names(phenoData)]

# Setting
WMS <- WMS[da$ID,]
data <- data.frame(phenoData, t(na.omit(WMS)),check.names = F)  
data$Stress_class <- factor(data$Stress_class, levels= c("Low","Intermediate","High"))

class.c <- colorRampPalette(RColorBrewer::brewer.pal(9,"YlOrRd"))(9)
col_stress <- c("High"=class.c[8], "Intermediate"=class.c[6], "Low"=class.c[4])

# Plot
d <- "Actinomyces_naeslundii|SGB15888" # down
u <- "Prevotella_baroniae|SGB1533" # up
ids <- c(u,d)

for (i in ids) {
  temp <- data[,c("Stress_class",i)]
  names(temp) <- c("Stress_class","Taxa")
  
  p <- ggplot(temp, aes(x=Stress_class,y=Taxa,col=Stress_class))+
    geom_boxplot(outliers = F)+
    geom_jitter(width=0.2,alpha=0.4)+
    scale_color_manual("SR class",values = col_stress)+
    geom_pwc(method = "wilcox.test",label = "p.signif",hide.ns = T, tip.length = 0)+
    theme_bw()+
    theme(axis.text.x = element_text(angle=45,hjust=1))+
    labs(x="OSP",y=paste0(i,"levels"))
  print(p)
}

### Figure 3E -- Volcano plots pathways ----
pathways <- read.delim("0_Input_Metagenomic_pathways.tsv",  check.names = F,row.names = 1)
phenoData <- read.delim("0_Input_Metadata.txt", check.names = F) %>% 
  filter(ToexcludeM == "No") %>%
  column_to_rownames("ID")

# Data filter and check
tofilt <- intersect(row.names(phenoData),names(pathways))
pathways <- pathways[,tofilt]
phenoData <-  phenoData[names(pathways),]
rm(tofilt)

# Select only main pathways
pathways <- pathways[!grepl("__", row.names(pathways)),]

# Comparisons
comparison <- matrix(c("High", "Low",
                       "Intermediate", "Low",
                       "High","Intermediate"), 
                     ncol=2, byrow = T)

# Set input data and general variables
dat <- data.frame(Class=phenoData$Stress_class,Age=phenoData$Age,Pool=phenoData$PoolM, t(pathways), check.names=F)

# Define results table
reslist <- list()
pathw <- row.names(pathways)

# Cycle for each comparison
for(i in 1:nrow(comparison)){
  
  # Define results table
  res <- data.frame(matrix(nrow=nrow(pathways), ncol=4))
  row.names(res) <- row.names(pathways)
  names(res) <- c("log2FC","pvalue","Estimate","pvalue_model")
  
  # General variables
  case <- comparison[i,1]
  control <- comparison[i,2]
  id <- paste0(case, "_vs_", control)
  if(case == "High"){ ref <- "ClassHigh"
  } else {ref <- "ClassIntermediate"}
  
  # Sub
  temp <- dat %>% filter(Class %in% c(case, control))
  temp$Class <- factor(temp$Class, levels = c(control,case))
  
  dat1 <- filter(temp, Class == case)
  dat2 <- filter(temp, Class == control)
  
  # Test each pathway
  for(p in pathw){
    
    # Sub
    sub <- temp[,c(p,"Age","Pool","Class")]
    names(sub) <- c("feature","Age","Pool","Class")
    
    # Test
    m1 <- mean(dat1[,p], na.rm=T)+1
    m2 <- mean(dat2[,p], na.rm=T)+1
    res[p,"log2FC"] <- log2(m1/m2) # log2FC
    res[p,"pvalue"] <- wilcox.test(dat1[,p], dat2[,p])$p.value
    
    # Model
    m <- summary(lm(feature~Class+Age+Pool, data=sub))
    res[p,"Estimate"] <- m$coefficients[ref,"Estimate"]
    res[p,"pvalue_model"] <- m$coefficients[ref,"Pr(>|t|)"]
    
    # Add comparison
    res$Comparison <- id
  }
  
  # Adjust pvalue
  res$padj <- p.adjust(res$pvalue, method = "BH")
  res$padj_model <- p.adjust(res$pvalue_model, method = "BH")
  
  # Append to res list
  reslist[[id]] <- res
}

# Extract results
out <- list_rbind(reslist)

# Set results table
out <- out %>% rownames_to_column(var = "Pathway")
out$Pathway <- gsub("\\..*","",out$Pathway)
out <- out %>%
  relocate(Comparison, .after = padj_model) %>%
  relocate(padj, .after = pvalue)

# Adjust model p-value
out <- out %>% group_by(Comparison) %>% mutate(padj_model = p.adjust(pvalue_model,method = "BH"))

# Set summary table
fc <- out[,c(1,2,7)] %>% pivot_wider(names_from = Comparison, values_from = log2FC)
p <- out[,c(1,3,7)] %>% pivot_wider(names_from = Comparison, values_from = pvalue)
padj <- out[,c(1,4,7)] %>% pivot_wider(names_from = Comparison, values_from = padj)
est <- out[,c(1,5,7)] %>% pivot_wider(names_from = Comparison, values_from = Estimate)
pm <- out[,c(1,6,7)] %>% pivot_wider(names_from = Comparison, values_from = pvalue_model)
padjm <- out[,c(1,7,8)] %>% pivot_wider(names_from = Comparison, values_from = padj_model)

summary <- cbind(fc,p[-1],padj[-1],est[-1],pm[-1],padjm[-1])

# Save results table
write.table(out, "2_Pathway_DE_summary.txt", sep="\t", quote=F, row.names=F)
write.table(summary, "1.6_Pathway_summary.txt", sep="\t", quote=F, row.names=F)

# Remove unclussified
summary <- summary[!grepl("unclassi", summary$Pathway),]

# Set levels
summary$Comparison <- factor(summary$Comparison, levels = c("High_SR_vs_Low_SR",
                                                            "Intermediate_SR_vs_Low_SR",
                                                            "High_SR_vs_Intermediate_SR"
))

# Plot
ggplot(summary,aes(x=log2FC,
                   y=-log10(padj),
                   fill=log2FC,
                   col = Significant))+
  facet_wrap(~Comparison,nrow=3)+
  geom_point(shape=21,size=2.5)+
  geom_hline(yintercept = -log10(0.1),linetype="dashed")+
  scale_color_manual(values = c("grey","black"))+
  scale_fill_gradient2(expression("log"[2]*"FC"),
                       low="#0050b8",
                       mid="white",
                       high = "#880b03",
                       limits = c(-5,5),
                       breaks=c(-5,-2.5,0,2.5,5),
                       oob=scales::squish) +
  labs(x=expression("log"[2]*"FoldChange"),
       y=expression("-log"[10]*"(adj.p)"))+
  theme_test()+
  geom_text_repel(data = subset(summary,summary$Significant == "Yes"),
                  show.legend = F,
                  size=2.3,
                  segment.color="black",
                  aes(label=Pathway))


### Figure 3F -- Box plots microbial contribution ----
# Import DE data
de <- read.delim("2_Pathway_DE_summary.txt")

# Select signficant pathways
de <- de %>% filter(padj <0.05)
de <- de[!grepl("unclassified", de$Pathway),]
de <- unique(de$Pathway)
pathways <-  pathways[de,]

# Filter pathways
pathways <- pathways %>% rownames_to_column(var="Pathway")
microb_path_list <- list()
for (path in de) {
  microb_path_list[[path]] <- pathways[grep(path,pathways$Pathway),]
}
microb_path <- list_rbind(microb_path_list)

# Extract genus
microb_path$Genus <- sub(".*g__", "", microb_path$Pathway)
microb_path <- microb_path %>% relocate(Genus, .after = Pathway)
microb_path$Genus <- sub("\\..*", "", microb_path$Genus)

# Extract species
microb_path$Species <- sub(".*s__", "", microb_path$Pathway)
microb_path <- microb_path %>% relocate(Species, .after = Genus)
microb_path$Species <- sub("\\..*", "", microb_path$Species)

# Check
microb_path <- microb_path %>% filter(Genus != Pathway)
microb_path$Pathway <- sub("g__.*", "", microb_path$Pathway)
microb_path$Pathway <- gsub("\\|", "", microb_path$Pathway)
microb_path$Pathway <- gsub("\\ I", "", microb_path$Pathway)

# Merge
pheno <- phenoData %>% rownames_to_column(var="Sample")
pheno <- pheno[,c(1,4,6)]

microb_path <- microb_path %>% gather(Sample,Level,-c(Pathway,Genus,Species))
microb_path <- merge(pheno,microb_path,by=c("Sample"))

# Single Genus/Species contributions
contrib <- microb_path %>%
  compare_means(Level~Stress_class,
                group.by = c("Pathway","Genus"),
                method="wilcox.test",
                data=.)

# Adjust p-value
contrib <- contrib %>% group_by(Pathway) %>% mutate(padj = p.adjust(P.value,method = "BH"))

# Save contrib. table
write.table(contrib, file="2_Table_Pathway_contribution.txt",sep = "\t",quote = F,row.names = F)

# Filter significant contrib.
tofilter <- contrib %>% group_by(Pathway) %>% filter(padj <0.05)
tofilter <- unique(tofilter$Genus)
toplot <- microb_path %>% filter(Genus %in% tofilter)

# Set levels
toplot$Stress_class <- factor(toplot$Stress_class,levels = c("Low","Intermediate","High"))
toplot$Pathway <- factor(toplot$Pathway,levels = c("PWY-7237: myo-, chiro- and scyllo-inositol degradation",
                                                   "PWY-7185: UTP and CTP dephosphorylation",
                                                   "THISYN-PWY: superpathway of thiamine diphosphate biosynthesis",
                                                   "PWY-6892: thiazole component of thiamine diphosphate biosynthesis",
                                                   "PWY-6629: superpathway of L-tryptophan biosynthesis",
                                                   "TRPSYN-PWY: L-tryptophan biosynthesis"))


# Plot
ggplot(toplot, aes(x=Stress_class,y=log10(Level+1),fill=Stress_class))+
  geom_boxplot(outliers = F)+
  geom_jitter(shape=21,width=0.1,alpha=0.4)+
  facet_grid(cols=vars(Pathway),
             rows=vars(Genus),
             scale="free",
             space = "free_x") +
  theme_bw()+
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        strip.text.y.right = element_text(angle = 0,face="italic"),
        strip.text.x = element_text(angle=0))+
  scale_fill_manual("Stress",values = col_stress)+
  labs(x="OSP quartiles",y="Contribution score")

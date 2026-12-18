### Figure 2 results ----
library("RBiomirGS")
library("parallel")
library("doParallel")

### Read gene set
path = "../0_Data/Data_Annotations/msigdb_v2023.2.Hs_GMTs/"

libraries <- c("c2.cp.reactome.v2023.2","c5.go.bp.v2023.2", "c2.cgp.v2023.2")

### Download of validated miRNA targets
miRNA <- read.delim("0_Table_DE_miRNAs.tsv")

rbiomirgs_mrnascan2(objTitle = "miRNA_target_val", 
                    mir = miRNA$ID, 
                    sp = "hsa", 
                    queryType = "validated", 
                    parallelComputing = F, 
                    clusterType="PSOCK")

out_all <- data.frame(matrix(ncol=11))
names(out_all) <- c("GS", "converged", "loss", "gene.tested", "coef", "std.err", "t.value", "p.value", "adj.p.val", "Target_Gene", "Library")

for(i in 1:length(libraries)){
  
  ## Read gs files
  entrez_gmt <- paste0(path, libraries[i], ".Hs.entrez.gmt")
  symbol_gmt <- paste0(path, libraries[i], ".Hs.symbols.gmt")
  
  geneset <- rbiomirgs_gmt(file = entrez_gmt)
  geneset_symbol <- rbiomirgs_gmt(file = symbol_gmt)
  
  ### Logistic regression over gene sets - IWLS
  rbiomirgs_logistic(objTitle = "Table_Tested_iwls", 
                     mirna_DE = miRNA, 
                     var_mirnaName = "ID", 
                     var_mirnaFC = "log2FC", 
                     var_mirnaP = "q", 
                     mrnalist = miRNA_target_val_mrna_entrez_list,
                     gs_file = entrez_gmt, 
                     optim_method = "IWLS",
                     p.adj = "fdr", 
                     parallelComputing = F, 
                     clusterType="PSOCK")
  
  ### Retrieval of gene symbols
  gs_entrez <- geneset[as.character(Table_Tested_iwls_GS$GS)]
  gs_symbol <- geneset_symbol[as.character(Table_Tested_iwls_GS$GS)]
  
  Target_Gene <- rep(NA, nrow(Table_Tested_iwls_GS))
  
  for(j in 1:nrow(Table_Tested_iwls_GS)){
    Target_Gene[j] <- paste(gs_symbol[[j]][gs_entrez[[j]] %in% mrnascore$EntrezID], collapse=", ")
  }
  
  Table_Tested_iwls_GS <- cbind(Table_Tested_iwls_GS, Target_Gene)
  
  Library <- rep(libraries[i], nrow(Table_Tested_iwls_GS))
  
  Table_Tested_iwls_GS <- cbind(Table_Tested_iwls_GS, Library)
  
  out <- Table_Tested_iwls_GS
  
  out <- subset(out, out$adj.p.val < 0.1)
  
  if(ncol(out) == 11){
    out_all <- rbind(out_all, out)
  }  
}

out_all <- subset(out_all, out_all$adj.p.val < 0.05)
out_all <- subset(out_all, out_all$gene.tested > 1)

write.table(out_all, paste0("Table_Enrichment_all.tsv"), sep="\t", quote=F, row.names=F)

### Figure 2A -- Dotplot enrichment ----
a <- read.delim("0_Table_Enrichment_results.tsv")

a$GS <- factor(a$GS, levels=rev(a$GS))

colorh<-rev(colorRampPalette(RColorBrewer::brewer.pal(11,"RdBu"))(256))

ggplot(a, aes(x=-log10(adj.p.val), y=GS, col=coef, size=log10(gene.tested)))+
  geom_point()+
  scale_color_gradientn(colours = colorh, limit=c(-1.2,1.2))+
  theme_bw()+
  labs(x="-log10(Adj. p-value)", y="Gene set", col="Coefficient", size="N°target genes")+
  theme(axis.text.y = element_text(size = 7),
        axis.text.x = element_text(size = 7))
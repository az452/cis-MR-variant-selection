

# OVERVIEW: results processing
#
#
# 1) Additional gene meta data: COJO results from Pietzner,M et al + SNP summary data
#
# 2) Combine pruning results across 18 gene regions
#
# 3) Combine PCA results across 18 gene regions
#
# 4) Combine COJO results across 18 gene regions
#
# 5) Combine SUSIE results for 18 gene regions 
#
# 6) Combine pruningAdjR2 results across 18 gene regions
#
#===========================================================================================




#
# 1) Additional gene meta data: COJO results from Pietzner,M et al + SNP summary data
#
#============================================================================================


rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(data.table)
library(ggplot2)


# load in results
load("data/pQTLs_examples/rdata_moreGenes_R2.RData")


# upload cojo results from Pietzner et al
#-------------------------------------------------------------------------------
report <- fread("data/pQTLs_examples/pQTLs_examples_Pietzner.txt",
                header = T,
                sep = "\t")

dim(report)
head(report)



# prepare SNP summary results across 18 gene regions
#-------------------------------------------------------------------------------

# set up
n <- NULL
n0.001 <- NULL
min <- NULL
p50 <- NULL
ngwas <- NULL

gene <- gene.meta$gene
for(i in 1:length(gene)){  # loop through genes
  
  # load in the summary data and ld data
  #-----------------------------------------------------------------------------
  filename <- paste0("data/pQTLs_examples/",gene[i],".RData")
  load(filename)
  
  head(summary.harm)
  ld[1:5,1:5]
  
  
  # check and remove SNPs with missing correlation in ld matrix
  #-----------------------------------------------------------------------------
  
  ## make all non-nan elements 1, easier to identify rows and columns with entire nans
  ld_ck <- as.matrix(ld)
  ld_ck[!is.nan(ld_ck)] <- 1
  
  ## row sum, rows with entire nan will be zero 
  ld_ck.row <- rowSums(ld_ck, na.rm = TRUE)
  
  ## column rum, columns with entire nan will be zero
  ld_ck.col <- colSums(ld_ck, na.rm = TRUE)
  
  ## when the row index = column index
  row.ind <- which(ld_ck.row==0)
  col.ind <- which(ld_ck.col==0)
  
  if(length(row.ind) != 0) {
    omit <- row.ind
  } else {
    omit <- NULL
  }
  
  ## update the input data
  if(length(omit)!=0) {
    summary.harm <- summary.harm[-omit,]
  }
  
  
  ## collect total number of SNPs in the cis region after QC 
  n[i] <- dim(summary.harm)[1]
  
  
  # restrict to SNPs with p values < 0.001
  #-------------------------------------------------------------------------------
  
  ## restriction on summary stats
  ## indicator for snps with p value < 5e-08
  summary.harm <- summary.harm[summary.harm$p<0.001,] %>% 
    mutate(gwas=ifelse(p<5e-08,1,0))
  
  ## collect SNP results
  n0.001[i] <- dim(summary.harm)[1]
  min[i] <- min(summary.harm$p, na.rm = TRUE)
  p50[i] <- quantile(summary.harm$p, 0.5, na.rm = TRUE)
  ngwas[i] <- sum(summary.harm$gwas,na.rm=TRUE)

}

# combine results together
snp.dat <- data.frame(gene,
                      nsnp=n,
                      nsnp_0.001=n0.001,
                      nsnp_gwas=ngwas,
                      pvalue_min=min,
                      pvalue_50=p50)
snp.dat
dim(snp.dat)


# combine results together
gene.meta2 <- gene.meta %>% 
  left_join(report[,-c("protein")],by="gene") %>% 
  left_join(snp.dat,by="gene")

head(gene.meta2)
dim(gene.meta2)


# rename object
gene.meta <- gene.meta2


# save the results
save(gene.meta,
     file = "data/pQTLs_examples/rdata_moreGenes_R2_results_20250805.RData")



#
# 2) Combine pruning results across 18 gene regions
#
#===============================================================================


rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(data.table)


# import results from 18 gene regions
gene_list <- c("IL2RA", "GRPEL1", "FGG", "SDF2", "CFB", "POFUT1", "C1S", "PLOD2", "CRP", "SAA1", "IL17RA", "GGH", "F2", "GDF15", "LGALS3BP", "SMOC1", "AP2A2","VWA2")

for(i in 1:length(gene_list)) { # loop through gene regions

  filename <- paste0("data/pQTLs_examples/",gene_list[i],"_prune_results_20250805.RData")
  input <- try(load(filename))
  
  if (inherits(input, "try-error")) {
    temp <- data.frame(gene=gene_list[i],
                       r2.thres=NA,
                       nsnp=NA,
                       R2_sd=NA)
  }else{
    temp <- prune.R2
  }
  
  
  # collate results 
  if(i==1) {
    results <- temp 
  }else{
    results <- rbind(results,temp)
  }

}


# rename the objects
prune.R2 <- results

head(prune.R2)

##check
table(prune.R2$gene)
length(unique(prune.R2$gene))

# check missingness in R2_per
sum(is.na(prune.R2$R2_sd))
prune.R2[which(is.na(prune.R2$R2_sd)),]



# load the results
load("data/pQTLs_examples/rdata_moreGenes_R2_results_20250805.RData")


# update the results
save(gene.meta,
     prune.R2,
     file = "data/pQTLs_examples/rdata_moreGenes_R2_results_20250805.RData")



#
# 3) Combine PCA results across 18 gene regions
#
#===============================================================================


rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(data.table)

# import results from 18 gene regions
gene_list <- c("IL2RA", "GRPEL1", "FGG", "SDF2", "CFB", "POFUT1", "C1S", "PLOD2", "CRP", "SAA1", "IL17RA", "GGH", "F2", "GDF15", "LGALS3BP", "SMOC1", "AP2A2","VWA2")

for(i in 1:length(gene_list)) { # loop through gene regions
  
  filename <- paste0("data/pQTLs_examples/",gene_list[i],"_pca_results_20250805.RData")
  input <- try(load(filename))
  
  if (inherits(input, "try-error")) {
    temp <- data.frame(gene=gene_list[i],
                       nsnp=NA,
                       ldvar_spec=NA,
                       nPCs=NA,
                       ldvar_obs=NA,
                       R2_per=NA)
  }else{
    temp <- pca.R2
  }
  
  
  # collate results 
  if(i==1) {
    results <- temp 
  }else{
    results <- rbind(results,temp)
  }
  
}


# rename the objects
pca.R2 <- results

head(pca.R2)

##check
table(pca.R2$gene)
length(unique(pca.R2$gene))


# check missingness in R2_per
sum(is.na(pca.R2$R2_per))
pca.R2[which(is.na(pca.R2$R2_per)),]


# load the results
load("data/pQTLs_examples/rdata_moreGenes_R2_results_20250805.RData")


# update the results
save(gene.meta,
     prune.R2,
     pca.R2,
     file = "data/pQTLs_examples/rdata_moreGenes_R2_results_20250805.RData")




#
# 4) Combine COJO results across 18 gene regions
#
#===============================================================================

rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(data.table)

gene_list <- c("IL2RA", "GRPEL1", "FGG", "SDF2", "CFB", "POFUT1", "C1S", "PLOD2", "CRP", "SAA1", "IL17RA", "GGH", "F2", "GDF15", "LGALS3BP", "SMOC1", "AP2A2","VWA2")

for(i in 1:length(gene_list)) {
  
  filename <- paste0("data/pQTLs_examples/",gene_list[i],"_cojo_results_20250805.RData")
  load(filename)
  
  temp <- cojo.R2
  
  if(i==1) {
    results <- temp 
  }else{
    results <- rbind(results,temp)
  }
  
}


# rename the objects
cojo.R2 <- results

head(cojo.R2)


# check missingness in R2_per
sum(is.na(cojo.R2$R2_sd))
cojo.R2[which(is.na(cojo.R2$R2_sd)),]



# load the results
load("data/pQTLs_examples/rdata_moreGenes_R2_results_20250805.RData")


# update the results
save(gene.meta,
     prune.R2,
     pca.R2,
     cojo.R2,
     file = "data/pQTLs_examples/rdata_moreGenes_R2_results_20250805.RData")



#
# 5) Combine SUSIE results for 18 gene regions 
#
#===============================================================================

rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(data.table)

# import results from 18 gene regions
gene_list <- c("IL2RA", "GRPEL1", "FGG", "SDF2", "CFB", "POFUT1", "C1S", "PLOD2", "CRP", "SAA1", "IL17RA", "GGH", "F2", "GDF15", "LGALS3BP", "SMOC1", "AP2A2","VWA2")

for(i in 1:length(gene_list)) { # loop through gene regions
  
  filename <- paste0("data/pQTLs_examples/",gene_list[i],"_susie_results_20250805.RData")
  
  input <- try(load(filename))
  
  if (inherits(input, "try-error")) {
    temp <- data.frame(gene=gene_list[i],
                       nsnp=NA,
                       R2=NA)
  }else{
    temp <- susie.R2 %>% mutate(gene=gene_list[i])
  }
  
  
  # collate results 
  if(i==1) {
    results <- temp 
  }else{
    results <- rbind(results,temp)
  }
  
}


# rename the objects
susie.R2 <- results %>% select(gene,nsnp,R2)

susie.R2

##check
table(susie.R2$gene)
length(unique(susie.R2$gene))

# check missingness in R2_per
sum(is.na(susie.R2$R2))
susie.R2[which(is.na(susie.R2$R2)),]



# load the results
load("data/pQTLs_examples/rdata_moreGenes_R2_results_20250805.RData")


# update the results
save(gene.meta,
     prune.R2,
     pca.R2,
     cojo.R2,
     susie.R2,
     file = "data/pQTLs_examples/rdata_moreGenes_R2_results_20250805.RData")


#
#
# 6) Combine pruningAdjR2 results across 18 gene regions
#
#===============================================================================

rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(data.table)


gene_list <- c("IL2RA", "GRPEL1", "FGG", "SDF2", "CFB", "POFUT1",
               "C1S", "PLOD2", "CRP", "SAA1", "IL17RA", "GGH",
               "F2", "GDF15", "LGALS3BP", "SMOC1", "AP2A2","VWA2")

# pre-allocate list to hold each gene’s results
res_list <- vector("list", length(gene_list))

for(i in 1:length(gene_list)) { # loop through gene regions
  
  gene    <- gene_list[i]
  
  infile  <- file.path("data/pQTLs_examples",
                       paste0(gene, "_pruneAdjR2_results_20250805.RData"))
  
  if (file.exists(infile)) {
    
    load(infile)
    
    df <- prune.R2 %>% 
      mutate(gene = gene)  # tag with gene name
    
  } else {
    
    df <- data.frame(gene=gene,
                     r2.thres=NA,
                     nsnp=NA,
                     R2_sd=NA)
  }
  
  res_list[[i]] <- df
  
}

# bind them all into one big data.frame
pruneAdjR2.R2 <- bind_rows(res_list)

head(pruneAdjR2.R2)


# check
table(pruneAdjR2.R2$gene)
length(unique(pruneAdjR2.R2$gene))

# check missingness in R2
sum(is.na(pruneAdjR2.R2$R2_sd))
pruneAdjR2.R2[which(is.na(pruneAdjR2.R2$R2_sd)),]


# load the results
load("data/pQTLs_examples/rdata_moreGenes_R2_results_20250805.RData")


# update the results
save(gene.meta,
     prune.R2,
     pca.R2,
     cojo.R2,
     susie.R2,
     pruneAdjR2.R2,
     file = "data/pQTLs_examples/rdata_moreGenes_R2_results_20250805.RData")





#
# 7) Process results + Plot graph
#
#===============================================================================




#
# A) plot a gene summary results (the vertical bar version)
#
#===============================================================================

rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(data.table)
library(ggplot2)

load("data/pQTLs_examples/rdata_moreGenes_R2_results.RData")

# relevant data
dat <- gene.meta %>% 
  select(gene,
         all_cisvar,
         "non-lead_cisprop",
         lead_cisprop)

head(dat)

# convert to long format
dat.long <- dat %>%
  pivot_longer(cols = c("non-lead_cisprop", lead_cisprop), names_to = "type", values_to = "proportion")

head(dat.long)

# ensure the order of genes matches the row number
dat.long$gene <- factor(dat.long$gene, levels = dat$gene)

# rename the type labels
dat.long$type <- recode(dat.long$type, 
                        `non-lead_cisprop` = "Non-lead", 
                        `lead_cisprop` = "Lead")


# make the plot
plot <- ggplot() +
  geom_bar(data=dat.long, aes(x = gene, y = proportion, fill = type), stat = "identity") +
  geom_point(data=dat, aes(x = gene, y = all_cisvar), color = "black", size = 1, show.legend = FALSE) +
  geom_text(data=dat, aes(x = gene, y = all_cisvar, label = all_cisvar), vjust = -1, color = "black", size = 3) +
  scale_y_continuous(
    labels = scales::number_format(scale = 1, suffix = "%", accuracy = 1), 
    breaks = seq(0, 100, by = 20),
    sec.axis = sec_axis(~ ., name = "R2 by all cis SNPs (%)", 
                        labels = scales::number_format(scale = 1, suffix = "%", accuracy = 1),
                        breaks = seq(0, 100, by = 20))
  )+
  scale_fill_manual(values = c("Non-lead" = "#F8766D", "Lead" = "lightgray")) +
  labs(x="", y = "Proportion (%)", fill = "Lead vs Non-lead cis") +
  ggtitle("Proportion of variance explained by lead and non-lead cis variants") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0, face = "bold", size = 14))

plot

# save the plot
plot  %>% ggsave(filename="0_gene_meta_vertical.pdf",
                 path = "plot/moreGenes",
                 scale = 1.2,
                 width = 13,
                 height = 6,
                 units = "in",
                 dpi = 300)



#
# B) plot a gene summary results (the horizontal bar version)
#
#===============================================================================


rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(data.table)
library(ggplot2)

load("data/pQTLs_examples/rdata_moreGenes_R2_results.RData")

# relevant data
dat <- gene.meta %>% 
  select(gene,
         all_cisvar,
         "non-lead_cisprop",
         lead_cisprop)

head(dat)

# Convert to long format
dat.long <- dat %>%
  pivot_longer(cols = c("non-lead_cisprop", "lead_cisprop"), names_to = "type", values_to = "proportion")

# Ensure the order of genes matches the row number
dat.long$gene <- factor(dat.long$gene, levels = dat$gene)

# Rename the type labels
dat.long$type <- recode(dat.long$type, 
                        `non-lead_cisprop` = "Non-lead", 
                        `lead_cisprop` = "Lead")

# Create the plot
plot <- ggplot() +
  geom_bar(data=dat.long, aes(x = gene, y = proportion, fill = type), stat = "identity") +
  geom_point(data=dat, aes(x = gene, y = all_cisvar), color = "black", size = 1, show.legend = FALSE) +
  geom_text(data=dat, aes(x = gene, y = all_cisvar, label = all_cisvar), hjust = -0.5, color = "black", size = 3) +
  scale_y_continuous(
    labels = scales::number_format(scale = 1, suffix = "%", accuracy = 1), 
    breaks = seq(0, 100, by = 20),
    sec.axis = sec_axis(~ ., name = "", 
                        labels = scales::number_format(scale = 1, suffix = "%", accuracy = 1),
                        breaks = seq(0, 100, by = 20))
  ) +
  scale_fill_manual(values = c("Non-lead" = "#F8766D", "Lead" = "lightgray")) +
  labs(x="", y = "Proportion (%)", fill = "Lead vs Non-lead cis") +
  ggtitle("Proportion of variance explained by lead and non-lead cis variants") +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0, face = "bold", size = 14)) +
  coord_flip()  # Flip coordinates for horizontal bar graph

plot


# save the plot
plot  %>% ggsave(filename="0_gene_meta_horizontal.pdf",
                 path = "plot/moreGenes",
                 scale = 1.2,
                 width = 7,
                 height = 8,
                 units = "in",
                 dpi = 300)




#
# C) plot a R2 for each gene region
#
#===============================================================================

rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(data.table)
library(ggplot2)
library(patchwork)


load("data/pQTLs_examples/rdata_moreGenes_R2_results.RData")


# gene list
gene.list <- gene.meta$gene
for(i in 1:length(gene.list)) { # loop through the gene list
  
  #  i = 1
  # prepare data for the plot
  #===========================================
  
  # R2 data from pruning
  #-------------------------
  prune <- prune.R2 %>% 
    filter(gene==gene.list[i])
  
  prune
  
  
  # R2 data from cojo
  #---------------------------
  cojo <- cojo.R2 %>% 
    filter(gene==gene.list[i]) 
  
  cojo
  
  # R2 data from pca
  #----------------------------
  pca <- pca.R2 %>% 
    filter(gene==gene.list[i]) 
  
  pca
  
  # gene meta data
  #--------------------------------
  ### chrosome
  chr <- gene.meta %>% 
    filter(gene==gene.list[i]) %>% 
    pull(chr)
  
  ### number of gwas cis-variant
  n.cis <- gene.meta %>% 
    filter(gene==gene.list[i]) %>% 
    pull(n_cis)
  
  n.cis
  
  ### variance explained by the lead cis-variant
  lead.cis <- gene.meta %>% 
    filter(gene==gene.list[i]) %>% 
    pull(lead_cisvar)
  
  lead.cis
  
  ### variance explained by the non-lead cis-variant
  nonlead.cis <- gene.meta %>% 
    filter(gene==gene.list[i]) %>% 
    pull("non-lead_cisvar")
  
  nonlead.cis 
  
  ### proportion of variance explained by non-lead variants 
  nonlead.prop <- gene.meta %>% 
    filter(gene==gene.list[i]) %>% 
    pull("non-lead_cisprop")
  
  nonlead.prop
  
  ### number of snps in the cis-region 
  nsnps <- gene.meta %>% 
    filter(gene==gene.list[i]) %>% 
    pull(nsnp)
  
  nsnps
  
  ### number of snps with a p value <0.001
  nsnps_0.001 <- gene.meta %>% 
    filter(gene==gene.list[i]) %>% 
    pull(nsnp_0.001)
  
  nsnps_0.001
  
  ### number of snps with a pvalue < gwas threshold
  nsnps_gwas <- gene.meta %>% 
    filter(gene==gene.list[i]) %>% 
    pull(nsnp_gwas)
  
  nsnps_gwas
  
  
  ## combine gene inf
  # gene.info <- paste0(gene.list[i]," (","n.cis=",n.cis,"; lead.cis=",lead.cis,"%","; non-lead.cis=",nonlead.cis,"%",")")
  
  gene.info <- paste0(gene.list[i]," (chr",chr, "): ", nonlead.prop, "% ", "(non-lead/all-cis)",
                      "\n", "1) reported: n.cis=", n.cis, "; lead=", lead.cis, "%", "; non-lead=", nonlead.cis, "%",
                      "\n", "2) nsnps: ", nsnps, "; p<0.001=", nsnps_0.001, "; GWAS=", nsnps_gwas)
  gene.info
  

  # make a plot
  #================================================
  
  # plot for prune
  #--------------------
  prune.plot <- prune %>%
    ggplot(mapping = aes(x = r2_thres, y = R2_sd)) +
    geom_line() +
    geom_point() +
    labs(x = "r2 threshold", y = "R2 (%)") +
    geom_text_repel(aes(label = nsnp), size=3, nudge_y = 0.05) +
    #    geom_text_repel(aes(label = nsnp), size = 3, nudge_y = 0.5, max.overlaps = 10, force = 0.5, box.padding=0.2,point.padding=0.1) +
    scale_x_continuous(breaks = seq(0, 0.8, by = 0.04), limits = c(0, 0.8)) +
    #    scale_y_continuous(breaks = seq(0, 80, by = 10), limits = c(0, 80)) +
    ggtitle("Pruning approach") +
    theme(plot.title = element_text(hjust = 0, face = "bold", size = 10))
  
  prune.plot
  
  
  # plot for cojo
  #----------------
  cojo.plot <- cojo %>%
    ggplot(mapping = aes(x = collinear, y = R2_sd)) +
    geom_line() +
    geom_point() +
    labs(x = "Collinear R2 threshold", y = "R2 (%)") +
    geom_text(aes(label = nsnp), vjust = -0.5, hjust = 0.5, size = 3) +
    scale_x_continuous(breaks = seq(0.1, 0.9, by = 0.1), limits = c(0.1, 0.9)) +
    #    scale_y_continuous(breaks = seq(0, 80, by = 10), limits = c(0, 80)) +
    ggtitle("COJO apporach") +
    theme(plot.title = element_text(hjust = 0, face = "bold", size = 10))
  
  cojo.plot
  
  
  # plot for pca
  #-----------------
  pca.plot <- pca %>%
    ggplot(mapping = aes(x = ldvar_spec, y = R2_per)) +
    geom_line() +
    geom_point() +
    labs(x = "Variance of genetic data explained by PCs (%)", y = "R2 (%)") +
    geom_text_repel(aes(label = nPCs), size=3, nudge_y = 0.05) +
    #    geom_text_repel(aes(label = nPCs), size = 3, nudge_y = 0.5, max.overlaps = 10, force = 0.5, box.padding=0.2,point.padding=0.1) +
    scale_x_continuous(
      breaks = c(seq(90, 99, by = 1), c(99, 99.4, 99.8)), 
      limits = c(90, 100)
    ) +
    #    scale_y_continuous(breaks = seq(0, 80, by = 10), limits = c(0, 80)) +
    ggtitle("PCA approach") +
    theme(plot.title = element_text(hjust = 0, face = "bold", size = 10))
  
  pca.plot
  
  
  # combine plot
  #-------------------
  comb.plot <- (prune.plot / cojo.plot / pca.plot) + 
    plot_annotation(title = gene.info,
                    theme = theme(
                      plot.title = element_text(face = "bold", size = 12)
                    )) 
  
  comb.plot
  
  
  # save the plot
  #---------------
  plot.name <- paste0(i,"_",gene.list[i],".pdf")
  comb.plot  %>% ggsave(filename=plot.name,
                        path = "plot/moreGenes",
                        scale = 1.1,
                        width = 8,
                        height = 8,
                        units = "in",
                        dpi = 300)
  
}






#
#   Produce a table to summarise the results 
#
#===============================================================================


# gene list
gene <- gene.meta %>% 
  dplyr::select(protein,gene)

gene

# protein     gene
# <char>   <char>
# 1:                Interleukin-2 receptor subunit alpha    IL2RA
# 2:               GrpE protein homolog 1, mitochondrial   GRPEL1
# 3:                              Fibrinogen gamma chain      FGG
# 4:                       Stromal cell-derived factor 2     SDF2
# 5:                                 Complement factor B      CFB
# 6:           GDP-fucose protein O-fucosyltransferase 1   POFUT1
# 7:                         Complement C1s subcomponent      C1S
# 8:   Procollagen-lysine,2-oxoglutarate 5-dioxygenase 2    PLOD2
# 9:                                  C-reactive protein      CRP
# 10:                           Serum amyloid A-1 protein     SAA1
# 11:                           Interleukin-17 receptor A   IL17RA
# 12:                            Gamma-glutamyl hydrolase      GGH
# 13:                                            Thrombin       F2
# 14:                    Growth/differentiation factor 15    GDF15
# 15:                          Galectin-3-binding protein LGALS3BP
# 16:     SPARC-related modular calcium-binding protein 1    SMOC1
# 17:                        AP-2 complex subunit alpha-2    AP2A2
# 18: von Willebrand factor A domain-containing protein 2     VWA2



#  results for IL2RA, secondary signals / total cis signals = 0
#-------------------------------------------------------------------------------

cojo.R2 %>% 
  filter(gene=="IL2RA")

# gene collinear nsnp     R2_sd    R2_nsd
# 1 IL2RA       0.1    1 0.4409829 0.4164315
# 2 IL2RA       0.9    1 0.4409829 0.4164315



prune.R2 %>% 
  filter(gene=="IL2RA")

# gene r2.thres nsnp     R2_sd    R2_nsd
# 1  IL2RA     0.00    1 0.2197708 0.1391586
# 2  IL2RA     0.05    7 0.9952527 0.9154359
# 3  IL2RA     0.10    7 1.0083096 0.9033266
# 4  IL2RA     0.15    8 1.0014923 0.9377130
# 5  IL2RA     0.20    8 1.0014923 0.9377130
# 6  IL2RA     0.25    9 0.9972614 0.9456674
# 7  IL2RA     0.30    9 0.9987237 0.9466307
# 8  IL2RA     0.35   10 1.0159498 0.9579786
# 9  IL2RA     0.40   10 1.0159498 0.9579786
# 10 IL2RA     0.45   11 1.0180090 0.9581421
# 11 IL2RA     0.50   12 1.0288306 0.9586146
# 12 IL2RA     0.55   13 1.0278041 0.9586176
# 13 IL2RA     0.60   13 1.0278041 0.9586176
# 14 IL2RA     0.65   13 1.0278041 0.9586176
# 15 IL2RA     0.70   15 1.0303913 0.9704929
# 16 IL2RA     0.75   15 1.0303913 0.9704929
# 17 IL2RA     0.80   16 1.0341838 0.9789575

pca.R2 %>% 
  filter(gene=="IL2RA")

# gene nsnp nPCs ldvar_per    R2_per
# 1 IL2RA   22    2  90.62369       NaN
# 2 IL2RA   22    4  94.44041  498.1001
# 3 IL2RA   22    6  97.00399  382.9679
# 4 IL2RA   22    8  98.80102 2432.6128
# 5 IL2RA   22    9  99.17482 1664.9389



# results for CRP, secondary signals / total cis signals = 19.3%
#-------------------------------------------------------------------------------

cojo.R2 %>% 
  filter(gene=="CRP")

#   gene collinear nsnp    R2_sd   R2_nsd
# 1  CRP       0.1    3 2.478256 2.112551
# 2  CRP       0.9    3 2.478256 2.112551


prune.R2 %>% 
  filter(gene=="CRP")

#     gene r2.thres nsnp     R2_sd   R2_nsd
# 1   CRP     0.00    1 0.1418218 0.141286
# 2   CRP     0.05   15 2.5570148 2.617320
# 3   CRP     0.10   17 2.7681526 2.824555
# 4   CRP     0.15   19 2.9172774 3.143242
# 5   CRP     0.20   21 4.2072179 3.683647
# 6   CRP     0.25   21 4.2610052 3.960014
# 7   CRP     0.30   21 4.9383046 4.233384
# 8   CRP     0.35   22 4.8638176 4.394651
# 9   CRP     0.40   23 5.6372652 5.307498
# 10  CRP     0.45   24 5.6490672 5.310189
# 11  CRP     0.50   24 5.6490672 5.310189
# 12  CRP     0.55   25 5.9094597 5.358961
# 13  CRP     0.60   25 5.9094597 5.358961
# 14  CRP     0.65   25 5.9094597 5.358961
# 15  CRP     0.70   28 6.2819078 5.398822
# 16  CRP     0.75   28 6.2819078 5.398822
# 17  CRP     0.80   31 6.5767981 5.413074


pca.R2 %>% 
  filter(gene=="CRP")

#     gene nsnp nPCs ldvar_per      R2_per
# 1   CRP   38    2  50.14473         NaN
# 2   CRP   38    4  70.92581    453.4303
# 3   CRP   38    6  79.80839   3088.1428
# 4   CRP   38    8  85.18388   1353.2456
# 5   CRP   38   10  88.93127   4271.7828
# 6   CRP   38   12  91.70929 -36418.8892
# 7   CRP   38   14  94.12443  11410.4321
# 8   CRP   38   16  96.33298   5695.1073
# 9   CRP   38   18  98.01004   4768.1843
# 10  CRP   38   20  98.94618 -10346.9673
# 11  CRP   38   21  99.25509 -10756.1888



# results for AP2A2, secondary signals / total cis signals = 57.33%
#-------------------------------------------------------------------------------

cojo.R2 %>% 
  filter(gene=="AP2A2")

#    gene collinear nsnp    R2_sd   R2_nsd
# 1 AP2A2       0.1    3 1.216557 1.210315
# 2 AP2A2       0.9    3 1.216557 1.210315


prune.R2 %>% 
  filter(gene=="AP2A2")

# gene r2.thres nsnp     R2_sd    R2_nsd
# 1  AP2A2     0.00    1 0.1410628 0.1404345
# 2  AP2A2     0.05   14 1.6689467 1.8115895
# 3  AP2A2     0.10   16 1.7625598 2.0027248
# 4  AP2A2     0.15   17 1.8377666 2.0371722
# 5  AP2A2     0.20   20 1.9652941 2.1882717
# 6  AP2A2     0.25   21 1.9627897 2.2413549
# 7  AP2A2     0.30   21 1.9627897 2.2413549
# 8  AP2A2     0.35   22 2.2668101 2.2413795
# 9  AP2A2     0.40   23 2.2669416 2.2655958
# 10 AP2A2     0.45   25 2.7354671 3.2247884
# 11 AP2A2     0.50   27 3.9979437 5.6965765
# 12 AP2A2     0.55   27 3.4291152 4.8202546
# 13 AP2A2     0.60   28 3.5058453 4.8358189
# 14 AP2A2     0.65   28 3.5058453 4.8358189
# 15 AP2A2     0.70   28 3.5058453 4.8358189
# 16 AP2A2     0.75   28 3.5058453 4.8358189
# 17 AP2A2     0.80   29 4.3690382 5.3932506

pca.R2 %>% 
  filter(gene=="AP2A2")

#     gene nsnp nPCs ldvar_per       R2_per
# 1  AP2A2   37    2  65.92640          NaN
# 2  AP2A2   37    4  82.14112    -331.3834
# 3  AP2A2   37    6  86.98090    -789.8601
# 4  AP2A2   37    8  90.34280   -1591.6833
# 5  AP2A2   37   10  92.53962   -3672.8731
# 6  AP2A2   37   12  94.29483  -18999.7436
# 7  AP2A2   37   14  95.78506 -127905.3246
# 8  AP2A2   37   16  97.09721  -34432.7523
# 9  AP2A2   37   18  98.06313   22720.9609
# 10 AP2A2   37   20  98.79599  -84865.2290
# 11 AP2A2   37   21  99.12628   62703.4585


# overall 
#----------------------
prune.R2 %>% 
  filter(!is.na(R2_sd))


# overall 
#----------------------
prune.R2 %>% 
  filter(!is.na(R2_sd))




#
#   Make a summary plot (01/02/2025) 
#
#===============================================================================


rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(data.table)
library(ggplot2)
library(patchwork)

load("data/pQTLs_examples/rdata_moreGenes_R2_results.RData")


# meta data
head(gene.meta)

gene <- gene.meta %>% 
  select(gene,
         chr,
         all_cisvar,
         nonLead_cisprop='non-lead_cisprop')

gene


# results for lead variant
# head(prune.R2)
lead <- prune.R2 %>% 
  filter(nsnp==1) %>% 
  select(gene,
         lead=R2_sd)
lead


# results for pruning at 0.1
# head(prune.R2)
prune.0.1 <- prune.R2 %>% 
  filter(r2_thres==0.1) %>% 
  select(gene,
         prune_0.1=R2_sd)
prune.0.1 

# results for pruning at 0.4
# head(prune.R2)
prune.0.4 <- prune.R2 %>% 
  filter(r2_thres==0.4) %>% 
  select(gene,
         prune_0.4=R2_sd)
prune.0.4


# results for cojo
# head(cojo)
cojo <- cojo.R2 %>% 
  filter(collinear==0.1) %>% 
  select(gene,
         cojo=R2_sd)
cojo


# results for susie
head(susie.R2)
susie <- susie.R2 %>% 
  select(gene,
         susie=R2)
susie


# results for pca at 90%
# head(pca.R2)
pca.90 <- pca.R2 %>% 
  filter(ldvar_spec==90) %>% 
  select(gene,
         pca_90=R2_per)
pca.90


# results for pca at 99%
# head(pca.R2)
pca.99 <- pca.R2 %>% 
  filter(ldvar_spec==99) %>% 
  select(gene,
         pca_99=R2_per)
pca.99



# combine datasets together
dat <- gene %>% 
  left_join(lead, by='gene') %>% 
  left_join(prune.0.1, by='gene') %>% 
  left_join(prune.0.4, by='gene') %>% 
  left_join(cojo, by='gene') %>% 
  left_join(susie, by='gene') %>% 
  left_join(pca.90, by='gene') %>% 
  left_join(pca.99, by='gene')


# sort the dataframe by 
## by proportion of variance explained by the non-lead variants
## by variance by all cis-variants
dat <- dat %>% 
  arrange(nonLead_cisprop, all_cisvar)


dat %>% 
  select(gene,
         lead,
         prune_0.1,
         prune_0.4,
         cojo,
         susie,
         pca_90,
         pca_99)


# normalize the data (using variance from the lead variant)
dat_matrix <- as.matrix(dat[, c("lead","prune_0.1", "prune_0.4", "cojo", "susie", "pca_90", "pca_99")]) / dat$lead


# combine normalized columns back with the rest of the data frame
dat_norm <- cbind(dat[,c("gene","chr","all_cisvar","nonLead_cisprop")], dat_matrix)

# Rename columns for clarity
# colnames(dat_norm) <- c("gene", "chr","all_cisvar","lead", "norm_prune_0.1", "norm_prune_0.4", "norm_cojo", "norm_susie", "norm_pca_90", "norm_pca_99")




# line plot (use ratio of variance)
#===========================================

# Ensure gene order follows the dataframe's row order
dat_long <- dat_norm %>%
  pivot_longer(cols = lead:pca_99, names_to = "methods", values_to = "R2_norm") %>%
  mutate(
    gene = factor(gene, levels = unique(dat$gene)),  # Set gene levels to ensure x-axis order
    methods = factor(methods, levels = c("lead", "prune_0.1", "prune_0.4", "cojo", "susie", "pca_90", "pca_99"))
  )

# Create the line plot without dodging
ggplot(dat_long, aes(x = gene, y = R2_norm, group = methods, shape = methods)) +
  geom_line(aes(color = methods)) +  # Add lines between points
  geom_point(size = 2) +  # Add points with shapes
  scale_shape_manual(values = c(16, 17, 15, 3, 8, 6, 10)) +  # Different shapes for each method
  scale_color_manual(values = c("blue", "red", "green", "purple", "orange", "brown", "pink")) +  # Colors for lines
  labs(
    x = "Gene",
    y = "Normalized R2 (ratio)",
    shape = "Methods",
    color = "Methods"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "right"
  )




#
#   Make a summary plot - (01/02/2025) 
#
#===============================================================================


rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(data.table)
library(ggplot2)
library(patchwork)

load("data/pQTLs_examples/rdata_moreGenes_R2_results.RData")


# meta data
head(gene.meta)

gene <- gene.meta %>% 
  select(gene,
         chr,
         all_cisvar,
         nonLead_cisprop='non-lead_cisprop')

gene


# results for lead variant
# head(prune.R2)
lead <- prune.R2 %>% 
  filter(nsnp==1) %>% 
  select(gene,
         lead=R2_sd)
lead


# results for pruning at 0.1
# head(prune.R2)
prune.0.1 <- prune.R2 %>% 
  filter(r2_thres==0.1) %>% 
  select(gene,
         prune_0.1=R2_sd)
prune.0.1 

# results for pruning at 0.4
# head(prune.R2)
prune.0.4 <- prune.R2 %>% 
  filter(r2_thres==0.4) %>% 
  select(gene,
         prune_0.4=R2_sd)
prune.0.4


# results for cojo
# head(cojo)
cojo <- cojo.R2 %>% 
  filter(collinear==0.1) %>% 
  select(gene,
         cojo=R2_sd)
cojo


# results for susie
head(susie.R2)
susie <- susie.R2 %>% 
  select(gene,
         susie=R2)
susie


# results for pca at 90%
# head(pca.R2)
pca.90 <- pca.R2 %>% 
  filter(ldvar_spec==90) %>% 
  select(gene,
         pca_90=R2_per)
pca.90


# results for pca at 99%
# head(pca.R2)
pca.99 <- pca.R2 %>% 
  filter(ldvar_spec==99) %>% 
  select(gene,
         pca_99=R2_per)
pca.99



# combine datasets together
dat <- gene %>% 
  left_join(lead, by='gene') %>% 
  left_join(prune.0.1, by='gene') %>% 
  left_join(prune.0.4, by='gene') %>% 
  left_join(cojo, by='gene') %>% 
  left_join(susie, by='gene') %>% 
  left_join(pca.90, by='gene') %>% 
  left_join(pca.99, by='gene')


# sort the dataframe by 
## by proportion of variance explained by the non-lead variants
## by variance by all cis-variants
dat <- dat %>% 
  arrange(nonLead_cisprop, all_cisvar)


dat %>% 
  select(gene,
         lead,
         prune_0.1,
         prune_0.4,
         cojo,
         susie,
         pca_90,
         pca_99)


# normalize the data (using variance from the lead variant)
dat_matrix <- as.matrix(dat[, c("lead","prune_0.1", "prune_0.4", "cojo", "susie", "pca_90", "pca_99")]) / dat$lead


# combine normalized columns back with the rest of the data frame
dat_norm <- cbind(dat[,c("gene","chr","all_cisvar","nonLead_cisprop")], dat_matrix)

# Rename columns for clarity
# colnames(dat_norm) <- c("gene", "chr","all_cisvar","lead", "norm_prune_0.1", "norm_prune_0.4", "norm_cojo", "norm_susie", "norm_pca_90", "norm_pca_99")




# line plot (use ratio of variance)
#===========================================

# Ensure gene order follows the dataframe's row order
dat_long <- dat_norm %>%
  pivot_longer(cols = lead:pca_99, names_to = "methods", values_to = "R2_norm") %>%
  mutate(
    gene = factor(gene, levels = unique(dat$gene)),  # Set gene levels to ensure x-axis order
    methods = factor(methods, levels = c("lead", "prune_0.1", "prune_0.4", "cojo", "susie", "pca_90", "pca_99"))
  )

# Create the line plot without dodging
ggplot(dat_long, aes(x = gene, y = R2_norm, group = methods, shape = methods)) +
  geom_line(aes(color = methods)) +  # Add lines between points
  geom_point(size = 2) +  # Add points with shapes
  scale_shape_manual(values = c(16, 17, 15, 3, 8, 6, 10)) +  # Different shapes for each method
  scale_color_manual(values = c("blue", "red", "green", "purple", "orange", "brown", "pink")) +  # Colors for lines
  labs(
    x = "Gene",
    y = "Normalized R2 (ratio)",
    shape = "Methods",
    color = "Methods"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "right"
  )





#
#   Make a summary plot - region plot + rank plot + box plot (01/02/2025) 
#
#===============================================================================

rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(data.table)
library(ggplot2)
library(patchwork)

load("data/pQTLs_examples/rdata_moreGenes_R2_results.RData")


#
# make a region plot
#
#-------------------------------------------------


# relevant data
df <- gene.meta %>% 
  select(gene,
         all_cisvar,
         "non-lead_cisprop",
         lead_cisprop)

head(df)

# convert to long format
df.long <- df %>%
  pivot_longer(cols = c("non-lead_cisprop", lead_cisprop), names_to = "type", values_to = "proportion")

head(df.long)

# ensure the order of genes matches the row number
df.long$gene <- factor(df.long$gene, levels = df$gene)

# rename the type labels
df.long$type <- recode(df.long$type, 
                       `non-lead_cisprop` = "Non-lead", 
                       `lead_cisprop` = "Lead")


# make the plot
plot.region <- ggplot() +
  geom_bar(data=df.long, aes(x = gene, y = proportion, fill = type), stat = "identity") +
  geom_point(data=df, aes(x = gene, y = all_cisvar), color = "black", size = 1, show.legend = FALSE) +
  geom_text(data=df, aes(x = gene, y = all_cisvar, label = all_cisvar), vjust = -1, color = "black", size = 3) +
  scale_y_continuous(
    labels = scales::number_format(scale = 1, accuracy = 1), 
    breaks = seq(0, 100, by = 20)
  )+
  scale_fill_manual(values = c("Non-lead" = "#F8766D", "Lead" = "lightgray")) +
  labs(x="", y = "Proportion (%)", fill = "") +
  ggtitle(NULL) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)  # Rotate x-axis labels
  )

plot.region


#
#  data preparation for rank and boxplot
#
#-------------------------------------------------

# meta data
head(gene.meta)

gene <- gene.meta %>% 
  select(gene,
         chr,
         all_cisvar,
         nonLead_cisprop='non-lead_cisprop')

gene


# results for lead variant
# head(prune.R2)
lead <- prune.R2 %>% 
  filter(nsnp==1) %>% 
  select(gene,
         lead=R2_sd)
lead


# results for pruning at 0.1
# head(prune.R2)
prune.0.1 <- prune.R2 %>% 
  filter(r2_thres==0.1) %>% 
  select(gene,
         prune_0.1=R2_sd)
prune.0.1 

# results for pruning at 0.4
# head(prune.R2)
prune.0.4 <- prune.R2 %>% 
  filter(r2_thres==0.4) %>% 
  select(gene,
         prune_0.4=R2_sd)
prune.0.4


# results for cojo
# head(cojo)
cojo <- cojo.R2 %>% 
  filter(collinear==0.1) %>% 
  select(gene,
         cojo=R2_sd)
cojo


# results for susie
head(susie.R2)
susie <- susie.R2 %>% 
  select(gene,
         susie=R2)
susie


# results for pca at 90%
# head(pca.R2)
pca.90 <- pca.R2 %>% 
  filter(ldvar_spec==90) %>% 
  select(gene,
         pca_90=R2_per)
pca.90


# results for pca at 99%
# head(pca.R2)
pca.99 <- pca.R2 %>% 
  filter(ldvar_spec==99) %>% 
  select(gene,
         pca_99=R2_per)
pca.99



# combine datasets together
dat <- gene %>% 
  left_join(lead, by='gene') %>% 
  left_join(prune.0.1, by='gene') %>% 
  left_join(prune.0.4, by='gene') %>% 
  left_join(cojo, by='gene') %>% 
  left_join(susie, by='gene') %>% 
  left_join(pca.90, by='gene') %>% 
  left_join(pca.99, by='gene')


# sort the dataframe by 
## by proportion of variance explained by the non-lead variants
## by variance by all cis-variants
dat <- dat %>% 
  arrange(nonLead_cisprop, all_cisvar)


dat %>% 
  select(gene,
         lead,
         prune_0.1,
         prune_0.4,
         cojo,
         susie,
         pca_90,
         pca_99)


# normalize the data: normalized by variance explained by the lead variant
dat_matrix <- as.matrix(dat[, c("lead","prune_0.1", "prune_0.4", "cojo", "susie", "pca_90", "pca_99")]) / dat$lead


# combine normalized columns back with the rest of the data frame
dat_norm <- cbind(dat[,c("gene","chr","all_cisvar","nonLead_cisprop")], dat_matrix)


# ensure gene order follows the dataframe's row order
dat_long <- dat_norm %>%
  pivot_longer(cols = lead:pca_99, names_to = "methods", values_to = "R2_norm") %>%
  mutate(
    gene = factor(gene, levels = unique(dat$gene)),  # Set gene levels to ensure x-axis order
    methods = factor(methods, 
                     levels = c("lead", "prune_0.1", "prune_0.4", "cojo", "susie", "pca_90", "pca_99"),
                     labels = c("lead","Pruning (0.1)","Pruning (0.4)","COJO (0.1)","SuSiE","PCA (90%)","PCA (99%)"))
  )

head(dat_long)


# remove the lead variant from the dataframe
dat_long1 <- dat_long %>% 
  filter(methods != "lead")

head(dat_long1)



# Rank R2_norm within each gene
dat_long2 <- dat_long1 %>%
  group_by(gene) %>%
  mutate(rank = dense_rank(desc(R2_norm))) %>%
  ungroup()

head(dat_long2)


# make a rank plot
#===========================================

plot.rank <- ggplot(dat_long2, aes(x = gene, y = rank, group = methods, color = methods)) +
  geom_point(size = 1.5) +                  
  geom_line(size = 0.6) +  # Solid lines, same color as points  
  scale_y_reverse(breaks = seq(1, max(dat_long2$rank, na.rm = TRUE))) +  
  labs(
    x = NULL,
    y = "Rank",
    color = "Methods"
  ) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

plot.rank




# make a box plot
#----------------------------------------------------------------------

plot.box <- ggplot(dat_long2, aes(x = gene, y = R2_norm, color = methods)) +
  geom_boxplot(aes(group = gene), outlier.shape = NA, width = 0.6, alpha = 0.2, color = "black") +  # Box plot per gene
  geom_point(size = 1.5, shape = 16, position = position_jitter(width = 0, height = 0)) +  # Scatter points
  geom_hline(yintercept = 1, linetype = "dashed", color = "black", linewidth = 0.4) +  # Add horizontal line at y = 1
  scale_y_continuous(
    breaks = seq(1, 6, by = 1),  # Set y-axis labels from 1 to 6
    limits = c(min(dat_long2$R2_norm, na.rm = TRUE), max(dat_long2$R2_norm, na.rm = TRUE) + 0.5)  # Ensure all points are visible
  ) +
  labs(
    x = NULL,
    y = "Normalized R2",
    color = "Methods"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)  # Rotate x-axis labels
  )

plot.box



# make the panel graph
#-----------------------------

# remove legends and adjust margins for alignment
#-----------
plot.region_nolegend <- plot.region + 
  theme(
    legend.position = "none",
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.title.x = element_blank(),
    plot.margin = margin(t = 5, r = 5, b = 0, l = 5)
  )

plot.box_nolegend <- plot.box + 
  theme(
    legend.position = "none",
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.title.x = element_blank(),
    plot.margin = margin(t = 0, r = 5, b = 0, l = 5)
  )

plot.rank_nolegend <- plot.rank + 
  theme(
    legend.position = "none",
    plot.margin = margin(t = 0, r = 5, b = 5, l = 5)
  )


plot_stack <- plot.region_nolegend / plot.box_nolegend / plot.rank_nolegend + 
  plot_layout(ncol = 1, heights = c(1, 1.4, 0.7)) +  # Adjust heights if needed
  plot_annotation(tag_levels = list(c("A", "B", "C"))) &  # Add labels A/B/C
  theme(plot.tag = element_text(face = "bold", size = 12))  # Style for labels



# extract legends using cowplot
#----------------
legend_A <- get_legend(
  plot.region + 
    theme(legend.position = "right") + 
    guides(fill = guide_legend(title = "cis SNPs"))
)

legend_BC <- get_legend(
  plot.box + 
    theme(legend.position = "right") + 
    guides(color = guide_legend(title = "Methods"))
)


# combine legends vertically with alignment (ADJUSTED)
#------------
legend_col <- plot_grid(
  legend_A, 
  legend_BC,
  ncol = 1,
  rel_heights = c(0.2,1),  # Minimize spacer height to push legends up
  align = "v",                    # Force vertical alignment
  axis = "lr"                     # Align left/right edges
)

# combine plots and legends (ADJUSTED)
#--------------
final_plot <- plot_grid(
  plot_stack,
  legend_col,
  nrow = 1,
  rel_widths = c(7, 1), 
  align = "h",                   # Horizontal alignment
  axis = "tb"                    # Align top/bottom edges
)


# force legend positioning (ADD THIS)
#-----------------
final_plot


# Save plot
ggsave(plot=final_plot,
       filename = "18_geneRegions_20250202.pdf",
       path = "plot/moreGenes",
       width = 14,
       height = 8,
       units="in",
       dpi = 300)




#
#   Make a summary plot - region plot + rank plot + box plot (03/02/2025)
#   Excluding gene regions with missing data
#   exclude genes: CFB, C1S and GGH
#
#===============================================================================

rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(data.table)
library(ggplot2)
library(patchwork)

load("data/pQTLs_examples/rdata_moreGenes_R2_results.RData")


# exclude gene list
#--------------------
gene.exlist <- c("CFB","C1S","GGH")


#
# make a region plot
#
#-------------------------------------------------


# relevant data
df <- gene.meta %>% 
  filter(! gene %in% gene.exlist) %>% 
  select(gene,
         all_cisvar,
         "non-lead_cisprop",
         lead_cisprop)

head(df)


# convert to long format
df.long <- df %>%
  pivot_longer(cols = c("non-lead_cisprop", lead_cisprop), names_to = "type", values_to = "proportion")

head(df.long)

# ensure the order of genes matches the row number
df.long$gene <- factor(df.long$gene, levels = df$gene)

# rename the type labels
df.long$type <- recode(df.long$type, 
                       `non-lead_cisprop` = "Non-lead", 
                       `lead_cisprop` = "Lead")


# make the plot
plot.region <- ggplot() +
  geom_bar(data=df.long, aes(x = gene, y = proportion, fill = type), stat = "identity") +
  geom_point(data=df, aes(x = gene, y = all_cisvar), color = "black", size = 1, show.legend = FALSE) +
  geom_text(data=df, aes(x = gene, y = all_cisvar, label = all_cisvar), vjust = -1, color = "black", size = 3) +
  scale_y_continuous(
    labels = scales::number_format(scale = 1, accuracy = 1), 
    breaks = seq(0, 100, by = 20)
  )+
  scale_fill_manual(values = c("Non-lead" = "#F8766D", "Lead" = "lightgray")) +
  labs(x="", y = "Proportion (%)", fill = "") +
  ggtitle(NULL) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)  # Rotate x-axis labels
  )

plot.region


#
#  data preparation for rank and boxplot
#
#-------------------------------------------------

# meta data
head(gene.meta)

gene <- gene.meta %>% 
  filter(! gene %in% gene.exlist) %>% 
  select(gene,
         chr,
         all_cisvar,
         nonLead_cisprop='non-lead_cisprop')

gene


# results for lead variant
# head(prune.R2)
lead <- prune.R2 %>% 
  filter(nsnp==1) %>% 
  filter(! gene %in% gene.exlist) %>% 
  select(gene,
         lead=R2_sd)
lead


# results for pruning at 0.1
# head(prune.R2)
prune.0.1 <- prune.R2 %>% 
  filter(r2_thres==0.1) %>%
  filter(! gene %in% gene.exlist) %>% 
  select(gene,
         prune_0.1=R2_sd)
prune.0.1 

# results for pruning at 0.4
# head(prune.R2)
prune.0.4 <- prune.R2 %>% 
  filter(r2_thres==0.4) %>% 
  filter(! gene %in% gene.exlist) %>%
  select(gene,
         prune_0.4=R2_sd)
prune.0.4


# results for cojo
# head(cojo)
cojo <- cojo.R2 %>% 
  filter(collinear==0.1) %>%
  filter(! gene %in% gene.exlist) %>% 
  select(gene,
         cojo=R2_sd)
cojo


# results for susie
head(susie.R2)
susie <- susie.R2 %>%
  filter(! gene %in% gene.exlist) %>% 
  select(gene,
         susie=R2)
susie


# results for pca at 90%
# head(pca.R2)
pca.90 <- pca.R2 %>% 
  filter(ldvar_spec==90) %>% 
  filter(! gene %in% gene.exlist) %>% 
  select(gene,
         pca_90=R2_per)
pca.90


# results for pca at 99%
# head(pca.R2)
pca.99 <- pca.R2 %>% 
  filter(ldvar_spec==99) %>%
  filter(! gene %in% gene.exlist) %>% 
  select(gene,
         pca_99=R2_per)
pca.99



# combine datasets together
dat <- gene %>% 
  left_join(lead, by='gene') %>% 
  left_join(prune.0.1, by='gene') %>% 
  left_join(prune.0.4, by='gene') %>% 
  left_join(cojo, by='gene') %>% 
  left_join(susie, by='gene') %>% 
  left_join(pca.90, by='gene') %>% 
  left_join(pca.99, by='gene')

head(dat)

# sort the dataframe by 
## by proportion of variance explained by the non-lead variants
## by variance by all cis-variants
dat <- dat %>% 
  arrange(nonLead_cisprop, all_cisvar)


dat %>% 
  select(gene,
         lead,
         prune_0.1,
         prune_0.4,
         cojo,
         susie,
         pca_90,
         pca_99)


# normalize the data: normalized by variance explained by the lead variant
dat_matrix <- as.matrix(dat[, c("lead","prune_0.1", "prune_0.4", "cojo", "susie", "pca_90", "pca_99")]) / dat$lead


# combine normalized columns back with the rest of the data frame
dat_norm <- cbind(dat[,c("gene","chr","all_cisvar","nonLead_cisprop")], dat_matrix)


# ensure gene order follows the dataframe's row order
dat_long <- dat_norm %>%
  pivot_longer(cols = lead:pca_99, names_to = "methods", values_to = "R2_norm") %>%
  mutate(
    gene = factor(gene, levels = unique(dat$gene)),  # Set gene levels to ensure x-axis order
    methods = factor(methods, 
                     levels = c("lead", "prune_0.1", "prune_0.4", "cojo", "susie", "pca_90", "pca_99"),
                     labels = c("lead","Pruning (0.1)","Pruning (0.4)","COJO (0.1)","SuSiE","PCA (90%)","PCA (99%)"))
  )

head(dat_long)


# remove the lead variant from the dataframe
dat_long1 <- dat_long %>% 
  filter(methods != "lead")

head(dat_long1)



# Rank R2_norm within each gene
dat_long2 <- dat_long1 %>%
  group_by(gene) %>%
  mutate(rank = dense_rank(desc(R2_norm))) %>%
  ungroup()

head(dat_long2)


# make a rank plot
#===========================================

plot.rank <- ggplot(dat_long2, aes(x = gene, y = rank, group = methods, color = methods)) +
  geom_point(size = 1.5) +                  
  geom_line(size = 0.6) +  # Solid lines, same color as points  
  scale_y_reverse(breaks = seq(1, max(dat_long2$rank, na.rm = TRUE))) +  
  labs(
    x = NULL,
    y = "Rank",
    color = "Methods"
  ) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

plot.rank




# make a box plot
#----------------------------------------------------------------------

plot.box <- ggplot(dat_long2, aes(x = gene, y = R2_norm, color = methods)) +
  geom_boxplot(aes(group = gene), outlier.shape = NA, width = 0.6, alpha = 0.2, color = "black") +  # Box plot per gene
  geom_point(size = 1.5, shape = 16, position = position_jitter(width = 0, height = 0)) +  # Scatter points
  geom_hline(yintercept = 1, linetype = "dashed", color = "black", linewidth = 0.4) +  # Add horizontal line at y = 1
  scale_y_continuous(
    breaks = seq(1, 6, by = 1),  # Set y-axis labels from 1 to 6
    limits = c(min(dat_long2$R2_norm, na.rm = TRUE), max(dat_long2$R2_norm, na.rm = TRUE) + 0.5)  # Ensure all points are visible
  ) +
  labs(
    x = NULL,
    y = "Normalized R2",
    color = "Methods"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)  # Rotate x-axis labels
  )

plot.box



# make the panel graph
#-----------------------------

# remove legends and adjust margins for alignment
#-----------
plot.region_nolegend <- plot.region + 
  theme(
    legend.position = "none",
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.title.x = element_blank(),
    plot.margin = margin(t = 5, r = 5, b = 0, l = 5)
  )

plot.box_nolegend <- plot.box + 
  theme(
    legend.position = "none",
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.title.x = element_blank(),
    plot.margin = margin(t = 0, r = 5, b = 0, l = 5)
  )

plot.rank_nolegend <- plot.rank + 
  theme(
    legend.position = "none",
    plot.margin = margin(t = 0, r = 5, b = 5, l = 5)
  )


plot_stack <- plot.region_nolegend / plot.box_nolegend / plot.rank_nolegend + 
  plot_layout(ncol = 1, heights = c(1.5, 1.5, 0.7)) +  # Adjust heights if needed
  plot_annotation(tag_levels = list(c("A", "B", "C"))) &  # Add labels A/B/C
  theme(plot.tag = element_text(face = "bold", size = 12))  # Style for labels

plot_stack

# extract legends using cowplot
#----------------
legend_A <- get_legend(
  plot.region + 
    theme(legend.position = "right") + 
    guides(fill = guide_legend(title = "cis SNPs"))
)

legend_BC <- get_legend(
  plot.box + 
    theme(legend.position = "right") + 
    guides(color = guide_legend(title = "Methods"))
)


# combine legends vertically with alignment (ADJUSTED)
#------------
legend_col <- plot_grid(
  legend_A, 
  legend_BC,
  ncol = 1,
  rel_heights = c(0.2,1),  # Minimize spacer height to push legends up
  align = "v",                    # Force vertical alignment
  axis = "lr"                     # Align left/right edges
)

# combine plots and legends (ADJUSTED)
#--------------
final_plot <- plot_grid(
  plot_stack,
  legend_col,
  nrow = 1,
  rel_widths = c(7, 1), 
  align = "h",                   # Horizontal alignment
  axis = "tb"                    # Align top/bottom edges
)


# force legend positioning (ADD THIS)
#-----------------
final_plot


# Save plot
ggsave(plot=final_plot,
       filename = "18_geneRegions_20250203.pdf",
       path = "plot/moreGenes",
       width = 14,
       height = 12,
       units="in",
       dpi = 300)



#
#  compute (03/02/2025)
#
#===============================================================================


rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(data.table)
library(ggplot2)
library(patchwork)

load("data/pQTLs_examples/rdata_moreGenes_R2_results.RData")


# exclude gene list
#--------------------
gene.exlist <- c("CFB","C1S","GGH")



gene <- gene.meta %>% 
  filter(! gene %in% gene.exlist) %>% 
  select(gene,
         chr,
         all_cisvar,
         nonLead_cisprop='non-lead_cisprop')

gene


# results for lead variant
# head(prune.R2)
lead <- prune.R2 %>% 
  filter(nsnp==1) %>% 
  filter(! gene %in% gene.exlist) %>% 
  select(gene,
         lead=R2_sd)
lead


# results for pruning at 0.1
# head(prune.R2)
prune.0.1 <- prune.R2 %>% 
  filter(r2_thres==0.1) %>%
  filter(! gene %in% gene.exlist) %>% 
  select(gene,
         prune_0.1=R2_sd)
prune.0.1 

# results for pruning at 0.4
# head(prune.R2)
prune.0.4 <- prune.R2 %>% 
  filter(r2_thres==0.4) %>% 
  filter(! gene %in% gene.exlist) %>%
  select(gene,
         prune_0.4=R2_sd)
prune.0.4


# results for cojo
# head(cojo)
cojo <- cojo.R2 %>% 
  filter(collinear==0.1) %>%
  filter(! gene %in% gene.exlist) %>% 
  select(gene,
         cojo=R2_sd)
cojo


# results for susie
head(susie.R2)
susie <- susie.R2 %>%
  filter(! gene %in% gene.exlist) %>% 
  select(gene,
         susie=R2)
susie


# results for pca at 90%
# head(pca.R2)
pca.90 <- pca.R2 %>% 
  filter(ldvar_spec==90) %>% 
  filter(! gene %in% gene.exlist) %>% 
  select(gene,
         pca_90=R2_per)
pca.90


# results for pca at 99%
# head(pca.R2)
pca.99 <- pca.R2 %>% 
  filter(ldvar_spec==99) %>%
  filter(! gene %in% gene.exlist) %>% 
  select(gene,
         pca_99=R2_per)
pca.99



# combine datasets together
dat <- gene %>% 
  left_join(lead, by='gene') %>% 
  left_join(prune.0.1, by='gene') %>% 
  left_join(prune.0.4, by='gene') %>% 
  left_join(cojo, by='gene') %>% 
  left_join(susie, by='gene') %>% 
  left_join(pca.90, by='gene') %>% 
  left_join(pca.99, by='gene')

head(dat)

# sort the dataframe by 
## by proportion of variance explained by the non-lead variants
## by variance by all cis-variants
dat <- dat %>% 
  arrange(nonLead_cisprop, all_cisvar)


dat %>% 
  select(gene,
         lead,
         prune_0.1,
         prune_0.4,
         cojo,
         susie,
         pca_90,
         pca_99)


# normalize the data: normalized by variance explained by the lead variant
dat_matrix <- as.matrix(dat[, c("lead","prune_0.1", "prune_0.4", "cojo", "susie", "pca_90", "pca_99")]) / dat$lead


# combine normalized columns back with the rest of the data frame
dat_norm <- cbind(dat[,c("gene","chr","all_cisvar","nonLead_cisprop")], dat_matrix)


# ensure gene order follows the dataframe's row order
dat_long <- dat_norm %>%
  pivot_longer(cols = lead:pca_99, names_to = "methods", values_to = "R2_norm") %>%
  mutate(
    gene = factor(gene, levels = unique(dat$gene)),  # Set gene levels to ensure x-axis order
    methods = factor(methods, 
                     levels = c("lead", "prune_0.1", "prune_0.4", "cojo", "susie", "pca_90", "pca_99"),
                     labels = c("lead","Pruning (0.1)","Pruning (0.4)","COJO (0.1)","SuSiE","PCA (90%)","PCA (99%)"))
  )

head(dat_long)


# remove the lead variant from the dataframe
dat_long1 <- dat_long %>% 
  filter(methods != "lead")

head(dat_long1)



# Rank R2_norm within each gene
dat_long2 <- dat_long1 %>%
  group_by(gene) %>%
  mutate(rank = dense_rank(desc(R2_norm))) %>%
  ungroup()

head(dat_long2)



# get summary results
#-------------------------------

rank_summary <- dat_long2 %>%
  group_by(methods) %>%
  summarise(
    avg_rank = mean(rank, na.rm = TRUE),  # Calculate average rank
    median_rank = median(rank, na.rm = TRUE)  # Calculate median rank
  ) %>%
  ungroup()

print(rank_summary)


# > print(rank_summary)
# # A tibble: 6 × 3
# methods       avg_rank median_rank
# <fct>            <dbl>       <int>
# 1 Pruning (0.1)     2.07           2
# 2 Pruning (0.4)     1              1
# 3 COJO (0.1)        3.8            4
# 4 SuSiE             4.93           5
# 5 PCA (90%)         5.67           6
# 6 PCA (99%)         3.53           3



#
# R2 for 15 genes updates (26/02/2025)
#
#===============================================================================


rm(list = ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggpubr)

# Load data
load("data/pQTLs_examples/rdata_moreGenes_R2_results.RData")

# Data management
lead <- prune.R2 %>% 
  select(gene, r2_thres, nsnp, R2_sd) %>% 
  filter(r2_thres == 0) %>%
  mutate(method = "Lead") %>%
  select(gene, method, niv = nsnp, R2 = R2_sd)

prune <- prune.R2 %>% 
  select(gene, r2_thres, nsnp, R2_sd) %>% 
  filter(r2_thres %in% c(0.1, 0.2, 0.4)) %>%
  mutate(method = case_when(
    r2_thres == 0.1 ~ "Pruning (0.1)",
    r2_thres == 0.2 ~ "Pruning (0.2)",
    r2_thres == 0.4 ~ "Pruning (0.4)"
  )) %>%
  select(gene, method, niv = nsnp, R2 = R2_sd)

cojo <- cojo.R2 %>% 
  filter(collinear %in% c(0.1, 0.5, 0.9)) %>%
  mutate(method = case_when(
    collinear == 0.1 ~ "COJO (0.1)",
    collinear == 0.5 ~ "COJO (0.5)",
    collinear == 0.9 ~ "COJO (0.9)"
  )) %>%
  select(gene, method, niv = nsnp, R2 = R2_sd)

pca <- pca.R2 %>% 
  filter(ldvar_spec %in% c(90, 95, 99)) %>%
  mutate(method = case_when(
    ldvar_spec == 90 ~ "PCA (90%)",
    ldvar_spec == 95 ~ "PCA (95%)",
    ldvar_spec == 99 ~ "PCA (99%)"
  )) %>%
  select(gene, method, niv = nPCs, R2 = R2_per)

susie <- susie.R2 %>%
  mutate(method = "SuSiE") %>%
  select(gene, method, niv = nsnp, R2)

dat <- bind_rows(lead, prune, cojo, pca, susie)

# Define desired gene order
# based on the order of median of normalized R2
desired_gene_order <- c("IL17RA", "SDF2", "SAA1", "GRPEL1", "PLOD2", "FGG", 
                        "GDF15", "F2", "AP2A2", "POFUT1", "IL2RA", "CRP", 
                        "SMOC1", "LGALS3BP", "VWA2")

# Process data for plotting
gene.exlist <- c("CFB", "C1S", "GGH")

plot_data <- dat %>%
  filter(!(gene %in% gene.exlist)) %>%
  mutate(gene = factor(gene, levels = desired_gene_order),
         method = factor(method, levels = c("Lead",
                                            "Pruning (0.1)", "Pruning (0.2)", "Pruning (0.4)",
                                            "COJO (0.1)", "COJO (0.5)", "COJO (0.9)",
                                            "PCA (90%)", "PCA (95%)", "PCA (99%)", "SuSiE")),
         method_base = case_when(
           str_detect(method, "Pruning") ~ "Pruning",
           str_detect(method, "COJO") ~ "COJO",
           str_detect(method, "PCA") ~ "PCA",
           TRUE ~ as.character(method)
         ),
         fill_color = case_when(
           method_base == "Lead" ~ "#e6ab22",
           method_base == "Pruning" ~ "#5db7e8",
           method_base == "COJO" ~ "#d66000",
           method_base == "PCA" ~ "#0d76b3",
           method_base == "SuSiE" ~ "#009a71"
         )) %>% 
  group_by(gene) %>%
  mutate(R2_norm = R2 / R2[method == "Lead"]) %>%
  ungroup() %>% 
  arrange(gene, method)

# Plotting
global_y_min <- 0
global_y_max <- ceiling(max(plot_data$R2_norm, na.rm = TRUE) * 10) / 10
global_y_limits <- c(global_y_min, global_y_max)
global_y_breaks <- seq(from = global_y_min, to = global_y_max, by = 2)

plot_gene_panel <- function(gene_name, data, y_limits, y_breaks, show_x_text = FALSE) {
  gene_data <- data %>% filter(gene == gene_name)
  
  pbar_gene <- ggplot(gene_data, aes(x = method, y = R2_norm, fill = fill_color)) +
    geom_bar(stat = "identity") +
    labs(y = gene_name) +
    theme_minimal() +
    theme(
      axis.text.x  = if(show_x_text) element_text(angle = 0, hjust = 0.5, size = 9, face = "bold")
      else element_blank(),
      panel.grid.major.x = element_blank(),
      axis.title.x = element_blank()
    ) +
    scale_fill_identity() +
    scale_x_discrete(labels = ~ gsub(" \\(", "\n(", .), expand = c(0, 0)) +
    scale_y_continuous(limits = y_limits, breaks = y_breaks)
  
  table_data_gene <- gene_data %>%
    mutate(R2_norm = round(R2_norm, 1)) %>% 
    select(method, niv, R2_norm) %>%
    pivot_longer(cols = c("niv", "R2_norm"), names_to = "row_label", values_to = "value")
  
  ptable_gene <- ggplot(table_data_gene, aes(x = method, y = row_label)) +
    geom_tile(fill = "white", color = "black") +
    geom_text(aes(label = value)) +
    scale_y_discrete(limits = c("R2_norm", "niv"), labels = c("Norm R2", "IVs")) +
    scale_x_discrete(expand = c(0, 0)) +
    theme_minimal() +
    theme(
      axis.title   = element_blank(),
      panel.grid   = element_blank(),
      axis.text.x  = element_blank(),
      axis.text.y  = element_text(size = 8, face = "bold"),
      plot.margin  = margin(t = -5, r = 20, b = 0, l = 20)
    )
  
  ggarrange(pbar_gene, ptable_gene, ncol = 1, heights = c(10, 1), align = "v")
}

gene_plots <- lapply(levels(plot_data$gene), function(g) {
  show_x <- g %in% tail(levels(plot_data$gene), 3)
  plot_gene_panel(g, plot_data, y_limits = global_y_limits, y_breaks = global_y_breaks, show_x_text = show_x)
})

final_panel <- ggarrange(plotlist = gene_plots, ncol = 3, nrow = 5)

final_panel_labeled <- annotate_figure(final_panel,
                                       left = text_grob("Normalised R2", rot = 90, vjust = 1, size = 14))

final_panel_labeled

# Save the plot
ggsave(plot = final_panel_labeled,
       filename = "15geneRegions_20250511_R2norm.pdf",
       path = "plot/moreGenes",
       scale = 0.9,
       width = 22,
       height = 21,
       units = "in",
       dpi = 300)




#===============================================================================
#
#   Make a summary plot - region plot + rank plot + box plot (11/05/2025)
#   Excluding gene regions with missing data
#   exclude genes: CFB, C1S and GGH
#
#===============================================================================


#
# box plot byx gene
#
#=========================================================

# Clear workspace and set working directory
rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")

# Load required libraries
library(dplyr)
library(tidyr)
library(data.table)
library(ggplot2)
library(patchwork)

# Load data
load("data/pQTLs_examples/rdata_moreGenes_R2_results.RData")

# Exclude gene list
gene.exlist <- c("CFB", "C1S", "GGH")

# Data preparation for rank and boxplot
# -------------------------------------

# Meta data
gene <- gene.meta %>% 
  filter(!gene %in% gene.exlist) %>% 
  select(gene, chr, all_cisvar, nonLead_cisprop = "non-lead_cisprop")

# Results for lead variant
lead <- prune.R2 %>% 
  filter(nsnp == 1) %>% 
  filter(!gene %in% gene.exlist) %>% 
  select(gene, lead = R2_sd)

# Results for pruning at 0.1
prune.0.1 <- prune.R2 %>% 
  filter(r2_thres == 0.1) %>%
  filter(!gene %in% gene.exlist) %>% 
  select(gene, prune_0.1 = R2_sd)

# Results for pruning at 0.2
prune.0.2 <- prune.R2 %>% 
  filter(r2_thres == 0.2) %>%
  filter(!gene %in% gene.exlist) %>% 
  select(gene, prune_0.2 = R2_sd)

# Results for pruning at 0.4
prune.0.4 <- prune.R2 %>% 
  filter(r2_thres == 0.4) %>% 
  filter(!gene %in% gene.exlist) %>%
  select(gene, prune_0.4 = R2_sd)

# Results for cojo at 0.1
cojo.0.1 <- cojo.R2 %>% 
  filter(collinear == 0.1) %>%
  filter(!gene %in% gene.exlist) %>% 
  select(gene, cojo_0.1 = R2_sd)

# Results for cojo at 0.5
cojo.0.5 <- cojo.R2 %>% 
  filter(collinear == 0.5) %>%
  filter(!gene %in% gene.exlist) %>% 
  select(gene, cojo_0.5 = R2_sd)

# Results for cojo at 0.9
cojo.0.9 <- cojo.R2 %>% 
  filter(collinear == 0.9) %>%
  filter(!gene %in% gene.exlist) %>% 
  select(gene, cojo_0.9 = R2_sd)

# Results for susie
susie <- susie.R2 %>%
  filter(!gene %in% gene.exlist) %>% 
  select(gene, susie = R2)

# Results for pca at 90%
pca.90 <- pca.R2 %>% 
  filter(ldvar_spec == 90) %>% 
  filter(!gene %in% gene.exlist) %>% 
  select(gene, pca_90 = R2_per)

# Results for pca at 95%
pca.95 <- pca.R2 %>% 
  filter(ldvar_spec == 95) %>%
  filter(!gene %in% gene.exlist) %>% 
  select(gene, pca_95 = R2_per)

# Results for pca at 99%
pca.99 <- pca.R2 %>% 
  filter(ldvar_spec == 99) %>%
  filter(!gene %in% gene.exlist) %>% 
  select(gene, pca_99 = R2_per)

# Combine datasets together
dat <- gene %>% 
  left_join(lead, by = "gene") %>% 
  left_join(prune.0.1, by = "gene") %>%
  left_join(prune.0.2, by = "gene") %>%
  left_join(prune.0.4, by = "gene") %>% 
  left_join(cojo.0.1, by = "gene") %>%
  left_join(cojo.0.5, by = "gene") %>%
  left_join(cojo.0.9, by = "gene") %>%
  left_join(susie, by = "gene") %>% 
  left_join(pca.90, by = "gene") %>%
  left_join(pca.95, by = "gene") %>%
  left_join(pca.99, by = "gene")

# Normalize the data: normalized by variance explained by the lead variant
dat_matrix <- as.matrix(dat[, c("lead", "prune_0.1", "prune_0.2", "prune_0.4", 
                                "cojo_0.1", "cojo_0.5", "cojo_0.9",
                                "susie", "pca_90", "pca_95", "pca_99")]) / dat$lead

# Combine normalized columns back with the rest of the data frame
dat_norm <- cbind(dat[, c("gene", "chr", "all_cisvar", "nonLead_cisprop")], dat_matrix)

# Pivot data to long format
dat_long <- dat_norm %>%
  pivot_longer(cols = lead:pca_99, names_to = "methods", values_to = "R2_norm") %>%
  mutate(
    gene = factor(gene, levels = unique(dat$gene)),
    methods = factor(methods, 
                     levels = c("lead", "prune_0.1", "prune_0.2", "prune_0.4", 
                                "cojo_0.1", "cojo_0.5", "cojo_0.9",
                                "susie", "pca_90", "pca_95", "pca_99"),
                     labels = c("lead", "Pruning (0.1)", "Pruning (0.2)", "Pruning (0.4)",
                                "COJO (0.1)", "COJO (0.5)", "COJO (0.9)",
                                "SuSiE", "PCA (90%)", "PCA (95%)", "PCA (99%)"))
  )

# Remove the lead variant from the dataframe
dat_long1 <- dat_long %>% 
  filter(methods != "lead")

# Calculate the median R2_norm for each gene and order by median
median_order <- dat_long1 %>%
  group_by(gene) %>%
  summarise(median_R2 = median(R2_norm, na.rm = TRUE)) %>%
  arrange(median_R2) %>% 
  pull(gene)

# Reorder genes based on median R2_norm
dat_long2 <- dat_long1 %>%
  mutate(gene = factor(gene, levels = median_order))

# Create boxplot with customized colors and shapes
# -----------------------------------------------

# Define legend order, colors, and shapes
method_breaks <- c("Pruning (0.1)", "Pruning (0.2)", "Pruning (0.4)",
                   "COJO (0.1)", "COJO (0.5)", "COJO (0.9)",
                   "PCA (90%)", "PCA (95%)", "PCA (99%)",
                   "SuSiE")

method_colors <- c("Pruning (0.1)" = "#5db7e8",
                   "Pruning (0.2)" = "#5db7e8",
                   "Pruning (0.4)" = "#5db7e8",
                   "COJO (0.1)" = "#d66000",
                   "COJO (0.5)" = "#d66000",
                   "COJO (0.9)" = "#d66000",
                   "PCA (90%)" = "#0d76b3",
                   "PCA (95%)" = "#0d76b3",
                   "PCA (99%)" = "#0d76b3",
                   "SuSiE" = "#009a71")

method_shapes <- c("Pruning (0.1)" = 16,  # Dot
                   "Pruning (0.2)" = 18,  # Diamond
                   "Pruning (0.4)" = 17,  # Triangle
                   "COJO (0.1)" = 16,     # Dot
                   "COJO (0.5)" = 18,     # Diamond
                   "COJO (0.9)" = 17,     # Triangle
                   "PCA (90%)" = 16,      # Dot
                   "PCA (95%)" = 18,      # Diamond
                   "PCA (99%)" = 17,      # Triangle
                   "SuSiE" = 16)          # Dot

# Create the boxplot
plot.box <- ggplot(dat_long2, aes(x = gene, y = R2_norm)) +
  geom_boxplot(aes(group = gene), outlier.shape = NA, width = 0.6, alpha = 0.2, color = "black") +
  geom_point(aes(color = methods, shape = methods), size = 1.5, position = position_jitter(width = 0, height = 0)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "black", linewidth = 0.4) +
  scale_y_continuous(
    breaks = seq(1, 6, by = 1),
    limits = c(min(dat_long2$R2_norm, na.rm = TRUE), max(dat_long2$R2_norm, na.rm = TRUE) + 0.5)
  ) +
  scale_color_manual(
    breaks = method_breaks,
    values = method_colors
  ) +
  scale_shape_manual(
    breaks = method_breaks,
    values = method_shapes
  ) +
  labs(
    x = NULL,
    y = "Normalized R2",
    color = "Methods",
    shape = "Methods"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1)
  )

# Display the plot
plot.box


# save box plot
ggsave(plot=plot.box,
       filename = "15geneRegions_20250511_byGene.pdf",
       path = "plot/moreGenes",
       scale = 0.9,
       width = 10,
       height = 5,
       units="in",
       dpi = 300)


# make a box plot by method ranking
#----------------------------------------------------------------------


#
# rank plot
#
#------------------------------------------------------

# Compute ranks for each method within each gene
dat_long3 <- dat_long1 %>%
  group_by(gene) %>%
  mutate(rank_R2 = rank(-R2_norm, ties.method = "average")) %>%
  ungroup()

# Create a new column for split labels
dat_long3 <- dat_long3 %>%
  mutate(methods_split = str_replace(methods, " \\(", "\n("))

# Calculate median ranks for ordering methods
median_ranks <- dat_long3 %>%
  group_by(methods, methods_split) %>%  # Include methods_split for mapping
  summarise(median_rank = median(rank_R2, na.rm = TRUE), .groups = "drop") %>%
  arrange(median_rank)

# Get the ordered methods_split for x-axis
ordered_methods_split <- median_ranks$methods_split

# Reorder the methods_split factor
dat_long3$methods_split <- factor(dat_long3$methods_split, levels = ordered_methods_split)

# Create the boxplot with bold x-axis ticks
rank_plot <- ggplot(dat_long3, aes(x = methods_split, y = rank_R2)) +
  geom_boxplot() +
  scale_y_reverse(breaks = 1:10, limits = c(10, 1)) +  # Reverse y-axis, show all ticks 1 to 10
  labs(
    x = NULL,
    y = "Rank by normalized R2",
    title = NULL
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5, face = "bold")  # Bold x-axis labels
  )

# Display the plot
rank_plot




# save box plot
ggsave(plot=rank_plot,
       filename = "15geneRegions_20250511_byMethod.pdf",
       path = "plot/moreGenes",
       scale = 0.9,
       width = 10,
       height = 5,
       units="in",
       dpi = 300)


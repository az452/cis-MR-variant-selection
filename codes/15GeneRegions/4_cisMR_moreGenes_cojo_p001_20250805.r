

# OVERVIEW: COJO approach to compute R2 for 18 gene regions
#
# 1) in R, prepare snplist and summary stats file for COJO analysis
#
# 2) In the terminal, run COJO to identify IV
#
# 3) in R, compute R2 across different collinear parameter
#
#===============================================================================



#
# 1) in R, prepare snplist and summary stats file for COJO analysis
#
#===============================================================================

setwd("/rds/user/az452/hpc-work/cisMR_iv/")
rm(list=ls())
library(stringr)
library(dplyr)
library(tidyr)
library(data.table)


# obtain the gene list, used for the loop
load("data/pQTLs_examples/rdata_moreGenes_R2.RData")

# gene list
gene <- gene.meta %>% 
  pull(gene) %>% 
  unique()


for(i in 1:length(gene)) { # loop through 18 gene regions
  
  #  i <- 1 # gene = IL2RA, from chromosome 10
  
  # obtain snp list from the harmonized summary stats file
  #-----------------------------------------------------------------------------
  # load in the harmonized summary stats file
  filename0 <- paste0("data/pQTLs_examples/",gene[i],".RData")
  load(filename0)
  
  # snplist
  snplist <- summary.harm %>% 
    pull(snpid)
  
  head(snplist)
  length(snplist)
  
  # subset the snp list in the bim file
  filename1 <- paste0("data/pQTLs_examples/",gene[i],"_plink.bim")
  ukb.meta <- fread(filename1,
                    header=F,
                    sep="\t")
  
  snplist.bim <- ukb.meta %>%
    rename(chr=V1,
           rsid=V2,
           grch37=V4,
           ea=V5,
           nea=V6) %>%
    mutate(snpid=paste0(chr,":",grch37,"_",ea,"_",nea)) %>%
    filter(snpid %in% snplist) %>% 
    pull(rsid)
  
  head(snplist.bim)
  length(snplist.bim)
  
  
  # format summary stats file for COJO analysis
  #-----------------------------------------------------------------------------
  # rsid in the bim file
  rsid.bim <- ukb.meta %>%
    rename(chr=V1,
           rsid=V2,
           grch37=V4,
           ea=V5,
           nea=V6) %>%
    mutate(snpid=paste0(chr,":",grch37,"_",ea,"_",nea)) %>%
    filter(snpid %in% snplist) %>% 
    dplyr::select(snpid,rsid)
  
  head(rsid.bim)
  head(rsid.bim)
  
  # make sure rsid in the formatted summary stats file = bim file
  summary.cojo <- summary.harm %>% 
    left_join(rsid.bim,by="snpid") %>% 
    dplyr::select(SNP=rsid.y,
                  A1=ea,
                  A2=nea,
                  freq=eaf,
                  b,
                  se,
                  p,
                  N=n)
  
  dim(summary.cojo)
  head(summary.cojo)
  
  
  # write out files
  #-----------------------------------------------------------------------------
  ## snplist
  filename2 <- paste0("data/pQTLs_examples/",gene[i],".cojosnplist")
  write.table(snplist.bim,
              filename2,
              quote = F,
              sep = "\t",
              row.names = F,
              col.names = F)
  
  
  ## summary stats file
  filename3 <- paste0("data/pQTLs_examples/",gene[i],".ma")
  write.table(summary.cojo,
              filename3,
              quote = F,
              sep = "\t",
              row.names = F,
              col.names = T)
  
  
  # print out the progress message
  print(paste0(gene[i],": ",i,"/",length(gene)," genes are done"))
  
}



# 2) In the terminal, run COJO to identify IV
#
# input data:
# 1) individual-level genotyping data
# 2) snp list
# 4) snp-exposure summary stats
#===============================================================================


# see 4_cisMR_moreGenes_cojo.bash version of the script

cd  ~/rds/hpc-work/cisMR_iv/data/pQTLs_examples

gene=("IL2RA" "GRPEL1" "FGG" "SDF2" "CFB" "POFUT1" "C1S" "PLOD2" "CRP" "SAA1" "IL17RA" "GGH" "F2" "GDF15" "LGALS3BP" "SMOC1" "AP2A2" "VWA2")
collinear=(0.1 0.2 0.3 0.4 0.5 0.6 0.7 0.8 0.9)

# loop through genes
for i in "${!gene[@]}"
do
# loop through collinear parameters
for j in "${collinear[@]}"
do

./gcta-1.94.1 --bfile ~/rds/hpc-work/cisMR_iv/data/pQTLs_examples/${gene[i]}_plink \
--extract ~/rds/hpc-work/cisMR_iv/data/pQTLs_examples/${gene[i]}.cojosnplist \
--cojo-file ~/rds/hpc-work/cisMR_iv/data/pQTLs_examples/${gene[i]}.ma \
--cojo-slct \
--cojo-p 1e-3 \
--cojo-collinear ${j} \
--out ~/rds/hpc-work/cisMR_iv/data/pQTLs_examples/${gene[i]}_p0.001_collinear${j} 

done
done



#
# 3) in R, compute R2
#
#===============================================================================

rm(list = ls())
setwd("/home/az452/rds/hpc-work/cisMR_iv")
library(tidyr)
library(dplyr)
library(data.table)
source("script/function_instruments.R")



# Define gene list and collinearity parameters
gene_list <- c("IL2RA", "GRPEL1", "FGG", "SDF2", "CFB", "POFUT1", "C1S", "PLOD2", 
               "CRP", "SAA1", "IL17RA", "GGH", "F2", "GDF15", "LGALS3BP", "SMOC1", 
               "AP2A2", "VWA2")

# collinear list
co_list <- seq(0.1, 0.9, by = 0.1)

# Loop through each gene
for (i in 1:length(gene_list)) {
  
  # Load summary statistics for the current gene
  filename0 <- paste0("data/pQTLs_examples/", gene_list[i], ".RData")
  load(filename0)
  
  # Initialize cojo.snplist with rsid from summary.harm
  cojo.snplist <- summary.harm %>%
    dplyr::select(rsid)
  
  head(cojo.snplist)
  dim(cojo.snplist)
  
  # Initialize containers for results
  cojo_list <- list()  # List to collect COJO results for each collinearity parameter
  nsnp <- numeric(length(co_list))  # Vector for number of SNPs
  R2_sd <- numeric(length(co_list))  # Vector for R2 values
  
  # Loop through each collinearity parameter
  for (j in 1:length(co_list)) {
    
    # Load COJO results for the current gene and collinearity parameter
    filename1 <- paste0("data/pQTLs_examples/", gene_list[i], "_p0.001_collinear", 
                        co_list[j], ".jma.cojo")
    cojo.temp <- fread(filename1, header = TRUE, sep = "\t")
    
    # Add collinearity parameter to the COJO data
    cojo.temp$collinear <- co_list[j]
    
    head(cojo.temp)
    dim(cojo.temp)
    
    # Store COJO results in the list
    cojo_list[[j]] <- cojo.temp
    
    # Extract SNP list from COJO results
    snplist <- cojo.temp$SNP
    
    # Update cojo.snplist with collinearity indicator
    cojo.snplist <- cojo.snplist %>%
      mutate(!!paste0("collinear", co_list[j]) := if_else(rsid %in% snplist, 1, 0))
    
    head(cojo.snplist)
    dim(cojo.snplist)
    table(pull(cojo.snplist, paste0("collinear", co_list[j])))
    
    # Subset summary stats and LD matrix to COJO SNPs
    select <- which(summary.harm$rsid %in% snplist)
    summary_harm_subset <- summary.harm[select, ]
    ld_subset <- ld[select, select]
    
    dim(summary_harm_subset)
    dim(ld_subset)
    

    # Prepare data for R2 computation
    rho <- as.matrix(ld_subset)  # LD matrix
    bx <- summary_harm_subset$b  # Beta coefficients
    bxse <- summary_harm_subset$se  # Standard errors
    n <- summary_harm_subset$n  # Sample sizes


    # Compute R2
    result <- instruments(bx = bx,
                          sx = bxse,
                          ld = rho,
                          n = min(n))
    R2_sd[j] <- result$Rsq * 100
    nsnp[j] <- length(snplist)

    print(paste0("gene=", gene_list[i], ", collinear=", co_list[j], " is done"))

  }


  # results processing
  #-------------------------
  
  # Combine COJO results for the current gene
  cojo.results <- bind_rows(cojo_list)
  
  head(cojo.results)
  dim(cojo.results)
  
  # Add SNP metadata to cojo.snplist
  cojo.snplist <- summary.harm %>%
    dplyr::select(gene, snpid, rsid, b, se, p) %>%
    left_join(cojo.snplist, by = "rsid")
  
  head(cojo.snplist)
  dim(cojo.snplist)
  
  # Organize R2 results into a data frame
  cojo.R2 <- data.frame(
    gene = rep(gene_list[i], length(co_list)),
    collinear = co_list,
    nsnp = nsnp,
    R2_sd = R2_sd
  )
  
  head(cojo.R2)
  dim(cojo.R2)
  
  # Save results for the current gene
  filename2 <- paste0("data/pQTLs_examples/", gene_list[i], "_cojo_results_20250805.RData")
  save(gene.meta, cojo.results, cojo.snplist, cojo.R2, file = filename2)
  
}




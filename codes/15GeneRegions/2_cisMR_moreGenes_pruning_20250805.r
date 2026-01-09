
#===============================================================================
#
# Script for pruning approach to compute R2
#
#===============================================================================


# load in relevant libraries
rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
source("script/function_instruments.R")



# Algorithm for selecting IV
#-------------------------------------------------------------------------------
# 1. restrict to SNPs with p < 0.001
# 2. select the SNP with the lowest p value
# 3. fix on this SNP, remove SNPs have a correlation > threshold, including itself (by setting their p values = 1)
# 4. iterate step 2-4, until no SNPs with p values < 0.001

# link slurm task ids with gene list
#-------------------------------------------------

# slurm task id
task_id <- as.numeric(Sys.getenv("SLURM_ARRAY_TASK_ID", unset=1))

# gene list
gene_list <- c("IL2RA", "GRPEL1", "FGG", "SDF2", "CFB", "POFUT1", "C1S", "PLOD2", "CRP", "SAA1", "IL17RA", "GGH", "F2", "GDF15", "LGALS3BP", "SMOC1", "AP2A2","VWA2")

# load in the summary data and ld data
filename <- paste0("data/pQTLs_examples/", gene_list[task_id], ".RData")
load(filename)


#filename <- paste0("data/pQTLs_examples/", "CFB", ".RData")
#load(filename)


# restrict to SNPs with p values < 0.001
#-------------------------------------------------------------------------------

# restriction on summary stats
summary.harm <- summary.harm[summary.harm$p<0.001,]

# restriction on ld matrix
snplist <- summary.harm$snpid
ld <- ld[snplist,snplist]

# check and remove SNPs with missing correlation in ld matrix
#-------------------------------------------------------------------------------

## make all non-nan elements 1, easier to identify rows and columns with entire nans
ld_ck <- as.matrix(ld)
ld_ck[!is.nan(ld_ck)] <- 1

## row sum, rows with entire nan will be zero 
ld_ck.row <- rowSums(ld_ck, na.rm = TRUE)

## column sum, columns with entire nan will be zero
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
  snplist <- snplist[-omit]
  ld <- ld[-omit,-omit]
}


# data preparation
#-------------------------------------------------------------------------------

# ld matrix
rho <- as.matrix(ld)

# beta for snp-exp
bx <- summary.harm$b 

# se for snp-exp
bxse <- summary.harm$se

# sample size for each snp
n <- summary.harm$n

# snp list, used to collect snp list using different pruning threshold
prune.snplist <- data.frame(snpid = summary.harm$snpid)

# initial set up 
nsnp <- NULL # set up a container to collect number of snps at each r2 threshold
R2_sd <- NULL # set up a container to collect R2 at each r2 threshold, assuming exp has been standardized


r2.thres <- seq(0,0.8,by=0.02)
set.seed(496)         # for reproducibility

for(i in 1:length(r2.thres)) {  # iterate through an array of r2 thresholds
  
  # SNP selection at each r2 threshold
  #-----------------------------------------------------------------------------
  # initial setup
  select = NULL  # vector to store selected SNPs
  thres = sqrt(r2.thres[i]) # threshold for correlation
  pvalue <- summary.harm$p  # pvalue is modified at each iteration, so need to update it for the new iteration
  zscore <- abs(summary.harm$b/summary.harm$se) # zscore is modified at each iteration, so need to update it for the new iteration
  j = 1          # counter for the selected SNPs
  
  while (min(pvalue) < 0.001) {
    
    # find indices with the maximum zscore (i.e. = minimum p-value)
    maxi = which(zscore == max(zscore))
    
    if (length(maxi) > 1) {
      # if there is a tie, randomly select one of the tied SNPs
      maxi_select = sample(maxi, 1)
    } else {
      # if there is no tie, select the single SNP
      maxi_select = maxi
    }
    
    # store the index of the selected SNP
    select[j] = maxi_select
    
    # set p-values of highly correlated SNPs (including itself) to 1
    pvalue[which( abs(rho[maxi_select,]) > thres )] <- 1
    
    # set z-values of highly correlated SNPs (including itself) to 0
    zscore[which( abs(rho[maxi_select,]) > thres )] <- 0
    
    # increment the counter
    j = j + 1
    
  } # end of while loop
  
  # compute R2 at each r2 threshold
  #-----------------------------------------------------------------------------
  
  rho_select <- rho[select, select]
  
  result <- instruments(
    bx = bx[select],
    sx = bxse[select],
    ld = rho_select,
    n  = min(n[select])
  )
 
  R2_sd[i] <- result$Rsq * 100
  nsnp[i] <- length(bx[select])
  
  
  # update snp list at each r2 threshold
  #-----------------------------------------------------------------------------
  
  # obtain the iv snp list after the pruning process
  snplist_select <- summary.harm$snpid[select]
  
  # create a new column for the current r2 threshold and mark the pruned snps
  prune.snplist[,paste0("r2_", r2.thres[i])] <- ifelse(prune.snplist$snpid %in% snplist_select, 1, 0)
  
} # end of the for loop for r2 threshold


# organize the results for snp list
#-------------------------------------------------------------------------------
prune.snplist <- merge(
  summary.harm[, c("gene", "snpid", "rsid", "b", "se", "p")],
  prune.snplist,
  by = "snpid"
)

# organize the results for R2
#-------------------------------------------------------------------------------

# obtain gene name
gene <- summary.harm$gene[1]

prune.R2 <- data.frame(
  gene = rep(gene, length(nsnp)),
  r2_thres = r2.thres,
  nsnp = nsnp,
  R2_sd = R2_sd
)



# write out results
#-------------------------------------------------------------------------------

filename1 <- paste0("data/pQTLs_examples/",gene_list[task_id],"_prune_results_20250805.RData")
save(
  gene.meta,
  prune.snplist,
  prune.R2,
  file = filename1
)




#===============================================================================
#
# Script for pruning approach to compute R2
#
#===============================================================================

# Load in relevant libraries
rm(list = ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
source("script/function_instruments.R")


# Algorithm for selecting IV
#-------------------------------------------------------------------------------
# 1. Restrict to SNPs with p < 0.001
# 2. Select the SNP with the lowest p value (highest z-score)
# 3. Only select the SNP if it improves adjusted R2 and does not make LD matrix singular
# 4. Fix on this SNP, remove SNPs have a correlation > threshold, including itself (by setting their p values = 1)
# 5. Iterate step 2-4, until no SNPs with p values < 0.001


# Link slurm task ids with gene list
#-------------------------------------------------

# Slurm task id
task_id <- as.numeric(Sys.getenv("SLURM_ARRAY_TASK_ID", unset = 1))

# Gene list
gene_list <- c("IL2RA", "GRPEL1", "FGG", "SDF2", "CFB", "POFUT1", "C1S", "PLOD2", "CRP", "SAA1", "IL17RA", "GGH", "F2", "GDF15", "LGALS3BP", "SMOC1", "AP2A2", "VWA2")

# Load in the summary data and ld data
filename <- paste0("data/pQTLs_examples/", gene_list[task_id], ".RData")
load(filename)

# Restrict to SNPs with p values < 0.001
#-------------------------------------------------------------------------------

# Restriction on summary stats
summary.harm <- summary.harm[summary.harm$p < 0.001, ]

# Restriction on ld matrix
snplist <- summary.harm$snpid
ld <- ld[snplist, snplist]

# Check and remove SNPs with missing correlation in ld matrix
#-------------------------------------------------------------------------------

## Make all non-nan elements 1, easier to identify rows and columns with entire nans
ld_ck <- as.matrix(ld)
ld_ck[!is.nan(ld_ck)] <- 1

## Row sum, rows with entire nan will be zero 
ld_ck.row <- rowSums(ld_ck, na.rm = TRUE)

## Column sum, columns with entire nan will be zero
ld_ck.col <- colSums(ld_ck, na.rm = TRUE)

## When the row index = column index
row.ind <- which(ld_ck.row == 0)
col.ind <- which(ld_ck.col == 0)

if (length(row.ind) != 0) {
  omit <- row.ind
} else {
  omit <- NULL
}

## Update the input data
if (length(omit) != 0) {
  summary.harm <- summary.harm[-omit, ]
  snplist <- snplist[-omit]
  ld <- ld[-omit, -omit]
}

# Data preparation
#-------------------------------------------------------------------------------

# LD matrix
rho <- as.matrix(ld)

# Beta for snp-exp
bx <- summary.harm$b 

# SE for snp-exp
bxse <- summary.harm$se

# MAF for snp
maf <- summary.harm$maf

# Sample size for each snp
n <- summary.harm$n

# P value
# pvalue <- summary.harm$p

# (Absolute) z score for snp-exp association
# zscore <- abs(summary.harm$b / summary.harm$se)

# SNP list, used to collect snp list using different pruning threshold
prune.snplist <- data.frame(snpid = summary.harm$snpid)


# Set up pruning process with r2 thresholds
r2.thres <- seq(0, 0.8, by = 0.02)
set.seed(496)

# Initial set up 
nsnp <- numeric(length(r2.thres)) # Container for number of SNPs at each r2 threshold
R2_sd <- numeric(length(r2.thres)) # Container for R2 at each r2 threshold
epsilon_vec <- numeric(length(r2.thres)) # Container for epsilon values

for (i in 1:length(r2.thres)) {
  
  # Initial setup
  select <- integer(0)  # Changed from NULL for consistency
  thres <- sqrt(r2.thres[i])
  pvalue <- summary.harm$p
  zscore <- abs(summary.harm$b / summary.harm$se)
  j <- 1
  prev_adj_R2 <- -Inf  # track best adjusted R² so far
  
  while (min(pvalue) < 0.001) {
    
    maxi <- which(zscore == max(zscore))
    maxi_select <- if (length(maxi) > 1) sample(maxi, 1) else maxi
    
    # Test adding it
    temp_select <- c(select, maxi_select)
    
    # Compute adjusted R² for temp_select, but only if LD matrix is non-singular
    rho_temp <- rho[temp_select, temp_select]
    
    # Check for singularity, exclude the SNP if LD matrix is singular 
    if (inherits(try(chol(rho_temp), silent = TRUE), "try-error")) {
      pvalue[maxi_select] <- 1  # Exclude this SNP
      zscore[maxi_select] <- 0
      next
    }
    
    # Compute adjusted R2
    result <- instruments(bx = bx[temp_select], 
                          sx = bxse[temp_select],
                          ld = rho_temp,
                          n = min(n[temp_select]))
    
    adjusted_R2 <- result$adj.Rsq


    # Only accept this SNP if adjusted R² improves
    if (adjusted_R2 > prev_adj_R2) {
      select[j] <- maxi_select
      prev_adj_R2 <- adjusted_R2
      pvalue[abs(rho[maxi_select, ]) > thres] <- 1
      zscore[abs(rho[maxi_select, ]) > thres] <- 0
      j <- j + 1
    } else {
      pvalue[maxi_select] <- 1  # Exclude this SNP
      zscore[maxi_select] <- 0
      next
    }
  } # end while


  # Compute R2
  rho_select <- rho[select, select]
  result <- instruments(bx = bx[select],
                        sx = bxse[select],
                        ld = rho_select,
                        n = min(n[select]))
  R2_sd[i] <- result$Rsq * 100
  nsnp[i]  <- length(bx[select])


} # end of the for loop for r2 threshold

# Organize the results for snp list
#-------------------------------------------------------------------------------
prune.snplist <- merge(
  summary.harm[, c("gene", "snpid", "rsid", "b", "se", "p")],
  prune.snplist,
  by = "snpid"
)

# Organize the results for R2
#-------------------------------------------------------------------------------

# Obtain gene name
gene <- summary.harm$gene[1]

prune.R2 <- data.frame(
  gene = rep(gene, length(nsnp)),
  r2_thres = r2.thres,
  nsnp = nsnp,
  R2_sd = R2_sd
)

# Write out results
#-------------------------------------------------------------------------------

filename1 <- paste0("data/pQTLs_examples/", gene_list[task_id], "_pruneAdjR2_results_20250805.RData")
save(
  gene.meta,
  prune.snplist,
  prune.R2,
  file = filename1
)

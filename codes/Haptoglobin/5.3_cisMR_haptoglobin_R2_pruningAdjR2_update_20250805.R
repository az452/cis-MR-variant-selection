

#===============================================================================
#
# Pruning approach to compute R2 for Haptoglobin
#
#===============================================================================


rm(list = ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
source("script/function_instruments.R")


# Load and prepare the main dataset
load("data/haptoglobin/rdata_haptoglobin_20241009.RData")

# Create initial SNP list for pruning analysis
prune.snplist <- snp.exp %>% 
  select(rsid, bx = beta, bxse = se, p)

# Filter to retain only SNPs with P < 0.001
rest <- which(snp.exp$p < 0.001)
snp.exp <- snp.exp[rest, ]
ld <- as.matrix(ldmatrix)[rest, rest]

# Verify alignment of SNP IDs with LD matrix
stopifnot(all(
  paste0(snp.exp$rsid, ".", snp.exp$ea, ".", snp.exp$nea)
  == colnames(ld)
))

# Extract necessary data for pruning R2 computation
rho  <- ld
bx   <- snp.exp %>% pull(beta)
bxse <- snp.exp %>% pull(se)
n    <- snp.exp %>% pull(n)

# Set up pruning process with r2 thresholds
r2.thres    <- seq(0, 0.8, by = 0.02)
set.seed(496)

# Initialize result vectors
nsnp        <- numeric(length(r2.thres))
R2_sd       <- numeric(length(r2.thres))
epsilon_vec <- numeric(length(r2.thres))

for(i in seq_along(r2.thres)) {
  thres  <- sqrt(r2.thres[i])
  pvalue <- snp.exp$p
  zscore <- abs(snp.exp$beta / snp.exp$se)
  select  <- integer(0)
  prev_adj_R2 <- -Inf
  
  # iterative pruning
  while(min(pvalue) < 0.001) {
    # pick SNP with highest Z
    idx_max    <- which(zscore == max(zscore))
    sel        <- if(length(idx_max) > 1) sample(idx_max, 1) else idx_max
    
    temp_sel <- c(select, sel)
    rho_sel  <- rho[temp_sel, temp_sel]
    
    # ensure positive-definite: skip SNP if singular
    if(inherits(try(chol(rho_sel), silent = TRUE), "try-error")) {
      pvalue[sel] <- 1
      zscore[sel] <- 0
      next
    }
    
    # Compute adjusted R2
    result <- instruments(bx = bx[temp_sel], sx = bxse[temp_sel], ld = rho_sel, n = min(n[temp_sel]))
    adj_R2 <- result$adj.Rsq
    
    if (adj_R2 > prev_adj_R2) {
      # accept SNP
      select      <- temp_sel
      prev_adj_R2 <- adj_R2
      # exclude highly correlated SNPs
      mask        <- abs(rho[sel, ]) > thres
      pvalue[mask] <- 1
      zscore[mask] <- 0
    } else {
      # exclude this SNP and continue
      pvalue[sel] <- 1
      zscore[sel] <- 0
      next
    }
  }
  
  # final metrics for this threshold
  if (length(select) > 0) {
    rho_sel <- rho[select, select]
    epsilon <- 0
    chol_out <- try(chol(rho_sel), silent = TRUE)
    if (inherits(chol_out, "try-error")) {
      eig        <- eigen(rho_sel, symmetric = TRUE)$values
      lambda_min <- min(eig)
      if (lambda_min <= 0) epsilon <- -lambda_min + 1e-8
      rho_sel    <- rho_sel + diag(epsilon, nrow(rho_sel))
    }
    epsilon_vec[i] <- epsilon
    
    # Compute R2 using instruments() with possibly adjusted rho_sel
    result <- instruments(bx = bx[select], sx = bxse[select], ld = rho_sel, n = min(n[select]))
    R2_sd[i] <- result$Rsq * 100
    nsnp[i] <- length(select)
    
    snps_sel <- snp.exp$rsid[select]
    prune.snplist[, paste0("r2_", r2.thres[i])] <-
      as.integer(prune.snplist$rsid %in% snps_sel)
  } else {
    # no SNPs selected at this threshold
    epsilon_vec[i] <- 0
    R2_sd[i]       <- 0
    nsnp[i]        <- 0
    prune.snplist[, paste0("r2_", r2.thres[i])] <- 0
  }
}

# Organize and save results
prune.R2 <- data.frame(
  r2_thres = r2.thres,
  nsnp     = nsnp,
  R2sd_per = R2_sd,
  epsilon  = epsilon_vec
)

# Rename for consistency
pruneAdjR2.R2      <- prune.R2
pruneAdjR2.snplist <- prune.snplist

pruneAdjR2.R2


# load existing results
load("data/haptoglobin/rdata_haptoglobin_R2_20250805.RData")

# update the results
save(prune.snplist, prune.R2,
     pca.snplist, pca.R2, 
     cojo.p001.results, cojo.p001.snplist, cojo.p001.R2, 
     susie.results, susie.snplist, susie.R2,
     susie.R2.bma,
     pruneAdjR2.snplist, pruneAdjR2.R2,
     file = "data/haptoglobin/rdata_haptoglobin_R2_20250805.RData")


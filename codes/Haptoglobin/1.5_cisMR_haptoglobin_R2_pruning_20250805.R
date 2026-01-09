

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
stopifnot(all(paste0(snp.exp$rsid, ".", snp.exp$ea, ".", snp.exp$nea) == colnames(ld)))

# Extract necessary data for pruning R2 computation
rho <- ld
bx <- snp.exp %>% pull(beta)
bxse <- snp.exp %>% pull(se)
zscore <- abs(snp.exp$beta / snp.exp$se)
n <- snp.exp %>% pull(n)

# Set up pruning process with r2 thresholds
r2.thres <- seq(0, 0.8, by = 0.02)
set.seed(496)

# Initialize result vectors
nsnp <- numeric(length(r2.thres))
R2_sd <- numeric(length(r2.thres))
epsilon_vec <- numeric(length(r2.thres))

# Iterate over r2 thresholds for pruning
for(i in 1:length(r2.thres)) {
  select <- NULL  
  thres <- sqrt(r2.thres[i])
  pvalue <- snp.exp$p  
  zscore <- abs(snp.exp$beta / snp.exp$se)
  j <- 1
  
  # Prune SNPs iteratively based on z-score and correlation threshold
  while (min(pvalue) < 0.001) {
    maxi <- which(zscore == max(zscore))
    maxi_select <- if (length(maxi) > 1) sample(maxi, 1) else maxi
    select[j] <- maxi_select
    pvalue[which(abs(rho[maxi_select, ]) > thres)] <- 1
    zscore[which(abs(rho[maxi_select, ]) > thres)] <- 0
    j <- j + 1
  }
  
  # Handle selected SNPs and compute R2 using instruments()
  if (length(select) > 0) {
    rho_select <- rho[select, select]
    # epsilon <- 0
    # cholout <- try(chol(rho_select), silent = TRUE)
    # if (inherits(cholout, "try-error")) {
    #   eig <- eigen(rho_select, symmetric = TRUE)$values
    #   lambda_min <- min(eig)
    #   if (lambda_min <= 0) {
    #     epsilon <- -lambda_min + 1e-8
    #     rho_select <- rho_select + diag(epsilon, nrow(rho_select))
    #   }
    # }
    # epsilon_vec[i] <- epsilon
    
    # Compute R2
    result <- instruments(bx = bx[select], sx = bxse[select], ld = rho_select, n = min(n[select]))
    R2_sd[i] <- result$Rsq * 100
    nsnp[i] <- length(select)
    
    snplist_select <- snp.exp$rsid[select]
    prune.snplist[, paste0("r2_", r2.thres[i])] <- ifelse(prune.snplist$rsid %in% snplist_select, 1, 0)
    
  } else {
#    epsilon_vec[i] <- 0
    R2_sd[i] <- 0
    nsnp[i] <- 0
    prune.snplist[, paste0("r2_", r2.thres[i])] <- 0
  }
}

# Organize and display the results
# prune.R2 <- data.frame(r2.thres, nsnp, R2_sd, epsilon_vec)
# colnames(prune.R2) <- c("r2_thres", "nsnp", "R2sd_per", "epsilon")


prune.R2 <- data.frame(r2.thres, nsnp, R2_sd)
colnames(prune.R2) <- c("r2_thres", "nsnp", "R2sd_per")

prune.R2


# Write out results
save(prune.snplist,
     prune.R2,
     file = "data/haptoglobin/rdata_haptoglobin_R2_20250805.RData")



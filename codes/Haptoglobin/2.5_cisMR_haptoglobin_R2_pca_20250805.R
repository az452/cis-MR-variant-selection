

#
# PCA approach to compute R2 for Haptoglobin
#
#===============================================================================


rm(list = ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(MendelianRandomization)
#source("script/function_mr_pc.R")
source("script/function_pcinstruments.R")


# Load the dataset
load("data/haptoglobin/rdata_haptoglobin_20241009.RData")

# Create SNP list for pruning analysis
pca.snplist <- snp.exp %>% 
  dplyr::select(rsid, bx = beta, bxse = se, p)

# Filter SNPs with P < 0.001
rest <- which(snp.exp$p < 0.001)
snp.exp <- snp.exp[rest, ]
ld <- as.matrix(ldmatrix)[rest, rest]

# Verify alignment
stopifnot(all(paste0(snp.exp$rsid, ".", snp.exp$ea, ".", snp.exp$nea) == colnames(ld)))

# Prepare data for analysis
rho <- ld
bx <- snp.exp %>% pull(beta)
bxse <- snp.exp %>% pull(se)
n <- snp.exp %>% pull(n)
snplist <- snp.exp %>% pull(rsid)

# Prune highly correlated SNPs (R² > 0.95)
set.seed(8)
thres <- sqrt(0.95)
omit <- NULL
rho.upper <- rho
rho.upper[lower.tri(rho, diag = TRUE)] <- 0
j <- 1

while (max(abs(rho.upper), na.rm = TRUE) > thres) {
  col.index <- which.max(apply(abs(rho.upper), 2, max, na.rm = TRUE))
  row.index <- which.max(abs(rho.upper)[, col.index])
  omit[j] <- ifelse(rbinom(1, 1, 0.5) == 1, col.index, row.index)
  rho.upper[omit[j], ] <- 0
  rho.upper[, omit[j]] <- 0
  j <- j + 1
}

# Update pca.snplist
pca.snplist$pca <- ifelse(pca.snplist$rsid %in% snplist[-omit], 1, 0)

# Initialize vectors for results
npc <- NULL
R2 <- NULL
ldvar.spec <- NULL
ldvar.obs <- NULL

# Define sequence of variance explained thresholds
ldvarSet <- c(seq(0.90, 0.98, by = 0.01), seq(0.990, 0.999, by = 0.001))

set.seed(496)

# Iterate over variance explained thresholds
for (i in 1:length(ldvarSet)) {
  result <- tryCatch(
    pcinstruments(bx = bx[-omit],
                  sx = bxse[-omit],
                  ld = rho[-omit, -omit],
                  n = min(n[-omit]),
                  thres = ldvarSet[i]),
    error = function(e) NULL
  )
  
  if (!is.null(result)) {
    npc[i] <- result$pc.num
    R2[i] <- result$Rsq * 100  # Convert R² to percentage
    ldvar.spec[i] <- ldvarSet[i] * 100
    ldvar.obs[i] <- result$pc.ldvar
    print(paste0("ldvar=", ldvarSet[i], " is done"))
  } else {
    npc[i] <- NA
    R2[i] <- NA
    ldvar.spec[i] <- ldvarSet[i] * 100
    ldvar.obs[i] <- NA
    print(paste0("ldvar=", ldvarSet[i], " is done"))
  }
}

# Organize results for R²
snpnum.input <- length(pca.snplist %>% filter(pca == 1) %>% pull(pca))
pca.R2 <- data.frame(snpnum.input, ldvar.spec, npc, ldvar.obs, R2)
colnames(pca.R2) <- c("nsnp", "ldvar_spec", "nPCs", "ldvar_obs", "R2_per")

# Display results
pca.R2

# Load previous results and update
load("data/haptoglobin/rdata_haptoglobin_R2_20250805.RData")

# Save updated results
save(prune.snplist, 
     prune.R2,
     pca.snplist,
     pca.R2, 
     file = "data/haptoglobin/rdata_haptoglobin_R2_20250805.RData")


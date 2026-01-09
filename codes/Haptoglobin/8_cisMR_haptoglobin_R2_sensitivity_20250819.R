

#########################################################################################
#
#
# Sensitivity analysis: NOT filtering SNP (based on P values), use all variants
#
#
#########################################################################################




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
# rest <- which(snp.exp$p < 0.001)
# snp.exp <- snp.exp[rest, ]
#ld <- as.matrix(ldmatrix)[rest, rest]

ld <- as.matrix(ldmatrix)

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
  while (min(pvalue) < 0.05) {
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
     file = "data/haptoglobin/rdata_haptoglobin_R2_20250805_sensitivity.RData")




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
# rest <- which(snp.exp$p < 0.001)
# snp.exp <- snp.exp[rest, ]
# ld <- as.matrix(ldmatrix)[rest, rest]
ld <- as.matrix(ldmatrix)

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
load("data/haptoglobin/rdata_haptoglobin_R2_20250805_sensitivity.RData")

# Save updated results
save(prune.snplist, 
     prune.R2,
     pca.snplist,
     pca.R2, 
     file = "data/haptoglobin/rdata_haptoglobin_R2_20250805_sensitivity.RData")



#
# in R, process results from COJO analysis (p cutoff=1e-03)
#
#===============================================================================


rm(list = ls())
setwd("/home/az452/rds/hpc-work/cisMR_iv")
library(dplyr)
library(data.table)
source("script/function_instruments.R")



# load the haptoglobin dataset
#=========================
load("data/haptoglobin/rdata_haptoglobin_20241009.RData")


# prepare data for analysis
#=========================
# assign LD matrix to rho for correlation calculations
rho <- as.matrix(ldmatrix)

# extract effect sizes (beta)
bx <- snp.exp %>% pull(beta)

# extract standard errors of effect sizes
bxse <- snp.exp %>% pull(se)

# extract sample sizes
n <- snp.exp %>% pull(n)


# initialize snplist for COJO results
#=========================
# select rsid column to track selected SNPs
cojo.snplist <- snp.exp %>% dplyr::select(rsid)

# define collinearity thresholds
collinear <- seq(0.1, 0.9, by = 0.1)

# initialize vectors for results
nsnp <- numeric(length(collinear))
R2_sd <- numeric(length(collinear))

# iterate over collinearity thresholds
#=========================
for (i in 1:length(collinear)) {
  
  # load COJO results for the current collinearity threshold
  filename <- paste0("data/haptoglobin/haptoglobin_cojo_p0.001_collinear", collinear[i], ".jma.cojo")
  cojo.temp <- fread(filename, header = TRUE, sep = "\t")
  
  # add collinearity threshold to the results
  cojo.temp$collinear <- collinear[i]
  
  # append to overall COJO results
  if (i == 1) {
    cojo.results <- cojo.temp
  } else {
    cojo.results <- rbind(cojo.results, cojo.temp)
  }
  
  # extract selected SNPs
  snplist <- cojo.temp %>% pull(SNP)
  
  # update snplist with selection indicator
  cojo.snplist <- cojo.snplist %>% 
    mutate(list = if_else(rsid %in% snplist, 1, 0))
  colnames(cojo.snplist)[i + 1] <- paste0("collinear", collinear[i])
  
  # compute R² for selected SNPs
  #=========================
  # identify indices of selected SNPs
  select <- which(snp.exp$rsid %in% snplist)
  
  # subset correlation matrix for selected SNPs
  rho_select <- rho[select, select]
  
  
  # compute F-statistic and R2
  stats <- instruments(
    bx = bx[select],
    sx = bxse[select],
    ld = rho_select,
    n  = min(n[select])
  )
  
  fstat    <- stats$fstat
  R2_sd[i] <- stats$Rsq * 100
  nsnp[i]  <- length(snplist)
  
  # print progress
  print(paste0("collinear=", collinear[i], " is done"))
  
}


# add SNP metadata to snplist
#=========================
# join SNP metadata with snplist
cojo.snplist <- snp.exp %>% 
  dplyr::select(rsid, bx = beta, bxse = se, p) %>% 
  left_join(cojo.snplist, by = "rsid")


# organize results for R²
#=========================
# create data frame with collinearity, SNP count, and R²
cojo.R2 <- data.frame(collinear, nsnp, R2_sd)
colnames(cojo.R2) <- c("collinear", "snpnum", "R2sd_per")


# rename objects for clarity
#=========================
cojo.p001.results <- cojo.results
cojo.p001.snplist <- cojo.snplist
cojo.p001.R2 <- cojo.R2



# load existing results file
load("data/haptoglobin/rdata_haptoglobin_R2_20250805_sensitivity.RData")



# save updated results
save(prune.snplist, 
     prune.R2, 
     pca.snplist, 
     pca.R2, 
     cojo.p001.results, 
     cojo.p001.snplist, 
     cojo.p001.R2, 
     file = "data/haptoglobin/rdata_haptoglobin_R2_20250805_sensitivity.RData")



#
# Susie approach to compute R2 for Haptoglobin
#
#===============================================================================

rm(list = ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(data.table)
library(susieR)
source("script/function_instruments.R")


# load the main dataset
#=========================
load("data/haptoglobin/rdata_haptoglobin_20241009.RData")


# filter SNPs with P < 0.001 and remove outliers
#=========================

# define outlier SNPs to exclude
outlier <- c("rs9927981", "rs28731397")

snp.exp %>% 
  filter(rsid %in% outlier)


# get indices of SNPs with P < 0.001 and not in outliers
# rest <- which(snp.exp$p < 0.001 & !(snp.exp$rsid %in% outlier))
rest <- which(!(snp.exp$rsid %in% outlier))

# extract effect sizes for filtered SNPs
# bx <- snp.exp$beta[rest]

bx <- snp.exp$beta[rest]


# extract standard errors for filtered SNPs
# bxse <- snp.exp$se[rest]

bxse <- snp.exp$se[rest]

# extract sample sizes for filtered SNPs
# n <- snp.exp$n[rest]

n <- snp.exp$n[rest]


# restrict LD matrix to filtered SNPs
# ld <- as.matrix(ldmatrix)[rest, rest]

ld <- as.matrix(ldmatrix)[rest, rest]

# Verify alignment of SNP IDs with LD matrix
# stopifnot(all(paste0(snp.exp$rsid, ".", snp.exp$ea, ".", snp.exp$nea) == colnames(ld)))


# fit SuSiE-RSS model
#=========================
# fit SuSiE model with up to 12 credible sets
fitted.rss <- susie_rss(bhat = bx, 
                        shat = bxse,
                        n = min(n),
                        R = ld, 
                        var_y = 1,
                        L = 10,
                        max_iter = 300)

# extract credible set identifiers
cs.set <- summary(fitted.rss)$cs$cs

# process credible sets
#=========================
# loop through each credible set
for (i in 1:length(cs.set)) {
  
  # get indices of SNPs in the current credible set
  ind1 <- summary(fitted.rss)$cs %>% 
    filter(cs == cs.set[i]) %>% 
    pull(variable)
  
  # convert indices to numeric vector
  ind2 <- as.numeric(strsplit(ind1, ",")[[1]])
  
  # get rsid for SNPs in the credible set
  rsid <- snp.exp$rsid[rest[ind2]]
  
  # get posterior inclusion probabilities (PIP)
  pip <- as.numeric(fitted.rss$pip[ind2])
  
  # create data frame for the credible set
  temp <- data.frame(cs = rep(cs.set[i], length(rsid)),
                     rsid = rsid,
                     pip = pip)
  
  # append to overall results
  if (i == 1) {
    susie.results <- temp
  } else {
    susie.results <- rbind(susie.results, temp)
  }
}

# select one SNP per credible set with the highest PIP
#=========================
# select SNP with highest PIP from each credible set
snp.select <- susie.results %>%
  group_by(cs) %>%
  slice_max(pip, n = 1, with_ties = FALSE) %>% 
  pull(rsid)

# get indices of selected SNPs
select <- which(snp.exp$rsid %in% snp.select)



# prepare data for R² calculation
#=========================
# extract effect sizes for selected SNPs
bx <- snp.exp$beta[select]

# extract standard errors for selected SNPs
bxse <- snp.exp$se[select]

# extract sample sizes for selected SNPs
n <- snp.exp$n[select]

# restrict LD matrix to selected SNPs
rho <- as.matrix(ldmatrix)[select, select]


# compute F-statistics and R2
stats <- instruments(
  bx = bx,
  sx = bxse,
  ld = rho,
  n  = min(n)
)

fstat <- stats$fstat
R2  <- stats$Rsq * 100


# organize snplist for selected SNPs
#=========================
# get rsid of selected SNPs
snplist_select <- snp.exp$rsid[select]

# create snplist with SuSiE indicator
susie.snplist <- snp.exp %>% 
  mutate(susie = ifelse(rsid %in% snplist_select, 1, 0))


# organize R² results
#=========================
# create data frame with number of SNPs and R²
susie.R2 <- data.frame(nsnp = length(snp.select), R2 = R2)

susie.R2


# load existing results
load("data/haptoglobin/rdata_haptoglobin_R2_20250805_sensitivity.RData")

# save updated results with SuSiE outputs
save(prune.snplist, prune.R2, 
     pca.snplist, pca.R2, 
     cojo.p001.results, cojo.p001.snplist, cojo.p001.R2, 
     susie.results, susie.snplist, susie.R2, 
     file = "data/haptoglobin/rdata_haptoglobin_R2_20250805_sensitivity.RData")



#===============================================================================
#
# modified pruning approach to compute R2 for Haptoglobin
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
# rest <- which(snp.exp$p < 0.001)
# snp.exp <- snp.exp[rest, ]
# ld <- as.matrix(ldmatrix)[rest, rest]

ld <- as.matrix(ldmatrix)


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
  while(min(pvalue) < 0.05) {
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
load("data/haptoglobin/rdata_haptoglobin_R2_20250805_sensitivity.RData")

# update the results
save(prune.snplist, prune.R2,
     pca.snplist, pca.R2, 
     cojo.p001.results, cojo.p001.snplist, cojo.p001.R2, 
     susie.results, susie.snplist, susie.R2,
     pruneAdjR2.snplist, pruneAdjR2.R2,
     file = "data/haptoglobin/rdata_haptoglobin_R2_20250805_sensitivity.RData")



#====================================================================
#
# pruning approach (without adjusted R2) for MR estimates
#
#=====================================================================


rm(list = ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(data.table)
library(MendelianRandomization)

# load haptoglobin data
load("data/haptoglobin/rdata_haptoglobin_20241009.RData")

# load R² results
load("data/haptoglobin/rdata_haptoglobin_R2_20250805_sensitivity.RData")


# define exposure list (assumed to be Haptoglobin)
explist <- unique(snp.exp$outcome)

# define outcome list
outlist <- unique(snp.outcome$outcome)

# get columns for IV SNPs at each R² threshold
tplist <- grep("^r2_", colnames(prune.snplist))

# extract R² thresholds
thres <- as.numeric(gsub("r2_", "", colnames(prune.snplist)[tplist]))

# iterate through outcomes and thresholds
for (i in 1:length(outlist)) {
  for (j in 1:length(tplist)) {
    
    # # check if thres[j] is 0.70 and pause execution for debugging
    # if (outlist[i] == "platelet" & thres[j] == 0.72) {
    #   browser()  # Pauses execution here when thres[j] == 0.70
    # }
    
    # select IV SNPs for the current threshold
    ivlist <- prune.snplist %>% filter(.[[tplist[j]]] == 1) %>% pull(rsid)
    
    # get indices of selected IVs
    select <- which(snp.exp$rsid %in% ivlist)
    
    # prepare LD matrix for selected IVs
    ld <- as.matrix(as.matrix(ldmatrix)[select, select])
    
    # extract exposure beta and standard error
    bx <- snp.exp$beta[select]
    bxse <- snp.exp$se[select]
    
    # extract outcome beta and standard error for current outcome
    by <- snp.outcome$beta[snp.outcome$outcome == outlist[i]][select]
    byse <- snp.outcome$se[snp.outcome$outcome == outlist[i]][select]
    
    # create MR input object
    dat.mr <- mr_input(bx = bx, bxse = bxse, by = by, byse = byse,
                       correlation = ld, exposure = explist[1],
                       outcome = outlist[i], snps = ivlist)
    
    # compute MR estimate using IVW with fixed effects
    temp <- try(mr_ivw(dat.mr, model = "fixed", correl = TRUE))
    
    # handle errors in MR computation
    if (inherits(temp, "try-error")) {
      
      # deal with the issue with ld being positive definite matrix
      #-----------------------------------------------------------------
      # Compute eigenvalues of rho_select
      eig <- eigen(ld, symmetric = TRUE, only.values = TRUE)
      
      # Find the smallest eigenvalue
      lambda_min <- min(eig$values)
      
      # If the smallest eigenvalue is less than or equal to zero
      if (lambda_min <= 0) {
        # Calculate epsilon to make the matrix positive definite
        epsilon <- -lambda_min + 1e-8
      }
      
      # adjust the matrix by adding epsilon to the diagonal
      ld_adjusted <- ld + diag(epsilon, nrow(ld))
      
      
      # update MR input object
      dat.mr <- mr_input(bx = bx, bxse = bxse, by = by, byse = byse,
                         correlation = ld_adjusted, exposure = explist[1],
                         outcome = outlist[i], snps = ivlist)
      
      
      # re-compute MR estimate using IVW with fixed effects
      temp <- mr_ivw(dat.mr, model = "fixed", correl = TRUE)
      
      # organize MR results
      temp1 <- data.frame(exposure = temp$Exposure, outcome = temp$Outcome,
                          r2_thres = thres[j], nsnp = temp$SNPs,
                          ivw_model = temp$Model, beta = temp$Estimate,
                          se = temp$StdError, p = temp$Pvalue,
                          lci = temp$CILower, uci = temp$CIUpper,
                          epsilon)
      
    } else {
      
      # organize MR results
      temp1 <- data.frame(exposure = temp$Exposure, outcome = temp$Outcome,
                          r2_thres = thres[j], nsnp = temp$SNPs,
                          ivw_model = temp$Model, beta = temp$Estimate,
                          se = temp$StdError, p = temp$Pvalue,
                          lci = temp$CILower, uci = temp$CIUpper,
                          epsilon=0)
    }
    
    # combine results into a single dataframe
    if (i == 1 & j == 1) {
      result.mr <- temp1
    } else {
      result.mr <- rbind(result.mr, temp1)
    }
  }
}

prune.mr <- result.mr

head(prune.mr)


# save results
save(prune.snplist, prune.R2, pca.snplist, pca.R2,
     cojo.p001.results, cojo.p001.snplist, cojo.p001.R2,
     susie.results, susie.snplist, susie.R2,
     pruneAdjR2.snplist, pruneAdjR2.R2,
     prune.mr,
     file = "data/haptoglobin/rdata_haptoglobin_R2_20250805_sensitivity.RData")





#===============================================================================
#
# cojo approach for MR estimates
#
#===============================================================================


rm(list = ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(data.table)
library(MendelianRandomization)

# load haptoglobin data
load("data/haptoglobin/rdata_haptoglobin_20241009.RData")

# load R² results
load("data/haptoglobin/rdata_haptoglobin_R2_20250805_sensitivity.RData")


# define exposure list (assumed to be Haptoglobin)
explist <- unique(snp.exp$outcome)

# define outcome list
outlist <- unique(snp.outcome$outcome)

# get columns for IV SNPs at each collinearity threshold
tplist <- grep("^collinear", colnames(cojo.p001.snplist))

# extract collinearity thresholds
thres <- as.numeric(gsub("collinear", "", colnames(cojo.p001.snplist)[tplist]))

# iterate through outcomes and thresholds
for (i in 1:length(outlist)) {
  for (j in 1:length(tplist)) {
    
    # select IV SNPs for the current threshold
    ivlist <- cojo.p001.snplist %>% filter(.[[tplist[j]]] == 1) %>% pull(rsid)
    
    # get indices of selected IVs
    select <- which(snp.exp$rsid %in% ivlist)
    
    # prepare LD matrix for selected IVs
    ld <- as.matrix(as.matrix(ldmatrix)[select, select])
    
    # extract exposure beta and standard error
    bx <- snp.exp$beta[select]
    bxse <- snp.exp$se[select]
    
    # extract outcome beta and standard error for current outcome
    by <- snp.outcome$beta[snp.outcome$outcome == outlist[i]][select]
    byse <- snp.outcome$se[snp.outcome$outcome == outlist[i]][select]
    
    # create MR input object
    dat.mr <- mr_input(bx = bx, bxse = bxse, by = by, byse = byse,
                       correlation = ld, exposure = explist[1],
                       outcome = outlist[i], snps = ivlist)
    
    # compute MR estimate using IVW with fixed effects
    temp <- try(mr_ivw(dat.mr, model = "fixed", correl = TRUE))
    
    # handle errors in MR computation
    if (inherits(temp, "try-error")) {
      
      # create empty result row on error
      temp1 <- data.frame(exposure = explist[1], outcome = outlist[i],
                          collinear = thres[j], nsnp = length(ivlist),
                          ivw_model = NA, beta = NA, se = NA, p = NA,
                          lci = NA, uci = NA)
    } else {
      
      # organize successful MR results
      temp1 <- data.frame(exposure = temp$Exposure, outcome = temp$Outcome,
                          collinear = thres[j], nsnp = temp$SNPs,
                          ivw_model = temp$Model, beta = temp$Estimate,
                          se = temp$StdError, p = temp$Pvalue,
                          lci = temp$CILower, uci = temp$CIUpper)
    }
    
    # combine results into a single dataframe
    if (i == 1 & j == 1) {
      result.mr <- temp1
    } else {
      result.mr <- rbind(result.mr, temp1)
    }
  }
}


# assign COJO MR results
cojo.p001.mr <- result.mr


cojo.p001.mr


# save results
save(prune.snplist, prune.R2, pca.snplist, pca.R2,
     cojo.p001.results, cojo.p001.snplist, cojo.p001.R2,
     susie.results, susie.snplist, susie.R2,
     pruneAdjR2.snplist, pruneAdjR2.R2,
     prune.mr, cojo.p001.mr,
     file = "data/haptoglobin/rdata_haptoglobin_R2_20250805_sensitivity.RData")


#===============================================================================
#
# susie approach for MR estimates
#
#===============================================================================


rm(list = ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(data.table)
library(MendelianRandomization)

# load haptoglobin data
load("data/haptoglobin/rdata_haptoglobin_20241009.RData")

# load R² results
load("data/haptoglobin/rdata_haptoglobin_R2_20250805_sensitivity.RData")

# define exposure list (assumed to be Haptoglobin)
explist <- unique(snp.exp$outcome)

# define outcome list
outlist <- unique(snp.outcome$outcome)


# iterate through outcomes
for (i in 1:length(outlist)) {
  
  # select IV SNPs from SuSiE results
  ivlist <- susie.snplist %>% filter(susie == 1) %>% pull(rsid)
  
  # get indices of selected IVs
  select <- which(snp.exp$rsid %in% ivlist)
  
  # prepare LD matrix for selected IVs
  ld <- as.matrix(ldmatrix)[select, select]
  
  # extract exposure beta and standard error
  bx <- snp.exp$beta[select]
  bxse <- snp.exp$se[select]
  
  # extract outcome beta and standard error for current outcome
  by <- snp.outcome$beta[snp.outcome$outcome == outlist[i]][select]
  byse <- snp.outcome$se[snp.outcome$outcome == outlist[i]][select]
  
  # create MR input object
  dat.mr <- mr_input(bx = bx, bxse = bxse, by = by, byse = byse,
                     correlation = ld, exposure = explist[1],
                     outcome = outlist[i], snps = ivlist)
  
  # compute MR estimate using IVW with fixed effects
  temp <- try(mr_ivw(dat.mr, model = "fixed", correl = TRUE))
  
  # handle errors in MR computation
  if (inherits(temp, "try-error")) {
    
    # create empty result row on error
    temp1 <- data.frame(exposure = explist[1], outcome = outlist[i],
                        nsnp = length(ivlist), ivw_model = NA,
                        beta = NA, se = NA, p = NA, lci = NA, uci = NA)
  } else {
    
    # organize successful MR results
    temp1 <- data.frame(exposure = temp$Exposure, outcome = temp$Outcome,
                        nsnp = temp$SNPs, ivw_model = temp$Model,
                        beta = temp$Estimate, se = temp$StdError,
                        p = temp$Pvalue, lci = temp$CILower, uci = temp$CIUpper)
  }
  
  # combine results into a single dataframe
  if (i == 1) {
    result.mr <- temp1
  } else {
    result.mr <- rbind(result.mr, temp1)
  }
}

# assign SuSiE MR results
susie.mr <- result.mr

susie.mr


# save results
save(prune.snplist, prune.R2, pca.snplist, pca.R2,
     cojo.p001.results, cojo.p001.snplist, cojo.p001.R2,
     susie.results, susie.snplist, susie.R2,
     pruneAdjR2.snplist, pruneAdjR2.R2,
     prune.mr, cojo.p001.mr, susie.mr,
     file = "data/haptoglobin/rdata_haptoglobin_R2_20250805_sensitivity.RData")




#===============================================================================
#
# pca approach for MR estimates
#
#===============================================================================

rm(list = ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(data.table)
library(MendelianRandomization)

# load haptoglobin data
load("data/haptoglobin/rdata_haptoglobin_20241009.RData")

# load R² results
load("data/haptoglobin/rdata_haptoglobin_R2_20250805_sensitivity.RData")

# define exposure list (assumed to be Haptoglobin)
explist <- unique(snp.exp$outcome)

# define outcome list
outlist <- unique(snp.outcome$outcome)


# select IV SNPs from PCA results
ivlist <- pca.snplist %>% filter(pca == 1) %>% pull(rsid)

# get indices of selected IVs
select <- which(snp.exp$rsid %in% ivlist)

# prepare LD matrix for selected IVs
ld <- as.matrix(ldmatrix)[select, select]

# extract exposure beta and standard error
bx <- snp.exp$beta[select]
bxse <- snp.exp$se[select]

# define variance explained thresholds for PCA
ldvarSet <- c(seq(0.90, 0.98, by = 0.01), seq(0.990, 0.999, by = 0.001))

# iterate through outcomes
for (i in 1:length(outlist)) {
  
  # extract outcome beta and standard error for current outcome
  by <- snp.outcome$beta[snp.outcome$outcome == outlist[i]][select]
  byse <- snp.outcome$se[snp.outcome$outcome == outlist[i]][select]
  
  # create MR input object
  dat.mr <- mr_input(bx = bx, bxse = bxse, by = by, byse = byse,
                     correlation = ld, exposure = explist[1],
                     outcome = outlist[i], snps = ivlist)
  
  # get minimum sample size for exposure
  nx <- min(snp.exp$n[select])
  
  # get minimum sample size for outcome
  ny <- min(snp.outcome$n[snp.outcome$outcome == outlist[i]])
  
  # iterate through variance thresholds
  for (j in 1:length(ldvarSet)) {
    
    # compute MR estimate using PC-GMM
    temp <- try(mr_pcgmm(dat.mr, thre = ldvarSet[j], robust = FALSE, nx = nx, ny = ny))
    
    # handle errors in MR computation
    if (inherits(temp, "try-error")) {
      
      # create empty result row on error
      temp1 <- data.frame(exposure = explist[1], outcome = outlist[i],
                          nsnp = length(ivlist), ldvar_spec = ldvarSet[j] * 100,
                          nPCs = NA, beta = NA, se = NA, p = NA, lci = NA, uci = NA)
    } else {
      
      # organize successful MR results
      temp1 <- data.frame(exposure = temp$Exposure, outcome = temp$Outcome,
                          ldvar_spec = ldvarSet[j] * 100, nPCs = temp$PCs,
                          beta = temp$Estimate, se = temp$StdError,
                          p = temp$Pvalue, lci = temp$CILower, uci = temp$CIUpper)
    }
    
    # combine results into a single dataframe
    if (i == 1 & j == 1) {
      result.mr <- temp1
    } else {
      result.mr <- rbind(result.mr, temp1)
    }
  }
}

# assign PCA MR results
pca.mr <- result.mr

pca.mr


# save results
save(prune.snplist, prune.R2, pca.snplist, pca.R2,
     cojo.p001.results, cojo.p001.snplist, cojo.p001.R2,
     susie.results, susie.snplist, susie.R2,
     pruneAdjR2.snplist, pruneAdjR2.R2,
     prune.mr, cojo.p001.mr, susie.mr, pca.mr,
     file = "data/haptoglobin/rdata_haptoglobin_R2_20250805_sensitivity.RData")




#===============================================================================
#
# pruning approach (with adjusted R2) for MR estimates
#
#===============================================================================

rm(list = ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(data.table)
library(MendelianRandomization)

# load haptoglobin data
load("data/haptoglobin/rdata_haptoglobin_20241009.RData")

# load R² results
load("data/haptoglobin/rdata_haptoglobin_R2_20250805_sensitivity.RData")


# define exposure list (assumed to be Haptoglobin)
explist <- unique(snp.exp$outcome)
explist

# define outcome list
outlist <- unique(snp.outcome$outcome)
outlist

# get columns for IV SNPs at each R² threshold
tplist <- grep("^r2_", colnames(prune.snplist))
tplist

# extract R² thresholds
thres <- as.numeric(gsub("r2_", "", colnames(prune.snplist)[tplist]))
thres

# iterate through outcomes and thresholds
for (i in 1:length(outlist)) {
  for (j in 1:length(tplist)) {
    
    # # check if thres[j] is 0.70 and pause execution for debugging
    # if (outlist[i] == "platelet" & thres[j] == 0.72) {
    #   browser()  # Pauses execution here when thres[j] == 0.70
    # }
    
    # select IV SNPs for the current threshold
    ivlist <- pruneAdjR2.snplist %>% filter(.[[tplist[j]]] == 1) %>% pull(rsid)
    
    # get indices of selected IVs
    select <- which(snp.exp$rsid %in% ivlist)
    
    # prepare LD matrix for selected IVs
    ld <- as.matrix(as.matrix(ldmatrix)[select, select])
    
    # extract exposure beta and standard error
    bx <- snp.exp$beta[select]
    bxse <- snp.exp$se[select]
    
    # extract outcome beta and standard error for current outcome
    by <- snp.outcome$beta[snp.outcome$outcome == outlist[i]][select]
    byse <- snp.outcome$se[snp.outcome$outcome == outlist[i]][select]
    
    # create MR input object
    dat.mr <- mr_input(bx = bx, bxse = bxse, by = by, byse = byse,
                       correlation = ld, exposure = explist[1],
                       outcome = outlist[i], snps = ivlist)
    
    # compute MR estimate using IVW with fixed effects
    temp <- try(mr_ivw(dat.mr, model = "fixed", correl = TRUE))
    
    # handle errors in MR computation
    if (inherits(temp, "try-error")) {
      
      # deal with the issue with ld being positive definite matrix
      #-----------------------------------------------------------------
      # Compute eigenvalues of rho_select
      eig <- eigen(ld, symmetric = TRUE, only.values = TRUE)
      
      # Find the smallest eigenvalue
      lambda_min <- min(eig$values)
      
      # If the smallest eigenvalue is less than or equal to zero
      if (lambda_min <= 0) {
        # Calculate epsilon to make the matrix positive definite
        epsilon <- -lambda_min + 1e-8
      }
      
      # adjust the matrix by adding epsilon to the diagonal
      ld_adjusted <- ld + diag(epsilon, nrow(ld))
      
      
      # update MR input object
      dat.mr <- mr_input(bx = bx, bxse = bxse, by = by, byse = byse,
                         correlation = ld_adjusted, exposure = explist[1],
                         outcome = outlist[i], snps = ivlist)
      
      
      # re-compute MR estimate using IVW with fixed effects
      temp <- mr_ivw(dat.mr, model = "fixed", correl = TRUE)
      
      # organize MR results
      temp1 <- data.frame(exposure = temp$Exposure, outcome = temp$Outcome,
                          r2_thres = thres[j], nsnp = temp$SNPs,
                          ivw_model = temp$Model, beta = temp$Estimate,
                          se = temp$StdError, p = temp$Pvalue,
                          lci = temp$CILower, uci = temp$CIUpper,
                          epsilon)
      
    } else {
      
      # organize MR results
      temp1 <- data.frame(exposure = temp$Exposure, outcome = temp$Outcome,
                          r2_thres = thres[j], nsnp = temp$SNPs,
                          ivw_model = temp$Model, beta = temp$Estimate,
                          se = temp$StdError, p = temp$Pvalue,
                          lci = temp$CILower, uci = temp$CIUpper,
                          epsilon=0)
    }
    
    # combine results into a single dataframe
    if (i == 1 & j == 1) {
      result.mr <- temp1
    } else {
      result.mr <- rbind(result.mr, temp1)
    }
  }
}

pruneAdjR2.mr <- result.mr

head(pruneAdjR2.mr)


pruneAdjR2.mr


# save results
save(prune.snplist, prune.R2, pca.snplist, pca.R2,
     cojo.p001.results, cojo.p001.snplist, cojo.p001.R2,
     susie.results, susie.snplist, susie.R2,
     pruneAdjR2.snplist, pruneAdjR2.R2,
     prune.mr, cojo.p001.mr, susie.mr, pca.mr,pruneAdjR2.mr,
     file = "data/haptoglobin/rdata_haptoglobin_R2_20250805_sensitivity.RData")






#============================================================================================
#
# sensitivity plot: Haptoglobin plot for R2 and MR estimate (19/08/2025)
#
#============================================================================================


rm(list=ls())
setwd("/home/az452/rds/hpc-work/cisMR_iv")
library(tidyr)
library(dplyr)
library(data.table)
library(ggplot2)
library(ggpubr)
library(scales)
library(colorspace)


# load in the dataset with R2 and MR estimates
load("data/haptoglobin/rdata_haptoglobin_R2_20250805_sensitivity.RData")


#
# Extract and combine results from multiple methods
#
#===============================================================================

# Lead variant
lead <- pruneAdjR2.R2 %>%
  filter(r2_thres == 0) %>%
  left_join(
    pruneAdjR2.mr %>% 
      filter(r2_thres == 0, outcome == "rbc") %>% 
      select(r2_thres, nsnp, outcome, beta, lci, uci),
    by = c("r2_thres", "nsnp")
  ) %>%
  mutate(method = "Lead") %>%
  select(method, niv = nsnp, R2 = R2sd_per, outcome, beta, lci, uci)

lead

# Pruning (using adjusted R2)
prune <- pruneAdjR2.R2 %>%
  filter(r2_thres %in% c(0.1, 0.2, 0.4)) %>%
  left_join(
    pruneAdjR2.mr %>% 
      filter(r2_thres %in% c(0.1, 0.2, 0.4), outcome == "rbc") %>% 
      select(r2_thres, nsnp, outcome, beta, lci, uci),
    by = c("r2_thres", "nsnp")
  ) %>%
  mutate(method = case_when(
    r2_thres == 0.1 ~ "Pruning (0.1)",
    r2_thres == 0.2 ~ "Pruning (0.2)",
    r2_thres == 0.4 ~ "Pruning (0.4)")
  ) %>%
  select(method, niv = nsnp, R2 = R2sd_per, outcome, beta, lci, uci)

prune



# COJO
cojo <- cojo.p001.R2 %>%
  filter(collinear %in% c(0.1, 0.5, 0.9)) %>%
  rename(niv = snpnum) %>%
  left_join(
    cojo.p001.mr %>% 
      filter(collinear %in% c(0.1, 0.5, 0.9), outcome == "rbc") %>% 
      select(collinear, nsnp, outcome, beta, lci, uci),
    by = c("collinear", "niv" = "nsnp")
  ) %>%
  mutate(method = case_when(
    collinear == 0.1 ~ "COJO (0.1)",
    collinear == 0.5 ~ "COJO (0.5)",
    collinear == 0.9 ~ "COJO (0.9)")
  ) %>%
  select(method, niv, R2 = R2sd_per, outcome, beta, lci, uci)

cojo


# PCA
pca <- pca.R2 %>%
  filter(ldvar_spec %in% c(90, 95, 99)) %>%
  left_join(
    pca.mr %>% 
      filter(ldvar_spec %in% c(90, 95, 99), outcome == "rbc") %>%
      select(ldvar_spec, outcome, beta, lci, uci),
    by = "ldvar_spec"
  ) %>%
  mutate(method = case_when(
    ldvar_spec == 90 ~ "PCA (90%)",
    ldvar_spec == 95 ~ "PCA (95%)",
    ldvar_spec == 99 ~ "PCA (99%)")
  ) %>%
  select(method, niv = nPCs, R2 = R2_per, outcome, beta, lci, uci)

pca


# SuSiE
susie <- susie.R2 %>%
  rename(niv = nsnp) %>%
  left_join(
    susie.mr %>% 
      filter(outcome == "rbc") %>% 
      select(nsnp, outcome, beta, lci, uci),
    by = c("niv" = "nsnp")
  ) %>%
  mutate(method = "SuSiE") %>%
  select(method, niv, R2, outcome, beta, lci, uci)

susie

# Combine all results into a single dataframe
dat <- bind_rows(lead, prune, cojo, pca, susie)

dat


#
# plot the graph
#
#===============================================================================


# data processing and visualization
#--------------------------------------

# process data: filter, order methods, extract base and parameters, and assign colors
plot_data <- dat %>%
  filter(!is.na(R2)) %>%
  mutate(method = factor(method, levels = c("Lead", "Pruning (0.1)", "Pruning (0.2)", "Pruning (0.4)",
                                            "COJO (0.1)", "COJO (0.5)", "COJO (0.9)",
                                            "PCA (90%)", "PCA (95%)", "PCA (99%)", "SuSiE")),
         method_base = case_when(
           str_detect(method, "Pruning") ~ "Pruning",
           str_detect(method, "COJO") ~ "COJO",
           str_detect(method, "PCA") ~ "PCA",
           TRUE ~ as.character(method)),
         fill_color = case_when(
           method_base == "Lead" ~ "#e6ab22",
           method_base == "Pruning" ~ "#5db7e8",
           method_base == "COJO" ~ "#d66000",
           method_base == "PCA" ~ "#0d76b3",
           method_base == "SuSiE" ~ "#009a71"))


# create bar plot for R2 variance explained
#-------------------------------------------------
pbar <- ggplot(plot_data, aes(x = method, y = R2, fill = fill_color)) +
  geom_bar(stat = "identity") +
  labs(y = expression(paste("Variance explained, ", R^2, " (%)"))) +
  theme_minimal() +
  theme(
    axis.text.x = element_blank(),      # Remove x-axis text
    # axis.text.x = element_text(angle = 0, hjust = 0.5, size = 8.5),
    panel.grid.major.x = element_blank(),
    axis.title.x = element_blank()
  ) +
  scale_fill_identity() +
  scale_x_discrete(labels = ~gsub(" \\(", "\n(", .), expand = c(0, 0)) +
  scale_y_continuous(
    limits = c(0, 60),
    breaks = seq(0, 60, by = 10)
  )

pbar

# create table plot for #IVs and R2
#-------------------------------------------------

# prepare table data and create table plot
table_data <- plot_data %>%
  mutate(R2 = round(R2, 1)) %>%
  select(method, niv, R2) %>%
  pivot_longer(cols = c("niv", "R2"), names_to = "row_label", values_to = "value")

table_data

# create table plot
ptable <- ggplot(table_data, aes(x = method, y = row_label)) +
  geom_tile(fill = "white", color = "black") +
  geom_text(aes(label = value)) +
  #  scale_y_discrete(limits = c("R2", "niv"), labels = c("R2 (%)", "IVs")) +
  scale_y_discrete(
    limits = c("R2", "niv"),
    labels = c(expression(paste(R^2, " (%)")), "IVs")
  ) +
  scale_x_discrete(expand = c(0, 0)) +
  theme_minimal() +
  theme(axis.title = element_blank(),
        panel.grid = element_blank(),
        axis.text.x = element_blank(),
        axis.text.y = element_text(size = 10, face = "bold"),
        plot.margin = margin(t = -5, r = 20, b = 0, l = 20))

ptable


# create dot plot for MR estimates with confidence intervals
#--------------------------------------------------------------------

# calculate the range of the data points
#min_lci <- min(plot_data$lci, na.rm = TRUE)  # Minimum of lower confidence intervals
#max_uci <- max(plot_data$uci, na.rm = TRUE)  # Maximum of upper confidence intervals

# add optional padding (5% of the range) for better visualization
#padding <- (max_uci - min_lci) * 0.05
#y_limits <- c(min_lci - padding, max_uci + padding)

y_limits <- c(-0.0145,-0.008)

# Create the plot with dynamic y-axis limits
pdot <- ggplot(plot_data, aes(x = method, y = beta, color = fill_color)) +
  geom_point(size = 2) +
  geom_linerange(aes(ymin = lci, ymax = uci), linewidth = 1) +
  scale_x_discrete(labels = ~gsub(" \\(", "\n(", .)) +
  labs(y = "MR estimate") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5, size = 11, face = "bold"),
    panel.grid.major.x = element_blank(),
    axis.title.x = element_blank(),
    plot.margin = margin(t = 5, r = 20, b = 5, l = 20)
  ) +
  scale_color_identity() +
  scale_y_continuous(limits = y_limits)  # Set dynamic limits

pdot


# Combine all plots vertically
pcomb <- ggarrange(pbar,
                   ptable,
                   pdot,
                   ncol = 1, 
                   heights = c(10, 2, 10),
                   align = "v")

pcomb


# save the graph
ggsave(filename = "haptoglobin_20250805_sensitivity.pdf",
       plot = pcomb,
       path = "plot/haptoglobin",
       scale = 0.9,
       width = 14,
       height = 8,
       units = "in",
       dpi = 300)




# #
# #
# # Susie comparison: primary analysis vs sensitivity analysis
# # also compare with cojo
# #
# #===============================================================================
# 
# rm(list = ls())
# setwd("/rds/user/az452/hpc-work/cisMR_iv/")
# library(dplyr)
# library(tidyr)
# 
# 
# # susie from primary analysis
# #------------------------------------------------
# load("data/haptoglobin/rdata_haptoglobin_R2_20250805.RData")
# susie.primary <- susie.snplist %>%
#   left_join(susie.results, by="rsid") %>% 
#   select(rsid,
#          chr,
#          grch37,
#          ea,
#          nea,
#          eaf,
#          n,
#          beta,
#          se,
#          p,
#          susiePrim_cs=cs,
#          susiePrim_pip=pip,
#          susiePrim_iv=susie)
# 
# 
# dim(susie.primary)
# head(susie.primary)
# susie.primary %>% filter(!is.na(susiePrim_cs))
# 
# 
# 
# # susie from sensitivity analysis
# #----------------------------------------
# load("data/haptoglobin/rdata_haptoglobin_R2_20250805_sensitivity.RData")
# susie.sensitivity <- susie.snplist %>%
#   left_join(susie.results) %>% 
#   select(rsid,
#          susieSen_cs=cs,
#          susieSen_pip=pip,
#          susieSen_iv=susie)
# 
# 
# dim(susie.sensitivity)
# head(susie.sensitivity)
# susie.sensitivity %>% filter(!is.na(susieSen_cs))
# 
# 
# # COJO from primary analysis
# #----------------------------------------
# load("data/haptoglobin/rdata_haptoglobin_R2_20250805.RData")
# cojo <- cojo.p001.snplist %>%
#   select(rsid,
#          cojo0.9_iv=collinear0.9)
# 
# cojo %>% filter(cojo0.9_iv==1)
# 
# head(cojo)
# 
# 
# # join the dataframe
# dat <- susie.primary %>% 
#   left_join(susie.sensitivity,by="rsid") %>% 
#   left_join(cojo,by="rsid")
# 
# 
# # only keep the relevant colum
# dat2 <- dat %>%
#   filter( !is.na(susiePrim_cs) |
#             !is.na(susieSen_cs)  |
#             cojo0.9_iv == 1)
# 
# dim(dat2)
# 
# 
# # write out the data
# write.table(dat2,
#             "data/haptoglobin/susie_sensitivity_20250822.txt", sep="\t", quote=FALSE, row.names=FALSE)


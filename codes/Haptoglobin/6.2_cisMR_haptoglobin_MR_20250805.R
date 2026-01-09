

#===============================================================================
#
# MR estimates using different approaches
#
# 1. pruning approach (without adjusted R2) for MR estimates
#
# 2. cojo approach for MR estimates
#
# 3. susie approach for MR estimates
#
# 4. pca approach for MR estimates
#
# 5. pruning approach (with adjusted R2) for MR estimates
#
#===============================================================================




#====================================================================
#
# 1. pruning approach (without adjusted R2) for MR estimates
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
load("data/haptoglobin/rdata_haptoglobin_R2_20250805.RData")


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
     susie.R2.bma,
     pruneAdjR2.snplist, pruneAdjR2.R2,
     prune.mr,
     file = "data/haptoglobin/rdata_haptoglobin_R2_20250805.RData")





#===============================================================================
#
# 2. cojo approach for MR estimates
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
load("data/haptoglobin/rdata_haptoglobin_R2_20250805.RData")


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
     susie.R2.bma,
     pruneAdjR2.snplist, pruneAdjR2.R2,
     prune.mr, cojo.p001.mr,
     file = "data/haptoglobin/rdata_haptoglobin_R2_20250805.RData")


#===============================================================================
#
# 3. susie approach for MR estimates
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
load("data/haptoglobin/rdata_haptoglobin_R2_20250805.RData")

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
     susie.R2.bma,
     pruneAdjR2.snplist, pruneAdjR2.R2,
     prune.mr, cojo.p001.mr, susie.mr,
     file = "data/haptoglobin/rdata_haptoglobin_R2_20250805.RData")




#===============================================================================
#
# 4. pca approach for MR estimates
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
load("data/haptoglobin/rdata_haptoglobin_R2_20250805.RData")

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
                          nsnp = length(ivlist),ldvar_spec = ldvarSet[j] * 100, 
                          nPCs = temp$PCs,beta = temp$Estimate, se = temp$StdError,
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
     susie.R2.bma,
     pruneAdjR2.snplist, pruneAdjR2.R2,
     prune.mr, cojo.p001.mr, susie.mr, pca.mr,
     file = "data/haptoglobin/rdata_haptoglobin_R2_20250805.RData")




#===============================================================================
#
# 5. pruning approach (with adjusted R2) for MR estimates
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
load("data/haptoglobin/rdata_haptoglobin_R2_20250805.RData")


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
     susie.R2.bma,
     pruneAdjR2.snplist, pruneAdjR2.R2,
     prune.mr, cojo.p001.mr, susie.mr, pca.mr,pruneAdjR2.mr,
     file = "data/haptoglobin/rdata_haptoglobin_R2_20250805.RData")




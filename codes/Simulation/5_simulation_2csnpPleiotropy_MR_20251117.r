

#===============================================================================
#
# Outline of the script
#
# 1. pruning approach for MR estimates
#    - Use SNP sets selected by the pruning (R²-threshold) approach.
#    - For each replicate and each R² threshold:
#        * Identify IV SNPs from pruning.results$prune.snplist.
#        * Extract corresponding exposure and outcome summary stats and LD matrix.
#        * Fit IVW MR with correlated instruments (mr_ivw, correl = TRUE).
#        * If LD is not positive-definite, regularise it (epsilon on the diagonal)
#          and refit IVW.
#    - Store per-replicate, per-threshold MR estimates in pruning.mr.
#
# 2. cojo approach for MR estimates
#    - Use SNP sets selected by GCTA-COJO (cojo.results$cojo.snplist).
#    - For each replicate and collinearity threshold:
#        * Identify IV SNPs from COJO selection indicators.
#        * Extract exposure and outcome summary stats and LD matrix.
#        * Fit IVW MR with correlated instruments, with the same LD regularisation
#          fallback as above.
#    - Store per-replicate, per-threshold MR estimates in cojo.mr.
#
# 3. susie approach for MR estimates
#    - Use SNP sets selected by SuSiE (susie.results$susie.snplist).
#    - For each replicate:
#        * Identify IV SNPs with susie == 1.
#        * Extract exposure and outcome summary stats and LD matrix.
#        * Fit IVW MR with correlated instruments; on error, return NA results.
#    - Store per-replicate MR estimates in susie.mr.
#
# 4. pca approach for MR estimates
#    - Use SNPs retained for PCA (pca.results$pca.snplist, pca == 1).
#    - For each replicate and for a grid of LD variance thresholds (ldvarSet):
#        * Build MR input using all retained SNPs and their LD matrix.
#        * Fit PC-GMM MR (mr_pcgmm) specifying the target LD variance explained.
#        * Record number of PCs, effect estimate, SE, p-value, and CI.
#    - Store per-replicate, per-threshold MR estimates in pca.mr.
#
# 5. pruning approach (with adjusted R2) for MR estimates
#    - Use SNP sets selected by pruning with adjusted R² criterion
#      (pruningAdjR2.results$prune.snplist).
#    - For each replicate and R² threshold:
#        * Identify IV SNPs from the adjusted-R² pruning selection.
#        * Extract exposure and outcome summary stats and LD matrix.
#        * Fit IVW MR with correlated instruments, with LD regularisation fallback.
#    - Store per-replicate, per-threshold MR estimates in pruningAdjR2.mr.
#
# 6. plot mr estimate
#    - Combine MR results from all approaches into a single dataset:
#        * Lead variant, pruning, COJO, PCA, and SuSiE.
#        * Harmonise columns (method label, number of IVs/PCs, beta, SE, etc.).
#    - Create boxplots of MR estimates by method/parameter setting, with
#      methods coloured by approach family.
#    - Save the resulting figure as a PDF for comparison of MR performance
#      across methods and tuning parameters.
#
#===============================================================================




#===============================================================================
#
# 1. pruning approach for MR estimates
#
#===============================================================================

#
# data processing
#
#----------------------------------------------

# load in relevant libraries
rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(forcats)
library(data.table)


# load in the simulation dataset for pleiotropy
load("data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_20251117.RData")

# load. in results for R2
load("data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_ResultsR2_20251117.RData")


# get columns for IV SNPs at each R² threshold
tplist <- grep("^r2_", colnames(pruning.results[[1]]$prune.snplist))


# extract R² thresholds
thres <- as.numeric(gsub("r2_", "", colnames((pruning.results[[1]]$prune.snplist))[tplist]))


# prepare a list to store MR results for each replicate
n_rep   <- length(pruning.results)
n_thres <- length(tplist)

pruning.mr <- vector("list", n_rep)

for (i in 1:n_rep) {
  
  # container for this replicate's results
  res_i <- NULL
  
  for (j in 1:n_thres) {
    
    # select IV SNPs for the current threshold
    ivlist <- pruning.results[[i]]$prune.snplist %>%
      dplyr::filter(.[[tplist[j]]] == 1) %>%
      dplyr::pull(rsid)
    
    head(ivlist)
    
    # get indices of selected IVs
    select <- which(exp2snp.sum[[i]]$rsid %in% ivlist)
    
    # prepare LD matrix for selected IVs
    ld <- as.matrix(as.matrix(ldmatrix)[select, select])
    
    # extract exposure beta and standard error
    bx   <- exp2snp.sum[[i]]$beta[select]
    bxse <- exp2snp.sum[[i]]$se[select]
    
    # extract outcome beta and standard error for current outcome
    by   <- out2snp.sum[[i]]$beta[select]
    byse <- out2snp.sum[[i]]$se[select]
    
    # create MR input object
    dat.mr <- mr_input(
      bx   = bx,
      bxse = bxse,
      by   = by,
      byse = byse,
      correlation = ld,
      snps = ivlist
    )
    
    # compute MR estimate using IVW with fixed effects
    temp <- try(mr_ivw(dat.mr, model = "fixed", correl = TRUE))
    
    # handle errors in MR computation
    if (inherits(temp, "try-error")) {
      
      # compute eigenvalues of ld
      eig <- eigen(ld, symmetric = TRUE, only.values = TRUE)
      lambda_min <- min(eig$values)
      
      # calculate epsilon to make the matrix positive definite
      if (lambda_min <= 0) {
        epsilon <- -lambda_min + 1e-8
      } else {
        epsilon <- 0
      }
      
      # adjust the matrix by adding epsilon to the diagonal
      ld_adjusted <- ld + diag(epsilon, nrow(ld))
      
      # update MR input object
      dat.mr <- mr_input(
        bx   = bx,
        bxse = bxse,
        by   = by,
        byse = byse,
        correlation = ld_adjusted,
        snps = ivlist
      )
      
      # re-compute MR estimate using IVW with fixed effects
      temp <- mr_ivw(dat.mr, model = "fixed", correl = TRUE)
      
      # organize MR results
      temp1 <- data.frame(
        rep_num  = i,
        r2_thres = thres[j],
        nsnp     = temp$SNPs,
        ivw_model = temp$Model,
        beta     = temp$Estimate,
        se       = temp$StdError,
        p        = temp$Pvalue,
        lci      = temp$CILower,
        uci      = temp$CIUpper,
        epsilon  = epsilon
      )
      
    } else {
      
      # organize MR results (no LD adjustment)
      temp1 <- data.frame(
        rep_num  = i,
        r2_thres = thres[j],
        nsnp     = temp$SNPs,
        ivw_model = temp$Model,
        beta     = temp$Estimate,
        se       = temp$StdError,
        p        = temp$Pvalue,
        lci      = temp$CILower,
        uci      = temp$CIUpper,
        epsilon  = 0
      )
    }
    
    # append to this replicate's results
    if (is.null(res_i)) {
      res_i <- temp1
    } else {
      res_i <- rbind(res_i, temp1)
    }
    
    # print one progress message for this (i, j) combination
    cat("replicate =", i, "and threshold =", thres[j], "is completed\n")
    flush.console()
    
  }  # end j-loop
  
  # store this replicate's full results in the list
  pruning.mr[[i]] <- res_i
  
}  # end i-loop

# quick check
str(pruning.mr[[1]])
head(pruning.mr[[1]])


# save the results
save(pruning.mr,
     file="data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_ResultsMR_20251117.RData")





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


# load in the simulation dataset for pleiotropy
load("data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_20251117.RData")

# load. in results for R2
load("data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_ResultsR2_20251117.RData")



# get columns for IV SNPs at each collinearity threshold
tplist <- grep("^collinear", colnames(cojo.results[[1]]$cojo.snplist))

# extract collinearity thresholds
thres <- as.numeric(gsub("collinear", "", colnames(cojo.results[[1]]$cojo.snplist)[tplist]))


# prepare a list to store MR results for each replicate
n_rep   <- length(cojo.results)
n_thres <- length(tplist)

cojo.mr <- vector("list", n_rep)

for (i in 1:n_rep) {
  
  # container for this replicate's results
  res_i <- NULL
  
  for (j in 1:n_thres) {
    
    # select IV SNPs for the current threshold
    ivlist <- cojo.results[[i]]$cojo.snplist %>%
      dplyr::filter(.[[tplist[j]]] == 1) %>%
      dplyr::pull(rsid)
    
    head(ivlist)
    
    # get indices of selected IVs
    select <- which(exp2snp.sum[[i]]$rsid %in% ivlist)
    
    # prepare LD matrix for selected IVs
    ld <- as.matrix(as.matrix(ldmatrix)[select, select])
    
    # extract exposure beta and standard error
    bx   <- exp2snp.sum[[i]]$beta[select]
    bxse <- exp2snp.sum[[i]]$se[select]
    
    # extract outcome beta and standard error for current outcome
    by   <- out2snp.sum[[i]]$beta[select]
    byse <- out2snp.sum[[i]]$se[select]
    
    # create MR input object
    dat.mr <- mr_input(
      bx   = bx,
      bxse = bxse,
      by   = by,
      byse = byse,
      correlation = ld,
      snps = ivlist
    )
    
    # compute MR estimate using IVW with fixed effects
    temp <- try(mr_ivw(dat.mr, model = "fixed", correl = TRUE))
    
    # handle errors in MR computation
    if (inherits(temp, "try-error")) {
      
      # compute eigenvalues of ld
      eig <- eigen(ld, symmetric = TRUE, only.values = TRUE)
      lambda_min <- min(eig$values)
      
      # calculate epsilon to make the matrix positive definite
      if (lambda_min <= 0) {
        epsilon <- -lambda_min + 1e-8
      } else {
        epsilon <- 0
      }
      
      # adjust the matrix by adding epsilon to the diagonal
      ld_adjusted <- ld + diag(epsilon, nrow(ld))
      
      # update MR input object
      dat.mr <- mr_input(
        bx   = bx,
        bxse = bxse,
        by   = by,
        byse = byse,
        correlation = ld_adjusted,
        snps = ivlist
      )
      
      # re-compute MR estimate using IVW with fixed effects
      temp <- mr_ivw(dat.mr, model = "fixed", correl = TRUE)
      
      # organize MR results
      temp1 <- data.frame(
        rep_num   = i,
        collinear  = thres[j],
        nsnp      = temp$SNPs,
        ivw_model = temp$Model,
        beta      = temp$Estimate,
        se        = temp$StdError,
        p         = temp$Pvalue,
        lci       = temp$CILower,
        uci       = temp$CIUpper,
        epsilon   = epsilon
      )
      
    } else {
      
      # organize MR results (no LD adjustment)
      temp1 <- data.frame(
        rep_num   = i,
        collinear  = thres[j],
        nsnp      = temp$SNPs,
        ivw_model = temp$Model,
        beta      = temp$Estimate,
        se        = temp$StdError,
        p         = temp$Pvalue,
        lci       = temp$CILower,
        uci       = temp$CIUpper,
        epsilon   = 0
      )
    }
    
    # append to this replicate's results
    if (is.null(res_i)) {
      res_i <- temp1
    } else {
      res_i <- rbind(res_i, temp1)
    }
    
    # print one progress message for this (i, j) combination
    cat("replicate =", i, "and threshold =", thres[j], "is completed\n")
    flush.console()
    
  }  # end j-loop
  
  # store this replicate's full results in the list
  cojo.mr[[i]] <- res_i
  
}  # end i-loop

# quick check
str(cojo.mr[[1]])
head(cojo.mr[[1]])


# load the results
load("data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_ResultsMR_20251117.RData")


# save the results
save(pruning.mr,
     cojo.mr,
     file="data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_ResultsMR_20251117.RData")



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


# load in the simulation dataset for pleiotropy
load("data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_20251117.RData")

# load. in results for R2
load("data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_ResultsR2_20251117.RData")



# prepare a list to store MR results for each replicate
n_rep   <- length(susie.results)

susie.mr <- vector("list", n_rep)


for (i in 1:n_rep) {
  
  # container for this replicate's results
  res_i <- NULL
  
  # select IV SNPs from SuSiE results
  ivlist <- susie.results[[i]]$susie.snplist %>% filter(susie == 1) %>% pull(rsid)
  
  # get indices of selected IVs
  select <- which(exp2snp.sum[[i]]$rsid %in% ivlist)
  
  # prepare LD matrix for selected IVs
  ld <- as.matrix(ldmatrix)[select, select]
  
  # extract exposure beta and standard error
  bx <- exp2snp.sum[[i]]$beta[select]
  bxse <- exp2snp.sum[[i]]$se[select]
  
  # extract outcome beta and standard error for current outcome
  by <- out2snp.sum[[i]]$beta[select]
  byse <- out2snp.sum[[i]]$se[select]
  
  # create MR input object
  dat.mr <- mr_input(bx = bx,
                     bxse = bxse,
                     by = by,
                     byse = byse,
                     correlation = ld, 
                     snps = ivlist)
  
  # compute MR estimate using IVW with fixed effects
  temp <- try(mr_ivw(dat.mr, model = "fixed", correl = TRUE))
  
  # handle errors in MR computation
  if (inherits(temp, "try-error")) {
    
    # create empty result row on error
    temp1 <- data.frame(rep_num = i,
                        nsnp = length(ivlist),
                        ivw_model = NA,
                        beta = NA, 
                        se = NA, 
                        p = NA, 
                        lci = NA, 
                        uci = NA)
  } else {
    
    # organize successful MR results
    temp1 <- data.frame(rep_num = i,
                        nsnp = temp$SNPs,
                        ivw_model = temp$Model,
                        beta = temp$Estimate, 
                        se = temp$StdError,
                        p = temp$Pvalue, 
                        lci = temp$CILower, 
                        uci = temp$CIUpper)
  }
  
  
  # append to this replicate's results
  if (is.null(res_i)) {
    res_i <- temp1
  } else {
    res_i <- rbind(res_i, temp1)
  }
  
  # print one progress message for this (i, j) combination
  cat("replicate =", i, "is completed\n")
  flush.console()
  
  
  # store this replicate's full results in the list
  susie.mr[[i]] <- res_i
  
  
}  # end j-loop


# quick check
str(susie.mr[[1]])
head(susie.mr[[1]])


# load the results
load("data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_ResultsMR_20251117.RData")


# save the results
save(pruning.mr,
     cojo.mr,
     susie.mr,
     file="data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_ResultsMR_20251117.RData")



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


# load in the simulation dataset for pleiotropy
load("data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_20251117.RData")

# load. in results for R2
load("data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_ResultsR2_20251117.RData")


# prepare a list to store MR results for each replicate
n_rep <- length(pca.results)
pca.mr <- vector("list", n_rep)

# define variance explained thresholds for PCA (same for all replicates)
ldvarSet <- c(seq(0.90, 0.98, by = 0.01),
              seq(0.990, 0.999, by = 0.001))

for (i in 1:n_rep) {
  
  # container for this replicate's results
  res_i <- NULL
  
  # select IV SNPs from PCA results
  ivlist <- pca.results[[i]]$pca.snplist %>% 
    filter(pca == 1) %>% 
    pull(rsid)
  
  # get indices of selected IVs
  select <- which(exp2snp.sum[[i]]$rsid %in% ivlist)
  
  # prepare LD matrix for selected IVs
  ld <- as.matrix(ldmatrix)[select, select]
  
  # extract exposure beta and standard error
  bx   <- exp2snp.sum[[i]]$beta[select]
  bxse <- exp2snp.sum[[i]]$se[select]
  
  # extract outcome beta and standard error for current outcome
  by   <- out2snp.sum[[i]]$beta[select]
  byse <- out2snp.sum[[i]]$se[select]
  
  # create MR input object
  dat.mr <- mr_input(
    bx   = bx,
    bxse = bxse,
    by   = by,
    byse = byse,
    correlation = ld,
    snps = ivlist
  )
  
  # get minimum sample size for exposure
  nx <- min(exp2snp.sum[[i]]$n[select])
  
  # get minimum sample size for outcome
  ny <- min(out2snp.sum[[i]]$n[select])  # or out2snp.sum[[i]]$n if constant
  
  # iterate through variance thresholds
  for (j in 1:length(ldvarSet)) {
    
    # compute MR estimate using PC-GMM
    temp <- try(mr_pcgmm(dat.mr,
                         thre   = ldvarSet[j],
                         robust = FALSE,
                         nx     = nx,
                         ny     = ny))
    
    # handle errors in MR computation
    if (inherits(temp, "try-error")) {
      
      # create empty result row on error
      temp1 <- data.frame(
        rep_num   = i,
        nsnp      = length(ivlist),
        ldvar_spec = ldvarSet[j] * 100,
        nPCs      = NA,
        beta      = NA,
        se        = NA,
        p         = NA,
        lci       = NA,
        uci       = NA
      )
      
    } else {
      
      # organize successful MR results
      temp1 <- data.frame(
        rep_num   = i,
        nsnp      = length(ivlist),
        ldvar_spec = ldvarSet[j] * 100,
        nPCs      = temp$PCs,
        beta      = temp$Estimate,
        se        = temp$StdError,
        p         = temp$Pvalue,
        lci       = temp$CILower,
        uci       = temp$CIUpper
      )
    }
    
    # append to this replicate's results
    if (is.null(res_i)) {
      res_i <- temp1
    } else {
      res_i <- rbind(res_i, temp1)
    }
    
    # print one progress message for this (i, j) combination
    cat("replicate =", i, "and ldvar =", ldvarSet[j], "is completed\n")
    flush.console()
    
  }
  
  # store this replicate's full results in the list
  pca.mr[[i]] <- res_i
  
}

# quick check
str(pca.mr[[1]])
head(pca.mr[[1]])




# quick check
str(pca.mr[[1]])
head(pca.mr[[1]])


# load the results
load("data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_ResultsMR_20251117.RData")


# save the results
save(pruning.mr,
     cojo.mr,
     susie.mr,
     pca.mr,
     file="data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_ResultsMR_20251117.RData")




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


# load in the simulation dataset for pleiotropy
load("data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_20251117.RData")

# load. in results for R2
load("data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_ResultsR2_20251117.RData")


# get columns for IV SNPs at each R² threshold
tplist <- grep("^r2_", colnames(pruningAdjR2.results[[1]]$prune.snplist))


# extract R² thresholds
thres <- as.numeric(gsub("r2_", "", colnames((pruningAdjR2.results[[1]]$prune.snplist))[tplist]))


# prepare a list to store MR results for each replicate
n_rep   <- length(pruningAdjR2.results)
n_thres <- length(tplist)

pruningAdjR2.mr <- vector("list", n_rep)


for (i in 1:n_rep) {
  
  # container for this replicate's results
  res_i <- NULL
  
  for (j in 1:n_thres) {
    
    # select IV SNPs for the current threshold
    ivlist <- pruningAdjR2.results[[i]]$prune.snplist %>%
      dplyr::filter(.[[tplist[j]]] == 1) %>%
      dplyr::pull(rsid)
    
    head(ivlist)
    
    # get indices of selected IVs
    select <- which(exp2snp.sum[[i]]$rsid %in% ivlist)
    
    # prepare LD matrix for selected IVs
    ld <- as.matrix(as.matrix(ldmatrix)[select, select])
    
    # extract exposure beta and standard error
    bx   <- exp2snp.sum[[i]]$beta[select]
    bxse <- exp2snp.sum[[i]]$se[select]
    
    # extract outcome beta and standard error for current outcome
    by   <- out2snp.sum[[i]]$beta[select]
    byse <- out2snp.sum[[i]]$se[select]
    
    # create MR input object
    dat.mr <- mr_input(
      bx   = bx,
      bxse = bxse,
      by   = by,
      byse = byse,
      correlation = ld,
      snps = ivlist
    )
    
    # compute MR estimate using IVW with fixed effects
    temp <- try(mr_ivw(dat.mr, model = "fixed", correl = TRUE))
    
    # handle errors in MR computation
    if (inherits(temp, "try-error")) {
      
      # compute eigenvalues of ld
      eig <- eigen(ld, symmetric = TRUE, only.values = TRUE)
      lambda_min <- min(eig$values)
      
      # calculate epsilon to make the matrix positive definite
      if (lambda_min <= 0) {
        epsilon <- -lambda_min + 1e-8
      } else {
        epsilon <- 0
      }
      
      # adjust the matrix by adding epsilon to the diagonal
      ld_adjusted <- ld + diag(epsilon, nrow(ld))
      
      # update MR input object
      dat.mr <- mr_input(
        bx   = bx,
        bxse = bxse,
        by   = by,
        byse = byse,
        correlation = ld_adjusted,
        snps = ivlist
      )
      
      # re-compute MR estimate using IVW with fixed effects
      temp <- mr_ivw(dat.mr, model = "fixed", correl = TRUE)
      
      # organize MR results
      temp1 <- data.frame(
        rep_num  = i,
        r2_thres = thres[j],
        nsnp     = temp$SNPs,
        ivw_model = temp$Model,
        beta     = temp$Estimate,
        se       = temp$StdError,
        p        = temp$Pvalue,
        lci      = temp$CILower,
        uci      = temp$CIUpper,
        epsilon  = epsilon
      )
      
    } else {
      
      # organize MR results (no LD adjustment)
      temp1 <- data.frame(
        rep_num  = i,
        r2_thres = thres[j],
        nsnp     = temp$SNPs,
        ivw_model = temp$Model,
        beta     = temp$Estimate,
        se       = temp$StdError,
        p        = temp$Pvalue,
        lci      = temp$CILower,
        uci      = temp$CIUpper,
        epsilon  = 0
      )
    }
    
    # append to this replicate's results
    if (is.null(res_i)) {
      res_i <- temp1
    } else {
      res_i <- rbind(res_i, temp1)
    }
    
    # print one progress message for this (i, j) combination
    cat("replicate =", i, "and threshold =", thres[j], "is completed\n")
    flush.console()
    
  }  # end j-loop
  
  # store this replicate's full results in the list
  pruningAdjR2.mr[[i]] <- res_i
  
}  # end i-loop

# quick check
str(pruningAdjR2.mr[[1]])
head(pruningAdjR2.mr[[1]])


# load the results
load("data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_ResultsMR_20251117.RData")


# save the results
save(pruning.mr,
     cojo.mr,
     susie.mr,
     pca.mr,
     pruningAdjR2.mr,
     file="data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_ResultsMR_20251117.RData")






#===============================================================================
#
# 6. plot mr estimate
#
#===============================================================================


rm(list=ls())
setwd("/home/az452/rds/hpc-work/cisMR_iv")
library(tidyr)
library(dplyr)
library(data.table)
library(ggplot2)
library(ggpubr)
library(scales)
library(colorspace)


# load in the dataset
load("data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_ResultsMR_20251117.RData")


# collate results

## lead
lead <- bind_rows(pruningAdjR2.mr) %>% 
  filter(r2_thres==0) %>% 
  mutate(method="Lead") %>% 
  relocate(method, .before = rep_num) %>% 
  select(-r2_thres) %>% 
  rename(niv=nsnp)

head(lead)

## pruning
pruning <- bind_rows(pruningAdjR2.mr) %>% 
  filter(r2_thres %in% c(0.1, 0.2, 0.4)) %>% 
  mutate(method = case_when(
    r2_thres == 0.1 ~ "Pruning (0.1)",
    r2_thres == 0.2 ~ "Pruning (0.2)",
    r2_thres == 0.4 ~ "Pruning (0.4)")
  ) %>%
  relocate(method, .before = rep_num) %>% 
  select(-r2_thres) %>% 
  rename(niv=nsnp)

head(pruning)

## cojo
cojo <- bind_rows(cojo.mr) %>% 
  filter(collinear %in% c(0.1, 0.5, 0.9)) %>%
  mutate(method = case_when(
    collinear == 0.1 ~ "COJO (0.1)",
    collinear == 0.5 ~ "COJO (0.5)",
    collinear == 0.9 ~ "COJO (0.9)")
  ) %>% 
  relocate(method, .before = rep_num) %>% 
  select(-collinear) %>% 
  rename(niv=nsnp)

head(cojo)


## pca
pca <- bind_rows(pca.mr) %>% 
  mutate(method="PCA") %>% 
  filter(ldvar_spec %in% c(99, 99.5, 99.9)) %>%
  mutate(method = case_when(
    ldvar_spec == 99 ~ "PCA (99%)",
    ldvar_spec == 99.5 ~ "PCA (99.5%)",
    ldvar_spec == 99.9 ~ "PCA (99.9%)")
  ) %>%
  relocate(method, .before = rep_num) %>% 
  select(-c(ldvar_spec,nsnp)) %>% 
  rename(niv=nPCs)

head(pca)


## susie
susie <- bind_rows(susie.mr) %>% 
  mutate(method="SuSiE") %>% 
  relocate(method, .before = rep_num) %>% 
  rename(niv=nsnp)

head(susie)


# Combine all results into a single dataframe
dat <- bind_rows(lead, pruning, cojo, pca, susie)

head(dat)



# pre-processing data
plot_dat <- dat %>%
  mutate(method = factor(method, levels = c("Lead", "Pruning (0.1)", "Pruning (0.2)", "Pruning (0.4)",
                                            "COJO (0.1)", "COJO (0.5)", "COJO (0.9)",
                                            "PCA (99%)", "PCA (99.5%)", "PCA (99.9%)", "SuSiE")),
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



#
# plot the graph
#
#===============================================================================


pbox <- ggplot(plot_dat, aes(x = method, y = beta, fill = fill_color)) +
  geom_boxplot() +
  geom_hline(yintercept = 0,
             linetype = "dashed", color = "red", size = 0.7) +
  scale_x_discrete(labels = ~ gsub(" \\(", "\n(", .)) +
  labs(y = "MR estimate") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5, size = 11, face = "bold"),
    panel.grid.major.x = element_blank(),
    axis.title.x = element_blank(),
    #    plot.margin = margin(t = 5, r = 20, b = 5, l = 20)
  ) +
  scale_fill_identity(guide = "none") +
  scale_y_continuous(
    limits = c(-0.1, 0.3),
    breaks = seq(-0.1, 0.3, by = 0.1)
  )

pbox



# save the graph
ggsave(filename = "simulation_2csnpPleiotropy_20251117.pdf",
       plot = pbox,
       path = "plot/simulation",
       scale = 0.9,
       width = 14,
       height = 8,
       units = "in",
       dpi = 300)

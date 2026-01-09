
# Outlines of the script:
# Remove the 1 causal SNP and its correlated SNPs with r2 > 0.40
#
# 1) Remove the 1 causal SNP and its correlated SNPs with r2 > 0.40
#   - Aim
#     - Remove the causal SNP (rs8046891) and all SNPs with r2 > 0.40 from the simulated dataset.
#   - Key steps
#     - Load original 1-causal-SNP simulation dataset.
#     - Identify rs8046891 position in LD matrix.
#     - Compute r threshold as sqrt(0.40) and select SNPs with |r| > threshold.
#     - Remove these SNPs from:
#       - SNP metadata (snp.meta)
#       - LD matrix (ldmatrix)
#       - per-replicate summary stats (summary1snp list)
#       - genotype matrices (genotype, genotype.raw)
#     - Save updated dataset as rdata_haptoglobin_simulation_1csnpRemoved2_20251113.RData.
#
# 2) pruning approach for variant selection
#   - Aim
#     - Apply LD-based pruning (over a grid of r2 thresholds) to select IVs and compute R² for each replicate.
#   - Key steps
#     - Load 1csnpRemoved2 dataset.
#     - Define pruningFun():
#       - Filter SNPs to p < 0.001 and subset LD.
#       - For each r2 threshold:
#         - Iteratively select SNPs by largest z-score, pruning SNPs above correlation threshold.
#         - Compute R² and number of SNPs for selected set via instruments().
#         - Record inclusion indicators in prune.snplist.
#       - Return prune.snplist and prune.R2 per replicate.
#     - Run pruningFun() over all replicates using foreach.
#     - Check missingness of R² and save pruning.results into rdata_haptoglobin_simulation_1csnpRemoved2_results_20251113.RData.
#
# 3) cojo approach for variant selection
#   - Aim
#     - Use GCTA-COJO on the r2 > 0.40–filtered dataset to identify conditionally independent SNPs and compute R².
#   - Key steps (R: preparation)
#     - Load 1csnpRemoved2 dataset.
#     - Create:
#       - SNP list file for COJO (--extract).
#       - Sample list file matching simulation individuals (--keep).
#       - Per-replicate summary stats files for COJO (cojo1snpRemoved2 directory).
#   - Key steps (terminal: GCTA)
#     - Run GCTA-COJO across:
#       - Replicates i = 1..100.
#       - Collinearity parameters j = 0.1..0.9.
#     - Save outputs in cojo1snpRemoved2.
#     - Verify expected output files for each replicate.
#   - Key steps (R: post-processing)
#     - Define cojoFun():
#       - For each replicate, read .jma.cojo files across collinearity values.
#       - Build SNP inclusion matrix (cojo.snplist) over collinearity settings.
#       - Compute R² and number of SNPs per collinearity via instruments().
#       - Return cojo.results, cojo.snplist, cojo.R2 per replicate.
#     - Run cojoFun() over all replicates, check missingness, and update results object in *_1csnpRemoved2_results_20251113.RData.
#
# 4) PCA approach for variant selection
#   - Aim
#     - Use PCA-based instruments on the r2 > 0.40–filtered dataset to summarise LD structure and quantify R².
#   - Key steps
#     - Load 1csnpRemoved2 dataset.
#     - Define pcaFun():
#       - Filter SNPs to p < 0.001 and subset LD.
#       - Pre-prune extremely high LD SNPs (r2 > 0.95) before PCA to stabilise decomposition.
#       - For a grid of LD variance targets (ldvarSet):
#         - Run pcinstruments() to obtain PC-based instruments.
#         - Record:
#           - Number of PCs,
#           - Specified vs observed LD variance explained,
#           - Resulting R² (%).
#       - Construct pca.snplist (SNPs marked for PCA) and pca.R2 (R² summaries).
#     - Apply pcaFun() to all replicates with foreach.
#     - Check missingness and add pca.results to *_1csnpRemoved2_results_20251113.RData.
#
# 5) Susie approach for variant selection
#   - Aim
#     - Use SuSiE-RSS on the r2 > 0.40–filtered dataset to form credible sets and select one SNP (highest PIP) per set, then compute R².
#   - Key steps
#     - Load 1csnpRemoved2 dataset.
#     - Define susieFun():
#       - Filter SNPs to p < 0.001 and subset LD.
#       - Fit susie_rss() on summary statistics and LD matrix.
#       - Extract credible sets from summary(fitted.rss)$cs.
#       - For each credible set:
#         - Retrieve rsid and PIP of SNPs and build susie.results (cs, rsid, pip).
#       - Select one SNP per credible set by highest PIP (snp.select).
#       - Compute R² for selected SNP set via instruments().
#       - Build susie.snplist (with inclusion indicator) and susie.R2 (nsnp, R²).
#       - Attach rep_num and return list per replicate.
#     - Run susieFun() across all replicates using foreach.
#     - Check R² missingness and update results in *_1csnpRemoved2_results_20251113.RData.
#
# 6) true R2 explained by the causal SNP (individual-level data)
#   - Aim
#     - Obtain the “true” R² for rs8046891 from individual-level data, for comparison with all selection methods.
#   - Key steps
#     - Load original 1csnp simulation dataset (with rs8046891 present).
#     - Define csnpFun():
#       - Combine genotype (rs8046891) with exposure for each replicate.
#       - Fit lm(exp ~ rs8046891) and extract R² (%).
#     - Apply csnpFun() across exp1snp replicates to form csnp.results.
#     - Check missingness and save csnp.results alongside other results in *_1csnpRemoved2_results_20251113.RData.
#
# 7) true variance explained by the causal SNP (summary data from univariate analysis)
#   - Aim
#     - Compute R² for rs8046891 using univariate summary stats and LD, mirroring GWAS-style variance explained.
#   - Key steps
#     - Load original 1csnp simulation dataset (summary1snp, ldmatrix).
#     - For each replicate in summary1snp:
#       - Identify row corresponding to rs8046891.
#       - Extract beta, SE, n, and the 1×1 LD submatrix.
#       - Use instruments() to compute R² from summary-level data.
#       - Store results in csnpSum.results as (csnp.snplist, csnp.R2).
#     - Check missingness of R² and update *_1csnpRemoved2_results_20251113.RData with csnpSum.results.
#
# 8) pruning approach (with added adjusted R2) for variant selection
#   - Aim
#     - Refine pruning to accept new SNPs only if they improve adjusted R², producing more parsimonious yet informative IV sets.
#   - Key steps
#     - Load 1csnpRemoved2 dataset.
#     - Redefine pruningFun() (adjusted-R² version):
#       - Filter SNPs to p < 0.001 and subset LD.
#       - For each LD r2 threshold:
#         - Iteratively propose SNPs (highest z-score among remaining).
#         - Check LD submatrix is positive definite (chol).
#         - Compute adjusted R² using instruments() with candidate set.
#         - Accept SNP only if adjusted R² increases; otherwise discard and move on.
#         - Record final SNP set, R² and number of SNPs for that threshold.
#         - Update prune.snplist indicators accordingly.
#     - Run adjusted-R² pruning across all replicates (pruningAdjR2.results).
#     - Check missingness for R² and save pruningAdjR2.results together with pruning.results, cojo.results, pca.results, susie.results, csnp.results, and csnpSum.results in *_1csnpRemoved2_results_20251113.RData.


# High-level outline for simulation script (r2 > 0.40 removal)
#
# 1) Remove the 1 causal SNP and its correlated SNPs with r2 > 0.40
#   - Aim
#     - Remove the causal SNP (rs8046891) and all SNPs with r2 > 0.40 from the simulated dataset.
#   - Key steps
#     - Load original 1-causal-SNP simulation dataset.
#     - Identify rs8046891 position in LD matrix.
#     - Compute r threshold as sqrt(0.40) and select SNPs with |r| > threshold.
#     - Remove these SNPs from:
#       - SNP metadata (snp.meta)
#       - LD matrix (ldmatrix)
#       - per-replicate summary stats (summary1snp list)
#       - genotype matrices (genotype, genotype.raw)
#     - Save updated dataset as rdata_haptoglobin_simulation_1csnpRemoved2_20251113.RData.
#
# 2) pruning approach for variant selection
#   - Aim
#     - Apply LD-based pruning (over a grid of r2 thresholds) to select IVs and compute R² for each replicate.
#   - Key steps
#     - Load 1csnpRemoved2 dataset.
#     - Define pruningFun():
#       - Filter SNPs to p < 0.001 and subset LD.
#       - For each r2 threshold:
#         - Iteratively select SNPs by largest z-score, pruning SNPs above correlation threshold.
#         - Compute R² and number of SNPs for selected set via instruments().
#         - Record inclusion indicators in prune.snplist.
#       - Return prune.snplist and prune.R2 per replicate.
#     - Run pruningFun() over all replicates using foreach.
#     - Check missingness of R² and save pruning.results into rdata_haptoglobin_simulation_1csnpRemoved2_results_20251113.RData.
#
# 3) cojo approach for variant selection
#   - Aim
#     - Use GCTA-COJO on the r2 > 0.40–filtered dataset to identify conditionally independent SNPs and compute R².
#   - Key steps (R: preparation)
#     - Load 1csnpRemoved2 dataset.
#     - Create:
#       - SNP list file for COJO (--extract).
#       - Sample list file matching simulation individuals (--keep).
#       - Per-replicate summary stats files for COJO (cojo1snpRemoved2 directory).
#   - Key steps (terminal: GCTA)
#     - Run GCTA-COJO across:
#       - Replicates i = 1..100.
#       - Collinearity parameters j = 0.1..0.9.
#     - Save outputs in cojo1snpRemoved2.
#     - Verify expected output files for each replicate.
#   - Key steps (R: post-processing)
#     - Define cojoFun():
#       - For each replicate, read .jma.cojo files across collinearity values.
#       - Build SNP inclusion matrix (cojo.snplist) over collinearity settings.
#       - Compute R² and number of SNPs per collinearity via instruments().
#       - Return cojo.results, cojo.snplist, cojo.R2 per replicate.
#     - Run cojoFun() over all replicates, check missingness, and update results object in *_1csnpRemoved2_results_20251113.RData.
#
# 4) PCA approach for variant selection
#   - Aim
#     - Use PCA-based instruments on the r2 > 0.40–filtered dataset to summarise LD structure and quantify R².
#   - Key steps
#     - Load 1csnpRemoved2 dataset.
#     - Define pcaFun():
#       - Filter SNPs to p < 0.001 and subset LD.
#       - Pre-prune extremely high LD SNPs (r2 > 0.95) before PCA to stabilise decomposition.
#       - For a grid of LD variance targets (ldvarSet):
#         - Run pcinstruments() to obtain PC-based instruments.
#         - Record:
#           - Number of PCs,
#           - Specified vs observed LD variance explained,
#           - Resulting R² (%).
#       - Construct pca.snplist (SNPs marked for PCA) and pca.R2 (R² summaries).
#     - Apply pcaFun() to all replicates with foreach.
#     - Check missingness and add pca.results to *_1csnpRemoved2_results_20251113.RData.
#
# 5) Susie approach for variant selection
#   - Aim
#     - Use SuSiE-RSS on the r2 > 0.40–filtered dataset to form credible sets and select one SNP (highest PIP) per set, then compute R².
#   - Key steps
#     - Load 1csnpRemoved2 dataset.
#     - Define susieFun():
#       - Filter SNPs to p < 0.001 and subset LD.
#       - Fit susie_rss() on summary statistics and LD matrix.
#       - Extract credible sets from summary(fitted.rss)$cs.
#       - For each credible set:
#         - Retrieve rsid and PIP of SNPs and build susie.results (cs, rsid, pip).
#       - Select one SNP per credible set by highest PIP (snp.select).
#       - Compute R² for selected SNP set via instruments().
#       - Build susie.snplist (with inclusion indicator) and susie.R2 (nsnp, R²).
#       - Attach rep_num and return list per replicate.
#     - Run susieFun() across all replicates using foreach.
#     - Check R² missingness and update results in *_1csnpRemoved2_results_20251113.RData.
#
# 6) true R2 explained by the causal SNP (individual-level data)
#   - Aim
#     - Obtain the “true” R² for rs8046891 from individual-level data, for comparison with all selection methods.
#   - Key steps
#     - Load original 1csnp simulation dataset (with rs8046891 present).
#     - Define csnpFun():
#       - Combine genotype (rs8046891) with exposure for each replicate.
#       - Fit lm(exp ~ rs8046891) and extract R² (%).
#     - Apply csnpFun() across exp1snp replicates to form csnp.results.
#     - Check missingness and save csnp.results alongside other results in *_1csnpRemoved2_results_20251113.RData.
#
# 7) true variance explained by the causal SNP (summary data from univariate analysis)
#   - Aim
#     - Compute R² for rs8046891 using univariate summary stats and LD, mirroring GWAS-style variance explained.
#   - Key steps
#     - Load original 1csnp simulation dataset (summary1snp, ldmatrix).
#     - For each replicate in summary1snp:
#       - Identify row corresponding to rs8046891.
#       - Extract beta, SE, n, and the 1×1 LD submatrix.
#       - Use instruments() to compute R² from summary-level data.
#       - Store results in csnpSum.results as (csnp.snplist, csnp.R2).
#     - Check missingness of R² and update *_1csnpRemoved2_results_20251113.RData with csnpSum.results.
#
# 8) pruning approach (with added adjusted R2) for variant selection
#   - Aim
#     - Refine pruning to accept new SNPs only if they improve adjusted R², producing more parsimonious yet informative IV sets.
#   - Key steps
#     - Load 1csnpRemoved2 dataset.
#     - Redefine pruningFun() (adjusted-R² version):
#       - Filter SNPs to p < 0.001 and subset LD.
#       - For each LD r2 threshold:
#         - Iteratively propose SNPs (highest z-score among remaining).
#         - Check LD submatrix is positive definite (chol).
#         - Compute adjusted R² using instruments() with candidate set.
#         - Accept SNP only if adjusted R² increases; otherwise discard and move on.
#         - Record final SNP set, R² and number of SNPs for that threshold.
#         - Update prune.snplist indicators accordingly.
#     - Run adjusted-R² pruning across all replicates (pruningAdjR2.results).
#     - Check missingness for R² and save pruningAdjR2.results together with pruning.results, cojo.results, pca.results, susie.results, csnp.results, and csnpSum.results in *_1csnpRemoved2_results_20251113.RData.
#
#======================================================================================================================================


#
# 1) Remove the 1 causal SNP and its correlated SNPs with r2 > 0.40
#
#===============================================================================

rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(forcats)
library(data.table)
library(foreach)

# load in the simulation dataset
load("data/simulation/rdata_haptoglobin_simulation_1csnp_20250709.RData")

# find the row position of the causal SNP (rs8046891)
csnp.pos <- which(summary1snp[[1]]$rsid == "rs8046891")

# set the correlation threshold r (here r = sqrt(r^2 = 0.40))
rthres <- sqrt(0.40)

# extract the row of the LD matrix corresponding to the causal SNP
csnp.row <- as.matrix(ldmatrix)[csnp.pos, ]

# identify all SNP indices with high LD to the causal SNP (|r| > rthres)
# this will include the causal SNP itself
snplist <- which(csnp.row > rthres | csnp.row < -rthres)
length(snplist)

# rsid for the snplist
snplist.rsid <- snp.meta[snplist, ] %>%
  pull(rsid)

# remove those high-LD SNPs from the SNP metadata
snp.meta0 <- snp.meta[-snplist, ]
dim(snp.meta0)

# prune the LD matrix by removing the same SNPs from rows and columns
ldmatrix0 <- as.matrix(ldmatrix)[-snplist, -snplist]
dim(ldmatrix0)

# for each replicate in summary1snp, remove the same SNP rows (by index)
summary1snp0 <- lapply(summary1snp, function(dat) dat[-snplist, ])
dim(summary1snp0[[1]])

# remove those snps from the genotyping data
genotype0 <- genotype %>%
  select(-all_of(snplist.rsid))
dim(genotype0)

genotype.raw0 <- genotype.raw %>%
  select(-all_of(snplist.rsid))
dim(genotype.raw0)

# rename the objects
ldmatrix     <- ldmatrix0
snp.meta     <- snp.meta0
summary1snp  <- summary1snp0
genotype     <- genotype0
genotype.raw <- genotype.raw0

# save the updated dataset
save(genotype,
     genotype.raw,
     exp1snp,
     summary1snp,
     snp.meta,
     ldmatrix,
     file = "data/simulation/rdata_haptoglobin_simulation_1csnpRemoved2_20251113.RData")



#
# 2) pruning approach for variant selection
#
#-------------------------------------------------------------------------------

rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(forcats)
library(data.table)
library(foreach)
source("script/function_instruments.R")

pruningFun <- function(rep_num, snp.exp, ldmatrix) {
  
  prune.snplist <- snp.exp %>%
    dplyr::select(rsid,
                  bx  = beta,
                  bxse = se,
                  p)
  
  # restrict to SNPs with p < 0.001
  rest    <- which(snp.exp$p < 0.001)
  snp.exp <- snp.exp[rest, ]
  ld      <- as.matrix(ldmatrix)[rest, rest]
  
  table(paste0(snp.exp$rsid,".",snp.exp$ea,".",snp.exp$nea) == colnames(ld))
  
  rho   <- ld
  bx    <- snp.exp %>% pull(beta)
  bxse  <- snp.exp %>% pull(se)
  maf   <- snp.exp %>%
    mutate(maf = if_else(eaf < 0.5, eaf, 1 - eaf)) %>%
    pull(maf)
  zscore <- snp.exp %>%
    mutate(z = abs(beta/se)) %>%
    pull(z)
  n <- snp.exp %>% pull(n)
  
  nsnp  <- NULL
  R2_sd <- NULL
  
  r2.thres <- seq(0, 0.8, by = 0.02)
  set.seed(496)
  
  for (i in seq_along(r2.thres)) {
    
    select <- NULL
    thres  <- sqrt(r2.thres[i])
    pvalue <- snp.exp$p
    zscore <- abs(snp.exp$beta / snp.exp$se)
    j      <- 1
    
    while (min(pvalue) < 0.001) {
      
      maxi <- which(zscore == max(zscore))
      if (length(maxi) > 1) {
        maxi_select <- sample(maxi, 1)
      } else {
        maxi_select <- maxi
      }
      
      select[j] <- maxi_select
      
      pvalue[which(abs(rho[maxi_select, ]) > thres)] <- 1
      zscore[which(abs(rho[maxi_select, ]) > thres)] <- 0
      
      j <- j + 1
    }
    
    rho_select <- rho[select, select]
    result     <- instruments(bx = bx[select], sx = bxse[select], ld = rho_select, n = min(n[select]))
    R2_sd[i]   <- result$Rsq * 100
    nsnp[i]    <- length(bx[select])
    
    snplist_select <- snp.exp$rsid[select]
    prune.snplist[, paste0("r2_", r2.thres[i])] <-
      ifelse(prune.snplist$rsid %in% snplist_select, 1, 0)
  }
  
  prune.R2 <- data.frame(r2.thres, nsnp, R2_sd)
  colnames(prune.R2) <- c("r2_thres","nsnp","R2sd_per")
  
  prune.snplist$rep_num <- rep_num
  prune.R2$rep_num      <- rep_num
  
  return(list(prune.snplist = prune.snplist,
              prune.R2      = prune.R2))
}

# load the new “r2 > 0.40 removed” dataset
load("data/simulation/rdata_haptoglobin_simulation_1csnpRemoved2_20251113.RData")

pruning.results <- foreach(i = 1:length(summary1snp)) %do% {
  results <- pruningFun(rep_num  = i,
                        snp.exp  = summary1snp[[i]],
                        ldmatrix = ldmatrix)
  print(paste0("rep_num=", i, " is done!"))
  results
}

pruning.results[[1]]$prune.R2
pruning.results[[1]]$prune.snplist[1:10, 1:10]

missingCK <- do.call(rbind, lapply(pruning.results, function(x) x[["prune.R2"]])) %>%
  select(rep_num, r2_thres, nsnp, R2sd_per) %>%
  mutate(method = "pruning")

sum(is.na(missingCK$R2sd_per))

save(pruning.results,
     file = "data/simulation/rdata_haptoglobin_simulation_1csnpRemoved2_results_20251113.RData")



#
# 3) cojo approach for variant selection
#
#-------------------------------------------------------------------------------
# (R: prepare SNP list, sample list, and summary stats)

rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(forcats)
library(data.table)

load("data/simulation/rdata_haptoglobin_simulation_1csnpRemoved2_20251113.RData")

# SNP list
snp.list <- as.data.frame(colnames(genotype[,-1]))
colnames(snp.list) <- "rsid"

write.table(snp.list,
            "data/simulation/txt_snplist_in_haptoglobin_simulation_1csnpRemoved2.txt",
            quote = FALSE,
            sep   = "\t",
            row.names = FALSE,
            col.names = FALSE)

# sample list
rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(forcats)
library(data.table)

load("data/simulation/rdata_haptoglobin_simulation_1csnpRemoved2_20251113.RData")

sample.all <- fread("data/haptoglobin/snps_in_haptoglobin.fam",
                    header = FALSE)

sample.list <- genotype %>%
  select(BSU_ID) %>%
  rename(V1 = BSU_ID)

sample.list1 <- sample.all %>%
  right_join(sample.list, by = "V1")

write.table(sample.list1,
            "data/simulation/txt_samplelist_COJO_simulation_1csnpRemoved2.txt",
            quote = FALSE,
            sep   = "\t",
            row.names = FALSE,
            col.names = FALSE)

# summary stats for COJO
rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(forcats)
library(data.table)

load("data/simulation/rdata_haptoglobin_simulation_1csnpRemoved2_20251113.RData")

for (i in 1:length(summary1snp)) {
  
  snp.exp <- summary1snp[[i]] %>%
    dplyr::select(SNP  = rsid,
                  A1   = ea,
                  A2   = nea,
                  freq = eaf,
                  b    = beta,
                  se,
                  p,
                  N    = n)
  
  fileName <- paste0("data/simulation/cojo1snpRemoved2/txt_summarystats_cojo_sim_rep", i, ".ma")
  write.table(snp.exp,
              file      = fileName,
              quote     = FALSE,
              sep       = "\t",
              row.names = FALSE,
              col.names = TRUE)
}



#
# In the terminal, run COJO to identify IV
#
#===============================================================================

cd ~/rds/hpc-work/cisMR_iv/data/simulation/

for i in $(seq 1 1 100)
do
  for j in $(seq 0.1 0.1 0.9)
  do
  ./gcta-1.94.1 --bfile ~/rds/hpc-work/cisMR_iv/data/haptoglobin/snps_in_haptoglobin \
  --keep    ~/rds/hpc-work/cisMR_iv/data/simulation/txt_samplelist_COJO_simulation_1csnpRemoved2.txt \
  --extract ~/rds/hpc-work/cisMR_iv/data/simulation/txt_snplist_in_haptoglobin_simulation_1csnpRemoved2.txt \
  --cojo-file ~/rds/hpc-work/cisMR_iv/data/simulation/cojo1snpRemoved2/txt_summarystats_cojo_sim_rep${i}.ma \
  --cojo-slct \
  --cojo-p 1e-3 \
  --cojo-collinear ${j} \
  --out ~/rds/hpc-work/cisMR_iv/data/simulation/cojo1snpRemoved2/sim_cojo_p0.001_rep${i}_collinear${j}
  done
done

check files:
cd ~/rds/hpc-work/cisMR_iv/data/simulation/cojo1snpRemoved2/
output_file="0_check.txt"
for i in $(seq 1 100); do
  count=$(ls | grep "sim_cojo_p0.001_rep$i" | wc -l)
  echo "Files with rep$i: $count" >> "$output_file"
done



#
# in R, process results from COJO analysis
#
#===============================================================================

rm(list=ls())
setwd("/home/az452/rds/hpc-work/cisMR_iv")
library(tidyr)
library(dplyr)
library(data.table)
library(foreach)
source("script/function_instruments.R")

cojoFun <- function(rep_num, snp.exp, ldmatrix) {
  
  rho  <- as.matrix(ldmatrix)
  bx   <- snp.exp %>% pull(beta)
  bxse <- snp.exp %>% pull(se)
  maf  <- snp.exp %>%
    mutate(maf = if_else(eaf < 0.5, eaf, 1 - eaf)) %>%
    pull(maf)
  n <- snp.exp %>% pull(n)
  
  cojo.snplist <- snp.exp %>%
    dplyr::select(rsid)
  
  nsnp  <- NULL
  R2_sd <- NULL
  
  collinear <- seq(0.1, 0.9, by = 0.1)
  
  for (i in 1:length(collinear)) {
    
    filename <- paste0("data/simulation/cojo1snpRemoved2/sim_cojo_p0.001_rep",
                       rep_num,"_collinear",collinear[i],".jma.cojo")
    cojo.temp <- fread(filename,
                       header = TRUE,
                       sep    = "\t")
    
    cojo.temp$rep_num   <- rep_num
    cojo.temp$collinear <- collinear[i]
    
    snplist <- cojo.temp %>% pull(SNP)
    
    cojo.snplist <- cojo.snplist %>%
      mutate(list = if_else(rsid %in% snplist, 1, 0))
    colnames(cojo.snplist)[i + 1] <- paste0("collinear", collinear[i])
    
    select <- which(snp.exp$rsid %in% snplist)
    rho_select <- rho[select, select]
    
    result   <- instruments(bx = bx[select], sx = bxse[select], ld = rho_select, n = min(n[select]))
    R2_sd[i] <- result$Rsq * 100
    nsnp[i]  <- length(snplist)
    
    if (i == 1) {
      cojo.results <- cojo.temp
    } else {
      cojo.results <- rbind(cojo.results, cojo.temp)
    }
    
    print(paste0("collinear=", collinear[i], " is done"))
  }
  
  cojo.snplist <- snp.exp %>%
    dplyr::select(rsid,
                  bx  = beta,
                  bxse = se,
                  p) %>%
    left_join(cojo.snplist, by = "rsid")
  
  cojo.R2 <- data.frame(collinear, nsnp, R2_sd)
  colnames(cojo.R2) <- c("collinear","snpnum","R2sd_per")
  cojo.R2$rep_num   <- rep_num
  
  cojo.R2 <- cojo.R2 %>%
    dplyr::select(rep_num, collinear, snpnum, R2sd_per)
  
  return(list(cojo.results = cojo.results,
              cojo.snplist = cojo.snplist,
              cojo.R2      = cojo.R2))
}

load("data/simulation/rdata_haptoglobin_simulation_1csnpRemoved2_20251113.RData")

cojo.results <- foreach(i = 1:length(summary1snp)) %do% {
  results <- cojoFun(rep_num  = i,
                     snp.exp  = summary1snp[[i]],
                     ldmatrix = ldmatrix)
  print(paste0("rep_num=", i, " is done!"))
  results
}

cojo.results[[1]]$cojo.R2
cojo.results[[1]]$cojo.snplist[1:10, 1:10]

missingCK <- do.call(rbind, lapply(cojo.results, function(x) x[["cojo.R2"]])) %>%
  select(rep_num, collinear, snpnum, R2sd_per) %>%
  mutate(method = "cojo")

sum(is.na(missingCK$R2sd_per))

load("data/simulation/rdata_haptoglobin_simulation_1csnpRemoved2_results_20251113.RData")

save(pruning.results,
     cojo.results,
     file = "data/simulation/rdata_haptoglobin_simulation_1csnpRemoved2_results_20251113.RData")



#
# 4) PCA approach for variant selection
#
#-------------------------------------------------------------------------------

rm(list=ls())
setwd("/home/az452/rds/hpc-work/cisMR_iv")
library(tidyr)
library(dplyr)
library(data.table)
library(foreach)
library(MendelianRandomization)
source("script/function_pcinstruments.R")

pcaFun <- function(rep_num, snp.exp, ldmatrix) {
  
  pca.snplist <- snp.exp %>%
    dplyr::select(rsid,
                  bx  = beta,
                  bxse = se,
                  p)
  
  rest    <- which(snp.exp$p < 0.001)
  snp.exp <- snp.exp[rest, ]
  ld      <- as.matrix(ldmatrix)[rest, rest]
  
  table(paste0(snp.exp$rsid,".",snp.exp$ea,".",snp.exp$nea) == colnames(ld))
  
  rho     <- ld
  bx      <- snp.exp %>% pull(beta)
  bxse    <- snp.exp %>% pull(se)
  n       <- snp.exp %>% pull(n)
  snplist <- snp.exp %>% pull(rsid)
  
  # prune extremely high LD SNPs (r2 > 0.95) before PCA
  set.seed(8)
  thres     <- sqrt(0.95)
  omit      <- NULL
  rho.upper <- rho
  rho.upper[lower.tri(rho, diag = TRUE)] <- 0
  j <- 1
  while (max(abs(rho.upper), na.rm = TRUE) > thres) {
    col.index <- which.max(apply(abs(rho.upper), 2, max, na.rm = TRUE))
    row.index <- which.max(abs(rho.upper)[, col.index])
    omit[j]   <- ifelse(rbinom(1, 1, 0.5) == 1, col.index, row.index)
    rho.upper[omit[j], ] <- 0
    rho.upper[, omit[j]] <- 0
    j <- j + 1
  }
  
  pca.snplist$pca     <- ifelse(pca.snplist$rsid %in% snplist[-omit], 1, 0)
  pca.snplist$rep_num <- rep_num
  
  pca.snplist <- pca.snplist %>%
    dplyr::select(rep_num, rsid, bx, bxse, pca)
  
  npc        <- NULL
  R2         <- NULL
  ldvar.spec <- NULL
  ldvar.obs  <- NULL
  
  ldvarSet <- c(seq(0.90, 0.98, by = 0.01),
                seq(0.990, 0.999, by = 0.001))
  set.seed(496)
  
  for (i in 1:length(ldvarSet)) {
    
    result <- tryCatch(
      pcinstruments(bx = bx[-omit],
                    sx = bxse[-omit],
                    ld = rho[-omit, -omit],
                    n  = min(n[-omit]),
                    thres = ldvarSet[i]),
      error = function(e) NULL
    )
    
    if (!is.null(result)) {
      npc[i]        <- result$pc.num
      R2[i]         <- result$Rsq * 100
      ldvar.spec[i] <- ldvarSet[i] * 100
      ldvar.obs[i]  <- result$pc.ldvar
      print(paste0("ldvar=", ldvarSet[i], " is done"))
    } else {
      npc[i]        <- NA
      R2[i]         <- NA
      ldvar.spec[i] <- ldvarSet[i] * 100
      ldvar.obs[i]  <- NA
      print(paste0("ldvar=", ldvarSet[i], " is done"))
    }
  }
  
  snpnum.input <- length(pca.snplist %>%
                           dplyr::filter(pca == 1) %>%
                           dplyr::pull(pca))
  
  rep.num <- rep(rep_num, length(R2))
  pca.R2  <- data.frame(rep.num, snpnum.input, ldvar.spec, npc, ldvar.obs, R2)
  colnames(pca.R2) <- c("rep_num","nsnp","ldvar_spec","nPCs","ldvar_obs","R2_per")
  
  return(list(pca.snplist = pca.snplist,
              pca.R2      = pca.R2))
}

load("data/simulation/rdata_haptoglobin_simulation_1csnpRemoved2_20251113.RData")

pca.results <- foreach(i = 1:length(summary1snp)) %do% {
  results <- pcaFun(rep_num  = i,
                    snp.exp  = summary1snp[[i]],
                    ldmatrix = ldmatrix)
  print(paste0("rep_num=", i, " is done!"))
  results
}

pca.results[[1]]$pca.R2
pca.results[[1]]$pca.snplist[1:10, ]

missingCK <- do.call(rbind, lapply(pca.results, function(x) x[["pca.R2"]]))
sum(is.na(missingCK$R2_per))

load("data/simulation/rdata_haptoglobin_simulation_1csnpRemoved2_results_20251113.RData")

save(pruning.results,
     cojo.results,
     pca.results,
     file = "data/simulation/rdata_haptoglobin_simulation_1csnpRemoved2_results_20251113.RData")



#
# 5) Susie approach for variant selection
#
#-------------------------------------------------------------------------------

rm(list=ls())
setwd("/home/az452/rds/hpc-work/cisMR_iv")
library(tidyr)
library(dplyr)
library(data.table)
library(foreach)
library(susieR)
source("script/function_instruments.R")

susieFun <- function(rep_num, snp.exp, ldmatrix) {
  
  rest    <- which(snp.exp$p < 0.001)
  snp.exp <- snp.exp[rest, ]
  ld      <- as.matrix(ldmatrix)[rest, rest]
  
  table(paste0(snp.exp$rsid,".",snp.exp$ea,".",snp.exp$nea) == colnames(ld))
  
  rho     <- ld
  bx      <- snp.exp %>% pull(beta)
  bxse    <- snp.exp %>% pull(se)
  maf     <- snp.exp %>%
    mutate(maf = if_else(eaf < 0.5, eaf, 1 - eaf)) %>%
    pull(maf)
  n       <- snp.exp %>% pull(n)
  snplist <- snp.exp %>% pull(rsid)
  
  fitted.rss <- susie_rss(bhat = bx,
                          shat = bxse,
                          n    = 20000,
                          R    = rho,
                          var_y = 1,
                          L    = 10,
                          max_iter = 200)
  
  cs.set <- summary(fitted.rss)$cs$cs
  
  for (i in 1:length(cs.set)) {
    
    ind1 <- summary(fitted.rss)$cs %>%
      filter(cs == cs.set[i]) %>%
      pull(variable)
    
    ind2 <- as.numeric(strsplit(ind1, ",")[[1]])
    
    rsid <- snp.exp$rsid[ind2]
    pip  <- as.numeric(fitted.rss$pip[ind2])
    names(pip) <- NULL
    cs   <- rep(cs.set[i], times = length(rsid))
    
    temp <- data.frame(cs   = cs,
                       rsid = rsid,
                       pip  = pip)
    
    if (i == 1) {
      susie.results <- temp
    } else {
      susie.results <- rbind(susie.results, temp)
    }
  }
  
  snp.select <- susie.results %>%
    group_by(cs) %>%
    slice_max(pip, n = 1, with_ties = FALSE) %>%
    pull(rsid)
  
  select <- which(snp.exp$rsid %in% snp.select)
  
  rho_select <- rho[select, select]
  
  stats <- instruments(
    bx = bx[select],
    sx = bxse[select],
    ld = rho_select,
    n  = min(n[select])
  )
  
  R2_sd <- stats$Rsq * 100
  nsnp  <- length(bx[select])
  
  susie.R2 <- data.frame(nsnp, R2_sd)
  colnames(susie.R2) <- c("nsnp","R2sd_per")
  
  susie.snplist <- snp.exp %>%
    dplyr::mutate(susie = ifelse(rsid %in% snp.select, 1, 0)) %>%
    dplyr::select(rsid,
                  bx  = beta,
                  bxse = se,
                  p,
                  susie)
  
  susie.results$rep_num <- rep_num
  susie.snplist$rep_num <- rep_num
  susie.R2$rep_num      <- rep_num
  
  return(list(susie.results = susie.results,
              susie.snplist = susie.snplist,
              susie.R2      = susie.R2))
}

load("data/simulation/rdata_haptoglobin_simulation_1csnpRemoved2_20251113.RData")

susie.results <- foreach(i = 1:length(summary1snp)) %do% {
  results <- susieFun(rep_num  = i,
                      snp.exp  = summary1snp[[i]],
                      ldmatrix = ldmatrix)
  print(paste0("rep_num=", i, " is done!"))
  results
}

susie.results[[1]]$susie.R2
susie.results[[1]]$susie.snplist[1:10, ]

missingCK <- do.call(rbind, lapply(susie.results, function(x) x[["susie.R2"]]))
sum(is.na(missingCK$R2sd_per))

load("data/simulation/rdata_haptoglobin_simulation_1csnpRemoved2_results_20251113.RData")

save(pruning.results,
     cojo.results,
     pca.results,
     susie.results,
     file = "data/simulation/rdata_haptoglobin_simulation_1csnpRemoved2_results_20251113.RData")



#
# 6) true R2 explained by the causal SNP  (individual-level data)
#
#-------------------------------------------------------------------------------

rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(forcats)
library(data.table)
library(foreach)

csnpFun <- function(rep_num, exp, g) {
  
  dat <- data.frame(g, exp)
  
  model <- as.formula(paste("exp","~","rs8046891"))
  
  fit <- dat %>%
    lm(formula = model)
  
  csnp.R2 <- data.frame(rep_num = rep_num,
                        R2_per  = summary(fit)$r.squared * 100)
  
  return(list(csnp.snplist = "rs8046891",
              csnp.R2      = csnp.R2))
}

# use the original 1csnp dataset here
load("data/simulation/rdata_haptoglobin_simulation_1csnp_20250709.RData")

csnp.results <- foreach(i = 1:length(exp1snp)) %do% {
  results <- csnpFun(rep_num = i,
                     g   = genotype.raw %>% dplyr::select(rs8046891),
                     exp = exp1snp[[i]]$exp)
  print(paste0("rep_num=", i, " is done!"))
  results
}

csnp.results[[1]]$csnp.R2
csnp.results[[1]]$csnp.snplist

missingCK <- do.call(rbind, lapply(csnp.results, function(x) x[["csnp.R2"]]))
sum(is.na(missingCK$R2_per))

load("data/simulation/rdata_haptoglobin_simulation_1csnpRemoved2_results_20251113.RData")

save(pruning.results,
     cojo.results,
     pca.results,
     susie.results,
     csnp.results,
     file = "data/simulation/rdata_haptoglobin_simulation_1csnpRemoved2_results_20251113.RData")



#
# 7) true variance explained by the causal SNP (summary data, univariate)
#
#===============================================================================

rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(forcats)
library(data.table)
library(foreach)
source("script/function_instruments.R")

load("data/simulation/rdata_haptoglobin_simulation_1csnp_20250709.RData")

csnp.snplist <- c("rs8046891")

csnpSum.results <- vector("list", length(summary1snp))

for (i in seq_along(summary1snp)) {
  
  summ <- summary1snp[[i]]
  
  select <- which(summ$rsid %in% csnp.snplist)
  
  bx   <- summ$beta
  bxse <- summ$se
  n    <- summ$n
  
  rho <- as.matrix(ldmatrix)[select, select]
  
  stats <- instruments(
    bx = bx[select],
    sx = bxse[select],
    ld = rho,
    n  = min(n[select])
  )
  
  R2_sd <- stats$Rsq * 100
  
  csnp.R2 <- data.frame(
    rep_num = i,
    R2_per  = R2_sd
  )
  
  csnpSum.results[[i]] <- list(
    csnp.snplist = csnp.snplist,
    csnp.R2      = csnp.R2
  )
}

csnpSum.results[[1]]$csnp.snplist
csnpSum.results[[1]]$csnp.R2

missingCK <- do.call(rbind, lapply(csnpSum.results, function(x) x[["csnp.R2"]]))
sum(is.na(missingCK$R2_per))

load("data/simulation/rdata_haptoglobin_simulation_1csnpRemoved2_results_20251113.RData")

save(pruning.results,
     cojo.results,
     pca.results,
     susie.results,
     csnp.results,
     csnpSum.results,
     file = "data/simulation/rdata_haptoglobin_simulation_1csnpRemoved2_results_20251113.RData")



#
# 8) pruning approach (with added adjusted R2) for variant selection
#
#===============================================================================

rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(forcats)
library(data.table)
library(foreach)
source("script/function_instruments.R")

pruningFun <- function(rep_num, snp.exp, ldmatrix) {
  
  prune.snplist <- snp.exp %>%
    dplyr::select(rsid,
                  bx  = beta,
                  bxse = se,
                  p)
  
  rest    <- which(snp.exp$p < 0.001)
  snp.exp <- snp.exp[rest, ]
  ld      <- as.matrix(ldmatrix)[rest, rest]
  
  table(paste0(snp.exp$rsid,".",snp.exp$ea,".",snp.exp$nea) == colnames(ld))
  
  rho    <- ld
  bx     <- snp.exp %>% pull(beta)
  bxse   <- snp.exp %>% pull(se)
  maf    <- snp.exp %>%
    mutate(maf = if_else(eaf < 0.5, eaf, 1 - eaf)) %>%
    pull(maf)
  zscore <- snp.exp %>%
    mutate(z = abs(beta/se)) %>%
    pull(z)
  n <- snp.exp %>% pull(n)
  
  nsnp  <- NULL
  R2_sd <- NULL
  
  r2.thres <- seq(0, 0.8, by = 0.02)
  set.seed(496)
  
  for (i in seq_along(r2.thres)) {
    
    select <- NULL
    thres  <- sqrt(r2.thres[i])
    pvalue <- snp.exp$p
    zscore <- abs(snp.exp$beta / snp.exp$se)
    j      <- 1
    prev_adj_R2 <- -Inf
    
    while (min(pvalue) < 0.001) {
      
      maxi <- which(zscore == max(zscore))
      if (length(maxi) > 1) {
        maxi_select <- sample(maxi, 1)
      } else {
        maxi_select <- maxi
      }
      
      temp_select <- c(select, maxi_select)
      rho_select  <- rho[temp_select, temp_select]
      
      if (inherits(try(chol(rho_select), silent = TRUE), "try-error")) {
        pvalue[maxi_select] <- 1
        zscore[maxi_select] <- 0
        next
      }
      
      result <- instruments(bx = bx[temp_select],
                            sx = bxse[temp_select],
                            ld = rho_select,
                            n  = min(n[temp_select]))
      adjusted_R2 <- result$adj.Rsq
      
      if (adjusted_R2 > prev_adj_R2) {
        select[j]     <- maxi_select
        prev_adj_R2   <- adjusted_R2
        pvalue[which(abs(rho[maxi_select, ]) > thres)] <- 1
        zscore[which(abs(rho[maxi_select, ]) > thres)] <- 0
        j <- j + 1
      } else {
        pvalue[maxi_select] <- 1
        zscore[maxi_select] <- 0
        next
      }
    }
    
    rho_select <- rho[select, select]
    result     <- instruments(bx = bx[select], sx = bxse[select],
                              ld = rho_select, n = min(n[select]))
    R2_sd[i]   <- result$Rsq * 100
    nsnp[i]    <- length(bx[select])
    
    snplist_select <- snp.exp$rsid[select]
    prune.snplist[, paste0("r2_", r2.thres[i])] <-
      ifelse(prune.snplist$rsid %in% snplist_select, 1, 0)
  }
  
  prune.R2 <- data.frame(r2.thres, nsnp, R2_sd)
  colnames(prune.R2) <- c("r2_thres","nsnp","R2sd_per")
  
  prune.snplist$rep_num <- rep_num
  prune.R2$rep_num      <- rep_num
  
  return(list(prune.snplist = prune.snplist,
              prune.R2      = prune.R2))
}

load("data/simulation/rdata_haptoglobin_simulation_1csnpRemoved2_20251113.RData")

pruningAdjR2.results <- foreach(i = 1:length(summary1snp)) %do% {
  results <- pruningFun(rep_num  = i,
                        snp.exp  = summary1snp[[i]],
                        ldmatrix = ldmatrix)
  print(paste0("rep_num=", i, " is done!"))
  results
}

pruningAdjR2.results[[1]]$prune.R2
pruningAdjR2.results[[1]]$prune.snplist[1:10, 1:10]

missingCK <- do.call(rbind, lapply(pruningAdjR2.results, function(x) x[["prune.R2"]]))
sum(is.na(missingCK$R2sd_per))

load("data/simulation/rdata_haptoglobin_simulation_1csnpRemoved2_results_20251113.RData")

save(pruning.results,
     cojo.results,
     pca.results,
     susie.results,
     csnp.results,
     csnpSum.results,
     pruningAdjR2.results,
     file = "data/simulation/rdata_haptoglobin_simulation_1csnpRemoved2_results_20251113.RData")


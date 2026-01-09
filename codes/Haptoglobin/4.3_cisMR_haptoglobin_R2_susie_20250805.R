
# Outline
#
# 1. Susie approach to compute R2 for Haptoglobin (pick the one with the highest PIP)
#   - Setup
#     - set working directory, load packages and helper functions
#     - load the main haptoglobin dataset
#   - SNP filtering and data preparation
#     - filter SNPs with p < 0.001 and remove predefined outliers
#     - construct exposure effect, standard error, sample size vectors for filtered SNPs
#     - construct LD matrix restricted to filtered SNPs
#   - SuSiE model fitting and credible sets
#     - fit SuSiE-RSS model to the filtered region
#     - extract credible sets and corresponding SNP indices
#     - map indices back to rsid and posterior inclusion probabilities (PIP)
#     - assemble per–credible set summary table (susie.results, susie.results2)
#   - Instrument selection and R² calculation
#     - select one SNP per credible set (highest PIP) as the SuSiE instrument set
#     - extract beta, standard error, sample size and LD matrix for selected SNPs
#     - compute F-statistic and R² using instruments()
#   - Output for SuSiE single-model approach
#     - create SuSiE snplist indicator and R² summary data frame (susie.snplist, susie.R2)
#     - reload existing R² results and save updated objects including SuSiE outputs
#
# 2. SuSiE approach to compute R² for Haptoglobin with Bayesian model averaging
#   - Setup
#     - set working directory, load packages and helper functions
#     - load association and LD data
#   - SNP filtering and data preparation
#     - filter SNPs with p < 0.001 and remove predefined outliers
#     - construct exposure effect, standard error, sample size vectors for filtered SNPs
#     - construct LD matrix restricted to filtered SNPs
#   - SuSiE model fitting and credible sets
#     - fit SuSiE-RSS model on the filtered region
#     - extract rsid and PIP for each SNP in each credible set
#     - join SuSiE results to full SNP table and compute within–credible set normalised PIPs (wpip)
#   - Model space construction
#     - split results by credible set and prepare index lists for model construction (cs_split, index_list)
#     - enumerate all models by choosing one SNP per credible set (expand.grid over index_list)
#   - Per-model calculations
#     - for each model:
#       - identify selected rsid and within–credible set weights (wpip)
#       - compute model weight as product of wpip across credible sets
#       - build LD matrix and effect vectors for selected SNPs
#       - compute model-specific R² via instruments()
#   - Bayesian model averaging and output
#     - normalise model weights and compute Bayesian model-averaged R² (R2_bma)
#     - store Bayesian model averaging results (susie.R2.bma)
#     - reload existing R² results and save updated objects including SuSiE BMA outputs
#
#====================================================================================================================


#
# 1. Susie approach to compute R2 for Haptoglobin (pick the on with the highest PIP)
#
#=====================================================================================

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
rest <- which(snp.exp$p < 0.001 & !(snp.exp$rsid %in% outlier))

# extract effect sizes for filtered SNPs
bx <- snp.exp$beta[rest]

# extract standard errors for filtered SNPs
bxse <- snp.exp$se[rest]

# extract sample sizes for filtered SNPs
n <- snp.exp$n[rest]

# restrict LD matrix to filtered SNPs
ld <- as.matrix(ldmatrix)[rest, rest]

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




# get summary results for credible sets
susie.results2 <- susie.results %>% 
  left_join(snp.exp,by="rsid") %>% 
  select(cs,rsid,pip,beta,se,p)

susie.results2



# > susie.results2
# cs        rsid        pip    beta     se          p
# 1   1   rs2878404 0.99982875 -0.4157 0.0137 6.440e-202
# 2   7  rs28432692 0.99921943 -0.2217 0.0158  1.279e-44
# 3   3   rs2081222 0.93355473  0.2848 0.0133 2.280e-101
# 4   3   rs2550868 0.06520371  0.2845 0.0133 3.500e-101
# 5   2  rs34270657 0.22337553  0.5524 0.0217 9.280e-143
# 6   2   rs7202268 0.76683785  0.2300 0.0133  1.098e-66
# 7   8  rs56387295 0.08385663  0.2525 0.0192  2.472e-39
# 8   8   rs2287999 0.02636277  0.2854 0.0133 6.710e-102
# 9   8 rs113383183 0.08425823 -0.4794 0.0297  9.842e-59
# 10  8   rs8053907 0.02731302  0.2847 0.0133 2.640e-101
# 11  8  rs72787038 0.07865869  0.2519 0.0175  7.091e-47
# 12  8  rs12446654 0.22176203 -0.3990 0.0225  1.774e-70
# 13  8 rs145116658 0.23362915  0.3399 0.0324  9.833e-26
# 14  8   rs7189591 0.07829686  0.2293 0.0133  1.941e-66
# 15  8    rs217184 0.03464910 -0.7809 0.0152  0.000e+00
# 16  8  rs74029810 0.05832281  0.1755 0.0384  4.750e-06
# 17  8    rs152828 0.05452069 -0.4078 0.0210  5.407e-84
# 18  5  rs72803753 0.33959788  0.0319 0.0172  6.265e-02
# 19  5  rs10492825 0.38755450  0.4579 0.0149 7.580e-208
# 20  5   rs9938025 0.27411448  0.0788 0.0140  1.655e-08
# 21  9   rs8056712 0.79255969  0.2533 0.0158  1.635e-57
# 22  9   rs9925967 0.05771726  0.1059 0.0137  1.331e-14
# 23  9  rs12920245 0.13218755 -0.5516 0.0217 2.320e-142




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


# load existing results
load("data/haptoglobin/rdata_haptoglobin_R2_20250805.RData")


# save updated results with SuSiE outputs
save(prune.snplist, prune.R2, 
     pca.snplist, pca.R2, 
     cojo.p001.results, cojo.p001.snplist, cojo.p001.R2, 
     susie.results, susie.snplist, susie.R2, 
     file = "data/haptoglobin/rdata_haptoglobin_R2_20250805.RData")




#
# 2. SuSiE approach to compute R² for Haptoglobin with Bayesian model averaging
#
#===================================================================================

rm(list = ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(data.table)
library(susieR)
source("script/function_instruments.R")


# load association and LD data
#=========================
load("data/haptoglobin/rdata_haptoglobin_20241009.RData")


# filter SNPs for SuSiE (p < 0.001) and remove predefined outliers
#=========================

outlier <- c("rs9927981", "rs28731397")

snp.exp %>%
  filter(rsid %in% outlier)

rest <- which(snp.exp$p < 0.001 & !(snp.exp$rsid %in% outlier))

# exposure effect sizes and SEs for filtered SNPs
bx   <- snp.exp$beta[rest]
bxse <- snp.exp$se[rest]
n    <- snp.exp$n[rest]

# LD matrix restricted to filtered SNPs
ld <- as.matrix(ldmatrix)[rest, rest]


# fit SuSiE-RSS model on filtered region
#=========================

fitted.rss <- susie_rss(
  bhat     = bx,
  shat     = bxse,
  n        = min(n),
  R        = ld,
  var_y    = 1,
  L        = 10,
  max_iter = 300
)

cs.set <- summary(fitted.rss)$cs$cs


# extract rsid and PIP for each SNP in each credible set
#=========================

for (i in 1:length(cs.set)) {
  
  ind1 <- summary(fitted.rss)$cs %>%
    filter(cs == cs.set[i]) %>%
    pull(variable)
  
  ind2 <- as.numeric(strsplit(ind1, ",")[[1]])
  
  # map SuSiE indices back to original rsid through 'rest'
  rsid <- snp.exp$rsid[rest[ind2]]
  
  pip <- as.numeric(fitted.rss$pip[ind2])
  
  temp <- data.frame(
    cs   = rep(cs.set[i], length(rsid)),
    rsid = rsid,
    pip  = pip
  )
  
  if (i == 1) {
    susie.results <- temp
  } else {
    susie.results <- rbind(susie.results, temp)
  }
}


# join SuSiE results to full SNP table and create within-CS weights (wpip)
#=========================

susie.results2 <- susie.results %>% 
  left_join(snp.exp, by = "rsid") %>% 
  select(cs, rsid, pip, beta, se, p) %>% 
  group_by(cs) %>%
  mutate(wpip = pip / sum(pip)) %>% 
  ungroup()

susie.results2


# organise credible sets into a list for model construction
#=========================

cs_split <- split(susie.results2, susie.results2$cs)

cs_ids <- names(cs_split)

index_list <- lapply(cs_split, function(df) seq_len(nrow(df)))
names(index_list) <- cs_ids


# enumerate all models: one SNP chosen per credible set
#=========================

# number of models grows as the product of SNP counts across credible sets
comb_index <- expand.grid(index_list, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
nmodels <- nrow(comb_index)
cat("Number of models to average over:", nmodels, "\n")


# compute model-specific R² and weights
#=========================

R2_models <- numeric(nmodels)  # R² (proportion) for each model
w_models  <- numeric(nmodels)  # model weights based on wpip products

ld_full <- as.matrix(ldmatrix)

for (m in seq_len(nmodels)) {
  
  # indices of the chosen SNP within each credible set for model m
  idx_vec <- as.numeric(comb_index[m, ])
  
  # rsid and within-CS weight for the chosen SNP in each credible set
  model_snps <- mapply(
    function(df, j) df$rsid[j],
    cs_split, idx_vec,
    USE.NAMES = FALSE
  )
  
  model_wpip <- mapply(
    function(df, j) df$wpip[j],
    cs_split, idx_vec,
    USE.NAMES = FALSE
  )
  
  # model weight as product of within-CS weights (Bayesian model averaging weight)
  w_models[m] <- prod(model_wpip)
  
  # map chosen rsid back to rows of snp.exp
  select <- match(model_snps, snp.exp$rsid)
  
  if (any(is.na(select))) {
    stop("Some model SNPs not found in snp.exp; check rsid mapping.")
  }
  
  bx   <- snp.exp$beta[select]
  bxse <- snp.exp$se[select]
  n    <- snp.exp$n[select]
  rho  <- ld_full[select, select]
  
  # compute R² for this model using existing instruments() function
  stats_m <- instruments(
    bx = bx,
    sx = bxse,
    ld = rho,
    n  = min(n)
  )
  
  R2_models[m] <- stats_m$Rsq
}


# normalise model weights and compute Bayesian model-averaged R²
#=========================

w_models <- w_models / sum(w_models)

R2_bma <- sum(w_models * R2_models) * 100  # percentage scale

susie.R2.bma <- list(
  nmodels        = nmodels,
  nsnp_per_cs    = sapply(cs_split, nrow),
  R2_models      = R2_models,
  w_models       = w_models,
  R2_bma         = R2_bma
)

susie.R2.bma$R2_bma


# load existing results
load("data/haptoglobin/rdata_haptoglobin_R2_20250805.RData")


# save updated results with SuSiE outputs
save(prune.snplist, prune.R2, 
     pca.snplist, pca.R2, 
     cojo.p001.results, cojo.p001.snplist, cojo.p001.R2, 
     susie.results, susie.snplist, susie.R2,
     susie.R2.bma, 
     file = "data/haptoglobin/rdata_haptoglobin_R2_20250805.RData")




#
# OVERVIEW: COJO approach to compute R2 for Haptoglobin
#
# 1) in R, prepare sample list
#
# 2) In the terminal, run COJO to identify IV
#
# 3) in R, process results from COJO analysis
#
#===============================================================================



#
# 1) in R, prepare input files for the cojo analysis
#
#===============================================================================

rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(forcats)
library(data.table)


# load in the main dataset
load("data/haptoglobin/rdata_haptoglobin_20241009.RData")


# organise sample list file
#---------------------------------------------

# import the fam file
fam <- fread("data/haptoglobin/snps_in_haptoglobin.fam",
             header = F,
             sep = "\t")

# restrict the sample
fam <- fam %>% 
  rename(BSU_ID=V1) %>% 
  right_join(dat[,'BSU_ID'],by="BSU_ID")

dim(fam)
head(fam)


# organise snp list file
#---------------------------------------------

# snp list
snp.list <- coding[['snp']][,'rsid']

dim(snp.list)
head(snp.list)



# prepare summary stats file
#-----------------------------------------------------------------

# organise summary stats
snp.exp1 <- snp.exp %>% 
  dplyr::select(SNP=rsid,
                A1=ea,
                A2=nea,
                freq=eaf,
                b=beta,
                se,
                p,
                N=n)

dim(snp.exp1)
head(snp.exp1)


# output sample list file
write.table(fam, 
            file="data/haptoglobin/txt_haptoglobin_samplelist_gcta.txt",
            quote = F,
            sep = "\t",
            row.names = F,
            col.names = F)


# output snp list file
write.table(snp.list,
            file="data/haptoglobin/txt_haptoglobin_snplist_gcta.txt",
            quote = F,
            sep = "\t",
            row.names = F,
            col.names = F)

# output the summary stats
write.table(snp.exp1, 
            file="snp-haptoglobin_summary.ma",
            quote = F,
            sep = "\t",
            row.names = F,
            col.names = T)


#
# 2) In the terminal, run COJO to identify IV
#
# input data
# a) individual-level genotyping data
# b) sample list
# c) snp list
# d) snp-trait summary stats
#===============================================================================

cd ~/rds/hpc-work/cisMR_iv/data/haptoglobin/
  
  
  # COJO using different collinear parameter, p cut-off = 0.001
  #-------------------------------------------------------------------------------

collinear=(0.1 0.2 0.3 0.4 0.5 0.6 0.7 0.8 0.9)
for i in "${collinear[@]}"
do
./gcta-1.94.1 --bfile ~/rds/hpc-work/cisMR_iv/data/haptoglobin/snps_in_haptoglobin \
--keep ~/rds/hpc-work/cisMR_iv/data/haptoglobin/txt_haptoglobin_samplelist_gcta.txt \
--extract ~/rds/hpc-work/cisMR_iv/data/haptoglobin/txt_haptoglobin_snplist_gcta.txt \
--cojo-file ~/rds/hpc-work/cisMR_iv/data/haptoglobin/snp-haptoglobin_summary.ma \
--cojo-slct \
--cojo-p 1e-3 \
--cojo-collinear ${i} \
--out ~/rds/hpc-work/cisMR_iv/data/haptoglobin/haptoglobin_cojo_p0.001_collinear${i} 
done



#
# 3) in R, process results from COJO analysis (p cutoff=1e-03)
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
load("data/haptoglobin/rdata_haptoglobin_R2_20250805.RData")



# save updated results
save(prune.snplist, 
     prune.R2, 
     pca.snplist, 
     pca.R2, 
     cojo.p001.results, 
     cojo.p001.snplist, 
     cojo.p001.R2, 
     file = "data/haptoglobin/rdata_haptoglobin_R2_20250805.RData")

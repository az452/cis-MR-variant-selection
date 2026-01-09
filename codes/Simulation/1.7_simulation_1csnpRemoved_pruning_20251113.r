
# Outlines of the script:
# Remove the 1 causal SNP and its correlated SNPs with r2 > 0.95
#
#
# 1) Remove the 1 causal SNP and its correlated SNPs with r2 > 0.95
#   - Aim
#     - Remove the true causal SNP (rs8046891) and all SNPs in very high LD (r2 > 0.95) from the simulated dataset.
#   - Key steps
#     - Load original simulation data with 1 causal SNP.
#     - Locate rs8046891 in the LD matrix and identify all SNPs with |r| > sqrt(0.95).
#     - Remove these SNPs from:
#       - SNP metadata (snp.meta)
#       - LD matrix (ldmatrix)
#       - summary statistics (summary1snp list)
#       - genotype matrices (genotype, genotype.raw)
#     - Save the updated “1 causal SNP removed” dataset for downstream analyses.
#
# 2) pruning approach for variant selection
#   - Aim
#     - Implement LD-based pruning across a grid of r2 thresholds to derive IV sets and compute R² per replicate.
#   - Key steps
#     - Define pruningFun() to:
#       - Filter SNPs to p < 0.001 and subset LD accordingly.
#       - Iteratively select SNPs by z-score, pruning SNPs above a correlation threshold.
#       - For each r2 threshold:
#         - Select a pruned SNP set.
#         - Compute R² (and number of SNPs) using instruments().
#         - Record inclusion indicators in prune.snplist.
#     - Apply pruningFun() to all replicates via foreach over summary1snp.
#     - Check missingness and save pruning.results to file.
#
# 3) cojo approach for variant selection
#   - Aim
#     - Use GCTA-COJO to select conditionally independent SNPs and compute R² across collinearity settings.
#   - Key steps (R preparation)
#     - Prepare:
#       - SNP list file from genotype (for --extract).
#       - Sample list file matching simulation individuals to full fam file (for --keep).
#       - Per-replicate COJO summary stats files (txt_summarystats_cojo_sim_rep*.ma).
#   - Key steps (terminal / GCTA)
#     - Run GCTA-COJO for:
#       - Each replicate i = 1..100.
#       - Each collinearity parameter j = 0.1..0.9.
#       - Using p < 0.001 threshold.
#     - Check that all expected .jma.cojo output files are created.
#   - Key steps (R post-processing)
#     - Define cojoFun() to:
#       - Read .jma.cojo files across collinearity values for a given replicate.
#       - Construct SNP inclusion matrix (cojo.snplist) across collinearity values.
#       - Compute R² and number of SNPs for each collinearity using instruments().
#       - Return cojo.results, cojo.snplist, cojo.R2 per replicate.
#     - Run cojoFun() over all replicates, check missingness, and save cojo.results.
#
# 4) PCA approach for variant selection
#   - Aim
#     - Use PCA on LD structure to construct PC-based instruments and quantify R² for different LD-variance targets.
#   - Key steps
#     - Define pcaFun() to:
#       - Filter SNPs to p < 0.001 and subset LD.
#       - Pre-prune SNPs with very high LD (r2 > 0.95) to stabilise PCA.
#         - Identify “omit” SNPs by iteratively removing one SNP per highly correlated pair.
#         - Mark retained SNPs in pca.snplist.
#       - For a grid of LD variance targets (ldvarSet):
#         - Call pcinstruments() on pruned SNP set.
#         - Extract:
#           - Number of PCs.
#           - Specified vs observed LD variance explained.
#           - Resulting R² (%).
#       - Return pca.snplist and pca.R2 per replicate.
#     - Apply pcaFun() to all replicates via foreach.
#     - Check missingness and save pca.results.
#
# 5) Susie approach for variant selection
#   - Aim
#     - Use SuSiE-RSS to identify credible sets and pick one SNP (highest PIP) per CS as instruments, then compute R².
#   - Key steps
#     - Define susieFun() to:
#       - Filter SNPs to p < 0.001 and subset LD.
#       - Fit susie_rss() on summary data and LD.
#       - Extract credible sets from summary(fitted.rss)$cs.
#       - For each credible set:
#         - Retrieve rsid and PIP for included SNPs.
#         - Assemble susie.results (cs, rsid, pip).
#       - For each credible set:
#         - Select the SNP with highest PIP (snp.select).
#       - Compute R² using instruments() on the selected SNP set.
#       - Construct susie.snplist with inclusion indicator and susie.R2 with nsnp and R².
#       - Attach rep_num to all outputs and return list per replicate.
#     - Run susieFun() over all replicates, check missingness, and save susie.results.
#
# 6) true R2 explained by the causal SNP
#   - Aim
#     - Estimate the “true” variance explained by the causal SNP using individual-level data.
#   - Key steps
#     - Define csnpFun() to:
#       - Combine raw genotype (for rs8046891) with exposure vector.
#       - Fit a simple linear model: exp ~ rs8046891.
#       - Extract R² and convert to percentage.
#       - Return csnp.snplist and csnp.R2 for each replicate.
#     - Apply csnpFun() over all exposure replicates in exp1snp.
#     - Check missingness and save csnp.results alongside other results.
#
# 7) true variance explained by the causal SNP (summary data from univariate analysis)
#   - Aim
#     - Compute the same “true” R² using summary statistics plus LD, to mirror variance explained from univariate GWAS.
#   - Key steps
#     - Define csnp.snplist containing rs8046891.
#     - Loop over summary1snp:
#       - Find index of rs8046891 in each replicate’s summary stats.
#       - Extract beta, SE, and n for rs8046891.
#       - Subset LD matrix to the causal SNP.
#       - Use instruments() to compute R² from summary-level data.
#       - Store per-replicate csnp.R2 and csnp.snplist in csnpSum.results.
#     - Check missingness and save csnpSum.results with other results.
#
# 8) pruning approach (with added adjusted R2) for variant selection
#   - Aim
#     - Modify the pruning method so that new SNPs are only kept if they improve adjusted R², to favour more parsimonious sets.
#   - Key steps
#     - Redefine pruningFun() to:
#       - Filter SNPs to p < 0.001 and subset LD.
#       - For each LD r2 threshold:
#         - Iteratively select SNPs by z-score, as before, but:
#           - Tentatively add the candidate SNP.
#           - Check LD submatrix is positive definite (chol succeeds).
#           - Compute instruments() and updated adjusted R².
#           - Accept the SNP only if adjusted R² improves; otherwise discard it.
#         - Record final selected SNPs, R², and nsnp for this threshold.
#         - Update prune.snplist with inclusion indicators.
#       - Return prune.snplist and prune.R2 with adj-R²-driven selection.
#     - Run the new pruningFun() across all replicates (pruningAdjR2.results).
#     - Check missingness and save pruningAdjR2.results together with all previous result objects.
#
#=============================================================================================================







#
# 1) Remove the 1 causal SNP and its correlated SNPs with r2 > 0.95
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

# set the correlation threshold r (here r = sqrt(r^2 = 0.95))
rthres <- sqrt(0.95)

# extract the row of the LD matrix corresponding to the causal SNP
csnp.row <- as.matrix(ldmatrix)[csnp.pos, ]

# identify all SNP indices with high LD to the causal SNP (|r| > rthres)
# this will include the causal SNP itself
snplist <- which(csnp.row > rthres | csnp.row < -rthres)
length(snplist)


# rsid for the snplist
snplist.rsid <- snp.meta[snplist,] %>% 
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
ldmatrix <- ldmatrix0
snp.meta <- snp.meta0
summary1snp <- summary1snp0
genotype <- genotype0
genotype.raw <- genotype.raw0


# save the update dataset
save(genotype,
     genotype.raw,
     exp1snp,
     summary1snp,
     snp.meta,
     ldmatrix,
     file="data/simulation/rdata_haptoglobin_simulation_1csnpRemoved_20251113.RData")



#
# 2) pruning approach for variant selection
#
#-------------------------------------------------------------------------------


# load in relevant libraries
rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(forcats)
library(data.table)
library(foreach)
source("script/function_instruments.R")


# function for the pruning approach
pruningFun <- function(rep_num, # replication number
                       snp.exp, # snp-exp summary stats
                       ldmatrix # ld matrix
) {
  
  # organize a snp list for pruning analysis
  #-------------------------------------------------------------------------------
  prune.snplist <- snp.exp %>% 
    dplyr::select(rsid,
                  bx=beta,
                  bxse=se,
                  p)
  head(prune.snplist)
  dim(prune.snplist)
  
  
  # restrict the dataset to SNPs with P<0.001
  #-------------------------------------------------------------------------------
  
  rest <- which(snp.exp$p<0.001) 
  
  length(rest)
  
  ## restrict the summary stats
  snp.exp <- snp.exp[rest,]
  
  dim(snp.exp)
  head(snp.exp)
  
  ## restrict the ld matrix
  ld <- as.matrix(ldmatrix)[rest,rest]
  
  dim(ld)
  ld[1:5,1:5]
  
  ##check
  table(paste0(snp.exp$rsid,".",snp.exp$ea,".",snp.exp$nea)==colnames(ld))
  
  
  # data preparation
  #-------------------------------------------------------------------------------
  
  # correlation matrix
  rho <- ld
  
  # snp-haptoglobin effect estimate
  bx <- snp.exp %>% 
    pull(beta)
  
  # snp-haptoglobin se
  bxse <- snp.exp %>% 
    pull(se)
  
  # compute minor allele frequency
  maf <- snp.exp %>%
    mutate(maf=if_else(eaf<0.5,eaf,1-eaf)) %>%
    pull(maf)
  
  # (absolute) z score for snp-haptoglobin association
  # could use p value, but some snps with p value beyond the precision of R, being treated as zero 
  zscore <- snp.exp %>% 
    mutate(z=abs(beta/se)) %>% 
    pull(z) 
  
  # sample size for each snp
  n <- snp.exp %>% 
    pull(n)
  
  length(n)
  head(n)
  
  
  # initial set up 
  nsnp <- NULL # set up a container to collect number of snps at each r2 threshold
  R2_sd <- NULL # set up a container to collect R2 at each r2 threshold, assuming exp has been standardized
  
  r2.thres <- seq(0,0.8,by=0.02)
  set.seed(496)         # for reproducibility
  for(i in 1:length(r2.thres)) {  # iterate through an array of r2 thresholds
    
    # SNP selection at each r2 threshold
    #-----------------------------------------------------------------------------
    # initial setup
    select = NULL  # vector to store selected SNPs
    thres = sqrt(r2.thres[i]) # threshold for correlation
    pvalue <- snp.exp$p  # pvalue is modified at each iteration, so need to update it for the new iteration
    zscore <- abs(snp.exp$beta/snp.exp$se) # zscore is modified at each iteration, so need to update it for the new iteration
    j = 1          # counter for the selected SNPs
    while (min(pvalue) < 0.001) {
      
      # find indices with the maximum zscore (i.e. = minimum p-value)
      maxi = which(zscore == max(zscore))
      
      if (length(maxi) > 1) {
        # if there is a tie, randomly select one of the tied SNPs
        maxi_select = sample(maxi, 1)
      } else {
        # if there is no tie, select the single SNP
        maxi_select = maxi
      }
      
      # store the index of the selected SNP
      select[j] = maxi_select
      
      # set p-values of highly correlated SNPs (including itself) to 1
      # to exclude them from further iteration [i.e this has an effect at while (min(pvalue) < 0.001) ]
      pvalue[which( abs(rho[maxi_select,]) > thres )] <- 1
      
      # set z-values of highly correlated SNPs (including itself) to 0
      # to exclude them from further iteration [i.e  maxi = which(zscore == max(zscore)) ]
      zscore[which( abs(rho[maxi_select,]) > thres )] <- 0
      
      # increment the counter
      j = j + 1
      
    } # end of while loop
    
    
    # compute R2 at each r2 threshold
    #-----------------------------------------------------------------------------
    
    # Compute R2
    rho_select <- rho[select, select]
    result <- instruments(bx = bx[select], sx = bxse[select], ld = rho_select, n = min(n[select]))
    R2_sd[i] <- result$Rsq * 100
    
    # calculate the number of snps at each r2 threshold
    #-----------------------------------------------------------------------------
    nsnp[i] <- length(bx[select])
    
    
    # update snp list at each r2 threshold
    #-----------------------------------------------------------------------------
    
    # obtain the iv snp list after the pruning process
    snplist_select <- snp.exp$rsid[select]
    
    # create a new column for the current r2 threshold and mark the pruned snps
    prune.snplist[,paste0("r2_", r2.thres[i])] <- ifelse(prune.snplist$rsid %in% snplist_select, 1, 0)
    
    
  } # end of the for loop for r2 threshold
  
  
  # organize the results for R2
  #-------------------------------------------------------------------------------
  prune.R2 <- data.frame(r2.thres,nsnp,R2_sd)
  colnames(prune.R2) <- c("r2_thres","nsnp","R2sd_per")
  prune.R2
  
  # add the repetition number
  prune.snplist$rep_num <- rep_num
  prune.R2$rep_num <- rep_num
  
  return(list(prune.snplist = prune.snplist, 
              prune.R2 = prune.R2))
  
}



# load in the simulation dataset
load("data/simulation/rdata_haptoglobin_simulation_1csnpRemoved_20251113.RData")


# running the pruning approach
## iterate through repetition of snp-exp summary stats
pruning.results <- foreach(i = 1:length(summary1snp)) %do% {
  
  ## obtain R2 from the pruning method
  results <- pruningFun(rep_num=i,
                        snp.exp=summary1snp[[i]],
                        ldmatrix=ldmatrix)
  
  ## print out the progress
  print(paste0("rep_num=",i," is done!"))
  
  return(results)
}


# check results
pruning.results[[1]]$prune.R2
pruning.results[[1]]$prune.snplist[1:10,1:10]


# check missingness of R2
missingCK <- do.call(rbind, lapply(pruning.results, function(x) x[["prune.R2"]])) %>% 
  select(rep_num,r2_thres,nsnp,R2sd_per) %>% 
  mutate(method="pruning")

# total NAs for R2
sum(is.na(missingCK$R2sd_per))
# [1] 0


# save the results
save(pruning.results,
     file="data/simulation/rdata_haptoglobin_simulation_1csnpRemoved_results_20251113.RData")



#
# 3) cojo approach for variant selection
#
#-------------------------------------------------------------------------------


# in R, prepare snp list for the COJO analysis
#----------------------------------------------------

# load in relevant libraries
rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(forcats)
library(data.table)


# load in the simulation dataset
load("data/simulation/rdata_haptoglobin_simulation_1csnpRemoved_20251113.RData")



# snp list
snp.list <- as.data.frame(colnames(genotype[,-1]))
colnames(snp.list) <- "rsid"
head(snp.list)



# output snp list file
write.table(snp.list,
            "data/simulation/txt_snplist_in_haptoglobin_simulation_1csnpRemoved.txt",
            quote = F,
            sep = "\t",
            row.names = F,
            col.names = F)




# in R, prepare sample list for the COJO analysis
#----------------------------------------------------

# load in relevant libraries
rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(forcats)
library(data.table)


# load in the simulation dataset
load("data/simulation/rdata_haptoglobin_simulation_1csnpRemoved_20251113.RData")


# load in the sample list for all sample
sample.all <- fread("data/haptoglobin/snps_in_haptoglobin.fam",
                    header=F)

dim(sample.all)
head(sample.all)


# sample list for the simulation
sample.list <- genotype %>%
  select(BSU_ID) %>%
  rename(V1=BSU_ID)


# format the sample list
sample.list1 <- sample.all %>%
  right_join(sample.list,by="V1")


# output sample listfile
write.table(sample.list1,
            "data/simulation/txt_samplelist_COJO_simulation_1csnpRemoved.txt",
            quote = F,
            sep = "\t",
            row.names = F,
            col.names = F)




# in R, prepare summary stats file for the COJO analysis
#-----------------------------------------------------------------

# load in relevant libraries
rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(forcats)
library(data.table)


# load in the simulation dataset
load("data/simulation/rdata_haptoglobin_simulation_1csnpRemoved_20251113.RData")

for(i in 1:length(summary1snp)) {
  
  # organise summary stats
  snp.exp <- summary1snp[[i]] %>%
    dplyr::select(SNP=rsid,
                  A1=ea,
                  A2=nea,
                  freq=eaf,
                  b=beta,
                  se,
                  p,
                  N=n)
  
  # export the summary stats
  fileName <- paste0("data/simulation/cojo1snpRemoved/txt_summarystats_cojo_sim_rep",i,".ma")
  write.table(snp.exp,
              file=fileName,
              quote = F,
              sep = "\t",
              row.names = F,
              col.names = T)
  
}





#
# In the terminal, run COJO to identify IV
#
# input data
# a) individual-level genotyping data
# b) sample list
# c) snp list
# d) snp-trait summary stats
#===============================================================================


# COJO using different collinear parameter, p cut-off = 0.001
#-------------------------------------------------------------------------------

cd ~/rds/hpc-work/cisMR_iv/data/simulation/
  
for i in $(seq 1 1 100)
do
for j in $(seq 0.1 0.1 0.9)
do
./gcta-1.94.1 --bfile ~/rds/hpc-work/cisMR_iv/data/haptoglobin/snps_in_haptoglobin \
--keep ~/rds/hpc-work/cisMR_iv/data/simulation/txt_samplelist_COJO_simulation_1csnpRemoved.txt \
--extract ~/rds/hpc-work/cisMR_iv/data/simulation/txt_snplist_in_haptoglobin_simulation_1csnpRemoved.txt \
--cojo-file ~/rds/hpc-work/cisMR_iv/data/simulation/cojo1snpRemoved/txt_summarystats_cojo_sim_rep${i}.ma \
--cojo-slct \
--cojo-p 1e-3 \
--cojo-collinear ${j} \
--out ~/rds/hpc-work/cisMR_iv/data/simulation/cojo1snpRemoved/sim_cojo_p0.001_rep${i}_collinear${j}
done
done



# checking if all the files have been generated
cd ~/rds/hpc-work/cisMR_iv/data/simulation/cojo1snpRemoved/
  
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


# function for the cojo approach
cojoFun <- function(rep_num, # replication number
                    snp.exp, # snp-exp summary stats
                    ldmatrix # ld matrix
) {
  
  # correlation matrix
  rho <- as.matrix(ldmatrix)
  
  # snp-haptoglobin effect estimate
  bx <- snp.exp %>%
    pull(beta)
  
  # snp-haptoglobin se
  bxse <- snp.exp %>%
    pull(se)
  
  # compute minor allele frequency
  maf <- snp.exp %>%
    mutate(maf=if_else(eaf<0.5,eaf,1-eaf)) %>%
    pull(maf)
  
  # n for each snp
  n <- snp.exp %>%
    pull(n)
  
  
  # initial setup
  ## container for snplist
  cojo.snplist <- snp.exp %>%
    dplyr::select(rsid)
  
  head(cojo.snplist)
  dim(cojo.snplist)
  
  nsnp <- NULL
  R2_sd <- NULL # set up a container to collect R2 at each r2 threshold, assuming exp has been standardized
  
  
  collinear<- seq(0.1,0.9,by=0.1)
  for(i in 1:length(collinear)){ # loop through collinear parameter
    
    # organize COJO results
    #-----------------------------------------------------------------------------
    # load in cojo results
    filename <- paste0("data/simulation/cojo1snpRemoved/sim_cojo_p0.001_rep",rep_num,"_collinear",collinear[i],".jma.cojo")
    cojo.temp <- fread(filename,
                       header = T,
                       sep = "\t")
    
    # add the repetition number column
    cojo.temp$rep_num <- rep_num
    
    # add the collinear column
    cojo.temp$collinear <- collinear[i]
    
    
    # organize snplist
    #-----------------------------------------------------------------------------
    snplist <- cojo.temp %>%
      pull(SNP)
    
    head(snplist)
    
    cojo.snplist <-  cojo.snplist %>%
      mutate(list=if_else(rsid %in% snplist,1,0))
    colnames(cojo.snplist)[i+1] <- paste0("collinear",collinear[i])
    
    head(cojo.snplist)
    
    
    # compute R2
    #-----------------------------------------------------------------------------
    ## index of the selected snps in snp-exp dataset
    select <- which(snp.exp$rsid %in% snplist)
    
    # ld matrix for the selected SNPs
    rho_select <- rho[select, select]
    
    result <- instruments(bx = bx[select], sx = bxse[select], ld = rho_select, n = min(n[select]))
    R2_sd[i] <- result$Rsq * 100
    
    
    # collect number of snps
    nsnp[i] <- length(snplist)
    
    
    # append cojo results
    #-----------------------------------------------------------------------------
    if(i==1) {
      cojo.results <- cojo.temp
    }else{
      cojo.results <- rbind(cojo.results,cojo.temp)
    }
    
    # print progress
    print(paste0("collinear=",collinear[i]," is done"))
    
  }
  
  
  # add snp meta data to the snplist
  #-------------------------------------------------------------------------------
  
  ## add snp meta data to the snp list
  cojo.snplist <- snp.exp %>%
    dplyr::select(rsid,
                  bx=beta,
                  bxse=se,
                  p) %>%
    left_join(cojo.snplist,by="rsid")
  
  head(cojo.snplist)
  
  
  # organize the results for R2
  #------------------------------------
  cojo.R2 <- data.frame(collinear,nsnp,R2_sd)
  colnames(cojo.R2) <- c("collinear","snpnum","R2sd_per")
  
  # add rep_num column
  cojo.R2$rep_num <- rep_num
  
  # re-organise the dataframe
  cojo.R2 <- cojo.R2 %>%
    dplyr::select(rep_num,collinear,snpnum,R2sd_per)
  
  return(list(cojo.results=cojo.results,
              cojo.snplist=cojo.snplist,
              cojo.R2=cojo.R2))
  
}


# load in the dataset
load("data/simulation/rdata_haptoglobin_simulation_1csnpRemoved_20251113.RData")


# running the cojo approach
## iterate through repetition of snp-exp summary stats
cojo.results <- foreach(i = 1:length(summary1snp)) %do% {
  
  ## obtain R2 from the cojo method
  results <- cojoFun(rep_num=i,
                     snp.exp=summary1snp[[i]],
                     ldmatrix=ldmatrix)
  
  ## print out the progress
  print(paste0("rep_num=",i," is done!"))
  
  return(results)
  
}

# check results
cojo.results[[60]]$cojo.R2
cojo.results[[1]]$cojo.snplist[1:10,1:10]


# check missingness of R2
missingCK <- do.call(rbind, lapply(cojo.results, function(x) x[["cojo.R2"]])) %>% 
  select(rep_num,collinear,snpnum,R2sd_per) %>% 
  mutate(method="cojo")

head(missingCK)

# total NAs for R2
sum(is.na(missingCK$R2sd_per))
# [1] 0



# update the results
load("data/simulation/rdata_haptoglobin_simulation_1csnpRemoved_results_20251113.RData")


save(pruning.results,
     cojo.results,
     file="data/simulation/rdata_haptoglobin_simulation_1csnpRemoved_results_20251113.RData")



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
# source("script/function_mr_pc.R") # function to compute PC, PC-exposure estimate and se
source("script/function_pcinstruments.R")



# function for the PCA approach
pcaFun <- function(rep_num, # replication number
                   snp.exp, # snp-exp summary stats
                   ldmatrix # ld matrix
) {
  
  
  # organize a snp list for pruning analysis
  #-------------------------------------------------------------------------------
  pca.snplist <- snp.exp %>%
    dplyr::select(rsid,
                  bx=beta,
                  bxse=se,
                  p)
  head(pca.snplist)
  dim(pca.snplist)
  
  
  # restrict the dataset to SNPs with P<0.001
  #-------------------------------------------------------------------------------
  rest <- which(snp.exp$p<0.001)
  
  length(rest)
  
  ## restrict the summary stats
  snp.exp <- snp.exp[rest,]
  
  dim(snp.exp)
  head(snp.exp)
  
  ## restrict the ld matrix
  ld <- as.matrix(ldmatrix)[rest,rest]
  
  dim(ld)
  ld[1:5,1:5]
  
  ##check
  table(paste0(snp.exp$rsid,".",snp.exp$ea,".",snp.exp$nea)==colnames(ld))
  
  
  # data preparation
  #-------------------------------------------------------------------------------
  
  # correlation matrix
  rho <- ld
  
  # snp-haptoglobin effect estimate
  bx <- snp.exp %>% pull(beta)
  
  # snp-haptoglobin se
  bxse <- snp.exp %>% pull(se)
  
  # n for snp-exp
  n <- snp.exp %>% pull(n)
  
  # snplist
  snplist <- snp.exp %>% pull(rsid)
  
  
  ## prune out highly correlated SNPs in the dataset before doing PCA analysis to get PCs
  # remove snps with r2<0.95
  #---------------------------------------------------------------------------------------
  
  set.seed(8)         # for reproducibility
  thres = sqrt(0.95)    # threshold set to r2>0.95
  omit = NULL           # set up list of variants to be omitted
  rho.upper = rho       # correlation matrix
  rho.upper[lower.tri(rho, diag=TRUE)] <- 0
  # only consider upper triangle of correlations
  j=1                   # set counter to 1
  while (max(abs(rho.upper), na.rm=TRUE)> thres) {
    
    col.index = which.max(apply(abs(rho.upper), 2, max, na.rm=TRUE))
    row.index = which.max(abs(rho.upper)[,col.index])
    
    omit[j] = ifelse(rbinom(1, 1, 0.5)==1,
                     col.index,
                     row.index)
    # find the highest correlation value
    # select either the row or column at random
    # add this to the list of omitted variants
    rho.upper[omit[j],] <- 0 # set the correlations in this row to zero
    rho.upper[,omit[j]] <- 0 # set the correlations in this column to zero
    # (to avoid selecting the same variant again)
    j=j+1                # increment the counter
    
  }  # stop when no more pairwise correlations exceed threshold
  
  
  # update the snplist for PCA analysis
  pca.snplist$pca <- ifelse(pca.snplist$rsid %in% snplist[-omit], 1, 0)
  table(pca.snplist$pca)
  
  ## add repetition number
  pca.snplist$rep_num <- rep_num
  
  pca.snplist <- pca.snplist %>%
    dplyr::select(rep_num,rsid,bx,bxse,pca)
  
  # initial setup
  npc <- NULL
  R2 <- NULL
  ldvar.spec <- NULL
  ldvar.obs <- NULL
  
  ldvarSet <- c(seq(0.90,0.98,by=0.01),seq(0.990,0.999,by=0.001) ) ## specify variance explained
  set.seed(496)         # for reproducibility
  for(i in 1:length(ldvarSet)) {  # iterate through an array of ld variance explained by PCs
    
    result <- tryCatch(
      pcinstruments(bx = bx[-omit],
                    sx = bxse[-omit],
                    ld = rho[-omit, -omit],
                    n = min(n[-omit]),
                    thres = ldvarSet[i]),
      error = function(e) NULL)
    
    if (!is.null(result)) {
      
      ## collect number of PCs
      npc[i] <- result$pc.num
      
      ## run pc analysis by directly specifying different number of PCs
      R2[i] <- result$Rsq * 100
      
      ## specified variance of ld matrix explained by PCs
      ldvar.spec[i] <- ldvarSet[i] * 100
      
      ## actual variance of ld matrix explained by PCs
      ldvar.obs[i] <- result$pc.ldvar
      
      print(paste0("ldvar=",ldvarSet[i]," is done"))
      
    } else {
      
      ## collect number of PCs
      npc[i] <- NA
      
      ## run pc analysis by directly specifying different number of PCs
      R2[i] <- NA
      
      ## specified variance of ld matrix explained by PCs
      ldvar.spec[i] <- ldvarSet[i]*100
      
      ## actual variance of ld matrix explained by PCs
      ldvar.obs[i] <- NA
      
      print(paste0("ldvar=",ldvarSet[i]," is done"))
      
    }
    
  }
  
  
  # organize the results for R2
  #-------------------------------------------------------------------------------
  
  ## number of SNPs used in the PCA
  snpnum.input <- length(pca.snplist %>%
                           dplyr::filter(pca==1) %>%
                           dplyr::pull(pca))
  
  ## data for R2
  rep.num <- rep(rep_num,length(R2))
  pca.R2 <- data.frame(rep.num,snpnum.input,ldvar.spec,npc,ldvar.obs,R2)
  colnames(pca.R2) <- c("rep_num","nsnp","ldvar_spec","nPCs","ldvar_obs","R2_per")
  
  return(list(pca.snplist=pca.snplist,
              pca.R2=pca.R2))
  
}


# load in the dataset
load("data/simulation/rdata_haptoglobin_simulation_1csnpRemoved_20251113.RData")


# running the pca approach
#---------------------------

## iterate through repetition of snp-exp summary stats
pca.results <- foreach(i = 1:length(summary1snp)) %do% {
  
  ## obtain R2 from the cojo method
  results <- pcaFun(rep_num=i,
                    snp.exp=summary1snp[[i]],
                    ldmatrix=ldmatrix)
  
  ## print out the progress
  print(paste0("rep_num=",i," is done!"))
  
  return(results)
  
}


# check results
pca.results[[1]]$pca.R2
pca.results[[1]]$pca.snplist[1:10,]


# check missingness for R2
missingCK <- do.call(rbind, lapply(pca.results, function(x) x[["pca.R2"]]))

# total NAs for R2
sum(is.na(missingCK$R2_per))
# [1] 918



# update the results
load("data/simulation/rdata_haptoglobin_simulation_1csnpRemoved_results_20251113.RData")

save(pruning.results,
     cojo.results,
     pca.results,
     file="data/simulation/rdata_haptoglobin_simulation_1csnpRemoved_results_20251113.RData")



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
# library(Rfast)
source("script/function_instruments.R")


# function for the susie approach
susieFun <- function(rep_num, # replication number
                     snp.exp, # snp-exp summary stats
                     ldmatrix # ld matrix
) {
  
  # restrict the dataset to SNPs with P<0.001
  #-------------------------------------------------------------------------------
  rest <- which(snp.exp$p<0.001)
  
  length(rest)
  
  ## restrict the summary stats
  snp.exp <- snp.exp[rest,]
  
  dim(snp.exp)
  head(snp.exp)
  
  ## restrict the ld matrix
  ld <- as.matrix(ldmatrix)[rest,rest]
  
  dim(ld)
  ld[1:5,1:5]
  
  ##check
  table(paste0(snp.exp$rsid,".",snp.exp$ea,".",snp.exp$nea)==colnames(ld))
  
  
  # data preparation
  #-------------------------------------------------------------------------------
  
  # correlation matrix
  rho <- ld
  
  # snp-haptoglobin effect estimate
  bx <- snp.exp %>% pull(beta)
  
  # snp-haptoglobin se
  bxse <- snp.exp %>% pull(se)
  
  # compute minor allele frequency
  maf <- snp.exp %>%
    mutate(maf=if_else(eaf<0.5,eaf,1-eaf)) %>%
    pull(maf)
  
  # n for snp-exp
  n <- snp.exp %>% pull(n)
  
  # snplist
  snplist <- snp.exp %>% pull(rsid)
  
  
  
  # fit susie-rss model
  #---------------------------------------------------------------------------------
  fitted.rss <- susie_rss(bhat = bx,
                          shat = bxse,
                          n = 20000,
                          R = rho,
                          var_y = 1,
                          L = 10,
                          max_iter=200)
  
  
  # organise snps selected by susie
  #----------------------------------------------------------------------------------
  
  # credible set index
  cs.set <-summary(fitted.rss)$cs$cs
  length(cs.set)
  
  for(i in 1:length(cs.set)) {  # loop through credible sets
    
    # get rsid for snps in the credible set
    #---------
    ind1 <- summary(fitted.rss)$cs %>%
      filter(cs==cs.set[i]) %>%
      pull(variable)
    
    # > ind1
    # [1] "908,911,912,920,927,928,930,931,932,935,936,938,939,940,942,943,944,949,954,957,958,963,995"
    
    # convert index to a numeric vector
    ind2 <- as.numeric(strsplit(ind1, ",")[[1]])
    
    # get rsid
    rsid <- snp.exp$rsid[ind2]
    
    
    # get posterior inclusion probability (pip)
    #--------
    pip <- as.numeric(fitted.rss$pip[ind2])
    names(pip) <- NULL
    
    
    # credible set number
    #------
    cs <- rep(cs.set[i],times=length(rsid))
    
    
    # combine data into data frame
    #--------
    temp <- data.frame(cs=cs,
                       rsid=rsid,
                       pip=pip)
    
    # append dataframe
    if(i==1){
      susie.results <- temp
    }else{
      susie.results <- rbind(susie.results,temp)
    }
    
  }
  
  
  # snp list from susie
  # for each credible set, extract one snp, the one with the highest pip
  snp.select <- susie.results %>%
    group_by(cs) %>%
    slice_max(pip, n = 1, with_ties = FALSE) %>%
    pull(rsid)
  
  # index for the selected snps
  select<- which(snp.exp$rsid %in% snp.select)
  
  
  # compute R2
  #-------------------------------------------------------------------------------
  rho_select <- rho[select, select]
  
  stats <- instruments(
    bx = bx[select],
    sx = bxse[select],
    ld = rho_select,
    n  = min(n[select])
  )
  
  # compute R2 from F statistic
  R2_sd <- stats$Rsq * 100
  
  # calculate the number of snps
  nsnp <- length(bx[select])
  
  
  # organise R2 data
  #-----------------------------------------------------------------------------
  susie.R2 <- data.frame(nsnp,R2_sd)
  colnames(susie.R2) <- c("nsnp","R2sd_per")
  susie.R2
  
  
  # snplist from the susie analysis
  #-----------------------------------------------------------------------------
  susie.snplist <- snp.exp %>%
    dplyr::mutate(susie = ifelse(rsid %in% snp.select,1,0)) %>%
    dplyr::select(rsid,
                  bx=beta,
                  bxse=se,
                  p,
                  susie)
  
  table(susie.snplist$susie)
  
  
  
  # add repetition number to the dataframe
  #-------------------------------------------------------------------------------
  susie.results$rep_num <- rep_num
  susie.snplist$rep_num <- rep_num
  susie.R2$rep_num <- rep_num
  
  
  # output the results
  return(list(susie.results=susie.results,
              susie.snplist=susie.snplist,
              susie.R2=susie.R2))
  
}


# load in the dataset
load("data/simulation/rdata_haptoglobin_simulation_1csnpRemoved_20251113.RData")


# running the susie approach
#------------------------------

## iterate through repetition of snp-exp summary stats
susie.results <- foreach(i = 1:length(summary1snp)) %do% {
  
  ## obtain R2 from the cojo method
  results <- susieFun(rep_num=i,
                      snp.exp=summary1snp[[i]],
                      ldmatrix=ldmatrix)
  
  ## print out the progress
  print(paste0("rep_num=",i," is done!"))
  
  return(results)
  
}

# check results
susie.results[[90]]$susie.R2
susie.results[[1]]$susie.snplist[1:10,]



# check missingness for R2
missingCK <- do.call(rbind, lapply(susie.results, function(x) x[["susie.R2"]]))

# total NAs for R2
sum(is.na(missingCK$R2sd_per))
#[1] 0


# update the results
load("data/simulation/rdata_haptoglobin_simulation_1csnpRemoved_results_20251113.RData")

save(pruning.results,
     cojo.results,
     pca.results,
     susie.results,
     file="data/simulation/rdata_haptoglobin_simulation_1csnpRemoved_results_20251113.RData")



#
# 6) true R2 explained by the causal SNP  
#
#-------------------------------------------------------------------------------

rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(forcats)
library(data.table)
library(foreach)


# function to obtain the true variance explained by the causal SNP
csnpFun <- function(rep_num,    # repetition number
                    exp,    # exposure data
                    g       # standardized genotyping data
) {
  
  # combine genotyping data + exp 
  dat <- data.frame(g,exp)
  
  dim(dat)
  
  # snplist
  snp <- colnames(g)
  
  # specify the model
  model <- as.formula(paste("exp","~","rs8046891"))
  
  #  fit the model
  fit <- dat %>% 
    lm(formula=model)
  
  # create a temporary data container
  csnp.R2 <- data.frame(rep_num=rep_num,
                        R2_per=(summary(fit)$r.squared)*100)
  
  
  # output the results
  return(list(csnp.snplist="rs8046891",
              csnp.R2=csnp.R2))
  
}



# load in the dataset
load("data/simulation/rdata_haptoglobin_simulation_1csnp_20250709.RData")


# causal snps
# csnp1 <- c("rs8046891")


# obtain R2 for 2 causal SNPs
#---------------------------------------------------

## iterate through the repetition of exposure datasets
csnp.results <- foreach(i = 1:length(exp1snp)) %do% {
  
  results <- csnpFun(rep_num= i,
                     g=genotype.raw %>% dplyr::select(rs8046891),
                     exp=exp1snp[[i]]$exp)
  
  ## print out the progress
  print(paste0("rep_num=",i," is done!"))
  
  return(results)
  
}



# check results
csnp.results[[10]]$csnp.R2
csnp.results[[1]]$csnp.snplist


# check missingness for R2
missingCK <- do.call(rbind, lapply(csnp.results, function(x) x[["csnp.R2"]]))

# total NAs for R2
sum(is.na(missingCK$R2_per))
# [1] 0

# update the results
load("data/simulation/rdata_haptoglobin_simulation_1csnpRemoved_results_20251113.RData")



save(pruning.results,
     cojo.results,
     pca.results,
     susie.results,
     csnp.results,
     file="data/simulation/rdata_haptoglobin_simulation_1csnpRemoved_results_20251113.RData")




#=============================================================================================
#
# 7) true variance explained by the causal SNP (summary data from univariate analysis)
#
#=============================================================================================


rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(forcats)
library(data.table)
library(foreach)
source("script/function_instruments.R")


# load in the dataset
load("data/simulation/rdata_haptoglobin_simulation_1csnp_20250709.RData")


# true causal SNPs
csnp.snplist <- c("rs8046891")

# pre‐allocate an empty list of the right length
csnpSum.results <- vector("list", length(summary1snp))

# loop over replicates 1…100
for (i in seq_along(summary1snp)) {
  
  # grab this replicate’s summary stats
  summ <- summary1snp[[i]]
  
  # find indices of the two causal SNPs
  select <- which(summ$rsid %in% csnp.snplist)
  
  # pull out betas, SEs, sample sizes
  bx   <- summ$beta
  bxse <- summ$se
  n    <- summ$n
  
  # subset the LD matrix to the causal SNPs
  rho <- as.matrix(ldmatrix)[select, select]
  
  # compute F‐stat and % variance explained
  stats <- instruments(
    bx = bx[select],
    sx = bxse[select],
    ld = rho,
    n  = min(n[select])
  )
  
  R2_sd <- stats$Rsq * 100
  
  # build the data.frame
  csnp.R2 <- data.frame(
    rep_num = i,
    R2_per  = R2_sd
  )
  
  # store both the vector and the data.frame in the list
  csnpSum.results[[i]] <- list(
    csnp.snplist = csnp.snplist,
    csnp.R2      = csnp.R2
  )
  
}


# check
csnpSum.results[[1]]$csnp.snplist
csnpSum.results[[1]]$csnp.R2


# check missingness for R2
missingCK <- do.call(rbind, lapply(csnpSum.results, function(x) x[["csnp.R2"]]))

# total NAs for R2
sum(is.na(missingCK$R2_per))
# [1] 0

# update the results
load("data/simulation/rdata_haptoglobin_simulation_1csnpRemoved_results_20251113.RData")



save(pruning.results,
     cojo.results,
     pca.results,
     susie.results,
     csnp.results,
     csnpSum.results,
     file="data/simulation/rdata_haptoglobin_simulation_1csnpRemoved_results_20251113.RData")






#
# 8) pruning approach (with added adjusted R2) for variant selection
#
#===============================================================================


# load in relevant libraries
rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(forcats)
library(data.table)
library(foreach)
source("script/function_instruments.R")


# function for the pruning approach
pruningFun <- function(rep_num, # replication number
                       snp.exp, # snp-exp summary stats
                       ldmatrix # ld matrix
) {
  
  # organize a snp list for pruning analysis
  prune.snplist <- snp.exp %>% 
    dplyr::select(rsid,
                  bx=beta,
                  bxse=se,
                  p)
  
  # restrict the dataset to SNPs with P<0.001
  rest <- which(snp.exp$p<0.001) 
  snp.exp <- snp.exp[rest,]
  ld <- as.matrix(ldmatrix)[rest,rest]
  
  ##check
  table(paste0(snp.exp$rsid,".",snp.exp$ea,".",snp.exp$nea)==colnames(ld))
  
  # data preparation
  rho <- ld
  bx <- snp.exp %>% pull(beta)
  bxse <- snp.exp %>% pull(se)
  maf <- snp.exp %>%
    mutate(maf=if_else(eaf<0.5,eaf,1-eaf)) %>%
    pull(maf)
  zscore <- snp.exp %>% 
    mutate(z=abs(beta/se)) %>% 
    pull(z) 
  n <- snp.exp %>% pull(n)
  
  # initial set up 
  nsnp <- NULL
  R2_sd <- NULL
  r2.thres <- seq(0,0.8,by=0.02)
  set.seed(496)         # for reproducibility
  
  for(i in seq_along(r2.thres)) {  # iterate through r2 thresholds
    
    # SNP selection at each r2 threshold
    select <- NULL
    thres  <- sqrt(r2.thres[i])
    pvalue <- snp.exp$p
    zscore <- abs(snp.exp$beta/snp.exp$se)
    j      <- 1
    prev_adj_R2 <- -Inf  # Initialize previous adjusted R^2
    
    while (min(pvalue) < 0.001) {
      maxi = which(zscore == max(zscore))
      if (length(maxi) > 1) {
        maxi_select = sample(maxi, 1)
      } else {
        maxi_select = maxi
      }
      
      # Temporarily add the selected SNP
      temp_select = c(select, maxi_select)
      rho_select  = rho[temp_select, temp_select]
      
      # if adding this SNP makes rho_select non–positive definite, skip it
      if (inherits(try(chol(rho_select), silent = TRUE), "try-error")) {
        pvalue[maxi_select] <- 1
        zscore[maxi_select] <- 0
        next
      }
      
      # Compute adjusted R2
      result <- instruments(bx = bx[temp_select], sx = bxse[temp_select], ld = rho_select, n = min(n[temp_select]))
      adjusted_R2 <- result$adj.Rsq
      
      if (adjusted_R2 > prev_adj_R2) {
        select[j] <- maxi_select
        prev_adj_R2 <- adjusted_R2
        pvalue[which(abs(rho[maxi_select,]) > thres)] <- 1
        zscore[which(abs(rho[maxi_select,]) > thres)] <- 0
        j <- j + 1
      } else {
        pvalue[maxi_select]   <- 1
        zscore[maxi_select] <- 0
        next
      }
    } # end of while loop
    
    # compute R² at each threshold
    rho_select <- rho[select, select]
    result <- instruments(bx = bx[select], sx = bxse[select], ld = rho_select, n = min(n[select]))
    R2_sd[i] <- result$Rsq * 100
    nsnp[i]  <- length(bx[select])
    
    # update snp list at each threshold
    snplist_select <- snp.exp$rsid[select]
    prune.snplist[, paste0("r2_", r2.thres[i])] <- 
      ifelse(prune.snplist$rsid %in% snplist_select, 1, 0)
    
  } # end for
  
  # organize the results
  prune.R2 <- data.frame(r2.thres, nsnp, R2_sd)
  colnames(prune.R2) <- c("r2_thres","nsnp","R2sd_per")
  
  # add the repetition number
  prune.snplist$rep_num <- rep_num
  prune.R2$rep_num      <- rep_num
  
  return(list(prune.snplist = prune.snplist, 
              prune.R2       = prune.R2))
}


# load in the simulation dataset
load("data/simulation/rdata_haptoglobin_simulation_1csnpRemoved_20251113.RData")

# running the pruning approach
pruningAdjR2.results <- foreach(i = 1:length(summary1snp)) %do% {
  results <- pruningFun(rep_num=i,
                        snp.exp=summary1snp[[i]],
                        ldmatrix=ldmatrix)
  print(paste0("rep_num=",i," is done!"))
  return(results)
}



# check results
pruningAdjR2.results[[1]]$prune.R2
pruningAdjR2.results[[1]]$prune.snplist[1:10,1:10]


# check missingness for R2
missingCK <- do.call(rbind, lapply(pruningAdjR2.results, function(x) x[["prune.R2"]]))

# total NAs for R2
sum(is.na(missingCK$R2sd_per))
# [1] 0

# update the results
load("data/simulation/rdata_haptoglobin_simulation_1csnpRemoved_results_20251113.RData")


# save the results
save(pruning.results,
     cojo.results,
     pca.results,
     susie.results,
     csnp.results,
     csnpSum.results,
     pruningAdjR2.results,
     file="data/simulation/rdata_haptoglobin_simulation_1csnpRemoved_results_20251113.RData")



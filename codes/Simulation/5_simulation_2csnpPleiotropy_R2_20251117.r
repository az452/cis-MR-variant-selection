

#===============================================================================
#
# Script: variant selection and computation of R2 for each variant selection method
#
#
#
# Outline of the script
#
# 1) pruning approach for variant selection
#    - Use LD-based pruning on SNP–exposure summary statistics (exp2snp.sum)
#      for a grid of r² thresholds.
#    - At each r² threshold, iteratively select SNPs ordered by |Z|, remove
#      SNPs in high LD, compute R² via instruments(), and record the number
#      of selected SNPs.
#    - Save SNP-level selection indicators and R² across replicates as
#      pruning.results.
#
# 2) cojo approach for variant selection
#    - Prepare sample lists and replicate-specific summary stats files for
#      GCTA-COJO.
#    - Run COJO externally (bash loop) across replicates and collinearity
#      thresholds.
#    - In R, read .jma.cojo output, derive SNP selection indicators, compute
#      R² via instruments(), and summarise results as cojo.results.
#
# 3) PCA approach for variant selection
#    - For each replicate, filter SNPs by P < 0.001 and prune extremely
#      correlated SNPs (r² > 0.95) before PCA.
#    - For a grid of target LD-variance thresholds, use pcinstruments() to
#      construct PC-based instruments, record number of PCs and R², and
#      mark SNPs retained for PCA.
#    - Store SNP-level flags and R² summaries across replicates as
#      pca.results.
#
# 4) Susie approach for variant selection
#    - For each replicate, filter SNPs by P < 0.001 and fit a SuSiE-RSS
#      model using summary stats and the LD matrix.
#    - Extract credible sets, pick one SNP per credible set (highest PIP),
#      and compute R² via instruments() for the selected set.
#    - Record SNP-level SuSiE selection indicators and R² summaries as
#      susie.results.
#
# 5) true variance explained by 2 causal SNPs (individual level data + multiple regression)
#    - Using individual-level data, fit linear models of exposure on the
#      two known causal SNPs (rs8046891 and rs140535806) for each replicate.
#    - Extract model R² and summarise the true variance explained by the
#      causal SNPs as csnp.results.
#
# 6) true variance explained by 2 causal SNPs (summary data from univariate analysis)
#    - For each replicate, use the two causal SNPs’ summary statistics and
#      their LD submatrix.
#    - Apply instruments() to obtain F-statistics and R², summarising the
#      true variance explained in a summary-data framework as csnpSum.results.
#
# 7) pruning approach (with added adjusted R2) for variant selection
#    - Repeat LD-based pruning but use adjusted R² as a selection criterion:
#      at each r² threshold, add SNPs only if they increase adjusted R².
#    - Compute R² for the final selected set at each threshold and record
#      SNP-level selection indicators.
#    - Store these extended pruning results as pruningAdjR2.results and
#      save alongside all other methods’ outputs.
#
#===============================================================================




#
# 1) pruning approach for variant selection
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
load("data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_20251117.RData")


# running the pruning approach
## iterate through repetition of snp-exp summary stats
pruning.results <- foreach(i = 1:length(exp2snp.sum)) %do% {
  
  ## obtain R2 from the pruning method
  results <- pruningFun(rep_num=i,
                        snp.exp=exp2snp.sum[[i]],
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
     file="data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_ResultsR2_20251117.RData")



#
# 2) cojo approach for variant selection
#
#-------------------------------------------------------------------------------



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
load("data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_20251117.RData")


# load in the sample list for all sample
sample.all <- fread("data/haptoglobin/snps_in_haptoglobin.fam",
                    header=F)


# sample list for the simulation
sample.list <- genotype %>%
  select(BSU_ID) %>%
  rename(V1=BSU_ID)


# format the sample list
sample.list1 <- sample.all %>%
  right_join(sample.list,by="V1")


# output sample listfile
write.table(sample.list1,
            "data/simulation/txt_samplelist_COJO_simulation.txt",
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
load("data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_20251117.RData")


for(i in 1:length(exp2snp.sum)) {
  
  # organise summary stats
  snp.exp <- exp2snp.sum[[i]] %>%
    dplyr::select(SNP=rsid,
                  A1=ea,
                  A2=nea,
                  freq=eaf,
                  b=beta,
                  se,
                  p,
                  N=n)
  
  # export the summary stats
  fileName <- paste0("data/simulation/cojo2snpPleiotropy/txt_summarystats_cojo_sim_rep",i,".ma")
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


# run this in batch mode

# COJO using different collinear parameter, p cut-off = 0.001
#-------------------------------------------------------------------------------

cd ~/rds/hpc-work/cisMR_iv/data/simulation/
  
for i in $(seq 1 1 100)
do
for j in $(seq 0.1 0.1 0.9)
do
./gcta-1.94.1 --bfile ~/rds/hpc-work/cisMR_iv/data/haptoglobin/snps_in_haptoglobin \
--keep ~/rds/hpc-work/cisMR_iv/data/simulation/txt_samplelist_COJO_simulation.txt \
--extract ~/rds/hpc-work/cisMR_iv/data/simulation/txt_snplist_in_haptoglobin_simulation.txt \
--cojo-file ~/rds/hpc-work/cisMR_iv/data/simulation/cojo2snpPleiotropy/txt_summarystats_cojo_sim_rep${i}.ma \
--cojo-slct \
--cojo-p 1e-3 \
--cojo-collinear ${j} \
--out ~/rds/hpc-work/cisMR_iv/data/simulation/cojo2snpPleiotropy/sim_cojo_p0.001_rep${i}_collinear${j}
done
done


# checking if all the files have been generated
cd ~/rds/hpc-work/cisMR_iv/data/simulation/cojo2snpPleiotropy/
  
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
    filename <- paste0("data/simulation/cojo2snpPleiotropy/sim_cojo_p0.001_rep",rep_num,"_collinear",collinear[i],".jma.cojo")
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
load("data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_20251117.RData")


# running the cojo approach
## iterate through repetition of snp-exp summary stats
cojo.results <- foreach(i = 1:length(exp2snp.sum)) %do% {
  
  ## obtain R2 from the cojo method
  results <- cojoFun(rep_num=i,
                     snp.exp=exp2snp.sum[[i]],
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
load("data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_ResultsR2_20251117.RData")

save(pruning.results,
     cojo.results,
     file="data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_ResultsR2_20251117.RData")


#
# 3) PCA approach for variant selection
#
#-------------------------------------------------------------------------------

rm(list=ls())
setwd("/home/az452/rds/hpc-work/cisMR_iv")
library(tidyr)
library(dplyr)
library(data.table)
library(foreach)
library(MendelianRandomization)
#source("script/function_mr_pc.R") # function to compute PC, PC-exposure estimate and se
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
load("data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_20251117.RData")


# running the pca approach
#---------------------------

## iterate through repetition of snp-exp summary stats
pca.results <- foreach(i = 1:length(exp2snp.sum)) %do% {
  
  ## obtain R2 from the cojo method
  results <- pcaFun(rep_num=i,
                    snp.exp=exp2snp.sum[[i]],
                    ldmatrix=ldmatrix)
  
  ## print out the progress
  print(paste0("rep_num=",i," is done!"))
  
  return(results)
  
}

# check results
pca.results[[100]]$pca.R2
pca.results[[1]]$pca.snplist[1:10,]


# check missingness for R2
missingCK <- do.call(rbind, lapply(pca.results, function(x) x[["pca.R2"]]))

# total NAs for R2
sum(is.na(missingCK$R2_per))



# update the results
load("data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_ResultsR2_20251117.RData")


save(pruning.results,
     cojo.results,
     pca.results,
     file="data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_ResultsR2_20251117.RData")



#
# 4) Susie approach for variant selection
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
load("data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_20251117.RData")


# running the susie approach
#------------------------------

## iterate through repetition of snp-exp summary stats
susie.results <- foreach(i = 1:length(exp2snp.sum)) %do% {
  
  ## obtain R2 from the cojo method
  results <- susieFun(rep_num=i,
                      snp.exp=exp2snp.sum[[i]],
                      ldmatrix=ldmatrix)
  
  ## print out the progress
  print(paste0("rep_num=",i," is done!"))
  
  return(results)
  
}

# check results
susie.results[[1]]$susie.R2
susie.results[[1]]$susie.snplist[1:10,]

# check missingness for R2
missingCK <- do.call(rbind, lapply(susie.results, function(x) x[["susie.R2"]]))

# total NAs for R2
sum(is.na(missingCK$R2sd_per))


# update the results
load("data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_ResultsR2_20251117.RData")


save(pruning.results,
     cojo.results,
     pca.results,
     susie.results,
     file="data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_ResultsR2_20251117.RData")




#
#
# 5) true variance explained by 2 causal SNPs (individual level data + multiple regression)
#
#===============================================================================================


rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(forcats)
library(data.table)
library(foreach)


# function to obtain snp-exposure association estimates
csnpFun  <- function(rep_num,    # repetition number
                     exp,        # exposure data
                     g           # standardized genotyping data
) {
  
  # combine genotyping data + exp 
  dat <- data.frame(g,exp)
  
  dim(dat)
  
  # snplist
  snp <- colnames(g)
  
  # specify the model
  model <- as.formula(paste("exp","~","rs8046891 + rs140535806"))
  
  #  fit the model
  fit <- dat %>% 
    lm(formula=model)
  
  # create a temporary data container
  csnp.R2 <- data.frame(rep_num=rep_num,
                        R2_per=(summary(fit)$r.squared)*100)
  
  # output the results
  return(list(csnp.snplist=c("rs8046891", "rs140535806"),
              csnp.R2=csnp.R2))
  
}



# load in the dataset
load("data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_20251117.RData")


# causal snps
# csnp <- c("rs8046891", "rs140535806")



# obtain R2 for 2 causal SNPs
#---------------------------------------------------
## iterate through the repetition of exposure datasets
csnp.results <- foreach(i = 1:length(exp2snp)) %do% {
  
  ## obtain snp-exp association
  results <- csnpFun(rep_num= i,
                     g=genotype %>% dplyr::select(rs8046891,rs140535806),
                     exp=exp2snp[[i]]$exp)
  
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


# update the results
load("data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_ResultsR2_20251117.RData")



save(pruning.results,
     cojo.results,
     pca.results,
     susie.results,
     csnp.results,
     file="data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_ResultsR2_20251117.RData")



#=============================================================================================
#
# 6) true variance explained by 2 causal SNPs (summary data from univariate analysis)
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
load("data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_20251117.RData")


# true causal SNPs
csnp.snplist <- c("rs8046891", "rs140535806")

# pre‐allocate an empty list of the right length
csnpSum.results <- vector("list", length(exp2snp.sum))

# loop over replicates 1…100
for (i in seq_along(exp2snp.sum)) {
  
  # grab this replicate’s summary stats
  summ <- exp2snp.sum[[i]]
  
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


# update the results
load("data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_ResultsR2_20251117.RData")


save(pruning.results,
     cojo.results,
     pca.results,
     susie.results,
     csnp.results,
     csnpSum.results,
     file="data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_ResultsR2_20251117.RData")



#===============================================================================
#
# 7) pruning approach (with added adjusted R2) for variant selection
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
  length(n)
  head(n)
  
  # initial set up 
  nsnp <- NULL # set up a container to collect number of snps at each r2 threshold
  R2_sd <- NULL # set up a container to collect R2 at each r2 threshold
  r2.thres <- seq(0,0.8,by=0.02)
  set.seed(496)         # for reproducibility
  
  for(i in 1:length(r2.thres)) {  # iterate through an array of r2 thresholds
    
    # SNP selection at each r2 threshold
    #-----------------------------------------------------------------------------
    select = NULL
    thres = sqrt(r2.thres[i])
    pvalue <- snp.exp$p
    zscore <- abs(snp.exp$beta/snp.exp$se)
    j = 1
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
      rho_select <- rho[temp_select, temp_select]
      
      # -- skip SNP if LD submatrix is singular ---
      if (inherits(try(chol(rho_select), silent = TRUE), "try-error")) {
        pvalue[maxi_select] <- 1
        zscore[maxi_select] <- 0
        next
      }
      
      # Compute adjusted R2
      result <- instruments(bx = bx[temp_select], sx = bxse[temp_select], ld = rho_select, n = min(n[temp_select]))
      adjusted_R2 <- result$adj.Rsq
      
      if (adjusted_R2 > prev_adj_R2) {
        select[j] = maxi_select
        prev_adj_R2 = adjusted_R2
        pvalue[which(abs(rho[maxi_select,]) > thres)] <- 1
        zscore[which(abs(rho[maxi_select,]) > thres)] <- 0
        j = j + 1
      } else {
        pvalue[maxi_select]   <- 1
        zscore[maxi_select] <- 0
        next
      }
    } # end of while loop
    
    
    # compute R2 at each r2 threshold
    #-----------------------------------------------------------------------------
    rho_select <- rho[select, select]
    result <- instruments(bx = bx[select], sx = bxse[select], ld = rho_select, n = min(n[select]))
    R2_sd[i] <- result$Rsq * 100
    nsnp[i]  <- length(bx[select])
    
    # update snp list at each r2 threshold
    #-----------------------------------------------------------------------------
    snplist_select <- snp.exp$rsid[select]
    prune.snplist[,paste0("r2_", r2.thres[i])] <- ifelse(prune.snplist$rsid %in% snplist_select, 1, 0)
    
  } # end of the for loop for r2 threshold
  
  # organize the results for R2
  #-------------------------------------------------------------------------------
  prune.R2 <- data.frame(r2.thres, nsnp, R2_sd)
  colnames(prune.R2) <- c("r2_thres", "nsnp", "R2sd_per")
  
  # add the repetition number
  prune.snplist$rep_num <- rep_num
  prune.R2$rep_num <- rep_num
  
  return(list(prune.snplist = prune.snplist, 
              prune.R2 = prune.R2))
}

# load in the simulation dataset
load("data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_20251117.RData")

# running the pruning approach
pruningAdjR2.results <- foreach(i = 1:length(exp2snp.sum)) %do% {
  results <- pruningFun(rep_num=i,
                        snp.exp=exp2snp.sum[[i]],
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


# update the results
load("data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_ResultsR2_20251117.RData")


save(pruning.results,
     cojo.results,
     pca.results,
     susie.results,
     csnp.results,
     csnpSum.results,
     pruningAdjR2.results,
     file="data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_ResultsR2_20251117.RData")



#
# This script for computing R2 of IV for haptoglobin using 3 approaches
# 1) Pruning approach
# 2) PCA approach
# 3) COJO approach
#
#===============================================================================



#
# Pruning approach to compute R2
#
#===============================================================================

# load in relevant libraries
rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(forcats)
library(data.table)


# load in the main dataset
load("data/haptoglobin/rdata_phenotypes_haptoglobin_clean.RData")

# correlation matrix
rho <- as.matrix(ldmatrix[["ldmatrix.all"]])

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


# snp list, used to collect snp list using different pruning threshold
prune.snplist <- snp.exp %>% 
  dplyr::select(rsid)


nsnp <- NULL # set up a container to collect number of snps at each r2 threshold
R2_sd <- NULL # set up a container to collect R2 at each r2 threshold, assuming exp has been standardized
R2_nsd <- NULL # set up a container to collect R2 at each r2 threshold, assuming exp has not been standardized


# pruning SNPs based on r2
# array of r2 threshold
r2.thres <- seq(0,0.75,by=0.05)

set.seed(496)         # for reproducibility

for(i in 1:length(r2.thres)) {  # iterate through an array of r2 thresholds
  
  thres = sqrt(r2.thres[i])
  omit = NULL            # index of variants to be omitted
  rho.upper = rho        # correlation matrix
  rho.upper[lower.tri(rho, diag=TRUE)] <- 0 # only consider upper triangle of correlations (by setting the elements in the lower triangle to be zero)
  j=1                   # set counter to 1
  
  while (max(abs(rho.upper), na.rm=TRUE) > thres) {
    
    row.index = which.max(apply(abs(rho.upper), 1, max, na.rm=TRUE))
    col.index = which.max(apply(abs(rho.upper), 2, max, na.rm=TRUE))
    # find the highest correlation value
    
    if(zscore[row.index]!=zscore[col.index]){
      omit[j] = ifelse(zscore[row.index]<zscore[col.index],
                       row.index,
                       col.index)
    }else{
      omit[j] = ifelse(rbinom(1, 1, 0.5)==1,
                       row.index,
                       col.index)
    }
    # select the row or column, with a smaller z score (= a larger p value) to be omitted, 
    # add this to the list of omitted variants
    
    rho.upper[omit[j],] <- 0 # set the correlations in this row to zero
    rho.upper[,omit[j]] <- 0 # set the correlations in this column to zero
    # (to avoid selecting the same variant again)
    j=j+1                # increment the counter
    
  }  # stop when no more pairwise correlations exceed threshold
  
  
  # organize snp list
  #----------------------------
  
  # obtain the iv snp list after the pruning process
  snplist <- snp.exp$rsid[-omit]
  
  # append the iv snp list for each ld matrix    
  prune.snplist <- prune.snplist %>% 
    mutate(list=if_else(rsid %in% snplist,1,0))
  colnames(prune.snplist)[colnames(prune.snplist)=="list"] <- paste0("r2_",r2.thres[i])
  
  
  # compute R2
  #----------------------------
  
  # calculate the number of snps
  nsnp[i] <- length(bx[-omit])
  
  # compute R2 assuming exposure has been standardized
  R2_sd[i] <- (sum(2*(bx[-omit]%*%solve(chol(rho[-omit, -omit])))^2*maf[-omit]*(1-maf[-omit])))*100
  
  # compute R2 not assuming exposure has been standardized
  ## n for snp-haptoglobin
  parts <- min(snp.exp$n[-omit])
  R2_nsd[i] <- (sum(((bx[-omit]/bxse[-omit])%*%solve(chol(rho[-omit, -omit])))^2)/parts)*100
  
  print(paste0("r2=",r2.thres[i]," is done"))
  
} # end of loop

# note I have tried threshold = 0.80 and above
# at threshold of 0.8, nsnps = 212 after pruning
# R2 could not be computed, and I got the following error message:
# "Error in chol.default(rho[-omit, -omit]) :
#   the leading minor of order 107 is not positive definite"


# organize the results for snplist
prune.snplist <- snp.exp %>% 
  dplyr::select(rsid,
                bx=beta,
                bxse=se,
                p) %>%
  left_join(prune.snplist,by="rsid")

head(prune.snplist)


# organize the results for R2
prune.R2 <- data.frame(r2.thres,nsnp,R2_sd,R2_nsd)
colnames(prune.R2) <- c("r2_thres","nsnp","R2sd_per","R2nsd_per")
prune.R2


# write out results
save(snp.exp,
     prune.snplist,
     prune.R2,
     file = "data/haptoglobin/rdata_haptoglobin_R2_updated.RData")



# plot the graph
#-----------------------

rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(data.table)
library(ggplot2)


# load in data
load("data/haptoglobin/rdata_haptoglobin_R2_updated.RData")


# make a line plot
plot <- R2.prune %>% 
  ggplot(mapping=aes(x=r2_thres,y=R2)) +
  geom_line() + 
  geom_point()

plot


plot  %>% ggsave(filename="r2threhold_R2_haptoglobin.pdf",
                 path = "plot/",
                 scale = 1.2,
                 width = 5,
                 height = 5,
                 units = "in",
                 dpi = 300)




# plot the graph
#-----------------------

rm(list=ls())
setwd("/Users/angzhou/Dropbox (Cambridge University)/projects/z_others/steve_ld_matrices_20230802")
library(dplyr)
library(tidyr)
library(data.table)
library(ggplot2)


# load in data
dat <- fread("data/txt_r2threshold_R2_haptoglobin_updated.txt",
             header = T,
             sep = "\t")
head(dat)

dat1 <- dat %>% 
  mutate(step_incln=log(step_inc))

# make a line plot
plot <- dat1 %>% 
  ggplot(mapping=aes(x=r2_thres,y=step_incln)) +
  geom_line() + 
  geom_point()

plot

plot  %>% ggsave(filename="r2threhold_R2_haptoglobin_updated_stepincreament.pdf",
                 path = "plot/",
                 scale = 1.2,
                 width = 5,
                 height = 5,
                 units = "in",
                 dpi = 300)



#
# PCA approach to compute R2
#
# R2 for PCA analysis
# pruning out highly correlated SNPs, threshold: 95%
#
#===============================================================================


rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(data.table)
library(MendelianRandomization)
source("script/function_mr_pc.R") # function to compute PC, PC-exposure estimate and se
# source("script/function_R_sq_az.R") # function to compute R square


# load in the dataset
load("data/haptoglobin/rdata_phenotypes_haptoglobin_clean.RData")

# correlation matrix
rho <- as.matrix(ldmatrix[["ldmatrix.all"]])

# snp-haptoglobin effect estimate
bx <- snp.exp %>% pull(beta)

# snp-haptoglobin se
bxse <- snp.exp %>% pull(se)

# n for snp-exp
nx <- snp.exp %>% pull(n)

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
  omit[j] = ifelse(rbinom(1, 1, 0.5)==1, 
                   which.max(apply(abs(rho.upper), 1, max, na.rm=TRUE)), 
                   which.max(apply(abs(rho.upper), 2, max, na.rm=TRUE)))
  # find the highest correlation value
  # select either the row or column at random
  # add this to the list of omitted variants
  rho.upper[omit[j],] <- 0 # set the correlations in this row to zero
  rho.upper[,omit[j]] <- 0 # set the correlations in this column to zero
  # (to avoid selecting the same variant again)
  j=j+1                # increment the counter 
}  # stop when no more pairwise correlations exceed threshold


# organize the snplist used as input for the PCA analysis
pca.snplist <- snp.exp %>% 
  dplyr::select(rsid,
                bx=beta,
                bxse=se,
                p) %>% 
  mutate(pca=if_else(rsid %in% snplist[-omit],1,0))

table(pca.snplist$pca)


# compute PCs
#-------------------------------------------

# pca <- mr_pc(mr_input(bx=bx[-omit],
#                       bxse=bxse[-omit],
#                       correlation=rho[-omit, -omit]),
#              nx=min(nx[-omit]),
#              thre=0.999)
# str(pca)


pca <- mr_pc(mr_input(bx=bx[-omit],
                      bxse=bxse[-omit],
                      correlation=rho[-omit, -omit]),
             nx=min(nx[-omit]),
             thre=0.99)
str(pca)


# compute R2 with different number of PCs
#----------------------------------------------------

# number of pcs
pc.num <- length(pca$pc.beta)

# container to loop through PCs
# increment of PCs by 2
n <- seq(1,ceiling(pc.num/2),by=1)
if (pc.num %% 2 == 0) {
  m <- 2*n
} else {
  m <- 2*n
  m[length(m)] <- pc.num
}

m

npc <- NULL # set up a container to collect number of PCs
R2 <- NULL # set up a container to collect R2 for each number of PCs
ldvar <- NULL # set up a container to collect variance of ld matrix explained by PCs


for(i in 1:length(m)) {  # iterate through the container

  ## collect number of PCs
  npc[i] <- m[i]
  
  
  # run pc analysis by directly specifying different number of PCs 
  temp <- mr_pc(mr_input(bx=bx[-omit],
                         bxse=bxse[-omit],
                         correlation=rho[-omit, -omit]),
                nx=min(nx[-omit]),
                r=m[i])
  
  ## run pc analysis by directly specifying different number of PCs  
  R2[i] <- temp$pc.rsq
  
  ## variance of ld matrix explained by PCs
  ldvar[i] <- temp$pc.ldvar
  
  print(paste0("npc=",npc[i]," is done"))
  
}


# organize the results for R2
snpnum.input <- length(pca.snplist %>% 
                         filter(pca==1) %>% 
                         pull(pca))

pca.R2 <- data.frame(snpnum.input,npc,ldvar,R2)
colnames(pca.R2) <- c("nsnp","nPCs","ldvar_per","R2_per")

pca.R2


# load the results container 
load("data/haptoglobin/rdata_haptoglobin_R2_updated.RData")


# update the results
save(snp.exp,
     prune.snplist,
     prune.R2,
     pca.snplist,
     pca.R2,
     file = "data/haptoglobin/rdata_haptoglobin_R2_updated.RData")



# R2 for COJO analysis to compute R2
#
#===============================================================================


# in R, prepare sample list
#-----------------------------------------------------------------

rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(forcats)
library(data.table)


# load in the main dataset
load("data/haptoglobin/rdata_phenotypes_haptoglobin_clean.RData")

# import the fam file
fam <- fread("data/haptoglobin/snps_in_haptoglobin.fam",
             header = F,
             sep = "\t")

## all sample
fam.all <- fam %>% 
  rename(BSU_ID=V1) %>% 
  right_join(randomSample,by="BSU_ID") %>% 
  dplyr::select(1:6)

dim(fam.all)
head(fam.all)


# export sample list file
## all sample list
write.table(fam.all, 
            "data/haptoglobin/txt_randomSampleAll_list_gcta.txt",
            quote = F,
            sep = "\t",
            row.names = F,
            col.names = F)


# In the terminal, run COJO to identify IV
# input data
# 1) individual-level genotyping data
# 2) sample list
# 3) snp list
# 4) snp-trait summary stats
#--------------------------------------------------------------------------------------------

cd ~/rds/hpc-work/cisMR_iv/data/haptoglobin/

# gwas signals
#-------------------

# --cojo-collinear is set to be 0.9 (default)
./gcta-1.94.1 --bfile ~/rds/hpc-work/cisMR_iv/data/haptoglobin/snps_in_haptoglobin \
--keep ~/rds/hpc-work/cisMR_iv/data/haptoglobin/txt_randomSampleAll_list_gcta.txt \
--extract ~/rds/hpc-work/cisMR_iv/data/haptoglobin/txt_biallelic_snps_in_haptoglobin_list.txt \
--cojo-file ~/rds/hpc-work/cisMR_iv/data/haptoglobin/snp-haptoglobin_summary.ma \
--cojo-slct \
--cojo-p 5e-8 \
--out ~/rds/hpc-work/cisMR_iv/data/haptoglobin/haptoglobin_cojo_updated_gwasig 


# --cojo-collinear is set to be 0.1
./gcta-1.94.1 --bfile ~/rds/hpc-work/cisMR_iv/data/haptoglobin/snps_in_haptoglobin \
--keep ~/rds/hpc-work/cisMR_iv/data/haptoglobin/txt_randomSampleAll_list_gcta.txt \
--extract ~/rds/hpc-work/cisMR_iv/data/haptoglobin/txt_biallelic_snps_in_haptoglobin_list.txt \
--cojo-file ~/rds/hpc-work/cisMR_iv/data/haptoglobin/snp-haptoglobin_summary.ma \
--cojo-slct \
--cojo-p 5e-8 \
--cojo-collinear 0.1 \
--out ~/rds/hpc-work/cisMR_iv/data/haptoglobin/haptoglobin_cojo_updated_collinear0.1_gwasig 


# top snps
#-------------------

# --cojo-collinear is set to be 0.9 (default)
## loop through different number of top conditionally independent snps
topsnp=(1 10 20 30 40 50 60 70 80 90 100)
for i in "${topsnp[@]}"
do
./gcta-1.94.1 --bfile ~/rds/hpc-work/cisMR_iv/data/simulation/snps_in_haptoglobin \
--keep ~/rds/hpc-work/cisMR_iv/data/haptoglobin/txt_randomSampleAll_list_gcta.txt \
--extract ~/rds/hpc-work/cisMR_iv/data/haptoglobin/txt_biallelic_snps_in_haptoglobin_list.txt \
--cojo-file ~/rds/hpc-work/cisMR_iv/data/haptoglobin/snp-haptoglobin_summary.ma \
--cojo-top-SNPs ${i} \
--out ~/rds/hpc-work/cisMR_iv/data/haptoglobin/haptoglobin_cojo_updated_top${i}
done


# --cojo-collinear is set to be 0.1
## loop through different number of top conditionally independent snps
topsnp=(1 10 20 30 40 50 60 70 80 90 100)
for i in "${topsnp[@]}"
do
./gcta-1.94.1 --bfile ~/rds/hpc-work/cisMR_iv/data/simulation/snps_in_haptoglobin \
--keep ~/rds/hpc-work/cisMR_iv/data/haptoglobin/txt_randomSampleAll_list_gcta.txt \
--extract ~/rds/hpc-work/cisMR_iv/data/haptoglobin/txt_biallelic_snps_in_haptoglobin_list.txt \
--cojo-file ~/rds/hpc-work/cisMR_iv/data/haptoglobin/snp-haptoglobin_summary.ma \
--cojo-collinear 0.1 \
--cojo-top-SNPs ${i} \
--out ~/rds/hpc-work/cisMR_iv/data/haptoglobin/haptoglobin_cojo_updated_collinear0.1_top${i}
done




#
# Process results from COJO analysis, when collinear = 0.9 (default)
#
#===============================================================================

rm(list=ls())
setwd("/home/az452/rds/hpc-work/cisMR_iv")
library(tidyr)
library(dplyr)
library(data.table)


# Organise COJO results
#--------------------------------------------

# load in COJO results for gwas signals
# number of signals = 5
results.gwas <- fread("data/haptoglobin/haptoglobin_cojo_updated_gwasig.jma.cojo",
                      header = T,
                      sep = "\t") %>% 
  mutate(snpnum_spec=5) 

## actual number of snps
results.gwas$snpnum <- dim(results.gwas)[1]

## order of snps
results.gwas$order <- seq(1:nrow(results.gwas))

head(results.gwas)


# load in the COJO results from other snp specifications

snp.num <- c(1,seq(10,100,10))

for(i in 1:length(snp.num)) {
  
  filename <- paste0("data/haptoglobin/haptoglobin_cojo_updated_top",snp.num[i],".jma.cojo")
  
  # load in file
  results.temp <- fread(filename,
                        header = T,
                        sep = "\t") %>% 
    mutate(snpnum_spec=snp.num[i]) 
  
  # add a column for the number of snps
  results.temp$snpnum <- dim(results.temp)[1]
  
  # add a column for the order of SNPs
  results.temp$order=seq(1:nrow(results.temp))
  
  # append files
  if(i==1) {
    results <- results.temp
  }else{
    results <- bind_rows(results,results.temp)
  }
  
}


# combine gwas results with results from other snp specifications
results <- bind_rows(results.gwas,results) %>% 
  mutate(gwas_spec=if_else(snpnum==5,1,0)) %>% # indicator of COJO analysis using gwas p value as threshold
  arrange(snpnum_spec, order)

table(results$snpnum_spec)
dim(results)
head(results)


# organize snp list for different cojo snp specification
#----------------------------------------------------------

# load in the simulation data
load("data/haptoglobin/rdata_phenotypes_haptoglobin_clean.RData")


## container for snplist from all scenario
cojo.snplist <- snp.exp %>% 
  dplyr::select(rsid) 

num <- unique(results$snpnum_spec)
for(i in 1:length(num)) { # loop through cojo results with different specification of snp numbers
  
  ## snplist from 1 scenario
  snplist <- results %>% 
    filter(snpnum_spec==num[i]) %>% 
    pull(SNP)
  
  ## combine the snp list from all scenarios
  cojo.snplist <- cojo.snplist %>% 
    mutate(list=if_else(rsid %in% snplist,1,0))
  colnames(cojo.snplist)[i+1] <- paste0("cojosnp_",num[i])
  
}

## checking
lapply(cojo.snplist[,-1],table)


## add snp meta data to the snp list
cojo.snplist <- snp.exp %>% 
  dplyr::select(rsid,
                bx=beta,
                bxse=se,
                p) %>% 
  left_join(cojo.snplist,by="rsid") 

head(cojo.snplist)


# compute R2 at different number of SNPs
#=====================================================


# data preparation
#---------------------------------

# correlation matrix
rho <- as.matrix(ldmatrix[["ldmatrix.all"]])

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

nsnp <- NULL
R2_sd <- NULL # set up a container to collect R2 at each r2 threshold, assuming exp has been standardized
R2_nsd <- NULL # set up a container to collect R2 at each r2 threshold, assuming exp has not been standardized


# use different number of snps for the loop
nsnp_spec <- results %>% 
  pull(snpnum_spec) %>% 
  unique()
nsnp_spec


# compute R2
for(i in 1:length(nsnp_spec)){ # loop through different cojo scenarios
  
  ## snplist at each cojo scenario
  snplist <- results %>% 
    filter(snpnum_spec==nsnp_spec[i]) %>% 
    pull(SNP)
  
  ## index of the selected snps in snp-exp dataset 
  select <- which(snp.exp$rsid %in% snplist)
  
  
  # compute R2
  #----------------------------
  
  # compute R2 assuming exposure has been standardized
  R2_sd[i] <- (sum(2*(bx[select]%*%solve(chol(rho[select, select])))^2*maf[select]*(1-maf[select])))*100
  
  # compute R2 not assuming exposure has been standardized
  ## n for snp-haptoglobin
  parts <- min(snp.exp$n[select])
  R2_nsd[i] <- (sum(((bx[select]/bxse[select])%*%solve(chol(rho[select, select])))^2)/parts)*100
  
  print(paste0("nsnp_spec=",nsnp_spec[i]," is done"))
  
}

# > nsnp_spec
# [1]   1   5  10  20  30  40  50  60  70  80  90 100

# when nsnp_spec=20, R2 could not be computed, and I receive the following error message
# Error in chol.default(rho[select, select]) : 
#   the leading minor of order 15 is not positive definite


# organize the results for R2
cojo.R2 <- data.frame(nsnp_spec[1:length(R2_sd)],R2_sd, R2_nsd)
colnames(cojo.R2) <- c("snpnum_spec","R2sd_per","R2nsd_per")


nsnp <- results %>% 
  dplyr::select(snpnum_spec,snpnum) %>% 
  unique() %>% 
  mutate(gwas_spec=if_else(snpnum==5,1,0)) # indicator of COJO analysis using gwas p value as threshold
nsnp


cojo.R2 <- nsnp %>% 
  left_join(cojo.R2,by="snpnum_spec")
colnames(cojo.R2) <- c("snpnum_spec","snpnum","gwas_spec","R2sd_per","R2nsd_per")

cojo.R2


# rename the objects
cojo0.9.results <- results
cojo0.9.snplist <- cojo.snplist
cojo0.9.R2 <- cojo.R2


# load the results container 
load("data/haptoglobin/rdata_haptoglobin_R2_updated.RData")


# update the results
save(snp.exp,
     prune.snplist,
     prune.R2,
     pca.snplist,
     pca.R2,
     cojo0.9.results,
     cojo0.9.snplist,
     cojo0.9.R2,
     file = "data/haptoglobin/rdata_haptoglobin_R2_updated.RData")




#
# Process results from COJO analysis, when collinear = 0.1
#
#===============================================================================

rm(list=ls())
setwd("/home/az452/rds/hpc-work/cisMR_iv")
library(tidyr)
library(dplyr)
library(data.table)


# Organise COJO results
#--------------------------------------------

# load in COJO results for gwas signals
# number of signals = 5
results.gwas <- fread("data/haptoglobin/haptoglobin_cojo_updated_collinear0.1_gwasig.jma.cojo",
                      header = T,
                      sep = "\t") %>% 
  mutate(snpnum_spec=5) 

results.gwas


## actual number of snps
results.gwas$snpnum <- dim(results.gwas)[1]

## order of snps
results.gwas$order <- seq(1:nrow(results.gwas))

head(results.gwas)


# load in the COJO results from other snp specifications

snp.num <- c(1,seq(10,100,10))

for(i in 1:length(snp.num)) {
  
  filename <- paste0("data/haptoglobin/haptoglobin_cojo_updated_collinear0.1_top",snp.num[i],".jma.cojo")
  
  # load in file
  results.temp <- fread(filename,
                        header = T,
                        sep = "\t") %>% 
    mutate(snpnum_spec=snp.num[i]) 
  
  # add a column for the number of snps
  results.temp$snpnum <- dim(results.temp)[1]
  
  # add a column for the order of SNPs
  results.temp$order=seq(1:nrow(results.temp))
  
  # append files
  if(i==1) {
    results <- results.temp
  }else{
    results <- bind_rows(results,results.temp)
  }
  
}


# combine gwas results with results from other snp specifications
results <- bind_rows(results.gwas,results) %>% 
  arrange(snpnum_spec, order)

table(results$snpnum_spec)
dim(results)
head(results)


# organize snp list for different cojo snp specification
#----------------------------------------------------------

# load in the simulation data
load("data/haptoglobin/rdata_phenotypes_haptoglobin_clean.RData")


## container for snplist from all scenario
cojo.snplist <- snp.exp %>% 
  dplyr::select(rsid) 

num <- unique(results$snpnum_spec)
for(i in 1:length(num)) { # loop through cojo results with different specification of snp numbers
  
  ## snplist from 1 scenario
  snplist <- results %>% 
    filter(snpnum_spec==num[i]) %>% 
    pull(SNP)
  
  ## combine the snp list from all scenarios
  cojo.snplist <- cojo.snplist %>% 
    mutate(list=if_else(rsid %in% snplist,1,0))
  colnames(cojo.snplist)[i+1] <- paste0("cojosnp_",num[i])
  
}

## checking
lapply(cojo.snplist[,-1],table)


## add snp meta data to the snp list
cojo.snplist <- snp.exp %>% 
  dplyr::select(rsid,
                bx=beta,
                bxse=se,
                p) %>% 
  left_join(cojo.snplist,by="rsid") 

head(cojo.snplist)


# compute R2 at different number of SNPs
#=====================================================


# data preparation
#---------------------------------

# correlation matrix
rho <- as.matrix(ldmatrix[["ldmatrix.all"]])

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

nsnp <- NULL
R2_sd <- NULL # set up a container to collect R2 at each r2 threshold, assuming exp has been standardized
R2_nsd <- NULL # set up a container to collect R2 at each r2 threshold, assuming exp has not been standardized


# use different number of snps for the loop
nsnp_spec <- results %>% 
  pull(snpnum_spec) %>% 
  unique()
nsnp_spec


# compute R2
for(i in 1:length(nsnp_spec)){ # loop through different cojo scenarios
  
  ## snplist at each cojo scenario
  snplist <- results %>% 
    filter(snpnum_spec==nsnp_spec[i]) %>% 
    pull(SNP)
  
  ## index of the selected snps in snp-exp dataset 
  select <- which(snp.exp$rsid %in% snplist)
  
  
  # compute R2
  #----------------------------
  
  # compute R2 assuming exposure has been standardized
  R2_sd[i] <- (sum(2*(bx[select]%*%solve(chol(rho[select, select])))^2*maf[select]*(1-maf[select])))*100
  
  # compute R2 not assuming exposure has been standardized
  ## n for snp-haptoglobin
  parts <- min(snp.exp$n[select])
  R2_nsd[i] <- (sum(((bx[select]/bxse[select])%*%solve(chol(rho[select, select])))^2)/parts)*100
  
  print(paste0("nsnp_spec=",nsnp_spec[i]," is done"))
  
}


# organize the results for R2
cojo.R2 <- data.frame(nsnp_spec[1:length(R2_sd)],R2_sd, R2_nsd)
colnames(cojo.R2) <- c("snpnum_spec","R2sd_per","R2nsd_per")


nsnp <- results %>% 
  dplyr::select(snpnum_spec,snpnum) %>% 
  unique() %>% 
  mutate(gwas_spec=if_else(snpnum==5,1,0)) # indicator of COJO analysis using gwas p value as threshold
nsnp


cojo.R2 <- nsnp %>% 
  left_join(cojo.R2,by="snpnum_spec")
colnames(cojo.R2) <- c("snpnum_spec","snpnum","gwas_spec","R2sd_per","R2nsd_per")

cojo.R2


# rename the objects
cojo0.1.results <- results
cojo0.1.snplist <- cojo.snplist
cojo0.1.R2 <- cojo.R2


# load the results container 
load("data/haptoglobin/rdata_haptoglobin_R2_updated.RData")


# update the results
save(snp.exp,
     prune.snplist,
     prune.R2,
     pca.snplist,
     pca.R2,
     cojo0.9.results,
     cojo0.9.snplist,
     cojo0.9.R2,
     cojo0.1.results,
     cojo0.1.snplist,
     cojo0.1.R2,
     file = "data/haptoglobin/rdata_haptoglobin_R2_updated.RData")



#
# REFINED Pruning approach to compute R2 (refinement in r2 threshold, from 0.05 to 0.15)
#
#===================================================================================

# load in relevant libraries
rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(forcats)
library(data.table)


# load in the main dataset
load("data/haptoglobin/rdata_phenotypes_haptoglobin_clean.RData")

# correlation matrix
rho <- as.matrix(ldmatrix[["ldmatrix.all"]])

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


# snp list, used to collect snp list using different pruning threshold
prune.snplist <- snp.exp %>% 
  dplyr::select(rsid)


nsnp <- NULL # set up a container to collect number of snps at each r2 threshold
R2_sd <- NULL # set up a container to collect R2 at each r2 threshold, assuming exp has been standardized
R2_nsd <- NULL # set up a container to collect R2 at each r2 threshold, assuming exp has not been standardized


# pruning SNPs based on r2
# array of r2 threshold
r2.thres <- seq(0.05,0.15,by=0.01)

set.seed(496)         # for reproducibility

for(i in 1:length(r2.thres)) {  # iterate through an array of r2 thresholds
  
  thres = sqrt(r2.thres[i])
  omit = NULL            # index of variants to be omitted
  rho.upper = rho        # correlation matrix
  rho.upper[lower.tri(rho, diag=TRUE)] <- 0 # only consider upper triangle of correlations (by setting the elements in the lower triangle to be zero)
  j=1                   # set counter to 1
  
  while (max(abs(rho.upper), na.rm=TRUE) > thres) {
    
    row.index = which.max(apply(abs(rho.upper), 1, max, na.rm=TRUE))
    col.index = which.max(apply(abs(rho.upper), 2, max, na.rm=TRUE))
    # find the highest correlation value
    
    if(zscore[row.index]!=zscore[col.index]){
      omit[j] = ifelse(zscore[row.index]<zscore[col.index],
                       row.index,
                       col.index)
    }else{
      omit[j] = ifelse(rbinom(1, 1, 0.5)==1,
                       row.index,
                       col.index)
    }
    # select the row or column, with a smaller z score (= a larger p value) to be omitted, 
    # add this to the list of omitted variants
    
    rho.upper[omit[j],] <- 0 # set the correlations in this row to zero
    rho.upper[,omit[j]] <- 0 # set the correlations in this column to zero
    # (to avoid selecting the same variant again)
    j=j+1                # increment the counter
    
  }  # stop when no more pairwise correlations exceed threshold
  
  
  # organize snp list
  #----------------------------
  
  # obtain the iv snp list after the pruning process
  snplist <- snp.exp$rsid[-omit]
  
  # append the iv snp list for each ld matrix    
  prune.snplist <- prune.snplist %>% 
    mutate(list=if_else(rsid %in% snplist,1,0))
  colnames(prune.snplist)[colnames(prune.snplist)=="list"] <- paste0("r2_",r2.thres[i])
  
  
  # compute R2
  #----------------------------
  
  # calculate the number of snps
  nsnp[i] <- length(bx[-omit])
  
  # compute R2 assuming exposure has been standardized
  R2_sd[i] <- (sum(2*(bx[-omit]%*%solve(chol(rho[-omit, -omit])))^2*maf[-omit]*(1-maf[-omit])))*100
  
  # compute R2 not assuming exposure has been standardized
  ## n for snp-haptoglobin
  parts <- min(snp.exp$n[-omit])
  R2_nsd[i] <- (sum(((bx[-omit]/bxse[-omit])%*%solve(chol(rho[-omit, -omit])))^2)/parts)*100
  
  print(paste0("r2=",r2.thres[i]," is done"))
  
} # end of loop

# note I have tried threshold = 0.80 and above
# at threshold of 0.8, nsnps = 212 after pruning
# R2 could not be computed, and I got the following error message:
# "Error in chol.default(rho[-omit, -omit]) :
#   the leading minor of order 107 is not positive definite"


# organize the results for snplist
prune.snplist <- snp.exp %>% 
  dplyr::select(rsid,
                bx=beta,
                bxse=se,
                p) %>%
  left_join(prune.snplist,by="rsid")

head(prune.snplist)


# organize the results for R2
prune.R2 <- data.frame(r2.thres,nsnp,R2_sd,R2_nsd)
colnames(prune.R2) <- c("r2_thres","nsnp","R2sd_per","R2nsd_per")
prune.R2



# rename objects
prune2.snplist <- prune.snplist
prune2.R2 <- prune.R2


# load the results container 
load("data/haptoglobin/rdata_haptoglobin_R2_updated.RData")


# update the results
save(snp.exp,
     prune.snplist,
     prune.R2,
     prune2.snplist,
     prune2.R2,
     pca.snplist,
     pca.R2,
     cojo0.9.results,
     cojo0.9.snplist,
     cojo0.9.R2,
     cojo0.1.results,
     cojo0.1.snplist,
     cojo0.1.R2,
     file = "data/haptoglobin/rdata_haptoglobin_R2_updated.RData")



#
# REFINED PCA approach to compute R2 (99% of variation is used to set PC numbers)
#
# R2 for PCA analysis
# pruning out highly correlated SNPs, threshold: 95%
#
#==================================================================================


rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(data.table)
library(MendelianRandomization)
source("script/function_mr_pc.R") # function to compute PC, PC-exposure estimate and se
# source("script/function_R_sq_az.R") # function to compute R square


# load in the dataset
load("data/haptoglobin/rdata_phenotypes_haptoglobin_clean.RData")

# correlation matrix
rho <- as.matrix(ldmatrix[["ldmatrix.all"]])

# snp-haptoglobin effect estimate
bx <- snp.exp %>% pull(beta)

# snp-haptoglobin se
bxse <- snp.exp %>% pull(se)

# n for snp-exp
nx <- snp.exp %>% pull(n)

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
  omit[j] = ifelse(rbinom(1, 1, 0.5)==1, 
                   which.max(apply(abs(rho.upper), 1, max, na.rm=TRUE)), 
                   which.max(apply(abs(rho.upper), 2, max, na.rm=TRUE)))
  # find the highest correlation value
  # select either the row or column at random
  # add this to the list of omitted variants
  rho.upper[omit[j],] <- 0 # set the correlations in this row to zero
  rho.upper[,omit[j]] <- 0 # set the correlations in this column to zero
  # (to avoid selecting the same variant again)
  j=j+1                # increment the counter 
}  # stop when no more pairwise correlations exceed threshold


# organize the snplist used as input for the PCA analysis
pca.snplist <- snp.exp %>% 
  dplyr::select(rsid,
                bx=beta,
                bxse=se,
                p) %>% 
  mutate(pca=if_else(rsid %in% snplist[-omit],1,0))

table(pca.snplist$pca)


# compute PCs
#-------------------------------------------

pca <- mr_pc(mr_input(bx=bx[-omit],
                      bxse=bxse[-omit],
                      correlation=rho[-omit, -omit]),
             nx=min(nx[-omit]),
             thre=0.99)
str(pca)


# compute R2 with different number of PCs
#----------------------------------------------------

# number of pcs
pc.num <- length(pca$pc.beta)


# container to loop through PCs, starting from 1, with 1 increment
m <- c(2:pc.num)


npc <- NULL # set up a container to collect number of PCs
R2 <- NULL # set up a container to collect R2 for each number of PCs
ldvar <- NULL # set up a container to collect variance of ld matrix explained by PCs


for(i in 1:length(m)) {  # iterate through the container
  
  ## collect number of PCs
  npc[i] <- m[i]
  
  
  # run pc analysis by directly specifying different number of PCs 
  temp <- mr_pc(mr_input(bx=bx[-omit],
                         bxse=bxse[-omit],
                         correlation=rho[-omit, -omit]),
                nx=min(nx[-omit]),
                r=m[i])
  
  ## run pc analysis by directly specifying different number of PCs  
  R2[i] <- temp$pc.rsq
  
  ## variance of ld matrix explained by PCs
  ldvar[i] <- temp$pc.ldvar
  
  print(paste0("npc=",npc[i]," is done"))
  
}


# organize the results for R2
snpnum.input <- length(pca.snplist %>% 
                         filter(pca==1) %>% 
                         pull(pca))

pca.R2 <- data.frame(snpnum.input,npc,ldvar,R2)
colnames(pca.R2) <- c("nsnp","nPCs","ldvar_per","R2_per")

pca.R2


# rename the objects
pca0.99.R2 <- pca.R2
pca0.99.snplist <- pca.snplist



# load the results container 
load("data/haptoglobin/rdata_haptoglobin_R2_updated.RData")


# update the results
save(snp.exp,
     prune.snplist,
     prune.R2,
     prune2.snplist,
     prune2.R2,
     pca.snplist,
     pca.R2,
     pca0.99.snplist,
     pca0.99.R2,
     cojo0.9.results,
     cojo0.9.snplist,
     cojo0.9.R2,
     cojo0.1.results,
     cojo0.1.snplist,
     cojo0.1.R2,
     file = "data/haptoglobin/rdata_haptoglobin_R2_updated.RData")




#===============================================================================
#
# organization of the results 
#
#===============================================================================



rm(list=ls())
setwd("/home/az452/rds/hpc-work/cisMR_iv")
library(tidyr)
library(dplyr)
library(data.table)


# load the results container 
load("data/haptoglobin/rdata_haptoglobin_R2_updated.RData")


# check snplist for the pruning approach
head(prune.snplist)

snplist.prune <- prune.snplist %>% 
  mutate(logp=-log10(p)) %>% 
  dplyr::select(rsid,bx,bxse,p,logp,r2_0,r2_0.05,r2_0.1) %>% 
  filter(r2_0.1==1) %>% 
  arrange(desc(r2_0),desc(r2_0.05))



# check snplist for cojo colinear=0.1
snplist.cojo <- cojo0.1.snplist %>% 
  dplyr::select(rsid,cojosnp_5) %>%
  filter(cojosnp_5==1)


snplist.comb <- snplist.prune %>% 
  left_join(snplist.cojo,by="rsid")


# colinear =0.1
cojo0.1 <- cojo0.1.results %>% 
  filter(snpnum==5) %>% 
  dplyr::select(SNP,bp,refA,b,se,p,bJ,bJ_se,pJ)

cojo0.1


# colinear =0.9
cojo0.9 <- cojo0.9.results %>% 
  filter(snpnum==5) %>% 
  dplyr::select(SNP,bp,refA,b,se,p,bJ,bJ_se,pJ)

cojo0.9




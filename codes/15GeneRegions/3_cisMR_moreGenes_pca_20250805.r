

#===============================================================================
#
# PCA approach to compute R2 (restricting to SNPs with P<0.001))
#
# R2 for PCA analysis
# pruning out highly correlated SNPs, threshold: 95%
#
#===============================================================================


rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
source("script/function_pcinstruments.R")



# link slurm task ids with gene list
#-------------------------------------------------------------------------------

# slurm task id
task_id <- as.numeric(Sys.getenv("SLURM_ARRAY_TASK_ID", unset=1))

# gene list
gene_list <- c("IL2RA", "GRPEL1", "FGG", "SDF2", "CFB", "POFUT1", "C1S", "PLOD2", "CRP", "SAA1", "IL17RA", "GGH", "F2", "GDF15", "LGALS3BP", "SMOC1", "AP2A2","VWA2")

# load in the summary data and ld data
filename <- paste0("data/pQTLs_examples/", gene_list[task_id], ".RData")
load(filename)

# check
# load("data/pQTLs_examples/IL2RA.RData")

head(summary.harm)
ld[1:5,1:5]


# # this section for testing purpose-----------------------------------------------
# summary.harm <- summary.harm[1:2000,]
# dim(summary.harm)
# 
# ld <- ld[1:2000,1:2000]
# dim(ld)
# # this section for testing purpose-----------------------------------------------


# check and remove SNPs with missing correlation in ld matrix
#-------------------------------------------------------------------------------

## make all non-nan elements 1, easier to identify rows and columns with entire nans
ld_ck <- as.matrix(ld)
ld_ck[!is.nan(ld_ck)] <- 1

## row sum, rows with entire nan will be zero 
ld_ck.row <- rowSums(ld_ck, na.rm = TRUE)

## column rum, columns with entire nan will be zero
ld_ck.col <- colSums(ld_ck, na.rm = TRUE)

## when the row index = column index
row.ind <- which(ld_ck.row==0)
col.ind <- which(ld_ck.col==0)

if(length(row.ind) != 0) {
  omit <- row.ind
} else {
  omit <- NULL
}


## update the input data
if(length(omit)!=0) {
  summary.harm <- summary.harm[-omit,]
  ld <- ld[-omit,-omit]
}



# organize the snp list for PCA analysis
#-------------------------------------------------------------------------------
pca.snplist <- data.frame(gene = summary.harm$gene,
                          snpid = summary.harm$snpid,
                          rsid = summary.harm$rsid,
                          bx = summary.harm$b,
                          bxse = summary.harm$se,
                          p = summary.harm$p)
dim(pca.snplist)
head(pca.snplist)



# restrict to SNPs with p values < 0.001
#-------------------------------------------------------------------------------

# restriction on summary stats
summary.harm <- summary.harm[summary.harm$p<0.001,]

# restriction on ld matrix
snplist <- summary.harm$snpid
ld <- ld[snplist,snplist]

# check
table((summary.harm$snpid)==rownames(ld))


# prune out highly correlated SNPs (r2<0.95) before doing the PCA analysis
#-------------------------------------------------------------------------------

# set.seed(496)
# thres = sqrt(0.95)    # threshold set to r2>0.95
# rho <- as.matrix(ld)

# index of the snps being removed in the pruning step
# omit <- rho_pca(rho, thres)

set.seed(496)
thres = sqrt(0.95)    # threshold set to r2>0.95
omit = NULL           # set up list of variants to be omitted
rho <- as.matrix(ld)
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




# update the input data
#------------------------
summary.harm <- summary.harm[-omit,]
ld <- ld[-omit,-omit]
snplist <- snplist[-omit]

# check
table((summary.harm$snpid)==rownames(ld))
table((summary.harm$snpid)==snplist)


# update the PCA snplist
#-------------------------------------------------------------------------------
pca.snplist$pca <- ifelse(pca.snplist$snpid %in% snplist, 1, 0)

table(pca.snplist$pca)  



# data preparation for pca analysis
#-------------------------------------------------------------------------------

# correlation matrix
rho <- as.matrix(ld)

dim(rho)
rho[1:5,1:5]
str(rho)

# beta for snp-exp
bx <- summary.harm$b

length(bx)
head(bx)

# se for snp-exp
bxse <- summary.harm$se

length(bxse)
head(bxse)

# sample size for each snp
n <- summary.harm$n

length(n)
head(n)


# initial setup
npc <- NULL
R2 <- NULL
ldvar.spec <- NULL
ldvar.obs <- NULL

ldvarSet <- c(seq(0.90,0.98,by=0.01),seq(0.990,0.999,by=0.001) ) ## specify variance explained
set.seed(496)         # for reproducibility
for(i in 1:length(ldvarSet)) {  # iterate through an array of ld variance explained by PCs
  
  # compute PCs
  #---------------------------------------------------------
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
    ldvar.spec[i] <- ldvarSet[i]*100
    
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
                         filter(pca==1) %>% 
                         pull(pca))

## data for R2
pca.R2 <- data.frame(gene = rep(summary.harm$gene[1], length=length(R2)),
                     snpnum.input,
                     ldvar.spec,
                     npc,
                     ldvar.obs,
                     R2)

colnames(pca.R2) <- c("gene","nsnp","ldvar_spec","nPCs","ldvar_obs","R2_per")

pca.R2


# write out results
filename1 <- paste0("data/pQTLs_examples/",gene_list[task_id],"_pca_results_20250805.RData")
save(gene.meta,
     pca.snplist,
     pca.R2,
     file = filename1)

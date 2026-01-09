
# Outlines of the script:
#
# 1) Standardize genotyping data (facilitate the computation of exposure)
#    - Load main haptoglobin dataset
#    - Subset genotype columns and restrict to participants with complete SNP data
#    - Randomly sample 20,000 individuals
#    - Standardize SNP genotypes (mean 0, SD 1)
#    - Save standardized genotypes (genotype) and raw genotypes (genotype.raw) for simulation
#
# 2) Simulate exposure data for 2 causal SNPs
#    - Load simulation dataset with standardized genotypes
#    - Randomly select one causal SNP (csnp1)
#    - Identify a second SNP (csnp2) with covariance closest to zero with csnp1 (approximately independent)
#    - Define a data-generating model where:
#        * csnp1 explains 25% of exposure variance
#        * csnp2 explains 15% of exposure variance
#        * residual error explains 60% of exposure variance
#    - Simulate exposure data for nsim replicates and store in exp2snp
#
# 3) Simulate outcome data
#    - Load simulation dataset
#    - Extract standardized genotype for pleiotropic causal SNP rs140535806
#    - Define a data-generating model where this SNP explains 5% of outcome variance
#    - Simulate outcome data for nsim replicates and store in out2snp
#
# 4) Generate snp-exp summary stats for 2 causal SNPs
#    - Load simulation dataset with exp2snp and genotype
#    - For each replicate, regress exposure on each SNP (univariate models)
#    - Extract beta, SE, p-value, and sample size (n) for each SNP
#    - Store SNP–exposure summary statistics across replicates in exp2snp.sum
#
# 5) Generate snp-outcome summary stats for 2 causal SNPs
#    - Load simulation dataset with out2snp and genotype
#    - For each replicate, regress outcome on each SNP (univariate models)
#    - Extract beta, SE, p-value, and sample size (n) for each SNP
#    - Store SNP–outcome summary statistics across replicates in out2snp.sum
#
# 6) Add snp meta data to the summary results
#    - Load original haptoglobin dataset and extract SNP metadata (chr, position, alleles)
#    - Compute effect allele frequency (EAF) and minor allele frequency (MAF) from genotype.raw
#    - Merge frequency information into SNP metadata to create snp.meta
#    - Attach snp.meta (including EAF and MAF) to exp2snp.sum and out2snp.sum
#
# 7) Compute LD correlation matrix
#    - Load simulation dataset with genotype and snp.meta
#    - Create SNP list and sample list files for PLINK
#    - Use PLINK to compute LD (r²) matrix for the simulation SNP set
#    - Read LD matrix into R and label rows/columns with rsid.EA.NEA annotations
#    - Save updated simulation objects: genotype, genotype.raw, exp2snp, exp2snp.sum,
#      out2snp, out2snp.sum, snp.meta, and ldmatrix
#
#---------------------------------------------------------------------------------------------------------



#
# 1) Standardize genotyping data (facilitate the computation of exposure)
#
#-------------------------------------------------------------------------------

# load in relevant libraries
rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(forcats)
library(data.table)


# load in the main dataset
load("data/haptoglobin/rdata_haptoglobin_20241009.RData")


# subset the genotyping data
genotype0 <- dat[,c(1,49:1668)]


# restrict to participants with complete data on snp
genotype0a <- genotype0[complete.cases(genotype0),]


# randomly select 20k sample
set.seed(8)
genotype0b <- genotype0a %>%
  sample_n(20000,replace = F)


# standardize the genotyping data
genotype0c <- as.data.frame(apply(genotype0b[,-1], 2, function(x) (x-mean(x,na.rm=T))/sd(x,na.rm=T)))

summary(genotype0c[,1:20])


# add the participant id
genotype <- cbind(genotype0b[,1],genotype0c)


# rename object
## organize the raw genotyping data (i.e. not standardized genotyping data)
genotype.raw <- genotype0b ## not standardized genotyping data


# save the simulation dataset
save(genotype,
     genotype.raw,
     file="data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_20251117.RData")


#
# 2) Simulate exposure data for 2 causal SNPs
#
#-------------------------------------------------------------------------------

# load in the library
rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(forcats)
library(data.table)
library(foreach)


# function for simulating exposure data with 2 causal variants
#-------------------------------------------------------------
simExp2 <- function(rep_num,    # repetition number
                    csnp,       # causal SNPs (vector of length 2: c(csnp1, csnp2))
                    g           # genotyping data (standardized)
) {
  
  # exp = beta*z + ex
  
  # current state of random number generating function
  rng.state <- .Random.seed
  
  # simulate error term, ex from a normal distribution:
  #---------
  n <- nrow(g)
  ex.m <- 0              # mean
  ex.var <- 0.6          # variance explained by error
  ex <- rnorm(n = n, mean = ex.m, sd = sqrt(ex.var))
  
  ## checking ex data (optional)
  # length(ex); var(ex); mean(ex)
  
  # simulate exposure, exp:
  #------------------------
  # positions of the causal snps, in the SAME ORDER as 'csnp'
  csnp.pos <- match(csnp, colnames(g))
  csnp.pos
  
  # vector of beta for all variants
  # We want:
  #  - csnp1 explains 25% of var(exp)  => beta1^2 = 0.25  => beta1 = 0.5
  #  - csnp2 explains 15% of var(exp)  => beta2^2 = 0.15  => beta2 = sqrt(0.15)
  # assuming g is standardized and csnp1, csnp2 are (approximately) independent
  beta <- rep(0, length(colnames(g)))
  beta[csnp.pos] <- c(sqrt(0.25), sqrt(0.15))   # i.e. c(0.5, sqrt(0.15))
  
  # quick checks (optional)
  # length(beta)
  # beta[csnp.pos]
  # beta[beta != 0]
  
  # compute exp
  zb <- as.matrix(g) %*% beta
  dim(zb)
  
  exp <- as.vector(zb + ex)
  length(exp)
  head(exp)
  
  ## checking exp data (optional)
  # mean(exp)
  # var(exp)
  
  # add repetition number
  rep.num <- rep(rep_num, length(exp))
  
  # combine exposure and repetition number
  exp <- data.frame(rep_num = rep.num,
                    exp     = exp)
  
  # add state of rng to the exposure data
  attr(exp, "seed") <- .Random.seed
  
  # return exp
  return(exp)
}


# load in the dataset
load("data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_20251117.RData")


# randomly select the first causal variant
# - use all SNP columns except the first (e.g. ID)
# - set a seed for reproducibility
# - sample one SNP name as csnp1

set.seed(8)
csnp1 <- colnames(genotype[,-1]) %>% 
  sample(size = 1)
csnp1
# [1] "rs8046891"


# select the 2nd causal variant, being independent of csnp1
# - extract genotype matrix without the first column
# - compute covariance between each SNP and csnp1 (here rs8046891)
# - create a data frame with rsid and covariance, plus absolute covariance
# - choose the SNP whose absolute covariance is closest to 0 as csnp2

g <- genotype[,-1]
dim(g)

cov  <- sapply(g, function(x) cov(x, g[,"rs8046891"]))
rsid <- colnames(g)

cov1 <- data.frame(rsid = rsid, cov = cov) %>% 
  mutate(cov_ab = abs(cov))

cov1 %>% 
  slice_min(cov_ab, n = 1, with_ties = FALSE)

csnp2 <- cov1 %>% 
  slice_min(cov_ab, n = 1, with_ties = FALSE) %>% 
  pull(rsid)

csnp2
# "rs140535806"

# vector of beta for all variants, z -> x
csnp <- c(csnp1,csnp2)


# simulate exposure with 2 causal SNPs
#-----------------------------------------
set.seed(100)
# number of simulations
nsim <- 100
# simulate exposure with 1 causal SNP
exp2snp <- foreach(i = 1:nsim) %do% {
  
  ## simulate exposure
  dat<- simExp2(rep_num = i,
                csnp = csnp,
                g=genotype[,-1])
  
  ## print out the progress
  print(paste0("rep_num=",i," is done!"))
  
  return(dat)
  
}


# save the simulation dataset
save(genotype,
     genotype.raw,
     exp2snp,
     file="data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_20251117.RData")



#
# 3) Simulate outcome data
#
#=================================================================


# load in the library
rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(forcats)
library(data.table)
library(foreach)

# load data
load("data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_20251117.RData")


# extract standardized genetic data for pleiotropic causal SNP rs140535806
g <- genotype %>% 
  pull(rs140535806)

# set parameters
beta   <- sqrt(0.05)   # genetic effect
ey.m   <- 0            # error mean
ey.var <- 0.95         # error variance
n      <- length(g)    # number of individuals

# set seed for reproducibility
set.seed(100)

# prepare list to store results
n_reps <- 100
out2snp <- vector("list", n_reps)

# run 100 replicates
for (i in seq_len(n_reps)) {
  
  # simulate error term for this replicate
  ey <- rnorm(n = n, mean = ey.m, sd = sqrt(ey.var))
  
  # compute outcome
  out <- beta * g + ey
  
  # store results for this replicate
  out2snp[[i]] <- data.frame(
    rep_num = i,
    out     = out
  )
}



# save the data
save(genotype,
     genotype.raw,
     exp2snp,
     out2snp,
     file="data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_20251117.RData")



#
# 4) Generate snp-exp summary stats for 2 causal SNPs
#
#-------------------------------------------------------------------------------

# load in the library
rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(forcats)
library(data.table)
library(foreach)


# function to obtain snp-exposure association estimates
summaryStats <- function(rep_num,    # repetition number
                         exp,        # exposure data
                         g           # standardized genotyping data
) {
  
  # combine genotyping data + exp 
  dat <- data.frame(g,exp)
  
  head(dat[,c(1:5,1619:1621)])
  dim(dat)
  
  # snplist
  snp <- colnames(g)
  
  # regression analysis for snp-exposure association
  for (j in 1:length(snp)) { # loop through SNPs
    
    # specify the model
    model <- as.formula(paste("exp","~",snp[j]))
    
    #  fit the model
    fit <- dat %>% 
      lm(formula=model)
    
    # create a temporary data container
    temp <- data.frame(rep_num=rep_num,
                       rsid=snp[j],
                       n=length(fit$residuals),
                       beta=summary(fit)$coefficients[snp[j], "Estimate"],
                       se=summary(fit)$coefficients[snp[j], "Std. Error"],
                       p=summary(fit)$coefficients[snp[j], "Pr(>|t|)"])
    
    # bind the temporary data frame to the output data frame
    if(j==1){
      results <- temp
    }else{
      results <- rbind(results,temp)
    }
    
  }
  
  return(results)
}


# load in the dataset
load("data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_20251117.RData")


# obtain snp-exposure association estimates
#---------------------------------------------------

## iterate through the repetition of exposure datasets
summary2snp <- foreach(i = 1:length(exp2snp)) %do% {
  
  ## obtain snp-exp association
  results <- summaryStats(rep_num= i,
                          g=genotype[,-1],  # generate summary stats using standardized genotyping data
                          exp=exp2snp[[i]]$exp)
  
  ## print out the progress
  print(paste0("rep_num=",i," is done!"))
  
  return(results)
  
}



# save the dataset
save(genotype,
     genotype.raw,
     exp2snp,
     out2snp,
     exp2snp.sum,
     file="data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_20251117.RData")




#
# 5) Generate snp-outcome summary stats for 2 causal SNPs
#
#-------------------------------------------------------------------------------

# load in the library
rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(forcats)
library(data.table)
library(foreach)

# function to obtain snp-trait association estimates
summaryStats <- function(rep_num,    # repetition number
                         trait,      # trait data
                         g           # standardized genotyping data
) {
  
  # combine genotyping data + trait 
  dat <- data.frame(g, trait)
  
  head(dat[, c(1:5, 1619:1621)])
  dim(dat)
  
  # snplist
  snp <- colnames(g)
  
  # regression analysis for snp-trait association
  for (j in 1:length(snp)) { # loop through SNPs
    
    # specify the model
    model <- as.formula(paste("trait", "~", snp[j]))
    
    # fit the model
    fit <- dat %>% 
      lm(formula = model)
    
    # create a temporary data container
    temp <- data.frame(rep_num = rep_num,
                       rsid    = snp[j],
                       n       = length(fit$residuals),
                       beta    = summary(fit)$coefficients[snp[j], "Estimate"],
                       se      = summary(fit)$coefficients[snp[j], "Std. Error"],
                       p       = summary(fit)$coefficients[snp[j], "Pr(>|t|)"])
    
    # bind the temporary data frame to the output data frame
    if (j == 1) {
      results <- temp
    } else {
      results <- rbind(results, temp)
    }
    
  }
  
  return(results)
}


# load in the dataset
load("data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_20251117.RData")


# obtain snp-exposure association estimates
#---------------------------------------------------

## iterate through the repetition of exposure datasets
out2snp.sum <- foreach(i = 1:length(out2snp)) %do% {
  
  ## obtain snp-exp association
  results <- summaryStats(rep_num= i,
                          g=genotype[,-1],  # generate summary stats using standardized genotyping data
                          trait=out2snp[[i]]$out)
  
  ## print out the progress
  print(paste0("rep_num=",i," is done!"))
  
  return(results)
  
}


# save the dataset
save(genotype,
     genotype.raw,
     exp2snp,
     exp2snp.sum,
     out2snp,
     out2snp.sum,
     file="data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_20251117.RData")




#
# 6) Add snp meta data to the summary results
#
#-------------------------------------------------------------------------------

rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(forcats)
library(data.table)


# load in the genotyping dataset
load("data/haptoglobin/rdata_haptoglobin_20241009.RData")

# only keep the meta data
rm(list = setdiff(ls(),"coding"))

# snp meta data
snp.meta <- coding[["snp"]]


# load in the simulated data
load("data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_20251117.RData")


# compute effect allele frequency and minor allele frequency
eaf <- genotype.raw[,-1] %>% 
  apply(2,function(x) sum(x, na.rm=T)/(2*dim(genotype.raw)[1]))

length(eaf)
summary(eaf)
hist(eaf)

rsid <- colnames(genotype.raw[,-1])
length(rsid)
head(rsid)

freq <- data.frame(rsid,eaf) %>% 
  mutate(maf=if_else(eaf>=0.5,1-eaf,eaf)) # minor allele frequency

hist(freq$maf)
dim(freq)
head(freq)
summary(freq)


# add freq to snp.meta data
snp.meta1 <- snp.meta %>%
  left_join(freq,by="rsid") %>% 
  dplyr::select(rsid,chr,grch37,ea,nea,eaf,maf)
head(snp.meta1)


# add snp meta data to the snp-exposure summary data
exp2snp.sum1 <- lapply(exp2snp.sum, function(x)  x %>%
                            left_join(snp.meta1,by="rsid") %>% 
                            dplyr::select(rsid,chr,grch37,ea,nea,eaf,maf,n,beta,se,p))

head(exp2snp.sum1[[1]])

# add snp meta data to the snp-exposure summary data
out2snp.sum1 <- lapply(out2snp.sum, function(x)  x %>%
                        left_join(snp.meta1,by="rsid") %>% 
                        dplyr::select(rsid,chr,grch37,ea,nea,eaf,maf,n,beta,se,p))

head(out2snp.sum1[[1]])

# rename the objects
snp.meta <- snp.meta1
exp2snp.sum <- exp2snp.sum1
out2snp.sum <- out2snp.sum1


# save the dataset
save(genotype,
     genotype.raw,
     exp2snp,
     exp2snp.sum,
     out2snp,
     out2snp.sum,
     snp.meta,
     file="data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_20251117.RData")



#
# 7) Compute LD correlation matrix
#
#-------------------------------------------------------------------------------


# prepare input files to compute LD matrix in plink
#------------------------------------------------------

# load in relevant libraries
rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(forcats)
library(data.table)


# load in the simulation dataset
load("data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_20251117.RData")


# sample list
sample.list <- genotype[,1]
head(sample.list)


# snp list
snp.list <- as.data.frame(colnames(genotype[,-1]))
colnames(snp.list) <- "rsid"
head(snp.list)


# output snp list file
write.table(snp.list,
            "data/simulation/txt_snplist_in_haptoglobin_simulation.txt",
            quote = F,
            sep = "\t",
            row.names = F,
            col.names = F)

# output sample list file
write.table(sample.list,
            "data/simulation/txt_samplelist_simulation.txt",
            quote = F,
            sep = "\t",
            row.names = F,
            col.names = F)


# in the terminal, create LD matrix
#-----------------------------------------

# load plink 1.9
module load plink-1.9-gcc-5.4.0-sm3ojoi

# ld matrix for the simulation
plink --bfile ~/rds/hpc-work/cisMR_iv/data/haptoglobin/snps_in_haptoglobin \
--extract ~/rds/hpc-work/cisMR_iv/data/simulation/txt_snplist_in_haptoglobin_simulation.txt \
--keep-fam ~/rds/hpc-work/cisMR_iv/data/simulation/txt_samplelist_simulation.txt \
--keep-allele-order \
--r square \
--out ~/rds/hpc-work/cisMR_iv/data/simulation/ldmatrix_snps_in_haptoglobin_simulation_updated



# in R, annotate LD matirx
#---------------------------------------

# load in relevant libraries
rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(forcats)
library(data.table)


# load in the simulation dataset
load("data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_20251117.RData")


# load in the ld matrix
ldmatrix <- fread("data/simulation/ldmatrix_snps_in_haptoglobin_simulation_updated.ld",
                  header = F,
                  sep = "\t")

ldmatrix[1:10,1:10]


# snp coding in ld matrix
snp.label <- snp.meta %>%
  mutate(annotation=paste0(rsid,".",ea,".",nea)) %>%
  pull(annotation)


# add snp meta data to the ld matrix
colnames(ldmatrix) <- snp.label
rownames(ldmatrix) <- snp.label


# update the simulation dataset
save(genotype,
     genotype.raw,
     exp2snp,
     exp2snp.sum,
     out2snp,
     out2snp.sum,
     snp.meta,
     ldmatrix,
     file="data/simulation/rdata_haptoglobin_simulation_2csnpPleiotropy_20251117.RData")


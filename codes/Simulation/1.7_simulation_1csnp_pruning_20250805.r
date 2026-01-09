


# Outlines of the script:
#
# 0) organize genetic data for the analysis
#
# 1) Standardize genotyping data (facilitate the computation of exposure)
#
# 2) Simulate exposure data for 1 causal SNP
#
# 3) Generate snp-exp summary stats for causal SNPs
#
# 4) Add snp meta data to the summary results
#
# 5) Compute LD correlation matrix
#
# 6) pruning approach for variant selection
#
# 7) cojo approach for variant selection
#
# 8) PCA approach for variant selection
#
# 9) Susie approach for variant selection
#
# 10) true R2 explained by the causal SNP
#
# 11) true variance explained by the causal SNP (summary data from univariate analysis)
#
# 12) pruning approach (with added adjusted R2) for variant selection
#
# 13) collate results + plot the graph
#
#-------------------------------------------------------------------------------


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
dim(genotype0)
# [1] 367470   1621

# genotype0 <- snp.dat

# restrict to participants with complete data on snp
genotype0a <- genotype0[complete.cases(genotype0),]
dim(genotype0a)
# [1] 93878  1621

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
dim(genotype.raw)

head(genotype.raw[,1:20])



# save the simulation dataset
save(genotype,
     genotype.raw,
     file="data/simulation/rdata_haptoglobin_simulation_1csnp_20250709.RData")


#
# 2) Simulate exposure data for 1 causal SNP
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


# function for simulating exposure data with 1 causal variant
#-------------------------------------------------------------
simExp1 <- function(rep_num,    # repetition number
                    csnp,       # causal SNP
                    g           # genotyping data (standardized)
) {
  
  # exp = beta*z + ex
  
  # current state of random number generating function
  rng.state <- .Random.seed
  
  # simulate error term, ex from a normal distribution:
  #---------
  n <- nrow(g)
  ex.m <- 0 # mean
  ex.var <- 0.6 # variance
  ex <- rnorm(n = n, mean = ex.m, sd = sqrt(ex.var))
  
  ## checking ex data
  length(ex)
  var(ex)
  mean(ex)
  
  # simulate exposure, exp:
  #------
  # position of the causal snp
  csnp.pos <- which(colnames(g) == csnp)
  csnp.pos
  
  # vector of beta for all variants
  csnp.beta <- sqrt(0.4)
  beta <- rep(0,length(colnames(g)))
  beta[csnp.pos] <- csnp.beta
  
  length(beta)
  beta[csnp.pos]
  beta[beta!=0]
  
  # compute exp
  zb <- as.matrix(g) %*% beta
  dim(zb)
  
  exp <- as.vector(zb + ex)
  length(exp)
  head(exp)
  
  ## checking exp data
  mean(exp)
  var(exp)
  
  # add repetition number
  rep.num <- rep(rep_num,length(exp))
  
  # combine exposure and repetition number
  exp <- data.frame(rep_num=rep.num,
                    exp=exp)
  
  # add state of rng to the exposure data
  attr(exp, "seed") <- .Random.seed
  
  # return exp
  return(exp)
  
}



# load in the dataset
load("data/simulation/rdata_haptoglobin_simulation_1csnp_20250709.RData")


# randomly select a causal variant
#-------------------------------------
set.seed(8)
csnp <- colnames(genotype[,-1]) %>% 
  sample(size = 1)
csnp

# [1] "rs8046891"


# simulate exposure with 1 causal SNP
#----------------------------------
set.seed(100)
# number of simulations
nsim <- 100
# simulate exposure with 1 causal SNP
exp1snp <- foreach(i = 1:nsim) %do% {
  
  ## simulate exposure
  results<- simExp1(rep_num = i,
                    csnp = csnp,
                    g=genotype[,-1])
  ## print out the progress
  print(paste0("rep_num=",i," is done!"))
  
  return(results)
  
}


# save the simulation dataset
save(genotype,
     genotype.raw,
     exp1snp,
     file="data/simulation/rdata_haptoglobin_simulation_1csnp_20250709.RData")




#
# 3) Generate snp-exp summary stats for 1 causal SNP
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
load("data/simulation/rdata_haptoglobin_simulation_1csnp_20250709.RData")


# obtain snp-exposure association estimates
#---------------------------------------------------
## iterate through the repetition of exposure datasets
summary1snp <- foreach(i = 1:length(exp1snp)) %do% {
  
  ## obtain snp-exp association
  results <- summaryStats(rep_num= i,
                          g=genotype[,-1],
                          exp=exp1snp[[i]]$exp)
  
  ## print out the progress
  print(paste0("rep_num=",i," is done!"))
  
  return(results) 
  
}


# save the dataset
save(genotype,
     genotype.raw,
     exp1snp,
     summary1snp,
     file="data/simulation/rdata_haptoglobin_simulation_1csnp_20250709.RData")




#
# 4) Add snp meta data to the summary results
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


# load in the simulated data
load("data/simulation/rdata_haptoglobin_simulation_1csnp_20250709.RData")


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
snp.meta1 <- coding[["snp"]] %>%
  left_join(freq,by="rsid") %>% 
  dplyr::select(rsid,chr,grch37,ea,nea,eaf,maf)
head(snp.meta1)


# add snp meta data to the summary data
summary1snp.new <- lapply(summary1snp, function(x)  x %>%
                            left_join(snp.meta1,by="rsid") %>% 
                            dplyr::select(rsid,chr,grch37,ea,nea,eaf,maf,n,beta,se,p))

# rename the objects
snp.meta <- snp.meta1
summary1snp <- summary1snp.new



# update the dataset
save(genotype,
     genotype.raw,
     exp1snp,
     summary1snp,
     snp.meta,
     file="data/simulation/rdata_haptoglobin_simulation_1csnp_20250709.RData")


#
# 5) Compute LD correlation matrix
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
load("data/simulation/rdata_haptoglobin_simulation_1csnp_20250709.RData")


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
load("data/simulation/rdata_haptoglobin_simulation_1csnp_20250709.RData")


# load in the ld matrix
ldmatrix <- fread("data/simulation/ldmatrix_snps_in_haptoglobin_simulation_updated.ld",
                  header = F,
                  sep = "\t")

ldmatrix[1:10,1:10]


# snp coding in ld matrix
snp.label <- snp.meta %>%
  mutate(annotation=paste0(rsid,".",ea,".",nea)) %>%
  pull(annotation)

head(snp.label)

# add snp meta data to the ld matrix
colnames(ldmatrix) <- snp.label
rownames(ldmatrix) <- snp.label


# update the simulation dataset
save(genotype,
     genotype.raw,
     exp1snp,
     summary1snp,
     snp.meta,
     ldmatrix,
     file="data/simulation/rdata_haptoglobin_simulation_1csnp_20250709.RData")



#
# 6) pruning approach for variant selection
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
load("data/simulation/rdata_haptoglobin_simulation_1csnp_20250709.RData")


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
     file="data/simulation/rdata_haptoglobin_simulation_1csnp_results_20250805.RData")



#
# 7) cojo approach for variant selection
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
load("data/simulation/rdata_haptoglobin_simulation_1csnp_20250709.RData")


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
load("data/simulation/rdata_haptoglobin_simulation_1csnp_20250709.RData")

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
  fileName <- paste0("data/simulation/cojo1snp/txt_summarystats_cojo_sim_rep",i,".ma")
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
--keep ~/rds/hpc-work/cisMR_iv/data/simulation/txt_samplelist_COJO_simulation.txt \
--extract ~/rds/hpc-work/cisMR_iv/data/simulation/txt_snplist_in_haptoglobin_simulation.txt \
--cojo-file ~/rds/hpc-work/cisMR_iv/data/simulation/cojo1snp/txt_summarystats_cojo_sim_rep${i}.ma \
--cojo-slct \
--cojo-p 1e-3 \
--cojo-collinear ${j} \
--out ~/rds/hpc-work/cisMR_iv/data/simulation/cojo1snp/sim_cojo_p0.001_rep${i}_collinear${j}
done
done



# checking if all the files have been generated
cd ~/rds/hpc-work/cisMR_iv/data/simulation/cojo1snp/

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
    filename <- paste0("data/simulation/cojo1snp/sim_cojo_p0.001_rep",rep_num,"_collinear",collinear[i],".jma.cojo")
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
load("data/simulation/rdata_haptoglobin_simulation_1csnp_20250709.RData")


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
load("data/simulation/rdata_haptoglobin_simulation_1csnp_results_20250805.RData")


save(pruning.results,
     cojo.results,
     file="data/simulation/rdata_haptoglobin_simulation_1csnp_results_20250805.RData")



#
# 8) PCA approach for variant selection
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
load("data/simulation/rdata_haptoglobin_simulation_1csnp_20250709.RData")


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
load("data/simulation/rdata_haptoglobin_simulation_1csnp_results_20250805.RData")

save(pruning.results,
     cojo.results,
     pca.results,
     file="data/simulation/rdata_haptoglobin_simulation_1csnp_results_20250805.RData")



#
# 9) Susie approach for variant selection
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
load("data/simulation/rdata_haptoglobin_simulation_1csnp_20250709.RData")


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
load("data/simulation/rdata_haptoglobin_simulation_1csnp_results_20250805.RData")

save(pruning.results,
     cojo.results,
     pca.results,
     susie.results,
     file="data/simulation/rdata_haptoglobin_simulation_1csnp_results_20250805.RData")



#
# 10) true R2 explained by the causal SNP  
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
load("data/simulation/rdata_haptoglobin_simulation_1csnp_results_20250805.RData")



save(pruning.results,
     cojo.results,
     pca.results,
     susie.results,
     csnp.results,
     file="data/simulation/rdata_haptoglobin_simulation_1csnp_results_20250805.RData")




#=============================================================================================
#
# 11) true variance explained by the causal SNP (summary data from univariate analysis)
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
load("data/simulation/rdata_haptoglobin_simulation_1csnp_results_20250805.RData")



save(pruning.results,
     cojo.results,
     pca.results,
     susie.results,
     csnp.results,
     csnpSum.results,
     file="data/simulation/rdata_haptoglobin_simulation_1csnp_results_20250805.RData")






#
# 12) pruning approach (with added adjusted R2) for variant selection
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
load("data/simulation/rdata_haptoglobin_simulation_1csnp_20250709.RData")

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
load("data/simulation/rdata_haptoglobin_simulation_1csnp_results_20250805.RData")


# save the results
save(pruning.results,
     cojo.results,
     pca.results,
     susie.results,
     csnp.results,
     csnpSum.results,
     pruningAdjR2.results,
     file="data/simulation/rdata_haptoglobin_simulation_1csnp_results_20250805.RData")



#
# 13) collate results + plot the graph
#
#-------------------------------------------------------------------------------


rm(list=ls())
setwd("/home/az452/rds/hpc-work/cisMR_iv")
library(tidyr)
library(dplyr)
library(data.table)
library(ggplot2)
library(cowplot)
library(grid)


# load the results
load("data/simulation/rdata_haptoglobin_simulation_1csnp_results_20250805.RData")


# collate results for pruning without adjusted R2
#---------------------------------------------------
pruning <- do.call(rbind, lapply(pruning.results, function(x) x[["prune.R2"]])) %>% 
  select(rep_num,r2_thres,nsnp,R2sd_per)

head(pruning)


# collate results for pruning with adjusted R2
#---------------------------------------------------
pruningAdjR2 <- do.call(rbind, lapply(pruningAdjR2.results, function(x) x[["prune.R2"]])) %>% 
  select(rep_num,r2_thres,nsnp,R2sd_per)

head(pruningAdjR2)



# collate results for cojo
#-----------------------------------
cojo <- do.call(rbind, lapply(cojo.results, function(x) x[["cojo.R2"]]))

head(cojo)


# collate results for pca
#-----------------------------------
pca <- do.call(rbind, lapply(pca.results, function(x) x[["pca.R2"]]))

head(pca)
tail(pca)

# collate results for susie
#-----------------------------------
susie <- do.call(rbind, lapply(susie.results, function(x) x[["susie.R2"]]))

head(susie)



# collate results for causal SNPs
#-----------------------------------
causal <- do.call(rbind, lapply(csnp.results, function(x) x[["csnp.R2"]]))


dim(causal)
head(causal)
median(causal$R2_per)
# [1] 40.15824




# plot graph
#----------------------------------------------

# median_nsnp <- pruning %>%
#   group_by(r2_thres) %>%
#   summarize(median_nsnp = median(nsnp))


# pruning graph, without adjusted R2

plot.pruning <- ggplot(pruning, aes(x = factor(r2_thres), y = R2sd_per)) +
  geom_boxplot() +
  geom_hline(yintercept = 40, linetype = "dashed", color = "black", size = 0.4) +
  labs(x = "r2 threshold", y = "Variance explained, R2 (%)") +
  scale_y_continuous(limits = c(30, 70), breaks = seq(30, 70, by = 10)) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))+
  theme(axis.title.y = element_text(size = 10))

plot.pruning


# pruning graph, with adjusted R2

plot.pruningAdjR2 <- ggplot(pruningAdjR2, aes(x = factor(r2_thres), y = R2sd_per)) +
  geom_boxplot() +
  geom_hline(yintercept = 40, linetype = "dashed", color = "black", size = 0.4) +
  labs(x = "r2 threshold", y = "Variance explained, R2 (%)") +
  scale_y_continuous(limits = c(30, 70), breaks = seq(30, 70, by = 10)) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))+
  theme(axis.title.y = element_text(size = 10))

plot.pruningAdjR2



#
# plot pruning variance plot + IV number
#
#================================================================

# get the median variance for the true causal variant
causal.med <- median(causal$R2_per)


# combining the pruning datasets
pruning$method <- "Pruning"
pruningAdjR2$method <- "PruningAdjR2"

pruning.comb <- bind_rows(pruning, pruningAdjR2)


# plot variance explained 
variance.plot <- ggplot(pruning.comb, aes(x = factor(r2_thres), 
                                          y = R2sd_per, 
                                          color = method)) +
  geom_boxplot(position = position_dodge(width = 0.8),
               width = 0.7) +           # narrow boxes a bit
  geom_hline(yintercept = causal.med, linetype = "dashed") +
  scale_y_continuous(limits = c(35, 70),
                     breaks = seq(35, 70, by = 5)) +
  labs(x = "r² threshold",
       y = "Variance explained, R²",
       color = NULL,
       fill  = NULL) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
    axis.title.x = element_text(size = 10),
    axis.title.y = element_text(size = 10),
    legend.position = "right"
  )

variance.plot


# plot SNP number plot
iv.plot <- ggplot(pruning.comb, aes(x = factor(r2_thres), 
                                    y = nsnp, 
                                    color = method)) +
  geom_boxplot(position = position_dodge(width = 0.8),
               width = 0.7) +           # narrow boxes a bit
  geom_hline(yintercept = 1, linetype = "dashed") +
  scale_y_continuous(limits = c(1, 140),
                     breaks = seq(0, 140, by = 10)) +
  labs(x = "r² threshold",
       y = "Number of SNPs",
       color = NULL,
       fill  = NULL) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
    axis.title.x = element_text(size = 10),
    axis.title.y = element_text(size = 10),
    legend.position = "right"
  )

iv.plot


# combine two graphs together

combined.plot <- plot_grid(
  variance.plot, 
  iv.plot,
  labels     = c("A", "B"),  
  label_size = 9,
  ncol       = 1,
  align      = "v",
  rel_widths = c(1, 1)
)

title_grob <- textGrob(
  label = "One causal variant", 
  x     = 0.5,               # center horizontally
  hjust = 0.5,
  gp    = gpar(fontface = "bold", fontsize = 12)
)

combined.plot.final <- plot_grid(
  title_grob,
  combined.plot,
  ncol        = 1,
  rel_heights = c(0.05, 1)   # 10% of height for title
)

combined.plot.final


# save the plot
ggsave(combined.plot.final,
       filename="simulation_1csnp_pruning_20250707.pdf",
       path = "script/checking_20250612/simulatioin",
       scale = 0.9,
       width = 12,
       height = 10,
       units = "in",
       dpi = 300)



# cojo graph
plot.cojo <- ggplot(cojo, aes(x = factor(collinear), y = R2sd_per)) +
  geom_boxplot() +
  geom_hline(yintercept = 40, linetype = "dashed", color = "black", size = 0.4) +
  labs(x = "Collinear", y = "Variance explained, R2 (%)") +
  scale_y_continuous(limits = c(30, 70), breaks = seq(30, 70, by = 10)) +
  theme_minimal() +
  theme(axis.title.y = element_text(size = 10))

plot.cojo


# pca graph
plot.pca <- ggplot(pca, aes(x = factor(ldvar_spec), y = R2_per)) +
  geom_boxplot() +
  geom_hline(yintercept = 40, linetype = "dashed", color = "black", size = 0.4) +
  labs(x = "Variance of genetic data explained by PCs (%)", y = "Variance explained, R2 (%)") +
  scale_y_continuous(limits = c(30, 70), breaks = seq(30, 70, by = 10)) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))+
  theme(axis.title.y = element_text(size = 10))

plot.pca


# susie plot
plot.susie <- ggplot(susie, aes(x = " ", y = R2sd_per)) +
  geom_boxplot() +
  geom_hline(yintercept = 40, linetype = "dashed", color = "black", size = 0.4) +
  scale_y_continuous(limits = c(30, 70), breaks = seq(30, 70, by = 10)) +
  labs(x = "",y = "Variance explained, R2 (%)") +
  theme_minimal()+
  theme(axis.title.y = element_text(size = 10))

plot.susie


# combine graph together
#---------------------------

mid <- plot_grid(plot.cojo, plot.susie, 
                 labels = c("B","C"),
                 label_size = 12,
                 rel_widths = c(3, 0.8),
                 label_x = 0,   # Align labels to the left edge
                 label_y = 1,   # Align labels to the top edge
                 hjust = 0,     # Horizontal justification so text doesn't go outside
                 vjust = 1      # Vertical justification so text doesn't go outside
)


mid


plot.all<- plot_grid(plot.pruning, mid, plot.pca,
                     labels = c("A", "","D"),
                     label_size = 12, 
                     ncol = 1,
                     rel_heights = c(1,0.8,1),
                     label_x = 0,   # Align labels to the left edge
                     label_y = 1,   # Align labels to the top edge
                     hjust = 0,     # Horizontal justification so text doesn't go outside
                     vjust = 1      # Vertical justification so text doesn't go outside
)


plot.all


# save the plot
plot.all %>% ggsave(filename="simulation_1csnp_20241211.pdf",
                    path = "plot/simulation",
                    scale = 1.1,
                    width = 10,
                    height = 8,
                    units = "in",
                    dpi = 300)





# make a plot for causal SNP

plot.causal <- ggplot(causal, aes(x = "", y = R2_per)) +
  geom_boxplot() +
  geom_hline(yintercept = 40, linetype = "dashed", color = "red", size = 0.4) +
  scale_y_continuous(limits = c(20, 50), breaks = seq(20, 50, by = 10)) +
  labs(x = "1 Causal SNP",y = "Variance explained, R2 (%)") +
  theme_minimal()

plot.causal


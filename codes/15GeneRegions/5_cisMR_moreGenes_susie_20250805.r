

#===============================================================================
#
# Script for running susie + computing R2
#
#===============================================================================


#
# running SuSie
#
#============================================


# load in relevant libraries
rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(data.table)
library(susieR)
source("script/function_instruments.R")


# link slurm task ids with gene list
#-------------------------------------------------

# slurm task id
task_id <- as.numeric(Sys.getenv("SLURM_ARRAY_TASK_ID", unset=1))

# gene list
gene_list <- c("IL2RA", "GRPEL1", "FGG", "SDF2", "CFB", "POFUT1", "C1S", "PLOD2", "CRP", "SAA1", "IL17RA", "GGH", "F2", "GDF15", "LGALS3BP", "SMOC1", "AP2A2","VWA2")
# gene_list <- c("CFB")

# load in the summary data and ld data
filename <- paste0("data/pQTLs_examples/", gene_list[task_id], ".RData")
load(filename)


# for checking
# load("data/pQTLs_examples/IL2RA.RData")


## check summary data
head(summary.harm)
# > head(summary.harm)
# gene          snpid        rsid   chr  grch37     ea    nea    eaf    maf       b     se      p     n
# <char>         <char>      <char> <int>   <int> <char> <char>  <num>  <num>   <num>  <num>  <num> <int>
# 1:  IL2RA 10:5552714_G_C  rs58096923    10 5552714      G      C 0.9550 0.0450 -0.0387 0.0336 0.2494 10708
# 2:  IL2RA 10:5552715_T_A rs117749969    10 5552715      T      A 0.9891 0.0109  0.0841 0.0663 0.2050 10708
# 3:  IL2RA 10:5552873_A_G rs540642492    10 5552873      A      G 0.9985 0.0015 -0.1258 0.2025 0.5344  8350
# 4:  IL2RA 10:5553156_G_A  rs35101827    10 5553156      G      A 0.9987 0.0013  0.2495 0.2186 0.2537 10708
# 5:  IL2RA 10:5553362_C_G rs183367722    10 5553362      C      G 0.9975 0.0025 -0.1029 0.1546 0.5057 10708
# 6:  IL2RA 10:5553426_C_T rs563026248    10 5553426      C      T 0.9989 0.0011  0.2152 0.2470 0.3836  8350

## check ld matrix
ld[1:5,1:5]


# restrict the dataset
#----------------------------------------------------------

# restriction on summary stats
summary.harm.red <- summary.harm[summary.harm$p<0.001,]

# restriction on ld matrix
snplist <- summary.harm.red$snpid
ld.red <- ld[snplist,snplist]


# required input data for susie
#------------------------------------------------
bx <- summary.harm.red$b
length(bx)
head(bx)


bxse <- summary.harm.red$se
length(bxse)
head(bxse)


n <- summary.harm.red$n
length(n)
head(n)


# run susie to get credible sets
#===============================================================================

# fit susie-rss model
#--------
fitted.rss <- susie_rss(bhat = bx, 
                        shat = bxse,
                        n = min(n),
                        R = ld.red, 
                        var_y = 1,
                        L = 10,
                        max_iter=200)


# credible set summary
summary(fitted.rss)$cs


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
  rsid <- summary.harm.red$rsid[ind2]
  
  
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

susie.results


#
# to compute R2
#
#===============================================================================


# selected 1 snp from each credible set
#-------------------------------------------
# for each credible set, extract one snp, the one with the highest pip  
snp.select <- susie.results %>%
  group_by(cs) %>%
  slice_max(pip, n = 1, with_ties = FALSE) %>% 
  pull(rsid)


# index for the selected snps
select<- which(summary.harm$rsid %in% snp.select)


# input for R2
bx <- summary.harm$b[select]

bxse <- summary.harm$se[select]

n <- summary.harm$n[select]

rho <- ld[select, select]


# compute R2
stats <- instruments(
  bx = bx,
  sx = bxse,
  ld = rho,
  n  = min(n)
  )
  
R2 <- stats$Rsq * 100
nsnp <- length(bx)


# organise snp list
#-------------------------------------------------
snplist_select <- summary.harm$rsid[select]

susie.snplist <- summary.harm %>% 
  mutate(susie = ifelse(rsid %in% snplist_select, 1, 0))

head(susie.snplist)
table(susie.snplist$susie)



# organize R2 results
#---------------------------
susie.R2 <- data.frame(nsnp=nsnp,
                       R2=R2)
susie.R2



# write out results
#-------------------------------------------------------------------------------

filename1 <- paste0("data/pQTLs_examples/",gene_list[task_id],"_susie_results_20250805.RData")
save(
  gene.meta,
  susie.results,
  susie.snplist,
  susie.R2,
  file = filename1
)

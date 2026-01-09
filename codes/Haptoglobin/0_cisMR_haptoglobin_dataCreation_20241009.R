

# script outline:
#
# 1) organize genetic data for the analysis
#
# 2) link genetic, phenotypic and unrelated European files
#
# 3) compute LD matrix 
#
# 4) Harmonize datasets: snp-haptoglobin summary stats and LD matrix
#
# 5) generate snp-outcome summary stats
#
#===============================================================================




#
# 1) organise genetic data for the analysis
#
################################################################################



# in terminal, extract and format genotyping data
#===================================================================


# extract snps from gwas bgen file to plink file
# software: plink 2
# output file = binary plink file format
#-----------------------------------------------------------

# load plink2 in HPC 
module avail 2>&1 | grep -i plink
module load plink/2.00-alpha

# perform the extraction
plink2  --bgen ~/rds/rds-mrc-bsu-csoP2nj6Y6Y/biobank/genotypes-imputed/ukb22828_c16_b0_v3.bgen \
--sample ~/rds/rds-mrc-bsu-csoP2nj6Y6Y/biobank/genotypes-imputed/ukb22828_c16_b0_v3_s487160.sample \
--extract ~/rds/hpc-work/cisMR_iv/data/haptoglobin/haptoglobin.snplist \
--make-bed \
--hard-call-threshold 0.1 \
--threads 15 \
--out ~/rds/hpc-work/cisMR_iv/data/haptoglobin/snps_in_haptoglobin


# convert binary SNP plink file to human readable dosage form
## output file is now in human readable text file
## can be loaded in R
#---------------------------------------------------------

# load in plink 1.9 in HPC
module load plink-1.9-gcc-5.4.0-sm3ojoi

plink --bfile ~/rds/hpc-work/cisMR_iv/data/haptoglobin/snps_in_haptoglobin \
--keep-allele-order \
--recode A \
--out ~/rds/hpc-work/cisMR_iv/data/haptoglobin/snps_in_haptoglobin_dosage_updated

# A1 allele is counted


# in R, organize meta and genotyping data
#===================================================================


# load in relevant libraries
rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(forcats)
library(data.table)


# snp meta data
#-----------------

# load in the meta data
snp.meta <- fread("data/haptoglobin/snps_in_haptoglobin.bim",
                  header = F,
                  sep="\t")
head(snp.meta)


## tidy up meta data
snp.meta <- snp.meta %>% 
  select(-V3)

colnames(snp.meta) <- c("chr","rsid","grch37","ea","nea")
head(snp.meta)

# get rsid
rsid <- snp.meta %>% 
  pull(rsid) 
length(rsid)


# organise snp genotyping data (dosage form)
#----------------------------------------------------------
snp.genotypes <- fread("data/haptoglobin/snps_in_haptoglobin_dosage_updated.raw",
                       header = T,
                       sep=" ")
head(snp.genotypes[,1:10])

# FID     IID   PAT   MAT   SEX PHENOTYPE rs72797752_C rs7203606_A rs113580328_T rs11649535_A
# <int>   <int> <int> <int> <int>     <int>        <int>       <int>         <int>        <int>
# 1: 2171018 2171018     0     0     1        -9            2           2             2            0
# 2: 2356716 2356716     0     0     2        -9            1           2             2            2
# 3: 2161035 2161035     0     0     2        -9            2           0             2            2
# 4: 1653587 1653587     0     0     2        -9            2           0             2            2
# 5: 3567133 3567133     0     0     2        -9            1           2             2            1
# 6: 3594789 3594789     0     0     1        -9            2           2             1            1

snp.genotypes <- snp.genotypes[,-c("IID","PAT","MAT","SEX","PHENOTYPE")]
head(snp.genotypes[,1:10])

# FID rs72797752_C rs7203606_A rs113580328_T rs11649535_A rs72797754_G rs60232159_T rs172649_G rs2434886_A rs2432522_T
# <int>        <int>       <int>         <int>        <int>        <int>        <int>      <int>       <int>       <int>
# 1: 2171018            2           2             2            0            2            0          0           2           0
# 2: 2356716            1           2             2            2            1            2          1           2           2
# 3: 2161035            2           0             2            2            2            2          0           2           2
# 4: 1653587            2           0             2            2            2            2          0           2           2
# 5: 3567133            1           2             2            1            1            1          0           2           1
# 6: 3594789            2           2             1            1            2            1          0           2           1


colnames(snp.genotypes) <- c("BSU_ID",rsid)
head(snp.genotypes[,1:10])

# BSU_ID rs72797752 rs7203606 rs113580328 rs11649535 rs72797754 rs60232159 rs172649 rs2434886 rs2432522
# <int>      <int>     <int>       <int>      <int>      <int>      <int>    <int>     <int>     <int>
# 1: 2171018          2         2           2          0          2          0        0         2         0
# 2: 2356716          1         2           2          2          1          2        1         2         2
# 3: 2161035          2         0           2          2          2          2        0         2         2
# 4: 1653587          2         0           2          2          2          2        0         2         2
# 5: 3567133          1         2           2          1          1          1        0         2         1
# 6: 3594789          2         2           1          1          2          1        0         2         1

## check tri-allelic snps
snp.dup <- colnames(snp.genotypes)[duplicated(colnames(snp.genotypes))]
length(snp.dup)
snp.dup
# [1] "rs11645704" "rs6499545"  "rs11865456" "rs6499554"  "rs11075919" "rs74027870" "rs13335806"

## column index for duplicated snps 
# In R, if you have a dataframe with columns that have identical names, selecting these columns can be a bit tricky because R typically expects each column to have a unique name. However, you can still manage to select these columns by working with their positions (indices) rather than their names.
snp.dup.index <- which(colnames(snp.genotypes) %in% snp.dup)
length(snp.dup.index)


## restrict to bi-allelic snps
snp.genotypes1 <- snp.genotypes %>% 
  select(-all_of(snp.dup.index)) # remove tri-allelic snps 

dim(snp.genotypes1)


# get snp list
snp.list <- colnames(snp.genotypes1)[-1]
length(snp.list)
# [1] 1620

# update snp meta data
snp.meta1 <- snp.meta %>% 
  filter(rsid %in% snp.list)
dim(snp.meta1)



# rename objects
snp.dat <- snp.genotypes1
snp.meta <- snp.meta1



#
# 2) link genetic, phenotypic and unrelated European files
#
################################################################################



# phenotype data
#------------------------

# # extract relevant columns for the analysis
# age
# sex
# assessment centre
# genotyping array
# genotyping principal components
# geographical locations
# genotyping arrary
# red blood cell count
# platellet
# 
# 
# ID
# f.eid
# 
# age
# Data-Field 21022
# f.21022.0.0
# 
# sex
# Data-Field 31
# f.31.0.0
# 
# assessment centre
# Data-Field 54
# f.54.0.0
# 
# principal components
# Data-Field 22009
# f.22009.0.1 
# to
# f.22009.0.40
# 
# geographical locations
# 
# genotyping arrary
# 
# red blood cell count
# Data-Field 30010
# f.30010.0.0
# 
# platellet
# Data-Field 30080
# f.30080.0.0


# pheno data
pheno <- fread("data/haptoglobin/ukb_pheno_20231013.txt",
               header = T,
               sep="\t")

head(pheno)
dim(pheno)

colnames(pheno)
# [1] "f.21022.0.0"  "f.22009.0.10" "f.22009.0.11" "f.22009.0.12" "f.22009.0.13" "f.22009.0.14" "f.22009.0.15"
# [8] "f.22009.0.16" "f.22009.0.17" "f.22009.0.18" "f.22009.0.19" "f.22009.0.1"  "f.22009.0.20" "f.22009.0.21"
# [15] "f.22009.0.22" "f.22009.0.23" "f.22009.0.24" "f.22009.0.25" "f.22009.0.26" "f.22009.0.27" "f.22009.0.28"
# [22] "f.22009.0.29" "f.22009.0.2"  "f.22009.0.30" "f.22009.0.31" "f.22009.0.32" "f.22009.0.33" "f.22009.0.34"
# [29] "f.22009.0.35" "f.22009.0.36" "f.22009.0.37" "f.22009.0.38" "f.22009.0.39" "f.22009.0.3"  "f.22009.0.40"
# [36] "f.22009.0.4"  "f.22009.0.5"  "f.22009.0.6"  "f.22009.0.7"  "f.22009.0.8"  "f.22009.0.9"  "f.30010.0.0" 
# [43] "f.30080.0.0"  "f.31.0.0"     "f.54.0.0"     "f.eid"



# pheno coding
pheno.code1 <- fread("data/haptoglobin/Data_Dictionary_Showcase.csv",
                     header = T,
                     sep=",")

pheno.code1 %>% 
  select(FieldID,Field,Units,Array,Coding) %>%
  filter(FieldID==21022|
           FieldID==31|
           FieldID==54|
           FieldID==22009|
           FieldID==30010|
           FieldID==30080)

# FieldID                              Field             Units Array Coding
# 1:      31                                Sex                       1      9
# 2:      54       UK Biobank assessment centre                       1     10
# 3:   21022                 Age at recruitment             years     1     NA
# 4:   22009       Genetic principal components             Units    40     NA
# 5:   30010 Red blood cell (erythrocyte) count 10^12 cells/Litre     1     NA
# 6:   30080                     Platelet count  10^9 cells/Litre     1     NA


pheno.code2 <- fread("data/haptoglobin/Codings.csv",
                     header = T,
                     sep=",")

pheno.code2 %>% 
  filter(Coding==9|
           Coding==10)


pheno.code2 %>% 
  filter(Coding==10)


# tidy up

## rename columns
pc.field <- paste0("f.22009.0.", 1:40)
pc.index <- match(pc.field,colnames(pheno)) # index in the column names of pheno
pc.names <- paste0("pc", 1:40)

colnames(pheno)[pc.index] <- pc.names

# [1] "f.21022.0.0"  "f.22009.0.10" "f.22009.0.11" "f.22009.0.12" "f.22009.0.13" "f.22009.0.14" "f.22009.0.15"
# [8] "f.22009.0.16" "f.22009.0.17" "f.22009.0.18" "f.22009.0.19" "f.22009.0.1"  "f.22009.0.20" "f.22009.0.21"
# [15] "f.22009.0.22" "f.22009.0.23" "f.22009.0.24" "f.22009.0.25" "f.22009.0.26" "f.22009.0.27" "f.22009.0.28"
# [22] "f.22009.0.29" "f.22009.0.2"  "f.22009.0.30" "f.22009.0.31" "f.22009.0.32" "f.22009.0.33" "f.22009.0.34"
# [29] "f.22009.0.35" "f.22009.0.36" "f.22009.0.37" "f.22009.0.38" "f.22009.0.39" "f.22009.0.3"  "f.22009.0.40"
# [36] "f.22009.0.4"  "f.22009.0.5"  "f.22009.0.6"  "f.22009.0.7"  "f.22009.0.8"  "f.22009.0.9"  "f.30010.0.0" 
# [43] "f.30080.0.0"  "f.31.0.0"     "f.54.0.0"     "f.eid"


pheno <- pheno %>% 
  rename(BSU_ID=f.eid,
         centre=f.54.0.0,
         sex=f.31.0.0,
         age=f.21022.0.0,
         rbc=f.30010.0.0,
         platelet=f.30080.0.0)
colnames(pheno)
# [1] "age"      "pc10"     "pc11"     "pc12"     "pc13"     "pc14"     "pc15"     "pc16"     "pc17"     "pc18"    
# [11] "pc19"     "pc1"      "pc20"     "pc21"     "pc22"     "pc23"     "pc24"     "pc25"     "pc26"     "pc27"    
# [21] "pc28"     "pc29"     "pc2"      "pc30"     "pc31"     "pc32"     "pc33"     "pc34"     "pc35"     "pc36"    
# [31] "pc37"     "pc38"     "pc39"     "pc3"      "pc40"     "pc4"      "pc5"      "pc6"      "pc7"      "pc8"     
# [41] "pc9"      "rbc"      "platelet" "sex"      "centre"   "BSU_ID"



# organize column names in an excel sheet for the future use
# have a r script to organize the coding
#------------------------------------------------------------


# re-label categorical variables

## label assessment centre
centre.coding <-  pheno.code2 %>% 
  filter(Coding==10)

# Coding Value             Meaning
# 1:     10 10003   Stockport (pilot)
# 2:     10 11001          Manchester
# 3:     10 11002              Oxford
# 4:     10 11003             Cardiff
# 5:     10 11004             Glasgow
# 6:     10 11005           Edinburgh
# 7:     10 11006               Stoke
# 8:     10 11007             Reading
# 9:     10 11008                Bury
# 10:     10 11009           Newcastle
# 11:     10 11010               Leeds
# 12:     10 11011             Bristol
# 13:     10 11012               Barts
# 14:     10 11013          Nottingham
# 15:     10 11014           Sheffield
# 16:     10 11016           Liverpool
# 17:     10 11017      Middlesborough
# 18:     10 11018            Hounslow
# 19:     10 11020             Croydon
# 20:     10 11021          Birmingham
# 21:     10 11022             Swansea
# 22:     10 11023             Wrexham
# 23:     10 11024   Cheadle (revisit)
# 24:     10 11025   Cheadle (imaging)
# 25:     10 11026   Reading (imaging)
# 26:     10 11027 Newcastle (imaging)
# 27:     10 11028   Bristol (imaging)

pheno$centre1 <- factor(pheno$centre,
                        levels=centre.coding$Value,
                        labels=centre.coding$Meaning) %>%  # create the factor variable
  fct_drop() %>%    # drop unused levels
  fct_collapse("Stoke/Wrexham"=c("Wrexham","Stoke"),
               "Manchester/Stockport(pilot)"=c("Stockport (pilot)","Manchester"),
               "Cardiff/Swansea"=c("Swansea","Cardiff")) %>% # collapse some categories
  fct_infreq() # re-order levels by the frequency, highest first

table(pheno$centre1)
table(pheno$centre1, pheno$centre)


# update coding for the center
centre.coding1 <- pheno %>% 
  mutate(centre2=as.numeric(centre1)) %>%
  group_by(centre2,centre1) %>%
  summarise(n=n()) %>% 
  select(level=centre2,
         label=centre1)


## label sex
sex.coding <-  pheno.code2 %>% 
  filter(Coding==9)

# Coding Value Meaning
# 1:      9     0  Female
# 2:      9     1    Male

pheno$sex1 <- factor(pheno$sex,
                     levels=sex.coding$Value,
                     labels=sex.coding$Meaning)

table(pheno$sex1)
table(pheno$sex1,pheno$sex)

# update sex coding
sex.coding1 <- pheno %>% 
  mutate(sex2=as.numeric(sex1)) %>%
  group_by(sex2,sex1) %>%
  summarise(n=n()) %>% 
  select(level=sex2,
         label=sex1)



# re-order column names
pheno <- pheno %>% 
  select(BSU_ID,
         rbc,
         platelet,
         age,
         sex=sex1,
         centre=centre1,
         paste0("pc",1:40))

str(pheno)



# upload unrelated European data
#----------------------------------
euro <- fread("data/haptoglobin/QCd_Eur_unrelated.txt",
              header = F,
              sep="\t")
dim(euro)
head(euro)

euro.id <- euro %>% 
  pull(V1)
length(euro.id)
# [1] 367703



# upload withdraws in the ukb
#----------------------------
withdraw <- fread("~/rds/rds-mrc-bsu-csoP2nj6Y6Y/biobank/phenotypes/withdraw98032_19.txt",
                  header = F,
                  sep="\t")

withdraw <- withdraw %>% 
  pull(V1)
length(withdraw)
# [1] 19


# linking file
#---------------------
link <- fread("data/haptoglobin/UKB_all_IDs2.csv",
              header = T,
              sep=",")

head(link)
# V1  BSU_ID CEU_phenoID                  CEU_geneticID
# 1:  1 2171018     2018575 A550484-4214737-041115-493_A01
# 2:  2 2356716     3045886 A550484-4214737-041115-493_A02
# 3:  3 2161035     4602739 A550484-4214737-041115-493_A03
# 4:  4 1653587     3373485 A550484-4214737-041115-493_A04
# 5:  5 3567133     5750249 A550484-4214737-041115-493_A05
# 6:  6 3594789     1523172 A550484-4214737-041115-493_A06

dim(link)
# [1] 487409      4



# link genetic and phenotypic data
#------------------------------------------------------

dat <- link %>%  
  inner_join(pheno,by="BSU_ID") %>%  # incorporate genetic data
  inner_join(snp.dat,by="BSU_ID") %>% # incorporate phenotypic data
  filter(CEU_geneticID %in% euro.id) %>% # restrict to unrelated European participants
  filter(!(BSU_ID %in% withdraw)) %>%  # remove withdraw from the dataset
  select(-V1)

dim(dat)
# [1] 367470   1668



# tidy up dat
#-------------------------------------------------------------------------------

# check missingness of the columns in dat
colSums(is.na(dat))


# # remove participants with missing data on rbc or platelet
# dat <- dat %>%
#   filter(!(is.na(rbc)) & !(is.na(platelet))) %>% # remove participants with missing data on rbc or platelet
#   select(-V1)
# 
# dim(dat)
# # [1] 356557     1668


# organize all the coding data into a list
coding <- list(snp=snp.meta,
               centre=centre.coding1,
               sex=sex.coding1)
str(coding)


# save the cleaned data
save(dat,
     coding,
     file = "data/haptoglobin/rdata_haptoglobin_20241009.RData")



#
# 3) compute LD matrix 
#
################################################################################



# in R, prepare input files to compute LD matrix in plink
#-------------------------------------------------------------

# load in relevant libraries
rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(forcats)
library(data.table)


# load in the simulation dataset
load("data/haptoglobin/rdata_haptoglobin_20241009.RData")

# sample list
sample.list <- dat[,1]

dim(sample.list)
head(sample.list)


# snp list
snp.list <- coding[['snp']][,'rsid']

dim(snp.list)
head(snp.list)


# save the data set
write.table(sample.list, 
            "data/haptoglobin/txt_haptoglobin_samplelist.txt",
            quote = F,
            sep = "\t",
            row.names = F,
            col.names = F)


# output snp list file
write.table(snp.list,
            "data/haptoglobin/txt_haptoglobin_snplist.txt",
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
--extract ~/rds/hpc-work/cisMR_iv/data/haptoglobin/txt_haptoglobin_snplist.txt \
--keep-fam ~/rds/hpc-work/cisMR_iv/data/haptoglobin/txt_haptoglobin_samplelist.txt \
--keep-allele-order \
--r square \
--out ~/rds/hpc-work/cisMR_iv/data/haptoglobin/ldmatrix_snps_in_haptoglobin




# in R, annotate ld matrices
#---------------------------------------

# load in relevant libraries
rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(forcats)
library(data.table)


# load in the main dataset
load("data/haptoglobin/rdata_haptoglobin_20241009.RData")


# load in ld matrix
ldmatrix <- fread("data/haptoglobin/ldmatrix_snps_in_haptoglobin.ld",
                  header = F,
                  sep = "\t")

dim(ldmatrix)

# snp coding in ld matrix
snp.meta <- coding[["snp"]] %>% 
  mutate(annotation=paste0(rsid,".",ea,".",nea)) %>% 
  pull(annotation)

head(snp.meta)


# add snp meta data to the ld matrix
colnames(ldmatrix) <- snp.meta
rownames(ldmatrix) <- snp.meta

ldmatrix[1:5,1:5]


# update the main dataset
save(dat,
     coding,
     ldmatrix,
     file = "data/haptoglobin/rdata_haptoglobin_20241009.RData")



# 4) Harmonize datasets: snp-haptoglobin summary stats and LD matrix
#
################################################################################


# SNPs in snp.meta and ld matrix are consistent

# make SNPs in snp.exp to be consistent with that in snp.meta
## 1) the same set of SNPs
## 2) SNPs in the same order
## 3) SNPs in the same strand coding
## 4) SNPs are in the same allele coding


# load in relevant libraries
rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(forcats)
library(data.table)


# load in the main dataset
load("data/haptoglobin/rdata_haptoglobin_20241009.RData")



# load in snp-exposure data
#--------------------------------
snp.exp <- fread("data/haptoglobin/dat_all.csv",
                 header = T,
                 sep = ",")

dim(snp.exp)
head(snp.exp)


# tidy up the dataset
snp.exp1 <- snp.exp %>%
  mutate(outcome="haptoglobin",
         ea=toupper(effect_allele),
         nea=toupper(other_allele),
         p=as.numeric(p_value)) %>%
  select(rsid=variant_id,
         chr=chromosome,
         grch37=base_pair_location,
         ea,
         nea,
         eaf=effect_allele_frequency,
         outcome,
         n,
         beta,
         se=standard_error,
         p,
         p_string=p_value)

dim(snp.exp1)
head(snp.exp1)


# snp meta data
#--------------------------
snp.meta <- coding[["snp"]]
dim(snp.meta)
head(snp.meta)



# for snp.exp, subset the relevant snps
#--------------------------------------------------
snp.exp2 <- snp.exp1 %>% 
  filter(rsid %in% snp.meta$rsid)

dim(snp.exp2)



# for snp.exp, check snp order to be consistent with snp.meta
#-------------------------------------------------------------------------------
ck.snpexp <- snp.exp2 %>% pull(rsid)

ck.meta <- snp.meta %>% pull(rsid)

# check snps are in the same order
ck.order <- identical(ck.snpexp, ck.meta)
ck.order

# [1] TRUE
# snps are in the same order



# for snp.exp, make snp coding to be consistent with snp.meta
#------------------------------------------------------------------------

## check strand coding
ck.strand <- snp.exp2 %>% 
  left_join(snp.meta %>%
              select(rsid,
                     ea_meta=ea,
                     nea_meta=nea), by="rsid") %>% 
  mutate(strand_ck=if_else(ea==ea_meta|ea==nea_meta,1,0,missing=NA))


table(ck.strand$strand_ck)
# 1 
# 1620
# no issue with strand coding



## change allele coding in snp.exp, to be consistent with snp.meta association 
snp.exp3 <- snp.exp2 %>% 
  left_join(snp.meta %>%
              select(rsid,
                     ea_meta=ea,
                     nea_meta=nea), by="rsid") %>% 
  mutate(beta_update=if_else(ea==ea_meta,beta,-1*beta),
         eaf_update=if_else(ea==ea_meta,eaf,1-eaf)) %>% 
  select(rsid,
         chr,
         grch37,
         ea=ea_meta,
         nea=nea_meta,
         eaf=eaf_update,
         outcome,
         n,
         beta=beta_update,
         se,
         p,
         p_string)

dim(snp.exp3)
head(snp.exp3)


## check snp coding between updated snp.exp and snp.meta
ck.snpexp <- snp.exp3 %>% 
  mutate(coding=paste0(rsid,".",ea,".",nea)) %>% 
  pull(coding)

ck.snpmeta <- snp.meta %>% 
  mutate(coding=paste0(rsid,".",ea,".",nea)) %>% 
  pull(coding)


# check snps are in the same order and in the same coding
ck.coding <- identical(ck.snpexp, ck.snpmeta)
ck.coding

# [1] TRUE
# snps are in the same order and in the same coding



# update the main dataset
snp.exp <- snp.exp3

save(dat,
     coding,
     ldmatrix,
     snp.exp,
     file = "data/haptoglobin/rdata_haptoglobin_20241009.RData")



# 5) generate snp-outcome summary stats
#
# note: snp coding in snp-outcome summary = snp codig in the uk biobank data 
#
################################################################################


# load in relevant libraries
rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(forcats)
library(data.table)


# load in the main dataset
load("data/haptoglobin/rdata_haptoglobin_20241009.RData")


# specify model components
outcome <- c("rbc","platelet")

snp <- grep("^rs", colnames(dat), value=T)
length(snp)

cov.list <- c("age","sex","centre",paste0("pc", 1:40))
length(cov.list)

cov <- paste0(cov.list,collapse = " + ")


# create an empty container to collect the output
results <- data.frame(outcome=character(0),
                      rsid=character(0),
                      n=integer(0),
                      beta=numeric(0),
                      se=numeric(0),
                      p=numeric(0))


for (i in 1:length(outcome)) { # loop through outcomes
  for(j in 1:length(snp)) { # loop through snps
    
    # specify the model
    model <- as.formula(paste(outcome[i],"~",snp[j]," + ",cov))
    
    # fit the model
    fit <- dat %>% 
      lm(formula=model)
    
    # create a temporary data container
    temp <- data.frame(outcome=outcome[i],
                       rsid=snp[j],
                       n=length(fit$residuals),
                       beta=summary(fit)$coefficients[snp[j], "Estimate"],
                       se=summary(fit)$coefficients[snp[j], "Std. Error"],
                       p=summary(fit)$coefficients[snp[j], "Pr(>|t|)"])
    
    # bind the temporary data frame to the output data frame
    if(i==1 & j==1){
      results <- temp
    }else{
      results <- rbind(results,temp)
    }
    
    # print out
    print(paste0("outcome=",outcome[i]," and snp=",j,"/1620 is done"))
    
  }
}


# add snp meta data to the results
snp.outcome <- results %>%
  left_join(coding[["snp"]],by="rsid") %>% 
  select(rsid,chr,grch37,ea,nea,outcome,n,beta,se,p)

head(snp.outcome)
dim(snp.outcome)


# save results
save(dat,
     coding,
     ldmatrix,
     snp.exp,
     snp.outcome,
     file = "data/haptoglobin/rdata_haptoglobin_20241009.RData")



# 6) check snp order and coding consistency in snp-exp, snp-outcome and ld matrix
#
########################################################################################


# load in relevant libraries
rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(forcats)
library(data.table)


# check the order of snp.exp, snp.outcome and ldmatrix
load("data/haptoglobin/rdata_haptoglobin_20241009.RData")


# snplist in snp-exp summary stats
snplist.exp <- snp.exp %>% 
  mutate(snplist = paste0(rsid,".",ea,".",nea)) %>% 
  pull(snplist)
length(snplist.exp)
head(snplist.exp)


# snplist in snp-outcome summary stats
snplist.out <- snp.outcome %>% 
  filter(outcome=="rbc") %>% 
  mutate(snplist = paste0(rsid,".",ea,".",nea)) %>% 
  pull(snplist)
length(snplist.out)
head(snplist.out)


# snplist in ld matrix
snplist.ld <- colnames(ldmatrix)
length(snplist.ld)
head(snplist.ld)


# check snp order and coding in 3 datasets
identical(snplist.exp,snplist.out)
# [1] TRUE

identical(snplist.exp,snplist.ld)
# [1] TRUE




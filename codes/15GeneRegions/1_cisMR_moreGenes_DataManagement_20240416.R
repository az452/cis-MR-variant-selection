

# DATA MANAGEMENT: cis-MR IV selection for 18 gene regions
#
# OVERVIEW:
# 
# 1) Extract summary stats for the cis regions
#
# 2) Sample list in ukb
#
# 3) identify the list of common SNPs between summary stats and ukb
#
# 4) in terminal: extract SNPs from bgen (qctool) + compute LD matrix (plink2)
#
# 5) in R: harmonize SNP coding between summary stats and ukb file
#
# 6) harmonize LD matrix with summary stats
#
# 7) check harmonized datasets across all 18 gene regions
#
#=================================================================================================



# 1) Extract summary stats for the cis regions
#===============================================================================

setwd("/rds/user/az452/hpc-work/cisMR_iv/")
rm(list=ls())
library(stringr)
library(dplyr)
library(tidyr)
library(data.table)


# compute cis regions for each gene region
#-------------------------------------------------------------------------------

## upload the meta data
region <- fread("data/pQTLs_examples/pQTLs_examples_pos.txt",
                header = T,
                sep = "\t")

dim(region)
head(region)

# protein   gene chr            pos_grch37
# 1:      Interleukin-2 receptor subunit alpha  IL2RA  10     (6052652:6104330)
# 2:     GrpE protein homolog 1, mitochondrial GRPEL1   4     (7060622:7069791)
# 3:                    Fibrinogen gamma chain    FGG   4 (155525288:155533808)
# 4:             Stromal cell-derived factor 2   SDF2  17   (26975364:26989212)
# 5:                       Complement factor B    CFB   6   (31913872:31919861)
# 6: GDP-fucose protein O-fucosyltransferase 1 POFUT1  20   (30795683:30826461)
# 
# file
# 1: GCST90019431_buildGRCh37.tsv
# 2: GCST90019467_buildGRCh37.tsv
# 3: GCST90019455_buildGRCh37.tsv
# 4: GCST90019393_buildGRCh37.tsv
# 5: GCST90019439_buildGRCh37.tsv
# 6: GCST90019461_buildGRCh37.tsv


## organize the file
region1 <- region %>% 
  mutate(pos=str_remove_all(pos_grch37, "[^0-9:]")) %>%
  mutate(lend=as.numeric(str_extract(pos, "^[0-9]+")),   # low end position
         hend=as.numeric(str_extract(pos, "[0-9]+$")))   # high end position

head(region1)
dim(region1)


## cis-gene region = +/- 500k of the gene region
region2 <- region1 %>% 
  mutate(lend_cis=lend-5e5,
         hend_cis=hend+5e5)

head(region2)
dim(region2)


# extract summary stats for the cis regions
#-------------------------------------------------------------------------------

# initial set up
gene <- region2 %>% pull(gene)
file <- region2 %>% pull(file)
chr <- region2 %>% pull(chr)
start <- region2 %>% pull(lend_cis)
end <- region2 %>% pull(hend_cis)

length(gene)
length(file)
length(chr)
length(start)
length(end)


for(i in 1:length(gene)) { # loop through gene

  # upload the summary stats file (entire GWAS)
  filename<- paste0("data/pQTLs_examples/",file[i])
  dat <- fread(filename,
               header = T,
               sep = "\t")
  
  head(dat)
  dim(dat)

  # subset the cis region
  dat1 <- dat %>% 
    filter(chromosome==chr[i] &
             base_pair_location>start[i] &
             base_pair_location<end[i]) %>% 
    mutate(gene=gene[i])

  head(dat1)
  dim(dat1)

  # combine all the summary stats files together
  if(i==1){
    dat.all <- dat1
  }else{
    dat.all <- rbind(dat.all,dat1)
  }

  # keep track of the progress
  print(paste0(gene[i]," is done"," (",i,"/",length(gene),")"))

  # remove the full summary stats
  rm(dat)

}


# checking
length(unique(dat.all$gene))
table(dat.all$gene)


# rename objects

## snps in the define cis-gene region
gene.cissnps <- dat.all

  ## change p_value from char to numeric
  gene.cissnps$p_value <- as.numeric(gene.cissnps$p_value)
  head(gene.cissnps)

## gene meta data
gene.meta <- region2


# save the data
save(gene.meta,
     gene.cissnps,
     file = "data/pQTLs_examples/rdata_moreGenes_R2.RData")





# 2) Sample list in ukb
#===============================================================================

rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(data.table)


# ukb gwas id (in BSU ID)
#-------------------------------------------------------------------------------
gwas.id <- fread("/rds/project/rds-csoP2nj6Y6Y/biobank/genotypes-imputed/ukb22828_c16_b0_v3_s487160.sample",
                 header=T,
                 sep=" ")

gwas.id <- gwas.id %>% 
  dplyr::select(ID_1) %>% 
  filter(ID_1!=0) %>% 
  rename(BSU_ID=ID_1)

dim(gwas.id)
head(gwas.id)


# ukb unrelated European data (in CEU_geneticID)
#-------------------------------------------------------------------------------
eur.id <- fread("data/haptoglobin/QCd_Eur_unrelated.txt",
                header=F,
                sep="\t")

eur.id <- eur.id %>% 
  pull(V1)

length(eur.id)
head(eur.id)


# upload withdraws in the ukb (in BSU ID)
#-------------------------------------------------------------------------------
withdraw.id <- fread("~/rds/rds-mrc-bsu-csoP2nj6Y6Y/biobank/phenotypes/withdraw98032_19.txt",
                     header = F,
                     sep="\t")

withdraw.id <- withdraw.id %>% 
  pull(V1)


length(withdraw.id)
head(withdraw.id)



# linking file, BSU ID, CEU pheno ID, and CEU genetic ID
#-----------------------------------------------------------------
link <- fread("data/haptoglobin/UKB_all_IDs2.csv",
              header = T,
              sep=",")

dim(link)
head(link)

# V1  BSU_ID CEU_phenoID                  CEU_geneticID
# 1:  1 2171018     2018575 A550484-4214737-041115-493_A01
# 2:  2 2356716     3045886 A550484-4214737-041115-493_A02
# 3:  3 2161035     4602739 A550484-4214737-041115-493_A03
# 4:  4 1653587     3373485 A550484-4214737-041115-493_A04
# 5:  5 3567133     5750249 A550484-4214737-041115-493_A05
# 6:  6 3594789     1523172 A550484-4214737-041115-493_A06


# organise sample list (in BSU ID)
#------------------------------------------------------
sample.list <- link %>% 
  inner_join(gwas.id,by="BSU_ID") %>%   # with genetic data
  filter(CEU_geneticID %in% eur.id) %>% # with unrelated White European data
  filter(!(BSU_ID %in% withdraw.id)) %>% # remove withdraw
  dplyr::select(BSU_ID)


dim(sample.list)
head(sample.list)


# save the sample list
write.table(sample.list,
            "data/pQTLs_examples/pQTLs.samplelist",
            quote = F,
            sep = "\t",
            row.names = F,
            col.names = F)



#
# 3) identify the list of common SNPs between summary stats and ukb
#
#===============================================================================

setwd("/rds/user/az452/hpc-work/cisMR_iv/")
rm(list=ls())
library(stringr)
library(dplyr)
library(tidyr)
library(data.table)


# load in the summary stats file
load("data/pQTLs_examples/rdata_moreGenes_R2.RData")

head(gene.cissnps)
head(gene.meta)


gene <- gene.meta %>% pull(gene)
chr <- gene.meta %>% pull(chr)
low.pos <- gene.meta %>% pull(lend_cis)
high.pos <- gene.meta %>% pull(hend_cis)

for(i in 1:length(gene)) {
  
  # tidy up summary stats data
  #----------------------------------
  # remove SNPs with missing EA and AA in the summary stats file
  # snp meta data from summary stats file
  
  geneRegion <- gene[i]
  sum.meta <- gene.cissnps %>% 
    filter(effect_allele!="" & other_allele!="") %>% 
    filter(gene==geneRegion) %>% 
    mutate(chr=chromosome,
           grch37=base_pair_location,
           rsid=variant_id,
           ea=toupper(effect_allele),
           nea=toupper(other_allele),
           eaf=effect_allele_frequency,
           maf=if_else(effect_allele_frequency<0.5,effect_allele_frequency,1-effect_allele_frequency)) %>% 
    mutate(id1=paste0(chr,":",grch37,"_",ea,"_",nea),
           id2=paste0(chr,":",grch37,"_",nea,"_",ea)) %>% 
    dplyr::select(id1,
                  id2,
                  gene,
                  rsid,
                  chr,
                  grch37,
                  ea,
                  nea,
                  eaf,
                  maf,
                  b=beta,
                  se=standard_error,
                  p=p_value,
                  n)
  
  head(sum.meta)
  dim(sum.meta)
  
  # load and tidy up ukb snp meta data
  #--------------------------------------------
  filename0 <- paste0("data/ukb_imp_mfi/ukb_mfi_chr",chr[i],"_v3.txt")
  ukb.meta <- fread(filename0,
                    header=F,
                    sep="\t")
  
  # add column names
  colnames(ukb.meta) <- c("id",
                          "rsid",
                          "grch37",
                          "allele1",
                          "allele2",
                          "maf",
                          "ma",
                          "info")
  
  head(ukb.meta)
  
  # restrict data by position
  lowPos <- low.pos[i]
  highPos <- high.pos[i]
  ukb.meta <- ukb.meta %>% 
    filter(grch37>lowPos & grch37<highPos)
  
  head(ukb.meta)
  
  
  # obtain SNP overlaps between summary stats and ukb data
  #-------------------------------------------------------------
  
  # id1 from summary stats
  sum.id1 <- sum.meta %>% 
    pull(id1)
  
  # id2 from summary stats
  sum.id2 <- sum.meta %>% 
    pull(id2)
  
  # id from ukb data
  ukb.id <- ukb.meta %>% 
    pull(id)
  
  
  # common SNP sets between summary stats and ukb
  ## common SNPs using id1 from summary stats file
  common.id1 <- intersect(sum.id1, ukb.id)
  length(common.id1)
  
  ## common SNPs using id2 from summary stats file
  common.id2 <- intersect(sum.id2, ukb.id)
  length(common.id2)
  
  ## subset the common SNPs in summary stats
  sum.meta1 <- sum.meta %>% 
    filter(id1 %in% common.id1 | id2 %in% common.id2)
  
  ## subset the common SNPs in ukb dataset
  ukb.meta1 <- ukb.meta %>% 
    filter(id %in% common.id1 | id %in% common.id2)
  
  ## snplist
  snplist <- ukb.meta1 %>% 
    pull(id)
  
  # save the snplist for extraction from bgen file
  filename1 <- paste0("data/pQTLs_examples/",gene[i],".snplist")
  write.table(snplist,
              filename1,
              quote = F,
              sep = "\t",
              row.names = F,
              col.names = F)
  
  
  # print out the progress message
  print(paste0(gene[i],": ",i,"/",length(gene)," genes are done"))
  
}



#
# 4) in terminal:
#   a) extract SNPs from bgen (using qctool)
#   b) convert bgen file into bfile (using plink2)
#   c) compute LD matrix (plink1.9)
#
#==========================================================================================


# qctool for extracting SNP from the bgen file
# plink 2 for converting genotyping file from the bgen format to plink format
# plink 1.9 for computing LD matrix
module load qctool
module load plink/2.00-alpha
module load plink-1.9-gcc-5.4.0-sm3ojoi


gene=("IL2RA" "GRPEL1" "FGG" "SDF2" "CFB" "POFUT1" "C1S" "PLOD2" "CRP" "SAA1" "IL17RA" "GGH" "F2" "GDF15" "LGALS3BP" "SMOC1" "AP2A2" "VWA2")
chr=(10 4 4 17 6 20 12 3 1 11 22 8 11 19 17 14 11 10)


# check that both arrays have the same length
if [ ${#gene[@]} -ne ${#chr[@]} ]; then
  echo "Error: Arrays must have the same length"
  exit 1
  fi

# loop through indices
for i in "${!gene[@]}"
do

# use qctool to extract SNPs for each gene region from the bgen file
#-----------------------------------------------------------------------------
qctool -g ~/rds/rds-mrc-bsu-csoP2nj6Y6Y/biobank/genotypes-imputed/ukb22828_c${chr[i]}_b0_v3.bgen -filetype bgen \
-og ~/rds/hpc-work/cisMR_iv/data/pQTLs_examples/${gene[i]}.bgen -ofiletype bgen \
-incl-snpids ~/rds/hpc-work/cisMR_iv/data/pQTLs_examples/${gene[i]}.snplist


# use plink2 to convert genotyping file from bgen format to plink binary format
#----------------------------------------------------------------------------------
plink2  --bgen ~/rds/hpc-work/cisMR_iv/data/pQTLs_examples/${gene[i]}.bgen \
--sample ~/rds/rds-mrc-bsu-csoP2nj6Y6Y/biobank/genotypes-imputed/ukb22828_c${chr[i]}_b0_v3_s487160.sample \
--keep-fam ~/rds/hpc-work/cisMR_iv/data/pQTLs_examples/pQTLs.samplelist \
--make-bed \
--hard-call-threshold 0.1 \
--freq \
--threads 15 \
--out ~/rds/hpc-work/cisMR_iv/data/pQTLs_examples/${gene[i]}_plink


# use plink 1.9 to compute LD matrix
#----------------------------------------------------------------------------------
plink --bfile ~/rds/hpc-work/cisMR_iv/data/pQTLs_examples/${gene[i]}_plink \
--keep-allele-order \
--r square \
--out ~/rds/hpc-work/cisMR_iv/data/pQTLs_examples/${gene[i]}_ld

echo "processing completed for ${gene}."

done

  
  
# module load qctool
# qctool -g ~/rds/rds-mrc-bsu-csoP2nj6Y6Y/biobank/genotypes-imputed/ukb22828_c10_b0_v3.bgen -filetype bgen \
# -og ~/rds/hpc-work/cisMR_iv/data/pQTLs_examples/IL2RA.bgen -ofiletype bgen \
# -incl-snpids ~/rds/hpc-work/cisMR_iv/data/pQTLs_examples/IL2RA.snplist


# convert to bgen to plink binary file
# module load plink/2.00-alpha
# 
# plink2  --bgen ~/rds/hpc-work/cisMR_iv/data/pQTLs_examples/IL2RA.bgen \
# --sample ~/rds/rds-mrc-bsu-csoP2nj6Y6Y/biobank/genotypes-imputed/ukb22828_c10_b0_v3_s487160.sample \
# --keep-fam ~/rds/hpc-work/cisMR_iv/data/pQTLs_examples/pQTLs.samplelist \
# --make-bed \
# --hard-call-threshold 0.1 \
# --freq \
# --threads 15 \
# --out ~/rds/hpc-work/cisMR_iv/data/pQTLs_examples/IL2RA


# compute LD matrix
# module load plink-1.9-gcc-5.4.0-sm3ojoi
# 
# plink --bfile ~/rds/hpc-work/cisMR_iv/data/pQTLs_examples/IL2RA \
# --r square \
# --out ~/rds/hpc-work/cisMR_iv/data/pQTLs_examples/IL2RA


#
# 5) in R, harmonize SNP coding between summary stats and ukb file
# this is to make sure that SNP coding in the summary stats to be consistent with that of ukb
# => by doing so we make sure SNP coding is consistent between summary stats and LD matrix (which is computed from ukb)
#
#=========================================================================================================================


setwd("/rds/user/az452/hpc-work/cisMR_iv/")
rm(list=ls())
library(stringr)
library(dplyr)
library(tidyr)
library(data.table)
library(ggplot2)
library(cowplot)


# load in the summary stats file
load("data/pQTLs_examples/rdata_moreGenes_R2.RData")

head(gene.meta)


# gene list
gene <- gene.meta %>% 
  pull(gene) %>% 
  unique()


# > gene
# [1] "IL2RA"    "GRPEL1"   "FGG"      "SDF2"     "CFB"      "POFUT1"   "C1S"      "PLOD2"    "CRP"      "SAA1"     "IL17RA"  
# [12] "GGH"      "F2"       "GDF15"    "LGALS3BP" "SMOC1"    "AP2A2"    "VWA2"


for(i in 1:length(gene)) { # loop through 18 gene regions
  
  #  i <- 1 # gene = IL2RA, from chromosome 10
  
  # load in the snplist of the gene region, common in both summary stats and ukb data
  filename0 <- paste0("data/pQTLs_examples/",gene[i],".snplist")
  snplist <- fread(filename0,
                   header=F,
                   sep="\t") %>% pull(V1)
  
  head(snplist)
  
  #
  # load in and organize the summary stats file
  #
  #-------------------------------------------------------------------------------
  
  # summary stats, data cleaning
  # remove SNPs with missing EA and AA in the summary stats file
  # snp meta data from summary stats file
  sum.meta <- gene.cissnps %>% 
    mutate(chr=chromosome,
           grch37=base_pair_location,
           rsid=variant_id,
           ea=toupper(effect_allele),
           nea=toupper(other_allele),
           eaf=effect_allele_frequency,
           maf=if_else(effect_allele_frequency<0.5,effect_allele_frequency,1-effect_allele_frequency)) %>% 
    mutate(id1=paste0(chr,":",grch37,"_",ea,"_",nea),
           id2=paste0(chr,":",grch37,"_",nea,"_",ea)) %>% 
    dplyr::select(id1,
                  id2,
                  gene,
                  rsid,
                  chr,
                  grch37,
                  ea,
                  nea,
                  eaf,
                  maf,
                  b=beta,
                  se=standard_error,
                  p=p_value,
                  n) %>% 
    filter(id1 %in% snplist | id2 %in% snplist)
  
  head(sum.meta)
  dim(sum.meta)
  
  # id1            id2   gene        rsid   chr  grch37     ea    nea    eaf    maf       b     se      p     n
  # <char>         <char> <char>      <char> <int>   <int> <char> <char>  <num>  <num>   <num>  <num>  <num> <int>
  # 1: 10:5552714_C_G 10:5552714_G_C  IL2RA  rs58096923    10 5552714      C      G 0.0450 0.0450  0.0387 0.0336 0.2494 10708
  # 2: 10:5552715_A_T 10:5552715_T_A  IL2RA rs117749969    10 5552715      A      T 0.0109 0.0109 -0.0841 0.0663 0.2050 10708
  # 3: 10:5552873_A_G 10:5552873_G_A  IL2RA rs540642492    10 5552873      A      G 0.9985 0.0015 -0.1258 0.2025 0.5344  8350
  # 4: 10:5553156_A_G 10:5553156_G_A  IL2RA  rs35101827    10 5553156      A      G 0.0013 0.0013 -0.2495 0.2186 0.2537 10708
  # 5: 10:5553362_C_G 10:5553362_G_C  IL2RA rs183367722    10 5553362      C      G 0.9975 0.0025 -0.1029 0.1546 0.5057 10708
  # 6: 10:5553426_T_C 10:5553426_C_T  IL2RA rs563026248    10 5553426      T      C 0.0011 0.0011 -0.2152 0.2470 0.3836  8350
  
  
  #
  # load in and organize ukb file
  #
  #-------------------------------------------------------------------------------
  
  # load in the ukb bim file
  filename1 <- paste0("data/pQTLs_examples/",gene[i],"_plink.bim")
  ukb.meta_a <- fread(filename1,
                      header=F,
                      sep="\t")
  
  # > head(ukb.meta_a)
  # V1          V2    V3      V4     V5     V6
  # <int>      <char> <int>   <int> <char> <char>
  # 1:    10  rs58096923     0 5552714      G      C
  # 2:    10 rs117749969     0 5552715      T      A
  # 3:    10 rs540642492     0 5552873      A      G
  # 4:    10  rs35101827     0 5553156      G      A
  # 5:    10 rs183367722     0 5553362      C      G
  # 6:    10 rs563026248     0 5553426      C      T
  
  ukb.meta_a <- ukb.meta_a %>%
    rename(chr=V1,
           rsid=V2,
           grch37=V4,
           ea=V5,
           nea=V6) %>%
    dplyr::select(rsid,
                  chr,
                  grch37,
                  ea,
                  nea)
  
  head(ukb.meta_a)
  dim(ukb.meta_a)
  
  # rsid   chr  grch37     ea    nea
  # <char> <int>   <int> <char> <char>
  # 1:  rs58096923    10 5552714      G      C
  # 2: rs117749969    10 5552715      T      A
  # 3: rs540642492    10 5552873      A      G
  # 4:  rs35101827    10 5553156      G      A
  # 5: rs183367722    10 5553362      C      G
  # 6: rs563026248    10 5553426      C      T
  
  
  # load in ukb allele frequency file
  filename2 <- paste0("data/pQTLs_examples/",gene[i],"_plink.afreq") # note: this frequency file is generated when generating the bfile from bgen file
  ukb.meta_b <- fread(filename2,
                      header=T,
                      sep="\t")
  head(ukb.meta_b)
  dim(ukb.meta_b)
  
  # >   head(ukb.meta_b)
  # #CHROM          ID    REF    ALT ALT_FREQS OBS_CT
  # <int>      <char> <char> <char>     <num>  <int>
  # 1:     10  rs58096923      C      G  0.951919 735286
  # 2:     10 rs117749969      A      T  0.989525 735286
  # 3:     10 rs540642492      G      A  0.998118 735286
  # 4:     10  rs35101827      A      G  0.997919 735286
  # 5:     10 rs183367722      G      C  0.996742 735286
  # 6:     10 rs563026248      T      C  0.999222 735286
  
  ukb.meta_b <- ukb.meta_b %>%
    rename(chr="#CHROM",
           rsid=ID,
           nea=REF,
           ea=ALT,
           eaf=ALT_FREQS) %>% 
    mutate(maf=if_else(eaf<0.5,eaf,1-eaf)) %>% 
    dplyr::select(rsid,
                  chr,
                  ea,
                  nea,
                  eaf,
                  maf)
  
  head(ukb.meta_b)
  dim(ukb.meta_b)
  
  # head(ukb.meta_b)
  # rsid   chr     ea    nea      eaf      maf
  # <char> <int> <char> <char>    <num>    <num>
  # 1:  rs58096923    10      G      C 0.951919 0.048081
  # 2: rs117749969    10      T      A 0.989525 0.010475
  # 3: rs540642492    10      A      G 0.998118 0.001882
  # 4:  rs35101827    10      G      A 0.997919 0.002081
  # 5: rs183367722    10      C      G 0.996742 0.003258
  # 6: rs563026248    10      C      T 0.999222 0.000778
  
  
  # combine ukb.meta_a and ukb.meta_b
  ukb.meta <- ukb.meta_a %>% 
    inner_join(ukb.meta_b,
               by=c("rsid","chr","ea","nea")) %>% 
    mutate(id=paste0(chr,":",grch37))
  
  head(ukb.meta)
  dim(ukb.meta)
  
  # >   head(ukb.meta)
  # rsid   chr  grch37     ea    nea      eaf      maf         id
  # <char> <int>   <int> <char> <char>    <num>    <num>     <char>
  # 1:  rs58096923    10 5552714      G      C 0.951919 0.048081 10:5552714
  # 2: rs117749969    10 5552715      T      A 0.989525 0.010475 10:5552715
  # 3: rs540642492    10 5552873      A      G 0.998118 0.001882 10:5552873
  # 4:  rs35101827    10 5553156      G      A 0.997919 0.002081 10:5553156
  # 5: rs183367722    10 5553362      C      G 0.996742 0.003258 10:5553362
  # 6: rs563026248    10 5553426      C      T 0.999222 0.000778 10:5553426
  
  
  #
  # identify triallelic and biallelic SNPs
  #
  #-------------------------------------------------------------------------------
  
  # SNPlist for triallelic SNPs
  snplist.tri <- ukb.meta %>% 
    group_by(id) %>% 
    summarise(rep=n()) %>%
    filter(rep>1) %>% 
    pull(id)
  
  head(snplist.tri)
  length(snplist.tri)
  # [1] "10:5651351" "10:5758125" "10:5801136" "10:6131892"
  
  
  # SNPlist for biallelic SNPs
  snplist.bi <- ukb.meta %>% 
    mutate(num_alleles=if_else(id %in% snplist.tri,3,2)) %>% 
    filter(num_alleles==2) %>% 
    pull(id)
  
  head(snplist.bi)
  length(snplist.bi)
  # [1] "10:5552714" "10:5552715" "10:5552873" "10:5553156" "10:5553362" "10:5553426"
  
  
  #
  # Harmonize biallelic SNPs
  #
  #-------------------------------------------------------------------------------
  
  # ukb dataset
  snp.bi_ukb <- ukb.meta %>% 
    filter(id %in% snplist.bi) %>%
    dplyr::select(rsid,
                  chr,
                  grch37,
                  ea_ukb=ea,
                  nea_ukb=nea,
                  eaf_ukb=eaf,
                  maf_ukb=maf,
                  id)
  
  
  head(snp.bi_ukb)
  dim(snp.bi_ukb)
  
  # >   head(ukb.meta)
  # rsid   chr  grch37     ea    nea      eaf      maf         id
  # <char> <int>   <int> <char> <char>    <num>    <num>     <char>
  # 1:  rs58096923    10 5552714      G      C 0.951919 0.048081 10:5552714
  # 2: rs117749969    10 5552715      T      A 0.989525 0.010475 10:5552715
  # 3: rs540642492    10 5552873      A      G 0.998118 0.001882 10:5552873
  # 4:  rs35101827    10 5553156      G      A 0.997919 0.002081 10:5553156
  # 5: rs183367722    10 5553362      C      G 0.996742 0.003258 10:5553362
  # 6: rs563026248    10 5553426      C      T 0.999222 0.000778 10:5553426
  
  
  # summary stats
  snp.bi_sum <- sum.meta %>% 
    mutate(id=paste0(chr,":",grch37)) %>% 
    filter(id %in% snplist.bi) %>%
    dplyr::select(id,
                  gene,
                  ea_sum=ea,
                  nea_sum=nea,
                  eaf_sum=eaf,
                  maf_sum=maf,
                  b_sum=b,
                  se,
                  p,
                  n)
  
  head(snp.bi_sum)
  dim(snp.bi_sum)
  
  # head(snp.bi_sum)
  # id   gene ea_sum nea_sum eaf_sum maf_sum   b_sum     se      p     n
  # <char> <char> <char>  <char>   <num>   <num>   <num>  <num>  <num> <int>
  # 1: 10:5552714  IL2RA      C       G  0.0450  0.0450  0.0387 0.0336 0.2494 10708
  # 2: 10:5552715  IL2RA      A       T  0.0109  0.0109 -0.0841 0.0663 0.2050 10708
  # 3: 10:5552873  IL2RA      A       G  0.9985  0.0015 -0.1258 0.2025 0.5344  8350
  # 4: 10:5553156  IL2RA      A       G  0.0013  0.0013 -0.2495 0.2186 0.2537 10708
  # 5: 10:5553362  IL2RA      C       G  0.9975  0.0025 -0.1029 0.1546 0.5057 10708
  # 6: 10:5553426  IL2RA      T       C  0.0011  0.0011 -0.2152 0.2470 0.3836  8350
  
  
  # harmonized summary stats file for biallelic snps
  snp.bi <- snp.bi_ukb %>% 
    left_join(snp.bi_sum,by="id") %>% 
    mutate(ea=ea_ukb,
           nea=nea_ukb,
           b=if_else(ea_sum==ea_ukb,b_sum,-1*b_sum),
           eaf=if_else(ea_sum==ea_ukb,eaf_sum,1-eaf_sum),
           maf_df=((maf_sum-maf_ukb)/maf_sum)*100) %>% 
    filter(abs(maf_df)<100) # remove snps with difference in maf between the two datasets > 100%
  
  head(snp.bi)
  dim(snp.bi)
  
  # >   head(snp.bi)
  # rsid   chr  grch37 ea_ukb nea_ukb  eaf_ukb  maf_ukb         id   gene ea_sum nea_sum eaf_sum maf_sum   b_sum     se
  # <char> <int>   <int> <char>  <char>    <num>    <num>     <char> <char> <char>  <char>   <num>   <num>   <num>  <num>
  # 1:  rs58096923    10 5552714      G       C 0.951919 0.048081 10:5552714  IL2RA      C       G  0.0450  0.0450  0.0387 0.0336
  # 2: rs117749969    10 5552715      T       A 0.989525 0.010475 10:5552715  IL2RA      A       T  0.0109  0.0109 -0.0841 0.0663
  # 3: rs540642492    10 5552873      A       G 0.998118 0.001882 10:5552873  IL2RA      A       G  0.9985  0.0015 -0.1258 0.2025
  # 4:  rs35101827    10 5553156      G       A 0.997919 0.002081 10:5553156  IL2RA      A       G  0.0013  0.0013 -0.2495 0.2186
  # 5: rs183367722    10 5553362      C       G 0.996742 0.003258 10:5553362  IL2RA      C       G  0.9975  0.0025 -0.1029 0.1546
  # 6: rs563026248    10 5553426      C       T 0.999222 0.000778 10:5553426  IL2RA      T       C  0.0011  0.0011 -0.2152 0.2470
  # p     n     ea    nea       b    eaf     maf_df
  # <num> <int> <char> <char>   <num>  <num>      <num>
  # 1: 0.2494 10708      G      C -0.0387 0.9550  -6.846667
  # 2: 0.2050 10708      T      A  0.0841 0.9891   3.899083
  # 3: 0.5344  8350      A      G -0.1258 0.9985 -25.466667
  # 4: 0.2537 10708      G      A  0.2495 0.9987 -60.076923
  # 5: 0.5057 10708      C      G -0.1029 0.9975 -30.320000
  # 6: 0.3836  8350      C      T  0.2152 0.9989  29.272727
  
  # double check eaf between summary stats and ukb data
  # need to output the diagram for each gene region
  plot.bi <- ggplot(snp.bi, aes(x = eaf_ukb, y = eaf)) + # eaf_ukb = eaf in ukb; eaf = eaf in the harmonized summary stats file
    geom_point() +  # Scatter plot of eaf_ukb vs. eaf
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "red") +  # Diagonal reference line
    labs(
      title = "Scatter Plot of EAF for biallelic SNPs (UKB vs Harmonized summary stats file)",
      x = "EAF (UKB)",
      y = "EAF (Harmonized summary stats file)"
    ) +
    scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.1)) +  # x-axis from 0 to 1
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.1)) +  # y-axis from 0 to 1
    theme_minimal()  # Minimal theme for a clean plot
  

  plot.bi
  
  
  # tidy up summary stats file for biallelic snps
  snp.bi1 <- snp.bi %>% 
    mutate(snpid=paste0(chr,":",grch37,"_",ea,"_",nea)) %>% 
    dplyr::select(gene,
                  snpid,
                  rsid,
                  chr,
                  grch37,
                  ea,
                  nea,
                  eaf,
                  maf=maf_sum,
                  b,
                  se,
                  p,
                  n)
  
  head(snp.bi1)
  dim(snp.bi1)
  
  
  #
  # Harmonize triallelic SNPs
  #
  #-------------------------------------------------------------------------------
  
  # ukb data
  snp.tri_ukb <- ukb.meta %>% 
    filter(id %in% snplist.tri) %>%
    mutate(minor_allele=if_else(eaf<0.5,ea,nea),
           major_allele=if_else(eaf>=0.5,ea,nea),
           id_new=paste0(chr,":",grch37,"_",minor_allele,"_",major_allele)) %>% 
    dplyr::select(rsid,
                  chr,
                  grch37,
                  ea_ukb=ea,
                  nea_ukb=nea,
                  eaf_ukb=eaf,
                  maf_ukb=maf,
                  id,
                  id_new)
  
  
  head(snp.tri_ukb)
  dim(snp.tri_ukb)
  
  # >   head(snp.tri_ukb)
  # rsid   chr  grch37 ea_ukb nea_ukb   eaf_ukb   maf_ukb         id         id_new
  # <char> <int>   <int> <char>  <char>     <num>     <num>     <char>         <char>
  # 1:  rs4319415    10 5651351      G       A 0.9480390 0.0519610 10:5651351 10:5651351_A_G
  # 2:  rs4319415    10 5651351      G       C 0.9864570 0.0135430 10:5651351 10:5651351_C_G
  # 3:  rs7073359    10 5758125      C       A 0.5711030 0.4288970 10:5758125 10:5758125_A_C
  # 4:  rs7073359    10 5758125      C       T 0.0099431 0.0099431 10:5758125 10:5758125_C_T
  # 5: rs76602369    10 5801136      T       A 0.9927420 0.0072580 10:5801136 10:5801136_A_T
  # 6: rs76602369    10 5801136      T       C 0.9673620 0.0326380 10:5801136 10:5801136_C_T
  
  
  # summary stats file
  snp.tri_sum <- sum.meta %>% 
    mutate(id=paste0(chr,":",grch37)) %>%
    filter(id %in% snplist.tri) %>%
    mutate(minor_allele=if_else(eaf<0.5,ea,nea),
           major_allele=if_else(eaf>=0.5,ea,nea),
           id_new=paste0(chr,":",grch37,"_",minor_allele,"_",major_allele)) %>% 
    dplyr::select(id,
                  gene,
                  ea_sum=ea,
                  nea_sum=nea,
                  eaf_sum=eaf,
                  maf_sum=maf,
                  b_sum=b,
                  se,
                  p,
                  n,
                  id_new)
  
  head(snp.tri_sum)
  dim(snp.tri_sum)
  
  # >   head(snp.tri_sum)
  # id   gene ea_sum nea_sum eaf_sum maf_sum   b_sum     se        p     n         id_new
  # <char> <char> <char>  <char>   <num>   <num>   <num>  <num>    <num> <int>         <char>
  # 1: 10:5651351  IL2RA      A       G  0.0499  0.0499  0.0072 0.0312 0.818500 10708 10:5651351_A_G
  # 2: 10:5651351  IL2RA      C       G  0.0143  0.0143 -0.0556 0.0600 0.354200  9682 10:5651351_C_G
  # 3: 10:5758125  IL2RA      A       C  0.3299  0.3299  0.0311 0.0181 0.085250  9682 10:5758125_A_C
  # 4: 10:5758125  IL2RA      T       C  0.9893  0.0107  0.1929 0.0668 0.003887 10708 10:5758125_C_T
  # 5: 10:5801136  IL2RA      A       T  0.0072  0.0072 -0.1968 0.0807 0.014680 10708 10:5801136_A_T
  # 6: 10:5801136  IL2RA      T       C  0.9680  0.0320 -0.0334 0.0408 0.412400  9682 10:5801136_C_T
  
  
  # keep the allele pairs with the higher minor allele frequency
  snplist.tri_keep <- snp.tri_ukb %>% 
    arrange(id,desc(maf_ukb)) %>% 
    group_by(id) %>%
    mutate(num=row_number()) %>% 
    ungroup() %>% 
    filter(num==1) %>% 
    pull(id_new)
  
  length(snplist.tri_keep)
  head(snplist.tri_keep)
  
  
  # organize triallelic SNPs
  snp.tri <- snp.tri_ukb %>% 
    filter(id_new %in% snplist.tri_keep) %>% 
    left_join(snp.tri_sum,by="id_new") %>%
    mutate(ea=ea_ukb,
           nea=nea_ukb,
           b=if_else(ea_sum==ea_ukb,b_sum,-1*b_sum),
           eaf=if_else(ea_sum==ea_ukb,eaf_sum,1-eaf_sum),
           maf_df=((maf_sum-maf_ukb)/maf_sum)*100) %>% 
    filter(abs(maf_df)<100) # remove snps with difference in maf between the two datasets > 100%
  
  dim(snp.tri)
  head(snp.tri)
  
  
  # double check eaf between summary stats and ukb data
  # need to output the diagram for each gene region
  plot.tri <- ggplot(snp.tri, aes(x = eaf_ukb, y = eaf)) +
    geom_point() +  # Scatter plot of eaf_ukb vs. eaf
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "red") +  # Diagonal reference line
    labs(
      title = "Scatter Plot of EAF for triallelic SNPs (UKB vs Harmonized summary stats file)",
      x = "EAF (UKB)",
      y = "EAF (Harmonized summary stats file)"
    ) +
    scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.1)) +  # x-axis from 0 to 1
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.1)) +  # y-axis from 0 to 1
    theme_minimal()  # Minimal theme for a clean plot
  
  plot.tri
  
  
  # tidy up triallelic SNPs
  snp.tri1 <- snp.tri %>% 
    mutate(snpid=paste0(chr,":",grch37,"_",ea,"_",nea)) %>% 
    dplyr::select(gene,
                  snpid,
                  rsid,
                  chr,
                  grch37,
                  ea,
                  nea,
                  eaf,
                  maf=maf_sum,
                  b,
                  se,
                  p,
                  n)
  
  head(snp.tri1)
  
  
  
  #
  # combine biallelic and triallelic SNPs
  #
  #-------------------------------------------------------------------------------
  summary.harm <- rbind(snp.bi1,snp.tri1) %>% 
    arrange(grch37)
  
  dim(summary.harm)
  head(summary.harm) 
  
  # >   head(summary.harm) 
  # gene          snpid        rsid   chr  grch37     ea    nea    eaf    maf       b     se      p     n
  # <char>         <char>      <char> <int>   <int> <char> <char>  <num>  <num>   <num>  <num>  <num> <int>
  # 1:  IL2RA 10:5552714_G_C  rs58096923    10 5552714      G      C 0.9550 0.0450 -0.0387 0.0336 0.2494 10708
  # 2:  IL2RA 10:5552715_T_A rs117749969    10 5552715      T      A 0.9891 0.0109  0.0841 0.0663 0.2050 10708
  # 3:  IL2RA 10:5552873_A_G rs540642492    10 5552873      A      G 0.9985 0.0015 -0.1258 0.2025 0.5344  8350
  # 4:  IL2RA 10:5553156_G_A  rs35101827    10 5553156      G      A 0.9987 0.0013  0.2495 0.2186 0.2537 10708
  # 5:  IL2RA 10:5553362_C_G rs183367722    10 5553362      C      G 0.9975 0.0025 -0.1029 0.1546 0.5057 10708
  # 6:  IL2RA 10:5553426_C_T rs563026248    10 5553426      C      T 0.9989 0.0011  0.2152 0.2470 0.3836  8350
  
  
  # save the data
  filename3 <- paste0("data/pQTLs_examples/",gene[i],".RData")
  save(gene.meta,
       summary.harm,
       file = filename3)
  
  
  #
  # combine eaf plots for biallelic and triallelic SNPs (diagnostic plot)
  #
  #-------------------------------------------------------------------------------
  
  plot.comb <- plot_grid(plot.bi, plot.tri, ncol = 1)
  
  filename4 <- paste0(i,"_",gene[i],"_eaf_plot_summaryStats_vs_ukb.pdf")
  
  plot.comb %>% ggsave(filename= filename4,
                       path = "plot/moreGenes/unit_testing/",
                       scale = 1.0,
                       width = 8,
                       height =10,
                       units = "in",
                       dpi = 300)
  
  
  # print out the progress message
  print(paste0(gene[i],": ",i,"/",length(gene)," genes are done"))
  
 
}

  
  
#
# 6) Harmonize LD matrix with summary stats
#
#===============================================================================


setwd("/rds/user/az452/hpc-work/cisMR_iv/")
rm(list=ls())
library(stringr)
library(dplyr)
library(tidyr)
library(data.table)


# load. in the raw summary stats file
#-------------------------------------------------------------------------------
load("data/pQTLs_examples/rdata_moreGenes_R2.RData")


# gene list
gene <- gene.meta %>% 
  pull(gene) %>% 
  unique()


for(i in 1:length(gene)) { # loop through 18 gene regions
  
  #  i <- 1 # gene = IL2RA, from chromosome 10
  
  # load in the summary stats file for the gene region
  #-------------------------------------------------------------------------------
  filename0 <- paste0("data/pQTLs_examples/",gene[i],".RData")
  load(filename0)
  
  head(summary.harm)
  # >  head(summary.harm)
  # gene          snpid        rsid   chr  grch37     ea    nea    eaf    maf       b     se      p     n
  # <char>         <char>      <char> <int>   <int> <char> <char>  <num>  <num>   <num>  <num>  <num> <int>
  # 1:  IL2RA 10:5552714_G_C  rs58096923    10 5552714      G      C 0.9550 0.0450 -0.0387 0.0336 0.2494 10708
  # 2:  IL2RA 10:5552715_T_A rs117749969    10 5552715      T      A 0.9891 0.0109  0.0841 0.0663 0.2050 10708
  # 3:  IL2RA 10:5552873_A_G rs540642492    10 5552873      A      G 0.9985 0.0015 -0.1258 0.2025 0.5344  8350
  # 4:  IL2RA 10:5553156_G_A  rs35101827    10 5553156      G      A 0.9987 0.0013  0.2495 0.2186 0.2537 10708
  # 5:  IL2RA 10:5553362_C_G rs183367722    10 5553362      C      G 0.9975 0.0025 -0.1029 0.1546 0.5057 10708
  # 6:  IL2RA 10:5553426_C_T rs563026248    10 5553426      C      T 0.9989 0.0011  0.2152 0.2470 0.3836  8350
  
  dim(summary.harm)
  # >   dim(summary.harm)
  # [1] 6721   13
  
  
  # load in the ld matrix
  #-------------------------------------------------------------------------------
  filename1 <- paste0("data/pQTLs_examples/",gene[i],"_ld.ld")
  ld <- fread(filename1,
              header = F,
              sep = "\t") %>% as.data.frame()
  
  dim(ld)
  # >   dim(ld)
  # [1] 6725 6725
  
  ld[1:5,1:5]
  # V1          V2          V3           V4           V5
  # 1:  1.00000000 -0.02199290 -0.00939800 -0.009264850 -0.009964440
  # 2: -0.02199290  1.00000000 -0.00510940 -0.004834990 -0.004477650
  # 3: -0.00939800 -0.00510940  1.00000000 -0.003343100 -0.003723420
  # 4: -0.00926485 -0.00483499 -0.00334310  1.000000000 -0.000593747
  # 5: -0.00996444 -0.00447765 -0.00372342 -0.000593747  1.000000000
  
  
  # load in the snp meta data for the LD matrix 
  #-------------------------------------------------------------------------------
  filename2 <- paste0("data/pQTLs_examples/",gene[i],"_plink.bim")
  ukb.meta <- fread(filename2,
                    header=F,
                    sep="\t")
  
  ukb.meta1 <- ukb.meta %>% 
    rename(chr=V1,
           rsid=V2,
           grch37=V4,
           ea=V5,
           nea=V6) %>% 
    mutate(snpid=paste0(chr,":",grch37,"_",ea,"_",nea)) %>% 
    dplyr::select(snpid,
                  rsid,
                  chr,
                  grch37,
                  ea,
                  nea)
  
  head(ukb.meta1)
  # >   head(ukb.meta1)
  # snpid        rsid   chr  grch37     ea    nea
  # <char>      <char> <int>   <int> <char> <char>
  # 1: 10:5552714_G_C  rs58096923    10 5552714      G      C
  # 2: 10:5552715_T_A rs117749969    10 5552715      T      A
  # 3: 10:5552873_A_G rs540642492    10 5552873      A      G
  # 4: 10:5553156_G_A  rs35101827    10 5553156      G      A
  # 5: 10:5553362_C_G rs183367722    10 5553362      C      G
  # 6: 10:5553426_C_T rs563026248    10 5553426      C      T
  
  dim(ukb.meta1)
  # >   dim(ukb.meta1)
  # [1] 6725    6
  
  
  # add snpid to the ld matrix
  colnames(ld) <- ukb.meta1$snpid
  rownames(ld) <- ukb.meta1$snpid
  
  dim(ld)
  # >   dim(ld)
  # [1] 6725 6725
  
  ld[1:5,1:5]
  # >   ld[1:5,1:5]
  # 10:5552714_G_C 10:5552715_T_A 10:5552873_A_G 10:5553156_G_A 10:5553362_C_G
  # 10:5552714_G_C     1.00000000    -0.02199290    -0.00939800   -0.009264850   -0.009964440
  # 10:5552715_T_A    -0.02199290     1.00000000    -0.00510940   -0.004834990   -0.004477650
  # 10:5552873_A_G    -0.00939800    -0.00510940     1.00000000   -0.003343100   -0.003723420
  # 10:5553156_G_A    -0.00926485    -0.00483499    -0.00334310    1.000000000   -0.000593747
  # 10:5553362_C_G    -0.00996444    -0.00447765    -0.00372342   -0.000593747    1.000000000
  
  
  # subset relevant ld matrix based on harmonized summary stats file
  #-------------------------------------------------------------------------------
  snplist <- summary.harm %>% 
    pull(snpid)
  
  head(snplist)
  # >   head(snplist)
  # [1] "10:5552714_G_C" "10:5552715_T_A" "10:5552873_A_G" "10:5553156_G_A" "10:5553362_C_G" "10:5553426_C_T"
  
  
  ld1 <- ld[snplist,snplist]
  
  dim(ld1)
  # >   dim(ld1)
  # [1] 6721 6721
  
  ld1[1:5,1:5]
  # >   ld1[1:5,1:5]
  # 10:5552714_G_C 10:5552715_T_A 10:5552873_A_G 10:5553156_G_A 10:5553362_C_G
  # 10:5552714_G_C     1.00000000    -0.02199290    -0.00939800   -0.009264850   -0.009964440
  # 10:5552715_T_A    -0.02199290     1.00000000    -0.00510940   -0.004834990   -0.004477650
  # 10:5552873_A_G    -0.00939800    -0.00510940     1.00000000   -0.003343100   -0.003723420
  # 10:5553156_G_A    -0.00926485    -0.00483499    -0.00334310    1.000000000   -0.000593747
  # 10:5553362_C_G    -0.00996444    -0.00447765    -0.00372342   -0.000593747    1.000000000
  
  
  # check snp order in ld and summary stats
  ck <- bind_cols(snpid_sum=summary.harm$snpid,snpid_ld=colnames(ld1)) %>% 
    mutate(check=if_else(snpid_sum==snpid_ld,1,0))
  
  table(ck$check)
  # >   table(ck$check)
  # 1 
  # 6721 
  
  
  # rename the objects
  ld <- ld1
  
  
  # save the data
  filename3 <- paste0("data/pQTLs_examples/",gene[i],".RData")
  save(gene.meta,
       summary.harm,
       ld,
       ck,
       file = filename3)
  
  
  # print out the progress message
  print(paste0(gene[i],": ",i,"/",length(gene)," genes are done"))
  
  
}



#
# 7) check harmonized datasets across all 18 gene regions
#
#===============================================================================

setwd("/rds/user/az452/hpc-work/cisMR_iv/")
rm(list=ls())
library(stringr)
library(dplyr)
library(tidyr)
library(data.table)


# load. in the raw summary stats file
#-------------------------------------------------------------------------------
load("data/pQTLs_examples/rdata_moreGenes_R2.RData")


# gene list
gene <- gene.meta %>% 
  pull(gene) %>% 
  unique()


for(i in 1:length(gene)) { # loop through 18 gene regions
  
  
  # load in the summary stats file for the gene region
  #-------------------------------------------------------------------------------
  filename0 <- paste0("data/pQTLs_examples/",gene[i],".RData")
  load(filename0)
  
  
  # print out the progress message
  print(paste0("check for ",gene[i],": ",i,"/",length(gene)))
  
  # check
  print(table(ck$check))
  
  # check, 1 = snpid in the same position is the same between summary stats file and ld file 
  # check, 0 = snpid in the same position is different between summary stats file and ld file
  
}
  



#===============================================================================
#
# script for processing R2 and MR results for Haptoglobin
#
#===============================================================================


rm(list=ls())
setwd("/home/az452/rds/hpc-work/cisMR_iv")
library(tidyr)
library(dplyr)
library(data.table)
library(ggplot2)
library(ggrepel)
library(patchwork)
library(cowplot)


# load the results 
load("data/haptoglobin/rdata_haptoglobin_R2_20241023.RData")


# plot graph for the pruning approach
#===============================================================================


# Create the main plot
prune.plot <- prune.R2 %>%
  ggplot(mapping = aes(x = r2_thres, y = R2sd_per)) +
  geom_line() +
  geom_point() +
  labs(x = "r2 threshold", y = "Variance explained, R2 (%)") +
  geom_text_repel(aes(label = nsnp), size = 3, nudge_y = 3, max.overlaps = 10, force = 1) +
  scale_x_continuous(breaks = seq(0, 0.8, by = 0.04), limits = c(0, 0.8)) +
  scale_y_continuous(breaks = seq(0, 100, by = 10), limits = c(0, 100)) +
  ggtitle("Pruning approach") +
  theme(plot.title = element_text(hjust = 0, face = "bold", size = 12))

prune.plot


# save the plot
prune.plot  %>% ggsave(filename="haptoglobin_prune_20241023.pdf",
                       path = "plot/haptoglobin",
                       scale = 1.0,
                       width = 10,
                       height = 6,
                       units = "in",
                       dpi = 300)



# plot graph for the cojo
#===============================================================================

rm(list=ls())
setwd("/home/az452/rds/hpc-work/cisMR_iv")
library(tidyr)
library(dplyr)
library(data.table)
library(ggplot2)
library(ggrepel)
library(patchwork)
library(cowplot)


# load the results 
load("data/haptoglobin/rdata_haptoglobin_R2_20241023.RData")


# plot the graph

custom_labeller <- as_labeller(c(`5e-08` = "P cutoff=5e-08", `0.001` = "P cutoff=0.001", `0.5` = "P cutoff=0.5 (--cojo-top-SNPs)"))

cojo.plot <- cojo.R2 %>%
  ggplot(mapping = aes(x = collinear, y = R2sd_per)) +
  geom_line() +
  geom_point() +
  labs(x = "Collinear R2 threshold", y = "Variance explained, R2 (%)") +
  geom_text(aes(label = snpnum), vjust = -0.5, hjust = 0.5, size = 3) +
  scale_x_continuous(breaks = seq(0.1, 0.9, by = 0.1), limits = c(0.1, 0.9)) +
  scale_y_continuous(breaks = seq(0, 100, by = 20), limits = c(0, 100)) +
  ggtitle("COJO apporach") +
  theme(plot.title = element_text(hjust = 0, face = "bold", size = 12))+
  facet_wrap(~ p_cutoff, ncol = 1, labeller = custom_labeller)

cojo.plot


# save the plot
cojo.plot  %>% ggsave(filename="haptoglobin_cojo_20241023.pdf",
                      path = "plot/haptoglobin",
                      scale = 1.0,
                      width = 10,
                      height = 6,
                      units = "in",
                      dpi = 300)


# p cut off = 0.001

cojo.plot <- cojo.R2 %>%
  filter(p_cutoff==0.001) %>% 
  ggplot(mapping = aes(x = collinear, y = R2sd_per)) +
  geom_line() +
  geom_point() +
  labs(x = "Collinear R2 threshold", y = "Variance explained, R2 (%)") +
  geom_text(aes(label = snpnum), vjust = -0.5, hjust = 0.5, size = 3) +
  scale_x_continuous(breaks = seq(0.1, 0.9, by = 0.1), limits = c(0.1, 0.9)) +
  scale_y_continuous(breaks = seq(40, 100, by = 20), limits = c(38, 100)) +
  ggtitle("COJO apporach") +
  theme(plot.title = element_text(hjust = 0, face = "bold", size = 12))

cojo.plot



# plot graph for PCA
#===============================================================================

rm(list=ls())
setwd("/home/az452/rds/hpc-work/cisMR_iv")
library(tidyr)
library(dplyr)
library(data.table)
library(ggplot2)
library(ggrepel)
library(patchwork)
library(cowplot)


# load the results 
load("data/haptoglobin/rdata_haptoglobin_R2_20241023.RData")


# # plot the graph
# pca.plot <- pca.R2 %>%
#   ggplot(mapping = aes(x = ldvar_spec, y = R2_per)) +
#   geom_line() +
#   geom_point() +
#   labs(x = "Variance of genetic data explained by PCs (%)", y = "Variance explained, R2 (%)") +
#   geom_text_repel(aes(label = nPCs), size = 3, nudge_y = 0.5, max.overlaps = 10, force = 1) +
#   scale_x_continuous(breaks = seq(90.0, 100, by = 1), limits = c(90, 100)) +
#   scale_y_continuous(breaks = seq(0, 100, by = 10), limits = c(0, 100)) +
#   ggtitle("PCA approach") +
#   theme(plot.title = element_text(hjust = 0, face = "bold", size = 12))
# 
# pca.plot
# 
# # save the plot
# pca.plot  %>% ggsave(filename="haptoglobin_pca_20241023_new.pdf",
#                      path = "plot/haptoglobin",
#                      scale = 1.0,
#                      width = 8,
#                      height = 5,
#                      units = "in",
#                      dpi = 300)

pca.plot <- pca.R2 %>%
  ggplot(mapping = aes(x = ldvar_spec, y = R2_per)) +
  geom_line() +
  geom_point() +
  labs(x = "Variance of genetic data explained by PCs (%)", y = "Variance explained, R2 (%)") +
  geom_text_repel(aes(label = nPCs), size = 3, nudge_y = 0.5, max.overlaps = 10, force = 1) +
  scale_x_continuous(
    breaks = c(seq(90, 99, by = 1), c(99, 99.4, 99.8)), 
    limits = c(90, 100)
  ) +
  scale_y_continuous(breaks = seq(0, 100, by = 10), limits = c(0, 100)) +
  ggtitle("PCA approach") +
  theme(plot.title = element_text(hjust = 0, face = "bold", size = 12))


pca.plot


# save the plot
pca.plot  %>% ggsave(filename="haptoglobin_pca_20241023.pdf",
                     path = "plot/haptoglobin",
                     scale = 1.0,
                     width = 10,
                     height = 6,
                     units = "in",
                     dpi = 300)




#
# combined R2 graph for haptoglobin using 4 IV selection strategies (10/12/2024)
#
#======================================================================================


rm(list=ls())

# Set working directory (optional)
setwd("/home/az452/rds/hpc-work/cisMR_iv")

# Load libraries
library(tidyr)
library(dplyr)
library(data.table)
library(ggplot2)
library(ggrepel)
library(patchwork)
library(cowplot)

# Load results
load("data/haptoglobin/rdata_haptoglobin_R2_20241023.RData")

# Extract required values
cojo <- cojo.p001.R2 %>% 
  filter(collinear == 0.1) %>% 
  pull(R2sd_per)

susie <- susie.R2 %>% pull(R2)

# Prepare PCA data
pca_data <- pca.R2 %>%
  mutate(x_trans = (ldvar_spec - 90) / 10 * 0.8)

# Define line and shape scale values
linetype_values <- c("Pruning" = "solid", 
                     "PCA" = "dashed", 
                     "COJO" = "dotted", 
                     "SuSiE" = "dotdash")

shape_values <- c("Pruning" = 16, "PCA" = 17)

# Create the combined plot
combined_plot <- ggplot() +
  # Pruning
  geom_line(data = prune.R2, aes(x = r2_thres, y = R2sd_per, linetype = "Pruning"), color = "black") +
  geom_point(data = prune.R2, aes(x = r2_thres, y = R2sd_per, shape = "Pruning"), color = "black") +
  
  # PCA
  geom_line(data = pca_data, aes(x = x_trans, y = R2_per, linetype = "PCA"), color = "black") +
  geom_point(data = pca_data, aes(x = x_trans, y = R2_per, shape = "PCA"), color = "black") +
  
  # Horizontal lines for COJO and SuSiE
  geom_hline(aes(yintercept = cojo, linetype = "COJO"), color = "black", linewidth = 0.8) +
  geom_hline(aes(yintercept = susie, linetype = "SuSiE"), color = "black", linewidth = 0.6) +
  
  # Axis and labels
  labs(x = "r2 threshold for pruning",
       y = "Variance explained, R2 (%)",
       linetype = "Method") +
  
  # Secondary x-axis for PCA
  scale_x_continuous(
    breaks = seq(0, 0.8, by = 0.04),
    limits = c(0, 0.8),
    sec.axis = sec_axis(
      trans = ~ . * 10 / 0.8 + 90, 
      name = "Variance of genetic data explained by PCs (%)",
      breaks = c(seq(90, 99, by = 1), 99.4, 99.8)
    )
  ) +
  
  # Y-axis scale
  scale_y_continuous(breaks = seq(0, 100, by = 10), limits = c(0, 100)) +
  
  # Manual scales
  scale_shape_manual(values = shape_values) +
  scale_linetype_manual(values = linetype_values) +
  
  # Remove shape legend
  guides(shape = FALSE) +
  
  # Theme adjustments
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    axis.title.x.bottom = element_text(color = "black"),
    axis.title.x.top = element_text(color = "black"),
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.title = element_text(face = "bold")
  )

# Display combined plot
print(combined_plot)

# Save the plot
ggsave(filename = "haptoglobin_combined_20241210.pdf",
       plot = combined_plot,
       path = "plot/haptoglobin",
       scale = 0.9,
       width = 11,
       height = 6,
       units = "in",
       dpi = 300)



#
# combined R2 graph for haptoglobin using 4 IV selection strategies (10/12/2024) version 2
#
#===========================================================================================

rm(list=ls())
setwd("/home/az452/rds/hpc-work/cisMR_iv")
library(tidyr)
library(dplyr)
library(data.table)
library(ggplot2)
library(ggrepel)
library(patchwork)
library(cowplot)


# load the results 
load("data/haptoglobin/rdata_haptoglobin_R2_20241023.RData")

# Combine plots with shared y-axis and dual x-axes
combined_plot <- ggplot() +
  # Pruning approach plot on primary x-axis
  geom_line(data = prune.R2, aes(x = r2_thres, y = R2sd_per), color = "blue") +
  geom_point(data = prune.R2, aes(x = r2_thres, y = R2sd_per), color = "blue") +
  geom_text_repel(data = prune.R2, aes(x = r2_thres, y = R2sd_per, label = nsnp), 
                  size = 3, nudge_y = 3, max.overlaps = 10, force = 1, color = "blue") +
  
  # PCA approach plot on secondary x-axis (transformed to align with primary axis range)
  geom_line(data = pca.R2, aes(x = (ldvar_spec - 90) / 10 * 0.8, y = R2_per), color = "red") +
  geom_point(data = pca.R2, aes(x = (ldvar_spec - 90) / 10 * 0.8, y = R2_per), color = "red") +
  geom_text_repel(data = pca.R2, aes(x = (ldvar_spec - 90) / 10 * 0.8, y = R2_per, label = nPCs), 
                  size = 3, nudge_y = 0.5, max.overlaps = 10, force = 1, color = "red") +
  
  # Axis labels and titles
  labs(
    x = "r2 threshold (Pruning approach)",
    y = "Variance explained, R2 (%)"
  ) +
  
  # Secondary x-axis for PCA data
  scale_x_continuous(
    breaks = seq(0, 0.8, by = 0.04), 
    limits = c(0, 0.8),
    sec.axis = sec_axis(
      trans = ~ . * 10 / 0.8 + 90, 
      name = "Variance of genetic data explained by PCs (%)",
      breaks = c(seq(90, 99, by = 1), 99.4, 99.8)
    )
  ) +
  
  # y-axis limits and breaks
  scale_y_continuous(breaks = seq(0, 100, by = 10), limits = c(0, 100)) +
  
  # Titles and theme adjustments
  ggtitle("R2 using 4 IV selection algorithm") +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    axis.title.x.bottom = element_text(color = "blue"),
    axis.title.x.top = element_text(color = "red")
  )

# Display combined plot
print(combined_plot)







# plot locus plot for Haptoglobin
#===============================================================================

rm(list=ls())
setwd("/home/az452/rds/hpc-work/cisMR_iv")
library(tidyr)
library(dplyr)
library(data.table)
library(ggplot2)
library(locuszoomr)
library(EnsDb.Hsapiens.v75)


# load in the main dataset
load("data/haptoglobin/rdata_phenotypes_haptoglobin_clean.RData")



# rename column names
#----------------------------
snp.exp1 <- snp.exp %>% 
  dplyr::rename(chrom=chr,
                pos=grch37,
                effect_allele=ea,
                other_allele=nea)

# get r2 (reference to the lead snp)
#-----------------------------------------

# locate the lead snp (snp with the smallest p value)
snp.exp1$zstat <- abs(snp.exp1$beta/snp.exp1$se)
snp.exp1[which.max(snp.exp1$zstat),]

# get r2 from ld matrix
ld <- as.matrix(ldmatrix[["ldmatrix.all"]])
snp.exp1$r2 <- (ld[,which.max(snp.exp1$zstat)])^2

head(snp.exp1)

# locus plot
loc <- locus(data = snp.exp1, gene = 'HP', flank = 5e5,LD="r2",
             ens_db = "EnsDb.Hsapiens.v75")
summary(loc)
locus_plot(loc, highlight = 'HP', labels ="index")


#
# check using steve's data
#============================================

rm(list=ls())
setwd("/home/az452/rds/hpc-work/cisMR_iv")
library(tidyr)
library(dplyr)
library(data.table)
library(ggplot2)
library(locuszoomr)
library(EnsDb.Hsapiens.v75)


# load in steve's data
load("/rds/user/az452/hpc-work/cisMR_iv/data/haptoglobin/all_dat.RData")

# load in meta data
meta <- read.csv("data/haptoglobin/dat_all.csv")

head(dat[1:10,1:10])
head(meta)


# get r2
## locate snps with the smalles0t p value
dat$zstats <- abs(dat$bx/dat$bxse)
dat$r2 <- (dat[,which.max(dat$zstats)+4])^2
summary(dat$r2)

## select relevant data
dat1 <- dat %>% 
  dplyr::select(beta=bx,
                se=bxse,
                r2)

meta1 <- meta %>% 
  dplyr::select(chrom=chromosome,
                pos=base_pair_location,
                rsid=variant_id,
                other_allele,
                effect_allele,
                p=p_value)

head(meta1)

dat.all <- cbind(meta1,dat1)
head(dat.all)


# locus plot
loc <- locus(data = dat.all, gene = 'HP', flank = 5e5,LD="r2",
             ens_db = "EnsDb.Hsapiens.v75")
summary(loc)
locus_plot(loc, highlight = 'HP', labels ="index")





#
#  plot MR estimates using different approach
#
#############################################################################################


rm(list=ls())
setwd("/home/az452/rds/hpc-work/cisMR_iv")
library(tidyr)
library(dplyr)
library(data.table)
library(ggplot2)
library(ggrepel)
library(patchwork)
library(cowplot)


# load the results 
load("data/haptoglobin/rdata_haptoglobin_R2_20241023.RData")


# MR estimates: plot graph for the pruning approach
#===============================================================================


# pruning + rbc
#-------------------------------------------------

# organize the data
outlist <- unique(prune.mr$outcome)
dat <- prune.mr[prune.mr$outcome == outlist[1],]

title <- paste0("Pruning approach (Haptoglobin -> ",outlist[1],")")
ytitle <- paste0("MR estiamte (",outlist[1],")")

# create the plot
pruneMR.plot1 <- dat %>%
  ggplot(mapping = aes(x = r2_thres, y = beta)) +
  geom_line() +  # Line connecting points
  geom_point() + # Data points
  geom_errorbar(aes(ymin = lci, ymax = uci), width = 0) + # Adding confidence intervals
  labs(x = "r2 threshold", y = ytitle) +
  scale_x_continuous(breaks = seq(0, 0.8, by = 0.04), limits = c(0, 0.8)) +
  scale_y_continuous(breaks = seq(-0.02, 0, by = 0.002), limits = c(-0.02, 0)) +
  ggtitle(title) +
  theme(plot.title = element_text(hjust = 0, face = "bold", size = 12))

pruneMR.plot1


# pruning + platelet
#-------------------------------------------------

# organize the data
outlist <- unique(prune.mr$outcome)
dat <- prune.mr[prune.mr$outcome == outlist[2],]

title <- paste0("Pruning approach (Haptoglobin -> ",outlist[2],")")
ytitle <- paste0("MR estiamte (",outlist[2],")")

# create the plot
pruneMR.plot2 <- dat %>%
  ggplot(mapping = aes(x = r2_thres, y = beta)) +
  geom_line() +  # Line connecting points
  geom_point() + # Data points
  geom_errorbar(aes(ymin = lci, ymax = uci), width = 0) + # Adding confidence intervals
  labs(x = "r2 threshold", y = ytitle) +
  scale_x_continuous(breaks = seq(0, 0.8, by = 0.04), limits = c(0, 0.8)) +
  scale_y_continuous(breaks = seq(0, 1.6, by = 0.2), limits = c(0, 1.6)) +
  ggtitle(title) +
  theme(plot.title = element_text(hjust = 0, face = "bold", size = 12))

pruneMR.plot2



# MR estimates: plot graph for the cojo approach
#===============================================================================


# cojo + rbc
#-------------------------------------------------

# organize the data
outlist <- unique(cojo.p001.mr$outcome)
dat <- cojo.p001.mr[cojo.p001.mr$outcome == outlist[1],]

title <- paste0("COJO approach (Haptoglobin -> ",outlist[1],")")
ytitle <- paste0("MR estiamte (",outlist[1],")")

# create the plot
cojoMR.plot1 <- dat %>%
  ggplot(mapping = aes(x = collinear, y = beta)) +
  geom_line() +  # Line connecting points
  geom_point() + # Data points
  geom_errorbar(aes(ymin = lci, ymax = uci), width = 0) + # Adding confidence intervals
  labs(x = "collinear", y = ytitle) +
  scale_x_continuous(breaks = seq(0.1, 0.9, by = 0.1), limits = c(0.1, 0.9)) +
  scale_y_continuous(breaks = seq(-0.02, 0, by = 0.002), limits = c(-0.02, 0)) +
  ggtitle(title) +
  theme(plot.title = element_text(hjust = 0, face = "bold", size = 12))

cojoMR.plot1


# cojo + platelet
#-------------------------------------------------

# organize the data
outlist <- unique(cojo.p001.mr$outcome)
dat <- cojo.p001.mr[cojo.p001.mr$outcome == outlist[2],]

title <- paste0("COJO approach (Haptoglobin -> ",outlist[2],")")
ytitle <- paste0("MR estiamte (",outlist[2],")")

# create the plot
cojoMR.plot2 <- dat %>%
  ggplot(mapping = aes(x = collinear, y = beta)) +
  geom_line() +  # Line connecting points
  geom_point() + # Data points
  geom_errorbar(aes(ymin = lci, ymax = uci), width = 0) + # Adding confidence intervals
  labs(x = "collinear", y = ytitle) +
  scale_x_continuous(breaks = seq(0.1, 0.9, by = 0.1), limits = c(0.1, 0.9)) +
  scale_y_continuous(breaks = seq(0, 1.6, by = 0.2), limits = c(0, 1.6)) +
  ggtitle(title) +
  theme(plot.title = element_text(hjust = 0, face = "bold", size = 12))

cojoMR.plot2




# MR estimates: plot graph for the PCA approach
#===============================================================================


# pca + rbc
#-------------------------------------------------

# organize the data
outlist <- unique(pca.mr$outcome)
dat <- pca.mr[pca.mr$outcome == outlist[1],]

title <- paste0("PCA approach (Haptoglobin -> ",outlist[1],")")
ytitle <- paste0("MR estiamte (",outlist[1],")")

# create the plot
pcaMR.plot1 <- dat %>%
  ggplot(mapping = aes(x = ldvar_spec, y = beta)) +
  geom_line() +  # Line connecting points
  geom_point() + # Data points
  geom_errorbar(aes(ymin = lci, ymax = uci), width = 0) + # Adding confidence intervals
  labs(x = "Variance of genetic data explained by PCs (%)", y = ytitle) +
  scale_x_continuous(
    breaks = c(seq(90, 99, by = 1), c(99, 99.4, 99.8)), 
    limits = c(90, 100)
  )+
  scale_y_continuous(breaks = seq(-0.02, 0, by = 0.002), limits = c(-0.02, 0)) +
  ggtitle(title) +
  theme(plot.title = element_text(hjust = 0, face = "bold", size = 12))

pcaMR.plot1


# pca + platelet
#-------------------------------------------------

# organize the data
outlist <- unique(pca.mr$outcome)
dat <- pca.mr[pca.mr$outcome == outlist[2],]

title <- paste0("PCA approach (Haptoglobin -> ",outlist[2],")")
ytitle <- paste0("MR estiamte (",outlist[2],")")

# create the plot
pcaMR.plot2 <- dat %>%
  ggplot(mapping = aes(x = ldvar_spec, y = beta)) +
  geom_line() +  # Line connecting points
  geom_point() + # Data points
  geom_errorbar(aes(ymin = lci, ymax = uci), width = 0) + # Adding confidence intervals
  labs(x = "Variance of genetic data explained by PCs (%)", y = ytitle) +
  scale_x_continuous(
    breaks = c(seq(90, 99, by = 1), c(99, 99.4, 99.8)), 
    limits = c(90, 100)
  )+
  scale_y_continuous(breaks = seq(0, 1.6, by = 0.2), limits = c(0, 1.6)) +
  ggtitle(title) +
  theme(plot.title = element_text(hjust = 0, face = "bold", size = 12))

pcaMR.plot2




# combined graph for rbc
#---------------------------------------
rbc.plot <- plot_grid(pruneMR.plot1,
                      cojoMR.plot1,
                      pcaMR.plot1,
                      ncol = 1)


rbc.plot


# save the plot
rbc.plot  %>% ggsave(filename="haptoglobin_rbc_mr_20241120.pdf",
                     path = "plot/haptoglobin",
                     scale = 1.0,
                     width = 10,
                     height = 10,
                     units = "in",
                     dpi = 300)


# combined graph for platelet
#---------------------------------------
platelet.plot <- plot_grid(pruneMR.plot2,
                           cojoMR.plot2,
                           pcaMR.plot2,
                           ncol = 1)

platelet.plot


platelet.plot  %>% ggsave(filename="haptoglobin_platelet_mr_20241120.pdf",
                          path = "plot/haptoglobin",
                          scale = 1.0,
                          width = 10,
                          height = 10,
                          units = "in",
                          dpi = 300)




#
# Plot a combined plot for MR estimates using different approach
#
#############################################################################################


rm(list=ls())
setwd("/home/az452/rds/hpc-work/cisMR_iv")
library(tidyr)
library(dplyr)
library(data.table)
library(ggplot2)
library(ggrepel)
library(patchwork)
library(cowplot)



# load the results 
load("data/haptoglobin/rdata_haptoglobin_R2_20241023.RData")


#
# summarize the graph for rbc
#
#-------------------------------------------------------------------------------

# organize the data
outlist <- unique(prune.mr$outcome)

#title <- paste0("MR of Haptoglobin on ", outlist[1])
#ytitle <- paste0("MR estimate (", outlist[1], ")")
ytitle <- paste0("MR estimate")

prune.mr1 <- prune.mr[prune.mr$outcome == outlist[1], ]
cojo.p001.mr1 <- cojo.p001.mr[cojo.p001.mr$outcome == outlist[1], ]
susie.mr1 <- susie.mr[susie.mr$outcome == outlist[1], ]
pca.mr1 <- pca.mr[pca.mr$outcome == outlist[1], ]

# results for COJO
cojo <- cojo.p001.mr1 %>% 
  filter(collinear == 0.1)

# results for SuSiE
susie <- susie.mr1

# Base combined plot
combined.plot1 <- ggplot() +
  # Pruning approach (primary x-axis)
  geom_line(data = prune.mr1, aes(x = r2_thres, y = beta, linetype = "Pruning"), color = "black") +
  geom_point(data = prune.mr1, aes(x = r2_thres, y = beta, shape = "Pruning"), color = "black") +
  geom_errorbar(data = prune.mr1, aes(x = r2_thres, ymin = lci, ymax = uci), width = 0) +
  
  # PCA approach (secondary x-axis)
  geom_line(data = pca.mr1, aes(x = (ldvar_spec - 90) / 10 * 0.8, y = beta, linetype = "PCA"), color = "black") +
  geom_point(data = pca.mr1, aes(x = (ldvar_spec - 90) / 10 * 0.8, y = beta, shape = "PCA"), color = "black") +
  geom_errorbar(data = pca.mr1, aes(x = (ldvar_spec - 90) / 10 * 0.8, ymin = lci, ymax = uci), width = 0) +
  
  # Horizontal lines for COJO and SuSiE
  geom_hline(aes(yintercept = cojo$beta, linetype = "COJO"), color = "black", linewidth = 0.8) +
  geom_hline(aes(yintercept = susie$beta, linetype = "SuSiE"), color = "black", linewidth = 0.8) +
  
  # Axis labels and titles
  labs(
    x = "r2 threshold for pruning",
    y = ytitle,
    shape = "Method",
    linetype = "Method"
  ) +
  
  # Secondary x-axis for PCA data
  scale_x_continuous(
    breaks = seq(0, 0.8, by = 0.04),
    limits = c(0, 0.8),
    sec.axis = sec_axis(
      trans = ~ . * 10 / 0.8 + 90,
      name = "Variance of genetic data explained by PCs (%)",
      breaks = c(seq(90, 99, by = 1), 99.4, 99.8)
    )
  ) +
  
  # y-axis limits and breaks
  scale_y_continuous(breaks = seq(-0.018, -0.004, by = 0.002), limits = c(-0.018, -0.004)) +
  
  # Title and manual scales
  ggtitle("") +
  scale_shape_manual(values = c("Pruning" = 16, "PCA" = 17)) +
  scale_linetype_manual(values = c("Pruning" = "solid", "PCA" = "dashed", "COJO" = "dotted", "SuSiE" = "dotdash")) +
  
  # Remove shape legend
  guides(shape = FALSE) +
  
  # Theme adjustments
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    axis.title.x.bottom = element_text(color = "black"),
    axis.title.x.top = element_text(color = "black"),
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.title = element_text(face = "bold")
  )

# display combined plot
print(combined.plot1)


# Save the plot
ggsave(filename = "haptoglobin_rbc_20241210.pdf",
       plot = combined.plot1,
       path = "plot/haptoglobin",
       scale = 0.9,
       width = 11,
       height = 6,
       units = "in",
       dpi = 300)





#
# summarize the graph for platelet
#
#-------------------------------------------------------------------------------


# organize the data
outlist <- unique(prune.mr$outcome)

#title <- paste0("MR of Haptoglobin on ",outlist[2])
# ytitle <- paste0("MR estiamte (",outlist[2],")")
ytitle <- paste0("MR estimate")


prune.mr2 <- prune.mr[prune.mr$outcome == outlist[2],]
cojo.p001.mr2 <- cojo.p001.mr[cojo.p001.mr$outcome == outlist[2],]
susie.mr2 <- susie.mr[susie.mr$outcome == outlist[2], ]
pca.mr2 <- pca.mr[pca.mr$outcome == outlist[2],]


# results for COJO
cojo <- cojo.p001.mr2 %>% 
  filter(collinear==0.1)

# results for SuSiE
susie <- susie.mr2


# Base combined plot
combined.plot2 <- ggplot() +
  # Pruning approach plot on primary x-axis with dot shape
  geom_line(data = prune.mr2, aes(x = r2_thres, y = beta, linetype = "Pruning"), color = "black") +
  geom_point(data = prune.mr2, aes(x = r2_thres, y = beta, shape = "Pruning"), color = "black") +
  geom_errorbar(data = prune.mr2, aes(x = r2_thres, ymin = lci, ymax = uci), width = 0) + # Adding confidence intervals
  
  # PCA approach plot on secondary x-axis with triangle shape
  geom_line(data = pca.mr2, aes(x = (ldvar_spec - 90) / 10 * 0.8, y = beta, linetype = "PCA"), color = "black") +
  geom_point(data = pca.mr2, aes(x = (ldvar_spec - 90) / 10 * 0.8, y = beta, shape = "PCA"), color = "black") +
  geom_errorbar(data = pca.mr2, aes(x = (ldvar_spec - 90) / 10 * 0.8, ymin = lci, ymax = uci), width = 0) + # Adding confidence intervals
  
  
  # Add the short-dashed horizontal line at y = cojo
  geom_hline(aes(yintercept = cojo$beta, linetype = "COJO"), color = "black", linewidth = 0.8) +
  geom_hline(aes(yintercept = susie$beta, linetype = "SuSiE"), color = "black", linewidth = 0.8) +
  
  
  # Axis labels and titles
  labs(
    x = "r2 threshold for pruning",
    y = ytitle,
    shape = "Method",
    linetype = "Method"
  ) +
  
  # Secondary x-axis for PCA data
  scale_x_continuous(
    breaks = seq(0, 0.8, by = 0.04), 
    limits = c(0, 0.8),
    sec.axis = sec_axis(
      trans = ~ . * 10 / 0.8 + 90, 
      name = "Variance of genetic data explained by PCs (%)",
      breaks = c(seq(90, 99, by = 1), 99.4, 99.8)
    )
  ) +
  
  # y-axis limits and breaks
  scale_y_continuous(breaks = seq(0, 1.6, by = 0.2), limits = c(0, 1.6)) +
  
  # Titles and theme adjustments
  ggtitle("") +
  scale_shape_manual(values = c("Pruning" = 16, "PCA" = 17)) +  # Dot for Pruning, Triangle for PCA
  scale_linetype_manual(values = c("Pruning" = "solid", "PCA" = "dashed", "COJO" = "dotted", "SuSiE" = "dotdash")) +
  
  # Remove shape legend
  guides(shape = FALSE) +
  
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    axis.title.x.bottom = element_text(color = "black"),
    axis.title.x.top = element_text(color = "black"),
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.title = element_text(face = "bold")
  )


# Display combined plot
print(combined.plot2)


# Save the plot
ggsave(filename = "haptoglobin_platelet_20241210.pdf",
       plot = combined.plot2,
       path = "plot/haptoglobin",
       scale = 0.9,
       width = 11,
       height = 6,
       units = "in",
       dpi = 300)



#
# Organize MR estimates (26/01/2025)
#
################################################################################


rm(list=ls())
setwd("/home/az452/rds/hpc-work/cisMR_iv")
library(tidyr)
library(dplyr)
library(data.table)


# load the results 
load("data/haptoglobin/rdata_haptoglobin_R2_20241023.RData")


# pruning
head(prune.mr)
# > head(prune.mr)
# exposure outcome r2_thres nsnp ivw_model        beta           se            p         lci
# 1 haptoglobin     rbc     0.00    1     fixed -0.01093675 0.0013463583 4.540114e-16 -0.01357557
# 2 haptoglobin     rbc     0.02   12     fixed -0.01100138 0.0009387210 1.012222e-31 -0.01284124
# 3 haptoglobin     rbc     0.04   15     fixed -0.01062180 0.0008791889 1.325064e-33 -0.01234498
# 4 haptoglobin     rbc     0.06   17     fixed -0.01104377 0.0008574550 5.855560e-38 -0.01272435
# 5 haptoglobin     rbc     0.08   22     fixed -0.01133606 0.0008613599 1.478076e-39 -0.01302429
# 6 haptoglobin     rbc     0.10   23     fixed -0.01114212 0.0008599666 2.160102e-38 -0.01282762

# uci
# 1 -0.008297938
# 2 -0.009161517
# 3 -0.008898620
# 4 -0.009363190
# 5 -0.009647823
# 6 -0.009456612


prune.mr1 <- prune.mr %>% 
  mutate(method="pruning",
         tuning_par="r2_thres",
         tuning_val=r2_thres,
         iv=nsnp) %>% 
  select(exposure,
         outcome,
         method,
         tuning_par,
         tuning_val,
         iv,
         beta,
         se,
         p,
         lci,
         uci)
head(prune.mr1)


# cojo

head(cojo.p001.mr)
# > head(cojo.p001.mr)
# exposure outcome collinear nsnp ivw_model        beta           se            p         lci          uci
# 1 haptoglobin     rbc       0.1    6     fixed -0.01098642 0.0008640714 4.898760e-37 -0.01267997 -0.009292875
# 2 haptoglobin     rbc       0.2    6     fixed -0.01112565 0.0008556067 1.172811e-38 -0.01280261 -0.009448694
# 3 haptoglobin     rbc       0.3    7     fixed -0.01120406 0.0008504144 1.225088e-39 -0.01287084 -0.009537281
# 4 haptoglobin     rbc       0.4    7     fixed -0.01120406 0.0008504144 1.225088e-39 -0.01287084 -0.009537281
# 5 haptoglobin     rbc       0.5    7     fixed -0.01120406 0.0008504144 1.225088e-39 -0.01287084 -0.009537281
# 6 haptoglobin     rbc       0.6    7     fixed -0.01120406 0.0008504144 1.225088e-39 -0.01287084 -0.009537281

cojo.mr1 <- cojo.p001.mr %>% 
  mutate(method="cojo",
         tuning_par="collinear",
         tuning_val=collinear,
         iv=nsnp) %>% 
  select(exposure,
         outcome,
         method,
         tuning_par,
         tuning_val,
         iv,
         beta,
         se,
         p,
         lci,
         uci)
head(cojo.mr1)


# susie

head(susie.mr)
# > head(susie.mr)
# exposure  outcome nsnp ivw_model        beta          se            p         lci          uci
# 1 haptoglobin      rbc    7     fixed -0.01097506 0.001211645 1.328823e-19 -0.01334984 -0.008600282
# 2 haptoglobin platelet    7     fixed  0.61740864 0.199102703 1.928972e-03  0.22717452  1.007642770

susie.mr1 <- susie.mr %>% 
  mutate(method="susie",
         tuning_par=NA,
         tuning_val=NA,
         iv=nsnp) %>% 
  select(exposure,
         outcome,
         method,
         tuning_par,
         tuning_val,
         iv,
         beta,
         se,
         p,
         lci,
         uci)
head(susie.mr1)

# pca

head(pca.mr)
# > head(pca.mr)
# exposure outcome ldvar_spec nPCs        beta          se            p         lci          uci
# 1 haptoglobin     rbc         90    6 -0.01175732 0.001086851 2.835449e-27 -0.01388750 -0.009627129
# 2 haptoglobin     rbc         91    7 -0.01173801 0.001083721 2.448902e-27 -0.01386207 -0.009613959
# 3 haptoglobin     rbc         92    7 -0.01173801 0.001083721 2.448902e-27 -0.01386207 -0.009613959
# 4 haptoglobin     rbc         93    7 -0.01173801 0.001083721 2.448902e-27 -0.01386207 -0.009613959
# 5 haptoglobin     rbc         94    8 -0.01178011 0.001020972 8.475439e-31 -0.01378118 -0.009779037
# 6 haptoglobin     rbc         95    8 -0.01178011 0.001020972 8.475439e-31 -0.01378118 -0.009779037

pca.mr1 <- pca.mr %>% 
  mutate(method="pca",
         tuning_par="ldvar_spec",
         tuning_val=ldvar_spec,
         iv=nPCs) %>% 
  select(exposure,
         outcome,
         method,
         tuning_par,
         tuning_val,
         iv,
         beta,
         se,
         p,
         lci,
         uci)
head(pca.mr1)



# combine data together
mr.dat <- bind_rows(prune.mr1, cojo.mr1, susie.mr1,pca.mr1)
head(mr.dat)
dim(mr.dat)
table(mr.dat$method)


# save the dat
save(mr.dat, 
     file = "data/haptoglobin/MR_results_haptoglobin_bloodCellTrait_20250126.RData")



#
# plot changes in MR estimates and SE (rbc + platelet) 31/01/2025
#
#
################################################################################

# Load libraries
rm(list = ls())
library(tidyr)
library(dplyr)
library(ggplot2)
library(cowplot)
library(scales)

# Set working directory
setwd("/home/az452/rds/hpc-work/cisMR_iv")

# Load data
load("data/haptoglobin/MR_results_haptoglobin_bloodCellTrait_20250126.RData")



# Process data for all methods
#---------------------------------------------

# PRUNING
pruning <- bind_rows(mr.rbc, mr.platelet) %>% 
  filter(method == "pruning") %>%
  select(outcome,
         tuning_par,
         tuning_val,
         iv,
         beta,
         se,
         beta_change,
         se_change) %>% 
  pivot_longer(
    cols = c(beta_change, se_change),
    names_to = "variable",
    values_to = "value"
  ) %>% 
  mutate(variable = recode(variable,
                           beta_change = "MR estimate",
                           se_change = "SE"),
         outcome = recode(outcome,
                          rbc = "RBC",
                          platelet = "Platelet"),
         combined = paste(outcome, variable))

head(pruning)


# COJO
cojo <- bind_rows(mr.rbc, mr.platelet) %>% 
  filter(method == "cojo") %>%
  select(outcome,
         tuning_par,
         tuning_val,
         iv,
         beta,
         se,
         beta_change,
         se_change) %>%
  pivot_longer(
    cols = c(beta_change, se_change),
    names_to = "variable",
    values_to = "value"
  ) %>% 
  mutate(variable = recode(variable,
                           beta_change = "MR estimate",
                           se_change = "SE"),
         outcome = recode(outcome,
                          rbc = "RBC",
                          platelet = "Platelet"),
         combined = paste(outcome, variable))

head(cojo)



# PCA
pca <- bind_rows(mr.rbc, mr.platelet) %>%
  filter(method == "pca") %>%
  select(outcome,
         tuning_par,
         tuning_val,
         iv,
         beta,
         se,
         beta_change,
         se_change) %>% 
  pivot_longer(
    cols = c(beta_change, se_change),
    names_to = "variable",
    values_to = "value"
  ) %>% 
  mutate(variable = recode(variable,
                           beta_change = "MR estimate",
                           se_change = "SE"),
         outcome = recode(outcome,
                          rbc = "RBC",
                          platelet = "Platelet"),
         combined = paste(outcome, variable))

head(pca)

# SUSIE
susie <- bind_rows(mr.rbc, mr.platelet) %>%
  filter(method == "susie") %>%
  select(outcome,
         tuning_par,
         tuning_val,
         iv,
         beta,
         se,
         beta_change,
         se_change) %>% 
  pivot_longer(
    cols = c(beta_change, se_change),
    names_to = "variable",
    values_to = "value"
  ) %>% 
  mutate(variable = recode(variable,
                           beta_change = "MR estimate",
                           se_change = "SE"),
         outcome = recode(outcome,
                          rbc = "RBC",
                          platelet = "Platelet"),
         combined = paste(outcome, variable))

head(susie)



# Set global y-axis parameters
all_values <- c(pruning$value, cojo$value, pca$value, susie$value)
y_min <- floor(min(all_values, na.rm = TRUE)/5)*5
y_max <- ceiling(max(all_values, na.rm = TRUE)/5)*5
y_breaks <- seq(y_min, y_max, by = 10)

# Consistent theme components
base_theme <- theme_minimal() +
  theme(
    legend.position = "bottom",  # Show legend at the bottom
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid.major.y = element_line(color = "gray90", linewidth = 0.3),
    panel.grid.minor.y = element_blank(),
    legend.box = "horizontal"     # Arrange legend items horizontally
  )

# Define color palette
combined_colors <- c("RBC MR estimate" = "#E69F00",
                     "RBC SE"          = "#E69F00",
                     "Platelet MR estimate" = "#56B4E9",
                     "Platelet SE"          = "#56B4E9")

combined_shapes <- c("RBC MR estimate" = 16,
                     "RBC SE"          = 17,
                     "Platelet MR estimate" = 16,
                     "Platelet SE"          = 17)

combined_linetypes <- c("RBC MR estimate" = "solid",
                        "RBC SE"          = "dashed",
                        "Platelet MR estimate" = "solid",
                        "Platelet SE"          = "dashed")



# pruning plot
#----------------
plot.pruning <- ggplot(pruning, aes(x = factor(tuning_val))) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  geom_line(aes(y = value,
                group = combined,
                color = combined,
                linetype = combined),
            position = position_dodge(width = 0.2)) +
  geom_point(aes(y = value,
                 color = combined,
                 shape = combined),
             size = 2,
             position = position_dodge(width = 0.2)) +
  # Set manual scales using the new mappings and remove legend titles
  scale_color_manual(name = "", values = combined_colors) +
  scale_shape_manual(name = "", values = combined_shapes) +
  scale_linetype_manual(name = "", values = combined_linetypes) +
  scale_x_discrete(name = "r² threshold") +
  scale_y_continuous(
    name = expression(Delta ~ "(%)"),
    limits = c(y_min, y_max),
    breaks = y_breaks
  ) +
  base_theme

plot.pruning


# cojo plot
#----------------

plot.cojo <- ggplot(cojo, aes(x = factor(tuning_val))) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  geom_line(aes(y = value,
                group = combined,
                color = combined,
                linetype = combined),
            position = position_dodge(width = 0.1)) +
  geom_point(aes(y = value,
                 color = combined,
                 shape = combined),
             size = 2,
             position = position_dodge(width = 0.1)) +
  # Set manual scales using the new mappings and remove legend titles
  scale_color_manual(name = "", values = combined_colors) +
  scale_shape_manual(name = "", values = combined_shapes) +
  scale_linetype_manual(name = "", values = combined_linetypes) +
  scale_x_discrete(name = "Collinear") +
  scale_y_continuous(
    name = expression(Delta ~ "(%)"),
    limits = c(y_min, y_max),
    breaks = y_breaks
  ) +
  base_theme+
  theme(
  axis.text.x = element_text(angle = 0, hjust = 0.5),
  )

plot.cojo



# susie plot
#----------------

plot.susie <- ggplot(susie, aes(x = factor(1))) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  geom_line(aes(y = value,
                group = combined,
                color = combined,
                linetype = combined),
            position = position_dodge(width = 0.04)) +
  geom_point(aes(y = value,
                 color = combined,
                 shape = combined),
             size = 2,
             position = position_dodge(width = 0.04)) +
  # Set manual scales using the new mappings and remove legend titles
  scale_color_manual(name = "", values = combined_colors) +
  scale_shape_manual(name = "", values = combined_shapes) +
  scale_linetype_manual(name = "", values = combined_linetypes) +
  scale_x_discrete(name = NULL, labels = NULL) +
  scale_y_continuous(
    name = expression(Delta ~ "(%)"),
    limits = c(y_min, y_max),
    breaks = y_breaks
  ) +
  base_theme

plot.susie



# pca plot
#----------------
plot.pca <- ggplot(pca, aes(x = factor(tuning_val))) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  geom_line(aes(y = value,
                group = combined,
                color = combined,
                linetype = combined),
            position = position_dodge(width = 0.1)) +
  geom_point(aes(y = value,
                 color = combined,
                 shape = combined),
             size = 2,
             position = position_dodge(width = 0.1)) +
  # Set manual scales using the new mappings and remove legend titles
  scale_color_manual(name = "", values = combined_colors) +
  scale_shape_manual(name = "", values = combined_shapes) +
  scale_linetype_manual(name = "", values = combined_linetypes) +
  scale_x_discrete(name = "Variance in genetic data explained by PCs (%)") +
  scale_y_continuous(
    name = expression(Delta ~ "(%)"),
    limits = c(y_min, y_max),
    breaks = y_breaks
  ) +
  base_theme

plot.pca


# combine graph together
#----------------------------

# Remove legends from individual plots
plot.pruning_nolegend <- plot.pruning + theme(legend.position = "none")
plot.cojo_nolegend <- plot.cojo + theme(legend.position = "none")
plot.susie_nolegend <- plot.susie + theme(legend.position = "none")
# plot.pca_nolegend <- plot.pca + theme(legend.position = "none")


# Combine the aligned plots
mid <- plot_grid(
  plot.cojo_nolegend, plot.susie_nolegend, 
  labels = c("B", "C"),
  label_size = 12,
  rel_widths = c(2.5, 1),
  align = "h",  # Align horizontally
  axis = "l"    # Force y-axis alignment
)

mid

plot.all<- plot_grid(plot.pruning_nolegend, mid, plot.pca,
                     labels = c("A", "","D"),
                     label_size = 12, 
                     ncol = 1,
                     rel_heights = c(1,1,1.2),
                     label_x = 0,   # Align labels to the left edge
                     label_y = 1,   # Align labels to the top edge
                     hjust = 0,     # Horizontal justification so text doesn't go outside
                     vjust = 1      # Vertical justification so text doesn't go outside
)

plot.all



# Save plot
ggsave(plot=plot.all,
       filename = "haptoglobin_comb_mr_20250128.pdf",
       path = "plot/haptoglobin",
       width = 11,
       height = 10,
       units="in",
       dpi = 300)


#
# summary results for MR estimates and SE (rbc + platelet) 03/02/2025
#
################################################################################

# Load libraries
rm(list = ls())
library(tidyr)
library(dplyr)
library(ggplot2)
library(cowplot)
library(scales)

# Set working directory
setwd("/home/az452/rds/hpc-work/cisMR_iv")

# Load data
load("data/haptoglobin/MR_results_haptoglobin_bloodCellTrait_20250126.RData")


head(mr.platelet)
head(mr.rbc)


# Process data for all methods
#---------------------------------------------

# PRUNING
pruning <- bind_rows(mr.rbc, mr.platelet) %>% 
  filter(method == "pruning") %>%
  select(outcome,
         tuning_par,
         tuning_val,
         iv,
         beta,
         se,
         beta_change,
         se_change) %>% 
  pivot_longer(
    cols = c(beta_change, se_change),
    names_to = "variable",
    values_to = "value"
  ) %>% 
  mutate(variable = recode(variable,
                           beta_change = "MR estimate",
                           se_change = "SE"),
         outcome = recode(outcome,
                          rbc = "RBC",
                          platelet = "Platelet"),
         combined = paste(outcome, variable))

head(pruning)


# COJO
cojo <- bind_rows(mr.rbc, mr.platelet) %>% 
  filter(method == "cojo") %>%
  select(outcome,
         tuning_par,
         tuning_val,
         iv,
         beta,
         se,
         beta_change,
         se_change) %>%
  pivot_longer(
    cols = c(beta_change, se_change),
    names_to = "variable",
    values_to = "value"
  ) %>% 
  mutate(variable = recode(variable,
                           beta_change = "MR estimate",
                           se_change = "SE"),
         outcome = recode(outcome,
                          rbc = "RBC",
                          platelet = "Platelet"),
         combined = paste(outcome, variable))

head(cojo)



# PCA
pca <- bind_rows(mr.rbc, mr.platelet) %>%
  filter(method == "pca") %>%
  select(outcome,
         tuning_par,
         tuning_val,
         iv,
         beta,
         se,
         beta_change,
         se_change) %>% 
  pivot_longer(
    cols = c(beta_change, se_change),
    names_to = "variable",
    values_to = "value"
  ) %>% 
  mutate(variable = recode(variable,
                           beta_change = "MR estimate",
                           se_change = "SE"),
         outcome = recode(outcome,
                          rbc = "RBC",
                          platelet = "Platelet"),
         combined = paste(outcome, variable))

head(pca)

# SUSIE
susie <- bind_rows(mr.rbc, mr.platelet) %>%
  filter(method == "susie") %>%
  select(outcome,
         tuning_par,
         tuning_val,
         iv,
         beta,
         se,
         beta_change,
         se_change) %>% 
  pivot_longer(
    cols = c(beta_change, se_change),
    names_to = "variable",
    values_to = "value"
  ) %>% 
  mutate(variable = recode(variable,
                           beta_change = "MR estimate",
                           se_change = "SE"),
         outcome = recode(outcome,
                          rbc = "RBC",
                          platelet = "Platelet"),
         combined = paste(outcome, variable))

head(susie)



#############################################################################################
#
# Haptoglobin plot for R2 and MR estimate (21/02/2025)
#
#############################################################################################


rm(list=ls())
setwd("/home/az452/rds/hpc-work/cisMR_iv")
library(tidyr)
library(dplyr)
library(data.table)
library(ggplot2)
library(ggpubr)
library(scales)
library(colorspace)


# load in the dataset with R2 and MR estimates
load("data/haptoglobin/rdata_haptoglobin_R2_20241023.RData")


#
# Extract and combine results from multiple methods
#
#===============================================================================

# Lead variant
lead <- prune.R2 %>%
  filter(r2_thres == 0) %>%
  left_join(
    prune.mr %>% 
      filter(r2_thres == 0, outcome == "rbc") %>% 
      select(r2_thres, nsnp, outcome, beta, lci, uci),
    by = c("r2_thres", "nsnp")
  ) %>%
  mutate(method = "Lead") %>%
  select(method, niv = nsnp, R2 = R2sd_per, outcome, beta, lci, uci)

lead

# Pruning
prune <- prune.R2 %>%
  filter(r2_thres %in% c(0.1, 0.2, 0.4)) %>%
  left_join(
    prune.mr %>% 
      filter(r2_thres %in% c(0.1, 0.2, 0.4), outcome == "rbc") %>% 
      select(r2_thres, nsnp, outcome, beta, lci, uci),
    by = c("r2_thres", "nsnp")
  ) %>%
  mutate(method = case_when(
    r2_thres == 0.1 ~ "Pruning (0.1)",
    r2_thres == 0.2 ~ "Pruning (0.2)",
    r2_thres == 0.4 ~ "Pruning (0.4)")
  ) %>%
  select(method, niv = nsnp, R2 = R2sd_per, outcome, beta, lci, uci)

prune

# COJO
cojo <- cojo.p001.R2 %>%
  filter(collinear %in% c(0.1, 0.5, 0.9)) %>%
  rename(niv = snpnum) %>%
  left_join(
    cojo.p001.mr %>% 
      filter(collinear %in% c(0.1, 0.5, 0.9), outcome == "rbc") %>% 
      select(collinear, nsnp, outcome, beta, lci, uci),
    by = c("collinear", "niv" = "nsnp")
  ) %>%
  mutate(method = case_when(
    collinear == 0.1 ~ "COJO (0.1)",
    collinear == 0.5 ~ "COJO (0.5)",
    collinear == 0.9 ~ "COJO (0.9)")
  ) %>%
  select(method, niv, R2 = R2sd_per, outcome, beta, lci, uci)

cojo


# PCA
pca <- pca.R2 %>%
  filter(ldvar_spec %in% c(90, 95, 99)) %>%
  left_join(
    pca.mr %>% 
      filter(ldvar_spec %in% c(90, 95, 99), outcome == "rbc") %>%
      select(ldvar_spec, outcome, beta, lci, uci),
    by = "ldvar_spec"
  ) %>%
  mutate(method = case_when(
    ldvar_spec == 90 ~ "PCA (90%)",
    ldvar_spec == 95 ~ "PCA (95%)",
    ldvar_spec == 99 ~ "PCA (99%)")
  ) %>%
  select(method, niv = nPCs, R2 = R2_per, outcome, beta, lci, uci)

pca


# SuSiE
susie <- susie.R2 %>%
  rename(niv = nsnp) %>%
  left_join(
    susie.mr %>% 
      filter(outcome == "rbc") %>% 
      select(nsnp, outcome, beta, lci, uci),
    by = c("niv" = "nsnp")
  ) %>%
  mutate(method = "SuSiE") %>%
  select(method, niv, R2, outcome, beta, lci, uci)

susie

# Combine all results into a single dataframe
dat <- bind_rows(lead, prune, cojo, pca, susie)

dat


#
# plot the graph
#
#===============================================================================


# data processing and visualization
#--------------------------------------

# process data: filter, order methods, extract base and parameters, and assign colors
plot_data <- dat %>%
  filter(!is.na(R2)) %>%
  mutate(method = factor(method, levels = c("Lead", "Pruning (0.1)", "Pruning (0.2)", "Pruning (0.4)",
                                            "COJO (0.1)", "COJO (0.5)", "COJO (0.9)",
                                            "PCA (90%)", "PCA (95%)", "PCA (99%)", "SuSiE")),
         method_base = case_when(
           str_detect(method, "Pruning") ~ "Pruning",
           str_detect(method, "COJO") ~ "COJO",
           str_detect(method, "PCA") ~ "PCA",
           TRUE ~ as.character(method)),
         fill_color = case_when(
           method_base == "Lead" ~ "#e6ab22",
           method_base == "Pruning" ~ "#5db7e8",
           method_base == "COJO" ~ "#d66000",
           method_base == "PCA" ~ "#0d76b3",
           method_base == "SuSiE" ~ "#009a71"))


# create bar plot for R2 variance explained
#-------------------------------------------------
pbar <- ggplot(plot_data, aes(x = method, y = R2, fill = fill_color)) +
  geom_bar(stat = "identity") +
  labs(y = "Variance explained, R2 (%)") +
  theme_minimal() +
  theme(
        axis.text.x = element_blank(),      # Remove x-axis text
        # axis.text.x = element_text(angle = 0, hjust = 0.5, size = 8.5),
        panel.grid.major.x = element_blank(),
        axis.title.x = element_blank()) +
  scale_fill_identity() +
  scale_x_discrete(labels = ~gsub(" \\(", "\n(", .), expand = c(0, 0))

pbar


# create table plot for #IVs and R2
#-------------------------------------------------

# prepare table data and create table plot
table_data <- plot_data %>%
  mutate(R2 = round(R2, 1)) %>%
  select(method, niv, R2) %>%
  pivot_longer(cols = c("niv", "R2"), names_to = "row_label", values_to = "value")

table_data

# create table plot
ptable <- ggplot(table_data, aes(x = method, y = row_label)) +
  geom_tile(fill = "white", color = "black") +
  geom_text(aes(label = value)) +
  scale_y_discrete(limits = c("R2", "niv"), labels = c("R2 (%)", "IVs")) +
  scale_x_discrete(expand = c(0, 0)) +
  theme_minimal() +
  theme(axis.title = element_blank(),
        panel.grid = element_blank(),
        axis.text.x = element_blank(),
        axis.text.y = element_text(size = 10, face = "bold"),
        plot.margin = margin(t = -5, r = 20, b = 0, l = 20))

ptable


# create dot plot for MR estimates with confidence intervals
#--------------------------------------------------------------------

# calculate the range of the data points
min_lci <- min(plot_data$lci, na.rm = TRUE)  # Minimum of lower confidence intervals
max_uci <- max(plot_data$uci, na.rm = TRUE)  # Maximum of upper confidence intervals

# add optional padding (5% of the range) for better visualization
padding <- (max_uci - min_lci) * 0.05
y_limits <- c(min_lci - padding, max_uci + padding)

# Create the plot with dynamic y-axis limits
pdot <- ggplot(plot_data, aes(x = method, y = beta, color = fill_color)) +
  geom_point(size = 2) +
  geom_linerange(aes(ymin = lci, ymax = uci), size = 1) +
  scale_x_discrete(labels = ~gsub(" \\(", "\n(", .)) +
  labs(y = "MR estimate") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5, size = 11, face = "bold"),
    panel.grid.major.x = element_blank(),
    axis.title.x = element_blank(),
    plot.margin = margin(t = 5, r = 20, b = 5, l = 20)
  ) +
  scale_color_identity() +
  scale_y_continuous(limits = y_limits)  # Set dynamic limits

pdot


# Combine all plots vertically
pcomb <- ggarrange(pbar,
                   ptable,
                   pdot,
                   ncol = 1, 
                   heights = c(10, 2, 10),
                   align = "v")

pcomb


# save the graph
ggsave(filename = "haptoglobin_20250224.pdf",
       plot = pcomb,
       path = "plot/haptoglobin",
       scale = 0.9,
       width = 14,
       height = 8,
       units = "in",
       dpi = 300)



#===============================================================================
#
# Hapoglobin: LD-pruning without and with adjusted R2 (20250710)
#
#===============================================================================

rm(list=ls())
setwd("/home/az452/rds/hpc-work/cisMR_iv")
library(tidyr)
library(dplyr)
library(data.table)
library(ggplot2)
library(ggpubr)
library(scales)
library(colorspace)


# load in the dataset with R2 and MR estimates
load("data/haptoglobin/rdata_haptoglobin_R2_20241023.RData")



# variance explained, R2 with versus without adjusted R2
#-------------------------------------------------------------------------------

# data processing
prune.R2$AdjR2 <- "No"
pruneAdjR2.R2$AdjR2 <- "Yes"

dat.R2 <- prune.R2 %>% 
  bind_rows(pruneAdjR2.R2)


# plot the graph
plot.R2 <- ggplot(dat.R2, aes(x = factor(r2_thres), 
                              y = R2sd_per, 
                              fill = AdjR2)) +
  geom_col(position = position_dodge(width = 0.7), 
           width    = 0.7,
           colour   = NA) +
  scale_fill_manual(
    name   = "adjusted R²",
    values = c("No"  = "grey60",
               "Yes" = "#1a80bb")
  ) +
  labs(
    x = expression(r^2 ~ "pruning threshold"),
    y = "Variance explained, R² (%)"
  ) +
  scale_y_continuous(
    limits = c(0, 100),
    breaks = seq(0, 100, by = 20)
  ) +
  theme_minimal() +
  theme(
    axis.text.x        = element_text(angle = 90, vjust = 0.5, hjust = 1),
    axis.title         = element_text(size = 12),
    legend.title       = element_text(size = 11),
    legend.text        = element_text(size = 10),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank()
  )

plot.R2


# MR estimate with versus without adjusted R2
#-------------------------------------------------------------------------------

# data processing
prune.mr$AdjR2 <- "No"
pruneAdjR2.mr$AdjR2 <- "Yes"

dat.mr <- prune.mr %>% 
  bind_rows(pruneAdjR2.mr) %>% 
  filter(outcome=="rbc")


# plot the graph
plot.mr <- ggplot(dat.mr, aes(x = factor(r2_thres), 
                              y = beta, 
                              colour = AdjR2)) +
  geom_linerange(aes(ymin = lci, ymax = uci), 
                 position = position_dodge(width = 0.6), 
                 linewidth = 0.5) +
  # horizontal zero‐line
  geom_hline(yintercept = 0,
             linetype    = "dashed",
             colour      = "black",
             size        = 0.4) +
  geom_point(position = position_dodge(width = 0.6), 
             size = 1.3) +
  scale_colour_manual(
    name   = "adjusted R²",
    values = c("No"  = "grey60",
               "Yes" = "#1a80bb")
  ) +
  labs(
    x = expression(r^2 ~ "pruning threshold"),
    y = "MR estimate"
  ) +
  scale_y_continuous(
    limits = c(-0.015, 0.03),
    breaks = seq(-0.015, 0.03, by = 0.005)
  ) +
  theme_minimal() +
  theme(
    axis.text.x           = element_text(angle = 90, vjust = 0.5, hjust = 1),
    axis.title            = element_text(size = 12),
    legend.title          = element_text(size = 11),
    legend.text           = element_text(size = 10),
    panel.grid.major.x    = element_blank(),
    panel.grid.minor.x    = element_blank()
  )

plot.mr


# combine R2 with MR estimate into one figure
#-------------------------------------------------------------------------------

plot.comb <- plot_grid(
    plot.R2,
    plot.mr,
    labels     = c("A", "B"),   # optional panel labels
    label_size = 11,
    ncol       = 1,
    align      = "v"
)

plot.comb


# save the graph
ggsave(filename = "haptoglobin_LD_pruningAdjR2_20250710.pdf",
       plot = plot.comb,
       path = "plot/haptoglobin",
       scale = 0.9,
       width = 14,
       height = 8,
       units = "in",
       dpi = 300)


#===============================================================================
#
# Hapoglobin: LD-pruning without and with adjusted R2 (2025/07/18)
#
#===============================================================================

rm(list=ls())
setwd("/home/az452/rds/hpc-work/cisMR_iv")
library(tidyr)
library(dplyr)
library(data.table)
library(ggplot2)
library(ggpubr)
library(scales)
library(colorspace)


# load in the dataset with R2 and MR estimates
load("data/haptoglobin/rdata_haptoglobin_R2_20241023.RData")



# variance explained, R2 with versus without adjusted R2
#-------------------------------------------------------------------------------

# data processing
prune.R2$AdjR2 <- "No"
pruneAdjR2.R2$AdjR2 <- "Yes"

dat.R2 <- prune.R2 %>% 
  bind_rows(pruneAdjR2.R2)


# plot the graph
plot.R2 <- ggplot(dat.R2, aes(x = factor(r2_thres), 
                              y = R2sd_per, 
                              fill = AdjR2)) +
  geom_col(position = position_dodge(width = 0.7), 
           width    = 0.7,
           colour   = NA) +
  scale_fill_manual(
    name   = "adjusted R²",
    values = c("No"  = "grey60",
               "Yes" = "#1a80bb")
  ) +
  labs(
    x = expression(r^2 ~ "pruning threshold"),
    y = "Variance explained, R² (%)"
  ) +
  scale_y_continuous(
    limits = c(0, 100),
    breaks = seq(0, 100, by = 20)
  ) +
  theme_minimal() +
  theme(
    axis.text.x        = element_text(angle = 90, vjust = 0.5, hjust = 1),
    axis.title         = element_text(size = 12),
    legend.title       = element_text(size = 11),
    legend.text        = element_text(size = 10),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank()
  )

plot.R2



# plot the number of IVs at each r2 threshold
#-----------------------------------------------
plot.iv <- ggplot(dat.R2, aes(x = factor(r2_thres), 
                              y = nsnp, 
                              fill = AdjR2)) +
  geom_col(position = position_dodge(width = 0.7), 
           width    = 0.7,
           colour   = NA) +
  scale_fill_manual(
    name   = "adjusted R²",
    values = c("No"  = "grey60",
               "Yes" = "#1a80bb")
  ) +
  labs(
    x = expression(r^2 ~ "pruning threshold"),
    y = "IV numbers"
  ) + 
  scale_y_continuous(
    limits = c(0, 202),
    breaks = seq(0, 200, by = 20)
  ) +
  theme_minimal() +
  theme(
    axis.text.x        = element_text(angle = 90, vjust = 0.5, hjust = 1),
    axis.title         = element_text(size = 12),
    legend.title       = element_text(size = 11),
    legend.text        = element_text(size = 10),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank()
  )

plot.iv


# MR estimate with versus without adjusted R2
#-------------------------------------------------------------------------------

# data processing
prune.mr$AdjR2 <- "No"
pruneAdjR2.mr$AdjR2 <- "Yes"

dat.mr <- prune.mr %>% 
  bind_rows(pruneAdjR2.mr) %>% 
  filter(outcome=="rbc")


# plot the graph
plot.mr <- ggplot(dat.mr, aes(x = factor(r2_thres), 
                              y = beta, 
                              colour = AdjR2)) +
  geom_linerange(aes(ymin = lci, ymax = uci), 
                 position = position_dodge(width = 0.6), 
                 linewidth = 0.5) +
  # horizontal zero‐line
  geom_hline(yintercept = 0,
             linetype    = "dashed",
             colour      = "black",
             linewidth   = 0.4) +
  geom_point(position = position_dodge(width = 0.6), 
             size = 1.3) +
  scale_colour_manual(
    name   = "adjusted R²",
    values = c("No"  = "grey60",
               "Yes" = "#1a80bb")
  ) +
  labs(
    x = expression(r^2 ~ "pruning threshold"),
    y = "MR estimate"
  ) +
  scale_y_continuous(
    limits = c(-0.015, 0.03),
    breaks = seq(-0.015, 0.03, by = 0.005)
  ) +
  theme_minimal() +
  theme(
    axis.text.x           = element_text(angle = 90, vjust = 0.5, hjust = 1),
    axis.title            = element_text(size = 12),
    legend.title          = element_text(size = 11),
    legend.text           = element_text(size = 10),
    panel.grid.major.x    = element_blank(),
    panel.grid.minor.x    = element_blank()
  )

plot.mr


# combine R2 with MR estimate into one figure
#-------------------------------------------------------------------------------

plot.comb <- plot_grid(
  plot.R2,
  plot.iv,
  plot.mr,
  labels     = c("A", "B", "C"),   # optional panel labels
  label_size = 11,
  ncol       = 1,
  align      = "v"
)

plot.comb


# save the graph
ggsave(filename = "haptoglobin_LD_pruningAdjR2_20250804.pdf",
       plot = plot.comb,
       path = "plot/haptoglobin",
       scale = 0.9,
       width = 14,
       height = 10,
       units = "in",
       dpi = 300)



#===============================================================================
#
# Hapoglobin: Standard LD-pruning vs modified LD-pruning (2025/08/06)
#
#===============================================================================

rm(list=ls())
setwd("/home/az452/rds/hpc-work/cisMR_iv")
library(tidyr)
library(dplyr)
library(data.table)
library(ggplot2)
library(ggpubr)
library(scales)
library(colorspace)


# load in the dataset with R2 and MR estimates
load("data/haptoglobin/rdata_haptoglobin_R2_20250805.RData")



# variance explained, R2 standard LD-pruning versus modified LD-pruning
#-------------------------------------------------------------------------------

# data processing
prune.R2$AdjR2 <- "S"
pruneAdjR2.R2$AdjR2 <- "M"

dat.R2 <- prune.R2 %>% 
  bind_rows(pruneAdjR2.R2) %>% 
  dplyr::mutate(AdjR2 = factor(AdjR2, levels = c("S","M")))


# plot the graph
plot.R2 <- ggplot(dat.R2, aes(x = factor(r2_thres), 
                              y = R2sd_per, 
                              fill = AdjR2)) +
  geom_col(position = position_dodge(width = 0.7), 
           width    = 0.7,
           colour   = NA) +
  scale_fill_manual(
    name   = "LD-pruning",
    values = c("S"  = "grey60",
               "M" = "#1a80bb")
  ) +
  labs(
    x = expression(r^2 ~ "pruning threshold"),
    y = expression(paste("Variance explained, ", R^2, " (%)"))
  ) +
  scale_y_continuous(
    limits = c(0, 100),
    breaks = seq(0, 100, by = 20)
  ) +
  theme_minimal() +
  theme(
    axis.text.x        = element_text(angle = 90, vjust = 0.5, hjust = 1),
    axis.title         = element_text(size = 12),
    legend.title       = element_text(size = 11),
    legend.text        = element_text(size = 10),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank()
  )

plot.R2



# plot the number of IVs at each r2 threshold
#-----------------------------------------------
plot.iv <- ggplot(dat.R2, aes(x = factor(r2_thres), 
                              y = nsnp, 
                              fill = AdjR2)) +
  geom_col(position = position_dodge(width = 0.7), 
           width    = 0.7,
           colour   = NA) +
  scale_fill_manual(
    name   = "LD-pruning",
    values = c("S"  = "grey60",
               "M" = "#1a80bb")
  ) +
  labs(
    x = expression(r^2 ~ "pruning threshold"),
    y = "IV numbers"
  ) + 
  scale_y_continuous(
    limits = c(0, 202),
    breaks = seq(0, 200, by = 20)
  ) +
  theme_minimal() +
  theme(
    axis.text.x        = element_text(angle = 90, vjust = 0.5, hjust = 1),
    axis.title         = element_text(size = 12),
    legend.title       = element_text(size = 11),
    legend.text        = element_text(size = 10),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank()
  )

plot.iv


# MR estimate standard LD-pruning versus modified LD-pruning
#-------------------------------------------------------------------------------

# data processing
prune.mr$AdjR2 <- "S"
pruneAdjR2.mr$AdjR2 <- "M"

dat.mr <- prune.mr %>% 
  bind_rows(pruneAdjR2.mr) %>% 
  dplyr::mutate(AdjR2 = factor(AdjR2, levels = c("S","M"))) %>% 
  filter(outcome=="rbc")


# plot the graph
plot.mr <- ggplot(dat.mr, aes(x = factor(r2_thres), 
                              y = beta, 
                              colour = AdjR2)) +
  geom_linerange(aes(ymin = lci, ymax = uci), 
                 position = position_dodge(width = 0.6), 
                 linewidth = 0.5) +
  # horizontal zero‐line
  geom_hline(yintercept = 0,
             linetype    = "dashed",
             colour      = "black",
             linewidth   = 0.4) +
  geom_point(position = position_dodge(width = 0.6), 
             size = 1.3) +
  scale_colour_manual(
    name   = "LD-pruning",
    values = c("S"  = "grey60",
               "M" = "#1a80bb")
  ) +
  labs(
    x = expression(r^2 ~ "pruning threshold"),
    y = "MR estimate"
  ) +
  scale_y_continuous(
    limits = c(-0.015, 0.016),
    breaks = seq(-0.015, 0.015, by = 0.005)
  ) +
  theme_minimal() +
  theme(
    axis.text.x           = element_text(angle = 90, vjust = 0.5, hjust = 1),
    axis.title            = element_text(size = 12),
    legend.title          = element_text(size = 11),
    legend.text           = element_text(size = 10),
    panel.grid.major.x    = element_blank(),
    panel.grid.minor.x    = element_blank()
  )

plot.mr


# combine R2 with MR estimate into one figure
#-------------------------------------------------------------------------------

plot.comb <- plot_grid(
  plot.iv,
  plot.R2,
  plot.mr,
  labels     = c("A", "B", "C"),   # optional panel labels
  label_size = 11,
  ncol       = 1,
  align      = "v"
)

plot.comb


# save the graph
ggsave(filename = "haptoglobin_LD_pruningAdjR2_20250805.pdf",
       plot = plot.comb,
       path = "plot/haptoglobin",
       scale = 0.9,
       width = 14,
       height = 10,
       units = "in",
       dpi = 300)



#============================================================================================
#
# Haptoglobin plot for R2 and MR estimate (05/08/2025)
#
#============================================================================================

rm(list=ls())
setwd("/home/az452/rds/hpc-work/cisMR_iv")
library(tidyr)
library(dplyr)
library(data.table)
library(ggplot2)
library(ggpubr)
library(scales)
library(colorspace)


# load in the dataset with R2 and MR estimates
load("data/haptoglobin/rdata_haptoglobin_R2_20250805.RData")


#
# Extract and combine results from multiple methods
#
#===============================================================================

# Lead variant
lead <- pruneAdjR2.R2 %>%
  filter(r2_thres == 0) %>%
  left_join(
    pruneAdjR2.mr %>% 
      filter(r2_thres == 0, outcome == "rbc") %>% 
      select(r2_thres, nsnp, outcome, beta, lci, uci),
    by = c("r2_thres", "nsnp")
  ) %>%
  mutate(method = "Lead") %>%
  select(method, niv = nsnp, R2 = R2sd_per, outcome, beta, lci, uci)

lead

# Pruning (using adjusted R2)
prune <- pruneAdjR2.R2 %>%
  filter(r2_thres %in% c(0.1, 0.2, 0.4)) %>%
  left_join(
    pruneAdjR2.mr %>% 
      filter(r2_thres %in% c(0.1, 0.2, 0.4), outcome == "rbc") %>% 
      select(r2_thres, nsnp, outcome, beta, lci, uci),
    by = c("r2_thres", "nsnp")
  ) %>%
  mutate(method = case_when(
    r2_thres == 0.1 ~ "Pruning (0.1)",
    r2_thres == 0.2 ~ "Pruning (0.2)",
    r2_thres == 0.4 ~ "Pruning (0.4)")
  ) %>%
  select(method, niv = nsnp, R2 = R2sd_per, outcome, beta, lci, uci)

prune



# COJO
cojo <- cojo.p001.R2 %>%
  filter(collinear %in% c(0.1, 0.5, 0.9)) %>%
  rename(niv = snpnum) %>%
  left_join(
    cojo.p001.mr %>% 
      filter(collinear %in% c(0.1, 0.5, 0.9), outcome == "rbc") %>% 
      select(collinear, nsnp, outcome, beta, lci, uci),
    by = c("collinear", "niv" = "nsnp")
  ) %>%
  mutate(method = case_when(
    collinear == 0.1 ~ "COJO (0.1)",
    collinear == 0.5 ~ "COJO (0.5)",
    collinear == 0.9 ~ "COJO (0.9)")
  ) %>%
  select(method, niv, R2 = R2sd_per, outcome, beta, lci, uci)

cojo


# PCA
pca <- pca.R2 %>%
  filter(ldvar_spec %in% c(90, 95, 99)) %>%
  left_join(
    pca.mr %>% 
      filter(ldvar_spec %in% c(90, 95, 99), outcome == "rbc") %>%
      select(ldvar_spec, outcome, beta, lci, uci),
    by = "ldvar_spec"
  ) %>%
  mutate(method = case_when(
    ldvar_spec == 90 ~ "PCA (90%)",
    ldvar_spec == 95 ~ "PCA (95%)",
    ldvar_spec == 99 ~ "PCA (99%)")
  ) %>%
  select(method, niv = nPCs, R2 = R2_per, outcome, beta, lci, uci)

pca


# SuSiE
susie <- susie.R2 %>%
  rename(niv = nsnp) %>%
  left_join(
    susie.mr %>% 
      filter(outcome == "rbc") %>% 
      select(nsnp, outcome, beta, lci, uci),
    by = c("niv" = "nsnp")
  ) %>%
  mutate(method = "SuSiE") %>%
  select(method, niv, R2, outcome, beta, lci, uci)

susie

# Combine all results into a single dataframe
dat <- bind_rows(lead, prune, cojo, pca, susie)

dat


#
# plot the graph
#
#===============================================================================


# data processing and visualization
#--------------------------------------

# process data: filter, order methods, extract base and parameters, and assign colors
plot_data <- dat %>%
  filter(!is.na(R2)) %>%
  mutate(method = factor(method, levels = c("Lead", "Pruning (0.1)", "Pruning (0.2)", "Pruning (0.4)",
                                            "COJO (0.1)", "COJO (0.5)", "COJO (0.9)",
                                            "PCA (90%)", "PCA (95%)", "PCA (99%)", "SuSiE")),
         method_base = case_when(
           str_detect(method, "Pruning") ~ "Pruning",
           str_detect(method, "COJO") ~ "COJO",
           str_detect(method, "PCA") ~ "PCA",
           TRUE ~ as.character(method)),
         fill_color = case_when(
           method_base == "Lead" ~ "#e6ab22",
           method_base == "Pruning" ~ "#5db7e8",
           method_base == "COJO" ~ "#d66000",
           method_base == "PCA" ~ "#0d76b3",
           method_base == "SuSiE" ~ "#009a71"))


# create bar plot for R2 variance explained
#-------------------------------------------------
pbar <- ggplot(plot_data, aes(x = method, y = R2, fill = fill_color)) +
  geom_bar(stat = "identity") +
  labs(y = expression(paste("Variance explained, ", R^2, " (%)"))) +
  theme_minimal() +
  theme(
    axis.text.x = element_blank(),      # Remove x-axis text
    # axis.text.x = element_text(angle = 0, hjust = 0.5, size = 8.5),
    panel.grid.major.x = element_blank(),
    axis.title.x = element_blank()
  ) +
  scale_fill_identity() +
  scale_x_discrete(labels = ~gsub(" \\(", "\n(", .), expand = c(0, 0)) +
  scale_y_continuous(
    limits = c(0, 60),
    breaks = seq(0, 60, by = 10)
  )

pbar

# create table plot for #IVs and R2
#-------------------------------------------------

# prepare table data and create table plot
table_data <- plot_data %>%
  mutate(R2 = round(R2, 1)) %>%
  select(method, niv, R2) %>%
  pivot_longer(cols = c("niv", "R2"), names_to = "row_label", values_to = "value")

table_data

# create table plot
ptable <- ggplot(table_data, aes(x = method, y = row_label)) +
  geom_tile(fill = "white", color = "black") +
  geom_text(aes(label = value)) +
#  scale_y_discrete(limits = c("R2", "niv"), labels = c("R2 (%)", "IVs")) +
  scale_y_discrete(
    limits = c("R2", "niv"),
    labels = c(expression(paste(R^2, " (%)")), "IVs")
  ) +
  scale_x_discrete(expand = c(0, 0)) +
  theme_minimal() +
  theme(axis.title = element_blank(),
        panel.grid = element_blank(),
        axis.text.x = element_blank(),
        axis.text.y = element_text(size = 10, face = "bold"),
        plot.margin = margin(t = -5, r = 20, b = 0, l = 20))

ptable


# create dot plot for MR estimates with confidence intervals
#--------------------------------------------------------------------

# calculate the range of the data points
min_lci <- min(plot_data$lci, na.rm = TRUE)  # Minimum of lower confidence intervals
max_uci <- max(plot_data$uci, na.rm = TRUE)  # Maximum of upper confidence intervals

# add optional padding (5% of the range) for better visualization
padding <- (max_uci - min_lci) * 0.05
y_limits <- c(min_lci - padding, max_uci + padding)

# Create the plot with dynamic y-axis limits
pdot <- ggplot(plot_data, aes(x = method, y = beta, color = fill_color)) +
  geom_point(size = 2) +
  geom_linerange(aes(ymin = lci, ymax = uci), linewidth = 1) +
  scale_x_discrete(labels = ~gsub(" \\(", "\n(", .)) +
  labs(y = "MR estimate") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5, size = 11, face = "bold"),
    panel.grid.major.x = element_blank(),
    axis.title.x = element_blank(),
    plot.margin = margin(t = 5, r = 20, b = 5, l = 20)
  ) +
  scale_color_identity() +
  scale_y_continuous(limits = y_limits)  # Set dynamic limits

pdot


# Combine all plots vertically
pcomb <- ggarrange(pbar,
                   ptable,
                   pdot,
                   ncol = 1, 
                   heights = c(10, 2, 10),
                   align = "v")

pcomb


# save the graph
ggsave(filename = "haptoglobin_20250805.pdf",
       plot = pcomb,
       path = "plot/haptoglobin",
       scale = 0.9,
       width = 14,
       height = 8,
       units = "in",
       dpi = 300)


# script outline
#
# 1) Box plots for one causal variant: R2 (without or with adjusted R2 adjustment)
#
# 2) Box plots for two causal variants: R2 (without or with adjusted R2 adjustment)
#
#===============================================================================




#
#
# 1) Box plots for one causal variant: R2 (without or with adjusted R2 adjustment)
#
#====================================================================================

rm(list=ls())
setwd("/home/az452/rds/hpc-work/cisMR_iv")

library(tidyr)
library(dplyr)
library(data.table)
library(ggplot2)
library(cowplot)
library(grid)
library(purrr)


# update in the results
load("data/simulation/rdata_haptoglobin_simulation_1csnp_results_20250805.RData")


#
# data organization 
#
#========================


# pruning + data = variance explained
#---------------------------------------------
# pruning.var <- do.call(rbind, lapply(pruning.results, function(x) x[["prune.R2"]])) %>% 
#   select(rep_num,r2_thres,nsnp,R2sd_per) %>% 
#   mutate(method="pruning")
# 
# head(pruning.var)


# pruning + data = coverage of causal variants
#----------------------------------------------------
# csnp_rsid <- csnp.results[[1]]$csnp.snplist
# 
# r2_thres  <- pruning.results[[1]]$prune.R2 %>%
#   pull(r2_thres)
# 
# pruning.csnp <- map_dfr(
#   
#   pruning.results,
#   function(pr) {
#     
#     csnp_vec <- pr$prune.snplist %>%
#       filter(rsid %in% csnp_rsid) %>%
#       select(starts_with("r2_")) %>%
#       unlist(use.names = FALSE) %>%
#       as.integer()          # ensure integer 0/1
#     
#     # the replicate index
#     rep_num <- pr$prune.snplist %>%
#       filter(rsid %in% csnp_rsid) %>%
#       pull(rep_num) %>%
#       unique()
#     
#     # assemble one tibble for this replicate
#     data.frame(
#       method = "pruning",
#       rep_num  = rep_num,
#       r2_thres = r2_thres,
#       csnp     = csnp_vec
#     )
#   }
# )
# 
# head(pruning.csnp)


# pruningAdjR2 + data = variance explained
#---------------------------------------------
pruningAdjR2.var <- do.call(rbind, lapply(pruningAdjR2.results, function(x) x[["prune.R2"]])) %>% 
  select(rep_num,r2_thres,nsnp,R2sd_per) %>% 
  mutate(method="pruningAdjR2")

head(pruningAdjR2.var)


# pruningAdjR2 + data = coverage of causal variants
#----------------------------------------------------
csnp_rsid <- csnp.results[[1]]$csnp.snplist

r2_thres  <- pruningAdjR2.results[[1]]$prune.R2 %>%
  pull(r2_thres)

pruningAdjR2.csnp <- map_dfr(
  
  pruningAdjR2.results,
  function(pr) {
    
    # per‐replicate vector of 0/1 for your causal SNPs
    csnp_vec <- pr$prune.snplist %>%
      filter(rsid %in% csnp_rsid) %>%
      select(starts_with("r2_")) %>%
      unlist(use.names = FALSE) %>%
      as.integer()          # ensure integer 0/1
    
    # the replicate index
    rep_num <- pr$prune.snplist %>%
      filter(rsid %in% csnp_rsid) %>%
      pull(rep_num) %>%
      unique()
    
    # assemble one tibble for this replicate
    data.frame(
      method = "pruningAdjR2",
      rep_num  = rep_num,
      r2_thres = r2_thres,
      csnp     = csnp_vec
    )
  }
)

head(pruningAdjR2.csnp)



# causal SNPs + individual level data
#----------------------------------------------
causal <- do.call(rbind, lapply(csnp.results, function(x) x[["csnp.R2"]])) %>% 
  mutate(method="causal",
         r2_thres="True (ind)",
         nsnp=1,
         csnp=1) %>% 
  rename(R2sd_per=R2_per)

head(causal)


# causal SNPs + summary level data
#----------------------------------------------
causalSum <- do.call(rbind, lapply(csnpSum.results, function(x) x[["csnp.R2"]])) %>% 
  mutate(method="causalSum",
         r2_thres="True (sum)",
         nsnp=1,
         csnp=1) %>% 
  rename(R2sd_per=R2_per)

head(causalSum)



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




# combine results
#----------------------
# pruning <- pruning.var %>%
#   left_join(pruning.csnp, by = c("rep_num", "r2_thres","method")) %>% 
#   mutate(r2_thres = as.character(r2_thres))
# 
# head(pruning)


pruningAdjR2 <- pruningAdjR2.var %>%
  left_join(pruningAdjR2.csnp, by = c("rep_num", "r2_thres", "method")) %>%
  mutate(r2_thres = as.character(r2_thres))

head(pruningAdjR2)


causal    <- causal    %>% 
  mutate(r2_thres = as.character(r2_thres))

head(causal)


causalSum <- causalSum %>% 
  mutate(r2_thres = as.character(r2_thres))

head(causalSum)


dat <- bind_rows(pruningAdjR2,
                 causal,
                 causalSum)

head(dat)



#
# plot the graph
#
#=================================


# boxplot + coverage of causal SNPs by replicates : pruning + WITHOUT adjusted R2
#-----------------------------------------------------------------------------------------

# compute causal‐variant median, from individual level data
causal.med <- median(causal$R2sd_per)
causal.med

# compute causal‐variant median, from summary level data
causalSum.med <- median(causalSum$R2sd_per)
causalSum.med


# plot.pruning <- ggplot(dat %>% filter(method== "pruning" | method == "causal" | method == "causalSum"),
#                        aes(x = factor(r2_thres), y = R2sd_per)) +
#   # boxplot
#   geom_boxplot(outlier.shape = NA, width = 0.7) +
#   # dashed reference line
#   geom_hline(yintercept = causal.med,
#              linetype = "dashed", size = 0.7, color = "red") +
#   geom_hline(yintercept = causalSum.med,
#              linetype = "dashed", size = 0.7, color = "red") +
#   # jittered points, mapping colour/shape/size to csnp
#   geom_jitter(aes(colour = factor(csnp),
#                   shape  = factor(csnp),
#                   size   = factor(csnp)),
#               width  = 0.15,
#               height = 0,
#               alpha  = 0.8) +
#   # manual colour and shape scales
#   scale_colour_manual(name   = "CSNP inclusion",
#                       values = c("0" = "grey50", "1" = "firebrick"),
#                       labels = c("0" = "No",       "1" = "Yes")) +
#   scale_shape_manual(name   = "CSNP inclusion",
#                      values = c("0" = 16, 
#                                 "1" = 16),
#                      labels = c("0" = "No", "1" = "Yes")) +
#   # manual size scale (hide legend)
#   scale_size_manual(values = c("0" = 0.5, 
#                                "1" = 1), guide = FALSE) +
#   # combine legends into one and override point size
#   guides(colour = guide_legend(override.aes = list(size = 2)),
#          shape  = guide_legend(override.aes = list(size = 2))) +
#   # title and axis labels
#   labs(
#     title = "Pruning (one causal SNP + without adjusted R²)",
#     x     = "r² threshold",
#     y     = "Variance explained, R² (%)"
#   ) +
#   # y-scale
#   scale_y_continuous(limits = c(37, 43),
#                      breaks = seq(37, 43, by = 2)) +
#   # theme adjustments
#   theme_minimal() +
#   theme(
#     plot.title      = element_text(size = 12, face = "bold", hjust = 0),
#     axis.text.x     = element_text(angle = 90, vjust = 0.5, hjust = 1),
#     axis.title.y    = element_text(size = 10),
#     legend.title    = element_text(size = 11),
#     legend.text     = element_text(size = 10),
#     legend.position = "right"
#   )
# 
# 
# plot.pruning


# boxplot + coverage of causal SNPs by replicates : modified pruning
#-----------------------------------------------------------------------------------------


plot.pruningAdjR2 <- ggplot(dat %>% filter(method== "pruningAdjR2" | method == "causal" | method == "causalSum"), 
                            aes(x = factor(r2_thres), y = R2sd_per)) +
  # boxplot
  geom_boxplot(outlier.shape = NA, width = 0.7) +
  # dashed reference line
  geom_hline(yintercept = causal.med,
             linetype = "dashed", linewidth = 0.7, color = "red") +
  geom_hline(yintercept = causalSum.med,
             linetype = "dashed", linewidth = 0.7, color = "red") +
  # jittered points, mapping colour/shape/size to csnp
  geom_jitter(aes(colour = factor(csnp),
                  shape  = factor(csnp),
                  size   = factor(csnp)),
              width  = 0.15,
              height = 0,
              alpha  = 0.8) +
  # manual colour and shape scales
  scale_colour_manual(name   = "True",
                      values = c("0" = "grey50", "1" = "firebrick"),
                      labels = c("0" = "No",       "1" = "Yes")) +
  scale_shape_manual(name   = "True",
                     values = c("0" = 16, 
                                "1" = 16),
                     labels = c("0" = "No", "1" = "Yes")) +
  # manual size scale (hide legend)
  scale_size_manual(values = c("0" = 0.5, 
                               "1" = 1.0), guide = "none") +
  # combine legends into one and override point size
  # guides(colour = guide_legend(override.aes = list(size = 2)),
  #        shape  = guide_legend(override.aes = list(size = 2))) +
  guides(
    colour = guide_legend(override.aes = list(size = 2, shape = 16))
    # remove the shape override line
  )+
  # title and axis labels
  labs(
    title = NULL,
    x     = "r² pruning threshold",
    y     = "Variance explained, R² (%)"
  ) +
  # y-scale
  scale_y_continuous(limits = c(37, 43),
                     breaks = seq(37, 43, by = 2)) +
  # theme adjustments
  theme_minimal() +
  theme(
    plot.title      = element_text(size = 12, face = "bold", hjust = 0),
    axis.text.x     = element_text(angle = 90, vjust = 0.5, hjust = 1),
    axis.title.y    = element_text(size = 10),
    legend.title    = element_text(size = 11),
    legend.text     = element_text(size = 10),
    legend.position = "right"
  )


plot.pruningAdjR2













# Combine the two plots into a single column
plot.pruningComb <- plot_grid(
  plot.pruning,
  plot.pruningAdjR2,
  labels     = c("A", "B"),  # optional panel labels
  label_size = 10,
  ncol       = 1,
  align      = "v"
)

# Draw the combined figure
plot.pruningComb



# save the plot
ggsave(plot.pruningComb,
       filename="simulation_1csnp_pruning_csnp_20250805.pdf",
       #       path = "plot/simulation",
       scale = 0.9,
       width = 16,
       height = 8,
       units = "in",
       dpi = 300)



#
# box plot + IV number
#
#================================================================


# box plot for R2
plot.R2 <- ggplot(dat, aes(x = factor(r2_thres), 
                           y = R2sd_per, 
                           color = method)) +
  geom_boxplot(position = position_dodge(width = 0.8),
               width = 0.7) +           # narrow boxes a bit
  geom_hline(yintercept = causal.med, 
             linetype = "dashed",
             size=0.7,
             color="red") +
  geom_hline(yintercept = causalSum.med,
             linetype = "dashed",
             size=0.7,
             color="red") +
  scale_y_continuous(limits = c(37, 43),
                     breaks = seq(35, 43, by = 2)) +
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

plot.R2


# plot SNP number plot
plot.iv <- ggplot(dat, aes(x = factor(r2_thres), 
                           y = nsnp, 
                           color = method)) +
  geom_boxplot(position = position_dodge(width = 0.8),
               width = 0.7) +           # narrow boxes a bit
  geom_hline(yintercept = 1,
             linetype = "dashed",
             size=0.7,
             color="red") +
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

plot.iv


# combine two graphs together
combined.plot <- plot_grid(
  plot.R2, 
  plot.iv,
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
       filename="simulation_1csnp_pruning_iv_20250805.pdf",
       #       path = "plot/simulation",
       scale = 0.9,
       width = 16,
       height = 8,
       units = "in",
       dpi = 300)







#
#
# 2) Box plots for two causal variants: R2 (without or with adjusted R2 adjustment)
#
#========================================================================================


rm(list=ls())
#setwd("/home/az452/rds/hpc-work/cisMR_iv")
setwd("~/Dropbox (Personal)/cambridge/projects/cisMR_iv_new/script/checking_20250612/simulatioin/")
library(tidyr)
library(dplyr)
library(data.table)
library(ggplot2)
library(cowplot)
library(grid)
library(purrr)


# update in the results
load("data/simulation/rdata_haptoglobin_simulation_2csnp_results_20250805.RData")

#load("rdata_haptoglobin_simulation_2csnp_results_20250805.RData")

#
# Data organization 
#
#========================


# pruning + data = variance explained
#---------------------------------------------
pruning.var <- do.call(rbind, lapply(pruning.results, function(x) x[["prune.R2"]])) %>% 
  select(rep_num,r2_thres,nsnp,R2sd_per) %>% 
  mutate(method="pruning")

head(pruning.var)


# pruning + data = coverage of causal variants
#----------------------------------------------------
csnp_rsid <- csnp.results[[1]]$csnp.snplist

r2_thres  <- pruning.results[[1]]$prune.R2 %>%
  pull(r2_thres)

pruning.csnp <- map_dfr(
  
  pruning.results,
  function(pr) {
    
    # per‐replicate vector of 0/1 for your causal SNPs
    csnp_vec <- pr$prune.snplist %>%
      filter(rsid %in% csnp_rsid) %>%
      select(starts_with("r2_")) %>%
      summarise(across(everything(), sum)) %>% 
      unlist(use.names = FALSE) %>%
      as.integer()
    
    # the replicate index
    rep_num <- pr$prune.snplist %>%
      filter(rsid %in% csnp_rsid) %>%
      pull(rep_num) %>%
      unique()
    
    # assemble one tibble for this replicate
    data.frame(
      method = "pruning",
      rep_num  = rep_num,
      r2_thres = r2_thres,
      csnp     = csnp_vec
    )
  }
)

head(pruning.csnp)


# pruningAdjR2 + data = variance explained
#---------------------------------------------
pruningAdjR2.var <- do.call(rbind, lapply(pruningAdjR2.results, function(x) x[["prune.R2"]])) %>% 
  select(rep_num,r2_thres,nsnp,R2sd_per) %>% 
  mutate(method="pruningAdjR2")

head(pruningAdjR2.var)


# pruningAdjR2 + data = coverage of causal variants
#----------------------------------------------------
csnp_rsid <- csnp.results[[1]]$csnp.snplist

r2_thres  <- pruningAdjR2.results[[1]]$prune.R2 %>%
  pull(r2_thres)

pruningAdjR2.csnp <- map_dfr(
  
  pruningAdjR2.results,
  function(pr) {
    
    # per‐replicate vector of 0/1 for your causal SNPs
    csnp_vec <- pr$prune.snplist %>%
      filter(rsid %in% csnp_rsid) %>%
      select(starts_with("r2_")) %>%
      summarise(across(everything(), sum)) %>% 
      unlist(use.names = FALSE) %>%
      as.integer()
    
    # the replicate index
    rep_num <- pr$prune.snplist %>%
      filter(rsid %in% csnp_rsid) %>%
      pull(rep_num) %>%
      unique()
    
    # assemble one tibble for this replicate
    data.frame(
      method = "pruningAdjR2",
      rep_num  = rep_num,
      r2_thres = r2_thres,
      csnp     = csnp_vec
    )
  }
)

head(pruningAdjR2.csnp)



# causal SNPs + individual level data
#----------------------------------------------
causal <- do.call(rbind, lapply(csnp.results, function(x) x[["csnp.R2"]])) %>% 
  mutate(method="causal",
         r2_thres="True (ind)",
         nsnp=2,
         csnp=2) %>% 
  rename(R2sd_per=R2_per)

head(causal)


# causal SNPs + summary level data
#----------------------------------------------
causalSum <- do.call(rbind, lapply(csnpSum.results, function(x) x[["csnp.R2"]])) %>% 
  mutate(method="causalSum",
         r2_thres="True (sum)",
         nsnp=2,
         csnp=2) %>% 
  rename(R2sd_per=R2_per)

head(causalSum)


# combine results
#----------------------
pruning <- pruning.var %>%
  left_join(pruning.csnp, by = c("rep_num", "r2_thres","method")) %>% 
  mutate(r2_thres = as.character(r2_thres))

head(pruning)


pruningAdjR2 <- pruningAdjR2.var %>%
  left_join(pruningAdjR2.csnp, by = c("rep_num", "r2_thres", "method")) %>%
  mutate(r2_thres = as.character(r2_thres))

head(pruningAdjR2)


causal    <- causal    %>% 
  mutate(r2_thres = as.character(r2_thres))

head(causal)


causalSum <- causalSum %>% 
  mutate(r2_thres = as.character(r2_thres))

head(causalSum)


dat <- bind_rows(pruning, 
                 pruningAdjR2,
                 causal,
                 causalSum)

head(dat)



#
# plot the graph
#
#=================================


# boxplot + coverage of causal SNPs by replicates : pruning + WITHOUT adjusted R2
#-----------------------------------------------------------------------------------------

# compute causal‐variant median, from individual level data
causal.med <- median(causal$R2sd_per)
causal.med

# compute causal‐variant median, from summary level data
causalSum.med <- median(causalSum$R2sd_per)
causalSum.med


# r2 between two causal SNPs 
# causal.r2 <- 0.5^2

plot.pruning <- ggplot(dat %>% filter(method== "pruning" | method == "causal" | method == "causalSum"),
                       aes(x = factor(r2_thres), y = R2sd_per)) +
  geom_boxplot(outlier.shape = NA, width = 0.7) +
  geom_hline(yintercept = causal.med,
             linetype = "dashed",
             size=0.7,
             color="red") +
  geom_hline(yintercept = causalSum.med,
             linetype = "dashed",
             size=0.7,
             color="red") +
  geom_jitter(aes(colour = factor(csnp),
                  shape  = factor(csnp),
                  size   = factor(csnp)),
              width  = 0.15,
              height = 0,
              alpha  = 0.8) +
  # hide color + size legends
  scale_colour_manual(guide = FALSE,
                      values = c("0" = "grey50", "1" = "firebrick", "2" = "dodgerblue")) +
  scale_size_manual(guide = FALSE,
                    values = c("0" = 0.5, 
                               "1" = 0.5, 
                               "2" = 1)) +
  # single legend driven by shape, but override colour + shape + a fixed size
  scale_shape_manual(
    name   = "CSNP inclusion",
    values = c("0" = 16,    # solid
               "1" = 16,   # solid
               "2" = 16),  # solid
    labels = c("0" = "No", "1" = "Yes (1)", "2" = "Yes (2)"),
    guide  = guide_legend(override.aes = list(
      shape  = c(16,  16, 16),
      colour = c("grey50", "firebrick", "dodgerblue"),
      size   = 3         # same key size for all three entries
    ))
  ) +
  labs(
    title = "Pruning (two causal SNPs + without adjusted R2)",
    x     = "r² threshold",
    y     = "Variance explained, R² (%)"
  ) +
  scale_y_continuous(limits = c(28, 43),
                     breaks = seq(28, 43, by = 2)) +
  theme_minimal() +
  theme(
    plot.title      = element_text(size = 12, face = "bold", hjust = 0),
    axis.text.x     = element_text(angle = 90, vjust = 0.5, hjust = 1),
    axis.title.y    = element_text(size = 10),
    legend.title    = element_text(size = 11),
    legend.text     = element_text(size = 10),
    legend.position = "right"
  )

plot.pruning


# boxplot + coverage of causal SNPs by replicates : pruning + WITH adjusted R2
#-----------------------------------------------------------------------------------------

plot.pruningAdjR2 <- ggplot(dat %>% filter(method== "pruningAdjR2" | method == "causal" | method == "causalSum"),
                            aes(x = factor(r2_thres), y = R2sd_per)) +
  geom_boxplot(outlier.shape = NA, width = 0.7) +
  geom_hline(yintercept = causal.med,
             linetype = "dashed",
             size=0.7,
             color="red") +
  geom_hline(yintercept = causalSum.med,
             linetype = "dashed",
             size=0.7,
             color="red") +
  geom_jitter(aes(colour = factor(csnp),
                  shape  = factor(csnp),
                  size   = factor(csnp)),
              width  = 0.15,
              height = 0,
              alpha  = 0.8) +
  # hide color + size legends
  scale_colour_manual(guide = FALSE,
                      values = c("0" = "grey50", "1" = "firebrick", "2" = "dodgerblue")) +
  scale_size_manual(guide = FALSE,
                    values = c("0" = 0.5, 
                               "1" = 0.5, 
                               "2" = 1)) +
  # single legend driven by shape, but override colour + shape + a fixed size
  scale_shape_manual(
    name   = "CSNP inclusion",
    values = c("0" = 16,   # solid
               "1" = 16,   # solid
               "2" = 16),  # solid
    labels = c("0" = "No", "1" = "Yes (1)", "2" = "Yes (2)"),
    guide  = guide_legend(override.aes = list(
      shape  = c(16,  16, 16),
      colour = c("grey50", "firebrick", "dodgerblue"),
      size   = 3         # same key size for all three entries
    ))
  ) +
  labs(
    title = "Pruning (two causal SNPs + with adjusted R2)",
    x     = "r² threshold",
    y     = "Variance explained, R² (%)"
  ) +
  scale_y_continuous(limits = c(28, 43),
                     breaks = seq(28, 43, by = 2)) +
  theme_minimal() +
  theme(
    plot.title      = element_text(size = 12, face = "bold", hjust = 0),
    axis.text.x     = element_text(angle = 90, vjust = 0.5, hjust = 1),
    axis.title.y    = element_text(size = 10),
    legend.title    = element_text(size = 11),
    legend.text     = element_text(size = 10),
    legend.position = "right"
  )

plot.pruningAdjR2




# Combine the two plots into a single column
plot.pruningComb <- plot_grid(
  plot.pruning,
  plot.pruningAdjR2,
  labels     = c("A", "B"),  # optional panel labels
  label_size = 10,
  ncol       = 1,
  align      = "v"
)

# Draw the combined figure
plot.pruningComb



# save the plot
ggsave(plot.pruningComb,
       filename="simulation_2csnp_pruning_csnp_20250805.pdf",
       #       path = "plot/simulation",
       scale = 0.9,
       width = 16,
       height = 8,
       units = "in",
       dpi = 300)



#
# box plot + IV number
#
#================================================================


# box plot for R2
plot.R2 <- ggplot(dat, aes(x = factor(r2_thres), 
                           y = R2sd_per, 
                           color = method)) +
  geom_boxplot(position = position_dodge(width = 0.8),
               width = 0.7) +           # narrow boxes a bit
  geom_hline(yintercept = causal.med,
             linetype = "dashed",
             size=0.7,
             color="red") +
  geom_hline(yintercept = causalSum.med,
             linetype = "dashed",
             size=0.7,
             color="red") +
  scale_y_continuous(limits = c(28, 43),
                     breaks = seq(28, 63, by = 2)) +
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

plot.R2


# plot SNP number plot
plot.iv <- ggplot(dat, aes(x = factor(r2_thres), 
                           y = nsnp, 
                           color = method)) +
  geom_boxplot(position = position_dodge(width = 0.8),
               width = 0.7) +           # narrow boxes a bit
  geom_hline(yintercept = 2,
             linetype = "dashed",
             size=0.7,
             color="red") +
  scale_y_continuous(limits = c(1, 170),
                     breaks = seq(0, 170, by = 10)) +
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

plot.iv


# combine two graphs together
combined.plot <- plot_grid(
  plot.R2, 
  plot.iv,
  labels     = c("A", "B"),  
  label_size = 9,
  ncol       = 1,
  align      = "v",
  rel_widths = c(1, 1)
)

title_grob <- textGrob(
  label = "Two causal variants", 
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
       filename="simulation_2csnp_pruning_iv_20250805.pdf",
       #       path = "plot/simulation",
       scale = 0.9,
       width = 16,
       height = 8,
       units = "in",
       dpi = 300)


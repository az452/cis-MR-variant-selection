


#
# one causal variant
#
#===============================================================================


rm(list=ls())
setwd("/home/az452/rds/hpc-work/cisMR_iv")
library(tidyr)
library(dplyr)
library(data.table)
library(ggplot2)
library(cowplot)
library(grid)
library(purrr)


# load the dataset
load("data/simulation/rdata_haptoglobin_simulation_1csnp_results_20250709.RData")


# data processing
dat.1snp <- do.call(rbind, lapply(pruningAdjR2.results, function(x) x[["prune.R2"]])) %>% 
  select(rep_num,r2_thres,nsnp,R2sd_per)

head(dat.1snp)


# max R2 approach
max.1snp <- dat.1snp %>%
  group_by(rep_num) %>%
  slice_max(R2sd_per, n = 1, with_ties = FALSE) %>%
  ungroup() %>% 
  mutate(method="Max R2")

head(max.1snp)

# median R2 approach
median.1snp <- dat.1snp %>%
  group_by(rep_num) %>%
  mutate(diff_from_med = abs(R2sd_per - median(R2sd_per))) %>%
  slice_min(diff_from_med, n = 1, with_ties = FALSE) %>%
  ungroup() %>% 
  select(-diff_from_med) %>% 
  mutate(method="Median R2")


head(median.1snp)


# R2 using summary stats
causalSum.1snp <- do.call(rbind, lapply(csnpSum.results, function(x) x[["csnp.R2"]])) %>% 
  mutate(method="True (sum)",
         r2_thres=NA,
         nsnp=1) %>% 
  rename(R2sd_per=R2_per)

head(causalSum.1snp)


# R2 using individual level data
causal.1snp <- do.call(rbind, lapply(csnp.results, function(x) x[["csnp.R2"]])) %>% 
  mutate(method="True (ind)",
         r2_thres=NA,
         nsnp=1) %>% 
  rename(R2sd_per=R2_per)

head(causal.1snp)


# combine dataset for the plot
datcomb.1snp <- max.1snp %>% 
  bind_rows(median.1snp,causalSum.1snp,causal.1snp)

head(datcomb.1snp)


plot.1snp <- ggplot(datcomb.1snp, aes(x = method, y = R2sd_per)) +
  geom_boxplot(outlier.shape = NA, width = 0.6) +
  geom_jitter(width = 0.2, size = 1.5, alpha = 0.7, colour = "grey50") +
  geom_hline(yintercept = median(causalSum.1snp$R2sd_per),
             linetype    = "dashed",
             color       = "black",
             size        = 0.4) +
  scale_y_continuous(
    limits = c(35, 60),
    breaks = seq(35, 60, by = 5)
  ) +
  labs(
    x = NULL,
    y = "Variance explained, R² (%)",
    title = "1 causal SNP"
  ) +
  theme_minimal() +
  theme(
    axis.text.x  = element_text(size = 11),
    axis.title.y = element_text(size = 12),
    plot.title   = element_text(size = 14, face = "bold")
  )

plot.1snp



#
# two causal variants
#
#===============================================================================


load("data/simulation/rdata_haptoglobin_simulation_2csnp_results_20250709.RData")

# 3) Extract the pruning R² table ---------------------------------------------
dat.2snp <- map_dfr(pruningAdjR2.results, "prune.R2") %>%
  select(rep_num, r2_thres, nsnp, R2sd_per)

head(dat.2snp)

# 4) “Max R²” approach --------------------------------------------------------
max.2snp <- dat.2snp %>%
  group_by(rep_num) %>%
  slice_max(R2sd_per, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(method = "Max R2")

head(max.2snp)

# 5) “Median R²” approach -----------------------------------------------------
median.2snp <- dat.2snp %>%
  group_by(rep_num) %>%
  mutate(diff_from_med = abs(R2sd_per - median(R2sd_per))) %>%
  slice_min(diff_from_med, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(-diff_from_med) %>%
  mutate(method = "Median R2")

head(median.2snp)

# 6) True R² from summary‐statistic sum ----------------------------------------
causalSum.2snp <- map_dfr(csnpSum.results, "csnp.R2") %>%
  mutate(
    method   = "True (sum)",
    r2_thres = NA,
    nsnp     = 2
  ) %>%
  rename(R2sd_per = R2_per)

head(causalSum.2snp)

# 7) True R² from individual‐level data ---------------------------------------
causal.2snp <- map_dfr(csnp.results, "csnp.R2") %>%
  mutate(
    method   = "True (ind)",
    r2_thres = NA,
    nsnp     = 2
  ) %>%
  rename(R2sd_per = R2_per)

head(causal.2snp)

# 8) Combine all four methods -------------------------------------------------
datcomb.2snp <- bind_rows(
  max.2snp,
  median.2snp,
  causalSum.2snp,
  causal.2snp
)

head(datcomb.2snp)
table(datcomb.2snp$method)

# 9) Plot ----------------------------------------------------------------------

plot.2snp <- ggplot(datcomb.2snp, aes(x = method, y = R2sd_per)) +
  geom_boxplot(outlier.shape = NA, width = 0.6) +
  geom_jitter(width = 0.2, size = 1.5, alpha = 0.7, colour = "grey50") +
  geom_hline(yintercept = median(causalSum.2snp$R2sd_per),
             linetype    = "dashed",
             color       = "black",
             size        = 0.4) +
  scale_y_continuous(
    limits = c(30, 60),
    breaks = seq(30, 60, by = 5)
  ) +
  labs(
    x     = NULL,
    y     = "Variance explained, R² (%)",
    title = "2 causal SNPs"
  ) +
  theme_minimal() +
  theme(
    axis.text.x  = element_text(size = 11),
    axis.title.y = element_text(size = 12),
    plot.title   = element_text(size = 14, face = "bold")
  )

plot.2snp



#
# combine graphs together
#
#==========================================


combined_plot <- plot_grid(
  plot.1snp,
  plot.2snp,
  labels     = c("A", "B"),  # optional panel letters
  label_size = 12,
  ncol       = 1,
  align      = "v"
)

combined_plot



# save the plot
ggsave(combined_plot,
       filename="simulation_ld-pruning_selection_20250712.pdf",
       path = "plot/simulation",
       scale = 0.9,
       width = 10,
       height = 10,
       units = "in",
       dpi = 300)



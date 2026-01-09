

#===============================================================================
#
# Plot 1: R2 plot for 15 genes (05/08/2025)
#
#===============================================================================


rm(list = ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggpubr)


# Load data
load("data/pQTLs_examples/rdata_moreGenes_R2_results_20250805.RData")


# Data management
#-------------------------------
lead <- pruneAdjR2.R2 %>% 
  select(gene, r2_thres, nsnp, R2_sd) %>% 
  filter(r2_thres == 0) %>%
  mutate(method = "Lead") %>%
  select(gene, method, niv = nsnp, R2 = R2_sd)

head(lead)

prune <- pruneAdjR2.R2 %>% 
  select(gene, r2_thres, nsnp, R2_sd) %>% 
  filter(r2_thres %in% c(0.1, 0.2, 0.4)) %>%
  mutate(method = case_when(
    r2_thres == 0.1 ~ "Pruning (0.1)",
    r2_thres == 0.2 ~ "Pruning (0.2)",
    r2_thres == 0.4 ~ "Pruning (0.4)"
  )) %>%
  select(gene, method, niv = nsnp, R2 = R2_sd)

head(prune)


cojo <- cojo.R2 %>% 
  filter(collinear %in% c(0.1, 0.5, 0.9)) %>%
  mutate(method = case_when(
    collinear == 0.1 ~ "COJO (0.1)",
    collinear == 0.5 ~ "COJO (0.5)",
    collinear == 0.9 ~ "COJO (0.9)"
  )) %>%
  select(gene, method, niv = nsnp, R2 = R2_sd)

head(cojo)


pca <- pca.R2 %>% 
  filter(ldvar_spec %in% c(90, 95, 99)) %>%
  mutate(method = case_when(
    ldvar_spec == 90 ~ "PCA (90%)",
    ldvar_spec == 95 ~ "PCA (95%)",
    ldvar_spec == 99 ~ "PCA (99%)"
  )) %>%
  select(gene, method, niv = nPCs, R2 = R2_per)

head(pca)


susie <- susie.R2 %>%
  mutate(method = "SuSiE") %>%
  select(gene, method, niv = nsnp, R2)

head(susie)


# combined dataframe 

## genes to be remove 
gene.exlist <- c("CFB", "C1S", "GGH")

dat <- bind_rows(lead, prune, cojo, pca, susie) %>% 
  filter(!(gene %in% gene.exlist))



# gene order by median R2 value
#------------------------------
gene_order <- dat %>% 
  group_by(gene) %>% 
  summarise(med = median((R2 / R2[method=="Lead"][1])[method!="Lead"], na.rm=TRUE), .groups="drop") %>% 
  arrange(med) %>% 
  pull(gene)


# finalize data
#---------------------------
plot_data <- dat %>%
  mutate(gene = factor(gene, levels = gene_order),
         method = factor(method, levels = c("Lead",
                                            "Pruning (0.1)", "Pruning (0.2)", "Pruning (0.4)",
                                            "COJO (0.1)", "COJO (0.5)", "COJO (0.9)",
                                            "PCA (90%)", "PCA (95%)", "PCA (99%)", "SuSiE")),
         method_base = case_when(
           str_detect(method, "Pruning") ~ "Pruning",
           str_detect(method, "COJO") ~ "COJO",
           str_detect(method, "PCA") ~ "PCA",
           TRUE ~ as.character(method)
         ),
         fill_color = case_when(
           method_base == "Lead" ~ "#e6ab22",
           method_base == "Pruning" ~ "#5db7e8",
           method_base == "COJO" ~ "#d66000",
           method_base == "PCA" ~ "#0d76b3",
           method_base == "SuSiE" ~ "#009a71"
         )) %>% 
  group_by(gene) %>%
  mutate(R2_norm = R2 / R2[method == "Lead"]) %>%
  ungroup() %>% 
  arrange(gene, method)


# Plotting
#--------------------

global_y_min    <- 0
global_y_max    <- ceiling(max(plot_data$R2_norm, na.rm = TRUE) * 10) / 10
global_y_limits <- c(global_y_min, global_y_max)
global_y_breaks <- seq(from = global_y_min, to = global_y_max, by = 2)

plot_gene_panel <- function(gene_name, data, y_limits, y_breaks) {
  gene_data <- data %>% filter(gene == gene_name)
  
  pbar_gene <- ggplot(gene_data, aes(x = method, y = R2_norm, fill = fill_color)) +
    geom_bar(stat = "identity") +
    labs(y = bquote("Normalised " * R^2 * " (" * .(gene_name) * ")")) +
    theme_minimal() +
    theme(
      axis.text.x         = element_text(angle = 0, hjust = 0.5, size = 9, face = "bold"),
      panel.grid.major.x  = element_blank(),
      axis.title.x        = element_blank(),
      plot.margin         = margin(t = 0, r = 0, b = 8, l = 0)
    ) +
    scale_fill_identity() +
    scale_x_discrete(labels = function(x) gsub(" \\(", "\n(", x), expand = c(0, 0)) +
    scale_y_continuous(limits = y_limits, breaks = y_breaks)
  
  table_data_gene <- gene_data %>%
    mutate(R2_norm = round(R2_norm, 1)) %>%
    select(method, niv, R2_norm) %>%
    pivot_longer(cols = c("niv", "R2_norm"), names_to = "row_label", values_to = "value")
  
  ptable_gene <- ggplot(table_data_gene, aes(x = method, y = row_label)) +
    geom_tile(fill = "white", color = "black") +
    geom_text(aes(label = value)) +
    scale_y_discrete(
      limits = c("R2_norm", "niv"),
      labels = c(expression("Norm " * R^2), "IVs")
    ) +
    scale_x_discrete(expand = c(0, 0)) +
    theme_minimal() +
    theme(
      axis.title   = element_blank(),
      panel.grid   = element_blank(),
      axis.text.x  = element_blank(),
      axis.text.y  = element_text(size = 8, face = "bold"),
      plot.margin  = margin(t = -5, r = 20, b = 0, l = 20)
    )
  
  ggarrange(pbar_gene, ptable_gene, ncol = 1, heights = c(10, 1), align = "v")
}

# Build panels for each gene (show x labels on all)
gene_plots <- lapply(levels(plot_data$gene), function(g) {
  plot_gene_panel(
    g, plot_data,
    y_limits = global_y_limits,
    y_breaks = global_y_breaks
  )
})

# Arrange final panel (no overall Y title)
final_panel <- ggarrange(plotlist = gene_plots, ncol = 3, nrow = 5)

final_panel

ggsave(plot = final_panel,
       filename = "15geneRegions_20250805_R2norm.pdf",
       path = "plot/moreGenes",
       scale = 0.9,
       width = 22,
       height = 21,
       units = "in",
       dpi = 300)



#===============================================================================
#
# Plot 2:
#   Make a summary plot - region plot + rank plot + box plot (05/08/2025)
#   Excluding gene regions with missing data
#   exclude genes: CFB, C1S and GGH
#
#===============================================================================


#
# box plot byx gene
#
#=========================================================

# Clear workspace and set working directory
rm(list=ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")


# Load required libraries
library(dplyr)
library(tidyr)
library(data.table)
library(ggplot2)
library(patchwork)
library(stringr)


# Load data
load("data/pQTLs_examples/rdata_moreGenes_R2_results_20250805.RData")


# Exclude gene list
gene.exlist <- c("CFB", "C1S", "GGH")

# Data preparation for rank and boxplot
# -------------------------------------

# Meta data
gene <- gene.meta %>% 
  filter(!gene %in% gene.exlist) %>% 
  select(gene, chr, all_cisvar, nonLead_cisprop = "non-lead_cisprop")


# Results for lead variant
lead <- pruneAdjR2.R2 %>% 
  filter(nsnp == 1) %>% 
  filter(!gene %in% gene.exlist) %>% 
  select(gene, lead = R2_sd)


# Results for pruning at 0.1
prune.0.1 <- pruneAdjR2.R2 %>% 
  filter(r2_thres == 0.1) %>%
  filter(!gene %in% gene.exlist) %>% 
  select(gene, prune_0.1 = R2_sd)


# Results for pruning at 0.2
prune.0.2 <- pruneAdjR2.R2 %>% 
  filter(r2_thres == 0.2) %>%
  filter(!gene %in% gene.exlist) %>% 
  select(gene, prune_0.2 = R2_sd)


# Results for pruning at 0.4
prune.0.4 <- pruneAdjR2.R2 %>% 
  filter(r2_thres == 0.4) %>% 
  filter(!gene %in% gene.exlist) %>%
  select(gene, prune_0.4 = R2_sd)


# Results for cojo at 0.1
cojo.0.1 <- cojo.R2 %>% 
  filter(collinear == 0.1) %>%
  filter(!gene %in% gene.exlist) %>% 
  select(gene, cojo_0.1 = R2_sd)


# Results for cojo at 0.5
cojo.0.5 <- cojo.R2 %>% 
  filter(collinear == 0.5) %>%
  filter(!gene %in% gene.exlist) %>% 
  select(gene, cojo_0.5 = R2_sd)


# Results for cojo at 0.9
cojo.0.9 <- cojo.R2 %>% 
  filter(collinear == 0.9) %>%
  filter(!gene %in% gene.exlist) %>% 
  select(gene, cojo_0.9 = R2_sd)


# Results for susie
susie <- susie.R2 %>%
  filter(!gene %in% gene.exlist) %>% 
  select(gene, susie = R2)


# Results for pca at 90%
pca.90 <- pca.R2 %>% 
  filter(ldvar_spec == 90) %>% 
  filter(!gene %in% gene.exlist) %>% 
  select(gene, pca_90 = R2_per)


# Results for pca at 95%
pca.95 <- pca.R2 %>% 
  filter(ldvar_spec == 95) %>%
  filter(!gene %in% gene.exlist) %>% 
  select(gene, pca_95 = R2_per)

# Results for pca at 99%
pca.99 <- pca.R2 %>% 
  filter(ldvar_spec == 99) %>%
  filter(!gene %in% gene.exlist) %>% 
  select(gene, pca_99 = R2_per)

# Combine datasets together
dat <- gene %>% 
  left_join(lead, by = "gene") %>% 
  left_join(prune.0.1, by = "gene") %>%
  left_join(prune.0.2, by = "gene") %>%
  left_join(prune.0.4, by = "gene") %>% 
  left_join(cojo.0.1, by = "gene") %>%
  left_join(cojo.0.5, by = "gene") %>%
  left_join(cojo.0.9, by = "gene") %>%
  left_join(susie, by = "gene") %>% 
  left_join(pca.90, by = "gene") %>%
  left_join(pca.95, by = "gene") %>%
  left_join(pca.99, by = "gene")


head(dat)

# Normalize the data: normalized by variance explained by the lead variant
dat_matrix <- as.matrix(dat[, c("lead", "prune_0.1", "prune_0.2", "prune_0.4", 
                                "cojo_0.1", "cojo_0.5", "cojo_0.9",
                                "susie", "pca_90", "pca_95", "pca_99")]) / dat$lead

# Combine normalized columns back with the rest of the data frame
dat_norm <- cbind(dat[, c("gene", "chr", "all_cisvar", "nonLead_cisprop")], dat_matrix)

# Pivot data to long format
dat_long <- dat_norm %>%
  pivot_longer(cols = lead:pca_99, names_to = "methods", values_to = "R2_norm") %>%
  mutate(
    gene = factor(gene, levels = unique(dat$gene)),
    methods = factor(methods, 
                     levels = c("lead", "prune_0.1", "prune_0.2", "prune_0.4", 
                                "cojo_0.1", "cojo_0.5", "cojo_0.9",
                                "susie", "pca_90", "pca_95", "pca_99"),
                     labels = c("lead", "Pruning (0.1)", "Pruning (0.2)", "Pruning (0.4)",
                                "COJO (0.1)", "COJO (0.5)", "COJO (0.9)",
                                "SuSiE", "PCA (90%)", "PCA (95%)", "PCA (99%)"))
  )

# Remove the lead variant from the dataframe
dat_long1 <- dat_long %>% 
  filter(methods != "lead")

# Calculate the median R2_norm for each gene and order by median
median_order <- dat_long1 %>%
  group_by(gene) %>%
  summarise(median_R2 = median(R2_norm, na.rm = TRUE)) %>%
  arrange(median_R2) %>% 
  pull(gene)

median_order

# Reorder genes based on median R2_norm
dat_long2 <- dat_long1 %>%
  mutate(gene = factor(gene, levels = median_order))


head(dat_long2)

#check missingness in R2_norm
dat_long2 %>% filter(is.na(R2_norm))
dat_long2 %>% filter(!is.finite(R2_norm))


# Create boxplot with customized colors and shapes
# -----------------------------------------------

# Define legend order, colors, and shapes
method_breaks <- c("Pruning (0.1)", "Pruning (0.2)", "Pruning (0.4)",
                   "COJO (0.1)", "COJO (0.5)", "COJO (0.9)",
                   "PCA (90%)", "PCA (95%)", "PCA (99%)",
                   "SuSiE")

method_colors <- c("Pruning (0.1)" = "#5db7e8",
                   "Pruning (0.2)" = "#5db7e8",
                   "Pruning (0.4)" = "#5db7e8",
                   "COJO (0.1)" = "#d66000",
                   "COJO (0.5)" = "#d66000",
                   "COJO (0.9)" = "#d66000",
                   "PCA (90%)" = "#0d76b3",
                   "PCA (95%)" = "#0d76b3",
                   "PCA (99%)" = "#0d76b3",
                   "SuSiE" = "#009a71")

method_shapes <- c("Pruning (0.1)" = 16,  # Dot
                   "Pruning (0.2)" = 18,  # Diamond
                   "Pruning (0.4)" = 17,  # Triangle
                   "COJO (0.1)" = 16,     # Dot
                   "COJO (0.5)" = 18,     # Diamond
                   "COJO (0.9)" = 17,     # Triangle
                   "PCA (90%)" = 16,      # Dot
                   "PCA (95%)" = 18,      # Diamond
                   "PCA (99%)" = 17,      # Triangle
                   "SuSiE" = 16)          # Dot

# Create the boxplot
plot.box <- ggplot(dat_long2, aes(x = gene, y = R2_norm)) +
  geom_boxplot(aes(group = gene), outlier.shape = NA, width = 0.6, alpha = 0.2, color = "black") +
  geom_point(aes(color = methods, shape = methods), size = 1.5, position = position_jitter(width = 0, height = 0)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "black", linewidth = 0.4) +
  scale_y_continuous(
    breaks = seq(1, 6, by = 1),
    limits = c(min(dat_long2$R2_norm, na.rm = TRUE), max(dat_long2$R2_norm, na.rm = TRUE) + 0.5)
  ) +
  scale_color_manual(
    breaks = method_breaks,
    values = method_colors
  ) +
  scale_shape_manual(
    breaks = method_breaks,
    values = method_shapes
  ) +
  labs(
    x = NULL,
    y = expression(paste("Normalised ", R^2)),
    color = "Methods",
    shape = "Methods"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1)
  )

# Display the plot
plot.box


# save box plot
ggsave(plot=plot.box,
       filename = "15geneRegions_20250805_byGene.pdf",
       path = "plot/moreGenes",
       scale = 0.9,
       width = 10,
       height = 5,
       units="in",
       dpi = 300)



# make a box plot by method ranking
#----------------------------------------------------------------------


#
# rank plot
#
#------------------------------------------------------

# Compute ranks for each method within each gene
dat_long3 <- dat_long1 %>%
  group_by(gene) %>%
  mutate(rank_R2 = rank(-R2_norm, ties.method = "average")) %>%
  ungroup()

# Create a new column for split labels
dat_long3 <- dat_long3 %>%
  mutate(methods_split = str_replace(methods, " \\(", "\n("))

# Calculate median ranks for ordering methods
median_ranks <- dat_long3 %>%
  group_by(methods, methods_split) %>%  # Include methods_split for mapping
  summarise(median_rank = median(rank_R2, na.rm = TRUE), .groups = "drop") %>%
  arrange(median_rank)

# Get the ordered methods_split for x-axis
ordered_methods_split <- median_ranks$methods_split

# Reorder the methods_split factor
dat_long3$methods_split <- factor(dat_long3$methods_split, levels = ordered_methods_split)

# Create the boxplot with bold x-axis ticks
rank_plot <- ggplot(dat_long3, aes(x = methods_split, y = rank_R2)) +
  geom_boxplot() +
  scale_y_reverse(breaks = 1:10, limits = c(10, 1)) +  # Reverse y-axis, show all ticks 1 to 10
  labs(
    x = NULL,
    y = expression(paste("Rank by normalised ", R^2)),
    title = NULL
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5, face = "bold")  # Bold x-axis labels
  )

# Display the plot
rank_plot


# save box plot
ggsave(plot=rank_plot,
       filename = "15geneRegions_20250805_byMethod.pdf",
       path = "plot/moreGenes",
       scale = 0.9,
       width = 10,
       height = 5,
       units="in",
       dpi = 300)



#===========================================================================================
#
# Plot 3:
#  trajectory of R2 at different pruning threshold plot related to LD-pruning (05/08/2025)
#
#===========================================================================================


# aim: to explore the relationship between r2 thresholds and number of IVs
# aim: to explore the relationship between r2 thresholds and R2


rm(list = ls())
setwd("/rds/user/az452/hpc-work/cisMR_iv/")
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggpubr)

# Load data
load("data/pQTLs_examples/rdata_moreGenes_R2_results_20250805.RData")

dat <- pruneAdjR2.R2 %>% 
  select(gene, r2_thres, nsnp, R2_sd)


# excluded genes
gene.exlist <- c("CFB", "C1S", "GGH")

# gene order
# median R2, consistent with other graph
gene_order <- c("SDF2","SAA1","IL17RA","GRPEL1","PLOD2","FGG","F2","GDF15","AP2A2","IL2RA","POFUT1","CRP","SMOC1","LGALS3BP","VWA2") 


# filter out those genes
dat_filt <- dat %>%
  filter(!gene %in% gene.exlist) %>% 
  mutate(gene = factor(gene, levels = gene_order))

# %>% 
#   filter(R2_sd < 100) # remove impossible R2, which > 100


# compute normalized R2
dat_filt_norm <- dat_filt %>%
  group_by(gene) %>%
  # compute the baseline R2 for r2_thres == 0
  mutate(baseline = R2_sd[r2_thres == 0][1]) %>%
  # normalize
  mutate(R2norm   = R2_sd / baseline) %>%
  ungroup() %>%
  # drop the helper column if you like
  select(-baseline)

head(dat_filt_norm)


# data for r2 pruning threshold from 0 to 0.6
#----------------------------------------------------------
dat1 <- dat_filt_norm %>% 
  filter(r2_thres<=0.6)


# data for r2 pruning threshold from 0.62 to 0.8
# this is to illustrate abnormal behavior
#----------------------------------------------------------
dat2 <- dat_filt_norm %>% 
  filter(r2_thres>0.6)


# plot for r2 pruning threshold from 0 to 0.6
#----------------------------------------------------------

R2.plot1 <- ggplot(dat1, aes(x = r2_thres, y = R2norm, color = gene)) +
  geom_line(size = 0.8) +
  geom_point(size = 1.5) +
  scale_x_continuous(
    limits = c(0, 0.6),
    breaks = seq(0, 0.6, by = 0.02)
  ) +
  scale_y_continuous(
    limits = c(1, 7),               # adjust these to your observed R² range
    breaks = seq(1, 7, by = 1)
  ) +
  labs(
    x     = expression(r^2 ~ "pruning threshold"),
    y     = "Normalised R²",
    color = "Gene"
  ) +
  theme_minimal() +
  theme(
    legend.position   = "right",
    axis.text.x       = element_text(angle = 90, vjust = 0.5, hjust = 1),
    axis.title.x      = element_text(margin = margin(t = 8)),
    axis.title.y      = element_text(margin = margin(r = 8))
  )

R2.plot1


# plot for r2 pruning threshold from 0.62 to 0.8
# this is to illustrate abnormal behavior
#----------------------------------------------------------

R2.plot2 <- ggplot(dat2, aes(x = r2_thres, y = R2norm, color = gene)) +
  geom_line(size = 0.8) +
  geom_point(size = 1.5) +
  scale_x_continuous(
    limits = c(0.62, 0.8),
    breaks = seq(0.62, 0.8, by = 0.02)
  ) +
  scale_y_continuous(
    limits = c(1, max(dat2$R2norm)),               # adjust these to your observed R² range
  ) +
  labs(
    x     = expression(r^2 ~ "pruning threshold"),
    y     = "Normalised R²",
    color = "Gene"
  ) +
  theme_minimal() +
  theme(
    legend.position   = "right",
    axis.text.x       = element_text(angle = 90, vjust = 0.5, hjust = 1),
    axis.title.x      = element_text(margin = margin(t = 8)),
    axis.title.y      = element_text(margin = margin(r = 8))
  )

R2.plot2


# combine the graph side by side
combo <- ggarrange(
  R2.plot1 + theme(legend.position = "none"),
  R2.plot2 + theme(legend.position = "none"),
  ncol = 2,
  labels = c("A", "B"),
  widths = c(2, 1),              # A:B = 3:1
  common.legend = TRUE,
  legend = "right"
)
combo


# save the plot
ggsave(plot = combo,
       filename = "15geneRegions_20250805_R2norm_trajectory.pdf",
       path = "plot/moreGenes",
       scale = 0.9,
       width = 16,
       height = 8,
       units = "in",
       dpi = 300)




# r2 pruning threshold vs number of SNPs
#----------------------------------
# iv.plot <- ggplot(dat_filt_norm, aes(x = r2_thres, y = nsnp, color = gene)) +
#   geom_line(size = 0.8) +
#   geom_point(size = 1.5) +
#   scale_x_continuous(
#     limits = c(0, 0.8),
#     breaks = seq(0, 0.8, by = 0.02)
#   ) +
#   # scale_y_continuous(
#   #   limits = c(0, 40),
#   #   breaks = seq(0, 40, by = 5)
#   # ) +
#   labs(
#     x     = expression(r^2 ~ "pruning threshold"),
#     y     = "Number of SNPs",
#     color = "Gene"
#   ) +
#   theme_minimal() +
#   theme(
#     legend.position   = "right",
#     axis.text.x       = element_text(angle = 90, vjust = 0.5, hjust = 1),
#     axis.title.x      = element_text(margin = margin(t = 8)),
#     axis.title.y      = element_text(margin = margin(r = 8))
#   )
# 
# iv.plot



# # combine the two graph together
# #----------------------------------
# 
# 
# # drop legend from iv.plot
# iv_noleg <- iv.plot +
#   theme(legend.position = "none")
# 
# # combine with only one legend
# combined_plot <- cowplot::plot_grid(
#   R2.plot,      # retains its legend
#   iv_noleg,     # legend gone here
#   labels     = c("A", "B"),
#   label_size = 12,
#   ncol       = 1,
#   align      = "v"
# )
# 
# 
# combined_plot



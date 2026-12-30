#-------------------------------------------------------------------------------
# 3. Analysis of microbial community during colonization
# Yu, Usui, Frederickson
#-------------------------------------------------------------------------------


#-------------------------------------------------------------------------------
# Data and packages
#-------------------------------------------------------------------------------

# Packages
library(tidyverse)
library(ggplot2)
library(cowplot)
library(phyloseq)
library(vegan)
library(rbiom)
library(MCMCglmm)
library(ggrepel)

# Functions for HDPI intervals
HPDintervalupper <- function(x){return(HPDinterval(mcmc(x))[[2]])}
HPDintervallower <- function(x){return(HPDinterval(mcmc(x))[[1]])}

# Load microbial data (rarefied)
ps <- readRDS("./data/4_phyloseq_rare.rds")
ps@sam_data

# Convert to df
df <- psmelt(ps)

### CORRECTION: Remove potential chloroplast sequence being assigned as Marinilabiliaceae
ps <- phyloseq::subset_taxa(ps, species != " JC017 sp004296775")
df <- df %>% filter(!df$species == " JC017 sp004296775")


#-------------------------------------------------------------------------------
# Beta-diversity in common garden communities over time
#-------------------------------------------------------------------------------

# Filter to common garden samples
ps_exp_cg <- ps %>% subset_samples(!sample_day == 0)

# Melt data and grab meta-data
df_exp_cg <- psmelt(ps_exp_cg)
df_meta <- df_exp_cg %>% 
  select(Sample, sample_day, treatment, gen_ID, microbe_ID) %>% 
  distinct()
df_meta$gen_ID <- as.factor(df_meta$gen_ID)
df_meta$microbe_ID <- as.factor(df_meta$microbe_ID)

# Estimate common garden wunif distances
exp_wunif_cg	<- bdiv_distmat(ps_exp_cg@otu_table, weighted = TRUE, tree = ps_exp_cg@phy_tree, bdiv = "UniFrac")

# Order metadata
ordernames <- labels(exp_wunif_cg)
df_meta <- df_meta %>% arrange(match(Sample, ordernames))
ordernames
head(df_meta)

# Permanova
perm_wuni_m1_cg <- adonis2(exp_wunif_cg ~ sample_day*microbe_ID*gen_ID, data = df_meta, 
                           perm = 50000, method = "wunifrac", by = "terms")
perm_wuni_m1_cg

# PCoA unifrac distances for plotting
pcoa_wunif_cg <- wcmdscale(exp_wunif_cg, eig = TRUE)
pcoa_wunif_cg_df <- rownames_to_column(as.data.frame(pcoa_wunif_cg$points), var = "Sample")
pcoa_wunif_cg_df <- left_join(pcoa_wunif_cg_df, df_meta, by = "Sample") # join metadata

# Eigenvalues (% variance explained)
total_eigenvalue_sum <- sum(pcoa_wunif_cg$eig)
percentage_explained <- (pcoa_wunif_cg$eig/total_eigenvalue_sum)*100

# Day labels for plot
day_labels <- c("4"="Day 4", "9"="Day 9", "14"="Day 14")

# Figure 4A
pcoa_hull <- 
  pcoa_wunif_cg_df %>% 
  group_by(treatment, sample_day) %>% 
  slice(chull(Dim1, Dim2))

p1 <-
  ggplot(data = pcoa_wunif_cg_df, aes(x = Dim1, y = Dim2)) +
  geom_polygon(data = pcoa_hull, 
               aes(alpha = gen_ID, 
                   linetype = gen_ID,
                   color = microbe_ID, 
                   fill = microbe_ID)) +
  geom_point(aes(pch = gen_ID, color = microbe_ID), size = 1.5) +
  scale_color_manual(values = c("CDV" = "#A1B1C8FF",
                              "KSR" = "#E8C4A2FF",
                              "nomicro" = "#44A57CFF")) +
  scale_fill_manual(values = c("CDV" = "#A1B1C8FF",
                             "KSR" = "#E8C4A2FF",
                             "nomicro" = "#44A57CFF")) +
  scale_linetype_manual(values=c("CDV" = 5, "KSR" = 1)) +
  scale_shape_manual(values=c("CDV" = 1, "KSR" = 19)) +
  scale_alpha_manual(values=c("CDV" = 0, "KSR" = 0.6)) +
  scale_y_continuous(limit = c(-0.15, 0.25), breaks = seq(-0.1, 0.2, 0.1)) +
  scale_x_continuous(limit = c(-0.15, 0.25), breaks = seq(-0.1, 0.2, 0.1)) +
  xlab(paste0("Axis 1 (", round(percentage_explained[1],1), "%)")) +
  ylab(paste0("Axis 2 (", round(percentage_explained[2],1), "%)")) +
  theme_light() +
  labs(tag = "A") +
  theme(axis.text.x = element_text(size = 9),
        axis.text.y = element_text(size = 9),
        axis.title.x = element_text(size = 10),
        axis.title.y = element_text(size = 10),
        plot.tag = element_text(size = 15),
        panel.border = element_blank(),
        axis.line = element_line(colour = "black"),
        legend.position = "none",
        legend.background = element_blank(),
        panel.background = element_rect(color = NA),
        plot.margin = margin(10, 10, 10, 10)) +
  facet_grid(~sample_day, labeller = labeller(sample_day = day_labels)) + 
  theme(panel.spacing = unit(1.5, "lines"))
p1


#-------------------------------------------------------------------------------
# Beta-diversity in common garden microbes over time (Bray-Curtis; Figure S10)
#-------------------------------------------------------------------------------

# Estimate common garden BC distances
exp_bc_cg	<- bdiv_distmat(ps_exp_cg@otu_table, weighted = TRUE, tree = ps_exp_cg@phy_tree, bdiv = "Bray-Curtis")

# Order metadata
ordernames <- labels(exp_bc_cg)
df_meta <- df_meta %>% arrange(match(Sample, ordernames))
ordernames
head(df_meta)

# Permanova
perm_bc_m1_cg <- adonis2(exp_bc_cg ~ sample_day*microbe_ID*gen_ID, data = df_meta, 
                           perm = 50000, method = "bray", by = "terms")
perm_bc_m1_cg

# PCoA unifrac distances for plotting
pcoa_bc_cg <- wcmdscale(exp_bc_cg, eig = TRUE)
pcoa_bc_cg_df <- rownames_to_column(as.data.frame(pcoa_bc_cg$points), var = "Sample")
pcoa_bc_cg_df <- left_join(pcoa_bc_cg_df, df_meta, by = "Sample") # join metadata

# Eigenvalues (% variance explained)
total_eigenvalue_sum <- sum(pcoa_bc_cg$eig)
percentage_explained <- (pcoa_bc_cg$eig/total_eigenvalue_sum)*100

# Day labels for plot
day_labels <- c("4"="Day 4", "9"="Day 9", "14"="Day 14")

# Figure S10
pcoa_hull <- 
  pcoa_bc_cg_df %>% 
  group_by(treatment, sample_day) %>% 
  slice(chull(Dim1, Dim2))

p2 <-
  ggplot(data = pcoa_bc_cg_df, aes(x = Dim1, y = Dim2)) +
  geom_polygon(data = pcoa_hull, 
               aes(alpha = gen_ID, 
                   linetype = gen_ID,
                   color = microbe_ID, 
                   fill = microbe_ID)) +
  geom_point(aes(pch = gen_ID, color = microbe_ID), size = 1.5) +
  scale_color_manual(values = c("CDV" = "#A1B1C8FF",
                                "KSR" = "#E8C4A2FF",
                                "nomicro" = "#44A57CFF")) +
  scale_fill_manual(values = c("CDV" = "#A1B1C8FF",
                               "KSR" = "#E8C4A2FF",
                               "nomicro" = "#44A57CFF")) +
  scale_linetype_manual(values=c("CDV" = 5, "KSR" = 1)) +
  scale_shape_manual(values=c("CDV" = 1, "KSR" = 19)) +
  scale_alpha_manual(values=c("CDV" = 0, "KSR" = 0.6)) +
  scale_y_continuous(limit = c(-0.4, 0.6), breaks = seq(-0.3, 0.6, 0.2)) +
  scale_x_continuous(limit = c(-0.4, 0.6), breaks = seq(-0.3, 0.6, 0.2)) +
  xlab(paste0("Axis 1 (", round(percentage_explained[1],1), "%)")) +
  ylab(paste0("Axis 2 (", round(percentage_explained[2],1), "%)")) +
  theme_light() +
  labs(tag = "") +
  theme(axis.text.x = element_text(size = 9),
        axis.text.y = element_text(size = 9),
        axis.title.x = element_text(size = 10),
        axis.title.y = element_text(size = 10),
        plot.tag = element_text(size = 15),
        panel.border = element_blank(),
        axis.line = element_line(colour = "black"),
        legend.position = "none",
        legend.background = element_blank(),
        panel.background = element_rect(color = NA),
        plot.margin = margin(10, 10, 10, 10)) +
  facet_grid(~sample_day, labeller = labeller(sample_day = day_labels)) + 
  theme(panel.spacing = unit(1.5, "lines"))
p2


#-------------------------------------------------------------------------------
# What is happening to initially sterile hosts? (Figure S12)
#-------------------------------------------------------------------------------

# Filter for initially sterile hosts only
ps_exp_sterile <- ps_exp_cg %>% subset_samples(microbe_ID == "nomicro")
ps_exp_sterile@sam_data

# Melt data and grab meta-data
df_exp_sterile <- psmelt(ps_exp_sterile)
df_meta <- df_exp_sterile %>% 
  select(Sample, sample_day, treatment, gen_ID, microbe_ID) %>% 
  distinct()
df_meta$gen_ID <- as.factor(df_meta$gen_ID)
df_meta$microbe_ID <- as.factor(df_meta$microbe_ID)

# Estimate wunif distances between initially sterile hosts
exp_wunif_sterile	<- bdiv_distmat(ps_exp_sterile@otu_table, weighted = TRUE, 
                                  tree = ps_exp_sterile@phy_tree, bdiv = "UniFrac")

# Order metadata
ordernames <- labels(exp_wunif_sterile)
df_meta <- df_meta %>% arrange(match(Sample, ordernames))
ordernames
head(df_meta)

# PERMANOVA
perm_wuni_sterile <- adonis2(exp_wunif_sterile ~ sample_day*gen_ID, data = df_meta, 
                          perm = 50000, method = "wunifrac", by = "terms")
perm_wuni_sterile

# Eigenvalues (% variance explained)
pcoa_wunif_sterile <- wcmdscale(exp_wunif_sterile, eig = TRUE)
pcoa_wunif_sterile_df <- rownames_to_column(as.data.frame(pcoa_wunif_sterile$points), var = "Sample")
pcoa_wunif_sterile_df <- left_join(pcoa_wunif_sterile_df, df_meta, by="Sample")
total_eigenvalue_sum <- sum(pcoa_wunif_sterile$eig)
percentage_explained <- (pcoa_wunif_sterile$eig/total_eigenvalue_sum)*100

# Figure S12
pcoa_hull <- 
  pcoa_wunif_sterile_df %>% 
  group_by(gen_ID, sample_day) %>% 
  slice(chull(Dim1, Dim2))
p3 <- ggplot(data = pcoa_wunif_sterile_df, aes(x = Dim1, y = Dim2)) +
  geom_polygon(data = pcoa_hull, 
               aes(alpha = gen_ID, 
                   linetype = gen_ID,
                   color = microbe_ID, 
                   fill = microbe_ID)) +
  geom_point(aes(pch = gen_ID, color = microbe_ID), size = 1.5) +
  scale_color_manual(values = c("CDV" = "#A1B1C8FF",
                                "KSR" = "#E8C4A2FF",
                                "nomicro" = "#44A57CFF")) +
  scale_fill_manual(values = c("CDV" = "#A1B1C8FF",
                               "KSR" = "#E8C4A2FF",
                               "nomicro" = "#44A57CFF")) +
  scale_linetype_manual(values = c("CDV" = 5, "KSR" = 1)) +
  scale_shape_manual(values = c("CDV" = 1, "KSR" = 19)) +
  scale_alpha_manual(values = c("CDV" = 0, "KSR" = 0.6)) +
  scale_y_continuous(limit = c(-0.15, 0.15), breaks = seq(-0.1, 0.3, 0.1)) +
  scale_x_continuous(limit = c(-0.15, 0.15), breaks = seq(-0.1, 0.3, 0.1)) +
  xlab(paste0("Axis 1 (", round(percentage_explained[1],1), "%)")) +
  ylab(paste0("Axis 2 (", round(percentage_explained[2],1), "%)")) +
  theme_light() +
  labs(tag = "") +
  theme(axis.text.x = element_text(size = 9),
        axis.text.y = element_text(size = 9),
        axis.title.x = element_text(size = 10),
        axis.title.y = element_text(size = 10),
        plot.tag = element_text(size = 15),
        panel.border = element_blank(),
        axis.line = element_line(colour = "black"),
        legend.position = "none",
        legend.background = element_blank(),
        panel.background = element_rect(color = NA),
        plot.margin = margin(10, 10, 10, 10)) +
  facet_grid(~sample_day, labeller = labeller(sample_day = day_labels))
p3


#-------------------------------------------------------------------------------
# What is happening between CDV and KSR inoculated hosts?
#-------------------------------------------------------------------------------

# Filter to samples with initially CDV and KSR microbes only
ps_exp_nonsterile <- ps_exp_cg %>% 
  subset_samples(!microbe_ID == "nomicro")
ps_exp_nonsterile@sam_data

# Melt data and grab meta-data
df_exp_nonsterile <- psmelt(ps_exp_nonsterile)
df_meta <- df_exp_nonsterile %>% 
  select(Sample, sample_day, treatment, gen_ID, microbe_ID) %>% 
  distinct()
df_meta$gen_ID <- as.factor(df_meta$gen_ID)
df_meta$microbe_ID <- as.factor(df_meta$microbe_ID)

# Estimate wunif distances
exp_wunif_nonsterile <- bdiv_distmat(ps_exp_nonsterile@otu_table, weighted = TRUE, 
                                     tree = ps_exp_nonsterile@phy_tree, bdiv = "UniFrac")

# Order metadata
ordernames <- labels(exp_wunif_nonsterile)
df_meta <- df_meta %>% arrange(match(Sample, ordernames))
ordernames
head(df_meta)

# PERMANOVA
perm_wuni_nonsterile <- adonis2(exp_wunif_nonsterile ~ sample_day*microbe_ID, data = df_meta, 
                             perm = 50000, method = "wunifrac", by = "terms")
perm_wuni_nonsterile

# Eigenvalues (% variance explained)
pcoa_wunif_nonsterile <- wcmdscale(exp_wunif_nonsterile, eig = TRUE)
pcoa_wunif_nonsterile_df <- rownames_to_column(as.data.frame(pcoa_wunif_nonsterile$points), var = "Sample")
pcoa_wunif_nonsterile_df <- left_join(pcoa_wunif_nonsterile_df, df_meta, by = "Sample")
total_eigenvalue_sum <- sum(pcoa_wunif_nonsterile$eig)
percentage_explained <- (pcoa_wunif_nonsterile$eig/total_eigenvalue_sum)*100

# Plot
pcoa_hull <- 
  pcoa_wunif_nonsterile_df %>% 
  group_by(gen_ID, microbe_ID, sample_day) %>% 
  slice(chull(Dim1, Dim2))
p4 <- ggplot(data = pcoa_wunif_nonsterile_df, aes(x = Dim1, y = Dim2)) +
  geom_polygon(data = pcoa_hull, 
               aes(alpha = gen_ID, 
                   linetype = gen_ID,
                   color = microbe_ID, 
                   fill = microbe_ID)) +
  geom_point(aes(pch = gen_ID, color = microbe_ID), size = 1.5) +
  scale_color_manual(values = c("CDV" = "#A1B1C8FF",
                                "KSR" = "#E8C4A2FF",
                                "nomicro" = "#44A57CFF")) +
  scale_fill_manual(values = c("CDV" = "#A1B1C8FF",
                               "KSR" = "#E8C4A2FF",
                               "nomicro" = "#44A57CFF")) +
  scale_linetype_manual(values = c("CDV" = 5, "KSR" = 1)) +
  scale_shape_manual(values = c("CDV" = 1, "KSR" = 19)) +
  scale_alpha_manual(values = c("CDV" = 0, "KSR" = 0.6)) +
  xlab(paste0("Axis 1 (", round(percentage_explained[1],1), "%)")) +
  ylab(paste0("Axis 2 (", round(percentage_explained[2],1), "%)")) +
  theme_light() +
  theme(axis.text.x = element_text(size = 7),
        axis.text.y = element_text(size = 7),
        axis.title.x = element_text(size = 8),
        axis.title.y = element_text(size = 8),
        plot.tag = element_text(size = 15),
        panel.border = element_blank(),
        axis.line = element_line(colour = "black"),
        legend.position = "none",
        legend.background = element_blank(),
        panel.background = element_rect(color = NA),
        plot.margin = margin(10, 10, 10, 10)) +
  facet_grid(~sample_day, labeller = labeller(sample_day = day_labels))
p4


#-------------------------------------------------------------------------------
# Final differences in Shannon diversity (Figure S11)
#-------------------------------------------------------------------------------

# Filter to common garden samples on day 14
ps_exp_cg <- ps %>% subset_samples(sample_day == 14)

# Melt data and grab meta-data
df_exp_cg <- psmelt(ps_exp_cg)

# Shannon diversity per sample
df_exp_cg_shan <- df_exp_cg %>% 
  group_by(Sample) %>% 
  summarise(Shan = vegan::diversity(Abundance, index = "shannon"))

# Add metadata
df_meta <- read.csv("./data/5_host_pcoa.csv") %>%
  select(sample_day, platform_ID, Sample, treatment, gen_ID, microbe_ID)
df_exp_cg_shan <- left_join(df_exp_cg_shan, df_meta, by="Sample")

# Prep
df_exp_cg_shan <- as.data.frame(df_exp_cg_shan)
df_exp_cg_shan$platform_ID <- as.factor(df_exp_cg_shan$platform_ID)
df_exp_cg_shan$gen_ID <- as.factor(df_exp_cg_shan$gen_ID)
df_exp_cg_shan$microbe_ID <- as.factor(df_exp_cg_shan$microbe_ID)
df_exp_cg_shan$treatment <- as.factor(df_exp_cg_shan$treatment)

# Relevel to nomicrobes as intercept
df_exp_cg_shan$microbe_ID <- fct_relevel(df_exp_cg_shan$microbe_ID, c("KSR", "CDV", "nomicro"))
df_exp_cg_shan$gen_ID <- fct_relevel(df_exp_cg_shan$gen_ID, c("KSR", "CDV"))

# Prior
prior <- list(R = list(V = 1, nu = 0.002), 
              G = list(G1 = list(V = 1, nu = 0.002)))

# Model for shannon
m1 <- MCMCglmm(Shan ~ microbe_ID*gen_ID, random = ~platform_ID, family = "gaussian", 
               data = df_exp_cg_shan, nitt = 50000, burnin = 1000, thin = 10, prior = prior)
summary(m1)

# Relevel
df_exp_cg_shan$treatment <- fct_relevel(df_exp_cg_shan$treatment, c("KSR_KSR", "KSR_CDV", "KSR_nomicro",
                                                                    "CDV_KSR", "CDV_CDV", "CDV_nomicro"))

# Figure S11
p5 <-
  ggplot() +
  geom_boxplot(data = df_exp_cg_shan, aes(x = treatment, y = Shan, 
                                          color = microbe_ID, fill = microbe_ID), alpha=0.3) +
  geom_jitter(data = df_exp_cg_shan, aes(x = treatment, y = Shan, 
                                         color = microbe_ID, fill = microbe_ID, pch = gen_ID), width=0.2) +
  scale_color_manual(values = c("CDV" = "#A1B1C8FF",
                                "KSR" = "#E8C4A2FF",
                                "nomicro" = "#44A57CFF")) +
  scale_fill_manual(values = c("CDV" = "#A1B1C8FF",
                               "KSR" = "#E8C4A2FF",
                               "nomicro" = "#44A57CFF")) +
  scale_shape_manual(values=c("CDV" = 1, "KSR" = 19)) +
  ylab("Shannon Diversity (H')") + 
  #scale_y_continuous(limit = c(-0.15, 0.35), breaks = seq(-0.1, 0.3, 0.2)) +
  theme_light() +
  labs(tag = "") +
  theme(axis.text.x = element_text(size = 9),
        axis.text.y = element_text(size = 9),
        axis.title.x = element_text(size = 10),
        axis.title.y = element_text(size = 10),
        plot.tag = element_text(size = 15),
        panel.border = element_blank(),
        axis.line = element_line(colour = "black"),
        legend.position = "none",
        legend.background = element_blank(),
        panel.background = element_rect(color = NA),
        plot.margin = margin(10, 10, 10, 10)) +
  theme(panel.spacing = unit(1.5, "lines"))
p5


#-------------------------------------------------------------------------------
# Beta-diversity including lab samples (Figure S9)
#-------------------------------------------------------------------------------

# Filter to lab and common garden samples
ps_exp_cg <- ps %>% subset_samples(!treatment == "local") %>% 
  phyloseq::subset_samples(!(sample_day == 0 & microbe_ID == "nomicro"))

# Melt data and grab meta-data
df_exp_cg <- psmelt(ps_exp_cg)
df_meta <- df_exp_cg %>% 
  select(Sample, sample_day, treatment, gen_ID, microbe_ID) %>% 
  distinct()
df_meta$gen_ID <- as.factor(df_meta$gen_ID)
df_meta$microbe_ID <- as.factor(df_meta$microbe_ID)

# Estimate common garden wunif distances
exp_wunif_cg	<- bdiv_distmat(ps_exp_cg@otu_table, weighted = TRUE, tree = ps_exp_cg@phy_tree, bdiv = "UniFrac")

# Order metadata
ordernames <- labels(exp_wunif_cg)
df_meta <- df_meta %>% arrange(match(Sample, ordernames))
ordernames
head(df_meta)

# Permanova
perm_wuni_m1_cg <- adonis2(exp_wunif_cg ~ sample_day*microbe_ID*gen_ID, data = df_meta, 
                           perm = 50000, method = "wunifrac", by = "terms")
perm_wuni_m1_cg

# PCoA unifrac distances for plotting
pcoa_wunif_cg <- wcmdscale(exp_wunif_cg, eig = TRUE)
pcoa_wunif_cg_df <- rownames_to_column(as.data.frame(pcoa_wunif_cg$points), var = "Sample")
pcoa_wunif_cg_df <- left_join(pcoa_wunif_cg_df, df_meta, by = "Sample") # join metadata

# Eigenvalues (% variance explained)
total_eigenvalue_sum <- sum(pcoa_wunif_cg$eig)
percentage_explained <- (pcoa_wunif_cg$eig/total_eigenvalue_sum)*100

# Day labels for plot
day_labels <- c("0"="Day 0", "4"="Day 4", "9"="Day 9", "14"="Day 14")

# Figure S9
pcoa_hull <- 
  pcoa_wunif_cg_df %>% 
  group_by(treatment, sample_day) %>% 
  slice(chull(Dim1, Dim2))

p6 <-
  ggplot(data = pcoa_wunif_cg_df, aes(x = Dim1, y = Dim2)) +
  geom_polygon(data = pcoa_hull, 
               aes(alpha = gen_ID, 
                   linetype = gen_ID,
                   color = microbe_ID, 
                   fill = microbe_ID)) +
  geom_point(aes(pch = gen_ID, color = microbe_ID), size = 1.5) +
  scale_color_manual(values = c("CDV" = "#A1B1C8FF",
                                "KSR" = "#E8C4A2FF",
                                "nomicro" = "#44A57CFF")) +
  scale_fill_manual(values = c("CDV" = "#A1B1C8FF",
                               "KSR" = "#E8C4A2FF",
                               "nomicro" = "#44A57CFF")) +
  scale_linetype_manual(values=c("CDV" = 5, "KSR" = 1)) +
  scale_shape_manual(values=c("CDV" = 1, "KSR" = 19)) +
  scale_alpha_manual(values=c("CDV" = 0, "KSR" = 0.6)) +
  #scale_y_continuous(limit = c(-0.15, 0.35), breaks = seq(-0.1, 0.3, 0.2)) +
  #scale_x_continuous(limit = c(-0.15, 0.35), breaks = seq(-0.1, 0.3, 0.2)) +
  xlab(paste0("Axis 1 (", round(percentage_explained[1],1), "%)")) +
  ylab(paste0("Axis 2 (", round(percentage_explained[2],1), "%)")) +
  theme_light() +
  labs(tag = "") +
  theme(axis.text.x = element_text(size = 9),
        axis.text.y = element_text(size = 9),
        axis.title.x = element_text(size = 10),
        axis.title.y = element_text(size = 10),
        plot.tag = element_text(size = 15),
        panel.border = element_blank(),
        axis.line = element_line(colour = "black"),
        legend.position = "none",
        legend.background = element_blank(),
        panel.background = element_rect(color = NA),
        plot.margin = margin(10, 10, 10, 10)) +
  facet_grid(~sample_day, labeller = labeller(sample_day = day_labels)) + 
  theme(panel.spacing = unit(1.5, "lines"))
p6


#-------------------------------------------------------------------------------
# CCA (Figure 4B)
#-------------------------------------------------------------------------------

# Filter to common garden samples
ps_exp_cg <- ps %>% subset_samples(!sample_day == 0)
otu <- as(otu_table(ps_exp_cg), "matrix")
otu <- t(otu) # flip for cca
dim(otu)

# Melt data and grab meta-data
df_exp_cg <- psmelt(ps_exp_cg)
df_meta <- df_exp_cg %>% 
  select(Sample, sample_day, treatment, gen_ID, microbe_ID) %>% 
  distinct()
df_meta$gen_ID <- as.factor(df_meta$gen_ID)
df_meta$microbe_ID <- as.factor(df_meta$microbe_ID)
dim(df_meta)

# Order metadata
ordernames <- rownames(otu)
df_meta <- df_meta %>% arrange(match(Sample, ordernames))
ordernames
head(df_meta)

# CCA
cca_cg <- cca(otu ~ sample_day*microbe_ID*gen_ID, data = df_meta)
summary(cca_cg)
anova(cca_cg, by = "term")
#plot(cca_cg, scaling = 2)

# Grab ASV and ENV data points for ggplot version
veg_2 = as.data.frame(cca_cg$CCA$v)
veg_2["ASV"] = row.names(veg_2)
env <- vegan::scores(cca_cg, display = "bp", scaling = 2)
env_df <- as.data.frame(env)
env_df$var <- c("Day", "M (Home)", "M (None)", "H (Home)", 
                "Day x M (Home)", "Day x M (None)", "Day x H (Home)",
                "M (Home) x H (Home)", "M (None) x H (Home)", 
                "Day x M (Home) x H (Home)", "Day x M (None) x H (Home)")
arrow_mult <- 9

# Figure 4B
p7 <- ggplot() +
  geom_point(data = veg_2, aes(x = CCA1, y = CCA2), color = "red", alpha = 0.2, pch = 3) +
  geom_segment(data = env_df,
               aes(x = 0, y = 0,
                   xend = CCA1 * arrow_mult,
                   yend = CCA2 * arrow_mult),
               arrow = arrow(length = unit(0.2, "cm")), color = "blue", linewidth=0.3) +
  geom_text_repel(data = env_df,
                  aes(x = CCA1 * arrow_mult, y = CCA2 * arrow_mult, label = var),
                  color = "blue", size = 2.5,
                  segment.color = "blue", segment.size = 0.3, 
                  nudge_x = 0.1, nudge_y = 0.1,
                  box.padding = 0.7, point.padding = 0.4,
                  max.overlaps = Inf) +
  coord_equal() +
  theme_light() +
  labs(tag = "") +
  theme(axis.text.x = element_text(size = 9),
        axis.text.y = element_text(size = 9),
        axis.title.x = element_text(size = 10),
        axis.title.y = element_text(size = 10),
        plot.tag = element_text(size = 15),
        panel.border = element_blank(),
        axis.line = element_line(colour = "black"),
        legend.position = "none",
        legend.background = element_blank(),
        panel.background = element_rect(color = NA),
        plot.margin = margin(10, 10, 10, 10))
p7


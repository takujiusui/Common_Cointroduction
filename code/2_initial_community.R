#-------------------------------------------------------------------------------
# 2. Composition of initial microbial communities
# Yu, Usui, Frederickson
#-------------------------------------------------------------------------------


#-------------------------------------------------------------------------------
# Data and packages
#-------------------------------------------------------------------------------

# Packages
library(tidyverse)
library(ggplot2)
library(RColorBrewer)
library(viridis)
library(cowplot)
library(scales)
library(ggpubr)
library(phyloseq)
library(vegan)
library(ggtree)
library(rbiom)
library(MCMCglmm)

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
# Bar plot of initial inocula (Figure 2A)
#-------------------------------------------------------------------------------

# Filter out initial inocula
df0 <- df %>% 
  filter(sample_day == 0) %>%
  filter(!treatment == "local") %>%
  filter(microbe_ID == "KSR" | microbe_ID == "CDV")

# Calculate summed abundance by family and sample ID
sum_family0 <- df0 %>% 
  group_by(family, Sample) %>% 
  summarise(sum_ab = sum(Abundance)) %>% 
  as.data.frame()

# Calculate total reads by sample
sum_reads0 <- df0 %>% group_by(Sample) %>% summarise(total_reads = sum(Abundance))

# Estimate proportional reads by family and sample
sum_family0 <- left_join(sum_family0, sum_reads0, by = "Sample")
sum_family0$prop <- (sum_family0$sum_ab/sum_family0$total_reads)*100

# Bin into "other" for families with less than 0.1% of the reads
length(which(sum_family0$prop < 0.1))
sum_family0$family[which(sum_family0$prop < 0.1)] <- "Other"
unique(sum_family0$family)

# Clean names
sum_family0$family <- sub("_.*", "", sum_family0$family)
sum_family0$family[which((sum_family0$family == " "))] <- "Unknown"
sum_family0$family <- sub("^ ", "", sum_family0$family)
unique(sum_family0$family)

# Sum by family names to make sure we have single prop per family
sum_family0 <- sum_family0 %>% 
  group_by(family, Sample) %>%
  summarise(sumprop = sum(prop))

# Set colours for plot
og_colours <- readRDS("./data/Fig2A_ogcolours.rds") # get colours from original figure
length(og_colours) # 54 colours originally
n_groups0 <- length(unique(sum_family0$family)) # we now have 53 families (excluding Marinilabiliaceae)
names(og_colours)[-which(names(og_colours) %in% unique(sum_family0$family))] # confirm missing
unique(sum_family0$family) %in% names(og_colours) # confirm all else is present
group_colors0 <- og_colours # use original colours for new plot

# Add metadata
df0_meta <- df0 %>% select(Sample, field_sample_ID, treatment) %>% distinct()
sum_family0 <- left_join(sum_family0, df0_meta, by = "Sample")

# Re-level for plotting
sum_family0$field_sample_ID <- as.factor(sum_family0$field_sample_ID)
sum_family0$field_sample_ID <- fct_relevel(sum_family0$field_sample_ID, 
                                           c("KK1", "KK2", "KK4",
                                             "CK2", "CK3", "CK5",
                                             "CC2", "CC5", "CC6",
                                             "KC4", "KC5", "KC6"))

# Figure 2A
ggplot(data = sum_family0) + 
  geom_bar(aes(fill = reorder(family, sumprop, decreasing = F), 
               x = field_sample_ID, y = sumprop), 
           color = "black", stat = "identity", position = "stack", linewidth = 0.2) + 
  scale_fill_manual(values = group_colors0) + 
  scale_x_discrete(labels = c("1", "2", "3", "1", "2", "3", 
                              "1", "2", "3", "1", "2", "3")) +
  xlab("Sample ID") +
  ylab("Relative abundance") +
  labs(fill = "Family", tag = "A") +
  theme_bw() +
  guides(fill = guide_legend(reverse = TRUE, ncol = 2)) +
  theme(axis.text.x = element_text(size = 9),
        axis.text.y = element_text(size = 9),
        axis.title.x = element_text(size = 10),
        axis.title.y = element_text(size = 10),
        plot.tag = element_text(size = 15),
        panel.border = element_blank(),
        axis.line = element_line(colour = "black"),
        legend.background = element_blank(),
        legend.key.size = unit(0.1, "cm"),
        legend.text = element_text(size = 5),
        legend.title = element_text(size = 7),
        panel.background = element_rect(color = NA),
        plot.margin = margin(10, 10, 10, 10)) +
  coord_cartesian(ylim = c(-0.1, 105), clip = "off") -> p1
p1

# With annotations
p1 + 
  annotate("text", x = 2.5, y = 107, label = "Plant: Home\nMicrobe: Home", 
           hjust = 1, vjust = 0, size = 1.5) +
  annotate("text", x = 5.5, y = 107, label = "Plant: Away\nMicrobe: Home", 
           hjust = 1, vjust = 0, size = 1.5) +
  annotate("text", x = 8.5, y = 107, label = "Plant: Away\nMicrobe: Away", 
           hjust = 1, vjust = 0, size = 1.5) +
  annotate("text", x = 11.5, y = 107, label = "Plant: Home\nMicrobe: Away", 
           hjust = 1, vjust = 0, size = 1.5) +
  geom_bracket(aes(xmin = xmin, xmax = xmax, label = label),
               data = data.frame(xmin = c(1, 4), xmax = c(3, 6), label = c("", "")), 
               y.position = c(105, 105)) +
  geom_bracket(aes(xmin = xmin, xmax = xmax, label = label),
               data = data.frame(xmin = c(7, 10), xmax = c(9, 12), label = c("", "")), 
               y.position = c(105, 105)) -> p1
p1


#-------------------------------------------------------------------------------
# Bar plot including field samples (Figure S7)
#-------------------------------------------------------------------------------

# Include field samples
df0_field <- df %>% filter(sample_day == 0) %>% filter(microbe_ID == "KSR" | microbe_ID == "CDV" | microbe_ID == "local")

# Clean names
df0_field$treatment[which(df0_field$treatment == "local")] <- "KSR_Field"
df0_field$gen_ID[which(df0_field$treatment == "KSR_Field")] <- "KSR_Field"
df0_field$microbe_ID[which(df0_field$treatment == "KSR_Field")] <- "KSR_Field"

# Calculate summed abundance by family and sample ID
sum_family0 <- df0_field %>% 
  group_by(family, Sample) %>% 
  summarise(sum_ab = sum(Abundance)) %>% 
  as.data.frame()

# Calculate total reads by sample
sum_reads0 <- df0_field %>% group_by(Sample) %>% summarise(total_reads = sum(Abundance))

# Estimate proportional reads by family and sample
sum_family0 <- left_join(sum_family0, sum_reads0, by="Sample")
sum_family0$prop <- (sum_family0$sum_ab/sum_family0$total_reads)*100

# Bin into "other" for families with less than 0.1% of the reads
length(which(sum_family0$prop < 0.1))
sum_family0$family[which(sum_family0$prop < 0.1)] <- "Other"
unique(sum_family0$family)

# Clean names
sum_family0$family <- sub("_.*", "", sum_family0$family)
sum_family0$family[which((sum_family0$family == " "))] <- "Unknown"
sum_family0$family <- sub("^ ", "", sum_family0$family)
unique(sum_family0$family)

# Sum by family names to make sure we have single prop per family
sum_family0 <- sum_family0 %>% 
  group_by(family, Sample) %>%
  summarise(sumprop = sum(prop))

# Add new colours
fieldfamilies <- unique(sum_family0$family)
newfieldfamilies <- fieldfamilies[!fieldfamilies %in% names(group_colors0)] # new fams
n_groups1 <- length(newfieldfamilies)
new_group_colours <- viridis(n_groups1) # assign col to these new fams
names(new_group_colours) <- newfieldfamilies
all_group_colours <- c(group_colors0, new_group_colours) # all colours

# Add metadata
df0_field_meta <- df0_field %>% select(Sample, field_sample_ID, treatment) %>% distinct()
sum_family0 <- left_join(sum_family0, df0_field_meta, by = "Sample")

# Re-level for plotting
sum_family0$field_sample_ID <- as.factor(sum_family0$field_sample_ID)
sum_family0$field_sample_ID <- fct_relevel(sum_family0$field_sample_ID, 
                                           c("KK1", "KK2", "KK4",
                                             "CK2", "CK3", "CK5",
                                             "CC2", "CC5", "CC6",
                                             "KC4", "KC5", "KC6",
                                             "KSR1", "KSR2", "KSR3", 
                                             "KSR4", "KSR5", "KSR6"))

# Create facet
sum_family0$type <- NA
sum_family0$type[which(sum_family0$treatment == "KSR_Field")] <- "Field"
sum_family0$type[which(is.na(sum_family0$type) == T)] <- "Inocula"
sum_family0$type <- as.factor(sum_family0$type)
sum_family0$type <- fct_relevel(sum_family0$type, c("Inocula", "Field"))
type_labels <- c("Inocula"="(A) Cultured samples", "Field"="(B) Field samples")

# Figure S7
ggplot(data = sum_family0) + 
  geom_bar(aes(fill = reorder(family, sumprop, decreasing = F), 
               x = field_sample_ID, y = sumprop), 
           color = "black", stat = "identity", position = "stack", linewidth = 0.2) + 
  scale_fill_manual(values = all_group_colours) + 
  scale_x_discrete(labels = rep("", 21)) +
  scale_y_continuous(limit = c(0, 110), breaks = seq(0, 100, 25)) +
  xlab("Samples") +
  ylab("Relative abundance") +
  labs(fill = "Family", tag = "") +
  theme_light() +
  guides(fill = guide_legend(reverse = TRUE, ncol = 6, byrow = TRUE)) +
  theme(axis.text.x = element_text(size = 9),
        axis.text.y = element_text(size = 9),
        axis.title.x = element_text(size = 10),
        axis.title.y = element_text(size = 10),
        plot.tag = element_text(size = 15),
        panel.border = element_blank(),
        axis.line = element_line(colour = "black"),
        legend.background = element_blank(),
        legend.key.size = unit(0.1, "cm"),
        legend.text = element_text(size = 5),
        legend.title = element_text(size = 7),
        legend.spacing.x = unit(0.01, 'cm'),
        legend.key.width = unit(0.2, "cm"),
        legend.position = "top",
        panel.background = element_rect(color = NA),
        plot.margin = margin(10, 10, 10, 10)) +
  facet_grid(~type, scales = "free", 
             labeller = labeller(type = type_labels), space = "free") -> p2
p2


#-------------------------------------------------------------------------------
# Phylogenetic tree (Figure S4)
#-------------------------------------------------------------------------------

# Filter ps object to day 0 inocula
ps0 <- ps %>% 
  phyloseq::subset_samples(sample_day == 0) %>%
  phyloseq::subset_samples(microbe_ID == "KSR" | microbe_ID == "CDV")
ps0@sam_data

# Prune ASVs that are not present in at least one sample
ps0
ps0_prune <- phyloseq::prune_taxa(phyloseq::taxa_sums(ps0) > 0, ps0) 

# Grab tree
tree0 <- ps0_prune@phy_tree

# Grab taxonomy label for plotting
taxonomy0 <- df0 %>% select(OTU, genus, gen_ID, microbe_ID, treatment)
head(taxonomy0)

# Find unique taxa in CDV and KSR innocula
df0_check <- df0[-which(df0$Abundance == 0),]
ksr_OTU <- df0_check %>% filter(microbe_ID == "KSR") %>% select(OTU) %>% distinct()
cdv_OTU <- df0_check %>% filter(!microbe_ID == "KSR") %>% select(OTU) %>% distinct()
otu_unique_to_ksr <- setdiff(ksr_OTU, cdv_OTU)
otu_unique_to_cdv <- setdiff(cdv_OTU, ksr_OTU)

# Checking non-local hosts with local and non-local inocula
CDV_KSR_OTU <- df0_check %>% filter(treatment == "CDV_KSR") %>% select(OTU) %>% distinct()
CDV_CDV_OTU <- df0_check %>% filter(treatment == "CDV_CDV") %>% select(OTU) %>% distinct()
otu_unique_to_cdv_ksr <- setdiff(CDV_KSR_OTU, CDV_CDV_OTU)
otu_unique_to_cdv_cdv <- setdiff(CDV_CDV_OTU, CDV_KSR_OTU)

# Create color groupings by shared taxa
taxonomy0$shared <- NA
taxonomy0$shared[which(taxonomy0$OTU %in% otu_unique_to_ksr$OTU)] <- "KSR only"
taxonomy0$shared[which(taxonomy0$OTU %in% otu_unique_to_cdv$OTU)] <- "CDV only"
taxonomy0$shared[which(is.na(taxonomy0$shared))] <- "Shared"
table(taxonomy0$shared)

# Only plot labels for distinct genera
taxonomy0$distinct_genera <- NA
taxonomy0$distinct_genera <- taxonomy0$genus
taxonomy0$distinct_genera[taxonomy0$OTU %in% taxonomy0$OTU[which(taxonomy0$shared == "Shared")]] <- ""
taxonomy0$distinct_genera

# Figure S4
p3 <- ggtree(tree0, layout = "circular", linewidth = 0.3) %<+% taxonomy0 + 
  geom_tippoint(aes(color = shared, alpha = shared), size = 0.3, show.legend = F) + 
  scale_alpha_manual(values = c("Shared" = 0.3, "KSR only" = 1, "CDV only" = 1)) +
  theme(legend.direction = "horizontal", 
        legend.position.inside = c(0.5,0.1), 
        legend.box = "horizontal",
        legend.title = element_blank(),
        legend.text = element_text(size = 5),
        plot.margin = margin(0, 0, 0, 0)) +
  geom_tiplab2(aes(label = trimws(distinct_genera), color = shared), size = 1, offset = 0.005, 
               geom = "text", repel = TRUE, show.legend = FALSE) +
  scale_color_manual(values = c("Shared" = "chartreuse4", 
                                "KSR only" = "cornflowerblue", 
                                "CDV only" = "coral"))
p3


#-------------------------------------------------------------------------------
# PCoA plot of initial innocula (Figure 2B)
#-------------------------------------------------------------------------------

# Estimate rbiom wunifrac distances (only across day 0 innocula)
wunifrac_day0 = bdiv_distmat(ps0@otu_table, weighted = TRUE, tree = ps0@phy_tree, bdiv = "UniFrac")

# Add metadata and prep
df0_meta <- df0 %>% select(Sample, field_sample_ID, treatment, gen_ID, microbe_ID) %>% distinct()
df0_meta$gen_ID <- as.factor(df0_meta$gen_ID)
df0_meta$microbe_ID <- as.factor(df0_meta$microbe_ID)

# Order metadata
ordernames <- labels(wunifrac_day0)
df0_meta <- df0_meta %>% arrange(match(Sample, ordernames))
ordernames
str(df0_meta)

# Permanova of day 0
perm_wuni0 <- adonis2(wunifrac_day0 ~ gen_ID*microbe_ID, data = df0_meta, 
                      perm = 50000, method = "wunifrac", by = "terms")
perm_wuni0

# PCoA plot of day 0 unifrac distances
pcoa_wunif0 <- wcmdscale(wunifrac_day0, eig = TRUE)
pcoa_wunif0_df <- rownames_to_column(as.data.frame(pcoa_wunif0$points), 
                                     var = "Sample") # convert to df 
pcoa_wunif0_df <- left_join(pcoa_wunif0_df, df0_meta, by="Sample") # and add metadata

# Eigenvalues (% variance explained)
total_eigenvalue_sum <- sum(pcoa_wunif0$eig)
percentage_explained <- (pcoa_wunif0$eig/total_eigenvalue_sum)*100

# Figure 2B
pcoa_hull1 <- 
  pcoa_wunif0_df %>% 
  group_by(gen_ID, microbe_ID) %>% 
  slice(chull(Dim1, Dim2))

p4 <- ggplot(data = pcoa_wunif0_df, aes(x = Dim1, y = Dim2)) +
  geom_polygon(data = pcoa_hull1,
               aes(fill = treatment,
                   colour = treatment,
                   linetype = treatment),
               alpha = 0.2,
               show.legend = FALSE) +
  scale_linetype_manual(values=c("CDV_CDV" = 5,
                                 "KSR_CDV" = 1,
                                 "KSR_KSR" = 1,
                                 "CDV_KSR" = 5)) +
  scale_color_manual(values=c("CDV_CDV" = "#A1B1C8FF",
                              "KSR_CDV" = "#A1B1C8FF",
                              "KSR_KSR" = "#E8C4A2FF",
                              "CDV_KSR" = "#E8C4A2FF")) +
  scale_fill_manual(values=c("CDV_CDV" = "#A1B1C8FF",
                             "KSR_CDV" = "#A1B1C8FF",
                             "KSR_KSR" = "#E8C4A2FF",
                             "CDV_KSR" = "#E8C4A2FF")) +
  geom_point(aes(color = treatment, pch = gen_ID), size = 3) +
  scale_shape_manual(values = c("CDV" = 1, "KSR" = 16)) +
  scale_y_continuous(limit = c(-0.18, 0.18), breaks = seq(-0.18, 0.18, 0.12)) +
  scale_x_continuous(limit = c(-0.18, 0.18), breaks = seq(-0.18, 0.18, 0.12)) +
  xlab(paste0("Axis 1 (", round(percentage_explained[1], 1), "%)")) +
  ylab(paste0("Axis 2 (", round(percentage_explained[2], 1), "%)")) +
  labs(tag = "B") +
  theme_light() +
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
p4


#-------------------------------------------------------------------------------
# Bray-Curtis Distance between initial community (Figure S5)
#-------------------------------------------------------------------------------

# Estimate Bray Curtis Distance (only across day 0 innocula)
braycurt_day0 = bdiv_distmat(ps0@otu_table, weighted = TRUE, tree = ps0@phy_tree, bdiv = "Bray-Curtis")

# Add metadata and prep
df0_meta <- df0 %>% select(Sample, field_sample_ID, treatment, gen_ID, microbe_ID) %>% distinct()
df0_meta$gen_ID <- as.factor(df0_meta$gen_ID)
df0_meta$microbe_ID <- as.factor(df0_meta$microbe_ID)

# Order metadata
ordernames <- labels(braycurt_day0)
df0_meta <- df0_meta %>% arrange(match(Sample, ordernames))
ordernames
str(df0_meta)

# Permanova of day 0
perm_braycurt0 <- adonis2(braycurt_day0 ~ gen_ID*microbe_ID, data = df0_meta, 
                          perm = 50000, method = "Bray", by = "terms")
perm_braycurt0

# PCoA plot of day 0 BC distances
pcoa_braycurt0 <- wcmdscale(braycurt_day0, eig = TRUE)
pcoa_braycurt0_df <- rownames_to_column(as.data.frame(pcoa_braycurt0$points), 
                                        var = "Sample") # convert to df 
pcoa_braycurt0_df <- left_join(pcoa_braycurt0_df, df0_meta, by="Sample") # and add metadata

# Eigenvalues (% variance explained)
total_eigenvalue_sum <- sum(pcoa_braycurt0$eig)
percentage_explained <- (pcoa_braycurt0$eig/total_eigenvalue_sum)*100

# Figure S5
pcoa_hull1 <- 
  pcoa_braycurt0_df %>% 
  group_by(gen_ID, microbe_ID) %>% 
  slice(chull(Dim1, Dim2))

p5 <- ggplot(data = pcoa_braycurt0_df, aes(x = Dim1, y = Dim2)) +
  geom_polygon(data = pcoa_hull1,
               aes(fill = treatment,
                   colour = treatment,
                   linetype = treatment),
               alpha = 0.2,
               show.legend = FALSE) +
  scale_linetype_manual(values=c("CDV_CDV" = 5,
                                 "KSR_CDV" = 1,
                                 "KSR_KSR" = 1,
                                 "CDV_KSR" = 5)) +
  scale_color_manual(values=c("CDV_CDV" = "#A1B1C8FF",
                              "KSR_CDV" = "#A1B1C8FF",
                              "KSR_KSR" = "#E8C4A2FF",
                              "CDV_KSR" = "#E8C4A2FF")) +
  scale_fill_manual(values=c("CDV_CDV" = "#A1B1C8FF",
                             "KSR_CDV" = "#A1B1C8FF",
                             "KSR_KSR" = "#E8C4A2FF",
                             "CDV_KSR" = "#E8C4A2FF")) +
  geom_point(aes(color = treatment, pch = gen_ID), size = 3) +
  scale_shape_manual(values = c("CDV" = 1, "KSR" = 16)) +
  #scale_y_continuous(limit = c(-0.18, 0.18), breaks = seq(-0.18, 0.18, 0.12)) +
  scale_x_continuous(limit = c(-0.4, 0.4), breaks = seq(-0.4, 0.4, 0.2)) +
  xlab(paste0("Axis 1 (", round(percentage_explained[1], 1), "%)")) +
  ylab(paste0("Axis 2 (", round(percentage_explained[2], 1), "%)")) +
  labs(tag = "") +
  theme_light() +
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
p5


#-------------------------------------------------------------------------------
### Diversity of innocula compared to the field samples (Figure 2C)
#-------------------------------------------------------------------------------

# Estimate diversity in each sample
df_alpha <- df0_field %>% 
  group_by(Sample) %>% 
  summarise(Shan = vegan::diversity(Abundance, index = "shannon"))

# Add back metadata
df_alpha <- left_join(df_alpha, df0_meta, by = "Sample")
df_alpha$field <- NA
df_alpha$field[which(df_alpha$gen_ID == "CDV")] <- "Culture"
df_alpha$field[which(df_alpha$gen_ID == "KSR")] <- "Culture"
df_alpha$field[-which(df_alpha$field == "Culture")] <- "Field"
df_alpha$field <- as.factor(df_alpha$field)
table(df_alpha$field)

# Prior
prior <- list(R = list(V = 1, nu = 0.002))

# Set as df
df_alpha <- as.data.frame(df_alpha)
str(df_alpha)

# Model
m1 <- MCMCglmm(Shan ~ field, family = "gaussian", data = df_alpha, 
               nitt = 50000, burnin = 1000, thin = 10, prior = prior)
summary(m1)

# P-val for plot
stat.test <- as_tibble(data.frame(
  .y. = c("Shan"), 
  y.position = c(5.9),
  group1 = c("Culture"),
  group2 = c("Field"),
  p.adj = c(0.001),
  p.signif = c("***")
))

# Figure 2C
p6 <- ggplot() +
  geom_boxplot(data = df_alpha, aes(y = Shan, x = field), 
               alpha = 0.2, fill = "darkgray") +
  geom_jitter(data = df_alpha, aes(y = Shan, x = field), 
              width = 0.2, col = "darkgray", alpha = 0.8) +
  ylab(paste("H'")) + 
  xlab("") +
  theme_bw() +
  labs(tag = "C") +
  guides(color = "none") +
  scale_y_continuous(limit = c(3, 6), breaks = seq(3, 6, 1), labels = number_format(accuracy = 0.1)) +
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
p6 <- p6 + stat_pvalue_manual(stat.test, label = "p.signif")
p6


#-------------------------------------------------------------------------------
### Comparing diversity between initial cultures (Figure S6)
#-------------------------------------------------------------------------------

# Subset to cultures (remove field samples)
df_alpha_culture <- df_alpha %>% filter(field == "Culture")

# Prior
prior <- list(R = list(V = 1, nu = 0.002))

# Model for microbe ID
m2 <- MCMCglmm(Shan ~ microbe_ID, family = "gaussian", data = df_alpha_culture, 
               nitt = 50000, burnin = 1000, thin = 10, prior = prior)
summary(m2)

# Refactor
df_alpha_culture$microbe_ID <- fct_relevel(df_alpha_culture$microbe_ID, c("KSR", "CDV"))

# Plot for microbe ID
p7 <- ggplot() +
  geom_boxplot(data = df_alpha_culture, 
               aes(y = Shan, x = microbe_ID, color = microbe_ID, fill = microbe_ID),
               alpha = 0.2) +
  geom_jitter(data = df_alpha_culture, 
              aes(y = Shan, x = microbe_ID, color = microbe_ID, fill = microbe_ID),
              alpha = 0.6, size = 4) +
  scale_color_manual(values = c("CDV" = "#A1B1C8FF",
                                "KSR" = "#E8C4A2FF",
                                "nomicro" = "#44A57CFF")) +
  scale_fill_manual(values = c("CDV" = "#A1B1C8FF",
                               "KSR" = "#E8C4A2FF",
                               "nomicro" = "#44A57CFF")) +
  ylab(paste("H'")) + 
  xlab("") +
  theme_bw() +
  labs(tag = "A") +
  guides(color = "none") +
  scale_y_continuous(limit = c(3, 5), breaks = seq(3, 5, 1), 
                     labels = number_format(accuracy = 0.1)) +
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

# Model for host genotype ID
m3 <- MCMCglmm(Shan ~ gen_ID, family = "gaussian", data = df_alpha_culture, 
               nitt = 50000, burnin = 1000, thin = 10, prior = prior)
summary(m3)

# Relevel
df_alpha_culture$gen_ID <- fct_relevel(df_alpha_culture$gen_ID, c("KSR", "CDV"))

# P-val for plot
stat.test <- as_tibble(data.frame(
  .y. = c("Shan"), 
  y.position = c(4.9),
  group1 = c("CDV"),
  group2 = c("KSR"),
  p.adj = c(0.038),
  p.signif = c("*")
))

# Plot for host ID
p8 <- ggplot() +
  geom_boxplot(data = df_alpha_culture, 
               aes(y = Shan, x = gen_ID),
               alpha = 0.2, color = "darkgray") +
  geom_jitter(data = df_alpha_culture, 
              aes(y = Shan, x = gen_ID, pch = gen_ID),
              alpha = 1.0, color = "darkgray", size = 4) +
  scale_shape_manual(values = c("CDV" = 1, "KSR" = 16)) +
  ylab(paste("H'")) + 
  xlab("") +
  theme_bw() +
  labs(tag = "B") +
  guides(color = "none") +
  scale_y_continuous(limit = c(3, 5), breaks = seq(3, 5, 1), 
                     labels = number_format(accuracy = 0.1)) +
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
p8

# Add significance
p8 <- p8 + stat_pvalue_manual(stat.test, label = "p.signif")
p8

# Plot together
plot_grid(p7, p8)


#-------------------------------------------------------------------------------
# Estimate wunifrac distance to field communities (Figure 2D)
#-------------------------------------------------------------------------------

# Subset ps object to day 0 with field samples
ps0_with_field <- ps %>% phyloseq::subset_samples(sample_day == 0) %>% 
  phyloseq::subset_samples(!microbe_ID == "nomicro")
ps0_with_field@sam_data

# Melt to df to get metadata and field sample IDs
df_meta <- psmelt(ps0_with_field) %>% 
  select(Sample, sample_day, treatment, gen_ID, microbe_ID) %>% 
  distinct()
df_meta$exp <- NA
df_meta$exp[which(df_meta$treatment == "local")] <- "Field"
df_meta$exp[-which(df_meta$treatment == "local")] <- "Experimental"
fieldsamples <- df_meta %>% filter(exp == "Field") %>% select(Sample) # field sample ids

# Estimate rbiom wunifrac distances to field samples
wunifrac_day0_field = bdiv_distmat(ps0_with_field@otu_table, weighted = TRUE, 
                                   tree = ps0_with_field@phy_tree, bdiv = "UniFrac")

# Collapse matrix to df and remove reciprocals
full_mat_unifrac <- as.matrix(wunifrac_day0_field)
df_unifrac <- as.data.frame(as.table(full_mat_unifrac))
df_unifrac <- df_unifrac %>%
  rowwise() %>%
  mutate(pair_id = paste(sort(c(Var1, Var2)), collapse = "_")) %>%
  ungroup() %>%
  distinct(pair_id, .keep_all = TRUE)

# Add experimental sample type
df_unifrac$type1 <- NA
df_unifrac$type2 <- NA
df_unifrac$type1[which(df_unifrac$Var1 %in% fieldsamples$Sample)] <- "Field"
df_unifrac$type1[-which(df_unifrac$Var1 %in% fieldsamples$Sample)] <- "Exp"
df_unifrac$type2[which(df_unifrac$Var2 %in% fieldsamples$Sample)] <- "Field"
df_unifrac$type2[-which(df_unifrac$Var2 %in% fieldsamples$Sample)] <- "Exp"
df_unifrac$type <- paste0(df_unifrac$type1, "_", df_unifrac$type2)
table(df_unifrac$type)

# Only keep field-exp or exp-field comparisons
fieldexp_df <- df_unifrac[which(df_unifrac$type == "Exp_Field" |
                                  df_unifrac$type == "Field_Exp"),]
table(fieldexp_df$type)

# Code so that Var 2 is always the field sample
temp <- fieldexp_df$Var1[which(fieldexp_df$type == "Field_Exp")] # save var1 in temp
fieldexp_df$Var1[which(fieldexp_df$type == "Field_Exp")] <- fieldexp_df$Var2[which(fieldexp_df$type == "Field_Exp")]
fieldexp_df$Var2[which(fieldexp_df$type == "Field_Exp")] <- temp

# New type IDs should all be "Exp_Field"
fieldexp_df <- fieldexp_df %>% select(Var1, Var2, Freq, pair_id)
fieldexp_df$type1 <- NA
fieldexp_df$type2 <- NA
fieldexp_df$type1[which(fieldexp_df$Var1 %in% fieldsamples$Sample)] # should not exist
fieldexp_df$type1 <- "Exp"
fieldexp_df$type2[which(fieldexp_df$Var2 %in% fieldsamples$Sample)] <- "Field"
fieldexp_df$type2[-which(fieldexp_df$Var2 %in% fieldsamples$Sample)] # should not exist
fieldexp_df$type <- paste0(fieldexp_df$type1, "_", fieldexp_df$type2)
table(fieldexp_df$type)

# Clean and bind
fieldexp_df <- fieldexp_df %>% dplyr::rename(Sample = Var1,
                                             Field_sample = Var2,
                                             Wunifrac = Freq) %>% select(-type1, -type2)
field_wunifrac <- left_join(fieldexp_df, df_meta, by="Sample") %>% select(-exp) %>% data.frame()

# Prep for model and plot
field_wunifrac$treatment <- fct_relevel(field_wunifrac$treatment, c("KSR_KSR", "CDV_KSR", "KSR_CDV", "CDV_CDV"))
field_wunifrac$gen_ID <- fct_relevel(field_wunifrac$gen_ID, c("KSR", "CDV"))
field_wunifrac$microbe_ID <- fct_relevel(field_wunifrac$microbe_ID, c("KSR", "CDV"))

# Prior
prior<-list(R=list(V=1, nu=0.002))

# Model
m4 <- MCMCglmm(Wunifrac ~ microbe_ID*gen_ID, family = "gaussian", data = field_wunifrac, 
               nitt = 50000, burnin = 1000, thin = 10, prior = prior)
summary(m4)

# P-val for plot
stat.test <- as_tibble(data.frame(
  .y. = c("Wunifrac", "Wunifrac", "Wunifrac"), 
  y.position = c(0.27, 0.278, 0.286),
  group1 = c("KSR_KSR", "KSR_KSR", "KSR_KSR"),
  group2 = c("CDV_KSR", "KSR_CDV", "CDV_CDV"),
  p.adj = c(0.001, 0.001, 0.001),
  p.signif = c("***", "**", "*")))

# Figure 2D
p9 <- ggplot() +
  geom_boxplot(data = field_wunifrac, 
               aes(y = Wunifrac, x = treatment, color = microbe_ID, fill = microbe_ID), 
               alpha = 0.2) +
  geom_jitter(data = field_wunifrac, aes(y = Wunifrac, x = treatment, color = microbe_ID, pch = gen_ID), 
              width = 0.2) +
  scale_color_manual(values = c("CDV" = "#A1B1C8FF",
                                "KSR" = "#E8C4A2FF",
                                "nomicro" = "#44A57CFF")) +
  scale_fill_manual(values = c("CDV" = "#A1B1C8FF",
                               "KSR" = "#E8C4A2FF",
                               "nomicro" = "#44A57CFF")) +
  scale_shape_manual(values = c("CDV" = 1, "KSR" = 16)) +
  ylab(paste("Home UniFrac distance")) + 
  xlab("") +
  scale_x_discrete(labels = c('','', "", "", "", "")) +
  theme_bw() +
  labs(tag = "D") +
  guides(color = "none") +
  scale_y_continuous(limit = c(0.10, 0.3), breaks = seq(0.14, 0.26, 0.04)) +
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
  coord_cartesian(ylim = c(0.13, 0.28), clip = "off")
p9 <- p9 + stat_pvalue_manual(stat.test, label = "p.signif")
p9

# Add text
p9 + annotate("text", x = 0.3, y = 0.10, label = "Plant:\nMicrobe:", hjust = 1, vjust = 0, size = 2.8) +
  annotate("text", x = 1.25, y = 0.10, label = "Home\nHome", hjust = 1, vjust = 0, size = 2.8) +
  annotate("text", x = 2.25, y = 0.10, label = "Away\nHome", hjust = 1, vjust = 0, size = 2.8) +
  annotate("text", x = 3.3, y = 0.10, label = "Home\nAway", hjust = 1, vjust = 0, size = 2.8) +
  annotate("text", x = 4.3, y = 0.10, label = "Away\nAway", hjust = 1, vjust = 0, size = 2.8)


#-------------------------------------------------------------------------------
# Exploration of lab contamination in N = 3 samples (Figure S1)
#-------------------------------------------------------------------------------

# Extract day 0 with 'no microbe' treatment that came back as having sequences
df0 <- df %>% 
  filter(sample_day == 0) %>%
  filter(!microbe_ID == "local")

# Extract day 0 with 'no microbe' treatment that came back as having sequences
ps0 <- ps %>% 
  phyloseq::subset_samples(sample_day == 0) %>%
  phyloseq::subset_samples(!microbe_ID == "local")

# Estimate rbiom wunifrac distances including contaminants
wunifrac_day0 = bdiv_distmat(ps0@otu_table, weighted=TRUE, tree=ps0@phy_tree, bdiv = "UniFrac")

# Add metadata and prep
df0 %>% select(Sample, field_sample_ID, treatment, gen_ID, microbe_ID) %>% distinct() -> df0_meta
df0_meta$gen_ID <- as.factor(df0_meta$gen_ID)
df0_meta$microbe_ID <- as.factor(df0_meta$microbe_ID)

# Order metadata
ordernames <- labels(wunifrac_day0)
df0_meta <- df0_meta %>% arrange(match(Sample, ordernames))
ordernames
df0_meta$Sample

# Permanova of day 0 with contaminant
perm_wuni0 <- adonis2(wunifrac_day0 ~ gen_ID*microbe_ID, data=df0_meta, 
                      perm=50000, method="wunifrac", by="terms")
perm_wuni0

# Pcoa plot of day 0 unifrac distances with contaminant
pcoa_wunif0 <- wcmdscale(wunifrac_day0, eig = TRUE)
pcoa_wunif0_df <- rownames_to_column(as.data.frame(pcoa_wunif0$points), 
                                     var = "Sample") # convert to df 
pcoa_wunif0_df <- left_join(pcoa_wunif0_df, df0_meta, by="Sample") # and add metadata

# Eigenvalues (% variance explained)
total_eigenvalue_sum <- sum(pcoa_wunif0$eig)
percentage_explained <- (pcoa_wunif0$eig / total_eigenvalue_sum) * 100

# Plot A
pcoa_hull1 <- 
  pcoa_wunif0_df %>% 
  group_by(gen_ID, microbe_ID) %>% 
  slice(chull(Dim1, Dim2))
p10 <- ggplot(data=pcoa_wunif0_df, aes(x=Dim1, y=Dim2)) +
  geom_polygon(data = pcoa_hull1,
               aes(fill = treatment,
                   colour = treatment,
                   linetype = treatment),
               alpha = 0.2,
               show.legend = FALSE) +
  scale_linetype_manual(values=c("CDV_CDV"=5,
                                 "KSR_CDV"=1,
                                 "KSR_KSR"=1,
                                 "CDV_KSR"=5)) +
  scale_color_manual(values=c("CDV_CDV"="#A1B1C8FF",
                              "KSR_CDV"="#A1B1C8FF",
                              "KSR_KSR"="#E8C4A2FF",
                              "CDV_KSR"="#E8C4A2FF",
                              "KSR_nomicro"="#44A57CFF",
                              "CDV_nomicro"="#44A57CFF")) +
  scale_fill_manual(values=c("CDV_CDV"="#A1B1C8FF",
                             "KSR_CDV"="#A1B1C8FF",
                             "KSR_KSR"="#E8C4A2FF",
                             "CDV_KSR"="#E8C4A2FF",
                             "KSR_nomicro"="#44A57CFF",
                             "CDV_nomicro"="#44A57CFF")) +
  geom_point(aes(color=treatment, pch = gen_ID), size = 3) +
  scale_shape_manual(values=c("CDV" = 1, "KSR" = 16)) +
  #scale_y_continuous(limit = c(-0.18, 0.18), breaks = seq(-0.18, 0.18, 0.12)) +
  #scale_x_continuous(limit = c(-0.18, 0.18), breaks = seq(-0.18, 0.18, 0.12)) +
  xlab(paste0("Axis 1 (", round(percentage_explained[1], 1), "%)")) +
  ylab(paste0("Axis 2 (", round(percentage_explained[2], 1), "%)")) +
  labs(tag = "A") +
  theme_light() +
  theme(axis.text.x = element_text(size=9),
        axis.text.y = element_text(size=9),
        axis.title.x = element_text(size=10),
        axis.title.y = element_text(size=10),
        plot.tag = element_text(size=15),
        panel.border = element_blank(),
        axis.line = element_line(colour = "black"),
        legend.position = "none",
        legend.background = element_blank(),
        panel.background = element_rect(color = NA),
        plot.margin = margin(10, 10, 10, 10))
p10

# Estimate diversity in each sample
df0 %>% 
  group_by(Sample) %>% 
  summarise(Srich = specnumber(Abundance),
            Shan = vegan::diversity(Abundance, index = "shannon"),
            Simp = vegan::diversity(Abundance, index = "simpson")) -> df_alpha

# Add metadata and prep
df_alpha <- left_join(df_alpha, df0_meta, by="Sample")
df_alpha$microbe_ID <- as.factor(df_alpha$microbe_ID)
df_alpha$microbe_ID <- fct_relevel(df_alpha$microbe_ID, c("KSR", "CDV", "nomicro"))
df_alpha <- as.data.frame(df_alpha)

# Set weakly informative priors
prior<-list(R=list(V=1, nu=0.002))

# Model
m5 <-MCMCglmm(Shan ~ microbe_ID, family="gaussian", data=df_alpha, nitt=50000, burnin=1000, thin=10, prior=prior)
summary(m5)

# Contrast model
df_alpha$microbe_ID <- fct_relevel(df_alpha$microbe_ID, c("CDV", "KSR", "nomicro"))
m6 <-MCMCglmm(Shan ~ microbe_ID, family="gaussian", data=df_alpha, nitt=50000, burnin=1000, thin=10, prior=prior)
summary(m6)

# p val
stat.test <- as_tibble(data.frame(
  .y. = c("Shan"), 
  y.position = c(4.6, 4.9),
  group1 = c("CDV", "KSR"),
  group2 = c("nomicro", "nomicro"),
  p.adj = c(0.001, 0.001),
  p.signif = c("***", "***")
))

# Plot
df_alpha$microbe_ID <- fct_relevel(df_alpha$microbe_ID, c("KSR", "CDV", "nomicro"))
p11 <- ggplot() +
  geom_boxplot(data=df_alpha, aes(y=Shan, x=microbe_ID), alpha=0.2, fill="darkgray") +
  geom_jitter(data=df_alpha, aes(y=Shan, x=microbe_ID), width=0.2, col="darkgray", alpha = 0.8) +
  ylab(paste("H'")) + 
  xlab("") +
  scale_x_discrete(labels = c('Home','Away', "None")) +
  theme_bw() +
  labs(tag = "B") +
  guides(color="none") +
  scale_y_continuous(limit = c(0, 5), breaks = seq(0, 5, 1), labels = number_format(accuracy = 0.1)) +
  theme(axis.text.x = element_text(size=9),
        axis.text.y = element_text(size=9),
        axis.title.x = element_text(size=10),
        axis.title.y = element_text(size=10),
        plot.tag = element_text(size=15),
        panel.border = element_blank(),
        axis.line = element_line(colour = "black"),
        legend.position = "none",
        legend.background = element_blank(),
        panel.background = element_rect(color = NA),
        plot.margin = margin(10, 10, 10, 10))
p11
p11 <- p11 + stat_pvalue_manual(stat.test, label = "p.signif")
p11

# Prep for barplot
df0_check <- df0[-which(df0$Abundance == 0),]
unique(df0_check$microbe_ID)

# Calculate summed abundance by family and sample ID
sum_family0 <- df0 %>% 
  group_by(family, Sample) %>% 
  summarise(sum_ab = sum(Abundance)) %>% 
  as.data.frame()

# Calculate total reads by sample
sum_reads0 <- df0 %>% group_by(Sample) %>% summarise(total_reads = sum(Abundance))

# Estimate proportional reads by family and sample
sum_family0 <- left_join(sum_family0, sum_reads0, by="Sample")
sum_family0$prop <- (sum_family0$sum_ab/sum_family0$total_reads)*100
sum_family0 %>% group_by(Sample) %>% summarise(sum = sum(prop)) # check adds to 100

# Bin into "other" for families with less than 0.1% of the reads
sum_family0$family[which(sum_family0$prop < 0.1)] <- "Other"
unique(sum_family0$family)

# Clean names
sum_family0$family <- sub("_.*", "", sum_family0$family)
table(sum_family0$family, useNA = "ifany")
sum_family0$family[which((sum_family0$family == " "))] <- "Unknown"
sum_family0$family <- sub("^ ", "", sum_family0$family) # get rid of the blank space
unique(sum_family0$family)

# Sum by family names to make sure we have single prop per family
sum_family0 %>% group_by(family, Sample) %>%
  summarise(sumprop = sum(prop)) -> sum_family0
sum_family0 %>% group_by(Sample) %>% summarise(sum = sum(sumprop)) # check adds to 100

# Set colours
group_colors0 <- readRDS("./data/FigS1_ogcolours.rds") # get colours from original figure
length(group_colors0) # 57 colours originally
n_groups0 <- length(unique(sum_family0$family)) # new is 56 families
names(group_colors0)[-which(names(group_colors0) %in% unique(sum_family0$family))] # confirm missing
unique(sum_family0$family) %in% names(group_colors0) # confirm all else present

# Add metadata
df0 %>% select(Sample, field_sample_ID, treatment) %>% distinct() -> df0_meta
sum_family0 <- left_join(sum_family0, df0_meta, by = "Sample")

# Relevel for plotting
sum_family0$field_sample_ID <- as.factor(sum_family0$field_sample_ID)
sum_family0$field_sample_ID <- fct_relevel(sum_family0$field_sample_ID, 
                                           c("KK1", "KK2", "KK4",
                                             "CK2", "CK3", "CK5",
                                             "CC2", "CC5", "CC6",
                                             "KC4", "KC5", "KC6",
                                             "K-4", "C-1", "C-5"))

# Plot
p12 <- ggplot(data=sum_family0) + 
  geom_bar(aes(fill=reorder(family, sumprop, decreasing = F), 
               x=field_sample_ID, y=sumprop), 
           color="black", stat="identity", position="stack", linewidth = 0.2) + 
  scale_fill_manual(values=group_colors0) + 
  scale_x_discrete(labels = c("1", "2", "3", "1", "2", "3", 
                              "1", "2", "3", "1", "2", "3", "1", "2", "3")) +
  xlab("Sample ID") +
  ylab("Relative abundance") +
  labs(fill="Family", tag = "C") +
  theme_bw() +
  guides(fill = guide_legend(reverse = TRUE, ncol=2)) +
  theme(axis.text.x = element_text(size=9),
        axis.text.y = element_text(size=9),
        axis.title.x = element_text(size=10),
        axis.title.y = element_text(size=10),
        plot.tag = element_text(size=15),
        panel.border = element_blank(),
        axis.line = element_line(colour = "black"),
        legend.background = element_blank(),
        legend.key.size = unit(0.1, "cm"),
        legend.text = element_text(size=5),
        legend.title = element_text(size=7),
        panel.background = element_rect(color = NA),
        plot.margin = margin(10, 10, 10, 10)) +
  coord_cartesian(ylim = c(-0.1, 105), clip = "off")
p12


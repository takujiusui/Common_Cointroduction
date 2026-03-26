#-------------------------------------------------------------------------------
# 5. Taxa level analysis
# Yu, Usui, Frederickson
#-------------------------------------------------------------------------------


#-------------------------------------------------------------------------------
# Data and packages
#-------------------------------------------------------------------------------

# Packages
library(tidyverse)
library(ggplot2)
library(cowplot)
library(scales)
library(phyloseq)
library(vegan)
library(rbiom)
library(phylofactor)
library(phytools)
library(tidytree)
library(ggtree)

# Load microbial data
ps <- readRDS("./data/4_phyloseq_rare.rds")

# Grab common garden samples
ps_exp <- ps %>% subset_samples(!sample_day == 0)
ps_exp@sam_data # 72 samples

# Load host growth rates
df_host_microbe <- read.csv("./data/5_host_pcoa.csv")
df_host_microbe <- df_host_microbe[order(df_host_microbe$Sample),] # order same as ps data
rownames(ps_exp@sam_data)
df_host_microbe$Sample

# Insert growth data into phyloseq
ps_exp@sam_data$r <- df_host_microbe$r
ps_exp@sam_data

# Factor metadata
meta_data = ps_exp@sam_data
meta_data$microbe_ID = factor(meta_data$microbe_ID, levels = c("KSR", "CDV", "nomicro"))
phyloseq::sample_data(ps_exp) = meta_data
str(ps_exp@sam_data)

# Grab tree
tre <- ps_exp@phy_tree

# Get taxa (note format has to be different from tax_table() in physeq)
taxa <- read.csv("./data/3_taxonomy.tsv", header=T, sep="\t") %>% select(-Confidence)
str(taxa)


#-------------------------------------------------------------------------------
# Which clades associate with host performance? (Figure 5)
#-------------------------------------------------------------------------------

# Grab OTU table
otu_table <- ps_exp@otu_table

# Identify OTUs that are not present in any samples and filter out
missing <- which(rowSums(otu_table == 0) == ncol(otu_table))
otu_table <- otu_table[!rownames(otu_table) %in% names(missing),]

# Trim tips
tre2 <- ape::drop.tip(tre, setdiff(tre$tip.label,rownames(otu_table)))

# Grab independent variable
r <- ps_exp@sam_data$r

# Phylofactor of host performance
PF_r <- PhyloFactor(otu_table, tre2, r, nfactors=3)

# Outputs
PF_r$factors # 16 member clade; a tip; 1451 member clade

# Regression output from each factor:
PF_r$models[[1]]
summary(aov(PF_r$models[[1]]))

PF_r$models[[2]]
summary(aov(PF_r$models[[2]]))

PF_r$models[[3]]
summary(aov(PF_r$models[[3]]))

## FIGURE 5
# a) Plot tree
withCallingHandlers(
  gtree_r <- pf.tree(PF_r, factors=1:3, layout='circular',
                         colors = c("#31688EFF", "#35B779FF", "#FDE725FF"),
                         #alpha = c(0.1, 1.0, 0.1)), 
  ), message = function(w) if (grepl("Invaild edge matrix", conditionMessage(w))) invokeRestart("muffleMessage"))

# Check tree
gtree_r$ggplot

# Rotate
tr <- gtree_r$ggplot %>% 
  rotate_tree(angle=40) 

# Adding tip for Factor 1 & 2
desc_tips_PF1 <- PF_r$groups$`factor 1`$Group1 # identify Factor 1 Group 1 tips/nodes
desc_tips_PF2 <- PF_r$groups$`factor 2`$Group1 # identify Factor 2 Group 1 tips/nodes
tr <- tr + 
  geom_tippoint(aes(subset = (node %in% desc_tips_PF2)), 
                color = "#35B779FF", size = 3, shape = 8, stroke = 1.2) +
  geom_tippoint(aes(subset = (node %in% desc_tips_PF1)), 
                color = "#31688EFF", size = 2, shape = 8, stroke=1.2)
tr

# Get GAM predictions for each factor
x <-PF_r$X
i=1
y <- t(t(PF_r$basis[,i]) %*% log(PF_r$Data))
b <- coef(PF_r$models[[i]])[1] 
a <- coef(PF_r$models[[i]])[2] 
D <- data.frame('ILR_N'=y,'Host_growth'=x, 'Host_ID'=ps_exp@sam_data$gen_ID) 
g1 <- ggplot(D , aes(Host_growth, ILR_N)) + 
  geom_point(aes(shape=Host_ID), size=2.5, color="#31688EFF") + 
  scale_shape_manual(values=c("CDV"=1, "KSR"=19), name = "", labels=c("", "")) +
  guides(shape = "none") +
  geom_abline(slope=a, intercept = b) + 
  ggtitle('') +
  ylab("ILR N") +
  xlab("") +
  scale_y_continuous(limits = c(1, 15.1), breaks=seq(0, 15, 5)) +
  scale_x_continuous(limits = c(-0.6, 3), breaks=seq(0, 3, 1))
g1
#paste0("y = ", round(as.numeric(a), 2), "x + ", round(as.numeric(b), 2))

i=2
y <- t(t(PF_r$basis[,i]) %*% log(PF_r$Data)) 
b <- coef(PF_r$models[[i]])[1] 
a <- coef(PF_r$models[[i]])[2] 
D <- data.frame('ILR_N'=y,'Host_growth'=x, 'Host_ID'=ps_exp@sam_data$gen_ID) 
g2 <- ggplot(D , aes(Host_growth, ILR_N)) + 
  geom_point(aes(shape=Host_ID), size=2.5, color="#35B779FF") + 
  scale_shape_manual(values=c("CDV"=1, "KSR"=19), name = "", labels=c("", "")) +
  guides(shape = "none") +
  geom_abline(slope=a, intercept = b) + 
  ggtitle('') +
  ylab("ILR N") +
  xlab("") +
  scale_y_continuous(limits = c(-1.5, 10), breaks=seq(0, 10, 5)) +
  scale_x_continuous(limits = c(-0.6, 3), breaks=seq(0, 3, 1))
g2
#paste0("y = ", round(as.numeric(a), 2), "x + ", round(as.numeric(b), 2))

i=3
y <- t(t(PF_r$basis[,i]) %*% log(PF_r$Data)) 
b <- coef(PF_r$models[[i]])[1] 
a <- coef(PF_r$models[[i]])[2] 
D <- data.frame('ILR_N'=y,'Host_growth'=x, 'Host_ID'=ps_exp@sam_data$gen_ID) 
g3 <- ggplot(D , aes(Host_growth, ILR_N)) + 
  geom_point(aes(shape=Host_ID), size=2.5, color="#E0C000FF") + 
  scale_shape_manual(values=c("CDV"=1, "KSR"=19), name = "", labels=c("", "")) +
  guides(shape = "none") +
  geom_abline(slope=a, intercept = b) + 
  ylab("ILR N") +
  xlab("Host growth (N/day)") +
  ggtitle('') +
  scale_y_continuous(limits = c(-1.5, 10), breaks=seq(0, 10, 5)) +
  scale_x_continuous(limits = c(-0.6, 3), breaks=seq(0, 3, 1))
g3
#paste0("y = ", round(as.numeric(a), 2), "x + ", round(as.numeric(b), 2))

# Plot together
ggdraw() + 
  draw_plot(tr, x = 0, y = 0.15, width = .7, height = .7,scale = 1.6) + 
  draw_plot(g1, x = .7, y = .70, width = .3, height = .33) + 
  draw_plot(g2, x = .7, y = .35, width = .3, height = .33) + 
  draw_plot(g3, x = .7, y = 0, width = .3, height = .33) + 
  draw_plot_label(label = c("(a)", "(b)", "(c)","(d)"), 
                  size = 13, x = c(0.06, 0.67, .67,.67), y = c(0.9, 1, 0.63,0.3)) -> p1
p1

## SUPPLEMENTAL FIGURE S13

# Get ordination
ilr.projection <- pf.ILRprojection(PF_r, nfactors=2) # get ordination in 2D
ilr_long <- as.data.frame(t(ilr.projection)) # transpose
colnames(ilr_long) <- c("PF1", "PF2")

# Set color
col_index <- as.numeric(cut(r, breaks = 100)) # Scale host growth for colours
colfunc <- colorRampPalette(c("blue", "red"))
cols <- colfunc(100)

# Plot
ggplot() +
  geom_point(data=ilr_long, aes(x=PF1, y=PF2), color=cols[col_index], size = 3) +
  xlab("Clade 1 \n (ILR Abundance)") +
  ylab("Clade 2 \n (ILR Abundance)") + 
  theme_bw() +
  labs(tag = "") +
  guides(color="none") +
  scale_y_continuous(limit = c(-0.7, 10), breaks = seq(0, 10, 2)) +
  scale_x_continuous(limit = c(2, 15.1), breaks = seq(-2, 15, 2)) +
  theme(axis.text.x = element_text(size=10),
        axis.text.y = element_text(size=10),
        axis.title.x = element_text(size=12),
        axis.title.y = element_text(size=12),
        plot.tag = element_text(size=18),
        panel.border = element_blank(),
        axis.line = element_line(colour = "black"),
        legend.position = "none",
        legend.background = element_blank(),
        panel.background = element_rect(color = NA),
        plot.margin = margin(10, 10, 10, 10)) -> p2
p2

## Identifying taxa in the factors
ranks <- c("kingdom","phylum","class","order","family","genus","species")
PF_r$factors
smry1 <- pf.summary(PF_r, taxa, factor=1)
smry2 <- pf.summary(PF_r, taxa, factor=2)
smry3 <- pf.summary(PF_r, taxa, factor=3)

# Clade 1 taxa
smry1$group1$IDs$TaxaIDs
S1_G1_df <- data.frame(G1=smry1$group1$IDs$TaxaIDs)
S1_G1_df %>% separate(G1, sep = ';', into = ranks, remove = TRUE)

# Clade 2 taxa
smry2$group1$IDs$TaxaIDs
S2_G1_df <- data.frame(G1=smry2$group1$IDs$TaxaIDs)
S2_G1_df %>% separate(G1, sep = ';', into = ranks, remove = TRUE)

# Clade 3 taxa (1451 members)
smry3$group1$IDs$TaxaIDs
S3_G1_df <- data.frame(G1=smry3$group1$IDs$TaxaIDs)
S3_G1_df %>% separate(G1, sep = ';', into = ranks, remove = TRUE)

# Explore clade 3 composition
S3_G1_df_clean <- S3_G1_df %>% separate(G1, sep = ';', into = ranks, remove = TRUE)
S3_G1_order_clean <- gsub(" o__", "", S3_G1_df_clean$order)
S3_G1_order_clean <- sub("_.*", "", S3_G1_order_clean)
sort(table(S3_G1_order_clean, useNA='ifany'), decreasing = TRUE)
length(grep("Burkholderiales", S3_G1_order_clean))/length(S3_G1_order_clean) # 33.7% is Burkholderiales
length(grep("Rhizobiales", S3_G1_df_clean$order))/length(S3_G1_df_clean$order) # 14.1% is Rhizobiales
length(grep("Hyphomicrobiales", S3_G1_df_clean$order))/length(S3_G1_df_clean$order) # 0.1% is Hyphomicrobiales (note Hyphomicrobiales is synonymous with Rhizobiales)


#-------------------------------------------------------------------------------
# Which clades associate with host performance, when subset by initial treatment
#-------------------------------------------------------------------------------

# Grab OTU table for each initial treatment
ps_exp_KSR <- ps_exp %>% subset_samples(microbe_ID == "KSR")
ps_exp_CDV <- ps_exp %>% subset_samples(microbe_ID == "CDV")
ps_exp_nomicro <- ps_exp %>% subset_samples(microbe_ID == "nomicro")
otu_table_KSR <- ps_exp_KSR@otu_table
otu_table_CDV <- ps_exp_CDV@otu_table
otu_table_nomicro <- ps_exp_nomicro@otu_table

# Identify OTUs that are not present in any samples within subsets
missing <- which(rowSums(otu_table_KSR==0) == ncol(otu_table_KSR))
otu_table_KSR <- otu_table_KSR[!rownames(otu_table_KSR) %in% names(missing),]
missing <- which(rowSums(otu_table_CDV==0) == ncol(otu_table_CDV))
otu_table_CDV <- otu_table_CDV[!rownames(otu_table_CDV) %in% names(missing),]
missing <- which(rowSums(otu_table_nomicro==0) == ncol(otu_table_nomicro))
otu_table_nomicro <- otu_table_nomicro[!rownames(otu_table_nomicro) %in% names(missing),]

# Trim tips 
tre_KSR <- ape::drop.tip(tre, setdiff(tre$tip.label,rownames(otu_table_KSR)))
tre_CDV <- ape::drop.tip(tre, setdiff(tre$tip.label,rownames(otu_table_CDV)))
tre_nomicro <- ape::drop.tip(tre, setdiff(tre$tip.label,rownames(otu_table_nomicro)))

# Grab independent variable
KSR_r <- ps_exp_KSR@sam_data$r
CDV_r <- ps_exp_CDV@sam_data$r
nomicro_r <- ps_exp_nomicro@sam_data$r

# Phylofactor of host performance (by each initial treatment)
PF_KSR <- PhyloFactor(otu_table_KSR, tre_KSR, KSR_r, nfactors=3)
PF_CDV <- PhyloFactor(otu_table_CDV, tre_CDV, CDV_r, nfactors=3)
PF_nomicro <- PhyloFactor(otu_table_nomicro, tre_nomicro, nomicro_r, nfactors=3)

# Outputs
PF_KSR$factors # tip; 16 member; 162 member
PF_CDV$factors # 2 member; 20 member; 2 member
PF_nomicro$factors # tip; 1307 member; tip

# Regression output from each factor and subset
PF_KSR$models[[1]]
summary(aov(PF_KSR$models[[1]]))
PF_KSR$models[[2]]
summary(aov(PF_KSR$models[[2]]))
PF_KSR$models[[3]]
summary(aov(PF_KSR$models[[3]]))

PF_CDV$models[[1]]
summary(aov(PF_CDV$models[[1]]))
PF_CDV$models[[2]]
summary(aov(PF_CDV$models[[2]]))
PF_CDV$models[[3]]
summary(aov(PF_CDV$models[[3]]))

PF_nomicro$models[[1]]
summary(aov(PF_nomicro$models[[1]]))
PF_nomicro$models[[2]]
summary(aov(PF_nomicro$models[[2]]))
PF_nomicro$models[[3]]
summary(aov(PF_nomicro$models[[3]]))

## SUPPLEMENTARY FIGURE S7

# Plot of tree for KSR
withCallingHandlers(
  gtree_r_KSR <- pf.tree(PF_KSR, factors=1:3, layout='circular',
                     colors = c("#31688EFF", "#35B779FF", "#FDE725FF"),
                     #alpha = c(0.1, 1.0, 0.1)), 
  ), message = function(w) if (grepl("Invaild edge matrix", conditionMessage(w))) invokeRestart("muffleMessage"))

# Rotate
tr_KSR <- gtree_r_KSR$ggplot %>% 
  rotate_tree(angle=40) 

# Adding tips to highlight factors
desc_tips_PF1_KSR <- PF_KSR$groups$`factor 1`$Group1 # identify Factor 1 Group 1 tips/nodes
desc_tips_PF2_KSR <- PF_KSR$groups$`factor 2`$Group1 # identify Factor 2 Group 1 tips/nodes
tr_KSR <- tr_KSR + 
  geom_tippoint(aes(subset = (node %in% desc_tips_PF1_KSR)), 
                color = "#31688EFF", size = 2, shape = 8, stroke=1.2) +
  geom_tippoint(aes(subset = (node %in% desc_tips_PF2_KSR)), 
                color = "#35B779FF", size = 3, shape = 8, stroke = 1.2)
tr_KSR

# Get GAM predictions for each factor
x <-PF_KSR$X
i=1 
y <- t(t(PF_KSR$basis[,i]) %*% log(PF_KSR$Data))
b <- coef(PF_KSR$models[[i]])[1]
a <- coef(PF_KSR$models[[i]])[2]
D <- data.frame('ILR_N'=y,'Host_growth'=x,'Host_ID'=ps_exp_KSR@sam_data$gen_ID) 
g1 <- ggplot(D , aes(Host_growth, ILR_N)) + 
  geom_point(aes(shape=Host_ID), size=2.5, color="#31688EFF") + 
  scale_shape_manual(values=c("CDV"=1, "KSR"=19), name = "", labels=c("", "")) +
  guides(shape = "none") +
  geom_abline(slope=a, intercept = b) + 
  ylab("ILR N") +
  xlab("") +
  ggtitle(paste('Clade',i)) +
  theme(plot.title = element_text(size = 10),
        axis.text.x = element_text(size=12),
        axis.text.y = element_text(size=12),
        axis.title.x = element_text(size=14),
        axis.title.y = element_text(size=14)) +
  scale_y_continuous(limits = c(-0.8, 10), breaks=seq(0, 10, 4)) +
  scale_x_continuous(limits = c(-0.2, 3), breaks=seq(0, 3, 1))
g1
#paste0("y = ", round(as.numeric(a), 2), "x + ", round(as.numeric(b), 2))

i=2
y <- t(t(PF_KSR$basis[,i]) %*% log(PF_KSR$Data))
b <- coef(PF_KSR$models[[i]])[1]
a <- coef(PF_KSR$models[[i]])[2]
D <- data.frame('ILR_N'=y,'Host_growth'=x,'Host_ID'=ps_exp_KSR@sam_data$gen_ID) 
g2 <- ggplot(D , aes(Host_growth, ILR_N)) + 
  geom_point(aes(shape=Host_ID), size=2.5, color="#35B779FF") + 
  scale_shape_manual(values=c("CDV"=1, "KSR"=19), name = "", labels=c("", "")) +
  guides(shape = "none") +
  geom_abline(slope=a, intercept = b) + 
  ylab("ILR N") +
  xlab("") +
  ggtitle(paste('Clade',i)) +
  theme(plot.title = element_text(size = 10),
        axis.text.x = element_text(size=12),
        axis.text.y = element_text(size=12),
        axis.title.x = element_text(size=14),
        axis.title.y = element_text(size=14)) +
  scale_y_continuous(limits = c(0, 13), breaks=seq(0, 13, 5)) +
  scale_x_continuous(limits = c(-0.2, 3), breaks=seq(0, 3, 1))
g2
#paste0("y = ", round(as.numeric(a), 2), "x + ", round(as.numeric(b), 2))

i=3
y <- t(t(PF_KSR$basis[,i]) %*% log(PF_KSR$Data))
b <- coef(PF_KSR$models[[i]])[1]
a <- coef(PF_KSR$models[[i]])[2]
D <- data.frame('ILR_N'=y,'Host_growth'=x, 'Host_ID'=ps_exp_KSR@sam_data$gen_ID) 
g3 <- ggplot(D , aes(Host_growth, ILR_N)) + 
  geom_point(aes(shape=Host_ID), size=2.5, color="#E0C000FF") + 
  scale_shape_manual(values=c("CDV"=1, "KSR"=19), name = "", labels=c("", "")) +
  guides(shape = "none") +
  geom_abline(slope=a, intercept = b) + 
  ylab("ILR N") +
  xlab("") +
  ggtitle(paste('Clade',i)) +
  theme(plot.title = element_text(size = 10),
        axis.text.x = element_text(size=12),
        axis.text.y = element_text(size=12),
        axis.title.x = element_text(size=14),
        axis.title.y = element_text(size=14)) +
  scale_y_continuous(limits = c(-3.5, 5.2), breaks=seq(-3, 5, 3)) +
  scale_x_continuous(limits = c(-0.2, 3), breaks=seq(0, 3, 1))
g3
#paste0("y = ", round(as.numeric(a), 2), "x + ", round(as.numeric(b), 2))

# Plot of tree for CDV
withCallingHandlers(
  gtree_r_CDV <- pf.tree(PF_CDV, factors=1:3, layout='circular',
                         colors = c("#31688EFF", "#35B779FF", "#FDE725FF"),
                         #alpha = c(0.1, 1.0, 0.1)), 
  ), message = function(w) if (grepl("Invaild edge matrix", conditionMessage(w))) invokeRestart("muffleMessage"))

# Rotate
tr_CDV <- gtree_r_CDV$ggplot %>% 
  rotate_tree(angle=40)

# Adding tips to highlight factors
desc_tips_PF1_CDV <- PF_CDV$groups$`factor 1`$Group1 # identify Factor 1 Group 1 tips/nodes
desc_tips_PF2_CDV <- PF_CDV$groups$`factor 2`$Group1 # identify Factor 2 Group 1 tips/nodes
desc_tips_PF3_CDV <- PF_CDV$groups$`factor 3`$Group1 # identify Factor 3 Group 1 tips/nodes
tr_CDV <- tr_CDV + 
  geom_tippoint(aes(subset = (node %in% desc_tips_PF1_CDV)), 
                color = "#31688EFF", size = 2, shape = 8, stroke=1.2) +
  geom_tippoint(aes(subset = (node %in% desc_tips_PF3_CDV)), 
                color = "#35B779FF", size = 3, shape = 8, stroke = 1.2) +
  geom_tippoint(aes(subset = (node %in% desc_tips_PF2_CDV)), 
                color = "#FDE725FF", size = 3, shape = 8, stroke = 1.2)
tr_CDV

# Get GAM predictions for each factor
x <-PF_CDV$X
i=1
y <- t(t(PF_CDV$basis[,i]) %*% log(PF_CDV$Data))
b <- coef(PF_CDV$models[[i]])[1]
a <- coef(PF_CDV$models[[i]])[2]
D <- data.frame('ILR_N'=y,'Host_growth'=x, 'Host_ID'=ps_exp_CDV@sam_data$gen_ID) 
g4 <- ggplot(D , aes(Host_growth, ILR_N)) + 
  geom_point(aes(shape=Host_ID), size=2.5, color="#31688EFF") + 
  scale_shape_manual(values=c("CDV"=1, "KSR"=19), name = "", labels=c("", "")) +
  guides(shape = "none") +
  geom_abline(slope=a, intercept = b) + 
  ylab("ILR N") +
  xlab("") +
  ggtitle(paste('Clade',i)) +
  theme(plot.title = element_text(size = 10),
        axis.text.x = element_text(size=12),
        axis.text.y = element_text(size=12),
        axis.title.x = element_text(size=14),
        axis.title.y = element_text(size=14)) +
  scale_y_continuous(limits = c(-0.8, 10), breaks=seq(0, 10, 4))
g4
#paste0("y = ", round(as.numeric(a), 2), "x + ", round(as.numeric(b), 2))

i=2
y <- t(t(PF_CDV$basis[,i]) %*% log(PF_CDV$Data))
b <- coef(PF_CDV$models[[i]])[1]
a <- coef(PF_CDV$models[[i]])[2]
D <- data.frame('ILR_N'=y,'Host_growth'=x, 'Host_ID'=ps_exp_CDV@sam_data$gen_ID) 
g5 <- ggplot(D , aes(Host_growth, ILR_N)) + 
  geom_point(aes(shape=Host_ID), size=2.5, color="#35B779FF") + 
  scale_shape_manual(values=c("CDV"=1, "KSR"=19), name = "", labels=c("", "")) +
  guides(shape = "none") +
  geom_abline(slope=a, intercept = b) + 
  ylab("ILR N") +
  xlab("") +
  ggtitle(paste('Clade',i)) +
  theme(plot.title = element_text(size = 10),
        axis.text.x = element_text(size=12),
        axis.text.y = element_text(size=12),
        axis.title.x = element_text(size=14),
        axis.title.y = element_text(size=14)) +
  scale_y_continuous(limits = c(-0.3, 10.1), breaks=seq(0, 10, 4))
g5
#paste0("y = ", round(as.numeric(a), 2), "x + ", round(as.numeric(b), 2))

i=3
y <- t(t(PF_CDV$basis[,i]) %*% log(PF_CDV$Data))
b <- coef(PF_CDV$models[[i]])[1]
a <- coef(PF_CDV$models[[i]])[2]
D <- data.frame('ILR_N'=y,'Host_growth'=x, 'Host_ID'=ps_exp_CDV@sam_data$gen_ID) 
g6 <- ggplot(D , aes(Host_growth, ILR_N)) + 
  geom_point(aes(shape=Host_ID), size=2.5, color="#E0C000FF") + 
  scale_shape_manual(values=c("CDV"=1, "KSR"=19), name = "", labels=c("", "")) +
  guides(shape = "none") +
  geom_abline(slope=a, intercept = b) + 
  ylab("ILR N") +
  xlab("") +
  ggtitle(paste('Clade',i)) +
  theme(plot.title = element_text(size = 10),
        axis.text.x = element_text(size=12),
        axis.text.y = element_text(size=12),
        axis.title.x = element_text(size=14),
        axis.title.y = element_text(size=14)) +
  scale_y_continuous(limits = c(-1, 6.6), breaks=seq(0, 6, 3))
g6
#paste0("y = ", round(as.numeric(a), 2), "x + ", round(as.numeric(b), 2))

# Plot of tree for no micro
withCallingHandlers(
  gtree_r_nomicro <- pf.tree(PF_nomicro, factors=1:3, layout='circular',
                             colors = c("#31688EFF", "#35B779FF", "#FDE725FF"),
                             #alpha = c(0.1, 1.0, 0.1)), 
  ), message = function(w) if (grepl("Invaild edge matrix", conditionMessage(w))) invokeRestart("muffleMessage"))

# Rotate
tr_nomicro <- gtree_r_nomicro$ggplot %>% 
  rotate_tree(angle=40) 

# Adding tips to highlight factors
desc_tips_PF1_NO <- PF_nomicro$groups$`factor 1`$Group1 # identify Factor 1 Group 1 tips/nodes
desc_tips_PF3_NO <- PF_nomicro$groups$`factor 3`$Group1 # identify Factor 3 Group 1 tips/nodes
tr_nomicro <- tr_nomicro + 
  geom_tippoint(aes(subset = (node %in% desc_tips_PF1_NO)), 
                color = "#31688EFF", size = 2, shape = 8, stroke=1.2) +
  geom_tippoint(aes(subset = (node %in% desc_tips_PF3_NO)), 
                color = "#FDE725FF", size = 3, shape = 8, stroke = 1.2)
tr_nomicro

# Get GAM predictions for each factor
x <-PF_nomicro$X
i=1
y <- t(t(PF_nomicro$basis[,i]) %*% log(PF_nomicro$Data))
b <- coef(PF_nomicro$models[[i]])[1]
a <- coef(PF_nomicro$models[[i]])[2]
D <- data.frame('ILR_N'=y,'Host_growth'=x, 'Host_ID'=ps_exp_nomicro@sam_data$gen_ID) 
g7 <- ggplot(D , aes(Host_growth, ILR_N)) + 
  geom_point(aes(shape=Host_ID), size=2.5, color="#31688EFF") + 
  scale_shape_manual(values=c("CDV"=1, "KSR"=19), name = "", labels=c("", "")) +
  guides(shape = "none") +
  geom_abline(slope=a, intercept = b) + 
  ylab("ILR N") +
  xlab("") +
  ggtitle(paste('Clade',i)) +
  theme(plot.title = element_text(size = 10),
        axis.text.x = element_text(size=12),
        axis.text.y = element_text(size=12),
        axis.title.x = element_text(size=14),
        axis.title.y = element_text(size=14)) +
  scale_y_continuous(limits = c(-0.8, 10), breaks=seq(0, 10, 4))
g7
#paste0("y = ", round(as.numeric(a), 2), "x + ", round(as.numeric(b), 2))

i=2
y <- t(t(PF_nomicro$basis[,i]) %*% log(PF_nomicro$Data))
b <- coef(PF_nomicro$models[[i]])[1]
a <- coef(PF_nomicro$models[[i]])[2]
D <- data.frame('ILR_N'=y,'Host_growth'=x, 'Host_ID'=ps_exp_nomicro@sam_data$gen_ID)
g8 <- ggplot(D , aes(Host_growth, ILR_N)) + 
  geom_point(aes(shape=Host_ID), size=2.5, color="#35B779FF") + 
  scale_shape_manual(values=c("CDV"=1, "KSR"=19), name = "", labels=c("", "")) +
  guides(shape = "none") +
  geom_abline(slope=a, intercept = b) + 
  ylab("ILR N") +
  xlab("") +
  ggtitle(paste('Clade',i)) +
  theme(plot.title = element_text(size = 10),
        axis.text.x = element_text(size=12),
        axis.text.y = element_text(size=12),
        axis.title.x = element_text(size=14),
        axis.title.y = element_text(size=14)) +
  scale_y_continuous(limits = c(-0.3, 10.1), breaks=seq(0, 10, 4))
g8
#paste0("y = ", round(as.numeric(a), 2), "x + ", round(as.numeric(b), 2))

i=3
y <- t(t(PF_nomicro$basis[,i]) %*% log(PF_nomicro$Data))
b <- coef(PF_nomicro$models[[i]])[1]
a <- coef(PF_nomicro$models[[i]])[2]
D <- data.frame('ILR_N'=y,'Host_growth'=x, 'Host_ID'=ps_exp_nomicro@sam_data$gen_ID)
g9 <- ggplot(D , aes(Host_growth, ILR_N)) + 
  geom_point(aes(shape=Host_ID), size=2.5, color="#E0C000FF") + 
  scale_shape_manual(values=c("CDV"=1, "KSR"=19), name = "", labels=c("", "")) +
  guides(shape = "none") +
  geom_abline(slope=a, intercept = b) + 
  ylab("ILR N") +
  xlab("") +
  ggtitle(paste('Clade',i)) +
  theme(plot.title = element_text(size = 10),
        axis.text.x = element_text(size=12),
        axis.text.y = element_text(size=12),
        axis.title.x = element_text(size=14),
        axis.title.y = element_text(size=14)) +
  scale_y_continuous(limits = c(-1, 6.6), breaks=seq(0, 6, 3))
g9
#paste0("y = ", round(as.numeric(a), 2), "x + ", round(as.numeric(b), 2))

# Take a look at all trees
plot_grid(tr_KSR, tr_CDV, tr_nomicro, nrow=1)

# Take a look at all GAM plots
col1 <- plot_grid(g1, g2, g3, ncol = 1, align = "v", rel_heights = c(1, 1, 1))
col2 <- plot_grid(g4, g5, g6, ncol = 1, align = "v", rel_heights = c(1, 1, 1))
col3 <- plot_grid(g7, g8, g9, ncol = 1, align = "v", rel_heights = c(1, 1, 1))
gam_plots <- plot_grid(col1, col2, col3, ncol = 3, align = "h")
gam_plots

## Identifying taxa in the factors (home treatment)
PF_KSR$factors
smry1_KSR <- pf.summary(PF_KSR, taxa, factor=1)
smry2_KSR <- pf.summary(PF_KSR, taxa, factor=2)
smry3_KSR <- pf.summary(PF_KSR, taxa, factor=3)

smry1_KSR$group1$IDs$TaxaIDs
S1_G1_df_KSR <- data.frame(G1=smry1_KSR$group1$IDs$TaxaIDs) 
S1_G1_df_KSR %>% separate(G1, sep = ';', into = ranks, remove = TRUE)

smry2_KSR$group1$IDs$TaxaIDs
S2_G1_df_KSR <- data.frame(G1=smry2_KSR$group1$IDs$TaxaIDs)
S2_G1_df_KSR %>% separate(G1, sep = ';', into = ranks, remove = TRUE)

smry3_KSR$group1$IDs$TaxaIDs
S3_G1_df_KSR <- data.frame(G1=smry3_KSR$group1$IDs$TaxaIDs)
S3_G1_df_KSR %>% separate(G1, sep = ';', into = ranks, remove = TRUE)

# digging into clade 3 composition (order)
S3_G1_df_KSR_clean <- S3_G1_df_KSR %>% separate(G1, sep = ';', into = ranks, remove = TRUE)
S3_G1_order_clean_KSR <- gsub(" o__", "", S3_G1_df_KSR_clean$order)
S3_G1_order_clean_KSR <- sub("_.*", "", S3_G1_order_clean_KSR)
sort(table(S3_G1_order_clean_KSR, useNA='ifany'), decreasing = TRUE)
length(grep("Pseudomonadales", S3_G1_order_clean_KSR))/length(S3_G1_order_clean_KSR) # 59.3% is Pseudomonadales
length(grep("Enterobacterales", S3_G1_order_clean_KSR))/length(S3_G1_order_clean_KSR) # 40.1% is Enterobacterales

# digging into clade 3 composition (family)
S3_G1_family_clean_KSR <- gsub(" f__", "", S3_G1_df_KSR_clean$family)
S3_G1_family_clean_KSR <- sub("_.*", "", S3_G1_family_clean_KSR)
sort(table(S3_G1_family_clean_KSR, useNA='ifany'), decreasing = TRUE)
length(grep("Pseudomonadaceae", S3_G1_family_clean_KSR))/length(S3_G1_family_clean_KSR) # 34.0% is Pseudomonadaceae
length(grep("Enterobacteriaceae", S3_G1_family_clean_KSR))/length(S3_G1_family_clean_KSR) # 23.5% is Enterobacteriaceae

## Identifying taxa in the factors (away treatment)
PF_CDV$factors
smry1_CDV <- pf.summary(PF_CDV, taxa, factor=1)
smry2_CDV <- pf.summary(PF_CDV, taxa, factor=2)
smry3_CDV <- pf.summary(PF_CDV, taxa, factor=3)

smry1_CDV$group1$IDs$TaxaIDs
S1_G1_df_CDV <- data.frame(G1=smry1_CDV$group1$IDs$TaxaIDs) 
S1_G1_df_CDV %>% separate(G1, sep = ';', into = ranks, remove = TRUE)

smry2_CDV$group1$IDs$TaxaIDs
S2_G1_df_CDV <- data.frame(G1=smry2_CDV$group1$IDs$TaxaIDs)
S2_G1_df_CDV %>% separate(G1, sep = ';', into = ranks, remove = TRUE)

smry3_CDV$group1$IDs$TaxaIDs
S3_G1_df_CDV <- data.frame(G1=smry3_CDV$group1$IDs$TaxaIDs)
S3_G1_df_CDV %>% separate(G1, sep = ';', into = ranks, remove = TRUE)

## Identifying taxa in the factors (no microbe treatment)
PF_nomicro$factors
smry1_no <- pf.summary(PF_nomicro, taxa, factor=1)
smry2_no <- pf.summary(PF_nomicro, taxa, factor=2)
smry3_no <- pf.summary(PF_nomicro, taxa, factor=3)

smry1_no$group1$IDs$TaxaIDs
S1_G1_df_no <- data.frame(G1=smry1_no$group1$IDs$TaxaIDs) 
S1_G1_df_no %>% separate(G1, sep = ';', into = ranks, remove = TRUE)

smry2_no$group1$IDs$TaxaIDs
S2_G1_df_no <- data.frame(G1=smry2_no$group1$IDs$TaxaIDs)
S2_G1_df_no %>% separate(G1, sep = ';', into = ranks, remove = TRUE)

smry3_no$group1$IDs$TaxaIDs
S3_G1_df_no <- data.frame(G1=smry3_no$group1$IDs$TaxaIDs)
S3_G1_df_no %>% separate(G1, sep = ';', into = ranks, remove = TRUE)

# digging into clade 2 composition (order)
S2_G1_df_no_clean <- S2_G1_df_no %>% separate(G1, sep = ';', into = ranks, remove = TRUE)
S2_G1_order_clean_no <- gsub(" o__", "", S2_G1_df_no_clean$order)
S2_G1_order_clean_no <- sub("_.*", "", S2_G1_order_clean_no)
sort(table(S2_G1_order_clean_no, useNA='ifany'), decreasing = TRUE)
length(grep("Burkholderiales", S2_G1_order_clean_no))/length(S2_G1_order_clean_no) # 34.5% is Burkholderiales
length(grep("Rhizobiales", S2_G1_order_clean_no))/length(S2_G1_order_clean_no) # 13.6% is Rhizobiales
length(grep("Sphingomonadales", S2_G1_order_clean_no))/length(S2_G1_order_clean_no) # 10.0% is Sphingomonadales

# digging into clade 2 composition (family)
S2_G1_family_clean_no <- gsub(" f__", "", S2_G1_df_no_clean$family)
S2_G1_family_clean_no <- sub("_.*", "", S2_G1_family_clean_no)
sort(table(S2_G1_family_clean_no, useNA='ifany'), decreasing = TRUE)
length(grep("Burkholderiaceae", S2_G1_family_clean_no))/length(S2_G1_family_clean_no) # 25.6% is Burkholderiaceae
length(grep("Sphingomonadaceae", S2_G1_family_clean_no))/length(S2_G1_family_clean_no) # 10.0% is Sphingomonadaceae
length(grep("Rhizobiaceae", S2_G1_family_clean_no))/length(S2_G1_family_clean_no) # 4.7% is Rhizobiaceae

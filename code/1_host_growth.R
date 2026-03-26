#-------------------------------------------------------------------------------
# 1. Host growth models from common garden experiment 
# Yu, Usui, Frederickson
#-------------------------------------------------------------------------------


#-------------------------------------------------------------------------------
# Data and packages
#-------------------------------------------------------------------------------

# Packages
library(tidyverse)
library(ggplot2)
library(ghibli)
library(MCMCglmm)
library(stringr)
library(cowplot)
library(lme4)
library(lmerTest)

# Functions for HDPI intervals
HPDintervalupper <- function(x){return(HPDinterval(mcmc(x))[[2]])}
HPDintervallower <- function(x){return(HPDinterval(mcmc(x))[[1]])}

# Growth data
dat_long <- read.csv("./data/1_host_growth_subset.csv")

# Setting
dat_long <- dat_long %>%
  mutate(across(c(pair_ID, platform_ID, repID, gen_ID, microbe_ID), as.factor))
str(dat_long)


#-------------------------------------------------------------------------------
# Model 1
#-------------------------------------------------------------------------------

# Priors
prior <- list(R = list(V = 1, nu = 0.002),
              G = list(G1 = list(V = 1, nu = 0.002),
                       G1 = list(V = 1, nu = 0.002),
                       G2 = list(V = 1, nu = 0.002)))

# Set intercepts as home host genotype and home microbe
dat_long$gen_ID <- fct_relevel(dat_long$gen_ID, c("KSR", "CDV"))
dat_long$microbe_ID <- fct_relevel(dat_long$microbe_ID, c("KSR", "CDV", "nomicro"))

# Fit model
m1 <- MCMCglmm(N ~ day * gen_ID * microbe_ID,
               random = ~pair_ID + platform_ID + repID,
               family = "gaussian",
               data = dat_long,
               nitt = 50000, burnin = 1000, thin = 10, prior = prior)
summary(m1)


#-------------------------------------------------------------------------------
# Figure 3
#-------------------------------------------------------------------------------

# Estimate group means for plotting
means <- dat_long %>%
  group_by(treatment, day) %>%
  summarise(meanN = mean(N, na.rm = TRUE), .groups = "drop") %>%
  separate(treatment, into = c("gen_ID", "microbe_ID"), sep = "_", remove = FALSE) %>%
  mutate(gen_ID = fct_relevel(factor(gen_ID), c("KSR", "CDV")),
         microbe_ID = fct_relevel(factor(microbe_ID), c("KSR", "CDV", "nomicro")))

# Figure 3A
p1 <- ggplot() +
  geom_point(data = means, aes(x = day, y = meanN, group = treatment,
                               col = microbe_ID, pch = gen_ID), size = 3) +
  geom_line(data = means, aes(x = day, y = meanN, group = treatment,
                              col = microbe_ID, linetype = gen_ID), linewidth = 0.7) +
  scale_x_continuous(limits = c(0, 14), breaks = seq(0, 14, 2)) +
  scale_y_continuous(limits = c(8, 24), breaks = seq(0, 24, 4)) +
  scale_color_manual(values = c("CDV" = "#A1B1C8FF",
                                "KSR" = "#E8C4A2FF",
                                "nomicro" = "#44A57CFF")) +
  scale_shape_manual(values = c("CDV" = 1, "KSR" = 19)) +
  ylab("Population size (N)") +
  xlab("Time (Days)") +
  labs(tag = "A") +
  theme_bw() +
  theme(axis.text.x = element_text(size = 10),
        axis.text.y = element_text(size = 10),
        axis.title.x = element_text(size = 12),
        axis.title.y = element_text(size = 12),
        plot.tag = element_text(size = 18),
        panel.border = element_blank(),
        axis.line = element_line(colour = "black"),
        legend.position = "none",
        legend.background = element_blank(),
        panel.background = element_rect(color = NA),
        plot.margin = margin(10, 10, 10, 10))
p1

# Extract model predicted growth rates
m1.fix <- m1$Sol

# Function for summarizing posterior draws
get_summary <- function(x){
  c(med = median(x),
    lci = HPDintervallower(x),
    uci = HPDintervalupper(x))}

# Compute summaries for each treatment group
ksr_ksr <- get_summary(m1.fix[, 2])
ksr_cdv <- get_summary(m1.fix[, 2] + m1.fix[, 7])
ksr_nomicro <- get_summary(m1.fix[, 2] + m1.fix[, 8])
cdv_ksr <- get_summary(m1.fix[, 2] + m1.fix[, 6])
cdv_cdv <- get_summary(m1.fix[, 2] + m1.fix[, 6] + m1.fix[, 7] + m1.fix[, 11])
cdv_nomicro <- get_summary(m1.fix[, 2] + m1.fix[, 6] + m1.fix[, 8] + m1.fix[, 12])

# Load predictions and set levels
m1_preds <- data.frame(
  treatment   = factor(c("KSR_KSR", "KSR_CDV", "KSR_nomicro", 
                         "CDV_KSR", "CDV_CDV", "CDV_nomicro"),
                       levels = c("KSR_KSR", "CDV_KSR", 
                                  "KSR_CDV", "CDV_CDV", 
                                  "KSR_nomicro", "CDV_nomicro")),
  gen_ID      = factor(c("KSR", "KSR", "KSR", "CDV", "CDV", "CDV"),
                       levels = c("KSR", "CDV")),
  microbe_ID  = factor(c("KSR", "CDV", "nomicro", "KSR", "CDV", "nomicro"),
                       levels = c("KSR", "CDV", "nomicro")),
  med_r       = c(ksr_ksr["med"], ksr_cdv["med"], ksr_nomicro["med"], 
                  cdv_ksr["med"], cdv_cdv["med"], cdv_nomicro["med"]),
  lci_r       = c(ksr_ksr["lci"], ksr_cdv["lci"], ksr_nomicro["lci"], 
                  cdv_ksr["lci"], cdv_cdv["lci"], cdv_nomicro["lci"]),
  uci_r       = c(ksr_ksr["uci"], ksr_cdv["uci"], ksr_nomicro["uci"], 
                  cdv_ksr["uci"], cdv_cdv["uci"], cdv_nomicro["uci"]))

# Figure 3B
p2 <- ggplot() +
  geom_errorbar(data = m1_preds,
                aes(x = treatment, y = med_r, col = microbe_ID, ymin = lci_r, ymax = uci_r),
                width = 0.5, linewidth = 0.7) +
  geom_point(data = m1_preds,
             aes(x = treatment, y = med_r, col = microbe_ID, pch = gen_ID),
             size = 3) +
  scale_color_manual(values = c("CDV" = "#A1B1C8FF",
                                "KSR" = "#E8C4A2FF",
                                "nomicro" = "#44A57CFF")) +
  scale_shape_manual(values = c("CDV" = 1, "KSR" = 16)) +
  ylab("Growth rate (N/day)") +
  xlab("") +
  scale_x_discrete(labels = rep("", 6)) +
  theme_bw() +
  labs(tag = "B") +
  guides(color = "none") +
  theme(
    axis.text.x = element_text(size = 10),
    axis.text.y = element_text(size = 10),
    axis.title.x = element_text(size = 12),
    axis.title.y = element_text(size = 12),
    plot.tag = element_text(size = 18),
    panel.border = element_blank(),
    axis.line = element_line(colour = "black"),
    legend.position = "none",
    legend.background = element_blank(),
    panel.background = element_rect(color = NA),
    plot.margin = margin(10, 10, 10, 10)) +
  coord_cartesian(ylim = c(0.4, 0.9), clip = "off")
p2

# Add treatment labels
p2 <- p2 +
  annotate("text", x = 0.3, y = 0.29, label = "Plant:\nMicrobe:", hjust = 1, vjust = 0, size = 2.8) +
  annotate("text", x = 1.32, y = 0.29, label = "Home\nHome", hjust = 1, vjust = 0, size = 2.8) +
  annotate("text", x = 2.32, y = 0.29, label = "Away\nHome", hjust = 1, vjust = 0, size = 2.8) +
  annotate("text", x = 3.32, y = 0.29, label = "Home\nAway", hjust = 1, vjust = 0, size = 2.8) +
  annotate("text", x = 4.32, y = 0.29, label = "Away\nAway", hjust = 1, vjust = 0, size = 2.8) +
  annotate("text", x = 5.32, y = 0.29, label = "Home\nNone", hjust = 1, vjust = 0, size = 2.8) +
  annotate("text", x = 6.32, y = 0.29, label = "Away\nNone", hjust = 1, vjust = 0, size = 2.8)
p2

# Figure 3
p3 <- plot_grid(p1, p2)
p3


#-------------------------------------------------------------------------------
# Plot with all data
#-------------------------------------------------------------------------------

# Facet by microbial treatment
micro_labels <- c("KSR"="Home", "CDV"="Away", "nomicro"="None")

# Plot
p4 <- ggplot() +
  geom_jitter(data = dat_long, aes(x = day, y = N, pch = gen_ID),
              width = 0.2, height = 0, alpha = 0.5, color="gray") +
  geom_line(data = dat_long, aes(x = day, y = N, group = repID,
                                 linetype = gen_ID), linewidth = 0.5, alpha = 0.5, color="gray") +
  geom_point(data = means, aes(x = day, y = meanN, group = treatment,
                               col = microbe_ID, pch = gen_ID), size = 4) +
  geom_line(data = means, aes(x = day, y = meanN, group = treatment,
                              col = microbe_ID, linetype = gen_ID), linewidth = 1) +
  #scale_x_continuous(limits = c(0, 14), breaks = seq(0, 14, 2)) +
  #scale_y_continuous(limits = c(8, 24), breaks = seq(0, 24, 4)) +
  scale_color_manual(values = c("CDV" = "#A1B1C8FF",
                                "KSR" = "#E8C4A2FF",
                                "nomicro" = "#44A57CFF")) +
  scale_shape_manual(values = c("CDV" = 1, "KSR" = 19)) +
  ylab("Population size (N)") +
  xlab("Time (Days)") +
  labs(tag = "") +
  theme_bw() +
  theme(axis.text.x = element_text(size = 10),
        axis.text.y = element_text(size = 10),
        axis.title.x = element_text(size = 12),
        axis.title.y = element_text(size = 12),
        plot.tag = element_text(size = 18),
        panel.border = element_blank(),
        axis.line = element_line(colour = "black"),
        legend.position = "none",
        legend.background = element_blank(),
        panel.background = element_rect(color = NA),
        plot.margin = margin(10, 10, 10, 10)) +
  facet_grid(~microbe_ID, labeller = labeller(microbe_ID = micro_labels))
p4


#-------------------------------------------------------------------------------
# Contrast Models 2 & 3
#-------------------------------------------------------------------------------

# Set intercept as away host genotype and home microbe
dat_long$gen_ID      <- fct_relevel(dat_long$gen_ID, "CDV", "KSR")
dat_long$microbe_ID  <- fct_relevel(dat_long$microbe_ID, "KSR", "CDV", "nomicro")

# Fit Model 2
m2 <- MCMCglmm(N ~ day * gen_ID * microbe_ID,
               random = ~pair_ID + platform_ID + repID,
               family = "gaussian",
               data = dat_long,
               nitt = 50000, burnin = 1000, thin = 10,
               prior = prior)
summary(m2)

# Set intercept as home host genotype and no microbe
dat_long$gen_ID      <- fct_relevel(dat_long$gen_ID, "KSR", "CDV")
dat_long$microbe_ID  <- fct_relevel(dat_long$microbe_ID, "nomicro", "CDV", "KSR")

# Fit Model 3
m3 <- MCMCglmm(N ~ day * gen_ID * microbe_ID,
               random = ~pair_ID + platform_ID + repID,
               family = "gaussian",
               data = dat_long,
               nitt = 50000, burnin = 1000, thin = 10,
               prior = prior)
summary(m3)


#-------------------------------------------------------------------------------
# Sensitivity Model 4
#-------------------------------------------------------------------------------

# Load data (including censused samples)
dat_long <- read.csv("./data/2_host_growth_all.csv")

# Setting
dat_long <- dat_long %>%
  mutate(across(c(pair_ID, platform_ID, repID, gen_ID, microbe_ID), as.factor))
str(dat_long)

# Set intercept as home genotype and home microbe
dat_long$gen_ID      <- fct_relevel(dat_long$gen_ID, "KSR", "CDV")
dat_long$microbe_ID  <- fct_relevel(dat_long$microbe_ID, "KSR", "CDV", "nomicro")

# Fit Model 4
m4 <- MCMCglmm(N ~ day * gen_ID * microbe_ID,
                    random = ~pair_ID + platform_ID + repID,
                    family = "gaussian",
                    data = dat_long,
                    nitt = 50000, burnin = 1000, thin = 10,
                    prior = prior)
summary(m4)

#-------------------------------------------------------------------------------
# Figure S3
#-------------------------------------------------------------------------------

# Estimate group means for plotting
means <- dat_long %>%
  group_by(treatment, day) %>%
  summarise(meanN = mean(N, na.rm = TRUE), .groups = "drop") %>%
  separate(treatment, into = c("gen_ID", "microbe_ID"), sep = "_", remove = FALSE) %>%
  mutate(gen_ID = fct_relevel(factor(gen_ID), c("KSR", "CDV")),
         microbe_ID = fct_relevel(factor(microbe_ID), c("KSR", "CDV", "nomicro")))

# Figure S3A
p5 <- ggplot() +
  geom_point(data = means, aes(x = day, y = meanN, group = treatment,
                               col = microbe_ID, pch = gen_ID), size = 3) +
  geom_line(data = means, aes(x = day, y = meanN, group = treatment,
                              col = microbe_ID, linetype = gen_ID), linewidth = 0.7) +
  scale_x_continuous(limits = c(0, 14), breaks = seq(0, 14, 2)) +
  scale_y_continuous(limits = c(8, 24), breaks = seq(0, 24, 4)) +
  scale_color_manual(values = c("CDV" = "#A1B1C8FF",
                                "KSR" = "#E8C4A2FF",
                                "nomicro" = "#44A57CFF")) +
  scale_shape_manual(values = c("CDV" = 1, "KSR" = 19)) +
  ylab("Population size (N)") +
  xlab("Time (Days)") +
  labs(tag = "A") +
  theme_bw() +
  theme(axis.text.x = element_text(size = 10),
        axis.text.y = element_text(size = 10),
        axis.title.x = element_text(size = 12),
        axis.title.y = element_text(size = 12),
        plot.tag = element_text(size = 18),
        panel.border = element_blank(),
        axis.line = element_line(colour = "black"),
        legend.position = "none",
        legend.background = element_blank(),
        panel.background = element_rect(color = NA),
        plot.margin = margin(10, 10, 10, 10))
p5

# Extract model predicted growth rates
m4.fix <- m4$Sol

# Compute summaries for each treatment group
ksr_ksr <- get_summary(m4.fix[, 2])
ksr_cdv <- get_summary(m4.fix[, 2] + m4.fix[, 7])
ksr_nomicro <- get_summary(m4.fix[, 2] + m4.fix[, 8])
cdv_ksr <- get_summary(m4.fix[, 2] + m4.fix[, 6])
cdv_cdv <- get_summary(m4.fix[, 2] + m4.fix[, 6] + m4.fix[, 7] + m4.fix[, 11])
cdv_nomicro <- get_summary(m4.fix[, 2] + m4.fix[, 6] + m4.fix[, 8] + m4.fix[, 12])

# Load predictions and set levels
m4_preds <- data.frame(
  treatment   = factor(c("KSR_KSR", "KSR_CDV", "KSR_nomicro", 
                         "CDV_KSR", "CDV_CDV", "CDV_nomicro"),
                       levels = c("KSR_KSR", "CDV_KSR", 
                                  "KSR_CDV", "CDV_CDV", 
                                  "KSR_nomicro", "CDV_nomicro")),
  gen_ID      = factor(c("KSR", "KSR", "KSR", "CDV", "CDV", "CDV"),
                       levels = c("KSR", "CDV")),
  microbe_ID  = factor(c("KSR", "CDV", "nomicro", "KSR", "CDV", "nomicro"),
                       levels = c("KSR", "CDV", "nomicro")),
  med_r       = c(ksr_ksr["med"], ksr_cdv["med"], ksr_nomicro["med"], 
                  cdv_ksr["med"], cdv_cdv["med"], cdv_nomicro["med"]),
  lci_r       = c(ksr_ksr["lci"], ksr_cdv["lci"], ksr_nomicro["lci"], 
                  cdv_ksr["lci"], cdv_cdv["lci"], cdv_nomicro["lci"]),
  uci_r       = c(ksr_ksr["uci"], ksr_cdv["uci"], ksr_nomicro["uci"], 
                  cdv_ksr["uci"], cdv_cdv["uci"], cdv_nomicro["uci"]))

# Figure S3B
p6 <- ggplot() +
  geom_errorbar(data = m4_preds,
                aes(x = treatment, y = med_r, col = microbe_ID, ymin = lci_r, ymax = uci_r),
                width = 0.5, size = 0.7) +
  geom_point(data = m4_preds,
             aes(x = treatment, y = med_r, col = microbe_ID, pch = gen_ID),
             size = 3) +
  scale_color_manual(values = c("CDV" = "#A1B1C8FF",
                                "KSR" = "#E8C4A2FF",
                                "nomicro" = "#44A57CFF")) +
  scale_shape_manual(values = c("CDV" = 1, "KSR" = 16)) +
  ylab("Growth rate (N/day)") +
  xlab("") +
  scale_x_discrete(labels = rep("", 6)) +
  theme_bw() +
  labs(tag = "B") +
  guides(color = "none") +
  theme(
    axis.text.x = element_text(size = 10),
    axis.text.y = element_text(size = 10),
    axis.title.x = element_text(size = 12),
    axis.title.y = element_text(size = 12),
    plot.tag = element_text(size = 18),
    panel.border = element_blank(),
    axis.line = element_line(colour = "black"),
    legend.position = "none",
    legend.background = element_blank(),
    panel.background = element_rect(color = NA),
    plot.margin = margin(10, 10, 10, 10)) +
  coord_cartesian(ylim = c(0.4, 0.9), clip = "off")
p6

# Add treatment labels
p6 <- p6 +
  annotate("text", x = 0.3, y = 0.29, label = "Plant:\nMicrobe:", hjust = 1, vjust = 0, size = 2.8) +
  annotate("text", x = 1.32, y = 0.29, label = "Home\nHome", hjust = 1, vjust = 0, size = 2.8) +
  annotate("text", x = 2.32, y = 0.29, label = "Away\nHome", hjust = 1, vjust = 0, size = 2.8) +
  annotate("text", x = 3.32, y = 0.29, label = "Home\nAway", hjust = 1, vjust = 0, size = 2.8) +
  annotate("text", x = 4.32, y = 0.29, label = "Away\nAway", hjust = 1, vjust = 0, size = 2.8) +
  annotate("text", x = 5.32, y = 0.29, label = "Home\nNone", hjust = 1, vjust = 0, size = 2.8) +
  annotate("text", x = 6.32, y = 0.29, label = "Away\nNone", hjust = 1, vjust = 0, size = 2.8)
p6

# Figure S3
p7 <- plot_grid(p5, p6)
p7


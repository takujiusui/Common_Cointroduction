#-------------------------------------------------------------------------------
# 4. Analysis of host performance by PCoA axes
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
library(MCMCglmm)

# Functions for HDPI intervals
HPDintervalupper <- function(x){return(HPDinterval(mcmc(x))[[2]])}
HPDintervallower <- function(x){return(HPDinterval(mcmc(x))[[1]])}


#-------------------------------------------------------------------------------
# Relationship between PCoA axes and host growth (Figure 4C & 4D)
#-------------------------------------------------------------------------------

# Load host-microbial data
df_host_microbe <- read.csv("./data/5_host_pcoa.csv")

# Log-shift transformation of PCoA1
summary(df_host_microbe$PCOA1) # min -0.08532
df_host_microbe$PCOA1_logshift <- log(df_host_microbe$PCOA1+0.09)
hist(df_host_microbe$PCOA1, breaks = 20)
hist(df_host_microbe$PCOA1_logshift, breaks = 20)
hist(df_host_microbe$PCOA2, breaks = 20)

# Check of growth rate estimates as estimated for each time interval
plot(df_host_microbe$r)

# Check potential outlier
out <- boxplot.stats(df_host_microbe$r)$out
out

# Exclude outlier
df_host_microbe[which(df_host_microbe$r > 2.7),]
df_host_microbe <- df_host_microbe[-which(df_host_microbe$r > 2.7),]

# Prep
df_host_microbe$platform_ID <- as.factor(df_host_microbe$platform_ID)
df_host_microbe$pair_ID <- as.factor(df_host_microbe$pair_ID)
df_host_microbe$sample_day <- as.factor(df_host_microbe$sample_day)
df_host_microbe$treatment <- as.factor(df_host_microbe$treatment)
str(df_host_microbe)

# Prior
prior <- list(R = list(V = 1, nu = 0.002), 
              G = list(G1 = list(V = 1, nu = 0.002),
                       G1 = list(V = 1, nu = 0.002),
                       G1 = list(V = 1, nu = 0.002),
                       G1 = list(V = 1, nu = 0.002)))

# Model
m1 <-MCMCglmm(r ~ PCOA1_logshift, random = ~pair_ID + platform_ID + sample_day + treatment, 
              family = "gaussian",
              data = df_host_microbe, nitt = 50000, burnin = 1000, thin = 10, prior = prior)
summary(m1)

m2 <-MCMCglmm(r ~ PCOA2, random = ~pair_ID + platform_ID + sample_day + treatment, 
              family = "gaussian", 
              data = df_host_microbe, nitt = 50000, burnin = 1000, thin = 10, prior = prior)
summary(m2)

# Extract coefficients
m1.fix <- m1$Sol
m2.fix <- m2$Sol

# Set pred values
dimpreds1 <- seq(from = min(df_host_microbe$PCOA1_logshift), 
                 to = max(df_host_microbe$PCOA1_logshift), 
                 length.out = 1000)
dimpreds2 <- seq(from = min(df_host_microbe$PCOA2), 
                 to = max(df_host_microbe$PCOA2), 
                 length.out = 1000)

# Grab preds for PCOA1
preds1 <- sapply(dimpreds1, function(D){mean(m1.fix[,1] + m1.fix[,2]*D)})
HPDIs1 <- sapply(dimpreds1, function(D){HPDinterval(m1.fix[,1] + m1.fix[,2]*D, prob = 0.95)})
m1preds <- data.frame(med_r = preds1, lci_r = HPDIs1[1,], uci_r = HPDIs1[2,], Dim1 = dimpreds1)

# Grab preds for PCOA2
preds2 <- sapply(dimpreds2, function(D){mean(m2.fix[,1] + m2.fix[,2]*D)})
HPDIs2 <- sapply(dimpreds2, function(D){HPDinterval(m2.fix[,1] + m2.fix[,2]*D, prob = 0.95)})
m2preds <- data.frame(med_r = preds2, lci_r = HPDIs2[1,], uci_r = HPDIs2[2,], Dim2 = dimpreds2)

# FIGURE 4C & 4D
p1 <- 
  ggplot() +
  geom_point(data = df_host_microbe, aes(x = PCOA1_logshift, y = r), size = 2, alpha = 0.5) +
  geom_line(data = m1preds, aes(x = Dim1, y = med_r), linewidth = 1) +
  geom_ribbon(data = m1preds, aes(ymin = lci_r, ymax = uci_r, x = Dim1), alpha = 0.2) +
  ylab("Host growth (N/day)") + 
  xlab("PCoA 1") +
  labs(tag = "C") +
  guides(color = "none") +
  scale_y_continuous(limit = c(-0.7, 3), breaks = seq(0, 3, 1), labels = label_number(accuracy = 0.1)) +
  scale_x_continuous(labels = label_number(accuracy = 0.1)) +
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
p1

p2 <- 
  ggplot() +
  geom_point(data = df_host_microbe, aes(x = PCOA2, y = r), size = 2, alpha = 0.5) +
  geom_line(data = m2preds, aes(x = Dim2, y = med_r), linewidth = 1) +
  geom_ribbon(data = m2preds, aes(ymin = lci_r, ymax = uci_r, x = Dim2), alpha = 0.2) +
  ylab("Host growth (N/day)") + 
  xlab("PCoA 2") +
  labs(tag = "D") +
  guides(color = "none") +
  scale_y_continuous(limit = c(-0.7, 3), breaks = seq(0, 3, 1), labels = label_number(accuracy = 0.1)) +
  scale_x_continuous(labels = label_number(accuracy = 0.1)) +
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
        plot.margin = margin(10, 10, 10, 10)) -> p2
p2

plot_grid(p1, p2)


#-------------------------------------------------------------------------------
# Difference in host growth by microbial community similarity over time (Fig S15)
#-------------------------------------------------------------------------------

# Load pairwise difference data
growth_diffs <- read.csv("./data/6_pairwise_growth_diffs.csv")

# Prior
prior <- list(R = list(V = 1, nu = 0.002))

# Model
m3 <- MCMCglmm(rdiff ~ wunifrac*sample_day,
               family = "gaussian", 
               data = growth_diffs, nitt = 50000, burnin = 1000, thin = 10, prior = prior)
summary(m3)

# Extract coefficients
m3.fix <- m3$Sol

# Set pred values
wunipreds <- seq(from = min(growth_diffs$wunifrac), 
                 to = max(growth_diffs$wunifrac), 
                 length.out = 1000)
sample_day_levels <- c(4, 9, 14)

# Grab preds
preds4 <- sapply(wunipreds, function(D){mean(m3.fix[,1] + # intercept
                                               m3.fix[,2]*D + # D effect
                                               m3.fix[,3]*sample_day_levels[1] + # on day
                                               m3.fix[,4]*D*sample_day_levels[1])}) # interaction
HPDIs4 <- sapply(wunipreds, function(D){HPDinterval(m3.fix[,1] + # intercept
                                                      m3.fix[,2]*D + # D effect
                                                      m3.fix[,3]*sample_day_levels[1] + # on day
                                                      m3.fix[,4]*D*sample_day_levels[1], prob = 0.95)})
preds9 <- sapply(wunipreds, function(D){mean(m3.fix[,1] + # intercept
                                               m3.fix[,2]*D + # D effect
                                               m3.fix[,3]*sample_day_levels[2] + # on day
                                               m3.fix[,4]*D*sample_day_levels[2])}) # interaction
HPDIs9 <- sapply(wunipreds, function(D){HPDinterval(m3.fix[,1] + # intercept
                                                      m3.fix[,2]*D + # D effect
                                                      m3.fix[,3]*sample_day_levels[2] + # on day
                                                      m3.fix[,4]*D*sample_day_levels[2], prob = 0.95)})
preds14 <- sapply(wunipreds, function(D){mean(m3.fix[,1] + # intercept
                                                m3.fix[,2]*D + # D effect
                                                m3.fix[,3]*sample_day_levels[3] + # on day
                                                m3.fix[,4]*D*sample_day_levels[3])}) # interaction
HPDIs14 <- sapply(wunipreds, function(D){HPDinterval(m3.fix[,1] + # intercept
                                                       m3.fix[,2]*D + # D effect
                                                       m3.fix[,3]*sample_day_levels[3] + # on day
                                                       m3.fix[,4]*D*sample_day_levels[3], prob = 0.95)})

# Bind preds to df
m3_preds4 <- data.frame(med_r = preds4,
                        lci_r = HPDIs4[1,],
                        uci_r = HPDIs4[2,],
                        Wunifrac = wunipreds,
                        sample_day = "4")
m3_preds9 <- data.frame(med_r = preds9,
                        lci_r = HPDIs9[1,],
                        uci_r = HPDIs9[2,],
                        Wunifrac = wunipreds,
                        sample_day = "9")
m3_preds14 <- data.frame(med_r = preds14,
                         lci_r = HPDIs14[1,],
                         uci_r = HPDIs14[2,],
                         Wunifrac = wunipreds,
                         sample_day = "14")
m3_preds <- rbind(m3_preds4, m3_preds9, m3_preds14)

# Re-level for plotting
m3_preds$sample_day <- fct_relevel(m3_preds$sample_day, c("4", "9", "14"))
growth_diffs$sample_day <- fct_relevel(as.factor(growth_diffs$sample_day), c("4", "9", "14"))

# Create facet labels
day_labels <- c("4"="Day 4", "9"="Day 9", "14"="Day 14")

# Figure S15
p3 <- 
  ggplot() +
  geom_point(data = growth_diffs, aes(x = wunifrac, y = rdiff, group = sample_day), 
             size = 2, alpha=0.4, color = "gray") +
  geom_line(data = m3_preds, aes(x = Wunifrac, y = med_r, group = sample_day)) +
  geom_ribbon(data = m3_preds, aes(ymin = lci_r, ymax = uci_r, x = Wunifrac, group = sample_day), 
              alpha = 0.6) +
  ylab("Difference in host growth \n(N/day)") + 
  xlab("UniFrac distance") +
  theme_bw() +
  labs(tag = "") +
  guides(color = "none") +
  #scale_y_continuous(limit = c(0, 2.8), breaks = seq(0, 2, 1), 
  #                   labels = number_format(accuracy = 0.1)) +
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
        plot.margin = margin(10, 10, 10, 10)) + 
  facet_grid(~sample_day, labeller = labeller(sample_days = day_labels))
p3

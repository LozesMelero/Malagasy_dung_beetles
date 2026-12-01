################################################################################
# Name: 2-Sotchastic_mapping.R
# Author: Frédéric Lozes-Méléro
# Contact: frederic.l.lozes-melero@helsinki.fi
# Aim: Script for Stochastic mapping for lemurs bodymass with Contsimmap 
################################################################################

library(ape)
library(phytools)
library(readxl)
library(plyr)
library(dplyr)
library(phangorn)
library(tidyverse)
library(geiger)

## Loading package from Martin & Weber (2026) ----------------------------------
install.packages("pak")
pak::pak("bstaggmartin/contsimmap")
library(contsimmap)

load("Data/Lemurs/Lemurs_data_cleaned.RData")


## BodyMass reconstruction of Lemurs -------------------------------------------
## Prepare body mass data ------------------------------------------------------
body_mass <- setNames(Lemurs_trait$`AdultBodyMass(g)`,
                      Lemurs_trait$Species)

## Match the spp order to the tree ---------------------------------------------
body_mass <- body_mass[Lemurs_tree$tip.label]

## Romoving NA species ---------------------------------------------------------
is.na(body_mass)
body_mass<- body_mass[!is.na(body_mass)]

## Removing tip with NA on the tree --------------------------------------------
tips_to_drop <- setdiff(Lemurs_tree$tip.label,names(body_mass))
Lemurs_tree <- drop.tip(Lemurs_tree,tips_to_drop)

## Verification ----------------------------------------------------------------
length(body_mass);Ntip(Lemurs_tree)
name.check(Lemurs_tree, body_mass)


## Brownian motion on Lemurs body mass -----------------------------------------
fitBM_raw <- fitContinuous(phy = Lemurs_tree,
                           dat = body_mass,
                           model = "BM")
fitBM_raw

## Brownian motion on log Lemurs body mass -------------------------------------
body_mass_log <- log(body_mass)
fitBM_log <- fitContinuous(phy = Lemurs_tree,
                           dat = body_mass_log,
                           model = "BM")
fitBM_log

sig2 <- fitBM_log$opt$sigsq #evolutionnary rate
Xo <- fitBM_log$opt$z0 #root state

## Stochastic character mapping of Lemurs body mass ----------------------------
Lemurs_contsimmap <- contsimmap::make.contsimmap(tree = Lemurs_tree,
                                                 trait.data = body_mass_log,
                                                 nsims = 1000,
                                                 res = 100,
                                                 Xsig2 = sig2,
                                                 verbose = TRUE)


nsims <- nsims <- sample(1:1000, 5)
plot(Lemurs_contsimmap, traits = "trait_1", sims = 1, Col.by = "simulation")

#matlines(ts, mean_logmass[, nsims], lty = 1, lwd = 3)   # une moyenne par simulation


## Trait through time: mean, median, sum (log & raw)----------------------------
tt_mean   <- summarize.times(Lemurs_contsimmap, traits = "trait_1",
                             res = 100, FUN = "mean")
tt_median <- summarize.times(Lemurs_contsimmap, traits = "trait_1",
                             res = 100, FUN = "median")
tt_sum    <- summarize.times(Lemurs_contsimmap, traits = "trait_1",
                             res = 100, FUN = "sum")
tt_mean_raw   <- summarize.times(Lemurs_contsimmap, traits = "trait_1",
                                 res = 100, FUN = function(x) mean(exp(x)))
tt_median_raw <- summarize.times(Lemurs_contsimmap, traits = "trait_1",
                                 res = 100, FUN = function(x) median(exp(x)))
tt_sum_raw    <- summarize.times(Lemurs_contsimmap, traits = "trait_1",
                                 res = 100, FUN = function(x) sum(exp(x)))

## Plotting function -----------------------------------------------------------
plot_tt <- function(tt, ylab, main) {
  
  ## Time points (time since the root) stored by summarize.times()
  time <- attr(tt, "ts")
  
  ## Plain matrix: time points x simulations
  m <- matrix(as.numeric(tt), nrow = nrow(tt), ncol = ncol(tt))
  
  ## Convert to "million years before present"
  time_bp <- max(time) - time
  
  ## Summary across simulations: 95% interval and average trajectory
  q   <- apply(m, 1, quantile, probs = c(0.025, 0.975), na.rm = TRUE)
  avg <- rowMeans(m, na.rm = TRUE)
  
  ## All simulated trajectories (transparent grey), root on the left
  matplot(time_bp, m, type = "l", lty = 1,
          col  = adjustcolor("grey50", 0.05),
          xlim = c(max(time_bp), 0),
          xlab = "Million years before present",
          ylab = ylab, main = main)
  
  ## 95% interval (dashed) and mean across simulations (solid)
  lines(time_bp, q[1, ], lty = 2, lwd = 2, col = "firebrick")
  lines(time_bp, q[2, ], lty = 2, lwd = 2, col = "firebrick")
  lines(time_bp, avg,    lwd = 3, col = "firebrick")
}


plot_tt(tt_mean,   "Mean log(body mass)",   "Mean")
plot_tt(tt_median, "Median log(body mass)", "Median")
plot_tt(tt_sum,    "Sum of log(body mass)", "Sum")
plot_tt(tt_mean_raw,   "Mean body mass (g)",   "Mean")
plot_tt(tt_median_raw, "Median body mass (g)", "Median")
plot_tt(tt_sum_raw,    "Total body mass (g)",  "Sum")
par(mfrow = c(1, 1))























## 1. Moyenne du log de la masse corporelle à chaque pas de temps -------------
mean_logmass <- summarize.times(Lemurs_contsimmap,
                                traits = "trait_1",
                                res    = 100,
                                FUN    = "mean")

ts <- attr(mean_logmass, "ts")   # vecteur des temps
dim(mean_logmass)                # attendu : 101 x 1000

q <- apply(mean_logmass, 1, quantile,
           probs = c(0.025, 0.5, 0.975), na.rm = TRUE)

matplot(ts, mean_logmass, type = "l", lty = 1,
        col = adjustcolor("grey30", alpha.f = 0.05),
        xlab = "Time", ylab = "Mean of log(Lemurs body mass)")
lines(ts, q[2, ], lwd = 3, col = "red")             # médiane
lines(ts, q[1, ], lwd = 2, col = "red", lty = 2)    # 2.5 %
lines(ts, q[3, ], lwd = 2, col = "red", lty = 2)    # 97.5 %


## 2. Même chose en échelle naturelle (moyenne arithmétique des masses) -------
mean_mass <- summarize.times(Lemurs_contsimmap,
                             traits = "trait_1",
                             res    = 100,
                             FUN    = function(x) mean(exp(x)))

q2 <- apply(mean_mass, 1, quantile,
            probs = c(0.025, 0.5, 0.975), na.rm = TRUE)

matplot(ts, mean_mass, type = "l", lty = 1,
        col = adjustcolor("grey30", alpha.f = 0.05),
        xlab = "Time", ylab = "Mean of lemurs body mass")
lines(ts, q2[2, ], lwd = 3, col = "red")
lines(ts, q2[1, ], lwd = 2, col = "red", lty = 2)
lines(ts, q2[3, ], lwd = 2, col = "red", lty = 2)


## Somme des masses corporelles à chaque pas de temps --------------------------
sum_mass <- summarize.times(Lemurs_contsimmap,
                            traits = "trait_1",
                            res    = 100,
                            FUN    = function(x) sum(exp(x)))

ts <- attr(sum_mass, "ts")   # vecteur des temps
#dim(sum_mass)                # attendu : 101 x 1000

## Médiane et intervalle à 95 % sur les 1000 simulations
q <- apply(sum_mass, 1, quantile,
           probs = c(0.025, 0.5, 0.975), na.rm = TRUE)

## Graphique
matplot(ts, sum_mass, type = "l", lty = 1,
        col = adjustcolor("grey30", alpha.f = 0.05),
        xlab = "Time", ylab = "Sum of Lemurs body mass")
lines(ts, q[2, ], lwd = 3, col = "red")             # médiane
lines(ts, q[1, ], lwd = 2, col = "red", lty = 2)    # 2.5 %
lines(ts, q[3, ], lwd = 2, col = "red", lty = 2)    # 97.5 %


## Nombre de lignées à chaque pas de temps -------------------------------------
n_lin <- summarize.times(Lemurs_contsimmap,
                         traits = "trait_1",
                         res    = 100,
                         FUN    = length)

ts    <- attr(n_lin, "ts")   # vecteur des temps
n_lin <- n_lin[, 1]          # toutes les simulations partagent le même arbre

## Graphique
plot(ts, n_lin, type = "s", lwd = 2,
     xlab = "Time", ylab = "Lineages")






library(phytools)
asr <- fastAnc(Lemurs_tree, body_mass_log, CI = TRUE)
asr$ace[1]       # estimation de la root (nœud Ntip + 1)
asr$CI95[1, ]    # son IC à 95 %























library(phytools)   # pour Ntip()
library(contsimmap)

# 1. Copie de l'arbre avec des étiquettes de nœuds explicites (= indices)
tree_cs <- Lemurs_tree
tree_cs$node.label <- as.character(seq(Ntip(tree_cs) + 1, length.out = tree_cs$Nnode))

# 2. Valeur de la root à imposer (ML sous BM, = ASR de la root)
z0      <- fitBM_log$opt$z0
root_id <- as.character(Ntip(tree_cs) + 1)

# 3. On ajoute la root comme "observation" aux données des tips
dat_root <- c(body_mass_log, setNames(z0, root_id))

# 4. Simulations conditionnées sur les tips ET la root
Lemurs_contsimmap_root <- make.contsimmap(tree = tree_cs,
                                          trait.data = dat_root,
                                          nsims = 1000,
                                          res = 100,
                                          Xsig2 = sig2,
                                          verbose = TRUE)

plot(Lemurs_contsimmap_root, sims = 1:5, Col.by = "simulation")
Lemurs_contsimmap <- Lemurs_contsimmap_root
## 1. Moyenne du log de la masse corporelle à chaque pas de temps -------------
mean_logmass <- summarize.times(Lemurs_contsimmap,
                                traits = "trait_1",
                                res    = 100,
                                FUN    = "mean")

ts <- attr(mean_logmass, "ts")   # vecteur des temps
dim(mean_logmass)                # attendu : 101 x 1000

q <- apply(mean_logmass, 1, quantile,
           probs = c(0.025, 0.5, 0.975), na.rm = TRUE)

matplot(ts, mean_logmass, type = "l", lty = 1,
        col = adjustcolor("grey30", alpha.f = 0.05),
        xlab = "Time", ylab = "Mean of log(Lemurs body mass)")
lines(ts, q[2, ], lwd = 3, col = "red")             # médiane
lines(ts, q[1, ], lwd = 2, col = "red", lty = 2)    # 2.5 %
lines(ts, q[3, ], lwd = 2, col = "red", lty = 2)    # 97.5 %


## 2. Même chose en échelle naturelle (moyenne arithmétique des masses) -------
mean_mass <- summarize.times(Lemurs_contsimmap,
                             traits = "trait_1",
                             res    = 100,
                             FUN    = function(x) mean(exp(x)))

q2 <- apply(mean_mass, 1, quantile,
            probs = c(0.025, 0.5, 0.975), na.rm = TRUE)

matplot(ts, mean_mass, type = "l", lty = 1,
        col = adjustcolor("grey30", alpha.f = 0.05),
        xlab = "Time", ylab = "Mean of lemurs body mass")
lines(ts, q2[2, ], lwd = 3, col = "red")
lines(ts, q2[1, ], lwd = 2, col = "red", lty = 2)
lines(ts, q2[3, ], lwd = 2, col = "red", lty = 2)


## Somme des masses corporelles à chaque pas de temps --------------------------
sum_mass <- summarize.times(Lemurs_contsimmap,
                            traits = "trait_1",
                            res    = 100,
                            FUN    = function(x) sum(exp(x)))

ts <- attr(sum_mass, "ts")   # vecteur des temps
#dim(sum_mass)                # attendu : 101 x 1000

## Médiane et intervalle à 95 % sur les 1000 simulations
q <- apply(sum_mass, 1, quantile,
           probs = c(0.025, 0.5, 0.975), na.rm = TRUE)

## Graphique
matplot(ts, sum_mass, type = "l", lty = 1,
        col = adjustcolor("grey30", alpha.f = 0.05),
        xlab = "Time", ylab = "Sum of Lemurs body mass")
lines(ts, q[2, ], lwd = 3, col = "red")             # médiane
lines(ts, q[1, ], lwd = 2, col = "red", lty = 2)    # 2.5 %
lines(ts, q[3, ], lwd = 2, col = "red", lty = 2)    # 97.5 %


## Nombre de lignées à chaque pas de temps -------------------------------------
n_lin <- summarize.times(Lemurs_contsimmap,
                         traits = "trait_1",
                         res    = 100,
                         FUN    = length)

ts    <- attr(n_lin, "ts")   # vecteur des temps
n_lin <- n_lin[, 1]          # toutes les simulations partagent le même arbre

## Graphique
plot(ts, n_lin, type = "s", lwd = 2,
     xlab = "Time", ylab = "Lineages")
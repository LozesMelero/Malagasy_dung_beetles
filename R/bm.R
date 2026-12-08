## BM in r

library(phytools)
library(ape)
library(geiger)
library(coda)

load("Data/Lemurs/Lemurs_data_cleaned.RData")

## BodyMass reconstruction of Strep. -------------------------------------------
## Prepare body mass data ------------------------------------------------------
body_mass <- setNames(Strep_trait$`AdultBodyMass(g)`,
                      Strep_trait$Species)

## Match the spp order to the tree ---------------------------------------------
body_mass <- body_mass[tree$tip.label]

## Romoving NA species ---------------------------------------------------------
is.na(body_mass)
body_mass<- body_mass[!is.na(body_mass)]

## Verification ----------------------------------------------------------------
length(body_mass);Ntip(tree)
name.check(tree, body_mass)


## Brownian motion on Strep body mass ------------------------------------------
fitBM_raw <- fitContinuous(phy = tree,
                           dat = body_mass,
                           model = "BM")
fitBM_raw # evolutionary rate to important, log transformation

## Brownian motion on logarithmic Lemurs body mass -----------------------------
body_mass_log <- log(body_mass)
fitBM_log <- fitContinuous(phy = tree,
                           dat = body_mass_log,
                           model = "BM")
fitBM_log

x <- body_mass_log
plot(tree)
nodelabels()

# Bayesian inference
#load("Data/Lemurs/ASR.RData")
fit <- anc.Bayes(tree,
                 x,
                 ngen = 1.5e7,
                 control = list(sample = 3000))
fit

# Extract posterior samples
post <- fit$mcmc

plot(post[, "sig2"], type = "l")
abline(v = floor(nrow(post) * 0.2), col = "red")


# Remove 20% burn-in
post <- post[-seq_len(floor(nrow(post) * 0.2)), ]

#verification
ess_all <- effectiveSize(as.mcmc(post[, colnames(post) != "gen"]))
min(ess_all)
plot(post[, "sig2"], type = "l")

# Run this only if they are nodes under 200
bad <- as.numeric(names(ess_all)[ess_all < 200])
bad <- bad[!is.na(bad)]
plot(tree, cex = 0.5)
nodelabels(node = bad, bg = "red", cex = 0.6)


set.seed(1)
fit <- anc.Bayes(tree,
                 x,
                 ngen = 5e7,
                 control = list(sample = 10000))
fit



# Posterior of evolutionary rate
sigma2 <- post[, "sig2"]

# Posterior samples of ancestral states
nodes <- as.character(
  (Ntip(tree) + 1):(Ntip(tree) + tree$Nnode)
)

anc_samples <- post[, nodes, drop = FALSE]

# Posterior mean for each node
anc_means <- colMeans(anc_samples)

# 95% credible intervals
anc_CI <- apply(
  anc_samples, 2, quantile,
  probs = c(0.025, 0.975))
anc_CI

#--------- Bridge Sampling

sampleBMbridges <- function(tree, x, mcmc_sample, nseg = 50) {
  
  ntip <- ape::Ntip(tree)
  nnode <- tree$Nnode
  
  # Evolutionary rate from one MCMC sample
  sig2 <- as.numeric(mcmc_sample["sig2"])
  
  # Tip and ancestral states
  states <- numeric(ntip + nnode)
  
  states[seq_len(ntip)] <- x[tree$tip.label]
  
  nodes <- (ntip + 1):(ntip + nnode)
  
  states[nodes] <- as.numeric(
    mcmc_sample[as.character(nodes)])
  
  # Sample Brownian bridge on each branch
  bridges <- lapply(seq_len(nrow(tree$edge)), function(e) {
    
    parent <- tree$edge[e, 1]
    child  <- tree$edge[e, 2]
    T <- tree$edge.length[e]
    
    dt <- T / nseg
    t <- seq(0, T, length.out = nseg + 1)
    
    # Unconditional Brownian path
    W <- c(0, cumsum(
      rnorm(nseg, sd = sqrt(sig2 * dt))
    ))
    
    # Brownian bridge conditioned on endpoints
    values <- states[parent] +
      (t / T) * (states[child] - states[parent]) +
      W - (t / T) * W[nseg + 1]
    
    data.frame(
      edge = e,
      parent = parent,
      child = child,
      time = t,
      state = values
    )
    
  })
  
  do.call(rbind, bridges)
}

# Select one posterior sample
i <- 10

# Generate Brownian bridges
bridges <- sampleBMbridges(
  tree,
  x,
  mcmc_sample = post[i, ],
  nseg = 100
)

bridges

plotBMbridge <- function(tree, x, mcmc_sample, nseg = 100,
                         col = "blue", lwd = 1.5) {
  
  ntip <- ape::Ntip(tree)
  nnode <- tree$Nnode
  
  # Extract posterior parameters and ancestral states
  sig2 <- as.numeric(mcmc_sample["sig2"])
  
  states <- numeric(ntip + nnode)
  states[1:ntip] <- x[tree$tip.label]
  
  nodes <- (ntip + 1):(ntip + nnode)
  states[nodes] <- as.numeric(
    mcmc_sample[as.character(nodes)]
  )
  
  # Get tree coordinates
  plot(tree, type = "phylogram", show.tip.label = TRUE)
  pp <- get("last_plot.phylo", envir = .PlotPhyloEnv)
  
  # Start a new plot with trait values on Y-axis
  plot(
    NA,
    xlim = range(pp$xx),
    ylim = range(states) + c(-1, 1) * sqrt(sig2 * max(tree$edge.length)),
    xlab = "Evolutionary time",
    ylab = "Trait value",
    main = "Posterior Brownian motion trajectories"
  )
  
  # Sample and draw a bridge on every branch
  for (e in seq_len(nrow(tree$edge))) {
    
    parent <- tree$edge[e, 1]
    child <- tree$edge[e, 2]
    T <- tree$edge.length[e]
    
    t <- seq(0, T, length.out = nseg + 1)
    dt <- T / nseg
    
    W <- c(0, cumsum(
      rnorm(nseg, sd = sqrt(sig2 * dt))
    ))
    
    bridge <- states[parent] +
      (t / T) * (states[child] - states[parent]) +
      W - (t / T) * W[nseg + 1]
    
    # Absolute time along tree
    time <- pp$xx[parent] + t
    
    lines(time, bridge, col = col, lwd = lwd)
    
  }
  
  # Show observed tip values
  tip_depths <- pp$xx[1:ntip]
  
  points(
    tip_depths,
    states[1:ntip],
    pch = 19,
    col = "red"
  )
}

# Randomly select one MCMC iteration
i <- sample(seq_len(nrow(post)), 1)

plotBMbridge(
  tree,
  x,
  mcmc_sample = post[i, ],
  nseg = 200)





## Mine below



# Trait reconstruit à un temps donné, pour UNE itération MCMC
trait_through_time <- function(tree, x, mcmc_sample, grid, nseg = 100) {
  
  depth <- node.depth.edgelength(tree)          # distance racine -> chaque noeud
  br <- sampleBMbridges(tree, x, mcmc_sample, nseg = nseg)
  br$abs_time <- depth[br$parent] + br$time     # temps absolu le long de l'arbre
  
  edges <- split(br, br$edge)
  
  out <- t(sapply(grid, function(g) {
    # valeur interpolée sur chaque branche traversant g
    vals <- sapply(edges, function(d) {
      if (g < min(d$abs_time) || g >= max(d$abs_time)) return(NA_real_)
      approx(d$abs_time, d$state, xout = g)$y
    })
    vals <- vals[!is.na(vals)]
    c(mean = mean(vals), median = median(vals),
      sum = sum(vals), n_lineages = length(vals))
  }))
  
  data.frame(time = grid, out)
}

# Grille de temps (on s'arrête juste avant la profondeur des tips)
grid <- seq(0, max(node.depth.edgelength(tree)) - 1e-6, length.out = 100)

# Sur 200 itérations de la posterior
idx <- sample(seq_len(nrow(post)), 200)
res_list <- lapply(idx, function(i)
  trait_through_time(tree, x, post[i, ], grid, nseg = 50))

# Résumé : moyenne posterior + IC 95 % pour chaque statistique
summarise_stat <- function(stat) {
  m <- sapply(res_list, function(r) r[[stat]])
  data.frame(time  = grid,
             est   = rowMeans(m),
             lower = apply(m, 1, quantile, 0.025),
             upper = apply(m, 1, quantile, 0.975))
}

res_mean   <- summarise_stat("mean")
res_median <- summarise_stat("median")
res_sum    <- summarise_stat("sum")

# Graphiques
plot_ttt <- function(d, ylab) {
  plot(d$time, d$est, type = "l", lwd = 2, ylim = range(d$lower, d$upper),
       xlab = "Time from root", ylab = ylab)
  polygon(c(d$time, rev(d$time)), c(d$lower, rev(d$upper)),
          col = adjustcolor("blue", 0.2), border = NA)
  lines(d$time, d$est, lwd = 2)
}

plot_ttt(res_mean,   "Mean (log body mass)")
plot_ttt(res_median, "Median (log body mass)")
plot_ttt(res_sum,    "Sum (log body mass)")

save(fit, file = "Data/Lemurs/ASR.RData")

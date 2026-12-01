stat_through_time <- function(tree, x, mcmc_sample, times) {
  ntip  <- Ntip(tree)
  nnode <- tree$Nnode
  sig2  <- as.numeric(mcmc_sample["sig2"])
  
  states <- numeric(ntip + nnode)
  states[1:ntip] <- x[tree$tip.label]
  nodes <- (ntip + 1):(ntip + nnode)
  states[nodes] <- as.numeric(mcmc_sample[as.character(nodes)])
  
  depth <- node.depth.edgelength(tree)      # temps depuis la racine
  t_par <- depth[tree$edge[, 1]]
  t_chi <- depth[tree$edge[, 2]]
  z_par <- states[tree$edge[, 1]]
  z_chi <- states[tree$edge[, 2]]
  Tlen  <- tree$edge.length
  
  res <- t(sapply(times, function(tt) {
    idx <- which(t_par <= tt & t_chi > tt)  # branches qui traversent tt
    s   <- tt - t_par[idx]
    Tb  <- Tlen[idx]
    mu  <- z_par[idx] + (s / Tb) * (z_chi[idx] - z_par[idx])
    v   <- sig2 * s * (Tb - s) / Tb
    z   <- rnorm(length(idx), mu, sqrt(v))  # valeurs en log
    m   <- exp(z)                           # masse brute (g)
    c(n = length(idx),
      mean_log = mean(z), sd_log = sd(z),
      log_sum  = log(sum(exp(z))))   # log de la masse totale
  }))
  cbind(time = times, res)
}

# Grille de temps (on évite exactement la profondeur max)
times <- seq(0, max(node.depth.edgelength(tree)) * 0.999, length.out = 100)

# Boucle sur des échantillons du posterior
nsim <- 500
idx_sim <- sample(seq_len(nrow(post)), nsim)
sims <- lapply(idx_sim, function(i)
  stat_through_time(tree, x, post[i, ], times))

# Tableau [temps x stat x simulation]
arr <- simplify2array(sims)

# Résumé : médiane + IC 95 % pour une statistique donnée
summ <- function(stat) {
  m <- arr[, stat, ]
  t(apply(m, 1, quantile, probs = c(0.025, 0.5, 0.975)))
}

# Profondeur totale de l'arbre (arbre ultramétrique)
tree_depth <- max(node.depth.edgelength(tree))

# Temps avant le présent (la racine = valeur max, le présent = 0)
tbp <- tree_depth - times

plot_tt <- function(stat, ylab = stat) {
  q <- summ(stat)
  plot(tbp, q[, 2], type = "n",
       xlim = c(max(tbp), 0),                 # inversion : 0 à droite
       ylim = range(q, na.rm = TRUE),
       xlab = "Temps avant le présent (Ma)",
       ylab = ylab)
  polygon(c(tbp, rev(tbp)), c(q[, 1], rev(q[, 3])),
          col = adjustcolor("blue", 0.2), border = NA)
  lines(tbp, q[, 2], col = "blue", lwd = 2)
}

par(mfrow = c(2, 2))
plot_tt("mean_log", "Moyenne de ln(masse)")
plot_tt("sd_log",   "SD de ln(masse)")
plot_tt("log_sum",  "ln(masse totale)")
plot_tt("n",        "Nombre de lignées")

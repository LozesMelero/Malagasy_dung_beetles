# 1. Définir les lémuriens (tout sauf l'outgroup) --------------------------
# Option A : lister les lorisiformes
outgroup_tips <- extract.clade(tree, node = 131)$tip.label

outgroup_tips <- intersect(outgroup_tips, tree$tip.label)
lemur_tips    <- setdiff(tree$tip.label, outgroup_tips)

# 2. Nœud MRCA des lémuriens (Daubentonia incluse) -------------------------
lemur_root <- getMRCA(tree, lemur_tips)
is.monophyletic(tree, lemur_tips)   # doit renvoyer TRUE (sinon il y a un souci)

# 3. Branches à conserver : celles dont le parent est le MRCA ou un descendant
lemur_nodes <- c(lemur_root, phytools::getDescendants(tree, lemur_root))
keep_edge   <- tree$edge[, 1] %in% lemur_nodes

depth      <- node.depth.edgelength(tree)
tree_depth <- max(depth)
t_start    <- depth[lemur_root]     # nouvelle "racine" du graphique







# 4. Fonction modifiée : on ne garde que les branches lémuriennes ----------
stat_through_time <- function(tree, x, mcmc_sample, times, keep_edge) {
  ntip  <- Ntip(tree)
  nnode <- tree$Nnode
  sig2  <- as.numeric(mcmc_sample["sig2"])
  
  states <- numeric(ntip + nnode)
  states[1:ntip] <- x[tree$tip.label]
  nodes <- (ntip + 1):(ntip + nnode)
  states[nodes] <- as.numeric(mcmc_sample[as.character(nodes)])
  
  depth <- node.depth.edgelength(tree)
  t_par <- depth[tree$edge[, 1]][keep_edge]
  t_chi <- depth[tree$edge[, 2]][keep_edge]
  z_par <- states[tree$edge[, 1]][keep_edge]
  z_chi <- states[tree$edge[, 2]][keep_edge]
  Tlen  <- tree$edge.length[keep_edge]
  
  res <- t(sapply(times, function(tt) {
    idx <- which(t_par <= tt & t_chi > tt)
    s   <- tt - t_par[idx]
    Tb  <- Tlen[idx]
    mu  <- z_par[idx] + (s / Tb) * (z_chi[idx] - z_par[idx])
    v   <- sig2 * s * (Tb - s) / Tb
    z   <- rnorm(length(idx), mu, sqrt(v))
    c(n = length(idx),
      mean_log = mean(z), sd_log = sd(z),
      log_sum  = log(sum(exp(z))))
  }))
  cbind(time = times, res)
}

# 5. Grille de temps : du MRCA lémuriens jusqu'au présent -------------------
times <- seq(t_start, tree_depth * 0.999, length.out = 100)

nsim    <- 500
idx_sim <- sample(seq_len(nrow(post)), nsim)
sims <- lapply(idx_sim, function(i)
  stat_through_time(tree, x, post[i, ], times, keep_edge))
arr <- simplify2array(sims)

# 6. Tracé (inchangé, tbp est recalculé avec la nouvelle grille) ------------
tbp <- tree_depth - times

summ <- function(stat) {
  t(apply(arr[, stat, ], 1, quantile, probs = c(0.025, 0.5, 0.975), na.rm = TRUE))
}

plot_tt <- function(stat, ylab = stat) {
  q <- summ(stat)
  plot(tbp, q[, 2], type = "n",
       xlim = c(max(tbp), 0),
       ylim = range(q, na.rm = TRUE),
       xlab = "Time (Ma)", ylab = ylab)
  polygon(c(tbp, rev(tbp)), c(q[, 1], rev(q[, 3])),
          col = adjustcolor("blue", 0.2), border = NA)
  lines(tbp, q[, 2], col = "blue", lwd = 2)
}

par(mfrow = c(2, 2))
plot_tt("mean_log", "log(mean)")
plot_tt("sd_log",   "log(SD)")
plot_tt("log_sum",  "log(total mass)")
plot_tt("n",        "N Lineages")

###############################################################
### fit_dispersion_check.R
### Local unit check of fit_dispersion(): the weighted method of moments of Appendix C recovers phi without systematic bias under
### uneven exposures, its library split correction recovers the gene's phi when the offsets carry a binomial split error, a converged estimate is a fixed point of the Appendix C update
### and sparse counts return a recorded convergence status, and the NB wrapper .fit_one() keeps its c(mu, disp, alpha) output. The cluster-mean fit
### (fit_dispersion(cluster = ), cluster_phi_table()) reduces to the plain fit for one cluster, recovers phi under cluster means, drops clusters without counts
### and carries the split correction; var_ratio_gene() lies between 1 and the offset cap.
### Needs   : R/functions.R. Writes nothing; stops with an error when a check fails.
###############################################################
suppressWarnings(suppressMessages(source("R/functions.R")))
set.seed(11)

## bias: mean of the corrected phi over replicates, for a few (n, mu, phi) with lognormal exposures
GRID <- data.frame(n = c(100, 300, 40), mu = c(1, 2, 10), phi = c(0.5, 0.2, 0.3))
for (i in seq_len(nrow(GRID))) {
  est <- replicate(300, { e <- rlnorm(GRID$n[i], 0, 0.4); y <- rnbinom(GRID$n[i], mu = GRID$mu[i] * e, size = 1 / GRID$phi[i])
                          fit_dispersion(y, e, 0, "weighted")[["disp"]] })
  stopifnot(!anyNA(est), abs(mean(est) / GRID$phi[i] - 1) < 0.1)
}

## library split correction: each cell's allele offset is its observed Sc library L_Hc ~ Binomial(L_H, 1/2) over D, so it misses the true offset L_H / (2 D) by a
## relative error with the split variance eta = 1 / L_H (split_eta()); small libraries make eta large against phi. The corrected estimate recovers phi and the
## uncorrected one (eta = 0) is biased upward.
phi <- 0.3; n <- 300
est <- t(replicate(300, { L <- rpois(n, 40) + 10; Lc <- pmin(pmax(rbinom(n, L, 0.5), 1), L - 1); O <- Lc / 25
                          y <- rpois(n, 3 * L / 50 * rgamma(n, 1 / phi, 1 / phi)); et <- split_eta(Lc / L, L)$Hc
                          c(fit_dispersion(y, O, et, "weighted")[["disp"]], fit_dispersion(y, O, 0, "weighted")[["disp"]]) }))
stopifnot(abs(mean(est[, 1]) / phi - 1) < 0.1, mean(est[, 2]) / phi - 1 > abs(mean(est[, 1]) / phi - 1))

## a converged estimate is a fixed point of the Appendix C update: weights 1 / (1 + phi M)^2 at the estimate, phi-check, then
## (1 + 1 / sum(y)) phi-check / (1 - h phi-check)
e <- rlnorm(400, 0, 0.6); y <- rnbinom(400, mu = 2 * e, size = 1 / 0.4); f <- fit_dispersion(y, e, 0, "weighted")
p <- e / sum(e); M <- sum(y) * p; A <- M * (1 - p); B <- M^2 * (1 - 2 * p) + p^2 * sum(M^2); h <- sum(p^2); w <- 1 / (1 + f[["disp"]] * M)^2
chk <- sum(w * ((y - M)^2 - A)) / sum(w * B)
stopifnot(f[["converged"]] == 1, abs((1 + 1 / sum(y)) * chk / (1 - h * chk) - f[["disp"]]) < 1e-6 * (1 + f[["disp"]]))

## sparse counts: a finite estimate with its convergence status recorded
y <- c(rep(0, 43), rep(1, 5), 2, 3); e <- rep(1, 50)
f <- fit_dispersion(y, e, 0, "weighted")
stopifnot(f[["converged"]] %in% c(0, 1), is.finite(f[["disp"]]))

## no excess dispersion: the boundary is reported as a valid fit with the signed estimate kept
f <- fit_dispersion(rpois(200, 5), rep(1, 200), 0, "weighted")
stopifnot(f[["boundary"]] == 1 || f[["disp"]] > 0, is.finite(f[["disp_raw"]]))

## the NB wrapper keeps its three named outputs
stopifnot(identical(names(.fit_one(rnbinom(50, mu = 3, size = 2), rep(1, 50))), c("mu", "disp", "alpha")))

## the matrix fitter: a cell with no exposure is left out together with its split variance, and each method gives the per-gene fit_dispersion() values
mat <- rbind(g1 = rnbinom(80, mu = 3, size = 2), g2 = rnbinom(80, mu = 1, size = 5)); e <- rlnorm(80, 0, 0.3); e[5] <- 0; et <- runif(80, 0, 0.01)
for (m in c("NB", "weighted")) {
  fm <- fit_counts_offset(mat, e, eta = et, method = m)
  stopifnot(all(is.finite(fm$DISP)), isTRUE(all.equal(fm$DISP, unname(sapply(1:2, function(i) fit_dispersion(mat[i, ], e, et, m)[["disp"]])))),
            all(c("BOUNDARY", "CONVERGED", "DISP_APP", "HIT_RANGE") %in% names(fm)))
}
## the per-cell information above its grid (expected counts beyond 1e3) is the exact sum, not the grid edge scaled by M^2
stopifnot(abs(nb_cell_info(1e4, 0.05) / .nb_info_exact(1e4, 0.05) - 1) < 1e-12, abs(nb_cell_info(50, 0.05) / .nb_info_exact(50, 0.05) - 1) < 0.01)
## the split bias is the term the NB fit subtracts
ee <- rlnorm(300, 0, 0.3); y <- rnbinom(300, mu = 4 * ee, size = 3); ets <- runif(300, 0, 0.02)
f <- fit_dispersion(y, ee, ets, "NB"); M <- f[["mu"]] * ee
stopifnot(abs(f[["split_bias"]] - split_bias(M, f[["disp_app"]], ets)) < 1e-12)
## ---- cluster means with one shared dispersion (fit_dispersion(cluster = ), cluster_phi_table(), Section 7.5) ----
## one cluster is the intercept-only design, so the fit is the plain fit; the indicator design of .cr_loglik() gives the intercept-only adjustment for one column
f1 <- fit_dispersion(y, ee, ets, "NB", cluster = rep("a", 300))
stopifnot(identical(f1[names(f)], f), f1[["n_clusters"]] == 1)
mm <- f[["mu"]] * ee
stopifnot(all(abs(vapply(c(0, 0.01, 0.3, 2), function(p) .cr_loglik(y, mm, matrix(1, 300, 1))(p) - .cr_loglik(y, mm)(p), numeric(1))) < 1e-8))
## a known phi with cluster means 1, 4 and 10 times a base rate: the clustered fit recovers phi, the plain fit absorbs the cluster differences, and the share
## follows phi = (1 + Var c)(1 + phi_clust) - 1 for the relative cluster level c
cl3 <- rep(c("a", "b", "c"), c(800, 700, 500)); lev <- c(a = 1, b = 4, c = 10)[cl3]
rec <- t(replicate(60, { e3 <- rlnorm(2000, 0, 0.3); y3 <- rnbinom(2000, mu = 0.5 * lev * e3, size = 1 / 0.3)
  c(clust = fit_dispersion(y3, e3, 0, "NB", cluster = cl3)[["disp"]], plain = fit_dispersion(y3, e3, 0, "NB")[["disp"]]) }))
stopifnot(abs(mean(rec[, "clust"]) / 0.3 - 1) < 0.03, all(rec[, "plain"] > 2 * rec[, "clust"]))
## a cluster with no counts carries no information on phi: its cells leave the fit, which equals the fit without them
y4 <- c(rnbinom(400, mu = 3, size = 2), rep(0, 100)); e4 <- rlnorm(500, 0, 0.3); c4 <- rep(c("a", "z"), c(400, 100)); c4[1:150] <- "b"
fa <- fit_dispersion(y4, e4, 0, "NB", cluster = c4); fb <- fit_dispersion(y4[1:400], e4[1:400], 0, "NB", cluster = c4[1:400])
stopifnot(fa[["n_clusters"]] == 2, isTRUE(all.equal(fa[c("disp", "disp_app")], fb[c("disp", "disp_app")])))
## Poisson counts with cluster means: phi_clust sits at the boundary in a share of fits and is near zero on average
pz <- replicate(200, { e5 <- rlnorm(600, 0, 0.3); fit_dispersion(rpois(600, 2 * c(a = 1, b = 3)[rep(c("a", "b"), 300)] * e5), e5, 0, "NB", cluster = rep(c("a", "b"), 300))[["disp"]] })
stopifnot(mean(pz == 0) > 0.3, mean(pz) < 0.01)
## the split correction of a clustered fit is the split bias at each cell's own cluster mean
c6 <- rep(c("a", "b"), 150); m6 <- c(a = 2, b = 6)[c6] * ee; y6 <- rnbinom(300, mu = m6, size = 3)
f6 <- fit_dispersion(y6, ee, ets, "NB", cluster = c6); M6 <- (tapply(y6, c6, sum) / tapply(ee, c6, sum))[c6] * ee
stopifnot(f6[["split_bias"]] > 0, abs(f6[["split_bias"]] - split_bias(unname(M6), f6[["disp_app"]], ets)) < 1e-12,
          inherits(try(fit_dispersion(y6, ee, 0, "weighted", cluster = c6), silent = TRUE), "try-error"))
## cluster_phi_table(): the two fits per gene and the share 1 - phi_clust / phi
mat6 <- rbind(g1 = y6, g2 = rnbinom(300, mu = 3 * ee, size = 4)); ct <- cluster_phi_table(mat6, ee, c6, ets)
stopifnot(identical(ct$gene, c("g1", "g2")), abs(ct$phi[1] - fit_dispersion(y6, ee, ets)[["disp"]]) < 1e-12, abs(ct$phi_clust[1] - f6[["disp"]]) < 1e-12,
          isTRUE(all.equal(ct$share, ifelse(ct$phi > 0, 1 - ct$phi_clust / ct$phi, NA_real_))), ct$share[1] > ct$share[2])

## ---- the cost of the ratio mean (var_ratio_gene(), Methods: Estimating mu) ----
## the ratio lies between 1 and the cap 1 + CV^2(O); it is 1 at phi = 0 and with equal offsets; its numerator is the variance of the ratio mean
e7 <- rlnorm(200, 0, 0.7); cap <- 1 + mean((e7 - mean(e7))^2) / mean(e7)^2
fit7 <- data.frame(MU = c(0.5, 4, 2, 0), DISP = c(0.3, 1, 0, 0.2), row.names = paste0("g", 1:4))
r7 <- vapply(rownames(fit7), var_ratio_gene, numeric(1), expo = e7, fit = fit7)
stopifnot(all(r7[1:2] > 1 & r7[1:2] < cap), r7[["g2"]] > r7[["g1"]], abs(r7[["g3"]] - 1) < 1e-12, is.na(r7[["g4"]]),
          abs(var_ratio_gene("g2", rep(1.3, 200), fit7) - 1) < 1e-12, abs(cap - 200 * sum(e7^2) / sum(e7)^2) < 1e-12)
v7 <- var(replicate(4000, sum(rnbinom(200, mu = 4 * e7, size = 1)) / sum(e7)))
stopifnot(abs(v7 / (sum(4 * e7 * (1 + 4 * e7)) / sum(e7)^2) - 1) < 0.1)
cat("fit_dispersion checks passed\n")

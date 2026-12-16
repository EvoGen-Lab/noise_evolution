###############################################################
### fit_dispersion_check.R
### Local unit check of fit_dispersion(): the weighted method of moments of Appendix C recovers phi without systematic bias under
### uneven exposures, its library split correction recovers the gene's phi when the offsets carry a binomial split error, a converged estimate is a fixed point of the Appendix C update
### and sparse counts return a recorded convergence status, and the NB wrapper .fit_one() keeps its c(mu, disp, alpha) output.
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
cat("fit_dispersion checks passed\n")

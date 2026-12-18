###############################################################
### cox_reid_check.R
### Local unit checks of the Cox-Reid adjusted dispersion fit (.fit_one(), fit_dispersion()): the adjusted slope at zero matches its closed form and the
### boundary it sets, the fit recovers phi and flags a maximum at the end of the search range, and the NB estimate needs no truncation (disp_raw = disp). Also
### checks the matrix fitter on one core and on a PSOCK cluster. The
### likelihood bounds of the artefact tests (dispersion_bound_stats()) are checked at the start of analysis/checks/artefact_tests.R.
### Needs   : R/functions.R. Writes nothing; stops with an error when a check fails.
###############################################################
suppressWarnings(suppressMessages(source("R/functions.R")))
set.seed(1)

## the adjusted slope at phi = 0+ equals one half of sum((y - m)^2) - sum(m) + sum(m^2) / sum(m), and reduces to the (N - 1) m rule at equal offsets
e <- rlnorm(200, 0, 0.5); y <- rnbinom(200, mu = 2 * e, size = 3); m <- sum(y) / sum(e) * e
ll <- .cr_loglik(y, m); h <- 1e-4
slope_num <- (4 * ll(h) - ll(2 * h) - 3 * ll(0)) / (2 * h)
slope_cf  <- 0.5 * (sum((y - m)^2) - sum(m) + sum(m^2) / sum(m))
stopifnot(abs(slope_num / slope_cf - 1) < 1e-3)
y2 <- rpois(100, 3); m2 <- rep(mean(y2), 100)
stopifnot(abs((sum((y2 - m2)^2) - sum(m2) + sum(m2^2) / sum(m2)) - (sum((y2 - m2)^2) - 99 * mean(y2))) < 1e-8)
## the boundary set by comparing the interior maximum with the adjusted likelihood at zero matches the sign of the adjusted slope at zero
stopifnot(fit_dispersion(y2, rep(1, 100))[["boundary"]] == as.numeric(sum((y2 - m2)^2) <= 99 * mean(y2)))

## the fit recovers phi, its maximum matches a grid search, and a maximum at the end of the range is flagged
n <- 300; e <- rlnorm(n, 0, 0.5)
est <- replicate(300, fit_dispersion(rnbinom(n, mu = 2 * e, size = 1 / 0.3), e)[["disp"]])
stopifnot(abs(mean(est) / 0.3 - 1) < 0.05)
y <- rnbinom(n, mu = 3 * e, size = 1 / 0.2); llg <- .cr_loglik(y, sum(y) / sum(e) * e); grid <- exp(seq(-8, 3, length.out = 4000))
stopifnot(abs(fit_dispersion(y, e)[["disp"]] / grid[which.max(vapply(grid, llg, numeric(1)))] - 1) < 0.02)
stopifnot(fit_dispersion(rnbinom(n, mu = 5 * e, size = 1e-3), e)[["hit_range"]] == 1, fit_dispersion(y, e)[["hit_range"]] == 0)

## the NB search runs over phi >= 0, so the estimate before truncation is the estimate, at the boundary as in the interior
f1 <- fit_dispersion(y, e); f0 <- fit_dispersion(rpois(n, 3 * e), e)
stopifnot(f1[["disp_raw"]] == f1[["disp"]], f0[["disp_raw"]] == f0[["disp"]], !any(c("disp_app", "split_bias") %in% names(f1)))

## the matrix fitter agrees on one core and on a PSOCK cluster
mat <- t(sapply(1:12, function(i) rnbinom(n, mu = (0.5 + i / 3) * e, size = 1 / (0.05 * i))))
rownames(mat) <- paste0("g", 1:12)
f1 <- fit_counts_offset(mat, e)
cl <- parallel::makeCluster(2)
f2 <- fit_counts_offset(mat, e, cl = cl); parallel::stopCluster(cl)
stopifnot(isTRUE(all.equal(f1, f2)), "HIT_RANGE" %in% names(f1), !"DISP_APP" %in% names(f1), !any(grepl("CLASS|LRT|DISP_LOWER", names(f1))))
cat("Cox-Reid fit checks passed\n")

###############################################################
### state_cond_check.R
### Local checks of the state-conditioned layer (analysis.R Section 2.5, Methods Appendix E): the conditioned NB fit
### (fit_dispersion(z = )) reduces to the unconditioned fit for a constant covariate, its adjusted slope at zero matches the closed form, it recovers phi and the
### covariate's effect when expression follows a cell-state score, and it reaches the Poisson boundary at the expected rate; cond_contrasts_one() reproduces the
### unconditioned estimates of boot_contrasts_one() on the same draws, keeps its gate, leaves every contrast near unchanged when no state differs between groups,
### and, when a program occurs in one parent only, moves the trans and total dispersion contrasts towards zero with a change interval that excludes zero.
### Needs   : R/functions.R. Writes nothing; stops with an error when a check fails.
###############################################################
suppressWarnings(suppressMessages(source("R/functions.R")))
set.seed(21)

## ---- the conditioned fit ----
n <- 600; e <- rlnorm(n, 0, 0.5); z <- rnorm(n); y <- rnbinom(n, mu = 3 * e * exp(0.7 * z), size = 1 / 0.3)
## a constant covariate carries no information and gives the unconditioned fit
a <- fit_dispersion(y, e, 0.02, "NB", z = rep(1.5, n)); b <- fit_dispersion(y, e, 0.02, "NB")
stopifnot(isTRUE(all.equal(a[names(b)], b)), a[["beta1"]] == 0)
## the adjusted slope at phi = 0+ equals one half of sum((y - m)^2) - sum(m) + tr[(X' M X)^-1 X' M^2 X]
pl <- .pois_loglinear(y, e, z); ll <- .cr_loglik(y, pl$m, pl$X); h <- 1e-5; X <- pl$X; m <- pl$m
slope_num <- (4 * ll(h) - ll(2 * h) - 3 * ll(0)) / (2 * h)
slope_cf  <- 0.5 * (sum((y - m)^2) - sum(m) + sum(diag(solve(crossprod(X, m * X), crossprod(X, m^2 * X)))))
stopifnot(abs(slope_num / slope_cf - 1) < 1e-3, pl$converged == 1, abs(sum(pl$m) - sum(y)) < 1e-6 * sum(y))
## an intercept-only design gives the adjustment of the ratio estimate
stopifnot(isTRUE(all.equal(.cr_loglik(y, 2 * e, matrix(1, n))(0.3), .cr_loglik(y, 2 * e)(0.3))))
## recovery: the conditioned phi and beta match the truth on average, the unconditioned phi carries the state's variance
est <- t(replicate(200, { z <- rnorm(n); y <- rnbinom(n, mu = 3 * e * exp(0.7 * z), size = 1 / 0.3)
                          c(fit_dispersion(y, e, 0, "NB", z = z)[c("disp", "beta1", "mu")], fit_dispersion(y, e)[["disp"]]) }))
stopifnot(abs(mean(est[, 1]) / 0.3 - 1) < 0.05, abs(mean(est[, 2]) - 0.7) < 0.02, abs(mean(est[, 3]) / 3 - 1) < 0.03, mean(est[, 4]) > 2 * 0.3)
## Poisson counts with a state effect sit at the boundary about half the time
bd <- mean(replicate(400, { z <- rnorm(n); fit_dispersion(rpois(n, 3 * e * exp(0.5 * z)), e, 0, "NB", z = z)[["disp"]] == 0 }))
stopifnot(bd > 0.4, bd < 0.6)
## the weighted estimator takes no covariate
stopifnot(inherits(try(fit_dispersion(y, e, 0, "weighted", z = z), silent = TRUE), "try-error"))

## ---- a design with every dataset: parents in one tube, hybrid cells with the four partitions, a program score per cell ----
## prog_pc is the share of Pc cells in the program (expression times J); Pe and the hybrid cells never enter it.
G <- 4; genes <- paste0("Y", seq_len(G)); nP <- 300; nH <- 400; J <- 20; B <- 60
libP1 <- rlnorm(nP, 8, 0.3); libP2 <- rlnorm(nP, 8, 0.3); libH <- round(rlnorm(nH, 8.3, 0.3)); shat <- pmin(pmax(rnorm(nH, 0.55, 0.03), 0.3), 0.8)
ref <- median(c(libP1, libP2)); mu <- runif(G, 1, 4); phi <- runif(G, 0.15, 0.4)
splits <- list(HYC = sort(sample(nH, nH / 2)), HYC.N = sort(sample(nH, nH / 2)), HYC.K = sort(sample(nH, nH / 2)), HYC.Z = sort(sample(nH, nH / 2)))
draws <- make_draws(c(MIX.SC = nP, MIX.SE = nP, HYB.COMB = nH), B, 3, splits)
## Each hybrid allele is offset by its own genome's library (the hybrid library times the cell's share) and carries the split variances of split_eta().
oH <- list(SC = libH * shat / ref, SE = libH * (1 - shat) / ref); etH <- split_eta(shat, libH); etH <- list(SC = etH$Hc, SE = etH$He)
ETAS <- list(MIX.SC = 0, MIX.SE = 0, HYB.SC = etH$SC, HYB.SE = etH$SE)
for (k in names(splits)) for (al in c("SC", "SE")) {
  suf <- sub("^HYC", "", k); cc <- splits[[k]]; tt <- setdiff(seq_len(nH), cc)
  ETAS[[paste0("HYC.", al, suf)]] <- etH[[al]][cc]; ETAS[[paste0("HYT.", al, suf)]] <- etH[[al]][tt]
}
designs <- list()
for (scen in c("none", "pc_only")) {
  inprog <- if (scen == "pc_only") runif(nP) < 0.06 else rep(FALSE, nP)
  fold <- ifelse(inprog, J, 1)
  P1 <- matrix(rnbinom(G * nP, mu = outer(mu, libP1 / ref * fold), size = 1 / phi), G, nP, dimnames = list(genes, paste0("pc", seq_len(nP))))
  P2 <- matrix(rnbinom(G * nP, mu = outer(mu * 1.3, libP2 / ref), size = 1 / phi), G, nP, dimnames = list(genes, paste0("pe", seq_len(nP))))
  HC <- matrix(rnbinom(G * nH, mu = outer(mu, oH$SC), size = 1 / phi), G, nH, dimnames = list(genes, paste0("h", seq_len(nH))))
  HE <- matrix(rnbinom(G * nH, mu = outer(mu * 1.3, oH$SE), size = 1 / phi), G, nH, dimnames = list(genes, paste0("h", seq_len(nH))))
  mats <- list(MIX.SC = P1, MIX.SE = P2, HYB.SC = HC, HYB.SE = HE)
  expos <- list(MIX.SC = libP1 / ref, MIX.SE = libP2 / ref, HYB.SC = oH$SC, HYB.SE = oH$SE)
  for (k in names(splits)) for (al in c("SC", "SE")) {
    suf <- sub("^HYC", "", k); cc <- splits[[k]]; tt <- setdiff(seq_len(nH), cc); src <- mats[[paste0("HYB.", al)]]
    mats[[paste0("HYC.", al, suf)]] <- src[, cc]; mats[[paste0("HYT.", al, suf)]] <- src[, tt]
    expos[[paste0("HYC.", al, suf)]] <- oH[[al]][cc]; expos[[paste0("HYT.", al, suf)]] <- oH[[al]][tt]
  }
  fits <- list()
  for (k in .CONTRAST.GROUPS) { f <- t(vapply(genes, function(g) fit_dispersion(mats[[k]][g, ], expos[[k]], ETAS[[k]], "NB")[c("mu", "disp")], numeric(2)))
                                fits[[k]] <- data.frame(MU = f[, "mu"], DISP = f[, "disp"], row.names = genes) }
  ## program module: 20 marker genes' summed count, raised J-fold in program cells
  state <- list(cells = list(Pc = list(total = setNames(rpois(nP, 60 * libP1 / ref * fold), colnames(P1)), lib = setNames(libP1 / ref, colnames(P1))),
                             Pe = list(total = setNames(rpois(nP, 60 * libP2 / ref), colnames(P2)), lib = setNames(libP2 / ref, colnames(P2))),
                             H  = list(total = setNames(rpois(nH, 120 * libH / ref), colnames(HC)), lib = setNames(libH / ref, colnames(HC)))),
                members = character(0), pseudo = 0.5)
  designs[[scen]] <- list(mats = mats, expos = expos, fits = fits, state = state)
}

## ---- cond_contrasts_one ----
d0 <- designs$none
cc0 <- do.call(rbind, lapply(genes, cond_contrasts_one, expos = d0$expos, mats = d0$mats, draws = draws, etas = ETAS, state = d0$state))
bc0 <- do.call(rbind, lapply(genes, boot_contrasts_one, expos = d0$expos, fits = d0$fits, mats = d0$mats, draws = draws, etas = ETAS))
## the unconditioned estimates of the layer are those of the main bootstrap
for (q in c("mean", "disp", "rdisp", "bsize", "kbal", "rbsize", "rkbal")) for (md in .OUT_MODES)
  stopifnot(isTRUE(all.equal(cc0[[paste0("c", q, "_", md, "_est")]] + cc0[[paste0("d", q, "_", md, "_est")]], bc0[[paste0(q, "_", md, "_est")]], tolerance = 1e-8)))
## no state difference: the change intervals of the log2 dispersion contrasts cover zero
cover <- unlist(lapply(.OUT_MODES, function(md) cc0[[paste0("ddisp_", md, "_lo")]] <= 0 & cc0[[paste0("ddisp_", md, "_hi")]] >= 0))
stopifnot(mean(cover) >= 0.9)
## the gate sets the undefined contrasts of both outputs to NA
gates <- matrix(TRUE, G, 6 * length(.OUT_MODES), dimnames = list(genes, as.vector(outer(c("mean", "raw", "log", "bsize", "rbsize", "kbal"), .OUT_MODES, paste, sep = "_"))))
gates[1, "log_trans"] <- FALSE
cg <- cond_contrasts_one(genes[1], d0$expos, d0$mats, draws, ETAS, d0$state, gates)
stopifnot(is.na(cg$cdisp_trans_est), is.na(cg$ddisp_trans_lo), is.na(cg$cbsize_trans_est) == FALSE, !is.na(cg$cdisp_cis_est))
## a gene in the program module never enters its own score
st_in <- d0$state; st_in$members <- genes[1]
s_out <- state_scores(genes[1], d0$mats, d0$state); s_in <- state_scores(genes[1], d0$mats, st_in)
## the scores are centred in each tube (the cis and trans cells of a partition together are all hybrid cells), and the two alleles of a cell share its score
stopifnot(!isTRUE(all.equal(s_out$MIX.SC, s_in$MIX.SC)), all(abs(vapply(s_in[c("MIX.SC", "MIX.SE")], median, numeric(1))) < 1e-12),
          abs(median(c(s_in$HYC.SC, s_in$HYT.SC))) < 1e-12, identical(s_in$HYC.SC, s_in$HYC.SE), identical(s_in$HYT.SC.N, s_in$HYT.SE.N))

## program in Pc only: the trans and total dispersion contrasts are inflated, and conditioning brings them back with a change interval that excludes zero
d1 <- designs$pc_only
cc1 <- do.call(rbind, lapply(genes, cond_contrasts_one, expos = d1$expos, mats = d1$mats, draws = draws, etas = ETAS, state = d1$state))
## An undefined paired change (a hybrid allele at phi = 0 in both fits of a replicate) counts as -Inf for the lower percentile, so with 60 draws a gene with two
## such replicates has no finite lower bound on the change; the check counts those genes with the ones whose bound excludes zero.
for (md in c("total", "trans")) {
  u <- cc1[[paste0("cdisp_", md, "_est")]] + cc1[[paste0("ddisp_", md, "_est")]]
  lo <- cc1[[paste0("ddisp_", md, "_lo")]]
  stopifnot(all(u > 1), median(abs(cc1[[paste0("cdisp_", md, "_est")]])) < median(u) / 3, mean(lo > 0) >= 0.5, mean(lo > 0 | lo == -Inf) >= 0.75,
            mean(cc1[[paste0("cdisp_", md, "_lo")]] <= 0 & cc1[[paste0("cdisp_", md, "_hi")]] >= 0) >= 0.75)
}
## cis shares the hybrid tube and stays unchanged
stopifnot(all(cc1$ddisp_cis_lo <= 0 & cc1$ddisp_cis_hi >= 0))
## the program's effect on the gene is recovered in Pc (log2 mean per log2 score: the gene and the module rise together)
stopifnot(all(abs(cc1$cslope_MIX.SC - 1) < 0.25))

## ---- flags for the figures ----
BCx <- data.frame(gene = 1:3, stateflag_disp_trans = c(TRUE, NA, FALSE), stateflag_disp_cis = c(FALSE, FALSE, TRUE))
stopifnot(identical(state_flag_vec(BCx, "disp", c("cis", "trans")), c(TRUE, FALSE, TRUE)), !any(state_flag_vec(BCx, "mean", "cis")))

## ---- Section 7 state scores and the pipeline's data checks ----
## module_z_matrix(): planted program cells score above 2.5 and the rest do not; a module without enough genes stops the call
set.seed(31)
nC <- 400; gm <- paste0("m", 1:60); lib <- rlnorm(nC, 8, 0.4); prog <- runif(nC) < 0.05
mu <- matrix(rgamma(60, 2, 1), 60, nC); mu[1:10, prog] <- mu[1:10, prog] * 20
cnt <- matrix(rpois(60 * nC, mu * lib / median(lib)), 60, nC, dimnames = list(gm, paste0("c", 1:nC)))
zz <- module_z_matrix(cnt, lib / median(lib), list(Program = gm[1:10], Other = gm[11:30]))
stopifnot(all(zz[prog, "Program"] > 2.5), mean(zz[!prog, "Program"] > 2.5) < 0.01, inherits(try(module_z_matrix(cnt, lib, list(A = c("x", "y"))), silent = TRUE), "try-error"))
## nb_dropout_aic(): NB counts do not favour a dropout term; counts with 15% added zeros do, and pi is recovered
e <- rlnorm(1500, 0, 0.5)
nb <- replicate(20, nb_dropout_aic(rnbinom(1500, mu = 1.5 * e, size = 3), e)[["dAIC"]])
zi <- t(replicate(20, { y <- rnbinom(1500, mu = 1.5 * e, size = 3); y[runif(1500) < 0.15] <- 0; nb_dropout_aic(y, e) }))
stopifnot(mean(nb > 2) <= 0.1, mean(zi[, "dAIC"] > 2) >= 0.9, abs(median(zi[, "pi"]) - 0.15) < 0.03)
## struct_coupling_row(): independent mean and dispersion contrasts give excess intervals that cover zero
Gs <- 800; tm <- rnorm(Gs); td <- rnorm(Gs, 0, 0.7)
BCs <- data.frame(gene = 1:Gs, mean_total_est = tm + rnorm(Gs, 0, 0.1), mean_total_se = 0.1, disp_total_est = td + rnorm(Gs, 0, 0.4), disp_total_se = 0.4, cor_total = 0)
sc <- struct_coupling_row("total", BCs, B = 200)
stopifnot(sc$disp_bsize_lo <= 0, sc$disp_bsize_hi >= 0, sc$mean_kbal_lo <= 0, sc$mean_kbal_hi >= 0)

## the fixed shared shift: the conditioned shifted contrasts move by -log2 Xi (log2 dispersion of the hybrid against the parents), cis log2 has no shifted column
cs <- cond_contrasts_one(genes[1], d0$expos, d0$mats, draws, ETAS, d0$state, shift = setNames(0.8, genes[1]))
stopifnot(abs(cs$cadisp_mid_est - (cs$cdisp_mid_est - 0.8)) < 1e-12, abs(cs$dadisp_mid_est - cs$ddisp_mid_est) < 1e-12, !"cadisp_cis_est" %in% names(cs),
          "cardisp_cis_est" %in% names(cs))
## a draw plan gives the same draws, hence the same output, as the list of draws drawn from it
cp <- cond_contrasts_one(genes[1], d0$expos, d0$mats, make_draw_plan(c(MIX.SC = nP, MIX.SE = nP, HYB.COMB = nH), B, 3, splits), ETAS, d0$state)
stopifnot(identical(cp, cc0[1, , drop = FALSE]))
cat("state-conditioned checks passed\n")

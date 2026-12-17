###############################################################
### contrast_functions_check.R
### Local checks of the contrast machinery (Methods: Contrasts, Tests of contrasts, Dominance, Shared shift) on small synthetic designs: the weighted contrasts
### and the per-genome hybrid (geometric means on the log2 scale, arithmetic on the raw scale; averages of the allele values for raw alpha, beta and kappa), the
### dominance and inheritance contrasts on the trans cells, the bootstrap sign test (sign_boot_p(): null side, ties, undefined replicates, p floor), a run of
### boot_contrasts_one() on 21 datasets with few draws (gate, p-values, the equality of the log2 and raw dispersion tests for total and cis, the moment flag,
### the resampling of make_draws(), the mean-dispersion error correlations on shared cells mdcor_*), the shared shift (boot_contrasts_one(shift = ): the log2 dominance contrasts move by -log2 Xi, -2 log2 Xi of kappa reversed, cis and
### trans log2 unchanged, raw hybrid values divided by Xi), the degree of dominance k and its distribution (.ratio_cdf()), the equivalence test
### (equiv_boot_p()), the cis minus trans contrast and the equivalence columns of boot_contrasts_one(margin = ), the staging rule (stage_unsettled()), the
### two-test classes with their equivalence splits (classify_two_test(), two_test_class()), for genes and for co-expression pairs (coexpr_two_test_class()),
### and the later stages of the pair bootstrap: a replicate on a subset of pairs (coexpr_pairs_one()) equals the full replicate (coexpr_bootstrap_one()) on the
### same draw, and the staging rule for pairs (coexpr_stage_unsettled()).
### Needs   : R/functions.R. Writes nothing; stops with an error when a check fails.
###############################################################
suppressWarnings(suppressMessages(source("R/functions.R")))
set.seed(11)

## ---- contrasts ----
## equal per-genome rates give zero mean contrasts: each allele is offset by its own genome's library, so its fitted rate is per genome with no rescaling
mu0 <- 3
gmu <- setNames(as.list(rep(mu0, length(.CONTRAST.GROUPS))), .CONTRAST.GROUPS)
for (md in .OUT_MODES) stopifnot(abs(.contrast_value(md, gmu)) < 1e-12)
## dispersion contrasts: geometric means on the log2 scale, arithmetic on the raw scale; mid, par and inh use the trans cells
ph <- list(MIX.SC = 0.2, MIX.SE = 0.4, HYT.SC = 0.1, HYT.SE = 0.3, HYC.SC = 0.25, HYC.SE = 0.5)
stopifnot(abs(.contrast_value("mid", ph) - (0.5 * log2(0.1 * 0.3) - 0.5 * log2(0.2 * 0.4))) < 1e-12,
          abs(.contrast_raw("mid", ph) - (0.5 * (0.1 + 0.3) - 0.5 * (0.2 + 0.4))) < 1e-12,
          abs(.contrast_value("par_se", ph) - (0.5 * log2(0.1 * 0.3) - log2(0.4))) < 1e-12,
          abs(.contrast_value("inh_c", ph) - log2(0.1 / 0.2)) < 1e-12, abs(.contrast_value("inh_e", ph) - log2(0.3 / 0.4)) < 1e-12,
          abs(.contrast_value("cis", ph) - log2(0.25 / 0.5)) < 1e-12)
## the identities of Derived comparisons on the log2 scale: par = dom -+ total / 2, inh = dom -+ trans / 2
v <- function(md) .contrast_value(md, ph)
stopifnot(abs(v("par_sc") - (v("mid") - v("total") / 2)) < 1e-12, abs(v("par_se") - (v("mid") + v("total") / 2)) < 1e-12,
          abs(v("inh_c") - (v("mid") - v("trans") / 2)) < 1e-12, abs(v("inh_e") - (v("mid") + v("trans") / 2)) < 1e-12)
stopifnot(.contrast_value("total", list(MIX.SC = 0, MIX.SE = 1)) == -Inf,
          is.na(.disp_contrasts("total", list(MIX.SC = 0, MIX.SE = 0))[["log"]]))
## no contrast uses the allele fits of all hybrid cells or the summed counts
stopifnot(!any(c("HYB.SC", "HYB.SE", "HYB.COMB") %in% unlist(.MODES)), all(unlist(.MODES) %in% .CONTRAST.GROUPS))

## ---- raw kinetic quantities: hybrid values are averages of the allele values, alpha and kappa infinite at phi = 0 ----
mu4 <- list(MIX.SC = 2, MIX.SE = 3, HYT.SC.N = 4, HYT.SE.N = 1, HYT.SC.Z = 4, HYT.SE.Z = 1, HYT.SC.K = 4, HYT.SE.K = 1)
ph4 <- list(MIX.SC = 0.2, MIX.SE = 0.4, HYT.SC.N = 0.1, HYT.SE.N = 0.3, HYT.SC.Z = 0.1, HYT.SE.Z = 0.3, HYT.SC.K = 0.1, HYT.SE.K = 0.3)
stopifnot(abs(.contrast_burst_raw("mid", mu4, ph4, "alpha") - (0.5 * (1 / 0.1 + 1 / 0.3) - 0.5 * (1 / 0.2 + 1 / 0.4))) < 1e-12,
          abs(.contrast_burst_raw("par_sc", mu4, ph4, "bsize") - (0.5 * (4 * 0.1 + 1 * 0.3) - 2 * 0.2)) < 1e-12,
          abs(.contrast_burst_raw("par_se", mu4, ph4, "kbal") - (0.5 * (1 / (4 * 0.1^2) + 1 / (1 * 0.3^2)) - 1 / (3 * 0.4^2))) < 1e-12,
          .contrast_burst_raw("total", mu4, list(MIX.SC = 0, MIX.SE = 0.4), "alpha") == Inf,
          .contrast_burst_raw("total", mu4, list(MIX.SC = 0.2, MIX.SE = 0), "kbal") == -Inf,
          is.nan(.contrast_burst_raw("total", mu4, list(MIX.SC = 0, MIX.SE = 0), "alpha")),
          .contrast_burst_raw("total", mu4, list(MIX.SC = 0, MIX.SE = 0.4), "bsize") == -3 * 0.4)

## ---- the bootstrap sign test ----
x <- c(-1, 0, NaN, NA, 2, 3, Inf, -Inf, 0.5, 1)
stopifnot(sign_boot_p(x, 1) == min(1, 2 * (1 + 5) / 11), sign_boot_p(x, -1) == min(1, 2 * (1 + 8) / 11), sign_boot_p(x, 0) == 1,
          sign_boot_p(rep(1, 999), 1) == 2 / 1000, sign_boot_p(rep(-1, 9), 1) == 1)

## ---- the cell information about phi and the finite-library floor ----
## the interpolated information of one cell matches the exact sum within 1%
for (M_ in c(0.05, 1, 30)) for (p_ in c(1e-3, 0.1, 2)) stopifnot(abs(nb_cell_info(M_, p_) / .nb_info_exact(M_, p_) - 1) < 0.01)
## the floor is (1 + phi) / L for equal libraries, the weighted harmonic mean of the libraries otherwise, and NA for a failed fit
M3 <- c(1, 2, 4); L3 <- c(1000, 2000, 4000); w3 <- M3^2 / (1 + 0.3 * M3)^2
stopifnot(abs(finite_library_floor(rep(2, 5), 0.3, rep(500, 5)) - 1.3 / 500) < 1e-15, abs(finite_library_floor(M3, 0.3, L3) - 1.3 * sum(w3 / L3) / sum(w3)) < 1e-15,
          is.na(finite_library_floor(M3, NA_real_, L3)), finite_library_floor(M3, 0, L3) == sum(M3^2 / L3) / sum(M3^2))
## the NB fit needs no truncation: its estimate before truncation is the estimate
y0 <- rnbinom(500, mu = 4, size = 1 / 0.2); f0 <- fit_dispersion(y0, rep(1, 500), "NB")
stopifnot(f0[["disp_raw"]] == f0[["disp"]], f0[["boundary"]] == 0, abs(f0[["disp"]] / 0.2 - 1) < 0.5)

## ---- boot_contrasts_one() on 21 synthetic datasets ----
G <- 4; nH <- 400; nP <- 260; sbar0 <- 0.5024
gn <- paste0("g", seq_len(G)); mu <- c(2, 5, 3, 8); phi <- c(0.3, 0.5, 0.2, 0.15)
lib <- rlnorm(nH, log(2e4), 0.35); si <- rbeta(nH, sbar0 * 2e3, (1 - sbar0) * 2e3); libh <- round(lib)
nb <- function(m, ph) matrix(rnbinom(length(m), mu = m, size = 1 / rep(ph, ncol(m))), nrow(m), dimnames = list(gn, NULL))
Hsc <- nb(outer(mu, lib * si / 2e4), phi); Hse <- nb(outer(mu, lib * (1 - si) / 2e4), phi)
eP <- rlnorm(nP, 0, 0.3); Msc <- nb(outer(mu, eP), phi); Mse <- nb(outer(mu, eP), phi)
Lc <- rbinom(nH, libh, si); shat <- Lc / libh
oc <- Lc / 2e4; oe <- (libh - Lc) / 2e4                                 # allele offsets L_Hc / D and L_He / D
ix <- list(MEAN = split_indices_by_depth(nH, 0.4), DISP = split_indices_by_depth(nH, 0.35), KBAL = split_indices_by_depth(nH, 0.3), BSIZE = split_indices_by_depth(nH, 0.33))
M <- list(MIX.SC = Msc, MIX.SE = Mse, HYB.SC = Hsc, HYB.SE = Hse, HYB.COMB = Hsc + Hse)
E <- list(MIX.SC = eP, MIX.SE = eP, HYB.SC = oc, HYB.SE = oe, HYB.COMB = libh / 2e4)
for (sp in names(ix)) for (side in c("c", "t")) for (al in c("SC", "SE")) {
  nm <- paste0("HY", toupper(side), ".", al, switch(sp, MEAN = "", DISP = ".N", KBAL = ".K", BSIZE = ".Z"))
  cells <- ix[[sp]][[side]]
  M[[nm]] <- (if (al == "SC") Hsc else Hse)[, cells]; E[[nm]] <- (if (al == "SC") oc else oe)[cells]
}
FITS <- lapply(names(M), function(k) { f <- fit_counts_offset(M[[k]], E[[k]]); data.frame(MU = f$MU, DISP = f$DISP, row.names = rownames(f)) })
names(FITS) <- names(M)
stopifnot(setequal(names(M), names(.DRAW.KEY)))
## the allele means estimate the per-genome rates with no rescaling
stopifnot(all(abs(log2(FITS$HYB.SC$MU / mu)) < 0.15), all(abs(log2(FITS$HYB.SE$MU / mu)) < 0.15))
gate_all <- setNames(rep(TRUE, 6 * length(.OUT_MODES)), as.vector(outer(c("mean", "raw", "log", "bsize", "rbsize", "kbal"), .OUT_MODES, paste, sep = "_")))
GATES <- matrix(TRUE, G, length(gate_all), dimnames = list(gn, names(gate_all)))
splits <- list(HYC = ix$MEAN$c, HYC.N = ix$DISP$c, HYC.K = ix$KBAL$c, HYC.Z = ix$BSIZE$c)
draws <- make_draws(c(MIX.SC = nP, MIX.SE = nP, HYB.COMB = nH), 10, 1, splits = splits)
for (d in draws) for (k in names(splits)) {
  kt <- sub("^HYC", "HYT", k)
  stopifnot(length(d[[k]]) + length(d[[kt]]) == nH, length(d[[k]]) == sum(d$HYB %in% splits[[k]]),
            all(sort(ix[[c(HYC = "MEAN", HYC.N = "DISP", HYC.K = "KBAL", HYC.Z = "BSIZE")[[k]]]]$c[d[[k]]]) == sort(d$HYB[d$HYB %in% splits[[k]]])))
}
bo <- do.call(rbind, lapply(gn, boot_contrasts_one, expos = E, fits = FITS, mats = M, draws = draws, gates = GATES, methods = c("NB", "weighted")))
pcols <- as.vector(outer(names(.NB.QUANTITIES), .OUT_MODES, function(q, m) paste0(q, "_", m, "_p")))
stopifnot(nrow(bo) == G, all(c("mean_mid_est", "disp_par_sc_se", "kbal_cis_est", "bsize_trans_est", "wkbal_mid_est", "rkbal_total_est", "rbsize_cis_est", "ralpha_mid_lo",
                               "wralpha_cis_est", "disp_inh_c_est", "mean_inh_e_p", "wdisp_mid_lo", "cor_cis", pcols) %in% names(bo)),
          !any(grepl("^w.*_p$|^a|^k_|^kt_|_flag$", names(bo))),
          all(is.na(unlist(bo[pcols])) | (unlist(bo[pcols]) >= 2 / (length(draws) + 1) & unlist(bo[pcols]) <= 1)))
## the moment flag of analysis.R Section 2.3, set after the stages are merged: the weighted estimate outside the Cox-Reid percentile interval of the final
## stage, NA when either is undefined. A later stage that moves the interval (here a narrowed copy of bo) moves the flag with it.
local({
  later <- bo; later$disp_total_lo <- later$disp_total_est - 1e-9; later$disp_total_hi <- later$disp_total_est + 1e-9
  flags <- list()
  for (bc in list(bo, later)) {
    nm <- as.vector(outer(setdiff(names(.NB.QUANTITIES), "mean"), .OUT_MODES, paste, sep = "_"))
    for (k in nm[paste0("w", nm, "_est") %in% names(bc)]) {
      we <- bc[[paste0("w", k, "_est")]]; lo <- bc[[paste0(k, "_lo")]]; hi <- bc[[paste0(k, "_hi")]]
      bc[[paste0("w", k, "_flag")]] <- ifelse(is.na(we) | is.na(lo) | is.na(hi), NA, we < lo | we > hi)
    }
    ref <- vapply(seq_len(nrow(bc)), function(i) { we <- bc$wdisp_total_est[i]; lo <- bc$disp_total_lo[i]; hi <- bc$disp_total_hi[i]
                                                   if (is.na(we) || is.na(lo) || is.na(hi)) NA else we < lo || we > hi }, logical(1))
    stopifnot(identical(bc$wdisp_total_flag, ref), all(paste0("w", nm, "_flag") %in% names(bc)), identical(moment_flag_vec(bc, "disp", "total"), ref %in% TRUE))
    flags[[length(flags) + 1]] <- bc$wdisp_total_flag
  }
  ## the narrowed interval flags every gene whose moment and Cox-Reid estimates differ, so the flag follows the final interval
  d <- abs(later$wdisp_total_est - later$disp_total_est) > 1e-6
  stopifnot(all(flags[[2]][d %in% TRUE]), !identical(flags[[1]], flags[[2]]))
})
## the mean-dispersion error correlations on shared cells (mdcor_*): per contrast group, log2 mu against log2 phi over the replicates, and per mode of
## .MDCOR.MODES, the log2 mean contrast against the log2 dispersion contrast of the same partition, each from the refits of the replicates (a failed refit as
## zero, which drops out on the log2 scale); the parental contrast is cor_total, and a later-stage family carries none of them
local({
  rf <- lapply(draws, function(d) {
    f <- lapply(setNames(.CONTRAST.GROUPS, .CONTRAST.GROUPS), function(k) { i <- d[[.DRAW.KEY[[k]]]]; .fit_one(M[[k]]["g2", i], E[[k]][i]) })
    list(mu = lapply(f, function(x) unname(x[["mu"]])), phi = lapply(f, function(x) { v <- unname(x[["disp"]]); if (is.finite(v)) v else 0 }))
  })
  cf <- function(a, b) { ok <- is.finite(a) & is.finite(b); if (sum(ok) > 2) cor(a[ok], b[ok]) else NA_real_ }
  mc <- lapply(rf, function(r) .mode_contrasts(r$mu, r$phi, .MDCOR.MODES))
  for (k in c("MIX.SE", "HYT.SE.N", "HYC.SC.K")) stopifnot(isTRUE(all.equal(bo[[paste0("mdcor_", k)]][2], cf(log2(sapply(rf, function(r) r$mu[[k]])), log2(sapply(rf, function(r) r$phi[[k]]))))))
  for (md in c("cis", "trans_n", "cis_k", "trans_z"))
    stopifnot(isTRUE(all.equal(bo[[paste0("mdcor_", md)]][2], cf(sapply(mc, function(m) m[md, "mean"]), sapply(mc, function(m) m[md, "disp"])))))
  stopifnot(all(paste0("mdcor_", c(.CONTRAST.GROUPS, .MDCOR.MODES)) %in% names(bo)), any(is.finite(unlist(bo[grep("^mdcor_", names(bo))]))),
            !any(grepl("^mdcor_", names(boot_contrasts_one("g2", E, FITS, M, draws[1:4], gates = GATES, family = "disp")))))
})
for (md in c("total", "cis")) stopifnot(isTRUE(all.equal(bo[[paste0("disp_", md, "_p")]], bo[[paste0("rdisp_", md, "_p")]])),
                                        isTRUE(all.equal(bo[[paste0("disp_", md, "_p")]], bo[[paste0("ralpha_", md, "_p")]])))
## burst size comes from its own partition, with the mean and the dispersion of the same cells
## (a gene with phi > 0 in every dataset; a zero observed phi leaves no log2 estimate)
gp <- which(vapply(gn, function(g) all(unlist(fit_group_values(FITS[.CONTRAST.GROUPS], g)$disp) > 0), logical(1)))[1]
stopifnot(!is.na(gp))
fvp <- fit_group_values(FITS[.CONTRAST.GROUPS], gn[gp]); ocp <- .mode_contrasts(fvp$mu, fvp$disp)
stopifnot(abs(bo$bsize_cis_est[gp] - (ocp["cis_z", "mean"] + ocp["cis_z", "disp"])) < 1e-12, abs(bo$kbal_trans_est[gp] - (-ocp["trans_k", "mean"] - 2 * ocp["trans_k", "disp"])) < 1e-12,
          abs(bo$disp_mid_est[gp] - ocp["mid_n", "disp"]) < 1e-12)
fv1 <- fit_group_values(FITS[.CONTRAST.GROUPS], "g1")
## the p-value is the sign test on the bootstrap replicates, which for disp_total are the log2 ratios of the refitted parental dispersions, a failed refit as zero
bt <- vapply(draws, function(d) { a <- .fit_one(M$MIX.SC["g1", d$MIX.SC], E$MIX.SC[d$MIX.SC]); b <- .fit_one(M$MIX.SE["g1", d$MIX.SE], E$MIX.SE[d$MIX.SE])
  f0 <- function(v) if (is.finite(v)) v else 0
  .disp_contrasts("total", list(MIX.SC = f0(a[["disp"]]), MIX.SE = f0(b[["disp"]])))[["log"]] }, numeric(1))
stopifnot(abs(bo$disp_total_p[1] - sign_boot_p(bt, sign(bo$disp_total_est[1]))) < 1e-12)
## ---- equivalence tests and the cis minus trans contrast ----
## equiv_boot_p: n0 is the larger count beyond either bound, an infinite replicate beyond the bound of its side and an undefined one beyond both
stopifnot(equiv_boot_p(c(-0.1, 0, 0.1, 0.05), 0.2) == 1 / 5, equiv_boot_p(c(-0.1, 0.3, 0.25, Inf, 0), 0.2) == 4 / 6,
          equiv_boot_p(c(NA, 0, 0, -Inf), 0.2) == 3 / 5, equiv_boot_p(c(0.2, -0.2), 0.2) == 2 / 3, equiv_boot_p(rep(0, 999), 0.2) == 1 / 1000)
## boot_contrasts_one(margin = ): cmt = cis - trans in the estimate and every replicate, a sign-test p-value from the product form, and equivalence p-values for
## total, cis, trans and cmt and the hybrid contrasts with the parents, before the shift too
SHM <- setNames(rep(0.8, G), gn)
MG <- c(mean = 0.15, disp = log2(1.15), bsize = log2(1.15), kbal = 2 * log2(1.15), mdisp = log2(1.15))
bm <- do.call(rbind, lapply(gn, boot_contrasts_one, expos = E, fits = FITS, mats = M, draws = draws, gates = GATES, margin = MG))
for (q in setdiff(.CLASS.QUANTITIES, .SUPP.QUANTITIES)) {
  stopifnot(isTRUE(all.equal(bm[[paste0(q, "_cmt_est")]], bm[[paste0(q, "_cis_est")]] - bm[[paste0(q, "_trans_est")]])),
            all(paste0(q, "_", c("total", "cis", "trans", "cmt"), "_pe") %in% names(bm)),
            all(is.na(bm[[paste0(q, "_cmt_pe")]]) | (bm[[paste0(q, "_cmt_pe")]] >= 1 / (length(draws) + 1) & bm[[paste0(q, "_cmt_pe")]] <= 1)))
}
stopifnot(all(paste0(rep(setdiff(.CLASS.QUANTITIES, .SUPP.QUANTITIES), each = 5), "_", .DOM.MODES, "_pe") %in% names(bm)), !any(grepl("^mdisp_", names(bm))),
          !any(grepl("^(rdisp|ralpha|rbsize|rkbal)_.*_pe$", names(bm))), isTRUE(all.equal(bm[names(bo)[names(bo) %in% names(bm) & !grepl("^w", names(bo))]],
                                                                                              bo[names(bo)[names(bo) %in% names(bm) & !grepl("^w", names(bo))]], check.attributes = FALSE)))
## the mean-adjusted dispersion: with a flat zero trend in every group it equals the dispersion contrasts exactly (estimate, SE, p-value); with a constant
## trend c per group it moves each contrast by minus the same contrast of the constants (total -(cPc - cPe), cis -(cHc - cHe), inh_c -(cHc - cPc), and so on)
flat <- lapply(c(Pc = 0, Pe = 0, Hc = 0, He = 0), function(v) list(x = c(-20, 20), y = c(v, v)))
bt0 <- boot_contrasts_one("g1", E, FITS, M, draws, gates = GATES, margin = MG, trend = flat)
stopifnot(all(paste0("mdisp_", .OUT_MODES, "_est") %in% names(bt0)), all(paste0("mdisp_", c("total", "cis", "trans", "cmt", .DOM.MODES), "_pe") %in% names(bt0)),
          isTRUE(all.equal(unlist(bt0[paste0("mdisp_", .OUT_MODES, "_est")]), unlist(bt0[paste0("disp_", .OUT_MODES, "_est")]), check.attributes = FALSE)),
          isTRUE(all.equal(unlist(bt0[paste0("mdisp_", .OUT_MODES, "_p")]), unlist(bt0[paste0("disp_", .OUT_MODES, "_p")]), check.attributes = FALSE)),
          isTRUE(all.equal(unlist(bt0[paste0("mdisp_", .OUT_MODES, "_se")]), unlist(bt0[paste0("disp_", .OUT_MODES, "_se")]), check.attributes = FALSE)))
cst <- lapply(c(Pc = 0.5, Pe = 0, Hc = 0.3, He = 0.1), function(v) list(x = c(-20, 20), y = c(v, v)))
btc <- boot_contrasts_one("g1", E, FITS, M, draws, gates = GATES, margin = MG, trend = cst)
dv <- function(md) btc[[paste0("mdisp_", md, "_est")]] - btc[[paste0("disp_", md, "_est")]]
stopifnot(abs(dv("total") + 0.5) < 1e-10, abs(dv("cis") + 0.2) < 1e-10, abs(dv("trans") + 0.3) < 1e-10, abs(dv("mid") - 0.05) < 1e-10,
          abs(dv("inh_c") - 0.2) < 1e-10, abs(dv("inh_e") + 0.1) < 1e-10, abs(btc$mdisp_cmt_est - (btc$mdisp_cis_est - btc$mdisp_trans_est)) < 1e-10)
## mdisp_trend_fit(): a grid over the genes' range of log2 mu that recovers a smooth planted trend
tf <- with_local_seed(4, { mu <- 2^runif(400, -3, 6); data.frame(MU = mu, DISP = 2^(1 - 0.4 * log2(mu) + rnorm(400, 0, 0.2))) })
tr <- mdisp_trend_fit(tf)
stopifnot(length(tr$x) == 200, abs(min(tr$x) - min(log2(tf$MU))) < 1e-12, max(abs(tr$y - (1 - 0.4 * tr$x))[tr$x > -2 & tr$x < 5]) < 0.1)
## the cmt replicates and their signs: the product form agrees with the sign of every finite replicate value
gv_t <- fit_group_values(FITS[.CONTRAST.GROUPS], "g1"); ac <- .all_contrasts(gv_t$mu, gv_t$disp); cs <- .cmt_signs(gv_t$mu, gv_t$disp)
stopifnot(all(cs == sign(ac[paste0(names(cs), "_cis")] - ac[paste0(names(cs), "_trans")])))
## the equivalence p-value of a contrast is the one equiv_boot_p() gives on its replicates (disp_total of g1, refitted as above), also at the sensitivity
## multiples of the margin (.MARGIN.SENS), and a smaller margin never gives a smaller p-value
stopifnot(abs(bm$disp_total_pe[1] - equiv_boot_p(bt, MG[["disp"]])) < 1e-12,
          abs(bm$disp_total_pe_lo[1] - equiv_boot_p(bt, MG[["disp"]] * .MARGIN.SENS[["lo"]])) < 1e-12,
          abs(bm$disp_total_pe_hi[1] - equiv_boot_p(bt, MG[["disp"]] * .MARGIN.SENS[["hi"]])) < 1e-12,
          all(sub("_pe$", "_pe_lo", grep("_pe$", names(bm), value = TRUE)) %in% names(bm)),
          all(sub("_pe$", "_pe_hi", grep("_pe$", names(bm), value = TRUE)) %in% names(bm)),
          all(unlist(lapply(grep("_pe$", names(bm), value = TRUE), function(k) { l <- bm[[paste0(k, "_lo")]]; h <- bm[[paste0(k, "_hi")]]
            ok <- !is.na(bm[[k]]); all(l[ok] >= bm[[k]][ok] & bm[[k]][ok] >= h[ok]) }))))
## with the shift, the hybrid contrasts of the shifted quantities get equivalence p-values both after the shift and before it (the supplementary unshifted
## classes), and the margins each test uses: Delta_dom (mid) against half the margin, once per quantity and side of the shift, every other contrast the margin
equiv_rec <- numeric(0); equiv_orig <- equiv_boot_p
equiv_boot_p <- function(x, delta) { equiv_rec <<- c(equiv_rec, delta); equiv_orig(x, delta) }
bma <- boot_contrasts_one("g1", E, FITS, M, draws, gates = GATES, shift = SHM, margin = MG)
equiv_boot_p <- equiv_orig
stopifnot(all(paste0("a", rep(c("disp", "bsize", "kbal"), each = 5), "_", .DOM.MODES, "_pe") %in% names(bma)),
          all(paste0(rep(c("disp", "bsize", "kbal"), each = 5), "_", .DOM.MODES, "_pe") %in% names(bma)),
          abs(bma$disp_cmt_est - bm$disp_cmt_est[1]) < 1e-12,
          sum(abs(equiv_rec - MG[["mean"]] / 2) < 1e-12) == 1, sum(abs(equiv_rec - MG[["disp"]] / 2) < 1e-12) == 4)   # mean mid; disp and bsize mid, both sides

## ---- two-test classes with equivalence splits ----
## the class levels of R/setup.R (only those assignments are evaluated, so the check needs no project setup)
for (e in parse("R/setup.R")) if (is.call(e) && identical(e[[1]], as.name("<-")) && is.name(e[[2]]) && grepl("^(REG|DOM|TDOM)\\.(CLASS|GROUP)$", as.character(e[[2]]))) eval(e)
## one gene per outcome. Primary q-values (qx, qy) set the branch; each split test is adjusted by BH within its branch (two genes per branch here, so a
## p-value of 0.001 stays below 0.05 after adjustment and 0.5 stays above it).
lo <- 0.001; hi <- 0.5
tt <- data.frame(
  qx  = c(hi, hi, lo, lo, hi, hi, lo, lo, lo, lo, lo, lo, lo, lo, NA),
  qy  = c(hi, hi, hi, hi, lo, lo, lo, lo, lo, lo, lo, lo, lo, lo, hi),
  ex  = c(0, 0, 1, 1, 0, 0, 1, 1, 1, -1, 1, 1, 1, 1, 1),
  ey  = c(0, 0, 0, 0, 1, 1, 0.5, 0.5, 2, -0.5, -0.5, -2, -1, 1, 0),
  pex = c(lo, lo, hi, hi, lo, hi, hi, hi, hi, hi, hi, hi, hi, hi, hi),
  pey = c(lo, hi, lo, hi, hi, hi, hi, hi, hi, hi, hi, hi, hi, hi, hi),
  ps  = c(hi, hi, hi, hi, hi, hi, hi, lo, lo, lo, hi, hi, hi, hi, hi),
  pes = c(hi, hi, hi, hi, hi, hi, lo, hi, hi, hi, hi, hi, hi, lo, hi),
  es  = c(0, 0, 0, 0, 0, 0, 0, 0.5, -1, -0.5, 0, 0, 0, 0, 0),
  po  = c(hi, hi, hi, hi, hi, hi, hi, hi, hi, hi, hi, lo, hi, hi, hi),
  peo = c(hi, hi, hi, hi, hi, hi, hi, hi, hi, hi, lo, hi, hi, hi, hi),
  eo  = c(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.5, -1, 0, 0, 0))
## rows 1-2 neither (equivalent / not), 3-4 X only, 5-6 Y only, 7-10 same sign (equal, toward X, toward Y, toward X with negative signs), 11-13 opposite (equal,
## toward Y, unresolved), 14 same sign equivalent and different at once (equivalent), 15 untested
r <- with(tt, classify_two_test(qx, qy, ex, ey, pex, pey, ps, pes, es, po, peo, eo, .TWO.TEST.LABELS$regulation))
stopifnot(identical(r$class, c("No difference: conserved", "No difference", "Cis: only", "Cis", "Trans: only", "Trans",
                               "Cis + trans: equal", "Cis + trans: cis larger", "Cis + trans: trans larger", "Cis + trans: cis larger", "Opposing: compensatory",
                               "Opposing: trans larger", "Opposing", "Cis + trans: equal", NA)),
          identical(r$group, c("No difference", "No difference", "Cis", "Cis", "Trans", "Trans", rep("Cis + trans", 4), rep("Opposing", 3), "Cis + trans", NA)),
          identical(r$group[!is.na(r$class)], sub(": .*$", "", r$class[!is.na(r$class)])),
          all(r$group %in% c(REG.GROUP, NA)), all(r$class %in% c(REG.CLASS, NA)), all(.CIS_CLASSES %in% REG.CLASS), all(.TRANS_CLASSES %in% REG.CLASS))
ri <- with(tt, classify_two_test(qx, qy, ex, ey, pex, pey, ps, pes, es, po, peo, eo, .TWO.TEST.LABELS$inheritance))
stopifnot(identical(ri$class, c("No difference: conserved", "No difference", "Sc-like: dominant", "Sc-like", "Se-like: dominant", "Se-like",
                                "Overdominant: parents alike", "Overdominant: nearer Sc", "Overdominant: nearer Se", "Underdominant: nearer Sc",
                                "Between parents: additive", "Between parents: partial Se", "Between parents", "Overdominant: parents alike", NA)),
          identical(ri$group, c("No difference", "No difference", "Sc-like", "Sc-like", "Se-like", "Se-like", rep("Overdominant", 3), "Underdominant",
                                rep("Between parents", 3), "Overdominant", NA)),
          identical(ri$group[!is.na(ri$class)], sub(": .*$", "", ri$class[!is.na(ri$class)])), identical(.TWO.TEST.LABELS$inheritance, .TWO.TEST.LABELS$trans_inh),
          all(ri$group %in% c(DOM.GROUP, NA)), all(ri$class %in% c(DOM.CLASS, NA)))
rt <- with(tt, classify_two_test(qx, qy, ex, ey, pex, pey, ps, pes, es, po, peo, eo, .TWO.TEST.LABELS$trans_inh))
stopifnot(all(rt$class %in% c(TDOM.CLASS, NA)), rt$class[8] == "Overdominant: nearer Sc", all(ri$class %in% c(DOM.CLASS, NA)),
          setequal(REG.CLASS, .TWO.TEST.LABELS$regulation), all(DOM.GROUP %in% sub(": .*$", "", DOM.CLASS)), all(REG.GROUP %in% sub(": .*$", "", REG.CLASS)))
## BH within a branch: three neither-branch genes with equivalence p 0.02, 0.03, 0.04 for X and 0.001 for Y are all equivalent after adjustment (q = 0.04);
## with 0.02, 0.03, 0.06 the third is not
nb <- function(p3) classify_two_test(rep(0.5, 3), rep(0.5, 3), rep(0, 3), rep(0, 3), c(0.02, 0.03, p3), rep(0.001, 3), rep(1, 3), rep(1, 3), rep(0, 3),
                                     rep(1, 3), rep(1, 3), rep(0, 3), .TWO.TEST.LABELS$regulation)$class
stopifnot(identical(nb(0.04), rep("No difference: conserved", 3)), identical(nb(0.06), c(rep("No difference: conserved", 2), "No difference")))
## two_test_class() reads the columns of a scheme: inheritance on the shifted hybrid contrasts, with k = 2 Delta_dom / total
bc2 <- boot_contrasts_one("g1", E, FITS, M, draws, gates = GATES, shift = SHM, margin = MG); bc2 <- rbind(bc2, transform(bc2, gene = "g2"))
pr2 <- data.frame(gene = bc2$gene, bc2[grep("_p$", names(bc2))], check.names = FALSE); names(pr2) <- sub("_p$", "_q", names(pr2))
tc <- two_test_class(bc2, pr2, "disp", "inheritance")
stopifnot(nrow(tc) == 2, all(tc$group %in% c(DOM.GROUP, NA)), isTRUE(all.equal(tc$k_dom, 2 * bc2$adisp_mid_est / bc2$disp_total_est)),
          inherits(try(two_test_class(bc2[!grepl("_pe$", names(bc2))], pr2, "disp", "inheritance"), silent = TRUE), "try-error"))
## rho is the bounded ratio: k where |k| <= 1 and 1/k beyond, the same in every scheme
stopifnot(isTRUE(all.equal(tc$rho, ifelse(abs(tc$k_dom) <= 1, tc$k_dom, 1 / tc$k_dom))), all(abs(tc$rho[is.finite(tc$rho)]) <= 1))
## the unshifted inheritance classes read the contrasts before the shift (k from the unshifted Delta_dom); regulation is the same either way
tcu <- two_test_class(bc2, pr2, "disp", "inheritance", shifted = FALSE)
stopifnot(isTRUE(all.equal(tcu$k_dom, 2 * bc2$disp_mid_est / bc2$disp_total_est)),
          identical(two_test_class(bc2, pr2, "disp", "regulation", shifted = FALSE), two_test_class(bc2, pr2, "disp", "regulation")))
## the margin sensitivity reads the equivalence tests at the other margins; the primary branch does not move
tcl <- two_test_class(bc2, pr2, "disp", "regulation", margin = "lo"); tch <- two_test_class(bc2, pr2, "disp", "regulation", margin = "hi")
stopifnot(identical(tcl$branch, tc0 <- two_test_class(bc2, pr2, "disp", "regulation")$branch), identical(tch$branch, tc0),
          inherits(try(two_test_class(bc2[!grepl("_pe_lo$", names(bc2))], pr2, "disp", "regulation", margin = "lo"), silent = TRUE), "try-error"))
## class_precision(): median SEs of the primaries and the share of genes resolvable by equivalence, overall and by decile
cp <- class_precision(bc2, "disp", "regulation", delta = MG[["disp"]], expr = c(1, 2), n_bins = 2)
stopifnot(identical(cp$decile, c("all", "1", "2")), cp$genes == c(2, 1, 1), abs(cp$median_se_x[1] - bc2$disp_cis_se[1]) < 1e-12,
          cp$frac_x_resolvable[1] == mean(bc2$disp_cis_se < MG[["disp"]] / qnorm(0.95)))
## the cis and trans class lists mirror each other: every class whose cis (trans) contrast is significant, the Opposing group in both
stopifnot(setequal(sub(": .*$", "", .CIS_CLASSES), c("Cis", "Cis + trans", "Opposing")), setequal(sub(": .*$", "", .TRANS_CLASSES), c("Trans", "Cis + trans", "Opposing")),
          setequal(.CIS_CLASSES, REG.CLASS[sub(": .*$", "", REG.CLASS) %in% c("Cis", "Cis + trans", "Opposing")]),
          setequal(.TRANS_CLASSES, REG.CLASS[sub(": .*$", "", REG.CLASS) %in% c("Trans", "Cis + trans", "Opposing")]))
## class_overlap_within(): agreement within each group; identical vectors agree perfectly in every group with two or more genes and two classes in use
cw_a <- c("Cis: only", "Cis", "Cis: only", "Cis", "Opposing: compensatory", "Opposing", "Trans", "No difference", NA)
cw <- class_overlap_within(cw_a, cw_a, levels = REG.CLASS, nperm = 50)
stopifnot(identical(cw$group, c("No difference", "Cis", "Trans", "Opposing")[c(2, 4)]), all(cw$kappa == 1), all(cw$n_genes == c(4, 2)))
## class_descriptor_plot(): the bounded ratio, k within +-1 and 1/k beyond, so every plotted value lies in [-1, 1]
pdf(NULL)
dt <- data.frame(scheme = "regulation", quantity = "disp", class = c("Cis + trans: cis larger", "Opposing: compensatory", "Opposing: cis larger"),
                 pct_cis = c(70, 52, 60), k_cis = c(0.4, 25, 4), rho = c(0.4, 1 / 25, 1 / 4))
COLOR.GREY <- c(mid = "grey50"); dn <- class_descriptor_plot(dt, "regulation", "disp", "ratio", REG.CLASS, rep("black", length(REG.CLASS)))
dev.off()
stopifnot(sum(dn) == 3)
## the staging rule on a family of 60 genes at 1,000 replicates: with every p-value at 1 nothing continues; a gene whose cis and trans tests do not differ
## (the neither branch) and whose cis equivalence test sits at n0 = 1 is near its BH cutoff and continues in the dispersion family alone
st <- bc2[rep(1, 60), ]; st$gene <- paste0("s", 1:60); st$n_boot_mean <- st$n_boot_disp <- 1000
for (k in grep("_pe?$", names(st), value = TRUE)) st[[k]] <- 1
stopifnot(identical(stage_unsettled(st, "disp", 0.001), character(0)), identical(stage_unsettled(st, "mean", 0.001), character(0)))
st$disp_cis_pe[5] <- 2 / 1001
stopifnot(identical(stage_unsettled(st, "disp", 0.001), "s5"), identical(stage_unsettled(st, "mean", 0.001), character(0)),
          identical(stage_unsettled(st, "disp", 0.001, B_only = 10000), character(0)))
## over- and underdominance are split by X - Y = the total, so a near-cutoff equivalence test of the total continues an overdominant gene: 30 genes
## settled as overdominant at 100,000 replicates, one of them with its total equivalence test at the edge of its cutoff band
so <- st; so$n_boot_disp <- 100000
so$adisp_par_se_p[1:30] <- so$adisp_par_sc_p[1:30] <- 2 / 100001; so$adisp_par_se_est <- so$adisp_par_sc_est <- 1
so$disp_total_pe[3] <- 0.002
stopifnot(identical(stage_unsettled(so, "disp", 0.001), "s3"))
tr2 <- two_test_class(bc2, pr2, "disp", "regulation")
stopifnot(isTRUE(all.equal(tr2$k_cis, (bc2$disp_cis_est - bc2$disp_trans_est) / (bc2$disp_cis_est + bc2$disp_trans_est))), all(tr2$pct_cis >= 0 & tr2$pct_cis <= 100, na.rm = TRUE))
## the share and the ratio determine each other within the quadrant: share = (1 + ratio) / 2 where the parts add to the total, (1 + ratio) / (2 ratio) where
## they oppose, in every scheme (the inheritance identity checked on the same table)
for (t2 in list(list(tr2, "pct_cis", "k_cis", sign(bc2$disp_cis_est * bc2$disp_trans_est) > 0), list(tc, "pct_sc", "k_dom", sign(bc2$adisp_par_se_est * bc2$adisp_par_sc_est) < 0))) {
  s2 <- t2[[1]][[t2[[2]]]] / 100; r2 <- t2[[1]][[t2[[3]]]]
  stopifnot(isTRUE(all.equal(s2, ifelse(t2[[4]], (1 + r2) / 2, (1 + r2) / (2 * r2)))))
}
stopifnot(all(c("pct_cis", "k_cis", "pct_sc", "k_dom", "pct_sc_trans", "k_dom_trans") %in% names(tc)))

## percentile intervals: an undefined replicate counts as -Inf for the lower percentile and +Inf for the upper
bs <- .boot_summary(c(NaN, NaN, 1:38)); bs2 <- .boot_summary(c(rep(NaN, 2), 1:118))
stopifnot(bs[["lo"]] == -Inf, bs[["hi"]] == Inf, bs[["se"]] == Inf, bs2[["lo"]] == 1, bs2[["hi"]] == 117)

## ---- the shared shift ----
## the line: a planted rise 2 - 0.25 x on calibrators, with 10% of them carrying real dominance far above it, is recovered by the robust line (the dominant
## genes get little weight), held flat beyond the calibrators' range with extend = FALSE and continued along the line with extend = TRUE (the pipeline's choice,
## since calibrators shown equivalent lean toward high expression)
set.seed(3); ng <- 600; xs <- runif(ng, -1, 8); calg <- runif(ng) < 0.5 & xs < 7
dmid <- 2 - 0.25 * xs + rnorm(ng, 0, 0.3) + ifelse(runif(ng) < 0.1, 2, 0); cf <- dom_shift_curve(dmid, xs, calg, extend = FALSE)
cfe <- dom_shift_curve(dmid, xs, calg); cfec <- attr(cfe, "coef")
stopifnot(isTRUE(all.equal(as.vector(cfe), cfec[["intercept"]] + cfec[["slope"]] * xs)), isTRUE(all.equal(cfec, attr(cf, "coef"))),
          isTRUE(all.equal(as.vector(cfe)[calg], as.vector(cf)[calg])))
cfc <- attr(cf, "coef")
stopifnot(abs(cfc[["intercept"]] - 2) < 0.1, abs(cfc[["slope"]] + 0.25) < 0.03, cfc[["calibrators"]] == sum(calg),
          max(abs((cf - (2 - 0.25 * pmin(xs, max(xs[calg]))))[calg])) < 0.15,
          isTRUE(all.equal(cf[xs > max(xs[calg])], rep(cf[which.max(replace(xs, !calg, -Inf))], sum(xs > max(xs[calg]))))))
## the second stage: every hybrid-allele dispersion divided by Xi, with log2 Xi fixed at its observed value. The log2 contrasts of the hybrid with the parents move
## by -log2 Xi (disp, bsize) and +2 log2 Xi (kbal), in the estimate and in every replicate; cis and trans log2 do not move; the raw hybrid values are divided by Xi
LOG2.XI <- 0.8; SH <- setNames(rep(LOG2.XI, G), gn)
ba <- boot_contrasts_one("g1", E, FITS, M, draws, gates = GATES, shift = SH)
b0 <- boot_contrasts_one("g1", E, FITS, M, draws, gates = GATES)
for (md in .DOM.MODES) stopifnot(abs(ba[[paste0("adisp_", md, "_est")]] - (b0[[paste0("disp_", md, "_est")]] - LOG2.XI)) < 1e-12,
                                 abs(ba[[paste0("absize_", md, "_est")]] - (b0[[paste0("bsize_", md, "_est")]] - LOG2.XI)) < 1e-12,
                                 abs(ba[[paste0("akbal_", md, "_est")]] - (b0[[paste0("kbal_", md, "_est")]] + 2 * LOG2.XI)) < 1e-12,
                                 abs(ba[[paste0("adisp_", md, "_lo")]] - (b0[[paste0("disp_", md, "_lo")]] - LOG2.XI)) < 1e-12)
stopifnot(!any(c("adisp_cis_est", "adisp_trans_est", "adisp_total_est", "ardisp_total_est", "amean_mid_est") %in% names(ba)),
          all(c("ardisp_cis_est", "ardisp_trans_est", "aralpha_mid_p") %in% names(ba)))
fvn <- fv1$disp; fvn[startsWith(names(fvn), "HY")] <- lapply(fvn[startsWith(names(fvn), "HY")], function(z) z / 2^LOG2.XI)
stopifnot(abs(ba$ardisp_cis_est - .contrast_raw("cis_n", fvn)) < 1e-12, abs(ba$ardisp_trans_est - .contrast_raw("trans_n", fvn)) < 1e-12,
          abs(ba$ardisp_cis_est - b0$rdisp_cis_est / 2^LOG2.XI) < 1e-12)
## the degree of dominance k = 2 Delta_dom / Delta_total from the shifted Delta_dom, with its distribution at -1, 0 and 1
stopifnot(abs(ba$k_disp_est - 2 * ba$adisp_mid_est / ba$disp_total_est) < 1e-12, abs(ba$kt_disp_est - 2 * ba$adisp_mid_est / ba$disp_trans_est) < 1e-12,
          abs(ba$k_mean_est - 2 * ba$mean_mid_est / ba$mean_total_est) < 1e-12, ba$k_disp_F0 >= ba$k_disp_G0, ba$k_disp_F1 >= ba$k_disp_F0)
## the ratio rules: finite over infinite gives 0, infinite over finite an infinite k by the sign of the quotient, two infinities, a zero denominator or an
## undefined contrast an undefined replicate, counted in the lower tail (F) and not in the upper (G)
stopifnot(identical(.ratio_k(c(1, Inf, -Inf, Inf, 1, 0, NaN, 1), c(Inf, 2, 2, -Inf, 0, 0, 1, 2)), c(0, Inf, -Inf, NA, NA, NA, NA, 1)))
rc <- .ratio_cdf(1, 2, c(1, 2, -1, 0, 3, NaN), c(2, 1, 1, 1, 0, 1))      # k = 1, 4, -2, 0, undefined, undefined
stopifnot(rc[["est"]] == 1, rc[["n"]] == 6, rc[["n_undef"]] == 2, rc[["F1"]] == 5 / 6, rc[["G1"]] == 2 / 6, rc[["F0"]] == 4 / 6, rc[["G0"]] == 1 / 6,
          rc[["Fm1"]] == 3 / 6, rc[["Gm1"]] == 1 / 6, is.na(.ratio_cdf(1, 0, 1:5, 1:5)[["est"]]))

## ---- co-expression (Methods: Co-expression) ----
## the contrasts of a pair's correlation follow the definitions on the cis and trans cells; the shared shift is the decile median of the observed dom, subtracted
## from dom and from both inheritance contrasts and held fixed in the replicates; the accumulator and the k tables match a direct computation; the bootstrap keeps
## each hybrid cell's partition and pairs its alleles; the null draws return four spectra
set.seed(5); pg <- 12; mk <- function(n, r) { f <- rnorm(n); z <- matrix(rnorm(pg * n), pg); z[1:4, ] <- z[1:4, ] + r * rep(f, each = 4); dimnames(z) <- list(paste0("g", 1:pg), NULL); z }
nH <- 200; cisz <- sort(sample(nH, 90)); trz <- setdiff(seq_len(nH), cisz); Hc <- mk(nH, 1); He <- mk(nH, 1)
RZ <- list(MIX.SC = mk(150, 0.8), MIX.SE = mk(170, 0.3), HYC.SC = Hc[, cisz], HYC.SE = He[, cisz], HYT.SC = Hc[, trz], HYT.SE = He[, trz])
upz <- which(upper.tri(diag(pg))); binz <- rep(1:3, length.out = length(upz)); attr(RZ, "dom_bins") <- binz
cd <- coexpr_decompose(RZ, shift = NULL); c0 <- coexpr_decompose(RZ, bins = NULL); attr(RZ, "dom_shift") <- cd$shift
R_ <- function(x) cor(t(x))          # pair contrasts use plain correlations; the axes use shrunk ones on the undivided hybrid cells
stopifnot(max(abs(cd$cis - (R_(RZ$HYC.SC) - R_(RZ$HYC.SE)))) < 1e-12, max(abs(cd$trans - (cd$total - (R_(RZ$HYT.SC) - R_(RZ$HYT.SE))))) < 1e-12,
          max(abs((cd$inh_c - (cd$dom - cd$trans / 2))[upz])) < 1e-12, max(abs((cd$inh_e - (cd$dom + cd$trans / 2))[upz])) < 1e-12,
          all(abs(tapply(cd$dom[upz], binz, median)) < 1e-12), max(abs((c0$dom - cd$dom)[upz] - cd$shift[binz])) < 1e-12, isSymmetric(cd$dom))
## the axes: shrunk correlations with the undivided hybrid cells as both cis and trans cells, so total = cis + trans exactly
RA <- list(MIX.SC = RZ$MIX.SC, MIX.SE = RZ$MIX.SE, HYC.SC = Hc, HYC.SE = He, HYT.SC = Hc, HYT.SE = He)
ca <- coexpr_decompose(RA, bins = NULL, shrink = TRUE)
stopifnot(max(abs(ca$total - ca$cis - ca$trans)) < 1e-12, max(abs(ca$cis - (shrink_cor(t(Hc)) - shrink_cor(t(He))))) < 1e-12)
## eb_effect_share(): the deconvolution recovers the share of true effects beyond a margin and does not depend on the precision of the estimates
ebz <- with_local_seed(8, { th <- ifelse(runif(2000) < 0.7, 0, rnorm(2000)); se1 <- runif(2000, 0.1, 0.5)
  list(a = eb_effect_share(th + rnorm(2000, 0, se1), se1, 0.2, B = 0), b = eb_effect_share(th + rnorm(2000, 0, 3 * se1), 3 * se1, 0.2, B = 0)) })
stopifnot(abs(ebz$a[["share_1"]] - 0.3 * 2 * pnorm(-0.2)) < 0.04, abs(ebz$b[["share_1"]] - 0.3 * 2 * pnorm(-0.2)) < 0.06, abs(ebz$a[["sd"]] - sqrt(0.3)) < 0.06)
## the fixed shift: a decomposition with the observed shift equals the observed one, and a replicate subtracts the same shift
stopifnot(max(abs(coexpr_decompose(RZ)$dom - cd$dom)) < 1e-12)
dz <- make_coexpr_draws(150, 170, nH, 6, 1, cis = cisz)
stopifnot(all(vapply(dz, function(d) length(d$HC) + length(d$HT) == nH && all(d$HC <= length(cisz)) && all(d$HT <= length(trz)), logical(1))))
bz <- lapply(dz, coexpr_bootstrap_one, resid = RZ)
d1 <- dz[[1]]; r1 <- coexpr_decompose(list(MIX.SC = RZ$MIX.SC[, d1$SC], MIX.SE = RZ$MIX.SE[, d1$SE], HYC.SC = RZ$HYC.SC[, d1$HC], HYC.SE = RZ$HYC.SE[, d1$HC],
                                           HYT.SC = RZ$HYT.SC[, d1$HT], HYT.SE = RZ$HYT.SE[, d1$HT]), bins = NULL)
stopifnot(max(abs(bz[[1]]$dom - (r1$dom[upz] - cd$shift[binz]))) < 1e-12)
MZ <- 0.05
acc <- coexpr_acc_fold(coexpr_acc_fold(coexpr_acc_new(length(upz)), bz[1:3], MZ), bz[4:6], MZ)
basez <- data.frame(gene_i = 1:length(upz)); cds <- .coexpr_split_parts(cd)
pt <- coexpr_part_table("dom", cds, acc, basez); kt <- coexpr_k_table("k", cds, acc, basez)
## the split parts: cis - trans and the hybrid against each parent, in the point estimate and in every replicate; the sign test and the equivalence test of a
## pair contrast from the accumulator equal sign_boot_p() and equiv_boot_p() on its replicates (dom against half the margin)
stopifnot(all(.COEXPR.TEST.PARTS %in% names(bz[[1]])), max(abs(cds$par_se - cds$par_sc - cds$total)) < 1e-12, max(abs(bz[[2]]$cmt - (bz[[2]]$cis - bz[[2]]$trans))) < 1e-12)
for (nm in c("cis", "dom", "par_se")) {
  tb <- coexpr_part_table(nm, cds, acc, basez); xr <- sapply(bz, `[[`, nm)
  stopifnot(max(abs(tb$p - vapply(seq_len(nrow(xr)), function(r) sign_boot_p(xr[r, ], sign(tb$est[r])), numeric(1)))) < 1e-12,
            max(abs(tb$pe - vapply(seq_len(nrow(xr)), function(r) equiv_boot_p(xr[r, ], MZ * (if (nm == "dom") 0.5 else 1)), numeric(1)))) < 1e-12)
}
## coexpr_two_test_class(): the gene classes for pairs; a pair whose cis differs and whose trans is equivalent is Cis: only
mkp <- function(est, p, pe) data.frame(gene_i = c("a", "b"), gene_j = c("c", "d"), est = est, se = 0.1, p = p, pe = pe)
CBZ <- list(cis = mkp(c(0.3, 0), c(0.001, 0.5), c(1, 0.001)), trans = mkp(c(0, 0), c(0.5, 0.5), c(0.001, 0.001)), cmt = mkp(c(0.3, 0), c(0.001, 1), c(1, 0.001)),
            total = mkp(c(0.3, 0), c(0.001, 1), c(1, 0.001)))
ctz <- coexpr_two_test_class(CBZ, "regulation")
stopifnot(identical(ctz$class, c("Cis: only", "No difference: conserved")), identical(ctz$group, c("Cis", "No difference")), all(c("share", "rho") %in% names(ctz)))
kd <- sapply(bz, function(b) .ratio_k(b$dom, b$total)); ud <- is.na(kd)
stopifnot(acc$n == 6, max(abs(pt$se - apply(sapply(bz, `[[`, "dom"), 1, sd))) < 1e-10, all(kt$n == 6),
          max(abs(kt$F0 - rowMeans(ud | kd <= 0))) < 1e-12, max(abs(kt$G1 - rowMeans(!ud & kd < 1))) < 1e-12, max(abs(kt$est - .ratio_k(cd$dom[upz], cd$total[upz]))) < 1e-12)
## coexpr_perm_one(): on the undivided hybrid cells the cis and trans nulls share their swaps, so the trans null is the total null minus the cis null
attr(RA, "dom_bins") <- binz; pz <- coexpr_perm_draw(1, nH, 320)
nz <- coexpr_perm_one(list(perm = pz, dom = coexpr_dom_draw(1, 150, 170, nH)), 3, 150, RA)
stopifnot(identical(names(nz), c("total", "cis", "trans", "dom")), all(lengths(nz) == 3))
pl <- cbind(RA$MIX.SC, RA$MIX.SE); hs <- Hc; hs[, pz$swap] <- He[, pz$swap]; he <- He; he[, pz$swap] <- Hc[, pz$swap]
dz0 <- coexpr_decompose(list(MIX.SC = pl[, pz$idx[1:150]], MIX.SE = pl[, pz$idx[-(1:150)]], HYC.SC = hs, HYC.SE = he, HYT.SC = hs, HYT.SE = he),
                        bins = NULL, shrink = TRUE)
stopifnot(max(abs(dz0$total - dz0$cis - dz0$trans)) < 1e-12, max(abs(nz$trans - top_sq_eigen(dz0$total - dz0$cis, 3))) < 1e-10,
          max(abs(nz$cis - top_sq_eigen(dz0$cis, 3))) < 1e-10)

## ---- the gate NAs a contrast's estimates, intervals and p-values ----
G2 <- GATES; G2["g1", "log_cis"] <- FALSE; G2["g1", "kbal_trans"] <- FALSE; G2["g1", "bsize_cis"] <- FALSE
b2 <- boot_contrasts_one("g1", E, FITS, M, draws, gates = G2)
stopifnot(is.na(b2$disp_cis_est), is.na(b2$bsize_cis_se), is.na(b2$kbal_trans_est), !is.na(b2$mean_cis_est), !is.na(b2$disp_trans_est),
          is.na(b2$disp_cis_p), is.na(b2$ralpha_cis_p), is.na(b2$kbal_trans_p), is.na(b2$rkbal_trans_p), !is.na(b2$rdisp_cis_p), !is.na(b2$disp_trans_p), !is.na(b2$bsize_trans_p))
stopifnot(zero_fail_frac(c(0, 0.1, NA, 0.2)) == 0.5, zero_fail_frac(c(0.1, NaN)) == 0.5, zero_fail_frac(c(0.1, 0.2)) == 0, is.na(zero_fail_frac(numeric(0))))

## a call with no classifiable gene returns one NA row per gene (no recycling over the labels)
r0 <- classify_two_test(c(NA, NA, NA), rep(0.01, 3), rep(1, 3), rep(1, 3), rep(0.5, 3), rep(0.5, 3), rep(0.5, 3), rep(0.5, 3), rep(1, 3), rep(0.5, 3),
                        rep(0.5, 3), rep(1, 3), .TWO.TEST.LABELS$regulation)
stopifnot(nrow(r0) == 3, all(is.na(r0$class)), all(is.na(r0$group)))
## kappa is undefined (NA, not NaN) when both classifications put every gene in one class
ko <- class_identity_overlap(rep("Cis: only", 6), rep("Cis: only", 6), levels = c("Cis: only", "Cis"), nperm = 10)
stopifnot(is.na(ko$kappa), is.na(ko$kappa_p), ko$concordance == 1)
## the axes of a divergence matrix are oriented with their largest loading positive, whatever the sign LAPACK returns
COLOR.GREY <- c(light = "grey85", mid = "grey70", dark = "grey30"); COLOR.ACCENT <- "grey20"    # stand-ins for the palette of R/setup.R
local({
  pdf(NULL); on.exit(dev.off())
  dm <- crossprod(matrix(rnorm(300), 15)) - 4
  rk <- coexpr_rank_check(dm, 2); rk2 <- coexpr_rank_check(dm, 2)
  stopifnot(all(apply(rk$vectors, 2, function(v) v[which.max(abs(v))] > 0)), identical(rk$vectors, rk2$vectors))
})

## a later-stage replicate on a subset of pairs equals the full replicate on the same draw (coexpr_plan_draw()), the shared shift included, and the
## staging rule returns the pairs whose bound meets the cutoff band
local({
  G <- 12; mk <- function(n) matrix(rnorm(G * n), G, dimnames = list(paste0("g", 1:G), NULL))
  nH <- 40; cis <- sort(sample.int(nH, 15)); tr <- setdiff(seq_len(nH), cis)
  resid <- list(MIX.SC = mk(30), MIX.SE = mk(35), HYC.SC = mk(15), HYC.SE = mk(15), HYT.SC = mk(25), HYT.SE = mk(25))
  up <- which(upper.tri(matrix(0, G, G))); ij <- arrayInd(up, c(G, G))
  bins <- factor(rep_len(1:3, length(up))); attr(resid, "dom_bins") <- bins; attr(resid, "dom_shift") <- c(`1` = 0.02, `2` = -0.01, `3` = 0.05)
  plan <- list(nSC = 30, nSE = 35, nH = nH, cis = cis, tr = tr, seed = 7, B = 50)
  for (b in c(1, 17)) {
    full <- coexpr_bootstrap_one(coexpr_plan_draw(b, plan), resid)
    sub <- c(3, 10, 40, 66)
    part <- coexpr_pairs_one(b, plan, resid, data.frame(i = ij[sub, 1], j = ij[sub, 2], shift = attr(resid, "dom_shift")[as.character(bins[sub])]), chunk = 3)
    for (nm in .COEXPR.TEST.PARTS) stopifnot(isTRUE(all.equal(unname(full[[nm]][sub]), unname(part[[nm]]), tolerance = 1e-10)))
  }
  ## staging: a pair far from the cutoff band settles, one inside it continues; B_only keeps only the pairs of the stage before
  n <- 200; mkt <- function(p) data.frame(est = rep(0.1, n), p = p, pe = rep(1, n))
  cb <- setNames(lapply(.COEXPR.TEST.PARTS, function(nm) mkt(rep(1, n))), .COEXPR.TEST.PARTS)
  cb$cis$p <- c(rep(2 / 5001, 20), rep(1, n - 20)); cb$cis$p[21] <- 0.004
  cb$n_boot <- rep(5000, n)
  u <- coexpr_stage_unsettled(cb, 1e-3, 0.05)
  stopifnot(!(1 %in% u), 21 %in% u, !(n %in% u), !length(coexpr_stage_unsettled(cb, 1e-3, 0.05, B_only = 20000)))
})

## the promoter concordance test permutes the shifts across eligible genes: its exact p-value (hypergeometric) matches simulated permutations, and the
## expected concordance follows the two sign frequencies
local({
  n <- 80; ct <- data.frame(gene = paste0("g", 1:n), disp_cis_est = rnorm(n, -0.3))
  ar <- data.frame(gene = ct$gene, tata_noise_delta = rnorm(n, 0.4), polyat_noise_delta = rnorm(n), occ_noise_delta = rnorm(n))
  pt <- promoter_direction_test(ct, ar, rep(.CIS_CLASSES[1], n), "disp")
  d <- ar$tata_noise_delta; s <- .PROMOTER_PREDICTED_SIGN[["disp"]]; obs <- sum(sign(d) == s * sign(ct$disp_cis_est))
  sim <- replicate(20000, sum(sign(sample(d)) == s * sign(ct$disp_cis_est)))
  a <- sum(d > 0); b <- sum(s * ct$disp_cis_est > 0)
  stopifnot(pt$n_concordant[1] == obs, abs(pt$p[1] - mean(sim >= obs)) < 0.01, abs(pt$frac_expected[1] - (a * b + (n - a) * (n - b)) / n^2) < 1e-12)
})

cat("contrast function checks passed\n")

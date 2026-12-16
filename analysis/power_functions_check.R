###############################################################
### power_functions_check.R
### Unit checks of the Section 10 functions that test, stage and
### classify simulated datasets (R/functions_power.R), run before the
### power grids are submitted: boot_sign_p() and par_boot_sign_p()
### against sign_boot_p(), staged_bh_power() against bh_power()-style
### families and the staging rule of .mc_unsettled(), regulation_tests()
### against the contrasts formed by hand, power_modes_row() with and
### without the class worlds, and modes_class_rates() against
### classify_two_test() on one family. Sources only R/functions.R and
### R/functions_power.R and stops when a check fails.
###############################################################

source("R/functions.R")
source("R/functions_power.R")
set.seed(3)

## boot_sign_p(): the sign-test p-values of datasets that share draws equal sign_boot_p() on the replicates of boot_log2_axes(), on both axes, with an
## observed sign of zero (p = 1), an untested axis (NA) and a second group with almost no counts (zero replicates); par_boot_sign_p() gives the same
## p-values from two processes.
nx <- 150; ny <- 130; NJ <- 3
EX <- replicate(NJ, rlnorm(nx, -0.3, 0.7), simplify = FALSE); EY <- replicate(NJ, rlnorm(ny, -0.3, 0.7), simplify = FALSE)
X <- lapply(EX, function(e) rnbinom(nx, size = 2, mu = 3 * e))
Y <- list(rnbinom(ny, size = 1, mu = 3 * EY[[1]]), rnbinom(ny, size = 2, mu = 4 * EY[[2]]), rnbinom(ny, size = 2, mu = 0.02 * EY[[3]]),
          rnbinom(ny, size = 3, mu = 3 * EY[[1]]))
jx <- c(1, 2, 3, 1)
B <- 60; DX <- replicate(B, sample.int(nx, nx, TRUE), simplify = FALSE); DY <- replicate(B, sample.int(ny, ny, TRUE), simplify = FALSE)
obs <- t(vapply(1:4, function(k) log2_axes(.fit_one(X[[jx[k]]], EX[[jx[k]]]), .fit_one(Y[[k]], EY[[jx[k]]])), numeric(2)))
sg <- sign(obs); sg[!is.finite(obs)] <- NA; sg[2, "mu"] <- 0
draw <- function(b) list(x = DX[[b]], y = DY[[b]])
p <- boot_sign_p(X, EX, Y, EY, jx, sg, draw, B)
ref <- t(vapply(1:4, function(k) {
  r <- boot_log2_axes(X[[jx[k]]], EX[[jx[k]]], DX) - boot_log2_axes(Y[[k]], EY[[jx[k]]], DY)
  c(mu = if (is.na(sg[k, 1])) NA else sign_boot_p(r["mu", ], sg[k, 1]), disp = if (is.na(sg[k, 2])) NA else sign_boot_p(r["disp", ], sg[k, 2]))
}, numeric(2)))
stopifnot("boot_sign_p() must equal sign_boot_p() on the same replicates" = isTRUE(all.equal(unname(p), unname(ref))),
          p[2, "mu"] == 1, is.na(p[3, "disp"]) == is.na(sg[3, "disp"]))
if (.Platform$OS.type == "unix")
  stopifnot("par_boot_sign_p() must not depend on the number of processes" =
              isTRUE(all.equal(par_boot_sign_p(X, EX, Y, EY, jx, sg, draw, B, cores = 2), p)))
cat("boot_sign_p and par_boot_sign_p: pass\n")

## staged_bh_power(): with one stage it is the BH power of the given families; when every later stage returns the earlier p-values the power stays the
## same, and the datasets that reach the second stage are the union over the families of the tests .mc_unsettled() finds unsettled.
nj <- 200; n_alt <- 40
P1 <- cbind(runif(nj), rbeta(nj, 0.3, 4), rbeta(nj, 0.1, 30)); P1[c(5, 50), 2] <- NA
P1[] <- .boot_p(pmax(round(P1 * 1001 / 2 - 1), 0), 1000, 2)                       # on the lattice of 1,000 replicates
mixes <- replicate(5, sample.int(nj, n_alt), simplify = FALSE)
r1 <- staged_bh_power(P1, 1, mixes, function(idx, s) stop("no later stage"), c(1000), 0.05, 0.001)
man <- vapply(2:3, function(q) mean(vapply(mixes, function(m) { qq <- p.adjust(c(P1[, 1], P1[m, q]), "BH"); sum(qq[nj + seq_len(n_alt)] < 0.05, na.rm = TRUE) / n_alt },
                                           numeric(1))), numeric(1))
stopifnot(isTRUE(all.equal(r1$power[2:3], man)), isTRUE(all.equal(r1$power_stage1, r1$power)), is.na(r1$power[1]))
calls <- 0
r2 <- staged_bh_power(P1, 1, mixes, function(idx, s) { calls <<- calls + 1; stopifnot(!anyNA(P1[idx])); P1[idx] }, c(1000, 10000, 1e5), 0.05, 0.001)
need <- matrix(FALSE, nj, 3)
for (q in 2:3) for (m in mixes) {
  mm <- cbind(c(seq_len(nj), m), c(rep(1, nj), rep(q, n_alt)))
  need[mm[.mc_unsettled(P1[mm], rep(1000, nrow(mm)), 2, rep(TRUE, nrow(mm)), 0.001, 0.05), , drop = FALSE]] <- TRUE
}
stopifnot(isTRUE(all.equal(r2$power, r2$power_stage1)), calls == 2, all(r2$reached$datasets[r2$reached$stage == 2] == colSums(need)),
          all(r2$reached$datasets[r2$reached$stage == 3] <= r2$reached$datasets[r2$reached$stage == 2]))
cat("staged_bh_power: pass\n")

## regulation_tests(): cis, trans, cis - trans and the total as signed sums over their groups; zeros on both sides of a contrast give an undefined
## replicate, and a contrast with an infinite estimate (a zero cis-cell Se allele: cis and cis - trans) has no tests while the others keep theirs.
o <- c(psc = 1, pse = 0.5, csc = 0.2, cse = -0.1, tsc = 0.3, tse = 0.25)
reps <- lapply(o, function(v) v + rnorm(500, 0, 0.1)); reps$tse[3] <- -Inf; reps$pse[3] <- -Inf
rt <- regulation_tests(o, reps, log2(1.15))
x_cmt <- (reps$csc - reps$cse) - ((reps$psc - reps$pse) - (reps$tsc - reps$tse))
stopifnot(is.nan(x_cmt[3]), isTRUE(all.equal(rt["cmt", ], c(est = 0.3 - 0.45, p = sign_boot_p(x_cmt, -1), pe = equiv_boot_p(x_cmt, log2(1.15))))),
          isTRUE(all.equal(rt["total", "est"], 0.5)), all(is.na(regulation_tests(replace(o, "cse", -Inf), reps, 0.2)[c("cis", "cmt"), ])),
          !anyNA(regulation_tests(replace(o, "cse", -Inf), reps, 0.2)[c("trans", "total"), ]))
cat("regulation_tests: pass\n")

## power_modes_row(): a row at CLASS.CHI gives the same power table as the same row without the class worlds (their draws use their own seed); the
## worlds carry their effects (cis, trans and total near -log2 ratio where the world puts an effect, near 0 elsewhere); the trans-only world's cis
## contrast is the null world's (both use the cis cells of ratio 1). modes_class_rates(): shares sum to one, and the null world's shares are those
## classify_two_test() gives on the null datasets.
G <- expand.grid(m = 1, p = 1, h = 1, x = 1:2, n = 1, d = 1)
args <- list(ALPHA = 0.05, CHI = c(0.3, 0.47), DEPTH.RATIO = 0.8, DESIGN = data.frame(N.PSC = 120, N.PSE = 100, N.H = 250), EXPOSURE.CV = 0.8,
             GRID = G, MARGIN = c(mu = 0.08, disp = log2(1.15)), MEAN.READS = 8, N.MIX = 5, NI = 40, NJ = 10, PI1 = 0.3, RHO = 0.4, SEED.BASE = 1,
             SIZE = 4, SIZE.RATIO = c(1, 1.15, 2, 4))
a <- do.call(power_modes_row, c(list(i = 2, CLASS.CHI = 0.47), args))
b <- do.call(power_modes_row, c(list(i = 2, CLASS.CHI = 0.3), args))
stopifnot(!is.null(a$tests), is.null(b$tests), isTRUE(all.equal(a$power, b$power)), isTRUE(all.equal(a$sd_null, b$sd_null)))
est <- apply(a$tests[, , , , "est"], c(1, 2, 4), mean, na.rm = TRUE)[, 4, ]           # ratio 4: effect -2 on the log2 scale
stopifnot(abs(est["cis_only", "cis"] + 2) < 0.4, abs(est["cis_only", "trans"]) < 0.4, abs(est["trans_only", "cis"]) < 0.4,
          abs(est["trans_only", "trans"] + 2) < 0.4, abs(est["equal", "total"] + 4) < 0.6, abs(est["equal", "cmt"]) < 0.5,
          isTRUE(all.equal(a$tests["null", 1, , "cis", ], a$tests["trans_only", 2, , "cis", ])))
cr <- modes_class_rates(a$tests, args$SIZE.RATIO, 0.3, 4, seed = 11, keys = data.frame(i = 2, chi = 0.47))
stopifnot(all(abs(tapply(cr$rate, interaction(cr$world, cr$ratio, cr$role, drop = TRUE), sum) - 1) < 1e-12), all(cr$i == 2))
t0 <- a$tests["null", 1, , , ]
man <- classify_two_test(p.adjust(t0[, "cis", "p"], "BH"), p.adjust(t0[, "trans", "p"], "BH"), t0[, "cis", "est"], t0[, "trans", "est"], t0[, "cis", "pe"],
                         t0[, "trans", "pe"], t0[, "cmt", "p"], t0[, "cmt", "pe"], t0[, "cmt", "est"], t0[, "total", "p"], t0[, "total", "pe"],
                         t0[, "total", "est"], .TWO.TEST.LABELS$regulation)$class
man <- table(ifelse(is.na(man), "Unclassified", man)) / length(man)
n0 <- cr[cr$world == "null" & cr$rate > 0, ]
stopifnot(isTRUE(all.equal(setNames(n0$rate, n0$class)[names(man)], c(man), check.attributes = FALSE)))
cat("power_modes_row and modes_class_rates: pass\n")

## power_grid_row(): one small row, staged through three stages, gives the same result on one process and on two; every axis and ratio reports its
## stages, a later stage holds no more datasets than the one before, and the false-positive rate at ratio 1 is a share.
pg <- list(ALPHA = 0.05, CELL.RATIO = 1, EXPOSURE.CV = 0.8, GRID = expand.grid(m = 1, n = 1, p = 1), MEAN.RATIO = c(1, 1.1, 1.5), MEAN.READS = 4,
           N.BOOT.STAGE = c(stage1 = 20, stage3 = 60, stage4 = 120), N.CELLS = 80, N.MIX = 3, NJ = 8, PI1 = 0.3, SEED.BASE = 1, SIZE = 4,
           SIZE.RATIO = c(1, 1.5, 3), STAGE.EPS = 0.001)
g1 <- do.call(power_grid_row, c(list(i = 1), pg))
stopifnot(setequal(names(g1), c("disp", "disp_stage1", "mean", "mean_stage1", "mean_leak", "tested_disp", "tested_mean", "reached")),
          nrow(g1$reached) == 3 * (3 + 3), all(g1$disp >= 0 & g1$disp <= 1, na.rm = TRUE),
          all(tapply(g1$reached$datasets, paste(g1$reached$axis, g1$reached$ratio), function(x) !is.unsorted(rev(x)))))
if (.Platform$OS.type == "unix") stopifnot("power_grid_row() must not depend on CORES" = isTRUE(all.equal(g1, do.call(power_grid_row, c(list(i = 1, CORES = 2), pg)))))
cat("power_grid_row: pass\n")
cat("power_functions_check.R: all checks passed\n")

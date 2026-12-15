###############################################################
### dom_shift_fit_ckpt1.R
### MID6: which curve should carry the hybrid's shared rise in dispersion, the shift that centres the inheritance contrasts? Each gene's dominance contrast of
### log2 phi, d = (log2 phi_Hc + log2 phi_He) / 2 - (log2 phi_Pc + log2 phi_Pe) / 2, is plotted against the per-genome hybrid mean log2 mu_H, and six curves
### are fitted to the genes themselves: a straight line by least squares and by robust regression (the pipeline's shift), a quadratic by least squares, a quadratic by robust regression (bisquare weights, so genes far from
### the shared rise, such as truly dominant genes, pull it little), an exponential decay to a floor, loess and robust loess at spans 0.3 and 0.75, and a
### penalized spline whose smoothness REML chooses (mgcv). Each curve is held at its end values beyond the range of the genes it was fitted to. Overfitting is
### measured by split-half cross-validation: each curve is fitted to a random half of the genes and judged on the other half, MID6.CV.REPS times; a curve
### that chases noise fits its own half better than the held-out half (in-sample against held-out median absolute residual). A curve describes the shift well when its residuals have a median near
### zero in every equal-count decile of log2 mu_H; the check reports each decile's median residual with its SE (1.2533 MAD / sqrt(n)) and flags deciles
### whose median residual lies more than 2 SE from zero, beside the dispersion margin log2(1.15) for scale.
### Two gene sets: all genes, and calibrators chosen by point estimates (|total| < MID6.TAU and |trans| < MID6.TAU on log2 phi), the genes whose parents
### and trans environments do not differ, as MID1 chooses them from the Section 1 checkpoint (the pipeline chooses them by the stage-1 tests).
### Fits: the pipeline's Cox-Reid NB on all cells of each group, offsets of Section 2, the library split correction with the split variances computed from the
### hybrid counts (split_eta()). Genes need phi > 0 and a mean count of at least MID6.MIN.COUNT per cell in all four groups. Section 1 checkpoint only.
### Writes results/checks/MID6_shift_fits.csv (decile residuals), MID6_shift_coef.csv (the quadratic coefficients), MID6_shift_cv.csv (parameters and
### cross-validation), MID6.rds, a row in summary.csv and
### figures/extra/check_MID6_shift_fits.pdf (also drawn on the screen in an interactive session).
###############################################################
library(here); source(here("R", "setup.R")); source(here("R", "functions_checks.R"))
library(parallel); library(MASS)

CHECK.SCRIPT <- "analysis/checks/dom_shift_fit_ckpt1.R"
CORES <- if (.Platform$OS.type == "windows") 1 else max(1, detectCores() - 1)   # mclapply forks, so Windows runs on one core
if (!exists("MID6.MIN.COUNT")) MID6.MIN.COUNT <- 0.1           # minimum mean count per cell in every group
if (!exists("MID6.TAU"))       MID6.TAU       <- 0.25          # log2 threshold on |total| and |trans| of a calibrator
if (!exists("MID6.BINS"))      MID6.BINS      <- 10            # equal-count bins of log2 mu_H for the residual check
if (!exists("MID6.MARGIN"))    MID6.MARGIN    <- log2(1.15)    # the dispersion margin, drawn for scale
if (!exists("MID6.CV.REPS"))   MID6.CV.REPS   <- 20            # random half splits of the cross-validation

stopifnot("dom_shift_fit_ckpt1.R needs the Section 1 checkpoint" = file.exists(ckpt_path(1)))
load(ckpt_path(1))      # MIX.SC, MIX.SE, HYB.SC, HYB.SE
stopifnot(identical(rownames(MIX.SC), rownames(HYB.SC)), identical(rownames(MIX.SE), rownames(MIX.SC)), identical(rownames(HYB.SE), rownames(HYB.SC)))

## Fits of the four groups on all cells: per-genome mean rate and split-corrected phi. Each allele is offset by its own genome's library; the split variance of
## each hybrid cell follows from its share s = L_Hc / L_H and library L_H (split_eta()), as in Section 1.2.
DEPTH.REF <- median(c(colSums(MIX.SC), colSums(MIX.SE)))
LIB.H <- colSums(HYB.SC) + colSums(HYB.SE); ETA.H <- split_eta(colSums(HYB.SC) / LIB.H, LIB.H)
M6.MATS  <- list(Pc = MIX.SC, Pe = MIX.SE, Hc = HYB.SC, He = HYB.SE)
M6.EXPOS <- lapply(M6.MATS, function(m) colSums(m) / DEPTH.REF)
M6.ETA   <- list(Pc = 0, Pe = 0, Hc = ETA.H$Hc, He = ETA.H$He)
M6.GENE.IDS <- rownames(MIX.SC)[Reduce(`&`, lapply(M6.MATS, function(m) rowMeans(m) >= MID6.MIN.COUNT))]
t0 <- Sys.time()
M6.FIT <- lapply(setNames(names(M6.MATS), names(M6.MATS)), function(k) {
  f <- do.call(rbind, mclapply(M6.GENE.IDS, function(g) fit_dispersion(as.numeric(M6.MATS[[k]][g, ]), M6.EXPOS[[k]], M6.ETA[[k]], "NB")[c("mu", "disp")], mc.cores = CORES))
  cbind(mu = f[, "mu"], phi = f[, "disp"])
})
cat(sprintf("Fitted %d genes in 4 groups in %.1f min\n", length(M6.GENE.IDS), as.numeric(difftime(Sys.time(), t0, units = "mins"))))

## Per gene: log2 mu_H, the dominance contrast d of log2 phi, and the total and trans contrasts that choose the calibrators (all hybrid cells, no partition)
M6.GENES <- local({
  lm2 <- sapply(M6.FIT, function(f) log2(f[, "mu"])); lp <- suppressWarnings(sapply(M6.FIT, function(f) log2(f[, "phi"])))
  ok <- rowSums(is.finite(lm2) & is.finite(lp)) == 4
  tot <- lp[, "Pc"] - lp[, "Pe"]; cis <- lp[, "Hc"] - lp[, "He"]
  data.frame(gene = M6.GENE.IDS, x = 0.5 * (lm2[, "Hc"] + lm2[, "He"]), d = 0.5 * (lp[, "Hc"] + lp[, "He"]) - 0.5 * (lp[, "Pc"] + lp[, "Pe"]),
             total = tot, trans = tot - cis, stringsAsFactors = FALSE)[ok, ]
})
M6.GENES$calibrator <- abs(M6.GENES$total) < MID6.TAU & abs(M6.GENES$trans) < MID6.TAU
cat(sprintf("%d genes with phi > 0 in every group; %d calibrators (|total| and |trans| < %.2f)\n", nrow(M6.GENES), sum(M6.GENES$calibrator), MID6.TAU))

## The six curves, each fitted to one gene set and evaluated at x held within the set's range (the end values beyond it). The exponential decay
## d = a + b exp(-c x) is fitted by nls from starting values read off the data; a fit that does not converge is left out and reported.
M6.SETS <- list(all = rep(TRUE, nrow(M6.GENES)), calibrators = M6.GENES$calibrator)
M6.CURVES <- c("line", "robust line", "quadratic", "robust quadratic", "exp decay", "loess 0.3", "robust loess 0.3", "loess 0.75", "robust loess 0.75", "gam")
M6.FITS <- list(); M6.RANGE <- list(); M6.COEF <- NULL
for (st in names(M6.SETS)) {
  dd <- M6.GENES[M6.SETS[[st]], c("x", "d")]; rx <- range(dd$x); M6.RANGE[[st]] <- rx
  fits <- lapply(setNames(M6.CURVES, M6.CURVES), shift_curve_fit, dd = dd)
  M6.FITS[[st]] <- Filter(Negate(is.null), fits)
  for (cv in c("quadratic", "robust quadratic")) { b <- coef(fits[[cv]])
    M6.COEF <- rbind(M6.COEF, data.frame(set = st, curve = cv, intercept = b[[1]], slope = b[[2]], curvature = b[[3]], vertex_x = -b[[2]] / (2 * b[[3]]),
                                         x_min = rx[1], x_max = rx[2], row.names = NULL)) }
  if (is.null(fits[["exp decay"]])) cat(sprintf("exp decay did not converge on %s\n", st))
}

## Residual check: in every equal-count decile of log2 mu_H of the set, the median of d minus the curve, its SE, and whether it lies more than 2 SE from zero
M6.TAB <- do.call(rbind, lapply(names(M6.SETS), function(st) {
  dd <- M6.GENES[M6.SETS[[st]], ]; bin <- cut(dd$x, unique(quantile(dd$x, seq(0, 1, length.out = MID6.BINS + 1))), include.lowest = TRUE, labels = FALSE)
  do.call(rbind, lapply(names(M6.FITS[[st]]), function(cv) { r <- dd$d - shift_curve_predict(M6.FITS[[st]][[cv]], dd$x, M6.RANGE[[st]])
    do.call(rbind, lapply(sort(unique(bin)), function(b) { i <- bin == b
      data.frame(set = st, curve = cv, decile = b, genes = sum(i), x_median = median(dd$x[i]), median_residual = median(r[i]), se = median_se(r[i]),
                 off_by_2se = abs(median(r[i])) > 2 * median_se(r[i]), row.names = NULL) })) }))
}))
M6.SUMMARY <- merge(aggregate(cbind(max_abs_median_residual = abs(median_residual)) ~ set + curve, M6.TAB, max),
                    aggregate(cbind(deciles_off = off_by_2se) ~ set + curve, M6.TAB, sum))
M6.SUMMARY <- M6.SUMMARY[order(M6.SUMMARY$set, match(M6.SUMMARY$curve, M6.CURVES)), ]
cat("\nLargest decile median residual (log2) and deciles more than 2 SE from zero, by curve:\n"); print(M6.SUMMARY, digits = 3, row.names = FALSE)
## Effective number of parameters of each curve, and split-half cross-validation: the median absolute residual on the half each curve was fitted to and on the
## held-out half, averaged over MID6.CV.REPS random splits (seeded). A held-out residual well above the in-sample one marks a curve that follows noise.
M6.CV <- do.call(rbind, lapply(names(M6.SETS), function(st) {
  dd <- M6.GENES[M6.SETS[[st]], c("x", "d")]
  cv <- with_local_seed(SEED.SECTION + 606, replicate(MID6.CV.REPS, { h <- sample(nrow(dd), floor(nrow(dd) / 2)); a <- dd[h, ]; b <- dd[-h, ]
    vapply(M6.CURVES, function(cv) { f <- tryCatch(shift_curve_fit(cv, a), error = function(e) NULL); if (is.null(f)) return(c(NA, NA))
      c(median(abs(a$d - shift_curve_predict(f, a$x, range(a$x)))), median(abs(b$d - shift_curve_predict(f, b$x, range(a$x))))) }, numeric(2)) }))
  data.frame(set = st, curve = M6.CURVES, parameters = vapply(M6.CURVES, function(cv) if (is.null(M6.FITS[[st]][[cv]])) NA_real_ else shift_curve_df(M6.FITS[[st]][[cv]]), numeric(1)),
             mad_in_sample = apply(cv[1, , , drop = FALSE], 2, mean, na.rm = TRUE), mad_held_out = apply(cv[2, , , drop = FALSE], 2, mean, na.rm = TRUE), row.names = NULL)
}))
M6.CV$held_out_excess <- M6.CV$mad_held_out - M6.CV$mad_in_sample
cat("\nEffective parameters and split-half cross-validation (median absolute residual, log2):\n"); print(M6.CV, digits = 3, row.names = FALSE)
cat("\nQuadratic coefficients (vertex_x: where the quadratic turns; inside [x_min, x_max] means it turns back within the data):\n"); print(M6.COEF, digits = 3, row.names = FALSE)

## Figure: for each gene set, the genes with the six curves (left) and each curve's decile median residuals with +-2 SE (right), the margin dashed for scale
M6.COL <- setNames(c("grey30", "black", "#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e", "#e6ab02", "#a6761d", "#1f78b4"), M6.CURVES)
dir.create(CHECK.FIG.DIR, recursive = TRUE, showWarnings = FALSE)
M6.PDF <- file.path(CHECK.FIG.DIR, "check_MID6_shift_fits.pdf")
if (interactive()) dev.new(width = 12, height = 9, noRStudioGD = FALSE) else pdf(M6.PDF, width = 12, height = 9, useDingbats = FALSE)
par(mfrow = c(2, 2), mar = c(4, 4.2, 2.5, 1), mgp = c(2.2, 0.6, 0))
for (st in names(M6.SETS)) {
  dd <- M6.GENES[M6.SETS[[st]], ]; xs <- seq(min(dd$x), max(dd$x), length.out = 300)
  plot(dd$x, dd$d, pch = 16, cex = 0.3, col = adjustcolor("grey40", 0.3), ylim = quantile(dd$d, c(0.01, 0.99)), xlab = expression(log[2] ~ mu[H]),
       ylab = expression(Delta[dom] ~ (log[2] ~ phi)), main = sprintf("%s (%d genes)", st, nrow(dd)))
  abline(h = 0, lty = 3)
  for (cv in names(M6.FITS[[st]])) lines(xs, shift_curve_predict(M6.FITS[[st]][[cv]], xs, M6.RANGE[[st]]), col = M6.COL[[cv]], lwd = 2)
  legend("topright", legend = names(M6.FITS[[st]]), col = M6.COL[names(M6.FITS[[st]])], lwd = 2, bty = "n", cex = 0.75)
  tb <- M6.TAB[M6.TAB$set == st, ]; yl <- range(c(tb$median_residual - 2 * tb$se, tb$median_residual + 2 * tb$se, -MID6.MARGIN, MID6.MARGIN))
  plot(NA, xlim = range(tb$x_median), ylim = yl, xlab = expression("decile median of " * log[2] ~ mu[H]), ylab = "median residual (log2)",
       main = sprintf("%s: residuals by decile (+-2 SE)", st))
  abline(h = 0, lty = 3); abline(h = c(-1, 1) * MID6.MARGIN, lty = 2, col = "grey60")
  off <- seq(-0.06, 0.06, length.out = length(M6.CURVES)) * diff(range(tb$x_median))
  for (j in seq_along(M6.CURVES)) { t <- tb[tb$curve == M6.CURVES[j], ]; if (!nrow(t)) next
    xx <- t$x_median + off[j]; segments(xx, t$median_residual - 2 * t$se, xx, t$median_residual + 2 * t$se, col = M6.COL[[M6.CURVES[j]]])
    points(xx, t$median_residual, pch = 16, cex = 0.8, col = M6.COL[[M6.CURVES[j]]]) }
}
if (interactive()) { dev.copy(pdf, M6.PDF, width = 12, height = 9, useDingbats = FALSE); dev.off() } else dev.off()
cat(sprintf("\nFigure written to %s\n", normalizePath(M6.PDF, winslash = "/")))

dir.create(CHECK.DIR, recursive = TRUE, showWarnings = FALSE)
write.csv(M6.TAB, file.path(CHECK.DIR, "MID6_shift_fits.csv"), row.names = FALSE)
write.csv(M6.COEF, file.path(CHECK.DIR, "MID6_shift_coef.csv"), row.names = FALSE)
write.csv(M6.CV, file.path(CHECK.DIR, "MID6_shift_cv.csv"), row.names = FALSE)
check_save("MID6", list(table = M6.TAB, summary = M6.SUMMARY, coef = M6.COEF, cv = M6.CV, genes = M6.GENES,
                        settings = list(min_count = MID6.MIN.COUNT, tau = MID6.TAU, bins = MID6.BINS, margin = MID6.MARGIN, cv_reps = MID6.CV.REPS)), "run",
           headline = sprintf("%s, %s: largest decile median residual %.2f, %d deciles beyond 2 SE", M6.SUMMARY$set, M6.SUMMARY$curve,
                              M6.SUMMARY$max_abs_median_residual, M6.SUMMARY$deciles_off),
           mc_error = "point estimates; SE of a median 1.2533 MAD / sqrt(n)", script = CHECK.SCRIPT)

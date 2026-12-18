###############################################################
### functions_power.R
### Functions for the power analysis (Section 10), sourced by
### power_analysis.R and by the SLURM cluster scripts power_grid.R
### and power_modes_grid.R after functions.R, whose .fit_one(),
### sign_boot_p(), equiv_boot_p(), .mc_unsettled() and
### classify_two_test() they build on. Unit checks:
### analysis/power_functions_check.R.
###
### Outline (function name - purpose):
###     open_grid_pdf() - Opens a PDF sized to the panel grid it is about to hold, with tight margins throughout.
###     plot_lines() - Plots one line per column of a matrix against a shared x vector, with reference lines at power 0.05 and 0.8.
###     legend_page() - One legend page mapping each line color to the value it represents.
###     power_line_figure() - Multi-panel PDF of power curves from the POWER array: one panel per (outer, inner) pair, one line per series value, with a legend page.
###     power_heatmap_pdf() - PDF of heatmaps over mean reads x cell count, one panel per burst-frequency SIZE.
###     colorbar_pdf() - PDF of the horizontal colour bar of a heatmap.
###     power_grid_row() - staged BH power of one grid row i (mean reads x cell count x burst-frequency size) on the dispersion axis over the SIZE.RATIO sweep and on the mean axis over the MEAN.RATIO sweep, with the bootstrap sign test and the pipeline's staging.
###     boot_sign_p() - Bootstrap sign-test p-values on both axes of many two-group datasets that share one set of draws.
###     par_boot_sign_p() - boot_sign_p() spread over forked processes, grouped by reference dataset.
###     staged_bh_power() - BH power when each dataset gets the replicates of the staged bootstrap (.mc_unsettled() in every BH family), with the datasets that reached each stage.
###     log2_axes() - log2 mean and dispersion of a fit, or of the contrast of two fits; a failed fit counts as zero.
###     boot_log2_axes() - log2 mean and dispersion of every bootstrap replicate of one group.
###     pair_gamma() - The partner allele's unit-mean gamma factor in a shared-gamma pair: exact Gamma(size) marginal, shared shape rho x the smaller size.
###     paired_alleles_check() - Checks the paired-allele generator: the gamma law and correlation of the latent factors, and the NB dispersion, log2 effect and covariance recovered from the counts.
###     bh_power() - Power at a Benjamini-Hochberg FDR from the p-values of null and alternative datasets; untested datasets are outside the family and count as not called.
###     power_modes_row() - power of the cis and trans contrasts for one grid row, on paired-allele hybrid data (exact NB alleles, equal true effects), with the bootstrap sign test and the equivalence test on the mean and the dispersion; at CLASS.CHI also the regulation tests of four coherent worlds (null, cis only, trans only, equal).
###     regulation_tests() - Estimate, sign-test and equivalence p-values of cis, trans, cis - trans and the total of one simulated gene.
###     modes_class_rates() - Shares of the two-test regulatory classes of the simulated genes of each world, with BH over families of null and effect datasets.
###     mde_interp() - Smallest log2 effect at which a power curve reaches a target, by linear interpolation.
###     chi_cross_group() - The partition fraction chi at which cis and trans reach equal power on one grid point, interpolated over chi.
###############################################################

## ============================================================
## Panel layout and power-curve figures (power_analysis.R)
## ============================================================
## Every power figure shares one compact panel layout, so the grids drawn
## over different pairs of axes read the same way.

## Opens a PDF sized to the nr x nc panel grid it is about to hold.
## Margins and label spacing (mgp) are set tight throughout, so every
## power-analysis figure shares the same compact panel layout.
open_grid_pdf <- function(file, nr, nc, panel_w = 2.3, panel_h = 2.3, mar = c(3, 3, 2, 1), mgp = c(1.6, 0.5, 0)) {
  pdf(file, width = nc * panel_w, height = nr * panel_h, useDingbats = FALSE)
  par(mfrow = c(nr, nc), mar = mar, mgp = mgp)
}

## Plots one line per column of `mat` against `xv`, using a color ramp
## sized to ncol(mat). Reference lines at power 0.05 (nominal false
## positive rate) and 0.8 (the power target of the minimum detectable
## ratios) give every panel the same visual anchor regardless of which
## quantity is on the x-axis.
plot_lines <- function(xv, mat, xlab = "", ylab = "Power", main = "", show_axes = TRUE, lwd = 1.4, x_at = NULL, x_labels = NULL) {
  cols <- colorRampPalette(POWER.COLOR)(ncol(mat))
  plot(xv, mat[, 1], type = "l", lwd = lwd, col = cols[1], ylim = c(0, 1), xlab = if (show_axes && is.null(x_at)) xlab else "", ylab = if (show_axes) ylab else "", xaxt = if (!is.null(x_at) || !show_axes) "n" else "s", yaxt = if (show_axes) "s" else "n", main = main, cex.main = 0.8)
  abline(h = 0.05, col = COLOR.ACCENT, lty = 2)
  abline(h = 0.8, col = COLOR.ACCENT, lty = 3)
  if (ncol(mat) > 1) for (k in 2:ncol(mat)) lines(xv, mat[,k], lwd = lwd, col = cols[k])
  ## x_at and x_labels give exact tick positions and real-valued labels for a
  ## log-scaled axis (e.g. log2(SIZE.RATIO) with SIZE.RATIO as labels)
  if (!is.null(x_at)) {
    axis(1, at = x_at, labels = x_labels, cex.axis = 0.55, las = 2)
    title(xlab = xlab, mgp = c(2.6,1,0), cex.lab = 0.75)
  }
  invisible(cols)
}

## One legend page appended after a grid of panels, mapping each line
## color to the value it represents.
legend_page <- function(labels, title) {
  cols <- colorRampPalette(POWER.COLOR)(length(labels))
  plot.new()
  legend("center", legend = labels, col = cols, lwd = 2, title = title, ncol = ceiling(length(labels)/15), bty = "n", cex = 0.9)
}

## power_line_figure: one multi-panel PDF of power curves from the POWER array (dimensions M mean reads, N cell
## count, P burst-frequency SIZE, Q SIZE.RATIO; grid holds the value of each dimension). Panels run over the
## outer and inner dimension; every panel draws one line per value of the series dimension against the x
## dimension, with the remaining two dimensions fixed at the panel's values. main_fmt is a sprintf format whose
## %1$s is the outer and %2$s the inner value. The figure ends with a legend page (legend_labels, legend_title).
## Plain style (styled = NULL) lets plot_lines() draw the axes (xlab; ticks = TRUE puts exact tick labels on the
## log-scaled axis). Styled panels draw percent labels on the y axis and a custom x axis described by
## styled = list(at, labels, cex_axis, mgp, xlab, xlab_mgp, xlab_cex[, las, tcl]). The PDF has one row per outer
## value and one column per inner value.
power_line_figure <- function(file, power, grid, outer, inner, x, series, main_fmt, legend_labels, legend_title,
                              log_x = TRUE, xlab = "", ticks = FALSE, styled = NULL, mar = c(3, 3, 2, 1)) {
  dim_ix <- c(M = 1, N = 2, P = 3, Q = 4)
  open_grid_pdf(file.path(FIGURE.DIR, "extended", file), nr = length(grid[[outer]]), nc = length(grid[[inner]]), mar = mar)
  on.exit(dev.off(), add = TRUE)
  xv <- if (log_x) log2(grid[[x]]) else grid[[x]]
  for (o in seq_along(grid[[outer]])) {
    for (i in seq_along(grid[[inner]])) {
      idx <- list(M = TRUE, N = TRUE, P = TRUE, Q = TRUE)
      idx[[outer]] <- o; idx[[inner]] <- i
      sl  <- do.call(`[`, c(list(power), unname(idx)))
      mat <- if (dim_ix[[x]] > dim_ix[[series]]) t(sl) else sl
      main <- sprintf(main_fmt, grid[[outer]][o], grid[[inner]][i])
      if (is.null(styled)) {
        if (ticks) plot_lines(xv, mat, xlab = xlab, ylab = "Power", main = main, x_at = xv, x_labels = grid[[x]])
        else plot_lines(xv, mat, xlab = xlab, ylab = "Power", main = main)
      } else {
        plot_lines(xv, mat, show_axes = FALSE)
        axis(2, at = c(0, 0.2, 0.4, 0.6, 0.8, 1.0), las = 1, labels = c("0%", "20%", "40%", "60%", "80%", "100%"), cex.axis = 0.6, mgp = c(3, 0.6, 0))
        title(ylab = "Power", mgp = c(2, 1, 0))
        do.call(axis, c(list(1, at = styled$at, labels = styled$labels, cex.axis = styled$cex_axis, mgp = styled$mgp), styled[intersect(c("las", "tcl"), names(styled))]))
        title(xlab = styled$xlab, mgp = styled$xlab_mgp, cex.lab = styled$xlab_cex)
        title(main = main, cex.main = 0.8, line = 0.2)
      }
    }
  }
  legend_page(legend_labels, legend_title)
}

## power_heatmap_pdf: one PDF (FIGURE.DIR/extended/file) of heatmaps, one panel per slice arr[, , p], each drawn over
## log2 mean reads (x, labelled by mean_reads) and cell count (y, n_cells) on the colour scale cols over zlim, two
## panels per row. mains holds one title per panel. With contour_at, a white contour marks that level in every panel
## whose values lie on both sides of it.
power_heatmap_pdf <- function(file, arr, mean_reads, n_cells, zlim, cols, mains, cex_main, contour_at = NULL) {
  stopifnot(length(dim(arr)) == 3, dim(arr)[1] == length(mean_reads), dim(arr)[2] == length(n_cells), length(mains) == dim(arr)[3])
  open_grid_pdf(file.path(FIGURE.DIR, "extended", file), ceiling(dim(arr)[3] / 2), 2, panel_w = 3.4, panel_h = 3.2)
  on.exit(dev.off(), add = TRUE)
  for (p in seq_len(dim(arr)[3])) {
    mat <- arr[, , p]
    image(log2(mean_reads), n_cells, mat, zlim = zlim, col = cols,
          xaxt = "n", yaxt = "n", xlab = "Mean Reads per Cell", ylab = "Sc Cell Count", main = mains[p], cex.main = cex_main)
    axis(1, at = log2(mean_reads), labels = mean_reads, las = 2, cex.axis = 0.55)
    axis(2, at = n_cells, labels = n_cells, cex.axis = 0.65)
    if (!is.null(contour_at) && any(mat >= contour_at, na.rm = TRUE) && any(mat < contour_at, na.rm = TRUE))
      contour(log2(mean_reads), n_cells, mat, levels = contour_at, add = TRUE, col = "white", lwd = 1.5, labcex = 0.6)
  }
}

## colorbar_pdf: the horizontal colour bar of a heatmap, one PDF (extended/file, through fig_pdf()): the colours cols
## spread over zlim, with tick labels `labels` at `at`.
colorbar_pdf <- function(file, zlim, cols, xlab, at, labels, cex_axis = 1) {
  fig_pdf(file.path("extended", file), 4, 1.3, useDingbats = TRUE)
  on.exit(dev.off(), add = TRUE)
  par(mar = c(2.2, 1, 1, 1))
  z <- seq(zlim[1], zlim[2], length.out = 100)
  image(z, 1, matrix(z, ncol = 1), col = cols, axes = FALSE, xlab = xlab, ylab = "")
  axis(1, at = at, labels = labels, cex.axis = cex_axis)
}

## ============================================================
## Simulation of one grid row (the cluster script power_grid.R)
## ============================================================

## power_grid_row: power of one grid row i (mean reads x cell count x burst-frequency size) for the two axes the pipeline tests on a two-group contrast
## (Methods: Tests of contrasts), with the staged bootstrap of Section 2.3. The reference (Sc) group has N.CELLS cells with NB size SIZE at MEAN.READS; the
## second group has round(N.CELLS * CELL.RATIO) cells and comes in two sweeps:
##   dispersion sweep  size SIZE / SIZE.RATIO at the same mean (the log2 dispersion contrast carries the effect, the log2 mean contrast none);
##   mean sweep        mean MEAN.READS x MEAN.RATIO at the same size (the log2 mean contrast carries the effect).
## Ratio 1 of both sweeps is the same null dataset. Exposures and the stage-1 bootstrap index sets are seeded by the cell count alone, so rows that share a
## cell count draw identical sequences; the counts use the row's own seed, drawn in the order ratio by ratio and dataset by dataset, and the reference group's
## counts and fit are drawn once per dataset and reused across both sweeps, so each sweep isolates the effect of its ratio. Every replicate resamples each
## group's cells with replacement and refits it with .fit_one() (the mean is the ratio estimate, a failed refit counts as a zero dispersion, and a zero is
## -Inf on the log2 scale); the p-value is the bootstrap sign test (boot_sign_p(), the formula of sign_boot_p()). A dataset whose observed log2 contrast is
## not finite (a zero mean, or a zero or failed dispersion fit, in either group) has no p-value on that axis.
## Staging (staged_bh_power()): every dataset gets N.BOOT.STAGE[1] replicates; in each BH family (the null datasets pooled with a share PI1 of alternatives,
## N.MIX random mixtures as in bh_power()) a dataset continues to N.BOOT.STAGE[2] fresh replicates, and then to N.BOOT.STAGE[3], while its Clopper-Pearson
## bound at level 1 - STAGE.EPS meets the band of the family's BH cutoff (.mc_unsettled(), the rule of stage_unsettled()). The later stages draw their
## index sets replicate by replicate from seeds keyed by cell count and stage (base x DRAW.SEED.STRIDE + b, as plan_draw() does), shared by every dataset
## of the row as one draw plan serves every gene. The two axes are staged separately, as the pipeline stages its mean and dispersion families.
## Returns a list: disp and mean, the staged BH power per ratio of each sweep (at ratio 1 the false-positive rate at p < ALPHA among the tested datasets,
## from the stage-1 p-values); disp_stage1 and mean_stage1, the BH power from the stage-1 p-values in the same mixtures; mean_leak, the rate of p < ALPHA of
## the log2 mean contrast in the dispersion sweep, where the mean carries no effect (a second false-positive rate at every SIZE.RATIO); tested_disp and
## tested_mean, the share of datasets with a p-value; reached, the datasets of each ratio and axis that reached each stage (stage 1: those with a p-value),
## with unsettled_last, the family members still unsettled after the last stage (mean over the mixtures). CORES sets the processes that share the
## replicates of a row (par_boot_sign_p()); the results do not depend on it.
power_grid_row <- function(i, ALPHA, CELL.RATIO, EXPOSURE.CV, GRID, MEAN.RATIO, MEAN.READS, N.BOOT.STAGE, N.CELLS, N.MIX, NJ, PI1, SEED.BASE,
                           SIZE, SIZE.RATIO, STAGE.EPS, CORES = 1) {
  stopifnot(is.numeric(N.BOOT.STAGE), length(N.BOOT.STAGE) >= 1, all(N.BOOT.STAGE >= 1), !is.unsorted(N.BOOT.STAGE, strictly = TRUE),
            all(N.BOOT.STAGE < DRAW.SEED.STRIDE), sum(SIZE.RATIO == 1) == 1, all(SIZE.RATIO > 0), sum(MEAN.RATIO == 1) == 1, all(MEAN.RATIO > 0),
            is.numeric(STAGE.EPS), length(STAGE.EPS) == 1, STAGE.EPS > 0, STAGE.EPS < 1, NJ >= 2, PI1 > 0, PI1 < 1)
  row <- GRID[i, ]
  MEAN.READS.X <- MEAN.READS[row$m]
  N.SC.X       <- N.CELLS[row$n]
  N.SE.X       <- round(N.SC.X * CELL.RATIO)
  SIZE.1.X     <- SIZE[row$p]
  NI <- N.BOOT.STAGE[[1]]
  nq <- length(SIZE.RATIO); nr <- length(MEAN.RATIO)
  i0 <- which(SIZE.RATIO == 1); r0 <- which(MEAN.RATIO == 1)

  set.seed(SEED.BASE + 1e6 + row$n)  # shared draws, keyed only by cell count
  sdlog <- sqrt(log(1 + EXPOSURE.CV^2))
  EXPO.X.LIST <- replicate(NJ, rlnorm(N.SC.X, meanlog = -0.5*sdlog^2, sdlog = sdlog), simplify = FALSE)
  EXPO.Y.LIST <- replicate(NJ, rlnorm(N.SE.X, meanlog = -0.5*sdlog^2, sdlog = sdlog), simplify = FALSE)
  BOOT.X <- replicate(NI, sample.int(N.SC.X, N.SC.X, replace = TRUE), simplify = FALSE)   # stage-1 bootstrap draws, shared by every dataset of the row
  BOOT.Y <- replicate(NI, sample.int(N.SE.X, N.SE.X, replace = TRUE), simplify = FALSE)

  set.seed(SEED.BASE + i)  # row-specific draws (X depends on m, p, n)
  X.LIST <- FA.LIST <- vector("list", NJ)
  for (j in seq_len(NJ)) {
    X.LIST[[j]]  <- rnbinom(n = N.SC.X, size = SIZE.1.X, mu = MEAN.READS.X*EXPO.X.LIST[[j]])
    FA.LIST[[j]] <- .fit_one(X.LIST[[j]], EXPO.X.LIST[[j]])                     # shared across both sweeps
  }
  ## Dispersion sweep: the second group at size SIZE / SIZE.RATIO; observed log2 mean and dispersion contrasts
  Y.D <- matrix(list(), NJ, nq)
  OBS.D <- array(NA_real_, c(NJ, nq, 2), dimnames = list(NULL, NULL, c("mu", "disp")))
  for (qi in seq_len(nq)) for (j in seq_len(NJ)) {
    Y.D[[j, qi]] <- rnbinom(n = N.SE.X, size = SIZE.1.X / SIZE.RATIO[qi], mu = MEAN.READS.X*EXPO.Y.LIST[[j]])
    OBS.D[j, qi, ] <- log2_axes(FA.LIST[[j]], .fit_one(Y.D[[j, qi]], EXPO.Y.LIST[[j]]))
  }
  ## Mean sweep: the second group at mean MEAN.READS x MEAN.RATIO and size SIZE; ratio 1 is the null dataset of the dispersion sweep
  Y.M <- matrix(list(), NJ, nr)
  OBS.M <- matrix(NA_real_, NJ, nr)
  for (ri in seq_len(nr)) for (j in seq_len(NJ)) {
    Y.M[[j, ri]] <- if (ri == r0) Y.D[[j, i0]] else rnbinom(n = N.SE.X, size = SIZE.1.X, mu = MEAN.READS.X * MEAN.RATIO[ri] * EXPO.Y.LIST[[j]])
    OBS.M[j, ri] <- log2(FA.LIST[[j]][["mu"]]) - log2(sum(Y.M[[j, ri]]) / sum(EXPO.Y.LIST[[j]]))
  }
  OBS.D[!is.finite(OBS.D)] <- NA_real_; OBS.M[!is.finite(OBS.M)] <- NA_real_   # no log2 estimate, no test

  ## The draws of stage s: the stage-1 lists, or replicate b of a later stage from its own seed (keyed by cell count and stage, as a draw plan)
  stage_draw <- function(s) {
    if (s == 1) return(function(b) list(x = BOOT.X[[b]], y = BOOT.Y[[b]]))
    bx <- SEED.BASE + 1000 + 100 * row$n + 10 * s + 1; by <- bx + 1
    stopifnot((by + 1) * DRAW.SEED.STRIDE < 2^31 - 1)
    function(b) list(x = with_local_seed(bx * DRAW.SEED.STRIDE + b, sample.int(N.SC.X, N.SC.X, replace = TRUE)),
                     y = with_local_seed(by * DRAW.SEED.STRIDE + b, sample.int(N.SE.X, N.SE.X, replace = TRUE)))
  }
  ## p-values of the datasets idx (rows: dataset, ratio) of one sweep (counts Ys, observed contrasts obs, NJ x ratio x axis) at stage s, on the axes ax
  sweep_p <- function(idx, s, Ys, obs, ax) {
    sg <- matrix(NA_real_, nrow(idx), 2, dimnames = list(NULL, c("mu", "disp")))
    for (a in ax) sg[, a] <- sign(obs[cbind(idx, match(a, c("mu", "disp")))])
    par_boot_sign_p(X.LIST, EXPO.X.LIST, Ys[idx], EXPO.Y.LIST, idx[, 1], sg, stage_draw(s), N.BOOT.STAGE[[s]], CORES)
  }
  OBS.MA <- array(c(OBS.M, rep(NA_real_, length(OBS.M))), c(NJ, nr, 2))       # the mean sweep's contrasts in the layout of OBS.D
  all_d <- which(matrix(TRUE, NJ, nq), arr.ind = TRUE)
  P1.D <- sweep_p(all_d, 1, Y.D, OBS.D, c("mu", "disp"))
  P1.M <- matrix(sweep_p(which(matrix(TRUE, NJ, nr), arr.ind = TRUE), 1, Y.M, OBS.MA, "mu")[, "mu"], NJ, nr)
  P1.LEAK <- matrix(P1.D[, "mu"], NJ, nq)
  P1.D <- matrix(P1.D[, "disp"], NJ, nq)

  ## The BH families: N.MIX random mixtures of the null datasets with a share PI1 of alternatives, shared by both sweeps and every ratio
  n_alt <- min(NJ, round(NJ * PI1 / (1 - PI1)))
  if (n_alt < 1) stop(sprintf("power_grid_row(): PI1 = %g gives no alternative among %d datasets", PI1, NJ))
  MIXES <- with_local_seed(SEED.BASE + 3e6 + i, replicate(N.MIX, sample.int(NJ, n_alt), simplify = FALSE))
  SD <- staged_bh_power(P1.D, i0, MIXES, function(idx, s) sweep_p(idx, s, Y.D, OBS.D, "disp")[, "disp"], N.BOOT.STAGE, ALPHA, STAGE.EPS)
  SM <- staged_bh_power(P1.M, r0, MIXES, function(idx, s) sweep_p(idx, s, Y.M, OBS.MA, "mu")[, "mu"], N.BOOT.STAGE, ALPHA, STAGE.EPS)
  type1 <- function(p) mean(p < ALPHA, na.rm = TRUE)
  list(disp = replace(SD$power, i0, type1(P1.D[, i0])), disp_stage1 = replace(SD$power_stage1, i0, type1(P1.D[, i0])),
       mean = replace(SM$power, r0, type1(P1.M[, r0])), mean_stage1 = replace(SM$power_stage1, r0, type1(P1.M[, r0])),
       mean_leak = apply(P1.LEAK, 2, type1), tested_disp = colMeans(!is.na(P1.D)), tested_mean = colMeans(!is.na(P1.M)),
       reached = rbind(data.frame(axis = "disp", ratio = SIZE.RATIO[SD$reached$q], SD$reached[-1]),
                       data.frame(axis = "mean", ratio = MEAN.RATIO[SM$reached$q], SM$reached[-1])))
}

## boot_sign_p: bootstrap sign-test p-values of many two-group datasets that share one set of draws, as every gene shares a stage's draw plan in the
## pipeline. X and EX list the reference groups' counts and exposures by reference index, Y the second group's counts of each of the K datasets, EY the
## second group's exposures by reference index, jx the reference index of each dataset (its exposures are EY[[jx]]), and sgn a K x 2 matrix (columns mu,
## disp) of the signs of the observed log2 contrasts, NA on an axis not tested. draw(b) returns the index sets (x, y) of replicate b of B. Each replicate's
## contrast is log2 axis of the reference minus that of the second group: the mean is the ratio estimate sum(y) / sum(e), so the mean axis needs no fit,
## and the dispersion is refitted with .fit_one() (log2_axes(): a failed refit counts as zero). n0 counts the replicates at or beyond zero on the null side,
## an undefined replicate (NaN) included, and p = min(1, 2 (1 + n0) / (1 + B)), as sign_boot_p() does; an observed sign of zero gives p = 1. Returns a
## K x 2 matrix of p-values, NA where sgn is NA.
boot_sign_p <- function(X, EX, Y, EY, jx, sgn, draw, B) {
  K <- length(Y)
  stopifnot(is.list(X), is.list(Y), length(jx) == K, is.matrix(sgn), nrow(sgn) == K, identical(colnames(sgn), c("mu", "disp")), is.function(draw),
            is.numeric(B), length(B) == 1, B >= 1)
  use <- !is.na(sgn) & sgn != 0
  n0 <- matrix(0, K, 2, dimnames = list(NULL, c("mu", "disp")))
  km <- which(use[, "mu"]); kd <- which(use[, "disp"])
  jm <- unique(jx[km]); jd <- unique(jx[kd])
  for (b in seq_len(B)) {
    d <- draw(b)
    if (length(km)) {
      ax <- vapply(jm, function(j) log2(sum(X[[j]][d$x]) / sum(EX[[j]][d$x])), numeric(1))
      ey <- vapply(jm, function(j) sum(EY[[j]][d$y]), numeric(1))
      ay <- vapply(km, function(k) sum(Y[[k]][d$y]), numeric(1))
      jj <- match(jx[km], jm)
      x <- ax[jj] - log2(ay / ey[jj])
      n0[km, "mu"] <- n0[km, "mu"] + (is.na(x) | x * sgn[km, "mu"] <= 0)
    }
    if (length(kd)) {
      ax <- vapply(jd, function(j) log2_axes(.fit_one(X[[j]][d$x], EX[[j]][d$x]))[["disp"]], numeric(1))
      ay <- vapply(kd, function(k) log2_axes(.fit_one(Y[[k]][d$y], EY[[jx[k]]][d$y]))[["disp"]], numeric(1))
      x <- ax[match(jx[kd], jd)] - ay
      n0[kd, "disp"] <- n0[kd, "disp"] + (is.na(x) | x * sgn[kd, "disp"] <= 0)
    }
  }
  p <- n0
  p[] <- .boot_p(n0, B, 2)
  p[!use] <- NA_real_
  p[!is.na(sgn) & sgn == 0] <- 1
  p
}

## par_boot_sign_p: boot_sign_p() spread over `cores` forked processes (parallel::mclapply()), the datasets grouped by their reference index so that each
## reference group is refitted in one process only. Every process reads the same draws (draw(b) is a fixed list or a seeded draw), so the p-values do not
## depend on the number of processes. A failed process stops with its message. cores = 1 calls boot_sign_p() directly.
par_boot_sign_p <- function(X, EX, Y, EY, jx, sgn, draw, B, cores = 1) {
  stopifnot(is.numeric(cores), length(cores) == 1, cores >= 1)
  uj <- unique(jx)
  if (cores == 1 || length(uj) < 2) return(boot_sign_p(X, EX, Y, EY, jx, sgn, draw, B))
  chunk <- ((match(jx, uj) - 1) %% min(length(uj), 4 * cores)) + 1          # reference groups dealt round-robin into chunks, four per process
  ks <- split(seq_along(jx), chunk)
  res <- parallel::mclapply(ks, function(k) boot_sign_p(X, EX, Y[k], EY, jx[k], sgn[k, , drop = FALSE], draw, B), mc.cores = cores, mc.preschedule = FALSE)
  bad <- vapply(res, function(r) inherits(r, "try-error") || !is.matrix(r), logical(1))
  if (any(bad)) stop("par_boot_sign_p(): a process failed: ", paste(unique(vapply(res[bad], function(r) as.character(r)[1], character(1))), collapse = "; "))
  p <- matrix(NA_real_, length(jx), 2, dimnames = list(NULL, c("mu", "disp")))
  for (c_ in seq_along(ks)) p[ks[[c_]], ] <- res[[c_]]
  p
}

## staged_bh_power: BH power when each dataset gets the replicates the staged bootstrap of Section 2.3 would give it (Methods: Bootstrap tests of
## significance). P1 holds the stage-1 p-values (datasets x ratios, NA where untested), column i0 the null datasets; mixes lists the alternatives of each
## BH family (the null datasets pooled with mixes[[k]] of one ratio's datasets, as bh_power() pools them); stage_p(idx, s) returns the p-values at stage s
## of the datasets idx (rows: dataset, ratio), from B[s] fresh replicates; alpha is the BH level and eps the Monte Carlo error level (STAGE.EPS). Within
## every family the rule of stage_unsettled() decides who continues: a member at the last stage reached whose Clopper-Pearson bound meets the band of the
## family's BH cutoff (.mc_unsettled()) gets the next stage, and the cutoff is recomputed after each stage. A dataset's p-value at a stage is computed once
## and serves every family it continues in; in a family where it does not continue it keeps its earlier p-value. Returns power (per ratio, the mean over
## the families of the share of alternatives called at q < alpha, an untested alternative counting as not called; NA at i0), power_stage1 (the same from
## the stage-1 p-values), and reached: for each ratio q and stage, the datasets with a p-value at that stage (at stage 1 the tested ones) and, at the last
## stage, unsettled_last, the family members whose bound still meets the band (mean over the families).
staged_bh_power <- function(P1, i0, mixes, stage_p, B, alpha, eps) {
  nj <- nrow(P1); nq <- ncol(P1); ns <- length(B)
  stopifnot(is.matrix(P1), length(i0) == 1, i0 >= 1, i0 <= nq, is.list(mixes), length(mixes) >= 1, is.function(stage_p), is.numeric(B), ns >= 1,
            !is.unsorted(B, strictly = TRUE), is.numeric(alpha), length(alpha) == 1, alpha > 0, alpha < 1, is.numeric(eps), length(eps) == 1, eps > 0, eps < 1)
  n_alt <- length(mixes[[1]])
  stopifnot(n_alt >= 1, all(lengths(mixes) == n_alt), all(unlist(mixes) %in% seq_len(nj)))
  P <- c(list(P1), replicate(ns - 1, matrix(NA_real_, nj, nq), simplify = FALSE))   # p-value of every dataset at every stage, filled on demand
  alts <- setdiff(seq_len(nq), i0)
  mem <- function(k, q) cbind(c(seq_len(nj), mixes[[k]]), c(rep(i0, nj), rep(q, n_alt)))   # the members of family k at ratio q: (dataset, ratio)
  member_p <- function(m, st) { p <- rep(NA_real_, nrow(m)); for (s in unique(st)) { w <- st == s; p[w] <- P[[s]][m[w, , drop = FALSE]] }; p }
  ST <- lapply(alts, function(q) matrix(1L, nj + n_alt, length(mixes)))   # the stage of every member in every family
  all_m <- rep(TRUE, nj + n_alt)
  for (s in seq_len(ns)[-1]) {
    need <- matrix(FALSE, nj, nq)
    for (a in seq_along(alts)) for (k in seq_along(mixes)) {
      m <- mem(k, alts[a]); st <- ST[[a]][, k]
      u <- .mc_unsettled(member_p(m, st), B[st], 2, all_m, eps, alpha) & st == s - 1
      need[m[u, , drop = FALSE]] <- TRUE
      ST[[a]][u, k] <- s
    }
    idx <- which(need, arr.ind = TRUE)
    if (nrow(idx)) P[[s]][idx] <- stage_p(idx, s)
  }
  called <- function(m, st) { q <- p.adjust(member_p(m, st), "BH"); sum(q[nj + seq_len(n_alt)] < alpha, na.rm = TRUE) / n_alt }
  power <- power1 <- unsettled <- rep(NA_real_, nq)
  for (a in seq_along(alts)) {
    ks <- seq_along(mixes)
    power[alts[a]]  <- mean(vapply(ks, function(k) called(mem(k, alts[a]), ST[[a]][, k]), numeric(1)))
    power1[alts[a]] <- mean(vapply(ks, function(k) called(mem(k, alts[a]), rep(1L, nj + n_alt)), numeric(1)))
    unsettled[alts[a]] <- mean(vapply(ks, function(k) { st <- ST[[a]][, k]
      sum(.mc_unsettled(member_p(mem(k, alts[a]), st), B[st], 2, all_m, eps, alpha) & st == ns) }, numeric(1)))
  }
  reached <- data.frame(q = rep(seq_len(nq), ns), stage = rep(seq_len(ns), each = nq), B = rep(as.numeric(B), each = nq),
                        datasets = unlist(lapply(P, function(x) colSums(!is.na(x)))), unsettled_last = NA_real_)
  reached$unsettled_last[reached$stage == ns] <- unsettled
  list(power = power, power_stage1 = power1, reached = reached)
}

## log2_axes: the log2 mean and dispersion of one group's fit, as c(mu, disp). A failed fit counts as a zero dispersion, and a zero is -Inf, so the
## contrast of two groups (log2_axes(a) - log2_axes(b)) is +-Inf with a zero on one side and NaN (undefined) with zeros on both.
log2_axes <- function(fa, fb = NULL) {
  ax <- function(f) { m <- f[["mu"]]; d <- f[["disp"]]; if (!is.finite(d)) d <- 0; c(mu = log2(m), disp = log2(d)) }
  if (is.null(fb)) ax(fa) else ax(fa) - ax(fb)
}

## boot_log2_axes: the log2 mean and dispersion of every bootstrap replicate of one group, a 2 x B matrix (rows mu, disp): the counts y with exposure e
## refitted on each index set of draws with .fit_one(), a failed refit counting as zero (log2_axes()).
boot_log2_axes <- function(y, e, draws) vapply(draws, function(ix) log2_axes(.fit_one(y[ix], e[ix])), numeric(2))

## ============================================================
## Power of the cis and trans contrasts on paired-allele hybrid data (power_modes_grid.R)
## ============================================================
## power_grid_row() simulates one two-group contrast. The functions below simulate the contrasts the
## pipeline tests on the hybrid: cis compares the two alleles of the same hybrid cells; trans is the parental
## ratio minus the hybrid allele ratio. Both axes, mean and dispersion, are tested with the bootstrap sign test.
## Every allele, hybrid or parental, is exactly negative binomial with its own size, so cis and trans carry the
## same true effect, log2 SIZE.RATIO, by construction. rho sets the cell-level variation the two alleles of a
## hybrid cell share (their extrinsic part); it is their latent correlation when their sizes are equal.

## pair_gamma: the unit-mean latent factor of the partner allele (shape a) in n cells, given x_ref, the reference allele's
## Gamma(a_ref, rate 1) draws, whose own unit-mean factor is x_ref / a_ref. Shared-gamma construction: G_0 ~ Gamma(a_0) is
## the part of a cell's variation both alleles carry, G_ref ~ Gamma(a_ref - a_0) and G ~ Gamma(a - a_0) are each allele's
## own part, and g_r = (G_0 + G_r) / a_r. A sum of independent gammas of one rate is gamma, so each g_r is exactly
## Gamma(a_r, rate a_r): mean 1 and variance 1 / a_r = phi_r, and Poisson counts with rate offset x mu_r x g_r are exactly
## NB with size a_r. Cov(g_ref, g) = a_0 / (a_ref a), so cor(g_ref, g) = a_0 / sqrt(a_ref a).
## Map from rho to the shared shape: a_0 = rho min(a_ref, a). rho is the share of the noisier allele's latent variance that
## the shared part carries; the construction needs 0 <= a_0 <= min(a_ref, a), so rho is feasible over [0, 1] for any pair of
## sizes. The latent correlation is rho sqrt(min(a_ref, a) / max(a_ref, a)): rho for equal sizes, rho / sqrt(r) for sizes s and
## s / r. The latent covariance is rho / max(a_ref, a), rho / s whenever the reference allele keeps size s and is the larger, so
## the shared variation stays fixed while the partner's size is swept below s. x_ref is given, so G_0 is cut from it by beta
## splitting: with B ~ Beta(a_0, a_ref - a_0), G_0 = x_ref B ~ Gamma(a_0) is independent of x_ref - G_0 ~ Gamma(a_ref - a_0),
## which keeps the reference allele's counts fixed across a sweep of the partner's size.
pair_gamma <- function(x_ref, a_ref, a, rho) {
  stopifnot(is.numeric(x_ref), all(x_ref >= 0), length(a_ref) == 1, a_ref > 0, length(a) == 1, a > 0,
            "rho must lie in [0, 1]" = length(rho) == 1 && rho >= 0 && rho <= 1)
  n  <- length(x_ref)
  a0 <- rho * min(a_ref, a)
  g0 <- if (a0 == 0) numeric(n) else if (a0 >= a_ref) x_ref else x_ref * rbeta(n, a0, a_ref - a0)
  own <- if (a > a0) rgamma(n, shape = a - a0) else numeric(n)
  (g0 + own) / a
}

## paired_alleles_check: checks the paired-allele generator for one (mu, size, rho, ratio) on n cells with lognormal exposures
## of CV expo_cv. The reference allele has size `size` and its partner size / ratio (the cis-effect pair at that ratio; ratio 1 is
## the pair of the trans cells and of the null). Latent factors: a Kolmogorov-Smirnov test of the partner's factor against
## Gamma(size / ratio, rate size / ratio), and the factors' correlation against rho sqrt(min / max) of the sizes, with the SE of a
## Pearson correlation from its influence function (no normality assumed). Counts: each allele's Cox-Reid phi (.fit_one()) against
## its target 1 / size_r with the SE 1 / sqrt(sum I) of the expected information I (nb_cell_info()), the log2 effect of the pair
## log2(phi_partner / phi_ref) against log2(ratio) (the true cis effect, with an SE that ignores the positive covariance of the
## paired estimates and so overstates it), and the count covariance sum((y_c - M)(y_e - M)) / sum(M^2), M = mu x exposure, against
## the latent covariance. Stops when any z-score exceeds z_tol in size or the KS p-value falls below the matching two-sided level
## 2 pnorm(-z_tol); at z_tol = 4.5 one check fails by chance with probability about 7e-6. Returns one row of targets, estimates
## and z-scores.
paired_alleles_check <- function(mu, size, rho, ratio = 1, n = 40000, expo_cv = 0.8, z_tol = 4.5) {
  stopifnot(is.numeric(mu), length(mu) == 1, mu > 0, is.numeric(size), length(size) == 1, size > 0, length(ratio) == 1, ratio > 0, z_tol > 0)
  sdlog <- sqrt(log(1 + expo_cv^2))
  expo  <- rlnorm(n, -0.5 * sdlog^2, sdlog)
  a_c <- size; a_e <- size / ratio
  x   <- rgamma(n, shape = a_c)
  g_c <- x / a_c
  g_e <- pair_gamma(x, a_c, a_e, rho)
  M   <- mu * expo
  y_c <- rpois(n, M * g_c)
  y_e <- rpois(n, M * g_e)
  ks_p <- suppressWarnings(ks.test(g_e, "pgamma", shape = a_e, rate = a_e)$p.value)
  cor_target <- rho * min(a_c, a_e) / sqrt(a_c * a_e)
  cor_lat <- cor(g_c, g_e)
  zc <- (g_c - mean(g_c)) / sd(g_c); ze <- (g_e - mean(g_e)) / sd(g_e)
  se_cor <- sd(zc * ze - cor_lat / 2 * (zc^2 + ze^2)) / sqrt(n)
  phi_t <- c(1 / a_c, 1 / a_e)
  phi_r <- c(.fit_one(y_c, expo)[["disp"]], .fit_one(y_e, expo)[["disp"]])
  se_phi <- vapply(phi_t, function(ph) 1 / sqrt(sum(nb_cell_info(M, ph))), numeric(1))
  eff_r  <- log2(phi_r[2] / phi_r[1])
  se_eff <- sqrt(sum((se_phi / phi_t)^2)) / log(2)
  cov_target <- rho * min(a_c, a_e) / (a_c * a_e)
  pr <- (y_c - M) * (y_e - M)
  cov_count <- sum(pr) / sum(M^2)
  se_cov <- sd(pr) * sqrt(n) / sum(M^2)
  out <- data.frame(mu = mu, size = size, rho = rho, ratio = ratio, ks_p = ks_p,
                    cor_target = cor_target, cor_latent = cor_lat, z_cor = (cor_lat - cor_target) / se_cor,
                    size_ref = a_c, size_ref_rec = 1 / phi_r[1], z_ref = (phi_r[1] - phi_t[1]) / se_phi[1],
                    size_partner = a_e, size_partner_rec = 1 / phi_r[2], z_partner = (phi_r[2] - phi_t[2]) / se_phi[2],
                    effect = log2(ratio), effect_rec = eff_r, z_effect = (eff_r - log2(ratio)) / se_eff,
                    cov_target = cov_target, cov_count = cov_count, z_cov = (cov_count - cov_target) / se_cov)
  z <- unlist(out[c("z_cor", "z_ref", "z_partner", "z_effect", "z_cov")])
  if (!all(is.finite(z)) || any(abs(z) > z_tol) || ks_p < 2 * pnorm(-z_tol))
    stop(sprintf("paired-allele generator check failed at mu %g, size %g, rho %g, ratio %g: KS p %.2g, z = %s", mu, size, rho, ratio, ks_p,
                 paste(sprintf("%s %.2f", names(z), z), collapse = ", ")), call. = FALSE)
  out
}

## bh_power: power at a Benjamini-Hochberg FDR. p_null: p-values of datasets simulated under the null
## (ratio 1); p_alt: p-values of the same number of datasets under an alternative. A random subset of
## the alternatives (a fraction pi1 of the pooled set) is pooled with the nulls, BH is applied over the datasets
## that have a p-value (an untested dataset, NA, is outside the BH family, as a gene without a p-value is in the pipeline),
## and power is the fraction of the sampled alternatives called at q < alpha, an untested alternative counting as
## not called; the mean over n_mix random subsets uses every dataset. power_modes_row() uses it; power_grid_row() forms the same families and stages them (staged_bh_power()).
bh_power <- function(p_null, p_alt, alpha, pi1, n_mix) {
  nj <- length(p_null)
  stopifnot(length(p_alt) == nj, pi1 > 0, pi1 < 1)
  n_alt <- min(nj, round(nj * pi1 / (1 - pi1)))
  if (n_alt < 1) stop(sprintf("bh_power(): pi1 = %g gives no alternative among %d datasets", pi1, nj))
  mean(replicate(n_mix, {
    q <- p.adjust(c(p_null, p_alt[sample.int(nj, n_alt)]), method = "BH")
    sum(q[nj + seq_len(n_alt)] < alpha, na.rm = TRUE) / n_alt
  }), na.rm = TRUE)
}

## mde_interp: the smallest log2 effect at which power reaches `target`, by linear interpolation of
## power against log2(ratios) between the two bracketing points (ratios ascending, the first being 1). NA
## when the curve never reaches the target, 0 when it starts above it.
mde_interp <- function(power, ratios, target = 0.8) {
  stopifnot(length(power) == length(ratios), !is.unsorted(ratios))
  x <- log2(ratios)
  ok <- is.finite(power)
  x <- x[ok]; power <- power[ok]
  if (length(power) == 0 || max(power) < target) return(NA_real_)
  k <- which(power >= target)[1]
  if (k == 1) return(x[1])
  x[k - 1] + (target - power[k - 1]) / (power[k] - power[k - 1]) * (x[k] - x[k - 1])
}

## power_modes_row: power of the cis and trans contrasts for one row of GRID (indices m, p, h, x, n, d into
## MEAN.READS, SIZE, RHO, CHI, DESIGN and DEPTH.RATIO) over the SIZE.RATIO sweep. SIZE.RATIO is the effect on
## the ratio of NB sizes (the burst-frequency axis), applied as
##   null          ratio 1 everywhere;
##   cis effect    hybrid allele ratio = ratio, parental ratio = ratio, so trans = 0;
##   trans effect  hybrid allele ratio = 1, parental ratio = ratio, so cis = 0.
## The cis cells carry the cis-effect scenario and the parents with the trans cells the trans-effect scenario, so each
## mode is tested at its own effect in one dataset. Sc-side groups have NB size SIZE and Se-side groups SIZE / ratio.
## Hybrid cells come with both alleles from the shared-gamma pair (pair_gamma()): every allele is exactly NB with its
## size, as the parents are (rnbinom()), so the cis and the trans contrasts carry the same true effect, log2(ratio), and
## the alleles of a cell share the latent covariance rho / SIZE (correlation rho in the trans cells, rho / sqrt(ratio) in
## the cis cells at ratio). rho = 0 gives unpaired alleles. DESIGN holds the parent cell counts N.PSC and N.PSE and the
## hybrid cell count N.H; the N.H hybrid cells are split as in the pipeline: round(chi * N.H) cells (HYC) test cis and the
## rest (HYT) test trans. Hybrid allele mean reads are MEAN.READS * DEPTH.RATIO, the hybrid-to-parent per-allele depth
## ratio. Exposures are lognormal with CV EXPOSURE.CV. Parental exposures are keyed by the design (as in power_grid_row()),
## hybrid exposures and the bootstrap draws by design and chi, so rows that share them draw the same values; the counts use
## their own seed (SEED.BASE + i). Within a dataset the Sc parent, the trans cells and the cis cells' Sc allele are drawn
## once and kept across the ratio sweep (the Se allele of the cis cells is cut from the same cell factors at each ratio),
## so the sweep isolates the effect of SIZE.RATIO (ascending, starting at 1).
## Each dataset's contrasts are tested on the log2 mean and the log2 dispersion with the bootstrap sign test of the pipeline
## (sign_boot_p()): each of NI replicates resamples the parents and the undivided hybrid cells, each copy keeping its cis or
## trans membership (as make_draws() does), and refits every group, a failed refit counting as zero (boot_log2_axes()). A
## dataset whose observed contrast is not finite (a zero or failed observed fit) has no estimate and no p-value. Power is
## bh_power() at ratios above 1, where an untested alternative counts as not called. At ratio 1 the entry is the false-positive
## rate at p < ALPHA among the tested datasets (type I error); power_raw is the share of all datasets with p < ALPHA, tested
## the share with a p-value, and equiv_raw the share of all datasets shown equivalent to zero at p < ALPHA by the equivalence
## test against MARGIN (equiv_boot_p(); MARGIN holds the log2 margins of the mean and the dispersion, names mu and disp): at
## ratio 1 the power to show a null contrast equivalent, at the margin ratio the equivalence test's false-positive rate.
## Regulatory classes (rows whose chi equals CLASS.CHI, the partition fraction of the pipeline's noise contrasts): every dataset
## is also built into four coherent worlds on the dispersion axis, each with cis and trans as the pipeline defines them on the
## same cells, so the two-test classes can be formed:
##   null        every group at size SIZE (the ratio-1 dataset);
##   cis_only    the Se parent and the Se allele of every hybrid cell at SIZE / ratio (cis = total = log2 ratio, trans = 0);
##   trans_only  the Se parent at SIZE / ratio, both alleles of every hybrid cell at SIZE (trans = total = log2 ratio, cis = 0);
##   equal       the Se parent at SIZE / ratio^2, the Se allele of every hybrid cell at SIZE / ratio (cis = trans = log2 ratio, total twice that).
## cis_only takes the cis cells and the Se parent of the dataset at its ratio and adds the Se allele of the trans cells at the ratio, paired with their
## Sc allele (pair_gamma()); trans_only takes the dataset's Se parent and trans cells at the ratio and the cis cells of ratio 1; equal adds a Se parent at
## size SIZE / ratio^2. The added groups are drawn under their own seed (with_local_seed()), so the power results stay those of the rows without classes.
## Each world gets the tests of the regulation scheme (regulation_tests()): estimate, sign-test p-value and equivalence p-value against MARGIN[["disp"]] of cis,
## trans, cis - trans and the total. Returns list(power = data.frame of mode, ratio, axis, power_bh, power_raw, tested, equiv_raw; sd_null = SD of the
## observed contrast at ratio 1, by mode and axis; tests = array world x ratio x dataset x contrast x statistic of the regulation tests, NULL in rows
## without classes).
power_modes_row <- function(i, ALPHA, CHI, CLASS.CHI, DEPTH.RATIO, DESIGN, EXPOSURE.CV, GRID, MARGIN, MEAN.READS, N.MIX, NI, NJ,
                            PI1, RHO, SEED.BASE, SIZE, SIZE.RATIO) {
  row <- GRID[i, ]
  mu_p <- MEAN.READS[row$m]; size <- SIZE[row$p]; rho <- RHO[row$h]; chi <- CHI[row$x]
  n_psc <- DESIGN$N.PSC[row$n]; n_pse <- DESIGN$N.PSE[row$n]; n_h <- DESIGN$N.H[row$n]; mu_h <- mu_p * DEPTH.RATIO[row$d]
  n_cis <- max(2, round(chi * n_h)); n_trans <- n_h - n_cis
  stopifnot(n_psc >= 2, n_pse >= 2, n_trans >= 2, SIZE.RATIO[1] == 1, !is.unsorted(SIZE.RATIO, strictly = TRUE), rho >= 0, rho <= 1,
            is.numeric(MARGIN), all(c("mu", "disp") %in% names(MARGIN)), all(is.finite(MARGIN) & MARGIN > 0), is.numeric(CLASS.CHI), length(CLASS.CHI) == 1)
  modes <- c("cis", "trans"); axes <- c("mu", "disp")
  classes <- abs(chi - CLASS.CHI) < 1e-9
  sdlog <- sqrt(log(1 + EXPOSURE.CV^2))
  expo_draw <- function(n) rlnorm(n, meanlog = -0.5 * sdlog^2, sdlog = sdlog)

  set.seed(SEED.BASE + 1e6 + row$n)                      # parental exposures, keyed by design
  EXPO.PSC <- replicate(NJ, expo_draw(n_psc), simplify = FALSE)
  EXPO.PSE <- replicate(NJ, expo_draw(n_pse), simplify = FALSE)
  set.seed(SEED.BASE + 2e6 + 1000 * row$n + row$x)       # hybrid exposures, keyed by design and chi
  EXPO.C <- replicate(NJ, expo_draw(n_cis), simplify = FALSE)
  EXPO.T <- replicate(NJ, expo_draw(n_trans), simplify = FALSE)
  set.seed(SEED.BASE + 4e6 + 1000 * row$n + row$x)       # bootstrap draws, keyed by design and chi
  BOOT <- replicate(NI, list(psc = sample.int(n_psc, n_psc, replace = TRUE), pse = sample.int(n_pse, n_pse, replace = TRUE),
                             h = sample.int(n_h, n_h, replace = TRUE)), simplify = FALSE)
  BC <- lapply(BOOT, function(b) b$h[b$h <= n_cis])                  # copies of cis cells (hybrid cells 1..n_cis are the cis cells)
  BT <- lapply(BOOT, function(b) b$h[b$h > n_cis] - n_cis)           # copies of trans cells, as positions among the trans cells
  BPSC <- lapply(BOOT, `[[`, "psc")
  BPSE <- lapply(BOOT, `[[`, "pse")

  set.seed(SEED.BASE + i)
  nq <- length(SIZE.RATIO)
  P   <- array(NA_real_, c(length(modes), NJ, nq, length(axes)), dimnames = list(modes, NULL, NULL, axes))
  PE  <- array(NA_real_, c(length(modes), NJ, nq, length(axes)), dimnames = list(modes, NULL, NULL, axes))
  OBS <- array(NA_real_, c(length(modes), NJ, nq, length(axes)), dimnames = list(modes, NULL, NULL, axes))
  worlds <- c("null", "cis_only", "trans_only", "equal")
  d_obs <- function(f) log2_axes(f)[["disp"]]
  TESTS <- if (classes) array(NA_real_, c(length(worlds), nq, NJ, 4, 3),
                              dimnames = list(worlds, NULL, NULL, c("cis", "trans", "cmt", "total"), c("est", "p", "pe"))) else NULL
  for (j in seq_len(NJ)) {
    ## Draws shared across the ratio sweep: the Sc parent, the trans-effect hybrid (both alleles of size SIZE), and the
    ## cis cells' Sc allele with its gamma draws x_c, from which each ratio's Se allele is paired, with their bootstrap replicates
    par_sc <- rnbinom(n_psc, size = size, mu = mu_p * EXPO.PSC[[j]])
    fit_psc <- .fit_one(par_sc, EXPO.PSC[[j]])
    x_t <- rgamma(n_trans, shape = size)
    t_sc <- rpois(n_trans, mu_h * EXPO.T[[j]] * x_t / size)
    t_se <- rpois(n_trans, mu_h * EXPO.T[[j]] * pair_gamma(x_t, size, size, rho))
    fit_tsc <- .fit_one(t_sc, EXPO.T[[j]])
    fit_tse <- .fit_one(t_se, EXPO.T[[j]])
    x_c <- rgamma(n_cis, shape = size)
    c_sc <- rpois(n_cis, mu_h * EXPO.C[[j]] * x_c / size)
    fit_csc <- .fit_one(c_sc, EXPO.C[[j]])
    B.PSC <- boot_log2_axes(par_sc, EXPO.PSC[[j]], BPSC)
    B.TSC <- boot_log2_axes(t_sc, EXPO.T[[j]], BT)
    B.TSE <- boot_log2_axes(t_se, EXPO.T[[j]], BT)
    B.CSC <- boot_log2_axes(c_sc, EXPO.C[[j]], BC)
    for (qi in seq_len(nq)) {
      ratio <- SIZE.RATIO[qi]
      par_se <- rnbinom(n_pse, size = size / ratio, mu = mu_p * EXPO.PSE[[j]])
      fit_pse <- .fit_one(par_se, EXPO.PSE[[j]])
      c_se <- rpois(n_cis, mu_h * EXPO.C[[j]] * pair_gamma(x_c, size, size / ratio, rho))
      fit_cse <- .fit_one(c_se, EXPO.C[[j]])
      obs <- rbind(cis = log2_axes(fit_csc, fit_cse), trans = log2_axes(fit_psc, fit_pse) - log2_axes(fit_tsc, fit_tse))
      OBS[, j, qi, ] <- obs[, axes]
      B.PSE <- boot_log2_axes(par_se, EXPO.PSE[[j]], BPSE)
      B.CSE <- boot_log2_axes(c_se, EXPO.C[[j]], BC)
      rep_ <- list(cis = B.CSC - B.CSE, trans = (B.PSC - B.PSE) - (B.TSC - B.TSE))
      for (md in modes) for (ax in axes) if (is.finite(obs[md, ax])) {
        P[md, j, qi, ax]  <- sign_boot_p(rep_[[md]][ax, ], sign(obs[md, ax]))
        PE[md, j, qi, ax] <- equiv_boot_p(rep_[[md]][ax, ], MARGIN[[ax]])
      }
      if (!classes) next
      ## The worlds of the classes: the log2 dispersion of each of their groups (observed fit and replicates)
      if (qi == 1) {
        C1 <- list(obs = d_obs(fit_cse), rep = B.CSE["disp", ])       # the cis cells' Se allele at ratio 1, the cis cells of the trans-only world
        TESTS["null", 1, j, , ] <- regulation_tests(c(psc = d_obs(fit_psc), pse = d_obs(fit_pse), csc = d_obs(fit_csc), cse = C1$obs, tsc = d_obs(fit_tsc),
                                                      tse = d_obs(fit_tse)), list(psc = B.PSC["disp", ], pse = B.PSE["disp", ], csc = B.CSC["disp", ],
                                                      cse = C1$rep, tsc = B.TSC["disp", ], tse = B.TSE["disp", ]), MARGIN[["disp"]])
        next
      }
      ## The groups the cis-only and equal worlds add: the trans cells' Se allele at the ratio, and the Se parent at the squared ratio
      add <- with_local_seed(SEED.BASE + 5e6 + ((i - 1) * NJ + (j - 1)) * nq + qi, list(
        t_se_r = rpois(n_trans, mu_h * EXPO.T[[j]] * pair_gamma(x_t, size, size / ratio, rho)),
        par_se2 = rnbinom(n_pse, size = size / ratio^2, mu = mu_p * EXPO.PSE[[j]])))
      g <- list(psc = list(d_obs(fit_psc), B.PSC["disp", ]), pse = list(d_obs(fit_pse), B.PSE["disp", ]),
                csc = list(d_obs(fit_csc), B.CSC["disp", ]), cse = list(d_obs(fit_cse), B.CSE["disp", ]),
                cse1 = list(C1$obs, C1$rep), tsc = list(d_obs(fit_tsc), B.TSC["disp", ]), tse = list(d_obs(fit_tse), B.TSE["disp", ]),
                tse_r = list(d_obs(.fit_one(add$t_se_r, EXPO.T[[j]])), boot_log2_axes(add$t_se_r, EXPO.T[[j]], BT)["disp", ]),
                pse2 = list(d_obs(.fit_one(add$par_se2, EXPO.PSE[[j]])), boot_log2_axes(add$par_se2, EXPO.PSE[[j]], BPSE)["disp", ]))
      members <- list(cis_only = c(psc = "psc", pse = "pse", csc = "csc", cse = "cse", tsc = "tsc", tse = "tse_r"),
                      trans_only = c(psc = "psc", pse = "pse", csc = "csc", cse = "cse1", tsc = "tsc", tse = "tse"),
                      equal = c(psc = "psc", pse = "pse2", csc = "csc", cse = "cse", tsc = "tsc", tse = "tse_r"))
      for (w in names(members)) TESTS[w, qi, j, , ] <- regulation_tests(setNames(vapply(g[members[[w]]], `[[`, numeric(1), 1), names(members[[w]])),
                                                                        setNames(lapply(g[members[[w]]], `[[`, 2), names(members[[w]])), MARGIN[["disp"]])

    }
  }
  i0 <- 1
  power <- do.call(rbind, lapply(modes, function(md) do.call(rbind, lapply(axes, function(ax) {
    pn <- P[md, , i0, ax]
    data.frame(mode = md, ratio = SIZE.RATIO, axis = ax,
               power_bh = vapply(seq_len(nq), function(qi) if (qi == i0) mean(pn < ALPHA, na.rm = TRUE)
                                 else bh_power(pn, P[md, , qi, ax], ALPHA, PI1, N.MIX), numeric(1)),
               power_raw = vapply(seq_len(nq), function(qi) sum(P[md, , qi, ax] < ALPHA, na.rm = TRUE) / NJ, numeric(1)),
               tested = vapply(seq_len(nq), function(qi) mean(!is.na(P[md, , qi, ax])), numeric(1)),
               equiv_raw = vapply(seq_len(nq), function(qi) sum(PE[md, , qi, ax] < ALPHA, na.rm = TRUE) / NJ, numeric(1)))
  }))))
  OBS[!is.finite(OBS)] <- NA_real_
  sd_null <- do.call(rbind, lapply(modes, function(md)
    data.frame(mode = md, axis = axes, sd = vapply(axes, function(ax) sd(OBS[md, , i0, ax], na.rm = TRUE), numeric(1)),
               mean = vapply(axes, function(ax) mean(OBS[md, , i0, ax], na.rm = TRUE), numeric(1)))))
  list(power = power, sd_null = sd_null, tests = TESTS)
}

## regulation_tests: the tests of the regulation scheme for one simulated gene on the log2 dispersion, as boot_contrasts_one() forms them: cis = Hc - He on
## the cis cells, trans = (Pc - Pe) - (Hc - He) on the parents and the trans cells, cis - trans (cmt) and the total Pc - Pe. obs holds the observed log2 phi
## of the six groups (names psc, pse, csc, cse, tsc, tse; -Inf at a zero or failed fit), reps their replicates (a list of B-vectors by the same names,
## from one set of draws). Each contrast is a signed sum over its groups only, so a zero group gives +-Inf and zeros on both sides an undefined value, as
## the products of the pipeline's sign rule give (.prod_sign()). A contrast with a finite estimate gets its sign-test p-value (sign_boot_p()) and its
## equivalence p-value against delta (equiv_boot_p(); every split contrast takes the full margin in the regulation scheme); others are NA. Returns a 4 x 3
## matrix (rows cis, trans, cmt, total; columns est, p, pe).
regulation_tests <- function(obs, reps, delta) {
  g <- c("psc", "pse", "csc", "cse", "tsc", "tse")
  stopifnot(all(g %in% names(obs)), all(g %in% names(reps)), length(unique(lengths(reps[g]))) == 1, is.numeric(delta), length(delta) == 1, delta > 0)
  w <- list(cis = c(csc = 1, cse = -1), trans = c(psc = 1, pse = -1, tsc = -1, tse = 1),
            cmt = c(csc = 1, cse = -1, psc = -1, pse = 1, tsc = 1, tse = -1), total = c(psc = 1, pse = -1))
  out <- matrix(NA_real_, 4, 3, dimnames = list(names(w), c("est", "p", "pe")))
  for (k in names(w)) {
    est <- sum(w[[k]] * obs[names(w[[k]])])
    if (!is.finite(est)) next
    x <- Reduce(`+`, Map(function(gr, wt) wt * reps[[gr]], names(w[[k]]), w[[k]]))
    out[k, ] <- c(est, sign_boot_p(x, sign(est)), equiv_boot_p(x, delta))
  }
  out
}

## modes_class_rates: the rates of the regulatory classes of simulated genes in one class row of the paired-allele grid, from its tests array
## (power_modes_row()$tests: world x ratio x dataset x contrast x statistic). Each family stands for the genes of the pipeline: the NJ null datasets of
## ratio 1 pooled with a share pi1 of the datasets of one effect world at one ratio (round(NJ pi1 / (1 - pi1)) drawn at random, n_mix mixtures, as
## bh_power() pools them); in the null world the family is the NJ null datasets alone. Within each family cis and trans are BH-adjusted over the datasets
## with a p-value, as PR adjusts each contrast over the genes, and classify_two_test() assigns the classes (.TWO.TEST.LABELS$regulation, the split tests
## adjusted within each branch of the family). Returns, for every world, ratio and role (effect: the world's datasets; null: the null datasets of the same
## families), the share of datasets in each class, averaged over the mixtures; Unclassified marks a dataset without a q-value for cis or trans. keys
## (a one-row data frame, optional) holds the grid values of the row, bound before every row of the result.
modes_class_rates <- function(tests, ratios, pi1, n_mix, seed, sig = 0.05, keys = NULL) {
  stopifnot(length(dim(tests)) == 5, identical(dimnames(tests)[[1]], c("null", "cis_only", "trans_only", "equal")), dim(tests)[2] == length(ratios),
            ratios[1] == 1, pi1 > 0, pi1 < 1, n_mix >= 1, is.null(keys) || (is.data.frame(keys) && nrow(keys) == 1))
  nj <- dim(tests)[3]
  n_alt <- min(nj, round(nj * pi1 / (1 - pi1)))
  levs <- c(unique(unname(.TWO.TEST.LABELS$regulation)), "Ambiguous", "Unclassified")
  cls <- function(tt) {
    r <- classify_two_test(qx = p.adjust(tt[, "cis", "p"], "BH"), qy = p.adjust(tt[, "trans", "p"], "BH"), ex = tt[, "cis", "est"], ey = tt[, "trans", "est"],
                           pex = tt[, "cis", "pe"], pey = tt[, "trans", "pe"], ps = tt[, "cmt", "p"], pes = tt[, "cmt", "pe"], es = tt[, "cmt", "est"],
                           po = tt[, "total", "p"], peo = tt[, "total", "pe"], eo = tt[, "total", "est"], labels = .TWO.TEST.LABELS$regulation, sig = sig)$class
    factor(ifelse(is.na(r), "Unclassified", r), levels = levs)
  }
  rate <- function(x) as.vector(table(x)) / length(x)
  t0 <- tests["null", 1, , , ]
  out <- list(data.frame(world = "null", ratio = 1, role = "null", class = levs, rate = rate(cls(t0))))
  for (w in c("cis_only", "trans_only", "equal")) for (q in seq_along(ratios)[-1]) {
    r <- with_local_seed(seed + 1000 * q + match(w, dimnames(tests)[[1]]), lapply(seq_len(n_mix), function(k) {
      a <- sample.int(nj, n_alt)
      tt <- array(NA_real_, c(nj + n_alt, dim(tests)[4:5]), dimnames = c(list(NULL), dimnames(tests)[4:5]))
      tt[seq_len(nj), , ] <- t0; tt[nj + seq_len(n_alt), , ] <- tests[w, q, a, , ]
      cl <- cls(tt)
      cbind(effect = rate(cl[nj + seq_len(n_alt)]), null = rate(cl[seq_len(nj)]))
    }))
    m <- Reduce(`+`, r) / n_mix
    out <- c(out, list(data.frame(world = w, ratio = ratios[q], role = rep(c("effect", "null"), each = length(levs)), class = levs, rate = as.vector(m))))
  }
  out <- do.call(rbind, out)
  if (is.null(keys)) out else cbind(keys[rep(1, nrow(out)), , drop = FALSE], out, row.names = NULL)
}

## chi_cross_group: the partition fraction chi at which cis and trans have equal power at one grid point. w holds one row per
## chi with diff = power of cis minus power of trans; `keys` names the grid columns that identify the point. Rows with no
## diff are dropped; a diff of exactly zero gives its chi, otherwise the first sign change between neighbouring chi values
## is interpolated linearly. chi_cross is NA when the two curves do not meet. Returns the key values with chi_cross.
chi_cross_group <- function(w, keys) {
  stopifnot(all(c(keys, "chi", "diff") %in% names(w)))
  out <- w[1, keys, drop = FALSE]
  w <- w[is.finite(w$diff), ]
  w <- w[order(w$chi), ]
  k0 <- which(w$diff == 0)[1]
  k  <- which(w$diff[-nrow(w)] * w$diff[-1] < 0)[1]
  out$chi_cross <- if (!is.na(k0) && (is.na(k) || k0 <= k)) w$chi[k0]
                   else if (!is.na(k)) w$chi[k] - w$diff[k] / (w$diff[k + 1] - w$diff[k]) * (w$chi[k + 1] - w$chi[k])
                   else NA_real_
  out
}

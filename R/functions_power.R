###############################################################
### functions_power.R
### Functions for the power analysis (Section 10), sourced by
### power_analysis.R and by the SLURM cluster scripts power_grid.R
### and power_modes_grid.R after functions.R, whose .fit_one() and
### sign_boot_p() they build on.
###
### Outline (function name - purpose):
###     open_grid_pdf() - Opens a PDF sized to the panel grid it is about to hold, with tight margins throughout.
###     plot_lines() - Plots one line per column of a matrix against a shared x vector, with reference lines at power 0.05 and 0.8.
###     legend_page() - One legend page mapping each line color to the value it represents.
###     power_line_figure() - Multi-panel PDF of power curves from the POWER array: one panel per (outer, inner) pair, one line per series value, with a legend page.
###     power_heatmap_pdf() - PDF of heatmaps over mean reads x cell count, one panel per burst-frequency SIZE.
###     colorbar_pdf() - PDF of the horizontal colour bar of a heatmap.
###     power_grid_row() - power of one grid row i (mean reads x cell count x burst-frequency size) over the SIZE.RATIO sweep, with the bootstrap sign test.
###     log2_axes() - log2 mean and dispersion of a fit, or of the contrast of two fits; a failed fit counts as zero.
###     boot_log2_axes() - log2 mean and dispersion of every bootstrap replicate of one group.
###     gamma_unit() - Gamma draws with mean 1 and a given CV^2 (1 when the CV^2 is 0).
###     sim_allele_counts() - Counts of one hybrid allele: Poisson with rate mu * expo * u * v, u the factor shared by both alleles of a cell and v the allele's own.
###     paired_alleles_check() - Checks the paired-allele generator: recovered NB size against the target and the latent allele correlation against rho.
###     bh_power() - Power at a Benjamini-Hochberg FDR from the p-values of null and alternative datasets; untested datasets are outside the family and count as not called.
###     power_modes_row() - power of the cis and trans contrasts for one grid row, on paired-allele hybrid data, with the bootstrap sign test on the mean and the dispersion.
###     mde_interp() - Smallest log2 effect at which a power curve reaches a target, by linear interpolation.
###     f_cross_group() - The hybrid split fraction at which cis and trans reach equal power on one grid point, interpolated over f.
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

## power_grid_row: power of one grid row i (mean reads x cell count x burst-frequency size) over the SIZE.RATIO sweep, for the log2 dispersion contrast of
## two independent groups tested as the pipeline tests it (Methods: Tests of contrasts). The reference (Sc) group has N.CELLS cells with NB size SIZE,
## the second group round(N.CELLS * CELL.RATIO) cells with size SIZE / SIZE.RATIO, both at the same mean reads. Exposures and bootstrap index sets are
## seeded by the cell count alone, so rows that share a cell count draw identical sequences. NI bootstrap replicates resample each group's cells with
## replacement and refit it with .fit_one(); a failed refit counts as zero, and a zero dispersion is -Inf on the log2 scale, so a replicate contrast is
## +-Inf, or undefined when both groups are zero. The p-value is the bootstrap sign test (sign_boot_p()). A dataset whose observed fit is zero or failed
## in either group has no log2 estimate and no p-value; it is left out of the BH family of the null datasets and counts as not called among the
## alternatives (bh_power()). The reference group's counts, fit and refits are drawn once per dataset and reused across the sweep, so the sweep isolates
## the effect of SIZE.RATIO. Returns the power per SIZE.RATIO (at ratio 1 the false-positive rate at p < ALPHA among the tested datasets).
power_grid_row <- function(i, ALPHA, CELL.RATIO, EXPOSURE.CV, GRID, MEAN.READS, N.CELLS, N.MIX, NI, NJ, PI1, SEED.BASE, SIZE, SIZE.RATIO) {
  row <- GRID[i, ]
  MEAN.READS.X <- MEAN.READS[row$m]
  N.SC.X       <- N.CELLS[row$n]
  N.SE.X       <- round(N.SC.X * CELL.RATIO)
  SIZE.1.X     <- SIZE[row$p]

  set.seed(SEED.BASE + 1e6 + row$n)  # shared draws, keyed only by cell count
  sdlog <- sqrt(log(1 + EXPOSURE.CV^2))
  EXPO.X.LIST <- replicate(NJ, rlnorm(N.SC.X, meanlog = -0.5*sdlog^2, sdlog = sdlog), simplify = FALSE)
  EXPO.Y.LIST <- replicate(NJ, rlnorm(N.SE.X, meanlog = -0.5*sdlog^2, sdlog = sdlog), simplify = FALSE)
  BOOT.X <- replicate(NI, sample.int(N.SC.X, N.SC.X, replace = TRUE), simplify = FALSE)   # bootstrap draws, shared by every dataset of the row
  BOOT.Y <- replicate(NI, sample.int(N.SE.X, N.SE.X, replace = TRUE), simplify = FALSE)

  set.seed(SEED.BASE + i)  # row-specific draws (X depends on m, p, n)
  X.LIST <- FA.LIST <- XB.LIST <- vector("list", NJ)
  for (j in seq_len(NJ)) {
    X.LIST[[j]]  <- rnbinom(n = N.SC.X, size = SIZE.1.X, mu = MEAN.READS.X*EXPO.X.LIST[[j]])
    FA.LIST[[j]] <- .fit_one(X.LIST[[j]], EXPO.X.LIST[[j]])                     # shared across SIZE.RATIO below
    XB.LIST[[j]] <- boot_log2_axes(X.LIST[[j]], EXPO.X.LIST[[j]], BOOT.X)       # the reference group's replicates, also shared
  }

  P.ALL <- matrix(NA_real_, NJ, length(SIZE.RATIO))
  for (qi in seq_along(SIZE.RATIO)) {
    SIZE.2.X <- SIZE.1.X / SIZE.RATIO[qi]
    for (j in seq_len(NJ)) {
      EXPO.Y <- EXPO.Y.LIST[[j]]
      Y  <- rnbinom(n = N.SE.X, size = SIZE.2.X, mu = MEAN.READS.X*EXPO.Y)
      OBS <- log2_axes(FA.LIST[[j]], .fit_one(Y, EXPO.Y))[["disp"]]
      if (!is.finite(OBS)) next                                                 # a zero or failed observed fit: no log2 estimate, no test
      P.ALL[j, qi] <- sign_boot_p(XB.LIST[[j]]["disp", ] - boot_log2_axes(Y, EXPO.Y, BOOT.Y)["disp", ], sign(OBS))
    }
  }

  i0     <- which(SIZE.RATIO == 1)
  P.NULL <- P.ALL[, i0]
  vapply(seq_along(SIZE.RATIO), function(qi) if (qi == i0) mean(P.NULL < ALPHA, na.rm = TRUE) else bh_power(P.NULL, P.ALL[, qi], ALPHA, PI1, N.MIX), numeric(1))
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
## rho is the latent correlation of the two alleles of a cell (their shared, extrinsic share of variation).

## gamma_unit: n Gamma draws with mean 1 and CV^2 cv2 (shape = rate = 1 / cv2); all ones when cv2 is 0.
gamma_unit <- function(n, cv2) if (cv2 > 0) rgamma(n, shape = 1 / cv2, rate = 1 / cv2) else rep(1, n)

## sim_allele_counts: counts of one hybrid allele in cells with exposure expo. Each count is Poisson with rate
## mu * expo * u * v. u is the extrinsic factor, drawn once per cell by the caller and shared by both alleles
## of the cell; v is the allele's own (intrinsic) gamma factor. The extrinsic CV^2 is cv2_ext. The allele's
## total latent CV^2 is set to 1 / size_a, so (1 + cv2_ext)(1 + cv2_int) - 1 = 1 / size_a fixes the intrinsic
## CV^2. The count variance is mean + mean^2 / size_a exactly, and the marginal law is close to negative
## binomial with that size (a product of gammas is not exactly gamma; paired_alleles_check() tests the fit).
## With cv2_ext = rho / size, the latent correlation of two alleles is cv2_ext / sqrt(CV^2_1 CV^2_2): rho for
## two alleles of size `size`, and rho / sqrt(ratio) for sizes size and size / ratio.
sim_allele_counts <- function(mu, expo, u, size_a, cv2_ext) {
  stopifnot(is.numeric(mu), mu > 0, size_a > 0, cv2_ext >= 0, length(u) == length(expo))
  cv2_int <- (1 + 1 / size_a) / (1 + cv2_ext) - 1
  stopifnot(cv2_int >= -1e-9)
  rpois(length(expo), mu * expo * u * gamma_unit(length(expo), max(cv2_int, 0)))
}

## paired_alleles_check: validates the generator for one (mu, size, rho) on n cells. The extrinsic CV^2 is
## rho / size and the intrinsic CV^2 solves the total latent CV^2 = 1 / size. Fits each allele with .fit_one()
## and stops unless the recovered NB size is within tol_size (relative) of `size` and the latent allele
## correlation is within tol_cor of rho. Returns one row of the recovered size, the correlation and their targets.
paired_alleles_check <- function(mu, size, rho, n = 40000, expo_cv = 0.8, tol_size = 0.1, tol_cor = 0.03) {
  stopifnot(is.numeric(rho), rho >= 0, rho <= 1, is.numeric(size), size > 0)
  sdlog <- sqrt(log(1 + expo_cv^2))
  expo  <- rlnorm(n, -0.5 * sdlog^2, sdlog)
  cv2_ext <- rho / size
  u <- gamma_unit(n, cv2_ext)
  cv2_int <- (1 + 1 / size) / (1 + cv2_ext) - 1
  v1 <- gamma_unit(n, cv2_int)
  v2 <- gamma_unit(n, cv2_int)
  y1 <- rpois(n, mu * expo * u * v1)
  y2 <- rpois(n, mu * expo * u * v2)
  rec <- c(.fit_one(y1, expo)[["theta"]], .fit_one(y2, expo)[["theta"]])
  cor_lat <- cor(u * v1, u * v2)
  stopifnot("recovered NB size is outside the tolerance" = all(abs(rec / size - 1) <= tol_size),
            "allele correlation is outside the tolerance of rho" = abs(cor_lat - rho) <= tol_cor)
  data.frame(mu = mu, size = size, rho = rho, size_rec = mean(rec), cor_latent = cor_lat,
             cor_count = cor(y1 / expo, y2 / expo))
}

## bh_power: power at a Benjamini-Hochberg FDR. p_null: p-values of datasets simulated under the null
## (ratio 1); p_alt: p-values of the same number of datasets under an alternative. A random subset of
## the alternatives (a fraction pi1 of the pooled set) is pooled with the nulls, BH is applied over the datasets
## that have a p-value (an untested dataset, NA, is outside the BH family, as a gene without a p-value is in the pipeline),
## and power is the fraction of the sampled alternatives called at q < alpha, an untested alternative counting as
## not called; the mean over n_mix random subsets uses every dataset. power_grid_row() and power_modes_row() use it.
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

## power_modes_row: power of the cis and trans contrasts for one row of GRID (indices m, p, h, f, n, d into
## MEAN.READS, SIZE, RHO, FRAC, DESIGN and DEPTH.RATIO) over the SIZE.RATIO sweep. SIZE.RATIO is the effect on
## the ratio of NB sizes (the burst-frequency axis), applied as
##   null          ratio 1 everywhere;
##   cis effect    hybrid allele ratio = ratio, parental ratio = ratio, so trans = 0;
##   trans effect  hybrid allele ratio = 1, parental ratio = ratio, so cis = 0.
## Sc-side groups have NB size SIZE and Se-side groups SIZE / ratio. Hybrid cells come with both alleles
## (sim_allele_counts()): the allele correlation rho sets the extrinsic CV^2 to rho / SIZE and the alleles' own CV^2
## makes the total latent CV^2 1 / size. rho = 0 gives unpaired alleles. The N.H hybrid cells of a design are split
## as in the pipeline: round(f * N.H) cells (HYC) test cis and the rest (HYT) test trans. Hybrid allele mean reads
## are MEAN.READS * DEPTH.RATIO, the hybrid-to-parent per-allele depth ratio. Exposures are lognormal with CV
## EXPOSURE.CV. Parental exposures are keyed by the design (as in power_grid_row()), hybrid exposures and the bootstrap
## draws by design and f, so rows that share them draw the same values; the counts use their own seed (SEED.BASE + i).
## Each dataset's contrasts are tested on the log2 mean and the log2 dispersion with the bootstrap sign test of the pipeline
## (sign_boot_p()): each of NI replicates resamples the parents and the undivided hybrid cells, each copy keeping its cis or
## trans membership (as make_draws() does), and refits every group, a failed refit counting as zero (boot_log2_axes()). A
## dataset whose observed contrast is not finite (a zero or failed observed fit) has no estimate and no p-value. Power is
## bh_power() at ratios above 1, where an untested alternative counts as not called. At ratio 1 the entry is the false-positive
## rate at p < ALPHA among the tested datasets (type I error); power_raw is the share of all datasets with p < ALPHA, and tested
## the share with a p-value. Returns list(power = data.frame of mode, ratio, axis, power_bh, power_raw, tested; sd_null = SD of the
## observed contrast at ratio 1, by mode and axis).
power_modes_row <- function(i, ALPHA, CELL.RATIO, DEPTH.RATIO, DESIGN, EXPOSURE.CV, FRAC, GRID, MEAN.READS, N.MIX, NI, NJ,
                            PI1, RHO, SEED.BASE, SIZE, SIZE.RATIO) {
  row <- GRID[i, ]
  mu_p <- MEAN.READS[row$m]; size <- SIZE[row$p]; rho <- RHO[row$h]; frac <- FRAC[row$f]
  n_p <- DESIGN$N.P[row$n]; n_h <- DESIGN$N.H[row$n]; mu_h <- mu_p * DEPTH.RATIO[row$d]
  n_se <- round(n_p * CELL.RATIO)
  n_cis <- max(2, round(frac * n_h)); n_trans <- n_h - n_cis
  stopifnot(n_trans >= 2, any(SIZE.RATIO == 1), rho >= 0, rho <= 1, rho <= min(SIZE.RATIO))
  modes <- c("cis", "trans"); axes <- c("mu", "disp")
  sdlog <- sqrt(log(1 + EXPOSURE.CV^2))
  expo_draw <- function(n) rlnorm(n, meanlog = -0.5 * sdlog^2, sdlog = sdlog)
  cv2_ext <- rho / size

  set.seed(SEED.BASE + 1e6 + row$n)                      # parental exposures, keyed by design
  EXPO.PSC <- replicate(NJ, expo_draw(n_p), simplify = FALSE)
  EXPO.PSE <- replicate(NJ, expo_draw(n_se), simplify = FALSE)
  set.seed(SEED.BASE + 2e6 + 1000 * row$n + row$f)       # hybrid exposures, keyed by design and f
  EXPO.C <- replicate(NJ, expo_draw(n_cis), simplify = FALSE)
  EXPO.T <- replicate(NJ, expo_draw(n_trans), simplify = FALSE)
  set.seed(SEED.BASE + 4e6 + 1000 * row$n + row$f)       # bootstrap draws, keyed by design and f
  BOOT <- replicate(NI, list(psc = sample.int(n_p, n_p, replace = TRUE), pse = sample.int(n_se, n_se, replace = TRUE),
                             h = sample.int(n_h, n_h, replace = TRUE)), simplify = FALSE)
  BC <- lapply(BOOT, function(b) b$h[b$h <= n_cis])                  # copies of cis cells (hybrid cells 1..n_cis are the cis cells)
  BT <- lapply(BOOT, function(b) b$h[b$h > n_cis] - n_cis)           # copies of trans cells, as positions among the trans cells
  BPSC <- lapply(BOOT, `[[`, "psc")
  BPSE <- lapply(BOOT, `[[`, "pse")

  set.seed(SEED.BASE + i)
  nq <- length(SIZE.RATIO)
  P   <- array(NA_real_, c(length(modes), NJ, nq, length(axes)), dimnames = list(modes, NULL, NULL, axes))
  OBS <- array(NA_real_, c(length(modes), NJ, nq, length(axes)), dimnames = list(modes, NULL, NULL, axes))
  for (j in seq_len(NJ)) {
    ## Draws shared across the ratio sweep: the Sc parent, the trans-effect hybrid (allele ratio 1), and the
    ## Sc allele and extrinsic factor of the cis-effect hybrid, with their bootstrap replicates
    par_sc <- rnbinom(n_p, size = size, mu = mu_p * EXPO.PSC[[j]])
    fit_psc <- .fit_one(par_sc, EXPO.PSC[[j]])
    u_t <- gamma_unit(n_trans, cv2_ext)
    t_sc <- sim_allele_counts(mu_h, EXPO.T[[j]], u_t, size, cv2_ext)
    t_se <- sim_allele_counts(mu_h, EXPO.T[[j]], u_t, size, cv2_ext)
    fit_tsc <- .fit_one(t_sc, EXPO.T[[j]])
    fit_tse <- .fit_one(t_se, EXPO.T[[j]])
    u_c <- gamma_unit(n_cis, cv2_ext)
    c_sc <- sim_allele_counts(mu_h, EXPO.C[[j]], u_c, size, cv2_ext)
    fit_csc <- .fit_one(c_sc, EXPO.C[[j]])
    B.PSC <- boot_log2_axes(par_sc, EXPO.PSC[[j]], BPSC)
    B.TSC <- boot_log2_axes(t_sc, EXPO.T[[j]], BT)
    B.TSE <- boot_log2_axes(t_se, EXPO.T[[j]], BT)
    B.CSC <- boot_log2_axes(c_sc, EXPO.C[[j]], BC)
    for (qi in seq_len(nq)) {
      ratio <- SIZE.RATIO[qi]
      par_se <- rnbinom(n_se, size = size / ratio, mu = mu_p * EXPO.PSE[[j]])
      fit_pse <- .fit_one(par_se, EXPO.PSE[[j]])
      c_se <- sim_allele_counts(mu_h, EXPO.C[[j]], u_c, size / ratio, cv2_ext)
      fit_cse <- .fit_one(c_se, EXPO.C[[j]])
      obs <- rbind(cis = log2_axes(fit_csc, fit_cse), trans = log2_axes(fit_psc, fit_pse) - log2_axes(fit_tsc, fit_tse))
      OBS[, j, qi, ] <- obs[, axes]
      B.PSE <- boot_log2_axes(par_se, EXPO.PSE[[j]], BPSE)
      B.CSE <- boot_log2_axes(c_se, EXPO.C[[j]], BC)
      rep_ <- list(cis = B.CSC - B.CSE, trans = (B.PSC - B.PSE) - (B.TSC - B.TSE))
      for (md in modes) for (ax in axes) if (is.finite(obs[md, ax])) P[md, j, qi, ax] <- sign_boot_p(rep_[[md]][ax, ], sign(obs[md, ax]))
    }
  }
  i0 <- which(SIZE.RATIO == 1)[1]
  power <- do.call(rbind, lapply(modes, function(md) do.call(rbind, lapply(axes, function(ax) {
    pn <- P[md, , i0, ax]
    data.frame(mode = md, ratio = SIZE.RATIO, axis = ax,
               power_bh = vapply(seq_len(nq), function(qi) if (qi == i0) mean(pn < ALPHA, na.rm = TRUE)
                                 else bh_power(pn, P[md, , qi, ax], ALPHA, PI1, N.MIX), numeric(1)),
               power_raw = vapply(seq_len(nq), function(qi) sum(P[md, , qi, ax] < ALPHA, na.rm = TRUE) / NJ, numeric(1)),
               tested = vapply(seq_len(nq), function(qi) mean(!is.na(P[md, , qi, ax])), numeric(1)))
  }))))
  OBS[!is.finite(OBS)] <- NA_real_
  sd_null <- do.call(rbind, lapply(modes, function(md)
    data.frame(mode = md, axis = axes, sd = vapply(axes, function(ax) sd(OBS[md, , i0, ax], na.rm = TRUE), numeric(1)),
               mean = vapply(axes, function(ax) mean(OBS[md, , i0, ax], na.rm = TRUE), numeric(1)))))
  list(power = power, sd_null = sd_null)
}

## f_cross_group: the split fraction f at which cis and trans have equal power at one grid point. w holds one row per f
## with diff = power of cis minus power of trans; `keys` names the grid columns that identify the point. Rows with no
## diff are dropped; a diff of exactly zero gives its f, otherwise the first sign change between neighbouring f values
## is interpolated linearly. f_cross is NA when the two curves do not meet. Returns the key values with f_cross.
f_cross_group <- function(w, keys) {
  stopifnot(all(c(keys, "f", "diff") %in% names(w)))
  out <- w[1, keys, drop = FALSE]
  w <- w[is.finite(w$diff), ]
  w <- w[order(w$f), ]
  k0 <- which(w$diff == 0)[1]
  k  <- which(w$diff[-nrow(w)] * w$diff[-1] < 0)[1]
  out$f_cross <- if (!is.na(k0) && (is.na(k) || k0 <= k)) w$f[k0]
                 else if (!is.na(k)) w$f[k] - w$diff[k] / (w$diff[k + 1] - w$diff[k]) * (w$f[k + 1] - w$f[k])
                 else NA_real_
  out
}

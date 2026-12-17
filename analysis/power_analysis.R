###############################################################
### power_analysis.R
### Section 10 of the pipeline: power of the pipeline's tests.
### Sections 10.1 to 10.8 simulate a difference between two groups
### over mean expression, cell count and burst frequency: a burst-
### frequency (NB size) ratio, tested on the log2 dispersion contrast,
### and a mean ratio, tested on the log2 mean contrast, both as
### Section 2.3 tests them: by the bootstrap sign test, with a failed
### refit counted as zero, no test where an observed fit is zero or
### failed, and the staged bootstrap (1,000 replicates, then 10,000 and
### 100,000 while a test's Monte Carlo bound meets its BH cutoff band).
### Sections 10.9 to 10.14 simulate the cis and trans
### contrasts on paired-allele hybrid data, test both axes (mean and
### dispersion) by the same sign test, and measure the trans versus
### cis power asymmetry: the minimum detectable effect ratio, the
### partition fraction chi of equal power, and the excess null variance of
### trans against 4 / N_P. Section 10.15 classifies simulated genes of
### four worlds (null, cis only, trans only, equal cis and trans) by
### the two-test regulatory classes of Section 3, so the asymmetry is
### seen in the classes it moves genes between. Both simulations report
### power at the size ratio 1.15, the equivalence margin of the
### dispersion classes. The paired alleles are exactly negative
### binomial (pair_gamma()), so cis and trans carry the same true
### effect, at the real design.
###
### Run after analysis.R has written the Section 2 checkpoint
### (section2_checkpoint.rda, which supplies PR, the bootstrap stages,
### the margins and the real design). Functions live in
### R/functions_power.R (this analysis and the cluster scripts) and
### R/functions.R (shared NB fit, sign and equivalence tests, staging
### rule and classes).
### Cluster round trips: this script writes power_inputs.rda (10.1),
### power.sub runs power_grid.R, and 10.2 loads the
### power_output_<k>of<K>.rda files; 10.9 writes power_modes_inputs.rda,
### power_modes.sub runs power_modes_grid.R, and 10.10 loads the
### power_modes_output_<k>of<K>.rda files. Each output echoes the
### inputs it was built from, checked against the current ones.
###############################################################

# here() anchors every path to the project root, so R/setup.R loads from any working
# directory. setup.R checks renv, defines the project paths, class names and color
# palettes, and sources R/functions.R.
library(here)
source(here("R", "setup.R"))
source(here("R", "functions_power.R"))

# Section 2 checkpoint. PR (per-gene sign-test p-values with BH q-values) sets PI1; N.BOOT and the B_<replicates> columns of
# BOOT.STAGE.COUNTS give the replicates of each bootstrap stage the total grid stages through; CLASS.MARGIN holds the log2 equivalence
# margins (CLASS.DELTA.PHI = log2(1.15) for the dispersion, the smallest difference the power analysis is designed to detect, so both size
# grids hold its ratio, and the mean margin, which the mean grid holds) and CLASS.SIG the level of the classes; the hybrid and parent cell
# counts, exposures, fits and partition fractions give the real design of the cis and trans simulations (MODES.REAL, 10.9).
SEC2 <- new.env()
load(ckpt_path(2), envir = SEC2)
SEC2.NEEDED <- c("PR", "BURST.CONTRASTS", "N.BOOT", "CLASS.DELTA.PHI", "CLASS.MARGIN", "CLASS.SIG", "BOOT.STAGE.COUNTS", "HYB.SC", "HYB.SE", "GENES", "CONTRAST.FITS",
                 "SPLIT.FRAC", "EXPO.HYB.SC", "EXPO.HYB.SE", "EXPO.MIX.SC", "EXPO.MIX.SE")
if (!all(SEC2.NEEDED %in% ls(SEC2)))
  stop("The Section 2 checkpoint lacks ", paste(setdiff(SEC2.NEEDED, ls(SEC2)), collapse = ", "), "; rerun Section 2.")
PR     <- SEC2$PR
N.BOOT <- SEC2$N.BOOT
MARGIN.RATIO <- 2^SEC2$CLASS.DELTA.PHI   # the size ratio at the equivalence margin, 1.15
CLASS.MARGIN <- SEC2$CLASS.MARGIN        # log2 margins of the equivalence tests by quantity (mean, disp, ...)
CLASS.SIG    <- SEC2$CLASS.SIG
# The staged bootstrap of Section 2.3: the replicates of stages 1, 3 and 4 (stage 2 reruns stage 1 with the shift) and STAGE.EPS, the Monte Carlo
# error level of the bound that decides who continues. The stage counts are the B_<replicates> columns of BOOT.STAGE.COUNTS; STAGE.EPS is read
# from the checkpoint when it holds it, else it is the value Section 2.3 sets (0.001).
N.BOOT.STAGE <- setNames(as.numeric(sub("^B_", "", grep("^B_", names(SEC2$BOOT.STAGE.COUNTS), value = TRUE))), c("stage1", "stage3", "stage4"))
STAGE.EPS    <- if (exists("STAGE.EPS", envir = SEC2, inherits = FALSE)) SEC2$STAGE.EPS else 0.001
stopifnot(N.BOOT.STAGE[["stage1"]] == N.BOOT, !is.unsorted(N.BOOT.STAGE, strictly = TRUE), is.numeric(STAGE.EPS), length(STAGE.EPS) == 1,
          STAGE.EPS > 0, STAGE.EPS < 1)

# Real design of the hybrid simulations: hybrid and parent cell counts, the partition fractions chi the pipeline chose,
# the hybrid-to-parent per-allele depth ratio, and the allele correlation across genes that sets the rho grid.
# N.P is the harmonic mean of the two parent counts, the N_p of var_trans - var_cis = 4 / N_p (2 / N.PSC + 2 / N.PSE).
MODES.REAL <- local({
  genes <- SEC2$GENES
  fits <- SEC2$CONTRAST.FITS
  ## Per-allele depth ratio: each hybrid allele's offset (its own genome's library over the reference) over its parent's offset,
  ## averaged over the two species
  depth <- mean(c(mean(SEC2$EXPO.HYB.SC) / mean(SEC2$EXPO.MIX.SC), mean(SEC2$EXPO.HYB.SE) / mean(SEC2$EXPO.MIX.SE)))
  ## Allele-pair residual correlation per gene, disattenuated by the alleles' reliabilities (gene_reliability(), the biological share of each allele's
  ## variance);
  ## it estimates rho, the latent allele correlation of the generator
  r_sc <- nb_residuals(SEC2$HYB.SC[genes, ], SEC2$EXPO.HYB.SC, fits$HYB.SC[genes, ])
  r_se <- nb_residuals(SEC2$HYB.SE[genes, ], SEC2$EXPO.HYB.SE, fits$HYB.SE[genes, ])
  attn <- sqrt(gene_reliability(fits["HYB.SC"], genes, expos = list(HYB.SC = SEC2$EXPO.HYB.SC), kind = "residual") *
               gene_reliability(fits["HYB.SE"], genes, expos = list(HYB.SE = SEC2$EXPO.HYB.SE), kind = "residual"))
  rho_true <- row_cor(r_sc, r_se) / attn
  rho_true <- rho_true[is.finite(rho_true) & attn > 0.2]
  n_psc <- length(SEC2$EXPO.MIX.SC); n_pse <- length(SEC2$EXPO.MIX.SE)
  list(N.H = ncol(SEC2$HYB.SC), N.PSC = n_psc, N.PSE = n_pse, N.P = 2 / (1 / n_psc + 1 / n_pse),
       depth = depth, rho_true = rho_true, chi = unlist(SEC2$SPLIT.FRAC[c("chi_mean", "chi_disp")]))
})
rm(SEC2)

console_start(10)
set.seed(SEED.SECTION + 10)
##############################################################################
## 10. POWER ANALYSIS                                                       ##
##############################################################################
# Run through 10.1 to build power_inputs.rda, then submit
# power.sub (a SLURM job array) to the cluster. Once every power_output_<k>of<K>.rda
# exists, run 10.2 onward to reshape them back into POWER (dispersion axis) and
# POWER.MEAN (mean axis) and reproduce every plot.

# Significance level for power analysis. Power is judged at this Benjamini-Hochberg
# FDR (q < ALPHA), matching the gene-level analysis.
ALPHA <- 0.05
# Average number of reads per cell, before per-cell capture-depth scaling.
MEAN.READS <- c(0.25,0.5,1,2,4,8,16,32,64,128)
# Burst frequency: the NB size alpha = 1 / phi of the reference group.
SIZE <- c(0.5,1,2,4,8,16,32,64,128,256)
# Ratio of SIZE between the two groups. 1 confirms the false positive
# rate is controlled; 1.15 is the equivalence margin of the dispersion classes (MARGIN.RATIO, a 15%
# change of phi), the difference the power analysis is designed to detect, so its power is reported (10.7).
SIZE.RATIO <- c(1,1.1,1.15,1.25,1.5,1.75,2,3,4,6,8,12)
MARGIN.Q <- which(abs(SIZE.RATIO - MARGIN.RATIO) < 1e-6)
stopifnot("SIZE.RATIO must hold the margin ratio 2^CLASS.DELTA.PHI" = length(MARGIN.Q) == 1)
# Ratio of the mean between the two groups at equal size, the effect on the log2 mean contrast. The mean is estimated
# far more precisely than the dispersion, so the grid reaches down to 2%, and it holds the mean's equivalence margin
# (2^CLASS.MARGIN[["mean"]], MEAN.MARGIN.RATIO), whose power is reported beside that of the dispersion (10.7).
MEAN.MARGIN.RATIO <- round(2^CLASS.MARGIN[["mean"]], 4)
MEAN.RATIO <- sort(unique(c(1, 1.02, 1.05, 1.1, 1.15, 1.25, 1.5, 2, MEAN.MARGIN.RATIO)))
MARGIN.R <- which(MEAN.RATIO == MEAN.MARGIN.RATIO)

# Reference-group (Sc) cell count, evenly spaced.
N.CELLS <- c(400, 800, 1600, 2400)
# Se:Sc cell-count ratio. Set to 1, equal group sizes.
CELL.RATIO <- 1

# Per-cell capture-depth coefficient of variation.
EXPOSURE.CV <- 0.8

# Simulated datasets per row. Staging multiplies the cost of a row about tenfold (power.sub: most alternatives continue to the second stage,
# as the pipeline's significant genes do, and a few hundred datasets per row to the third), so the grid runs 500 datasets per row: a binomial SE of
# about 0.01 on the false-positive rate and 0.02 on power.
NJ <- 500

NI <- N.BOOT.STAGE[["stage1"]] # bootstrap replicates every dataset gets, the pipeline's first stage; unsettled tests continue to the later stages
# PI1, the share of truly different genes in the simulated mixture. The share of genes called is the product of this share and the power, so it falls
# short of the share of true effects wherever power is below 1. PI1 is instead the share of nonzero true effects behind the parental log2 dispersion
# contrast, 1 - pi0 of the empirical Bayes deconvolution of Section 3 (eb_effect_share(): a point mass at zero and zero-centred normals, fitted to the
# estimates and their bootstrap SEs), held within 0.02 and 0.5. PI1.OBS, the share called by BH, is kept as a second scenario: the classes of 10.15 are
# computed at both, since they are recomputed locally. The cis and trans simulations (10.9) use the same PI1 for their own BH families.
PI1.OBS <- min(0.5, max(0.02, mean(PR$disp_total_q < ALPHA, na.rm = TRUE)))
PI1.EB <- local({
  bc <- SEC2$BURST.CONTRASTS
  r <- eb_effect_share(bc$disp_total_est, bc$disp_total_se, delta = SEC2$CLASS.DELTA.PHI, B = 0)
  if (is.null(r)) NA_real_ else 1 - r[["pi0"]]
})
PI1 <- if (is.finite(PI1.EB)) min(0.5, max(0.02, PI1.EB)) else PI1.OBS
cat(sprintf("PI1 = %.3f (empirical Bayes share of nonzero parental log2 dispersion effects %.3f); share called by BH at q < %.2f: %.3f\n",
            PI1, PI1.EB, ALPHA, PI1.OBS))
N.MIX <- 50 # Random mixtures averaged per grid cell
SEED.BASE <- 1

## 10.1 Grid definition and cluster submission
# Each row covers one (MEAN.READS, N.CELLS, SIZE) combination and returns power for every SIZE.RATIO value (dispersion
# axis) and every MEAN.RATIO value (mean axis) at once (power_grid_row()). Each axis is staged as Section 2.3 stages its
# mean and dispersion families: every dataset gets N.BOOT.STAGE[["stage1"]] replicates, and in each BH family of the
# simulation (the null datasets pooled with a share PI1 of one ratio's datasets, N.MIX mixtures) a dataset continues to
# N.BOOT.STAGE[["stage3"]] and then N.BOOT.STAGE[["stage4"]] fresh replicates while its Clopper-Pearson bound at level
# 1 - STAGE.EPS meets the band of the family's BH cutoff (staged_bh_power(), the rule of stage_unsettled()). So BH power
# at small effects is not held down by the p-value floor of the first stage, 2 / (N.BOOT + 1), any more than the pipeline's calls are.
GRID <- expand.grid(m = seq_along(MEAN.READS), n = seq_along(N.CELLS), p = seq_along(SIZE))

## ---- Cluster round trip: SLURM job array power.sub (Rscript power_grid.R, one task per array index) ----
## Reads power_inputs.rda (saved below), writes one power_output_<k>of<K>.rda
## per array task (ROWS.PART, RESULTS.PART, KEY.PART), reshaped into POWER and POWER.MEAN in 10.2.
## POWER.KEY holds every input; each task echoes it as KEY.PART, so an output built
## from other inputs is refused in 10.2.
POWER.KEY <- list(GRID = GRID, MEAN.READS = MEAN.READS, N.CELLS = N.CELLS, SIZE = SIZE, SIZE.RATIO = SIZE.RATIO, MEAN.RATIO = MEAN.RATIO,
                  EXPOSURE.CV = EXPOSURE.CV, CELL.RATIO = CELL.RATIO, ALPHA = ALPHA, NJ = NJ, N.BOOT.STAGE = N.BOOT.STAGE,
                  STAGE.EPS = STAGE.EPS, PI1 = PI1, N.MIX = N.MIX, SEED.BASE = SEED.BASE)
save(GRID, MEAN.READS, N.CELLS, SIZE, SIZE.RATIO, MEAN.RATIO, EXPOSURE.CV, CELL.RATIO, ALPHA, NJ, N.BOOT.STAGE, STAGE.EPS, PI1, N.MIX, SEED.BASE,
     POWER.KEY, file = file.path(INPUT.DIR, "power_inputs.rda"))

cat(sprintf("power grid inputs written: %d rows x %d SIZE.RATIO and %d MEAN.RATIO values, stages of %s replicates (STAGE.EPS %g)\n", nrow(GRID),
            length(SIZE.RATIO), length(MEAN.RATIO), paste(format(N.BOOT.STAGE, scientific = FALSE, big.mark = ","), collapse = ", "), STAGE.EPS))
cat("Submit power.sub (job array) now; resume below once every power_output_<k>of<K>.rda exists.\n")
## ---- end cluster round trip (power_output_<k>of<K>.rda files are loaded in 10.2) ----

## 10.2 Reshape cluster output into the POWER arrays
# Each array task writes the GRID rows it computed (ROWS.PART) and one power_grid_row() result per row
# (RESULTS.PART). Rows are placed back in GRID order, so the result does not depend on
# how many array tasks were used.
PART.FILES <- list.files(OUTPUT.DIR, pattern = "^power_output_[0-9]+of[0-9]+\\.rda$", full.names = TRUE)
stopifnot(length(PART.FILES) > 0)
POWER.RES <- vector("list", nrow(GRID))
for (f in PART.FILES) {
  e <- new.env()
  load(f, envir = e)
  check_cluster_key(e$KEY.PART, POWER.KEY, basename(f), "power_grid.R (power.sub)")
  POWER.RES[e$ROWS.PART] <- e$RESULTS.PART
}
stopifnot(!any(vapply(POWER.RES, is.null, logical(1))))   # every array task must have finished before reshaping

## Dimensions: mean reads (M), cell count (N), burst-frequency SIZE (P), and SIZE.RATIO (Q) or MEAN.RATIO (R). POWER and POWER.MEAN hold the staged BH
## power (at ratio 1 the false-positive rate at p < ALPHA, from the first stage), POWER.STAGE1 and POWER.MEAN.STAGE1 the BH power of the first stage
## alone in the same mixtures, and MEAN.LEAK the rate of p < ALPHA of the log2 mean contrast in the dispersion sweep, where the mean carries no effect.
DIM.Q <- c(length(MEAN.READS), length(N.CELLS), length(SIZE), length(SIZE.RATIO))
DIM.R <- c(length(MEAN.READS), length(N.CELLS), length(SIZE), length(MEAN.RATIO))
POWER <- POWER.STAGE1 <- MEAN.LEAK <- TESTED.DISP <- array(NA_real_, dim = DIM.Q)
POWER.MEAN <- POWER.MEAN.STAGE1 <- array(NA_real_, dim = DIM.R)
for (i in seq_len(nrow(GRID))) {
  r <- POWER.RES[[i]]; g <- GRID[i, ]
  POWER[g$m, g$n, g$p, ] <- r$disp; POWER.STAGE1[g$m, g$n, g$p, ] <- r$disp_stage1; MEAN.LEAK[g$m, g$n, g$p, ] <- r$mean_leak
  TESTED.DISP[g$m, g$n, g$p, ] <- r$tested_disp
  POWER.MEAN[g$m, g$n, g$p, ] <- r$mean; POWER.MEAN.STAGE1[g$m, g$n, g$p, ] <- r$mean_stage1
}
save(POWER, POWER.STAGE1, POWER.MEAN, POWER.MEAN.STAGE1, MEAN.LEAK, file = file.path(OUTPUT.DIR, "power.rda"))

## Type I error of both axes: the false-positive rate at p < ALPHA of the null datasets (ratio 1, the same datasets for both axes), and of the mean axis
## at every SIZE.RATIO (the dispersion differs, the mean does not). Binomial SE per grid point sqrt(ALPHA (1 - ALPHA) / NJ). tested_disp is the share
## of null datasets with a dispersion test (both observed fits positive).
POWER.TYPE1 <- data.frame(expand.grid(mean_reads = MEAN.READS, n_cells = N.CELLS, size = SIZE), disp = as.vector(POWER[, , , SIZE.RATIO == 1]),
                          mean = as.vector(POWER.MEAN[, , , MEAN.RATIO == 1]), mean_leak_max = as.vector(apply(MEAN.LEAK, 1:3, max, na.rm = TRUE)),
                          tested_disp = as.vector(TESTED.DISP[, , , SIZE.RATIO == 1]))
write.csv(POWER.TYPE1, file.path(TABLE.DIR, "power_type1.csv"), row.names = FALSE)
cat(sprintf(paste0("type I error at ratio 1 (nominal %.2f, binomial SE per point %.3f), mean and max over the grid: dispersion %.3f / %.3f, mean %.3f / %.3f;\n",
                   "mean axis under a dispersion difference, max over the grid and SIZE.RATIO: %.3f\n"), ALPHA, sqrt(ALPHA * (1 - ALPHA) / NJ),

            mean(POWER.TYPE1$disp, na.rm = TRUE), max(POWER.TYPE1$disp, na.rm = TRUE), mean(POWER.TYPE1$mean, na.rm = TRUE),
            max(POWER.TYPE1$mean, na.rm = TRUE), max(MEAN.LEAK, na.rm = TRUE)))

## The staging: the datasets of every grid point, axis and ratio that reached each stage (stage 1: those with a p-value; the null datasets are those of
## ratio 1), with the family members still unsettled after the last stage, and the change of BH power the later stages bring.
STAGE.REACHED <- do.call(rbind, lapply(seq_len(nrow(GRID)), function(i) cbind(mean_reads = MEAN.READS[GRID$m[i]], n_cells = N.CELLS[GRID$n[i]],
                                                                             size = SIZE[GRID$p[i]], POWER.RES[[i]]$reached)))
write.csv(STAGE.REACHED, file.path(TABLE.DIR, "power_stage_counts.csv"), row.names = FALSE)
cat("datasets that reached each stage, summed over the grid (axis by replicates; each grid point has NJ datasets per ratio):\n")
print(xtabs(datasets ~ axis + B, data = STAGE.REACHED))
cat("family members still unsettled after the last stage, mean per family summed over the grid, by axis:\n")
print(round(tapply(STAGE.REACHED$unsettled_last, STAGE.REACHED$axis, sum, na.rm = TRUE), 1))
cat("BH power, staged minus first stage alone: median and max over the grid, by SIZE.RATIO (dispersion) and MEAN.RATIO (mean):\n")
print(round(rbind(ratio = SIZE.RATIO, median = apply(POWER - POWER.STAGE1, 4, median, na.rm = TRUE), max = apply(POWER - POWER.STAGE1, 4, max, na.rm = TRUE)), 3))
print(round(rbind(ratio = MEAN.RATIO, median = apply(POWER.MEAN - POWER.MEAN.STAGE1, 4, median, na.rm = TRUE),
                  max = apply(POWER.MEAN - POWER.MEAN.STAGE1, 4, max, na.rm = TRUE)), 3))

## Value of each POWER dimension
POWER.GRID <- list(M = MEAN.READS, N = N.CELLS, P = SIZE, Q = SIZE.RATIO)
LOG2.READS.AXIS <- list(at = c(-2, -1, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10), labels = -2:10, mgp = c(3, 0.4, 0))

## 10.3 Figure 1: power vs mean expression, panels over N.CELLS x SIZE.RATIO
power_line_figure("Power.Analysis.grid_mean_by_ncells.pdf", POWER, POWER.GRID, "N", "M", x = "Q", series = "P",
  main_fmt = "Mean=%2$s Sc N.Cells=%1$s", legend_labels = paste0("SIZE = ", SIZE), legend_title = "Burst frequency",
  xlab = "SIZE Ratio", ticks = TRUE)
power_line_figure("Power.Analysis.1.pdf", POWER, POWER.GRID, "N", "Q", x = "M", series = "P",
  main_fmt = "SIZE Ratio = %2$s\nSc # Cells = %1$s", legend_labels = paste0("SIZE = ", SIZE), legend_title = "Burst frequency",
  styled = c(LOG2.READS.AXIS, list(cex_axis = 0.6, xlab = expression('log'[2]*'(Average Reads per Cell)'), xlab_mgp = c(1.2, 1, 0), xlab_cex = 0.6)))

## 10.4 Supplementary diagnostic grids: every other pairing of the four
# grid axes (mean, burst frequency, SIZE.RATIO, N.CELLS)
power_line_figure("Power.Analysis.grid_ncells_by_mean.pdf", POWER, POWER.GRID, "Q", "M", x = "N", series = "P",
  main_fmt = "Ratio=%1$s Mean=%2$s", legend_labels = paste0("SIZE = ", SIZE), legend_title = "Burst frequency",
  log_x = FALSE, xlab = "Sc Cell Count")
power_line_figure("Power.Analysis.grid_logmean_by_size_ratio.pdf", POWER, POWER.GRID, "P", "Q", x = "M", series = "N",
  main_fmt = "SIZE=%1$s Ratio=%2$s", legend_labels = paste0("Sc Cells = ", N.CELLS), legend_title = "Sc Cell Count",
  xlab = "log2(Mean Reads)")
power_line_figure("Power.Analysis.grid_size_by_ratio.pdf", POWER, POWER.GRID, "M", "Q", x = "P", series = "N",
  main_fmt = "MEAN=%1$s Ratio=%2$s", legend_labels = paste0("Sc Cells = ", N.CELLS), legend_title = "Sc Cell Count",
  xlab = expression('log'[2]*'(SIZE)'))
power_line_figure("Power.Analysis.grid_sizeratio_by_mean.pdf", POWER, POWER.GRID, "P", "M", x = "Q", series = "N",
  main_fmt = "SIZE=%1$s Mean=%2$s", legend_labels = paste0("Sc Cells = ", N.CELLS), legend_title = "Sc Cell Count",
  xlab = "SIZE.RATIO", ticks = TRUE)
power_line_figure("Power.Analysis.grid_sizeratio_by_ncells_full.pdf", POWER, POWER.GRID, "P", "N", x = "Q", series = "M",
  main_fmt = "SIZE=%1$s Sc Cell Number=%2$s", legend_labels = paste0("Mean = ", MEAN.READS), legend_title = "Reads/cell",
  xlab = "SIZE.RATIO", ticks = TRUE)
power_line_figure("Power.Analysis.grid_ncells_by_size_ratio_full.pdf", POWER, POWER.GRID, "P", "Q", x = "N", series = "M",
  main_fmt = "SIZE=%1$s Ratio=%2$s", legend_labels = paste0("Mean = ", MEAN.READS), legend_title = "Reads/cell",
  log_x = FALSE, xlab = "Sc Cell Count")

## 10.5 Figure 2: power vs burst frequency, panels over N.CELLS x SIZE.RATIO
power_line_figure("Power.Analysis.2.pdf", POWER, POWER.GRID, "N", "Q", x = "P", series = "M", mar = c(4.5, 3, 2, 1),
  main_fmt = "SIZE Ratio = %2$s\nSc # Cells = %1$s", legend_labels = paste0("Mean = ", MEAN.READS), legend_title = "Reads/cell",
  styled = list(at = log2(SIZE), labels = SIZE, cex_axis = 0.55, mgp = c(3, 0.7, 0), las = 2, tcl = -0.3,
                xlab = "Burst Frequency (SIZE)", xlab_mgp = c(3.3, 1, 0), xlab_cex = 0.6))
power_line_figure("Power.Analysis.grid_size_by_ncells_mean.pdf", POWER, POWER.GRID, "N", "M", x = "P", series = "Q",
  main_fmt = "Sc Cell Number=%1$s Mean=%2$s", legend_labels = paste0("Ratio = ", SIZE.RATIO), legend_title = "SIZE ratio",
  xlab = expression('log'[2]*'(SIZE)'))
power_line_figure("Power.Analysis.grid_ncells_by_size_mean.pdf", POWER, POWER.GRID, "P", "M", x = "N", series = "Q",
  main_fmt = "SIZE=%1$s Mean=%2$s", legend_labels = paste0("Ratio = ", SIZE.RATIO), legend_title = "SIZE ratio",
  log_x = FALSE, xlab = "Sc Cell Count")

## 10.6 Figure 3: power vs mean expression, panels over N.CELLS x SIZE
power_line_figure("Power.Analysis.3.pdf", POWER, POWER.GRID, "N", "P", x = "M", series = "Q",
  main_fmt = "SIZE = %2$s\nSc # Cells = %1$s", legend_labels = paste0("Ratio = ", SIZE.RATIO), legend_title = "SIZE ratio",
  styled = c(LOG2.READS.AXIS, list(cex_axis = 0.55, xlab = expression('log'[2]*'(Average Reads per Cell)'), xlab_mgp = c(1.4, 1, 0), xlab_cex = 0.8)))

## 10.7 Heatmap A: power at the SIZE.RATIO nearest 2 over mean expression x cell count, one panel per burst frequency,
## with the 80% power contour
HM.Q <- which.min(abs(SIZE.RATIO - 2))
power_heatmap_pdf("Power.Analysis.heatmap_mean_by_ncells.pdf", POWER[, , , HM.Q], MEAN.READS, N.CELLS,
                  zlim = c(0, 1), cols = COLOR.SEQ, mains = paste0("SIZE = ", SIZE), cex_main = 0.85, contour_at = 0.8)
colorbar_pdf("Power.Analysis.heatmap_colorbar.pdf", c(0, 1), COLOR.SEQ, xlab = paste0("Power to detect SIZE.RATIO = ", round(SIZE.RATIO[HM.Q], 2)),
             at = c(0, 0.2, 0.4, 0.6, 0.8, 1.0), labels = c("0%", "20%", "40%", "60%", "80%", "100%"))

## Power at the equivalence margin (SIZE.RATIO = MARGIN.RATIO, a 15% change of phi): the heatmap over mean expression x
## cell count, and POWER.MARGIN, the power at every (mean reads, cell count, size), with the share of grid points at 80% power
## or more by cell count. The console shows the cell count nearest the real Sc parent count.
power_heatmap_pdf("Power.Analysis.heatmap_mean_by_ncells_margin.pdf", POWER[, , , MARGIN.Q], MEAN.READS, N.CELLS,
                  zlim = c(0, 1), cols = COLOR.SEQ, mains = paste0("SIZE = ", SIZE, ", ratio ", MARGIN.RATIO), cex_main = 0.85, contour_at = 0.8)
POWER.MARGIN <- data.frame(expand.grid(mean_reads = MEAN.READS, n_cells = N.CELLS, size = SIZE), ratio = MARGIN.RATIO,
                           power = as.vector(POWER[, , , MARGIN.Q]))
write.csv(POWER.MARGIN, file.path(TABLE.DIR, "power_at_margin.csv"), row.names = FALSE)
cat(sprintf("power at the equivalence margin (SIZE.RATIO = %s): share of (mean reads, size) points with power >= 0.8, by Sc cell count:\n", MARGIN.RATIO))
print(round(tapply(POWER.MARGIN$power >= 0.8, POWER.MARGIN$n_cells, mean), 3))
HM.N <- which.min(abs(N.CELLS - MODES.REAL$N.PSC))
cat(sprintf("power at SIZE.RATIO = %s with %d Sc cells (nearest the real %d), SIZE (rows) by mean reads (columns):\n",
            MARGIN.RATIO, N.CELLS[HM.N], MODES.REAL$N.PSC))
print(round(t(matrix(POWER[, HM.N, , MARGIN.Q], length(MEAN.READS), dimnames = list(mean_reads = MEAN.READS, size = SIZE))), 2))

## Mean axis: power of the log2 mean contrast against MEAN.RATIO (panels over cell count x burst frequency, one line per mean reads), and the power at
## the mean's equivalence margin (MEAN.MARGIN.RATIO) over mean expression x cell count, with POWER.MEAN.MARGIN, the power at every grid point there.
## Beside the dispersion's power at its own margin, this compares the two axes at the margins their classes are built on.
power_line_figure("Power.Analysis.mean_axis.pdf", POWER.MEAN, list(M = MEAN.READS, N = N.CELLS, P = SIZE, Q = MEAN.RATIO), "N", "P", x = "Q", series = "M",
  main_fmt = "Sc Cells=%1$s SIZE=%2$s", legend_labels = paste0("Mean = ", MEAN.READS), legend_title = "Reads/cell",
  xlab = "Mean ratio", ticks = TRUE)
power_heatmap_pdf("Power.Analysis.mean_heatmap_margin.pdf", POWER.MEAN[, , , MARGIN.R], MEAN.READS, N.CELLS, zlim = c(0, 1), cols = COLOR.SEQ,
                  mains = paste0("SIZE = ", SIZE, ", mean ratio ", MEAN.MARGIN.RATIO), cex_main = 0.85, contour_at = 0.8)
POWER.MEAN.MARGIN <- data.frame(expand.grid(mean_reads = MEAN.READS, n_cells = N.CELLS, size = SIZE), ratio = MEAN.MARGIN.RATIO,
                                power = as.vector(POWER.MEAN[, , , MARGIN.R]))
write.csv(POWER.MEAN.MARGIN, file.path(TABLE.DIR, "power_mean_at_margin.csv"), row.names = FALSE)
cat(sprintf("mean axis: power at its equivalence margin (mean ratio %s), share of (mean reads, size) points with power >= 0.8, by Sc cell count:\n",
            MEAN.MARGIN.RATIO))
print(round(tapply(POWER.MEAN.MARGIN$power >= 0.8, POWER.MEAN.MARGIN$n_cells, mean), 3))

## 10.8 Heatmap B: minimum detectable SIZE.RATIO, one panel per burst frequency
## Minimum detectable SIZE.RATIO: the smallest SIZE.RATIO (ratios in ascending order) at which power
## reaches 80%, one number per (MEAN.READS, N.CELLS, SIZE) in place of the full power-vs-ratio curve.
## Lower means more sensitive. NA when even the largest tested ratio misses the target, which image()
## renders as blank.
MDR <- apply(POWER, 1:3, function(pw) SIZE.RATIO[which(pw >= 0.8)[1]])
MDR.COLS <- rev(COLOR.SEQ)
MDR.ZLIM <- log2(range(SIZE.RATIO))
power_heatmap_pdf("Power.Analysis.min_detectable_ratio.pdf", log2(MDR), MEAN.READS, N.CELLS, zlim = MDR.ZLIM, cols = MDR.COLS,
                  mains = paste0("SIZE = ", SIZE, "\n(blank = not detectable by ratio=", max(SIZE.RATIO), ")"), cex_main = 0.7)
colorbar_pdf("Power.Analysis.min_detectable_ratio_colorbar.pdf", MDR.ZLIM, MDR.COLS, xlab = "Minimum detectable SIZE.RATIO (80% power)",
             at = log2(SIZE.RATIO), labels = SIZE.RATIO, cex_axis = 0.7)
## The same for the mean axis: the smallest MEAN.RATIO at which the power of the log2 mean contrast reaches 80%.
MDR.MEAN <- apply(POWER.MEAN, 1:3, function(pw) MEAN.RATIO[which(pw >= 0.8)[1]])
power_heatmap_pdf("Power.Analysis.mean_min_detectable_ratio.pdf", log2(MDR.MEAN), MEAN.READS, N.CELLS, zlim = log2(range(MEAN.RATIO)), cols = MDR.COLS,
                  mains = paste0("SIZE = ", SIZE, "\n(blank = not detectable by mean ratio=", max(MEAN.RATIO), ")"), cex_main = 0.7)

# Checkpoint
save(GRID, MEAN.READS, N.CELLS, SIZE, SIZE.RATIO, MEAN.RATIO, EXPOSURE.CV, CELL.RATIO, ALPHA, NJ, NI, N.BOOT.STAGE, STAGE.EPS, PI1, N.MIX, SEED.BASE,
     MARGIN.RATIO, MEAN.MARGIN.RATIO, POWER, POWER.STAGE1, POWER.MEAN, POWER.MEAN.STAGE1, MEAN.LEAK, POWER.TYPE1, STAGE.REACHED, POWER.MARGIN,
     POWER.MEAN.MARGIN, MDR, MDR.MEAN, file = ckpt_path(10))

##############################################################################
## 10.9 CIS AND TRANS POWER ON PAIRED-ALLELE DATA                           ##
##############################################################################
# Sections 10.1 to 10.8 simulate one two-group contrast. The pipeline tests two others:
# cis (the alleles of the same hybrid cells) and trans (the parental ratio minus the hybrid allele ratio).
# Sections 10.9 to 10.14 simulate each with the data structure and the test the pipeline uses
# (power_modes_row() in R/functions_power.R): the bootstrap sign test on the mean and the dispersion axis,
# with the hybrid cells resampled whole, so the modes are directly comparable at the same effect and depth. The effect stays SIZE.RATIO, a
# ratio of NB sizes (burst frequency), in log2 units:
#   null          ratio 1 everywhere
#   cis effect    hybrid allele ratio = ratio, parental ratio = ratio (trans = 0)
#   trans effect  hybrid allele ratio = 1, parental ratio = ratio (cis = 0)
# Hybrid cells carry two alleles built from a shared gamma (pair_gamma()): with allele shapes a_c = SIZE and
# a_e = SIZE / ratio (a_r = 1 / phi_r) and a shared shape a_0 = rho min(a_c, a_e), each allele's latent factor
# (G_0 + G_r) / a_r, G_0 ~ Gamma(a_0) and G_r ~ Gamma(a_r - a_0), is exactly Gamma(a_r, rate a_r), so every allele is
# exactly negative binomial with its size, as the parents are, and the cis and trans contrasts carry the same true
# effect, log2 ratio. The two factors correlate at a_0 / sqrt(a_c a_e): rho for alleles of equal size (the trans cells
# and the null), rho / sqrt(ratio) in the cis cells at ratio, where the shared covariance stays rho / SIZE. rho is
# feasible over [0, 1] at every ratio. rho = 0 gives unpaired alleles and, as a control, cis and trans should then follow
# the total result. The check below confirms the gamma law, the NB dispersion, the cis effect and the correlation.
cat(sprintf("real design: N.H = %d hybrid cells, N.PSC = %d Sc and N.PSE = %d Se parent cells (harmonic mean %.0f), hybrid-to-parent per-allele depth ratio %.2f\n",
            MODES.REAL$N.H, MODES.REAL$N.PSC, MODES.REAL$N.PSE, MODES.REAL$N.P, MODES.REAL$depth))
cat("disattenuated allele-pair correlation across genes (quantiles):\n")
print(round(quantile(MODES.REAL$rho_true, c(0.1, 0.25, 0.5, 0.75, 0.9)), 3))
cat("pipeline partition fractions (chi_mean, chi_disp):", round(MODES.REAL$chi, 3), "\n")

# Grid. The reduced grid below is a first pass: a subset of mean reads and size with the full rho and chi
# sweeps, at the real design; extend MEAN.READS.M, SIZE.M, NJ.M and NI.M for the full grid.
# The design is the real one: the Sc and Se parent cell counts and the hybrid cell count of the Section 2 checkpoint.
# The rho grid is the control (0) and the 10th, 50th and 90th percentiles of the disattenuated allele
# correlation across genes, the latent correlation of two alleles of equal size in the generator. The map from the
# data to rho is approximate: the Pearson-residual correlation is disattenuated by estimated reliabilities, so rho is
# a latent-correlation scale, not a fitted parameter.
# The chi grid spans the partition fractions and adds the pipeline's own chi_mean and chi_disp. The depth grid is
# the observed hybrid-to-parent per-allele depth ratio. The size ratios hold the margin ratio 1.15.
MEAN.READS.M <- MEAN.READS[c(5, 7)]                 # 4 and 16 reads per cell
SIZE.M       <- SIZE[c(3, 5)]                       # 2 and 8
DESIGN.M     <- data.frame(N.PSC = MODES.REAL$N.PSC, N.PSE = MODES.REAL$N.PSE, N.H = MODES.REAL$N.H)
RHO.M        <- unique(round(c(0, pmin(0.95, pmax(0, quantile(MODES.REAL$rho_true, c(0.1, 0.5, 0.9))))), 3))   # a percentile at 0 joins the control
CHI.M        <- sort(unique(round(c(0.1, 0.2, 0.3, 0.4, 0.5, MODES.REAL$chi[is.finite(MODES.REAL$chi)]), 3)))
DEPTH.RATIO.M <- round(MODES.REAL$depth, 3)
SIZE.RATIO.M <- c(1, 1.15, 1.25, 1.5, 2, 3, 4, 6, 8)
MARGIN.QM <- which(abs(SIZE.RATIO.M - MARGIN.RATIO) < 1e-6)
stopifnot("SIZE.RATIO.M must hold the margin ratio 2^CLASS.DELTA.PHI" = length(MARGIN.QM) == 1)
NJ.M <- 200    # simulated datasets per row
NI.M <- 2000   # bootstrap replicates per dataset; the pipeline starts at N.BOOT (1,000) and stages unsettled genes to 10^4 and 10^5
# BH power needs the null p-values to resolve small values: the smallest p-value is 2 / (NI.M + 1), and BH
# over the pooled null and alternative datasets rejects only when enough alternatives sit at or below
# ALPHA * rank / total. A small NI.M therefore makes the BH power curve a step that stays at zero until the raw power
# is high. The number of alternatives that must reach the p-value floor is checked here, and the tables fall back
# to the raw rejection rate (p < ALPHA) when it is large.
N.ALT.M <- round(NJ.M * PI1 / (1 - PI1))
BH.NEED <- ceiling((NJ.M + N.ALT.M) * (2 / (NI.M + 1)) / ALPHA)
MODES.PW.COL <- if (BH.NEED <= 0.1 * N.ALT.M) "power_bh" else "power_raw"
cat(sprintf("BH needs %d alternatives at the p-value floor (of %d); tables and curves use %s\n", BH.NEED, N.ALT.M, MODES.PW.COL))
GRID.M <- expand.grid(m = seq_along(MEAN.READS.M), p = seq_along(SIZE.M), h = seq_along(RHO.M),
                      x = seq_along(CHI.M), n = seq_len(nrow(DESIGN.M)), d = seq_along(DEPTH.RATIO.M))

# Generator check (paired_alleles_check(), 100,000 cells per point) at every (mean reads, size, rho) of the grid, for the
# pair of equal sizes (ratio 1) and the most unequal cis pair (the largest ratio): the latent factor's gamma law (KS test)
# and the allele correlation, and from the counts each allele's Cox-Reid dispersion, the cis effect log2 phi_e / phi_c
# against log2 ratio and the count covariance, each as a z-score on its sampling SE. It stops when any |z| exceeds 4.5
# (a chance failure about 7e-6 per check). The relative SE of phi is at most about 1.4% on this grid (mean 4, size 8), so a
# 10% bias in the NB size gives |z| of 6.5 or more.
set.seed(SEED.BASE)
GEN.GRID  <- expand.grid(mu = MEAN.READS.M, size = SIZE.M, rho = RHO.M, ratio = c(1, max(SIZE.RATIO.M)))
GEN.CHECK <- do.call(rbind, Map(paired_alleles_check, mu = GEN.GRID$mu, size = GEN.GRID$size, rho = GEN.GRID$rho, ratio = GEN.GRID$ratio,
                                MoreArgs = list(n = 1e5)))
print(GEN.CHECK[, c("mu", "size", "rho", "ratio", "size_partner_rec", "effect_rec", "cor_target", "cor_latent", "ks_p",
                    "z_cor", "z_ref", "z_partner", "z_effect", "z_cov")], digits = 3, row.names = FALSE)

# Equivalence tests and classes (10.15). Every dataset's cis and trans contrasts are also tested for equivalence to zero against the margins of
# the classes (MODES.MARGIN.LOG2: the mean margin and the dispersion margin log2(1.15), equiv_boot_p()). The rows at the pipeline's partition fraction of
# the noise contrasts (CLASS.CHI = chi_disp) also build four coherent worlds on the dispersion axis (null, cis only, trans only, equal cis and
# trans; power_modes_row()) and store the tests of the regulation scheme for each: cis, trans, cis - trans and the total, each with its estimate,
# sign-test p-value and equivalence p-value, from which 10.15 forms the two-test classes.
MODES.MARGIN.LOG2 <- c(mu = CLASS.MARGIN[["mean"]], disp = CLASS.MARGIN[["disp"]])
CLASS.CHI <- round(MODES.REAL$chi[["chi_disp"]], 3)
stopifnot("CHI.M must hold the partition fraction of the noise contrasts" = any(abs(CHI.M - CLASS.CHI) < 1e-9))

## ---- Cluster round trip: SLURM job array power_modes.sub (Rscript power_modes_grid.R, one task per array index) ----
## Reads power_modes_inputs.rda (saved below), writes one power_modes_output_<k>of<K>.rda per array task
## (ROWS.PART, RESULTS.PART, KEY.PART = the MODES.INPUTS it read), reassembled and checked in 10.10
MODES.INPUTS <- list(GRID = GRID.M, MEAN.READS = MEAN.READS.M, SIZE = SIZE.M, RHO = RHO.M, CHI = CHI.M,
                     DESIGN = DESIGN.M, DEPTH.RATIO = DEPTH.RATIO.M, SIZE.RATIO = SIZE.RATIO.M,
                     EXPOSURE.CV = EXPOSURE.CV, ALPHA = ALPHA, NJ = NJ.M, NI = NI.M,
                     PI1 = PI1, N.MIX = N.MIX, SEED.BASE = SEED.BASE, MARGIN = MODES.MARGIN.LOG2, CLASS.CHI = CLASS.CHI)
save(MODES.INPUTS, file = file.path(INPUT.DIR, "power_modes_inputs.rda"))
cat(sprintf("power modes inputs written: %d rows x %d SIZE.RATIO values, cis and trans\n", nrow(GRID.M), length(SIZE.RATIO.M)))
cat("Submit power_modes.sub (job array) now; resume below once every power_modes_output_<k>of<K>.rda exists.\n")
## ---- end cluster round trip ----

## 10.10 Reassemble the cluster output
# One power_modes_row() result per GRID.M row, stacked into long tables with the grid values of its row:
# MODES.POWER (mode, ratio, axis, power_bh, power_raw, tested, equiv_raw) and MODES.SD (mode, axis, sd and mean of the
# observed contrast at ratio 1). The tests of the class worlds stay in MODES.RES for 10.15.
MODES.FILES <- list.files(OUTPUT.DIR, pattern = "^power_modes_output_[0-9]+of[0-9]+\\.rda$", full.names = TRUE)
stopifnot(length(MODES.FILES) > 0)
MODES.RES <- vector("list", nrow(GRID.M))
for (fl in MODES.FILES) {
  e <- new.env()
  load(fl, envir = e)
  check_cluster_key(e$KEY.PART, MODES.INPUTS, basename(fl), "power_modes_grid.R (power_modes.sub)")
  MODES.RES[e$ROWS.PART] <- e$RESULTS.PART
}
stopifnot(!any(vapply(MODES.RES, is.null, logical(1))))   # every array task must have finished
# MODES.KEYS name the grid columns of every table; N.P is the harmonic mean of the parent counts (the N_p of 10.14).
MODES.VALS <- data.frame(i = seq_len(nrow(GRID.M)), mean_reads = MEAN.READS.M[GRID.M$m], size = SIZE.M[GRID.M$p], rho = RHO.M[GRID.M$h],
                         chi = CHI.M[GRID.M$x], N.PSC = DESIGN.M$N.PSC[GRID.M$n], N.PSE = DESIGN.M$N.PSE[GRID.M$n],
                         N.P = 2 / (1 / DESIGN.M$N.PSC[GRID.M$n] + 1 / DESIGN.M$N.PSE[GRID.M$n]), N.H = DESIGN.M$N.H[GRID.M$n],
                         depth = DEPTH.RATIO.M[GRID.M$d])
MODES.KEYS <- names(MODES.VALS)
MODES.POWER <- do.call(rbind, lapply(seq_along(MODES.RES), function(i) cbind(MODES.VALS[i, ], MODES.RES[[i]]$power, row.names = NULL)))
MODES.SD    <- do.call(rbind, lapply(seq_along(MODES.RES), function(i) cbind(MODES.VALS[i, ], MODES.RES[[i]]$sd_null, row.names = NULL)))
MODES.COL   <- c(cis = COLOR.LIST.1[["Cis: only"]], trans = COLOR.LIST.1[["Trans: only"]])
MODES.LTY   <- c(cis = 1, trans = 1)

## 10.11 Power against effect size, by mode, at every grid point (size axis)
# One PDF per (mean reads, size): panels over chi (rows) and rho (columns), one curve per mode, power at
# BH q < ALPHA (or the raw rate when MODES.PW.COL is power_raw) against the log2 SIZE.RATIO, with the 80% line.
for (mr in MEAN.READS.M) for (sz in SIZE.M) {
  open_grid_pdf(file.path(FIGURE.DIR, "extended", sprintf("Power.Modes.curves_mean%s_size%s.pdf", mr, sz)),
                length(CHI.M), length(RHO.M), panel_w = 2.6, panel_h = 2.2)
  for (ch in CHI.M) for (rh in RHO.M) {
    d <- MODES.POWER[MODES.POWER$mean_reads == mr & MODES.POWER$size == sz & MODES.POWER$chi == ch & MODES.POWER$rho == rh & MODES.POWER$axis == "disp", ]
    plot(NA, xlim = range(log2(SIZE.RATIO.M)), ylim = c(0, 1), xlab = "log2 SIZE.RATIO", ylab = "Power",
         main = sprintf("chi = %s, rho (allele correlation) = %s", ch, rh), cex.main = 0.8)
    abline(h = 0.8, col = COLOR.GREY[["mid"]], lty = 3)
    for (md in names(MODES.COL)) with(d[d$mode == md, ], lines(log2(ratio), get(MODES.PW.COL), col = MODES.COL[[md]], lty = MODES.LTY[[md]], lwd = 1.6))
  }
  dev.off()
}
fig_pdf("extended/Power.Modes.legend.pdf", 3, 2)
plot.new()
legend("center", legend = c("cis", "trans"), col = MODES.COL, lty = MODES.LTY, lwd = 2, bty = "n")
dev.off()

## 10.12 Minimum detectable log2 ratio at 80% power, and the trans-to-cis ratio (Open work 2: the trans versus cis power asymmetry)
# mde_interp() interpolates each power curve (column MODES.PW.COL) of a (grid row, mode) over log2(SIZE.RATIO); NA means the
# curve never reaches 80% by the largest ratio tested. MDE ratio > 1 means trans needs a larger effect than cis at the same depth.
MODES.MDE <- local({
  pw <- MODES.POWER[MODES.POWER$axis == "disp", ]
  curves <- split(pw, interaction(pw$i, pw$mode, pw$axis, drop = TRUE))
  do.call(rbind, lapply(curves, function(d) data.frame(d[1, setdiff(names(d), c("ratio", "power_bh", "power_raw", "tested", "equiv_raw"))],

                                                       mde_log2 = mde_interp(d[[MODES.PW.COL]], d$ratio, target = 0.8))))
})
MODES.MDE.WIDE <- reshape(MODES.MDE[, c(MODES.KEYS, "mode", "mde_log2")], idvar = MODES.KEYS, timevar = "mode", direction = "wide")
write.csv(MODES.MDE, file.path(TABLE.DIR, "power_modes_mde.csv"), row.names = FALSE)
MDE.RATIO <- with(MODES.MDE.WIDE, data.frame(mean_reads, size, rho, chi, N.PSC, N.PSE, N.P, N.H, depth, mde_cis = mde_log2.cis, mde_trans = mde_log2.trans,
                                             mde_ratio = mde_log2.trans / mde_log2.cis))
write.csv(MDE.RATIO, file.path(TABLE.DIR, "power_modes_mde_ratio.csv"), row.names = FALSE)
cat("MDE_trans / MDE_cis (dispersion axis), median over the grid by rho and chi:\n")
print(round(tapply(MDE.RATIO$mde_ratio, list(rho = MDE.RATIO$rho, chi = MDE.RATIO$chi), median, na.rm = TRUE), 2))
RHO.COLS <- colorRampPalette(POWER.COLOR)(length(RHO.M))
fig_pdf("extended/Power.Modes.mde_ratio_by_chi.pdf", 3.2 * length(SIZE.M), 3 * length(MEAN.READS.M))
par(mfrow = c(length(MEAN.READS.M), length(SIZE.M)), mar = c(3.5, 3.5, 2, 1), mgp = c(2, 0.6, 0))
for (mr in MEAN.READS.M) for (sz in SIZE.M) {
  d <- MDE.RATIO[MDE.RATIO$mean_reads == mr & MDE.RATIO$size == sz, ]
  plot(NA, xlim = range(CHI.M), ylim = c(0.5, 3), xlab = "partition fraction chi (cis cells)", ylab = "MDE trans / MDE cis",
       main = sprintf("mean %s, size %s", mr, sz), cex.main = 0.8)
  abline(h = 1, col = COLOR.GREY[["mid"]], lty = 3)
  abline(v = MODES.REAL$chi[is.finite(MODES.REAL$chi)], col = COLOR.ACCENT, lty = 2)
  for (k in seq_along(RHO.M)) with(d[d$rho == RHO.M[k], ], lines(chi, mde_ratio, type = "b", pch = 19, cex = 0.5, col = RHO.COLS[k]))
}
plot.new()
legend("center", legend = paste("rho (allele correlation) =", RHO.M), col = RHO.COLS, pch = 19, lty = 1, bty = "n")
dev.off()

# MODES.MARGIN: the power of cis and trans on the dispersion axis (column MODES.PW.COL) at the margin ratio 1.15, the
# equivalence margin of the dispersion classes, at every grid point; the gap between cis and trans there is the power
# asymmetry at the effect size on which the "Cis: only" and "Trans: only" calls turn.
MODES.MARGIN <- local({
  d <- MODES.POWER[MODES.POWER$ratio == SIZE.RATIO.M[MARGIN.QM] & MODES.POWER$axis == "disp", c(MODES.KEYS, "mode", "ratio", MODES.PW.COL, "tested")]
  names(d)[names(d) == MODES.PW.COL] <- "power"
  d
})
write.csv(MODES.MARGIN, file.path(TABLE.DIR, "power_modes_at_margin.csv"), row.names = FALSE)
cat(sprintf("power at the margin ratio %s (dispersion axis, %s), median over mean reads and size, by mode, rho and chi:\n", MARGIN.RATIO, MODES.PW.COL))
print(round(tapply(MODES.MARGIN$power, list(mode = MODES.MARGIN$mode, rho = MODES.MARGIN$rho, chi = MODES.MARGIN$chi), median), 3))

## 10.13 Type I error at ratio 1, by mode, and the partition fraction at which cis and trans cross
# The SIZE.RATIO == 1 entry of power_bh is the raw false-positive rate at p < ALPHA among the tested datasets. The
# binomial SE with NJ.M datasets is sqrt(ALPHA * (1 - ALPHA) / NJ.M). The size axis carries the effect; the mean axis has
# no effect in this parametrization, so its rate is a second control. The tested share at ratio 1 (MODES.TESTED) is the
# fraction of datasets whose observed fits are all positive, which the log2 test needs.
MODES.TYPE1 <- aggregate(power_bh ~ mode + axis + rho, data = MODES.POWER[MODES.POWER$ratio == 1, ], FUN = function(x) c(mean = mean(x), max = max(x)))
MODES.TYPE1 <- do.call(data.frame, MODES.TYPE1)
names(MODES.TYPE1) <- c("mode", "axis", "rho", "type1_mean", "type1_max")
write.csv(MODES.TYPE1, file.path(TABLE.DIR, "power_modes_type1.csv"), row.names = FALSE)
MODES.TESTED <- aggregate(tested ~ mode + axis + rho + mean_reads + size, data = MODES.POWER[MODES.POWER$ratio == 1, ], FUN = mean)
write.csv(MODES.TESTED, file.path(TABLE.DIR, "power_modes_tested.csv"), row.names = FALSE)
cat(sprintf("type I error at SIZE.RATIO = 1 (nominal %.2f; binomial SE per row %.3f), mean and max over the grid:\n", ALPHA, sqrt(ALPHA * (1 - ALPHA) / NJ.M)))
print(MODES.TYPE1, digits = 3, row.names = FALSE)
# MODES.EQUIV: the share of datasets whose cis or trans contrast is shown equivalent to zero (equivalence p < ALPHA, raw) on the dispersion axis, at
# ratio 1 (the power to call a null contrast equivalent, which the "only" classes need for the other contrast) and at the margin ratio (where the
# true contrast sits on the margin, so the rate is the equivalence test's false-positive rate, at most ALPHA). The gap between cis and trans at ratio 1
# is the asymmetry the classes inherit: a contrast measured less precisely is shown equivalent less often.
MODES.EQUIV <- local({
  d <- MODES.POWER[MODES.POWER$axis == "disp" & MODES.POWER$ratio %in% c(1, SIZE.RATIO.M[MARGIN.QM]), ]
  aggregate(equiv_raw ~ mode + ratio + rho + chi, data = d, FUN = median)
})
write.csv(MODES.EQUIV, file.path(TABLE.DIR, "power_modes_equiv.csv"), row.names = FALSE)
cat(sprintf("share shown equivalent to zero (dispersion axis, margin log2 %s), median over mean reads and size, at ratio 1 and at the margin ratio:\n", MARGIN.RATIO))
print(round(xtabs(equiv_raw ~ mode + ratio + chi, data = aggregate(equiv_raw ~ mode + ratio + chi, data = MODES.EQUIV, FUN = median)), 3))
# CHI.CROSS: at the SIZE.RATIO nearest 2, the power of cis minus the power of trans (dispersion axis) at every grid point
# other than chi, and the partition fraction chi where it crosses zero (chi_cross_group()).
CROSS.RATIO <- SIZE.RATIO.M[which.min(abs(SIZE.RATIO.M - 2))]
CHI.CROSS <- local({
  keys <- setdiff(MODES.KEYS, c("i", "chi"))
  d <- MODES.POWER[MODES.POWER$ratio == CROSS.RATIO & MODES.POWER$axis == "disp", ]
  wide <- reshape(d[, c(keys, "chi", "mode", MODES.PW.COL)], idvar = c(keys, "chi"), timevar = "mode", direction = "wide")
  wide$diff <- wide[[paste0(MODES.PW.COL, ".cis")]] - wide[[paste0(MODES.PW.COL, ".trans")]]
  out <- do.call(rbind, lapply(split(wide, interaction(wide[keys], drop = TRUE)), chi_cross_group, keys = keys))
  cbind(out, ratio = CROSS.RATIO, axis = "disp")
})
write.csv(CHI.CROSS, file.path(TABLE.DIR, "power_modes_chi_cross.csv"), row.names = FALSE)
cat(sprintf("partition fraction at which cis and trans power are equal (SIZE.RATIO = %s, size axis); pipeline chi_disp = %.3f:\n", CROSS.RATIO, MODES.REAL$chi[["chi_disp"]]))
print(CHI.CROSS[, c("mean_reads", "size", "rho", "chi_cross")], digits = 3, row.names = FALSE)

## 10.14 Observed null contrast: simulated SD against the variance statement in the project notes
# project_context.md states var_trans = var_cis + 4 / N_p; with unequal parents the excess is 2 / N.PSC + 2 / N.PSE, so
# N_p is their harmonic mean N.P. At ratio 1 the SD of the observed size contrast is
# simulated for cis (paired alleles) and trans (parental ratio minus hybrid ratio). The statement compares the two
# on the same hybrid cells, which holds at chi = 0.5 only (cis and trans then use N.H / 2 cells each), so the
# excess variance times N.P, the constant the statement puts at 4, is summarized at chi = 0.5. It is reported
# in log2 and natural-log units because the notes do not name the scale, and it varies with mean, size and rho.
SD.WIDE <- reshape(MODES.SD[MODES.SD$axis == "disp", c(MODES.KEYS, "mode", "sd")], idvar = MODES.KEYS, timevar = "mode", direction = "wide")
SD.WIDE$excess_log2   <- SD.WIDE$sd.trans^2 - SD.WIDE$sd.cis^2
SD.WIDE$const_log2    <- SD.WIDE$excess_log2 * SD.WIDE$N.P
SD.WIDE$const_ln      <- SD.WIDE$const_log2 * log(2)^2
write.csv(SD.WIDE, file.path(TABLE.DIR, "power_modes_null_sd.csv"), row.names = FALSE)
cat("simulated SD of the observed size contrast under the null (ratio 1), median by chi and rho:\n")
print(round(tapply(SD.WIDE$sd.cis, list(rho = SD.WIDE$rho, chi = SD.WIDE$chi), median), 3))
print(round(tapply(SD.WIDE$sd.trans, list(rho = SD.WIDE$rho, chi = SD.WIDE$chi), median), 3))
SD.HALF <- SD.WIDE[SD.WIDE$chi == 0.5, ]
if (nrow(SD.HALF) > 0) {
  cat("(var_trans - var_cis) * N.P at chi = 0.5, the notes' constant of 4: log2 scale, then natural-log scale (median by rho):\n")
  print(round(tapply(SD.HALF$const_log2, SD.HALF$rho, median, na.rm = TRUE), 2))
  print(round(tapply(SD.HALF$const_ln, SD.HALF$rho, median, na.rm = TRUE), 2))
}

## 10.15 Regulatory classes of simulated genes: how the cis-trans power asymmetry moves genes between classes
# The rows at the pipeline's partition fraction (CLASS.CHI) carry, for every dataset, the tests of the regulation scheme in four coherent worlds on
# the dispersion axis (power_modes_row()): null (no effect), cis only (the Se allele of every hybrid cell and the Se parent at size SIZE / ratio, so
# cis = total = log2 ratio and trans = 0), trans only (the Se parent alone at SIZE / ratio, so trans = total and cis = 0) and equal (cis = trans = log2
# ratio, the Se parent at SIZE / ratio^2). The classes are those of Section 3 (classify_two_test(), Methods: Classification): cis and trans
# by the sign test with BH, split by the equivalence tests and, where both differ, by cis - trans or the total.
# The BH family in simulation: the pipeline adjusts each primary contrast over all genes, a mixture of genes with and without effects. Each family
# here is the NJ.M null datasets pooled with round(NJ.M PI1 / (1 - PI1)) datasets of one world at one ratio, drawn at random (N.MIX mixtures, as
# bh_power() forms its families); cis and trans are BH-adjusted over the members with a p-value, and the split tests within each branch of the
# family. The null world's family is the null datasets alone. MODES.CLASS gives, per grid point, world, ratio and role (effect: the world's
# datasets; null: the null datasets of the same families), the share of datasets in each class (Unclassified: no q-value for cis or trans).
# The asymmetry predicts its direction: trans is measured less precisely (the parents add 4 / N_P to its variance, 10.14), so in the cis-only world
# trans is shown equivalent less often ("Cis" rather than "Cis: only"), in the trans-only world trans is called less often ("No difference" rather
# than "Trans"), and in the equal world some genes lose their trans call and fall into the Cis group. These classes rest on NI.M replicates per
# dataset (no staging), so their p-value floors are 2 / (NI.M + 1) for the sign test and 1 / (NI.M + 1) for the equivalence test.
MODES.CLASS.ROWS <- which(!vapply(MODES.RES, function(r) is.null(r$tests), logical(1)))
stopifnot(length(MODES.CLASS.ROWS) > 0)
MODES.CLASS <- do.call(rbind, Map(modes_class_rates, tests = lapply(MODES.RES[MODES.CLASS.ROWS], `[[`, "tests"), seed = SEED.SECTION + 1e5 + 1e3 * MODES.CLASS.ROWS,
                                  keys = split(MODES.VALS[MODES.CLASS.ROWS, ], seq_along(MODES.CLASS.ROWS)),
                                  MoreArgs = list(ratios = SIZE.RATIO.M, pi1 = PI1, n_mix = N.MIX, sig = CLASS.SIG)))
MODES.CLASS$group <- sub(": .*$", "", MODES.CLASS$class)
write.csv(MODES.CLASS, file.path(TABLE.DIR, "power_modes_classes.csv"), row.names = FALSE)
# The same classes with the share called by BH as the share of alternatives (PI1.OBS), the second prevalence scenario: a smaller share of alternatives
# raises the BH cutoffs' demand on each test, so comparing the two shows how far the class shares rest on the assumed prevalence.
MODES.CLASS.PI1OBS <- do.call(rbind, Map(modes_class_rates, tests = lapply(MODES.RES[MODES.CLASS.ROWS], `[[`, "tests"), seed = SEED.SECTION + 1e5 + 1e3 * MODES.CLASS.ROWS,
                                         keys = split(MODES.VALS[MODES.CLASS.ROWS, ], seq_along(MODES.CLASS.ROWS)),
                                         MoreArgs = list(ratios = SIZE.RATIO.M, pi1 = PI1.OBS, n_mix = N.MIX, sig = CLASS.SIG)))
MODES.CLASS.PI1OBS$group <- sub(": .*$", "", MODES.CLASS.PI1OBS$class)
write.csv(MODES.CLASS.PI1OBS, file.path(TABLE.DIR, "power_modes_classes_pi1_observed.csv"), row.names = FALSE)
# MODES.CLASS.SUMMARY: for each effect world, grid point and ratio, the share of its genes in the group its effect defines (Cis, Trans, Cis + trans),
# the share whose class also carries the sub-label the effect defines (Cis: only, Trans: only, Cis + trans: equal), the share in No difference, and
# the share in any other group; for the null world the share outside No difference (false classes).
MODES.CLASS.SUMMARY <- local({
  tg <- c(cis_only = "Cis", trans_only = "Trans", equal = "Cis + trans")
  tc <- c(cis_only = "Cis: only", trans_only = "Trans: only", equal = "Cis + trans: equal")
  d <- MODES.CLASS[MODES.CLASS$role == "effect" | MODES.CLASS$world == "null", ]
  d$target_group  <- d$rate * ((d$group == tg[d$world]) %in% TRUE)          # the null world has no target: 0
  d$target_class  <- d$rate * ((d$class == tc[d$world]) %in% TRUE)
  d$no_difference <- d$rate * (d$group == "No difference")
  d$other         <- d$rate - d$target_group - d$no_difference
  aggregate(d[c("target_group", "target_class", "no_difference", "other")], by = d[c(MODES.KEYS, "world", "ratio")], FUN = sum)
})

write.csv(MODES.CLASS.SUMMARY, file.path(TABLE.DIR, "power_modes_class_summary.csv"), row.names = FALSE)
cat(sprintf("simulated genes by class group (effect worlds at the margin ratio %s and at 2; median over mean reads, size and rho; chi = %s):\n",
            MARGIN.RATIO, CLASS.CHI))
print(aggregate(cbind(target_group, target_class, no_difference, other) ~ world + ratio,
                data = MODES.CLASS.SUMMARY[MODES.CLASS.SUMMARY$ratio %in% c(1, MARGIN.RATIO, 2), ], FUN = median), digits = 3, row.names = FALSE)
# Figure: class shares of the effect worlds against the ratio (stacked bars), one page per rho, panels over (mean reads, size) and world; the null
# world's shares sit at ratio 1 in every panel row.
CLASS.LEVELS <- c(REG.CLASS, "Ambiguous", "Unclassified")
CLASS.COLS <- c(COLOR.LIST.1[REG.CLASS], Ambiguous = COLOR.GREY[["dark"]], Unclassified = COLOR.GREY[["mid"]])
fig_pdf("extended/Power.Modes.classes.pdf", 3 * 3 + 2.5, 2.6 * length(MEAN.READS.M) * length(SIZE.M))
for (rh in RHO.M) {
  par(mfrow = c(length(MEAN.READS.M) * length(SIZE.M), 4), mar = c(3.5, 3, 2, 0.5), mgp = c(1.8, 0.5, 0))
  for (mr in MEAN.READS.M) for (sz in SIZE.M) {
    for (w in c("null", "cis_only", "trans_only", "equal")) {
      d <- MODES.CLASS[MODES.CLASS$rho == rh & MODES.CLASS$mean_reads == mr & MODES.CLASS$size == sz & MODES.CLASS$world == w &
                       MODES.CLASS$role == (if (w == "null") "null" else "effect"), ]
      if (!nrow(d)) { plot.new(); next }
      m <- xtabs(rate ~ factor(class, levels = CLASS.LEVELS) + ratio, data = d)
      barplot(m, col = CLASS.COLS, border = NA, las = 2, cex.names = 0.6, cex.axis = 0.6, ylim = c(0, 1), xlab = "size ratio", ylab = "share",
              main = sprintf("%s: mean %s, size %s, rho %s", w, mr, sz, rh), cex.main = 0.7)
    }
  }
}
par(mfrow = c(1, 1)); plot.new()
legend("center", legend = CLASS.LEVELS, fill = CLASS.COLS, border = NA, bty = "n", cex = 0.8, ncol = 2)
dev.off()

save(MODES.INPUTS, MODES.REAL, GEN.CHECK, MODES.POWER, MODES.SD, MODES.MDE, MDE.RATIO, MODES.MARGIN, MODES.TYPE1, MODES.TESTED, MODES.EQUIV, CHI.CROSS, SD.WIDE,
     MODES.CLASS, MODES.CLASS.SUMMARY, file = file.path(CHECKPOINT.DIR, "section10_modes_checkpoint.rda"))

console_stop()

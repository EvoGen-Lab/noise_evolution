###############################################################
### mean_disp_cor.R
### MD1: the correlation of the errors of the mean and the dispersion estimates (Methods: Separate partitions for each quantity; Notes for revision: "Add the
### Oct 23, 2026 simulation script for the mean and dispersion correlation ... and rerun it at the study's parameter estimates" and "Measure the correlation
### of the mean and dispersion errors in the bootstrap replicates for each group and for the cis, trans, and parental contrasts on the chi_mu, chi_phi,
### chi_kappa, and chi_beta partitions ... Extend ... to non-gamma factors and compare it with the covariance formula").
### The October 23 script is not in the repository; this is a new script written from the notes. It complements A4, A4_theory, A10 and C7 (checks_sim.R),
### which measure the correlation over Monte Carlo replicates at fixed settings, by measuring it as the pipeline's bootstrap sees it, on the pipeline's
### partitions, at the study's values.
### Each grid cell (expression-factor family gamma, lognormal or bimodal, sim_pos_factor(); mean count per parental cell; dispersion phi, the same in every
### group, so no true contrast) simulates MD1.R datasets on the observed design (sim_design(): the observed depths, cell numbers and binomial library splits,
### hybrid cells in depth order) with the hybrid alleles sharing an extrinsic factor (intrinsic fraction omega, sim_hybrid_dataset()), partitions the hybrid
### cells at chi_mean, chi_disp, chi_kbal and chi_bsize (split_indices_by_depth()), and draws MD1.B bootstrap replicates of each (each parent and the undivided
### hybrid cells resampled, every copy keeping its memberships). For each arm of MD1.ARMS (same cells for the parents; the pipeline's mean and dispersion
### partitions, which overlap; the kinetic balance and burst size partitions, mean and dispersion on the same cells; disjoint random halves) and each level
### (the parent Pc, the Sc allele on the cis cells, and the total, cis and trans contrasts) it reports the correlation of the log2 mean with the log2
### dispersion over the replicates of each dataset (averaged over the datasets, the bootstrap correlation) and over the datasets (the Monte Carlo
### correlation), and, for the parent, the Monte Carlo covariance against the first-order covariance of the moment estimator on shared cells,
### (E[(a - 1)^3] - 2 phi^2) / (N phi (log 2)^2) on the log2 scale (zero for a gamma factor and for disjoint cells). The fits are the pipeline's (ratio means,
### Cox-Reid NB dispersions with the split correction for the alleles; mean_disp_cor_cell(), mean_disp_cor_stats()).
### The study's values (check_study_values()): the design from the Section 2 checkpoint, else the Section 1 checkpoint, else stand-in pools; the mean counts
### and dispersions at the quartiles of the parental fits (gene_mu_phi_table.R, else CONTRAST.FITS of the Section 2 checkpoint), else 0.5, 2, 8 and 0.1, 0.3,
### 1; the partition fractions SPLIT.FRAC and the median omega of PLOIDY.COMP of the Section 2 checkpoint, else the placeholders chi 0.5 (mean), 0.42
### (dispersion), 0.40 (kinetic balance), 0.45 (burst size) and omega 0.5. A value set before sourcing (MD1.MEAN, MD1.PHI, MD1.CHI, MD1.OMEGA) replaces them.
### Blocks (MD1.RUN): FULL runs the grid here (MD1, about 4 core-hours at the default sizes); LOCAL a reduced grid (MD1_local, status "reduced"). Writes
### results/checks/MD1_mean_disp_cor.csv and figures/extra/check_MD1_mean_disp_cor.pdf. Runs locally; no checkpoint is needed.
###############################################################
library(here); source(here("R", "setup.R")); source(here("R", "functions_checks.R"))
library(parallel)

CHECK.SCRIPT <- "analysis/checks/mean_disp_cor.R"
CORES        <- if (.Platform$OS.type == "windows") 1 else max(1, detectCores() - 1)   # mclapply forks, so Windows runs on one core
SEED.MD1     <- 9400
if (!exists("MD1.RUN"))     MD1.RUN     <- "FULL"
if (!exists("MD1.R"))       MD1.R       <- 200   # datasets per cell (Fisher SE of the Monte Carlo correlation 0.071)
if (!exists("MD1.B"))       MD1.B       <- 100   # bootstrap replicates per dataset
if (!exists("MD1.LOCAL.R")) MD1.LOCAL.R <- 40
if (!exists("MD1.LOCAL.B")) MD1.LOCAL.B <- 40
set.seed(SEED.SECTION + 49)

## ---- The study's values ----
STUDY <- check_study_values()
MD1.POOLS <- STUDY$pools
if (!exists("MD1.MEAN")) MD1.MEAN <- if (is.null(STUDY$genes)) c(0.5, 2, 8) else signif(unname(quantile(STUDY$genes$mu_Pc * mean(MD1.POOLS$O_Pc), c(0.25, 0.5, 0.75))), 3)
if (!exists("MD1.PHI"))  MD1.PHI  <- if (is.null(STUDY$genes)) c(0.1, 0.3, 1) else signif(unname(quantile(STUDY$genes$phi_Pc, c(0.25, 0.5, 0.75))), 3)
if (!exists("MD1.CHI"))  MD1.CHI  <- if (is.null(STUDY$chi)) c(mean = 0.5, disp = 0.42, kbal = 0.40, bsize = 0.45) else STUDY$chi
if (!exists("MD1.OMEGA")) MD1.OMEGA <- if (is.null(STUDY$omega)) 0.5 else STUDY$omega
MD1.SOURCE <- c(design = MD1.POOLS$source, values = if (is.null(STUDY$genes)) "defaults" else STUDY$genes_source,
                chi = if (is.null(STUDY$chi)) "placeholders" else "SPLIT.FRAC", omega = if (is.null(STUDY$omega)) "placeholder" else "PLOIDY.COMP")
rm(STUDY)
cat(sprintf("MD1: design %s (Pc %d, Pe %d, hybrid %d cells); mean counts %s, phi %s (%s); chi %s (%s); omega %.2f (%s)\n", MD1.SOURCE[["design"]], length(MD1.POOLS$O_Pc),
            length(MD1.POOLS$O_Pe), length(MD1.POOLS$S), paste(MD1.MEAN, collapse = ", "), paste(MD1.PHI, collapse = ", "), MD1.SOURCE[["values"]],
            paste(sprintf("%s %.3f", names(MD1.CHI), MD1.CHI), collapse = ", "), MD1.SOURCE[["chi"]], MD1.OMEGA, MD1.SOURCE[["omega"]]))
MD1.SET  <- list(pools = MD1.POOLS, chi = MD1.CHI, omega = MD1.OMEGA)
MD1.GRID <- expand.grid(family = c("gamma", "lognormal", "bimodal"), mean = MD1.MEAN, phi = MD1.PHI, stringsAsFactors = FALSE)
MD1.STREAMS <- check_streams(nrow(MD1.GRID), SEED.MD1)

for (blk in intersect(c("FULL", "LOCAL"), MD1.RUN)) {
  ## The reduced run: the middle mean count and the two larger dispersions, where the correlations are largest, with fewer datasets and replicates.
  cells <- if (blk == "FULL") seq_len(nrow(MD1.GRID)) else which(MD1.GRID$mean == MD1.MEAN[ceiling(length(MD1.MEAN) / 2)] & MD1.GRID$phi %in% tail(sort(MD1.PHI), 2))
  R <- if (blk == "FULL") MD1.R else MD1.LOCAL.R; B <- if (blk == "FULL") MD1.B else MD1.LOCAL.B
  t0 <- Sys.time()
  MD1 <- do.call(rbind, mclapply(cells, mean_disp_cor_cell, grid = MD1.GRID, set = MD1.SET, R = R, B = B, streams = MD1.STREAMS, mc.cores = CORES, mc.preschedule = FALSE))
  cat(sprintf("MD1 %s: %d cells x %d datasets x %d replicates in %.1f min\n", blk, length(cells), R, B, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  stopifnot(setequal(unique(paste(MD1$arm, MD1$level)), unlist(Map(function(a, l) paste(a, l), names(MD1.ARMS), MD1.ARMS))))
  MD1$z_boot <- MD1$cor_boot / MD1$cor_boot_se; MD1$z_mc <- MD1$cor_mc / MD1$cor_mc_se
  print(MD1[, c("family", "mean", "phi", "arm", "level", "overlap", "cor_boot", "cor_boot_se", "cor_mc", "cor_mc_se", "cov_mc", "cov_mc_se", "cov_formula")], digits = 3, row.names = FALSE)
  id <- if (blk == "FULL") "MD1" else "MD1_local"
  write.csv(MD1, file.path(CHECK.DIR, sprintf("%s_mean_disp_cor.csv", id)), row.names = FALSE)
  ## Headline: per family, the largest |bootstrap correlation| on disjoint cells and on shared or overlapping cells (with where it sits), the number of
  ## rows beyond 2 SE of zero in each, and the parent's simulated covariance against the formula on shared cells.
  hl <- unlist(lapply(c("gamma", "lognormal", "bimodal"), function(fm) {
    d <- MD1[MD1$family == fm, ]; if (!nrow(d)) return(character(0))
    dj <- d[d$arm == "disjoint", ]; sh <- d[d$arm != "disjoint", ]; k <- which.max(abs(sh$cor_boot)); pc <- d[d$arm == "same" & d$level == "Pc", ]
    c(sprintf("%s disjoint cells: largest |bootstrap cor| %.3f, beyond 2 SE of zero in %d of %d rows", fm, max(abs(dj$cor_boot)), sum(abs(dj$z_boot) > 2, na.rm = TRUE), nrow(dj)),
      sprintf("%s shared or overlapping cells: largest |bootstrap cor| %.3f (%s %s, mean %g, phi %g), beyond 2 SE of zero in %d of %d rows", fm, abs(sh$cor_boot[k]), sh$arm[k],
              sh$level[k], sh$mean[k], sh$phi[k], sum(abs(sh$z_boot) > 2, na.rm = TRUE), nrow(sh)),
      sprintf("%s parent on shared cells, mean %g, phi %g: Monte Carlo covariance %.2e (SE %.1e) against the moment formula %.2e", fm, pc$mean, pc$phi, pc$cov_mc, pc$cov_mc_se, pc$cov_formula))
  }))
  check_save(id, list(cells = MD1, grid = MD1.GRID[cells, ], settings = list(R = R, B = B, chi = MD1.CHI, omega = MD1.OMEGA, source = MD1.SOURCE)),
             if (blk == "FULL") "run" else "reduced", headline = hl,
             mc_error = sprintf("bootstrap correlation: SD over %d datasets / sqrt(%d), %d replicates each; Monte Carlo correlation: Fisher SE 1 / sqrt(n - 3); covariance: SD of the products / sqrt(n)", R, R, B),
             script = CHECK.SCRIPT)

  ## Figure (figures/extra/check_MD1_mean_disp_cor.pdf for the full run): one panel per family; the bootstrap correlation of the log2 mean with the log2
  ## dispersion for every arm and level (x), one point per mean count and phi with +-2 SE bars, coloured by phi (light to dark), zero dashed.
  if (blk == "FULL") {
    LV <- unlist(Map(function(a, l) paste(a, l), names(MD1.ARMS), MD1.ARMS)); PC <- setNames(colorRampPalette(c("#9ECAE1", "#08306B"))(length(MD1.PHI)), sort(MD1.PHI))
    fig_pdf("extra/check_MD1_mean_disp_cor.pdf", 11, 9)
    par(mfrow = c(3, 1), mar = c(6.5, 4, 2.2, 0.6), mgp = c(2.4, 0.6, 0), cex.axis = 0.8)
    for (fm in c("gamma", "lognormal", "bimodal")) {
      d <- MD1[MD1$family == fm, ]; x <- match(paste(d$arm, d$level), LV) + (match(d$mean, MD1.MEAN) - (length(MD1.MEAN) + 1) / 2) * 0.12
      plot(x, d$cor_boot, ylim = range(c(0, d$cor_boot - 2 * d$cor_boot_se, d$cor_boot + 2 * d$cor_boot_se), na.rm = TRUE), xlim = c(0.5, length(LV) + 0.5), xaxt = "n",
           pch = 16, col = PC[as.character(d$phi)], xlab = "", ylab = "cor(log2 mu, log2 phi), bootstrap", main = sprintf("%s expression factor", fm), las = 1)
      segments(x, d$cor_boot - 2 * d$cor_boot_se, x, d$cor_boot + 2 * d$cor_boot_se, col = PC[as.character(d$phi)])
      axis(1, at = seq_along(LV), labels = LV, las = 2); abline(h = 0, lty = 2, col = COLOR.GREY[["mid"]])
    }
    dev.off()
  }
}

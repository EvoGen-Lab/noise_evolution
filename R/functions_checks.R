###############################################################
### functions_checks.R
### Functions of the validation checks of the methods document (docs/methods.md): the result writer, the offsets, gene filter and fits from the
### Section 1 checkpoint, the shared simulation generator and the per-row units of work that the check scripts apply across their grids. Sourced after
### R/functions.R by the check scripts of analysis/checks/, analysis/doc_checks.R and the cluster arrays
### cluster/scripts/sign_boot_grid.R and cluster/scripts/artefact_null_grid.R.
### Notation follows the document: parents Pc and Pe, hybrid alleles Hc and He, dispersion phi, burst frequency alpha = 1 / phi, burst size beta,
### kinetic balance kappa, transcriptome share s with mean s-bar and variance sigma2_s.
###############################################################

## ============================================================
## Results, Monte Carlo error and random streams
## ============================================================

## CHECK.DIR holds one <ID>.rds per check and summary.csv; the check figures go to figures/extra/ through fig_pdf().
CHECK.DIR <- file.path("results", "checks")

## check_save: writes one check's result to <dir>/<id>.rds and its one-row summary to <dir>/summary.csv, replacing an earlier row of the same ID, so a
## rerun of one check updates its row and keeps the others. headline and mc_error are short text: the numbers the criterion reads and their Monte Carlo
## error. status is "run", "reduced" (run at reduced size), "not run" (inputs missing, with the reason in headline) or "code" (assertions).
check_save <- function(id, result, status, headline, mc_error = "", script, dir = CHECK.DIR) {
  stopifnot(is.character(id), length(id) == 1, is.character(status), length(status) == 1)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  saveRDS(result, file.path(dir, paste0(id, ".rds")))
  row <- data.frame(ID = id, status = status, headline = paste(headline, collapse = "; "), mc_error = paste(mc_error, collapse = "; "),
                    script = script, date = format(Sys.time(), "%Y-%m-%d %H:%M"), stringsAsFactors = FALSE)
  f <- file.path(dir, "summary.csv")
  old <- if (file.exists(f)) read.csv(f, stringsAsFactors = FALSE) else row[0, ]
  out <- rbind(old[old$ID != id, , drop = FALSE], row)
  write.csv(out[order(out$ID), ], f, row.names = FALSE)
  cat(sprintf("[%s] %s: %s\n", id, status, row$headline))
  invisible(row)
}

## binom_se: the binomial standard error of a rejection rate p estimated from n tests.
binom_se <- function(p, n) sqrt(p * (1 - p) / n)

## mc_stats: bias, SD and RMSE of a set of Monte Carlo estimates against the truth, each with its Monte Carlo standard error, and the share of estimates
## at zero with its binomial SE. The SE of the SD uses the normal-theory sd / sqrt(2 (n - 1)); the SE of the RMSE is the delta-method SE of the root of
## the mean squared error. Non-finite estimates are dropped and counted.
mc_stats <- function(est, truth) {
  n_all <- length(est); est <- est[is.finite(est)]; n <- length(est)
  if (n < 3) return(c(n = n, n_dropped = n_all - n, bias = NA, bias_se = NA, sd = NA, sd_se = NA, rmse = NA, rmse_se = NA, p_zero = NA, p_zero_se = NA))
  e <- est - truth; s <- sd(est); mse <- mean(e^2)
  c(n = n, n_dropped = n_all - n, bias = mean(e), bias_se = s / sqrt(n), sd = s, sd_se = s / sqrt(2 * (n - 1)),
    rmse = sqrt(mse), rmse_se = sd(e^2) / sqrt(n) / (2 * sqrt(mse) + 1e-300), p_zero = mean(est == 0), p_zero_se = binom_se(mean(est == 0), n))
}

## check_streams: n independent L'Ecuyer-CMRG random number streams from one seed, one per unit of work. A unit that installs its own stream
## (with_stream()) gives the same draws however the units are spread over cores or array tasks.
check_streams <- function(n, seed) {
  old_kind <- RNGkind()[1]; had <- exists(".Random.seed", envir = .GlobalEnv); if (had) old <- get(".Random.seed", envir = .GlobalEnv)
  RNGkind("L'Ecuyer-CMRG"); set.seed(seed)
  s <- vector("list", n); cur <- get(".Random.seed", envir = .GlobalEnv)
  for (i in seq_len(n)) { s[[i]] <- cur; cur <- parallel::nextRNGStream(cur) }
  RNGkind(old_kind); if (had) assign(".Random.seed", old, envir = .GlobalEnv)
  s
}

## with_stream: evaluates expr with the given L'Ecuyer-CMRG stream as the random state and restores the caller's state afterwards.
with_stream <- function(stream, expr) {
  had <- exists(".Random.seed", envir = .GlobalEnv); if (had) old <- get(".Random.seed", envir = .GlobalEnv)
  on.exit(if (had) assign(".Random.seed", old, envir = .GlobalEnv) else rm(".Random.seed", envir = .GlobalEnv))
  assign(".Random.seed", stream, envir = .GlobalEnv)
  expr
}

## ============================================================
## Offsets, gene filter and fits from the Section 1 checkpoint
## ============================================================

## library_offsets: the offsets of analysis.R Section 2 from the libraries of the four groups (Methods: Sequencing depth offset; Hybrid allele offsets).
## D is the median library size over all cells, both parents and the whole hybrid cells (L_H = L_Hc + L_He), as DEPTH.REF in Section 2, so a fitted mean
## is the expected count of a cell at the pipeline's reference depth. A parent's offset is its library over D; each hybrid allele is offset by the library
## of its own genome, L_Hc / D or L_He / D, so its mean is a per-genome rate; H is the whole hybrid depth L_H / D. lib_hc and lib_he hold the same hybrid
## cells in the same order. Returns D, expos (Pc, Pe, Hc, He) and H.
library_offsets <- function(lib_pc, lib_pe, lib_hc, lib_he) {
  libs <- c(lib_pc, lib_pe, lib_hc, lib_he)
  stopifnot(is.numeric(libs), all(is.finite(libs)), all(libs >= 0), length(lib_hc) == length(lib_he))
  lib_h <- lib_hc + lib_he
  D <- median(c(lib_pc, lib_pe, lib_h))
  stopifnot(D > 0)
  list(D = D, expos = list(Pc = lib_pc / D, Pe = lib_pe / D, Hc = lib_hc / D, He = lib_he / D), H = lib_h / D)
}

## informative_genes: the genes (rownames of the first matrix) with a mean count of at least min_mean per cell and at least min_cells cells with a count in
## every matrix of mats, so every group of a gene carries data for its contrasts.
informative_genes <- function(mats, min_mean, min_cells = 0) {
  stopifnot(is.list(mats), length(mats) >= 1, is.numeric(min_mean), length(min_mean) == 1, is.numeric(min_cells), length(min_cells) == 1)
  rownames(mats[[1]])[Reduce(`&`, lapply(mats, function(m) rowMeans(m) >= min_mean & rowSums(m > 0) >= min_cells))]
}

## random_halves: a random half of each group's cells (indices) for the disjoint arms, where the mean comes from one half and the dispersion from the
## other, so their errors share no cells. The two hybrid alleles share their half because they share cells. Draws the hybrid half first, then Pc and Pe,
## from the caller's random state (with_local_seed()).
random_halves <- function(n_pc, n_pe, n_h) {
  stopifnot(is.numeric(c(n_pc, n_pe, n_h)), n_pc >= 2, n_pe >= 2, n_h >= 2)
  h <- sample.int(n_h, floor(n_h / 2))
  list(Pc = sample.int(n_pc, floor(n_pc / 2)), Pe = sample.int(n_pe, floor(n_pe / 2)), Hc = h, He = h)
}

## thin_counts: binomial thinning of a count matrix (dense or sparse), every UMI kept with probability p, as a lower capture would. A thinned NB count is NB
## with the same phi and a mean scaled by p (check A8).
thin_counts <- function(m, p) {
  stopifnot(is.numeric(p), length(p) == 1, p > 0, p <= 1)
  if (inherits(m, "sparseMatrix")) {
    m <- as(m, "CsparseMatrix"); m@x <- as.numeric(rbinom(length(m@x), as.integer(m@x), p))
    return(Matrix::drop0(m))
  }
  m[] <- rbinom(length(m), as.integer(m), p)
  m
}

## fit_groups: the pipeline's Cox-Reid NB fit (fit_dispersion()) of every gene of genes in every group of mats, on all cells and the group's own offsets, the
## genes spread over cores. Returns, per group, a genes x (mu, phi) matrix.
fit_groups <- function(mats, expos, genes, cores = 1) {
  stopifnot(all(names(mats) %in% names(expos)), is.character(genes), is.numeric(cores), cores >= 1)
  lapply(setNames(names(mats), names(mats)), function(k) {
    f <- do.call(rbind, parallel::mclapply(genes, function(g) fit_dispersion(as.numeric(mats[[k]][g, ]), expos[[k]], "NB")[c("mu", "disp")], mc.cores = cores))
    dimnames(f) <- list(genes, c("mu", "phi"))
    f
  })
}

## ============================================================
## Shared simulation generator
## ============================================================

## The factor families and share draws of the simulated datasets (sim_hybrid_dataset(), the estimator checks, the artefact nulls). phi = 1/alpha
## throughout.

## sim_pos_factor: n draws of a non-negative variable with mean m and variance v from one shape
## family, so families differ in shape while sharing their first two moments. gamma: the NB-implied
## shape. lognormal: right-skewed with a heavier tail. bimodal: a two-state mixture of gammas
## whose between-state variance is BIMODAL.BETWEEN of the total (states 1 +/- sqrt(B) at equal weight,
## or a rare high state when B is large), with the remaining variance inside each state.
BIMODAL.BETWEEN <- 0.7
sim_pos_factor <- function(n, family, m, v) {
  if (!is.numeric(m) || length(m) != 1 || !is.finite(m) || m < 0) stop("sim_pos_factor(): m must be one non-negative number")
  if (!is.numeric(v) || length(v) != 1 || !is.finite(v) || v < -1e-12) stop("sim_pos_factor(): v must be one non-negative number")
  if (v <= 1e-12) return(rep(m, n))
  if (m == 0) stop("sim_pos_factor(): a part with mean 0 cannot carry variance (omega = 0 cannot hold a dispersion difference between alleles)")
  switch(family,
    gamma     = rgamma(n, shape = m^2 / v, scale = v / m),
    lognormal = { s2 <- log(1 + v / m^2); exp(rnorm(n, log(m) - s2 / 2, sqrt(s2))) },
    bimodal   = {
      ## B up to 0.8 fits two equal-weight states 1 +- sqrt(B) (both positive); above it a low state at 0.1 and a rare high state of weight p carry the
      ## between-state variance
      cv2 <- v / m^2; B <- BIMODAL.BETWEEN * cv2
      if (B <= 0.8) { p <- 0.5; lo <- 1 - sqrt(B); hi <- 1 + sqrt(B) }
      else          { lo <- 0.1; p <- (1 - lo)^2 / (B + (1 - lo)^2); hi <- (1 - (1 - p) * lo) / p }
      w <- (cv2 - B) / (1 + B)                       # within-state CV^2 that restores the total variance
      state <- runif(n) < p
      mean_s <- ifelse(state, hi, lo)
      m * rgamma(n, shape = 1 / w, scale = mean_s * w)
    },
    stop("sim_pos_factor(): unknown family '", family, "'"))
}

## sim_draw_share: n latent transcriptome shares s_i with mean sbar and variance var_s (beta).
sim_draw_share <- function(n, sbar, var_s) {
  stopifnot(is.numeric(n), length(n) == 1, n >= 1, is.numeric(sbar), length(sbar) == 1, sbar > 0, sbar < 1, is.numeric(var_s), length(var_s) == 1)
  if (var_s <= 0) return(rep(sbar, n))
  k <- sbar * (1 - sbar) / var_s - 1
  if (k <= 0) stop("sim_draw_share(): var_s must be below sbar * (1 - sbar)")
  rbeta(n, sbar * k, (1 - sbar) * k)
}

## The observed design: offsets of the parental cells, depth factors S_H = L_H / D, Sc allele offsets O_H = L_Hc / D and libraries L_H of the hybrid cells,
## s-bar and sigma2_s. check_design_pools() takes them from the Section 2 checkpoint objects when they are loaded, from the count matrices of the Section 1
## checkpoint when only those are loaded (the offsets of library_offsets(), as Section 2 builds them), and otherwise builds stand-in pools
## whose offset coefficients of variation are those reported for the data (Pc 0.72, Pe 0.87, hybrid 0.44; Methods, Notes for revision), with the stand-in
## allele offsets at the mean share. The stand-in median hybrid library is a placeholder. From the
## data, s-bar is the mean observed share s-hat = L_Hc / L_H and sigma2_s the variance of the true share: the variance of s-hat less its mean binomial
## sampling variance, s-hat (1 - s-hat) / (L_H - 1) (law of total variance, the L_H - 1 making the binomial term unbiased), truncated at zero.
check_design_pools <- function(env = .GlobalEnv, n_stand = c(Pc = 1000, Pe = 1000, H = 2000), lib_h_median = 2e4) {
  have <- all(vapply(c("EXPO.MIX.SC", "EXPO.MIX.SE", "EXPO.HYB", "HYB.SC", "HYB.SE"), exists, logical(1), envir = env))
  if (have) {
    Lc <- colSums(get("HYB.SC", env)); L <- Lc + colSums(get("HYB.SE", env)); sh <- Lc / L
    S <- get("EXPO.HYB", env)
    return(list(O_Pc = get("EXPO.MIX.SC", env), O_Pe = get("EXPO.MIX.SE", env), S = S, O_H = S * sh, L = L,
                sbar = mean(sh), var_s = max(var(sh) - mean(sh * (1 - sh) / (L - 1)), 0), source = "observed"))
  }
  if (all(vapply(c("MIX.SC", "MIX.SE", "HYB.SC", "HYB.SE"), exists, logical(1), envir = env))) {
    Lc <- colSums(get("HYB.SC", env)); Le <- colSums(get("HYB.SE", env)); L <- Lc + Le; sh <- Lc / L
    o <- library_offsets(colSums(get("MIX.SC", env)), colSums(get("MIX.SE", env)), Lc, Le)
    return(list(O_Pc = unname(o$expos$Pc), O_Pe = unname(o$expos$Pe), S = unname(o$H), O_H = unname(o$H * sh), L = unname(L),
                sbar = mean(sh), var_s = max(var(sh) - mean(sh * (1 - sh) / (L - 1)), 0), source = "observed (Section 1)"))
  }
  ln <- function(n, cv) { s <- sqrt(log(1 + cv^2)); exp(rnorm(n, -s^2 / 2, s)) }
  S <- ln(n_stand[["H"]], 0.44) * 2
  list(O_Pc = ln(n_stand[["Pc"]], 0.72), O_Pe = ln(n_stand[["Pe"]], 0.87), S = S, O_H = S * 0.5024, L = round(S * lib_h_median / 2),
       sbar = 0.5024, var_s = 1.9e-5, source = "stand-in")
}

## sim_design: the cells of one simulated experiment, shared by every gene of it. Parental offsets and hybrid cells (S_H with its library L_H) are
## resampled from the pools; each hybrid cell gets a true share s_i (beta, mean sbar, variance var_s) and an observed Sc library L_Hc ~ Binomial(L_H, s_i),
## kept within 1 and L_H - 1 so both allele offsets are positive (Methods: Hybrid allele offsets). The allele offsets are the libraries of the two genomes
## over D, O_Hc = S_H s-hat_i and O_He = S_H (1 - s-hat_i) with s-hat_i = L_Hc / L_H.
sim_design <- function(pools, n = c(Pc = length(pools$O_Pc), Pe = length(pools$O_Pe), H = length(pools$S)), sbar = pools$sbar, var_s = pools$var_s) {
  ih <- sample.int(length(pools$S), n[["H"]], replace = TRUE)
  L <- pmax(round(pools$L[ih]), 2); s_i <- sim_draw_share(n[["H"]], sbar, var_s)
  shat <- pmin(pmax(rbinom(n[["H"]], L, s_i), 1), L - 1) / L; S <- pools$S[ih]
  list(O_Pc = sample(pools$O_Pc, n[["Pc"]], replace = TRUE), O_Pe = sample(pools$O_Pe, n[["Pe"]], replace = TRUE),
       S = S, L = L, s = s_i, shat = shat, O_Hc = S * shat, O_He = S * (1 - shat), sbar = sbar, var_s = var_s)
}

## check_study_values: the study's values that the simulation checks DOM2 (dom_shift_sim.R) and MD1 (mean_disp_cor.R) start from, each read from the latest
## source present and left NULL otherwise (the check then uses its stated default), with the source recorded. pools: the observed design
## (check_design_pools()) from the Section 2 checkpoint, else from the Section 1 checkpoint, else stand-in pools. genes: the parental rates and dispersions
## of every gene with all four finite and positive (mu_Pc, phi_Pc, mu_Pe, phi_Pe) from the table of analysis/checks/gene_mu_phi_table.R (Section 1 fits,
## all cells), else from CONTRAST.FITS of the Section 2 checkpoint. chi: the partition fractions SPLIT.FRAC (mean, disp, kbal, bsize); omega: the median
## intrinsic fraction PLOIDY.COMP$omega, held within 0 and 1; shift: the intercept and slope of DOM.SHIFT.COEF; margin: the dispersion margin
## CLASS.MARGIN[["disp"]] (all four from the Section 2 checkpoint).
check_study_values <- function(ckpt1 = ckpt_path(1), ckpt2 = ckpt_path(2), table = file.path(TABLE.DIR, "gene_mu_phi_checkpoint1.csv")) {
  stopifnot(is.character(ckpt1), is.character(ckpt2), is.character(table))
  e2 <- new.env(); have2 <- file.exists(ckpt2); if (have2) load(ckpt2, envir = e2)
  e1 <- new.env(); if (!have2 && file.exists(ckpt1)) load(ckpt1, envir = e1)
  pools <- check_design_pools(env = if (have2) e2 else e1)
  genes <- NULL; genes_src <- "generator"
  if (file.exists(table)) {
    tb <- read.csv(table, stringsAsFactors = FALSE)
    genes <- data.frame(mu_Pc = tb$Pc_mu, phi_Pc = tb$Pc_phi, mu_Pe = tb$Pe_mu, phi_Pe = tb$Pe_phi); genes_src <- basename(table)
  } else if (exists("CONTRAST.FITS", envir = e2)) {
    f <- get("CONTRAST.FITS", envir = e2)
    genes <- data.frame(mu_Pc = f$MIX.SC$MU, phi_Pc = f$MIX.SC$DISP, mu_Pe = f$MIX.SE$MU, phi_Pe = f$MIX.SE$DISP); genes_src <- "CONTRAST.FITS (Section 2)"
  }
  if (!is.null(genes)) {
    genes <- genes[Reduce(`&`, lapply(genes, function(v) is.finite(v) & v > 0)), , drop = FALSE]; rownames(genes) <- NULL
    if (nrow(genes) < 50) { genes <- NULL; genes_src <- "generator (fewer than 50 genes with every value positive)" }
  }
  sf <- if (exists("SPLIT.FRAC", envir = e2)) get("SPLIT.FRAC", envir = e2) else NULL
  pc <- if (exists("PLOIDY.COMP", envir = e2)) get("PLOIDY.COMP", envir = e2) else NULL
  dc <- if (exists("DOM.SHIFT.COEF", envir = e2)) get("DOM.SHIFT.COEF", envir = e2) else NULL
  cm <- if (exists("CLASS.MARGIN", envir = e2)) get("CLASS.MARGIN", envir = e2) else NULL
  list(pools = pools, genes = genes, genes_source = genes_src,
       chi = if (is.null(sf)) NULL else setNames(unlist(sf[c("chi_mean", "chi_disp", "chi_kbal", "chi_bsize")]), c("mean", "disp", "kbal", "bsize")),
       omega = if (is.null(pc) || !"omega" %in% names(pc)) NULL else min(max(median(pc$omega, na.rm = TRUE), 0), 1),
       shift = if (is.null(dc)) NULL else c(intercept = dc[["intercept"]], slope = dc[["slope"]]),
       margin = if (is.null(cm)) NULL else cm[["disp"]])
}

## depth_order_design: the cells of a simulated design (sim_design()) with the hybrid cells in decreasing order of their library L_H, the order in which
## analysis.R Section 2 partitions the hybrid cells (split_indices_by_depth()), so every partition of the design spans the depth range as the data's do.
depth_order_design <- function(ds) {
  stopifnot(all(c("S", "L", "s", "shat", "O_Hc", "O_He") %in% names(ds)))
  ord <- order(ds$L, decreasing = TRUE)
  for (k in c("S", "L", "s", "shat", "O_Hc", "O_He")) ds[[k]] <- ds[[k]][ord]
  ds
}

## sim_hybrid_dataset: the counts of one gene on the cells of a design (sim_design()). mu and phi are named c(Pc, Pe, Hc, He): per-genome rates and
## expression-factor variances. Parents: Y ~ Poisson(O mu a), a with mean 1 and variance phi. Hybrid alleles: Hc ~ Poisson(O_Hc mu_Hc v_i q_Hci) and
## He ~ Poisson(O_He mu_He v_i q_Hei) on each allele's own observed library over D (O_Hc, O_He of sim_design()): given its allele library a count is binomial
## within it (Methods: Hybrid allele offsets), so the counts follow the observed allele library, whose binomial split around the true share s_i makes the
## allele offsets vary across cells as the data's do. The shared extrinsic factor v has variance s2d (sigma2_v), (1 - omega) times the smaller allele
## dispersion unless given, and each private factor q has the variance (1 + phi_r) / (1 + s2d) - 1 that gives the allele the factor variance phi_r. The
## covariance of the two allele factors is then s2d and omega = 1 - s2d / phi is the intrinsic fraction of the document. family is gamma, lognormal or
## bimodal (sim_pos_factor()), with equal first two moments. q_ratio > 1 gives the Hc allele a private variance q_ratio times that of He at the same mean
## private variance (Appendix D robustness). Returns the counts, the offsets and the true extrinsic and private variances.
sim_hybrid_dataset <- function(design, mu, phi, omega = 0.5, family = "gamma", s2d = NULL, q_ratio = 1) {
  stopifnot(all(c("Pc", "Pe", "Hc", "He") %in% names(mu)), all(c("Pc", "Pe", "Hc", "He") %in% names(phi)), all(phi >= 0), omega >= 0, omega <= 1)
  nH <- length(design$S)
  if (is.null(s2d)) s2d <- (1 - omega) * min(phi[["Hc"]], phi[["He"]])
  vq <- c(Hc = max((1 + phi[["Hc"]]) / (1 + s2d) - 1, 0), He = max((1 + phi[["He"]]) / (1 + s2d) - 1, 0))
  if (q_ratio != 1) { m <- mean(vq); vq <- c(Hc = 2 * m * q_ratio / (1 + q_ratio), He = 2 * m / (1 + q_ratio)) }
  d <- sim_pos_factor(nH, family, 1, s2d)
  y <- list(Pc = rpois(length(design$O_Pc), design$O_Pc * mu[["Pc"]] * sim_pos_factor(length(design$O_Pc), family, 1, phi[["Pc"]])),
            Pe = rpois(length(design$O_Pe), design$O_Pe * mu[["Pe"]] * sim_pos_factor(length(design$O_Pe), family, 1, phi[["Pe"]])),
            Hc = rpois(nH, design$O_Hc * mu[["Hc"]] * d * sim_pos_factor(nH, family, 1, vq[["Hc"]])),
            He = rpois(nH, design$O_He * mu[["He"]] * d * sim_pos_factor(nH, family, 1, vq[["He"]])))
  list(y = y, O = list(Pc = design$O_Pc, Pe = design$O_Pe, Hc = design$O_Hc, He = design$O_He), s2d = s2d, s2q = vq)
}

## fit_six: the six fits of one simulated dataset of the cis and trans checks (M2, M3, M4, P1): each parent on its cells (ix$Pc, ix$Pe) and each hybrid
## allele on the cis cells (ix$c) and on the trans cells (ix$t), by fit_dispersion() with the given method and no split error. y holds the counts (Pc,
## Pe, Hc, He), e the offsets (Pc, Pe, H: one allele offset that both alleles of a cell share) and z, for the state-conditioned fit, a score per cell (Pc,
## Pe, H). Returns a 6 x 2 matrix, rows Pc, Pe, Hcc, Hec, Hct, Het and columns mu, phi.
fit_six <- function(y, e, ix, method = "NB", z = NULL) {
  stopifnot(all(c("Pc", "Pe", "Hc", "He") %in% names(y)), all(c("Pc", "Pe", "H") %in% names(e)), all(c("Pc", "Pe", "c", "t") %in% names(ix)))
  sets <- list(Pc = c("Pc", "Pc", "Pc"), Pe = c("Pe", "Pe", "Pe"), Hcc = c("Hc", "H", "c"), Hec = c("He", "H", "c"), Hct = c("Hc", "H", "t"), Het = c("He", "H", "t"))
  f <- t(vapply(sets, function(s) {
    i <- ix[[s[3]]]
    fit_dispersion(y[[s[1]]][i], e[[s[2]]][i], method, z = if (is.null(z)) NULL else z[[s[2]]][i])[c("mu", "disp")]
  }, numeric(2)))
  colnames(f) <- c("mu", "phi")
  f
}

## six_contrasts: the log2 dispersion contrasts of the six fits (phi named Pc, Pe, Hcc, Hec, Hct, Het; fit_six()): total = log2 phi_Pc - log2 phi_Pe, cis
## on the cis cells, and trans = total minus the allele ratio on the trans cells. A zero phi gives +-Inf, and +Inf - Inf, undefined, gives NA.
six_contrasts <- function(phi) {
  l <- log2(phi)
  x <- c(total = l[["Pc"]] - l[["Pe"]], cis = l[["Hcc"]] - l[["Hec"]], trans = (l[["Pc"]] - l[["Pe"]]) - (l[["Hct"]] - l[["Het"]]))
  x[is.nan(x)] <- NA
  x
}

## ============================================================
## Estimators compared with the pipeline's
## ============================================================

## .cr_loglik_stable: the Cox-Reid adjusted profile log-likelihood written as in the Methods (Estimating mu and phi), sum_j<y log(1 + j phi) + y log M - log y!
## - (1/phi + y) log(1 + phi M) - 0.5 log sum M / (1 + phi M), with log1p. Every term stays of the size of the counts as phi -> 0, so a finite difference at
## phi = 1e-8 is exact to rounding; the lgamma form of .cr_loglik() differences two numbers of size log Gamma(1 / phi) there.
.cr_loglik_stable <- function(y, m) {
  ymax <- max(y); lfy <- lgamma(y + 1)
  function(phi) {
    if (phi == 0) return(sum(y * log(m) - m - lfy) - 0.5 * log(sum(m)))
    cs <- c(0, cumsum(log1p(phi * seq_len(max(ymax, 1)) - phi)))      # cs[k + 1] = sum_{j < k} log(1 + j phi)
    sum(cs[y + 1] + y * log(m) - lfy - (1 / phi + y) * log1p(phi * m)) - 0.5 * log(sum(m / (1 + phi * m)))
  }
}

## profile_ml_phi: the unadjusted profile maximum likelihood estimate of phi at the ratio mean, the same search as the pipeline without the Cox-Reid term.
## Its slope at phi = 0 is 0.5 [sum (y - m)^2 - sum y], so phi = 0 when that is not positive.
profile_ml_phi <- function(y, O) {
  if (sum(y) == 0) return(NA_real_)
  m <- sum(y) / sum(O) * O
  if (sum((y - m)^2) - sum(y) <= 0) return(0)
  k_ll <- function(lp) { k <- exp(-lp); sum(lgamma(y + k) - lgamma(k) + k * log(k / (k + m)) + y * log(m / (k + m))) }
  exp(optimize(k_ll, LOG.PHI.RANGE, maximum = TRUE)$maximum)
}

## ============================================================
## Simulation check rows (checks_sim.R)
## ============================================================

## a1_row: grid row i of A1 (N, Mbar, phi). NREP genes are simulated as NB (gamma factor) counts with offsets resampled from the pool and fitted with the
## Cox-Reid estimator (pipeline), the unadjusted profile ML at the same mean and the Appendix C weighted moment estimator (fit_dispersion(method =
## "weighted")). Returns the Monte Carlo statistics of each against phi, plus the relative bias times N Mbar phi, the scale on which the 1 / (N Mbar phi)
## bias is flat.
a1_row <- function(i, grid, nrep, offsets, streams) with_stream(streams[[i]], {
  g <- grid[i, ]; est <- matrix(NA_real_, nrep, 3, dimnames = list(NULL, c("cox_reid", "profile_ml", "appendixC")))
  for (r in seq_len(nrep)) {
    O <- sample(offsets, g$N, replace = TRUE); mu <- g$Mbar / mean(O)
    y <- rpois(g$N, O * mu * sim_pos_factor(g$N, "gamma", 1, g$phi))
    est[r, ] <- c(fit_dispersion(y, O)[["disp"]], profile_ml_phi(y, O), fit_dispersion(y, O, method = "weighted")[["disp"]])
  }
  do.call(rbind, lapply(colnames(est), function(k) {
    s <- mc_stats(est[, k], g$phi)
    data.frame(g, estimator = k, t(s), rel_bias_x_NMphi = if (g$phi > 0) s[["bias"]] / g$phi * g$N * g$Mbar * g$phi else NA_real_, row.names = NULL)
  }))
})

## a2_one: one random dataset of A2. (a) The closed-form adjusted slope at phi = 0, 0.5 [sum (y - m)^2 - sum m + sum m^2 / sum m], against a forward finite
## difference at h = 1e-8 of the adjusted log-likelihood in its stable form (and of the lgamma form the optimizer uses, for its rounding error).
## (b) The fitted phi (fit_dispersion()) against a 2000-point grid over log phi on the search range: the grid finds a better interior maximum when its best
## adjusted log-likelihood exceeds that at the fitted phi by more than tol, and that point is interior when it is not an end of the grid.
a2_one <- function(i, streams, h = 1e-8, n_grid = 2000, tol = 1e-7) with_stream(streams[[i]], {
  N <- sample(c(30, 100, 300, 800, 1600), 1); Mbar <- exp(runif(1, log(0.02), log(50)))
  phi <- if (runif(1) < 0.3) 0 else exp(runif(1, log(1e-3), log(5))); cv <- runif(1, 0, 1.2)
  s <- sqrt(log(1 + cv^2)); O <- exp(rnorm(N, -s^2 / 2, s))
  y <- rpois(N, O * Mbar * sim_pos_factor(N, "gamma", 1, phi))
  if (sum(y) == 0) return(data.frame(i = i, N = N, Mbar = Mbar, phi = phi, cv = cv, empty = TRUE, slope_cf = NA, slope_fd = NA, slope_fd_lgamma = NA,
                                     sign_disagree = NA, rel_err = NA, phi_hat = NA, ll_fit = NA, ll_grid = NA, phi_grid = NA, grid_better = NA, grid_interior = NA))
  m <- sum(y) / sum(O) * O
  ll <- .cr_loglik_stable(y, m); llg <- .cr_loglik(y, m)
  cf <- 0.5 * (sum((y - m)^2) - sum(m) + sum(m^2) / sum(m))
  fd <- (ll(h) - ll(0)) / h; fdg <- (llg(h) - llg(0)) / h
  fit <- fit_dispersion(y, O); ph <- fit[["disp"]]
  lgrid <- seq(LOG.PHI.RANGE[[1]], LOG.PHI.RANGE[[2]], length.out = n_grid)
  vg <- vapply(exp(lgrid), ll, numeric(1)); j <- which.max(vg); lf <- ll(ph)
  data.frame(i = i, N = N, Mbar = Mbar, phi = phi, cv = cv, empty = FALSE, slope_cf = cf, slope_fd = fd, slope_fd_lgamma = fdg,
             sign_disagree = sign(cf) != sign(fd) && abs(cf) > 1e-6 * (1 + sum(y)), rel_err = abs(fd - cf) / max(abs(cf), 1e-12),
             phi_hat = ph, ll_fit = lf, ll_grid = vg[j], phi_grid = exp(lgrid[j]), grid_better = vg[j] > lf + tol * max(1, abs(lf)),
             grid_interior = j > 1 && j < n_grid)
})

## b4_row: grid row i of B4 (family, Mbar, phi, allele weight pi, sigma2_s). The count factor is t a, with t = s / pi a share multiplier of mean one
## (s beta with mean pi and variance sigma2_s), a factor that is not gamma, and a of the given family with variance phi. The truth is Var[t a] from 1e6
## latent draws. NREP genes are fitted by the Cox-Reid NB fit and the Appendix C weighted moment estimator (fit_dispersion(method = "weighted")), which
## both target Var[t a]. Returns each estimator's statistics against the truth.
b4_row <- function(i, grid, nrep, N, offsets, streams) with_stream(streams[[i]], {
  g <- grid[i, ]
  fac <- function(n) (sim_draw_share(n, g$pi, g$var_s) / g$pi) * sim_pos_factor(n, as.character(g$family), 1, g$phi)
  truth <- var(fac(1e6))
  est <- t(vapply(seq_len(nrep), function(r) {
    O <- sample(offsets, N, replace = TRUE); y <- rpois(N, O * g$Mbar / mean(O) * fac(N))
    c(cox_reid = fit_dispersion(y, O)[["disp"]], appendixC = fit_dispersion(y, O, method = "weighted")[["disp"]])
  }, numeric(2)))
  do.call(rbind, lapply(colnames(est), function(k) data.frame(g, N = N, truth_var_ta = truth, estimator = k, t(mc_stats(est[, k], truth)), row.names = NULL)))
})

## a4_row: grid row i of the simulation arms of A4 and C7 (Mbar, phi, omega). NREP genes on one design: the Hc and He alleles of every hybrid cell share
## the extrinsic factor. Per replicate, mu and phi of Hc are fitted on the same cells (the kinetic balance partition), on half-overlapping halves (mean and
## noise partitions sharing cells) and on disjoint halves; the cis contrasts of the mean and the dispersion use the same cells; C7 pairs the mean of one
## allele with the dispersion of the other. Correlations across replicates on the raw scale (phi at zero included) and on the log2 scale (finite only),
## with the Fisher SE 1 / sqrt(n - 3).
a4_row <- function(i, grid, nrep, pools, streams) with_stream(streams[[i]], {
  g <- grid[i, ]; ds <- sim_design(pools); nH <- length(ds$S); mu <- g$Mbar / mean(ds$O_Hc)
  half <- seq_len(nH) <= nH / 2; quart <- seq_len(nH) <= nH / 4 | seq_len(nH) > 3 * nH / 4
  res <- t(vapply(seq_len(nrep), function(r) {
    x <- sim_hybrid_dataset(ds, mu = c(Pc = mu, Pe = mu, Hc = mu, He = mu), phi = c(Pc = g$phi, Pe = g$phi, Hc = g$phi, He = g$phi), omega = g$omega)
    fc <- fit_dispersion(x$y$Hc, x$O$Hc); fe <- fit_dispersion(x$y$He, x$O$He)
    c(mu_c = fc[["mu"]], phi_c = fc[["disp"]], mu_e = fe[["mu"]], phi_e = fe[["disp"]],
      mu_c_A = fit_dispersion(x$y$Hc[half], x$O$Hc[half])[["mu"]], phi_c_B = fit_dispersion(x$y$Hc[quart], x$O$Hc[quart])[["disp"]],
      phi_c_D = fit_dispersion(x$y$Hc[!half], x$O$Hc[!half])[["disp"]])
  }, numeric(7)))
  cr <- function(a, b, log2_scale) {
    if (log2_scale) { a <- log2(a); b <- log2(b) }
    ok <- is.finite(a) & is.finite(b); n <- sum(ok)
    c(cor = if (n > 3) cor(a[ok], b[ok]) else NA_real_, se = if (n > 3) 1 / sqrt(n - 3) else NA_real_, n = n)
  }
  pairs <- list(within_same_cells = c("mu_c", "phi_c"), within_half_overlap = c("mu_c_A", "phi_c_B"), within_disjoint = c("mu_c_A", "phi_c_D"),
                C7_mu_Hc_phi_He = c("mu_c", "phi_e"), C7_mu_He_phi_Hc = c("mu_e", "phi_c"))
  out <- do.call(rbind, lapply(names(pairs), function(p) do.call(rbind, lapply(c(FALSE, TRUE), function(l2)
    data.frame(g, pair = p, scale = if (l2) "log2" else "raw", t(cr(res[, pairs[[p]][1]], res[, pairs[[p]][2]], l2)), row.names = NULL)))))
  dcis <- cr(log2(res[, "mu_c"] / res[, "mu_e"]), log2(res[, "phi_c"] / res[, "phi_e"]), FALSE)
  rbind(out, data.frame(g, pair = "cis_dmu_dphi", scale = "log2", t(dcis), row.names = NULL), data.frame(g, pair = "share_phi_zero", scale = "raw",
        cor = mean(c(res[, "phi_c"], res[, "phi_e"]) == 0), se = binom_se(mean(c(res[, "phi_c"], res[, "phi_e"]) == 0), 2 * nrep), n = 2 * nrep, row.names = NULL))
})

## a4_moment_row: A4 theory check, grid row i (factor family, mu, phi). With equal offsets and the mean and the dispersion fitted on the same cells, the
## first-order covariance of the ratio mean and the moment estimate (S^2 - Ybar) / Ybar^2 is mu (E[(a - 1)^3] - 2 phi^2) / N, zero only when the factor has
## the gamma's third central moment. Compares that value (E[(a - 1)^3] from 4e6 latent draws) with the simulated covariance, and reports the correlations of
## the mean with the moment estimate and with the Cox-Reid estimate. Family "product" is the shared-times-private gamma factor of the generator (Var d = phi / 4).
a4_moment_row <- function(i, grid, nrep, N, streams) with_stream(streams[[i]], {
  g <- grid[i, ]
  fac <- function(n) if (g$family == "product") sim_pos_factor(n, "gamma", 1, g$phi / 4) * sim_pos_factor(n, "gamma", 1, (1 + g$phi) / (1 + g$phi / 4) - 1) else
    sim_pos_factor(n, as.character(g$family), 1, g$phi)
  a3 <- mean((fac(4e6) - 1)^3)
  X <- t(vapply(seq_len(nrep), function(r) { y <- rpois(N, g$mu * fac(N)); m <- mean(y); c(m, (var(y) - m) / m^2, fit_dispersion(y, rep(1, N))[["disp"]]) }, numeric(3)))
  cp <- (X[, 1] - mean(X[, 1])) * (X[, 2] - mean(X[, 2]))
  data.frame(g, N = N, third_moment = a3, third_moment_gamma = 2 * g$phi^2, cov_formula = g$mu * (a3 - 2 * g$phi^2) / N, cov_simulated = mean(cp) * nrep / (nrep - 1),
             cov_mc_se = sd(cp) / sqrt(nrep), cor_moment = cor(X[, 1], X[, 2]), cor_cox_reid = cor(X[, 1], X[, 3]), cor_se = 1 / sqrt(nrep - 3), row.names = NULL)
})

## a9cr_row: A9 (Cox-Reid revisit), grid row i (N, Mbar, phi, offsets "equal" or "observed"). In sparse cells both ML estimators are biased upward; the
## question is whether truncation at zero explains it. NREP genes are fitted with the unadjusted profile ML and the Cox-Reid estimate (both truncated at
## zero) and with the Appendix C moment estimator, kept untruncated (disp_raw) and truncated. Returns bias, SD and P(zero) of each against phi.
a9cr_row <- function(i, grid, nrep, offsets, streams) with_stream(streams[[i]], {
  g <- grid[i, ]
  est <- t(vapply(seq_len(nrep), function(r) {
    O <- if (g$offsets == "equal") rep(1, g$N) else sample(offsets, g$N, replace = TRUE); mu <- g$Mbar / mean(O)
    y <- rpois(g$N, O * mu * sim_pos_factor(g$N, "gamma", 1, g$phi)); w <- fit_dispersion(y, O, method = "weighted")
    c(profile_ml = profile_ml_phi(y, O), cox_reid = fit_dispersion(y, O)[["disp"]], moment_untruncated = w[["disp_raw"]], moment_truncated = w[["disp"]])
  }, c(profile_ml = 0, cox_reid = 0, moment_untruncated = 0, moment_truncated = 0)))
  do.call(rbind, lapply(colnames(est), function(k) data.frame(g, estimator = k, t(mc_stats(est[, k], g$phi)), row.names = NULL)))
})

## a10_row: A10, grid row i (factor family, overlap o, offsets "equal" or "observed", mu, phi). The mean is fitted on N cells A and the dispersion on N
## cells B that share o N of them. Returns N times the covariance of mu-hat_A with phi-hat_B for the plain moment estimator (S^2 - Ybar) / Ybar^2 on B,
## the Appendix C estimator, the unadjusted profile ML and the Cox-Reid estimate, each with its Monte Carlo SE and the correlation, next to the formula
## o mu (E[(a - 1)^3] - 2 phi^2), derived for the moment estimator with equal offsets.
a10_row <- function(i, grid, nrep, N, offsets, streams) with_stream(streams[[i]], {
  g <- grid[i, ]; nsh <- round(g$overlap * N); ntot <- 2 * N - nsh
  a3 <- mean((sim_pos_factor(4e6, as.character(g$family), 1, g$phi) - 1)^3)
  X <- t(vapply(seq_len(nrep), function(r) {
    O <- if (g$offsets == "equal") rep(1, ntot) else sample(offsets, ntot, replace = TRUE); mu <- g$mu / mean(O)
    y <- rpois(ntot, O * mu * sim_pos_factor(ntot, as.character(g$family), 1, g$phi)); A <- seq_len(N); B <- (N - nsh) + seq_len(N)
    yb <- y[B]; ob <- O[B]; mb <- sum(yb) / sum(ob)
    c(mu_A = sum(y[A]) / sum(O[A]) * mean(O[A]) , moment = (var(yb / ob * mean(ob)) - mean(yb)) / mean(yb)^2, appendixC = fit_dispersion(yb, ob, method = "weighted")[["disp"]],
      profile_ml = profile_ml_phi(yb, ob), cox_reid = fit_dispersion(yb, ob)[["disp"]])
  }, c(mu_A = 0, moment = 0, appendixC = 0, profile_ml = 0, cox_reid = 0)))
  do.call(rbind, lapply(c("moment", "appendixC", "profile_ml", "cox_reid"), function(k) {
    cp <- (X[, "mu_A"] - mean(X[, "mu_A"])) * (X[, k] - mean(X[, k]))
    data.frame(g, N = N, estimator = k, N_cov = N * mean(cp), N_cov_mc_se = N * sd(cp) / sqrt(nrep), N_cov_formula = g$overlap * g$mu * (a3 - 2 * g$phi^2),
               cor = cor(X[, "mu_A"], X[, k]), cor_se = 1 / sqrt(nrep - 3), row.names = NULL)
  }))
})

## a7_self_row: A7 simulation arm, grid row i (library share s of the gene, phi). The gene's counts y are a share s of the cell's library on average;
## the offset built from the library including y (L = L_other + y, as the data do) is compared with the offset from the other genes only. Returns the
## relative bias of phi-hat with the self-inclusive offset against the exclusive one, with its Monte Carlo SE.
a7_self_row <- function(i, grid, nrep, lib, n_cells, streams) with_stream(streams[[i]], {
  g <- grid[i, ]
  d <- t(vapply(seq_len(nrep), function(r) {
    Lo <- sample(lib, n_cells, TRUE) * (1 - g$share); Oo <- Lo / median(Lo)
    y <- rpois(n_cells, Lo * g$share / (1 - g$share) * sim_pos_factor(n_cells, "gamma", 1, g$phi)); Oi <- (Lo + y) / median(Lo + y)
    c(excl = fit_dispersion(y, Oo)[["disp"]], incl = fit_dispersion(y, Oi)[["disp"]])
  }, c(excl = 0, incl = 0)))
  rb <- d[, "incl"] / d[, "excl"] - 1; rb <- rb[is.finite(rb)]
  data.frame(g, rel_bias_incl_vs_excl = mean(rb), mc_se = sd(rb) / sqrt(length(rb)), median_excl = median(d[, "excl"]), median_incl = median(d[, "incl"]), row.names = NULL)
})

## e3_row: grid row i of the simulation arm of E3 (Mbar, phi, phi ratio). NREP experiments of two parental groups with known log2 contrasts of phi, burst
## size (log2 mu + log2 phi) and kinetic balance (-log2 mu - 2 log2 phi); each gets B bootstrap replicates (cells resampled within group, indices drawn
## first), refitted, with a zero phi mapped to -Inf on the log2 scale; the 95% percentile interval comes from .boot_summary(). Returns coverage of the
## truth with its binomial SE, the median interval width and the mean share of replicates at +-Inf (a zero phi) or undefined.
e3_row <- function(i, grid, nrep, B, offsets, n_cells, streams) with_stream(streams[[i]], {
  g <- grid[i, ]; truth <- c(disp = log2(g$ratio), bsize = log2(g$mu_ratio) + log2(g$ratio), kbal = -log2(g$mu_ratio) - 2 * log2(g$ratio))
  res <- t(vapply(seq_len(nrep), function(r) {
    O1 <- sample(offsets, n_cells, replace = TRUE); O2 <- sample(offsets, n_cells, replace = TRUE); mu1 <- g$Mbar / mean(O1)
    y1 <- rpois(n_cells, O1 * mu1 * g$mu_ratio * sim_pos_factor(n_cells, "gamma", 1, g$phi * g$ratio))
    y2 <- rpois(n_cells, O2 * mu1 * sim_pos_factor(n_cells, "gamma", 1, g$phi))
    idx <- lapply(seq_len(B), function(b) list(sample.int(n_cells, n_cells, TRUE), sample.int(n_cells, n_cells, TRUE)))
    D <- t(vapply(idx, function(ix) {
      f1 <- fit_dispersion(y1[ix[[1]]], O1[ix[[1]]]); f2 <- fit_dispersion(y2[ix[[2]]], O2[ix[[2]]])
      lm_ <- log2(f1[["mu"]] / f2[["mu"]]); ld <- log2(f1[["disp"]]) - log2(f2[["disp"]])
      c(disp = ld, bsize = lm_ + ld, kbal = -lm_ - 2 * ld)
    }, numeric(3)))
    unlist(lapply(names(truth), function(k) {
      s <- .boot_summary(D[, k])
      setNames(c(s[["lo"]] <= truth[[k]] & truth[[k]] <= s[["hi"]], s[["hi"]] - s[["lo"]], mean(is.infinite(D[, k]) | is.na(D[, k]))), paste0(k, c("_cover", "_width", "_zero")))
    }))
  }, numeric(9)))
  do.call(rbind, lapply(names(truth), function(k) {
    cv_ <- mean(res[, paste0(k, "_cover")], na.rm = TRUE); n <- sum(is.finite(res[, paste0(k, "_cover")]))
    data.frame(g, quantity = k, coverage = cv_, coverage_se = binom_se(cv_, n), median_width = median(res[, paste0(k, "_width")], na.rm = TRUE),
               mean_zero_share = mean(res[, paste0(k, "_zero")], na.rm = TRUE), n = n, row.names = NULL)
  }))
})

## f1_row: grid row i of F1(a) (N, M, phi, offset CV, counts NB or Poisson-lognormal). NREP genes fitted with the Appendix C weighted moment estimator
## (fit_dispersion(method = "weighted")). Returns its statistics against phi (the factor variance), with its convergence and boundary rates.
f1_row <- function(i, grid, nrep, streams) with_stream(streams[[i]], {
  g <- grid[i, ]; s <- sqrt(log(1 + g$cv^2)); fam <- if (g$counts == "NB") "gamma" else "lognormal"
  res <- t(vapply(seq_len(nrep), function(r) {
    O <- exp(rnorm(g$N, -s^2 / 2, s)); y <- rpois(g$N, O * g$M * sim_pos_factor(g$N, fam, 1, g$phi)); a <- fit_dispersion(y, O, method = "weighted")
    c(appendixC = a[["disp"]], conv = a[["converged"]], bnd = a[["boundary"]])
  }, numeric(3)))
  data.frame(g, estimator = "appendixC", t(mc_stats(res[, "appendixC"], g$phi)), converged = mean(res[, "conv"]), boundary = mean(res[, "bnd"]), row.names = NULL)
})

## f2_rep: one replicate of F2, the large-N limits of the Appendix D estimators of the extrinsic and intrinsic variances, for task i (a setting and a
## replicate number). n cells with hybrid library L_H (Poisson around the setting's lib, at least 4) and D = lib, true shares s ~ beta(s-bar, sigma2_s),
## observed Sc libraries Binomial(L_H, s) kept within 2 and L_H - 2 (each allele library above 1, where the factorial moment is defined), allele offsets L_Hc / D and L_He / D, and counts binomial within each allele library,
## Binomial(L_Hc, mu_c a_c / D) and Binomial(L_He, mu_e a_e / D) (given its allele library a count is binomial within it, Methods: Hybrid allele offsets), with additive
## expression factors a_r = 1 + v + q_r (v = sd_v (E - 1), E ~ Exp(1), and likewise q, each with mean 0 and the stated variance). The replicate
## accumulates the sums ploidy_components() builds its estimators from (fitted rates as ratios of sums, cell averages of the scaled products), so it returns
## the estimators as the pipeline computes them, before the truncation at zero, and the SDs of the per-cell terms of the two estimators at the true rates,
## from which the sampling SD at any number of cells follows (SD / sqrt(N)). Cells are processed in chunks to bound memory.
f2_rep <- function(i, tasks, settings, n, chunk = 1e6, streams) with_stream(streams[[i]], {
  s <- settings[tasks$setting[i], ]
  acc <- c(yc = 0, ye = 0, oc = 0, oe = 0, tc = 0, te = 0, tx = 0, n = 0, v1 = 0, v2 = 0, q1 = 0, q2 = 0)
  for (k in seq_len(ceiling(n / chunk))) {
    m <- min(chunk, n - (k - 1) * chunk)
    L <- pmax(rpois(m, s$lib), 4); si <- sim_draw_share(m, s$sbar, s$var_s); Lc <- pmin(pmax(rbinom(m, L, si), 2), L - 2)
    oc <- Lc / s$lib; oe <- (L - Lc) / s$lib
    v <- sqrt(s$s2v) * (rexp(m) - 1); ac <- 1 + v + sqrt(s$s2q) * (rexp(m) - 1); ae <- 1 + v + sqrt(s$s2q) * (rexp(m) - 1)
    Le <- L - Lc
    yc <- rbinom(m, Lc, pmin(pmax(s$mu_c * ac / s$lib, 0), 1)); ye <- rbinom(m, Le, pmin(pmax(s$mu_e * ae / s$lib, 0), 1))
    fc <- oc^2 * (1 - 1 / Lc); fe <- oe^2 * (1 - 1 / Le)                       # E[y (y - 1)] = (O mu a)^2 (1 - 1 / L) within a library of L
    xc <- yc / (oc * s$mu_c); xe <- ye / (oe * s$mu_e)                        # scaled counts at the true rates
    tv <- xc * xe; tq <- 0.5 * (yc * (yc - 1) / (fc * s$mu_c^2) + ye * (ye - 1) / (fe * s$mu_e^2)) - tv
    acc <- acc + c(sum(yc), sum(ye), sum(oc), sum(oe), sum(yc * (yc - 1) / fc), sum(ye * (ye - 1) / fe), sum(yc * ye / (oc * oe)),
                   m, sum(tv), sum(tv^2), sum(tq), sum(tq^2))
  }
  N <- acc[["n"]]; mc <- acc[["yc"]] / acc[["oc"]]; me <- acc[["ye"]] / acc[["oe"]]
  a_c <- acc[["tc"]] / N / mc^2; a_e <- acc[["te"]] / N / me^2; a_x <- acc[["tx"]] / N / (mc * me)
  c(setting = tasks$setting[i], sigma2_v = a_x - 1, sigma2_q = 0.5 * (a_c + a_e) - a_x,
    sd_term_v = sqrt(acc[["v2"]] / N - (acc[["v1"]] / N)^2), sd_term_q = sqrt(acc[["q2"]] / N - (acc[["q1"]] / N)^2))
})

## f2_summary: F2 for one setting from its replicates (rows of f2_rep() output). For each quantity: its target (the true variance), the mean estimate over
## replicates, its error with the Monte Carlo SE (SD over replicates / sqrt(R)) and z, and the sampling SD of the estimator at n_obs cells.
f2_summary <- function(k, settings, reps, n, n_obs) {
  s <- settings[k, ]; x <- reps[reps[, "setting"] == k, , drop = FALSE]
  tg <- data.frame(quantity = c("sigma2_v", "sigma2_q"), target = c(s$s2v, s$s2q), sd_term = c(median(x[, "sd_term_v"]), median(x[, "sd_term_q"])))
  R <- nrow(x); est <- colMeans(x[, tg$quantity, drop = FALSE]); se <- apply(x[, tg$quantity, drop = FALSE], 2, sd) / sqrt(R)
  data.frame(setting = k, s[rep(1, nrow(tg)), ], tg, replicates = R, cells_per_replicate = n, estimate = est,
             error = est - tg$target, mc_se = se, z = (est - tg$target) / se, sd_at_n_obs = tg$sd_term / sqrt(n_obs), n_obs = n_obs, row.names = NULL)
}

## f34_row: grid row i of F3 and F4 (omega, phi, Mbar, intrinsic variance ratio q_ratio). NREP genes on one design with the observed N, fitted means and the
## pipeline's ploidy_components() (allele offsets from the simulated observed shares). The truth: sigma2_v = s2d (the allele covariance),
## the mean private variance s2q in the additive form of Appendix D (Var[a] - Cov = (1 + s2d) times the multiplicative private variance), and
## Lambda = log2(phi_H / phi_sum) with phi_H = s2d + mean s2q and phi_sum = s2d + c_share^2 s2q_c + (1 - c_share)^2 s2q_e (equal to the document's Lambda
## when q_ratio = 1), Lambda_raw = phi_H - phi_sum. c_share (the document's c) is the library-weighted mean true share, the Hc share of the summed counts at
## equal per-genome rates.
## Returns bias, SD and the truncation shares of each estimate.
f34_row <- function(i, grid, nrep, pools, streams) with_stream(streams[[i]], {
  g <- grid[i, ]; ds <- sim_design(pools); mu <- g$Mbar / mean(ds$O_Hc)
  sims <- lapply(seq_len(nrep), function(r) sim_hybrid_dataset(ds, mu = c(Pc = mu, Pe = mu, Hc = mu, He = mu), phi = c(Pc = g$phi, Pe = g$phi, Hc = g$phi, He = g$phi),
                                                                omega = g$omega, q_ratio = g$q_ratio))
  yc <- do.call(rbind, lapply(sims, function(x) x$y$Hc)); ye <- do.call(rbind, lapply(sims, function(x) x$y$He)); rownames(yc) <- rownames(ye) <- paste0("r", seq_len(nrep))
  pc <- ploidy_components(yc, ye, ds$O_Hc, ds$O_He, rep(Inf, length(ds$O_Hc)), rep(Inf, length(ds$O_He)))   # Poisson counts: no library factor
  s2d <- sims[[1]]$s2d; s2q <- (1 + s2d) * sims[[1]]$s2q; c_share <- sum(ds$S * ds$s) / sum(ds$S)
  phiH <- s2d + mean(s2q); phiS <- s2d + c_share^2 * s2q[["Hc"]] + (1 - c_share)^2 * s2q[["He"]]
  truth <- c(sigma2_v = s2d, sigma2_q = mean(s2q), Lambda = log2(phiH / phiS), Lambda_raw = phiH - phiS)
  do.call(rbind, lapply(names(truth), function(k) data.frame(g, quantity = k, truth = truth[[k]], t(mc_stats(pc[[k]], truth[[k]])), row.names = NULL)))
})

## c4_dataset: one experiment of C4 under the null (no cis and no trans effect: every per-genome rate equal and every dispersion equal). G genes on one
## design; the partition fraction chi is estimated as in analysis.R 2.1 from B_pilot bootstrap replicates of all cells (Var of the hybrid log2 allele ratio and of
## the parental log2 ratio, pooled by medians across genes, giving the partition ratio gamma) or fixed in advance (chi_fixed). Each gene's log2 mean cis and trans contrasts (allele means
## on their own library offsets, per-genome rates) are tested with the pipeline's bootstrap sign test (sign_boot_p()): B replicates resample each parent and the
## undivided hybrid cells, each copy keeping its cis or trans membership. The cis and trans cells alternate along the depth order of the hybrid cells
## (split_indices_by_depth(), as Section 2.2), so both span the full depth range. Returns the p-values of both arms and the estimated chi.
c4_dataset <- function(i, G, mu_grid, phi, B_pilot, B, chi_fixed, pools, streams) with_stream(streams[[i]], {
  ds <- sim_design(pools); nH <- length(ds$S)
  genes <- lapply(seq_len(G), function(j) { m <- sample(mu_grid, 1); sim_hybrid_dataset(ds, mu = c(Pc = m, Pe = m, Hc = m, He = m), phi = c(Pc = phi, Pe = phi, Hc = phi, He = phi)) })
  l2 <- function(y, o) log2(sum(y) / sum(o))
  ## pilot: bootstrap variances of the hybrid allele log2 ratio (all hybrid cells) and of the parental log2 ratio
  ix <- lapply(seq_len(B_pilot), function(b) list(h = sample.int(nH, nH, TRUE), c = sample.int(length(ds$O_Pc), length(ds$O_Pc), TRUE), e = sample.int(length(ds$O_Pe), length(ds$O_Pe), TRUE)))
  AB <- t(vapply(genes, function(x) {
    hb <- vapply(ix, function(k) l2(x$y$Hc[k$h], x$O$Hc[k$h]) - l2(x$y$He[k$h], x$O$He[k$h]), numeric(1))
    pb <- vapply(ix, function(k) l2(x$y$Pc[k$c], x$O$Pc[k$c]) - l2(x$y$Pe[k$e], x$O$Pe[k$e]), numeric(1))
    c(A = nH * var(hb[is.finite(hb)]), B = var(pb[is.finite(pb)]))
  }, numeric(2)))
  gamma <- median(AB[, "B"], na.rm = TRUE) * nH / median(AB[, "A"], na.rm = TRUE); chi_est <- chi_from_gamma(gamma)
  bx <- lapply(seq_len(B), function(b) list(h = sample.int(nH, nH, TRUE), c = sample.int(length(ds$O_Pc), length(ds$O_Pc), TRUE), e = sample.int(length(ds$O_Pe), length(ds$O_Pe), TRUE)))
  pv <- function(chi) {
    sp <- split_indices_by_depth(nH, chi); is_c <- seq_len(nH) %in% order(ds$S, decreasing = TRUE)[sp$c]
    ## contr: the log2 mean cis and trans contrasts from the parental cells pc, pe and the hybrid cells h (with repeats), split by membership
    contr <- function(x, pc, pe, h) {
      hc <- h[is_c[h]]; ht <- h[!is_c[h]]
      cis <- l2(x$y$Hc[hc], x$O$Hc[hc]) - l2(x$y$He[hc], x$O$He[hc])
      tr  <- (l2(x$y$Pc[pc], x$O$Pc[pc]) - l2(x$y$Pe[pe], x$O$Pe[pe])) - (l2(x$y$Hc[ht], x$O$Hc[ht]) - l2(x$y$He[ht], x$O$He[ht]))
      c(cis = cis, trans = tr)
    }
    vapply(genes, function(x) {
      obs <- contr(x, seq_along(x$y$Pc), seq_along(x$y$Pe), seq_len(nH))
      rep_ <- vapply(bx, function(k) contr(x, k$c, k$e, k$h), numeric(2))
      c(cis = if (is.finite(obs[["cis"]])) sign_boot_p(rep_["cis", ], sign(obs[["cis"]])) else NA_real_,
        trans = if (is.finite(obs[["trans"]])) sign_boot_p(rep_["trans", ], sign(obs[["trans"]])) else NA_real_)
    }, numeric(2))
  }
  pe <- pv(chi_est); pf <- pv(chi_fixed)
  data.frame(dataset = i, gene = seq_len(G), chi_est = chi_est, chi_fixed = chi_fixed, p_cis_est = pe["cis", ], p_trans_est = pe["trans", ], p_cis_fixed = pf["cis", ], p_trans_fixed = pf["trans", ])
})

## summary_by: one row per level of `by` with the median, minimum and maximum of column col, the number of rows whose column z exceeds 2 in absolute value
## (a Monte Carlo z-score, NA when z is not given) and the grid values of the row with the largest absolute col. Used for the headline of each check.
summary_by <- function(df, by, col, z = NULL, keys = NULL) {
  do.call(rbind, lapply(split(df, df[[by]]), function(x) {
    v <- x[[col]]; j <- which.max(abs(v))
    data.frame(level = x[[by]][1], median = median(v, na.rm = TRUE), min = min(v, na.rm = TRUE), max = max(v, na.rm = TRUE), max_abs = abs(v[j]),
               n_z2 = if (is.null(z)) NA_integer_ else sum(abs(x[[z]]) > 2, na.rm = TRUE), n = sum(is.finite(v)),
               at = if (is.null(keys)) "" else paste(paste0(keys, "=", unlist(x[j, keys])), collapse = " "), stringsAsFactors = FALSE)
  }))
}

## size_table: rejection rates of a vector of null p-values at each level, with binomial SEs and the Kolmogorov-Smirnov p-value of uniformity.
size_table <- function(p, levels = c(0.05, 0.01, 0.001)) {
  p <- p[is.finite(p)]; n <- length(p)
  if (n == 0) return(data.frame(n = 0, t(setNames(rep(NA_real_, length(levels)), paste0("reject_", levels))), t(setNames(rep(NA_real_, length(levels)), paste0("se_", levels))), ks_p = NA_real_))
  r <- vapply(levels, function(a) mean(p <= a), numeric(1))
  data.frame(n = n, t(setNames(r, paste0("reject_", levels))), t(setNames(binom_se(r, n), paste0("se_", levels))),
             ks_p = suppressWarnings(ks.test(p, "punif")$p.value))
}

## ============================================================
## Estimator comparison and leak tests (estimator_leak.R; also artefact_tests.R, state_conditioned.R, mid_excess_ckpt1.R, checks_data.R A11)
## ============================================================

## estimator_pair_gene: one gene's fits for the estimator comparison and leak test (analysis/checks/estimator_leak.R). For each group (Pc, Pe, Hc, He) the
## ratio mean and the dispersion by the Cox-Reid NB fit and by the Appendix C moment estimator, on the group's own offsets, in two arms:
## "same", mean and dispersions on all cells of the group, and "disjoint", the mean on half A and both dispersions on half B (halves: one index vector
## per group), so the errors of the mean and of the dispersion share no cells. trim > 0 leaves out of every fit the cells with the largest scaled
## counts y / O (the top trim fraction of the cells in that fit, at least one), which shows how much a few cells carry each estimate. Returns a named
## vector arm.group.quantity (quantity mu, mbar, phi_cr, phi_mom).
estimator_pair_gene <- function(g, mats, expos, halves, trim = 0) {
  out <- c()
  for (k in names(mats)) {
    y <- as.numeric(mats[[k]][g, ]); e <- expos[[k]]; A <- halves[[k]]; B <- setdiff(seq_along(e), A)
    for (arm in c("same", "disjoint")) {
      im <- if (arm == "same") seq_along(e) else A; ip <- if (arm == "same") seq_along(e) else B
      if (trim > 0) for (s in c("im", "ip")) {
        ix <- get(s); drop <- ix[order(y[ix] / e[ix], decreasing = TRUE)][seq_len(max(1, ceiling(trim * length(ix))))]
        assign(s, setdiff(ix, drop))
      }
      mu <- sum(y[im]) / sum(e[im])
      out[paste(arm, k, c("mu", "mbar", "phi_cr", "phi_mom"), sep = ".")] <-
        c(mu, mu * mean(e[ip]), fit_dispersion(y[ip], e[ip], "NB")[["disp"]], fit_dispersion(y[ip], e[ip], "weighted")[["disp"]])
    }
  }
  out
}

## leak_contrasts: the cis and trans contrasts of one arm of estimator_pair_gene() output (fits, genes x columns), as a long data frame: x = Delta log2 mu
## (allele means on their own library offsets, per-genome rates; trans = parental log2 ratio minus allele log2 ratio) and, for each estimator,
## the dispersion contrast on the log2 scale (scale "log2", a group with phi = 0 gives NA) or the raw difference of phi (scale "raw", phi = 0 included);
## diff = Cox-Reid minus moment. tercile splits the genes by their mean count per cell averaged over the four groups.
leak_contrasts <- function(fits, arm, scale = c("log2", "raw")) {
  scale <- match.arg(scale)
  fx <- fits[, startsWith(colnames(fits), paste0(arm, ".")), drop = FALSE]; colnames(fx) <- sub(paste0("^", arm, "\\."), "", colnames(fx))
  lmu <- list(Pc = log2(fx[, "Pc.mu"]), Pe = log2(fx[, "Pe.mu"]), Hc = log2(fx[, "Hc.mu"]), He = log2(fx[, "He.mu"]))
  tr <- function(v) if (scale == "log2") ifelse(v > 0, log2(v), NA_real_) else v
  ph <- lapply(c(cr = "phi_cr", mom = "phi_mom"), function(q) lapply(c(Pc = "Pc", Pe = "Pe", Hc = "Hc", He = "He"), function(k) tr(fx[, paste0(k, ".", q)])))
  terc <- cut(rank(rowMeans(fx[, paste0(c("Pc", "Pe", "Hc", "He"), ".mbar")]), ties.method = "first"), 3, labels = c("low", "mid", "high"))
  do.call(rbind, lapply(c("cis", "trans"), function(md) {
    d <- function(l) if (md == "cis") l$Hc - l$He else (l$Pc - l$Pe) - (l$Hc - l$He)
    data.frame(gene = rownames(fx), arm = arm, scale = scale, contrast = md, dlog2mu = d(lmu), dphi_cr = d(ph$cr), dphi_mom = d(ph$mom),
               diff = d(ph$cr) - d(ph$mom), tercile = terc, row.names = NULL)
  }))
}

## linear_excess_gene: L6 for one gene in one group, a test for a variance term linear in the mean that the NB lacks. Under Var(Y_i) = (1 + a) M_i + phi M_i^2
## with M_i = O_i mu and mu fitted as sum(y) / sum(O), E[(y_i - M_i)^2] = (1 + a) A_i + phi B_i with A_i = M_i (1 - p_i), B_i = M_i^2 (1 - 2 p_i) + p_i^2 sum M^2
## and p_i = O_i / sum O (Appendix C). So z_i = (y_i - M_i)^2 - A_i has expectation a A_i + phi B_i, and a and phi follow from a regression of z on A and B
## without intercept, identified by the spread of the offsets. Weights 1 / [M_i (1 + phi0 M_i)]^2 with phi0 the Cox-Reid fit (0 when that fit fails); SEs by
## the sandwich (HC0).
## An NB gene has a = 0; a > 0 gives the NB fit phi-hat of about phi + a / M, a dispersion that falls with the mean. beta (named by gene) replaces the
## offsets by O^beta, the gene's own depth scaling (depth_slope_gene()). Returns a, its SE, phi_lin, mbar.
linear_excess_gene <- function(g, mat, expo, beta = NULL) {
  y <- as.numeric(mat[g, ]); if (!is.null(beta)) expo <- expo^beta[[g]]; mu <- sum(y) / sum(expo)
  if (!(mu > 0)) return(c(a = NA, a_se = NA, phi_lin = NA, mbar = NA))
  M <- mu * expo; p <- expo / sum(expo); A <- M * (1 - p); B <- M^2 * (1 - 2 * p) + p^2 * sum(M^2)
  phi0 <- fit_dispersion(y, expo)[["disp"]]; if (!is.finite(phi0)) phi0 <- 0
  w <- 1 / (M * (1 + phi0 * M))^2; z <- (y - M)^2 - A
  X <- cbind(A, B); XtWX <- crossprod(X * w, X); bhat <- solve(XtWX, crossprod(X * w, z)); r <- as.vector(z - X %*% bhat)
  V <- solve(XtWX) %*% crossprod(X * (w * r)) %*% solve(XtWX)
  c(a = bhat[1], a_se = sqrt(V[1, 1]), phi_lin = bhat[2], mbar = mu * mean(expo))
}

## leak_regression: the leak test for one contrast. y = Delta log2 phi (Cox-Reid) - Delta log2 phi (moment) regressed across genes on x = Delta log2 mu.
## Returns the OLS slope with its SE, a 95% interval from B gene-resampling draws (indices drawn first), the Spearman correlation, the slopes of each
## estimator's own Delta log2 phi on x, and the number of genes.
leak_regression <- function(x, y, y_cr, y_mom, B = 1000, seed = 1) {
  ok <- is.finite(x) & is.finite(y); x <- x[ok]; y <- y[ok]; y_cr <- y_cr[ok]; y_mom <- y_mom[ok]; n <- length(x)
  if (n < 10) return(data.frame(genes = n, slope = NA, slope_se = NA, boot_lo = NA, boot_hi = NA, spearman = NA, slope_cr = NA, slope_mom = NA))
  f <- summary(lm(y ~ x))$coefficients
  idx <- with_local_seed(seed, lapply(seq_len(B), function(b) sample.int(n, n, TRUE)))
  bs <- vapply(idx, function(i) unname(coef(lm(y[i] ~ x[i]))[2]), numeric(1))
  data.frame(genes = n, slope = f[2, 1], slope_se = f[2, 2], boot_lo = unname(quantile(bs, 0.025)), boot_hi = unname(quantile(bs, 0.975)),
             spearman = cor(x, y, method = "spearman"), slope_cr = unname(coef(lm(y_cr ~ x))[2]), slope_mom = unname(coef(lm(y_mom ~ x))[2]))
}

## factor_moment_table: A11, the second and third moments of each gene's expression factor in one group, from factorial moments. For Y_i ~ Poisson(M_i a_i)
## with M_i = O_i mu-hat, E[Y(Y - 1)] = M^2 E[a^2] and E[Y(Y - 1)(Y - 2)] = M^3 E[a^3], so the ratios of sums m2 = sum y(y - 1) / sum M^2 and
## m3 = sum y(y - 1)(y - 2) / sum M^3 estimate E[a^2] and E[a^3] without any Poisson noise. phi_fm = m2 - 1 is the factor variance, k3 = m3 - 3 m2 + 2 its
## third central moment, and excess = k3 - 2 phi_fm^2 its departure from a gamma factor of the same variance, the quantity that sets the covariance of
## the mean and dispersion errors on shared cells (mu (E[(a - 1)^3] - 2 phi^2) / N). cols resamples cells (a bootstrap draw); genes are processed in blocks.
factor_moment_table <- function(mat, expo, genes = rownames(mat), cols = seq_along(expo), block = 500) {
  e <- expo[cols]; out <- vector("list", 0)
  for (rows in split(genes, ceiling(seq_along(genes) / block))) {
    y <- as.matrix(mat[rows, cols, drop = FALSE]); mu <- rowSums(y) / sum(e)
    m2 <- rowSums(y * (y - 1)) / (mu^2 * sum(e^2)); m3 <- rowSums(y * (y - 1) * (y - 2)) / (mu^3 * sum(e^3))
    phi <- m2 - 1; k3 <- m3 - 3 * m2 + 2
    out[[length(out) + 1]] <- data.frame(gene = rows, mbar = mu * mean(e), phi_fm = phi, k3 = k3, k3_gamma = 2 * phi^2, excess = k3 - 2 * phi^2, row.names = NULL)
  }
  do.call(rbind, out)
}

## factor_excess_test: A11 test of one gene in one group against a gamma factor. The gene's counts are simulated B times as NB on the same offsets with its
## fitted mean and factorial-moment dispersion (a gamma factor of the same variance), and the excess E[(a - 1)^3] - 2 phi^2 is re-estimated in each draw
## (factor_moment_table()), so the null carries the estimator's own finite-sample bias and skew. Returns the observed excess, the mean of the null excess,
## the observed and null ratios k3 / (2 phi^2), the standardized deviation z = (excess - null mean) / null SD, and the two-sided add-one p-value.
factor_excess_test <- function(g, mat, expo, B) {
  obs <- factor_moment_table(mat, expo, genes = g)
  if (!is.finite(obs$excess) || obs$phi_fm <= 0) return(c(excess = NA, null_excess = NA, ratio = NA, null_ratio = NA, z = NA, p = NA))
  M <- obs$mbar / mean(expo) * expo
  sim <- matrix(rnbinom(B * length(expo), mu = rep(M, each = B), size = 1 / obs$phi_fm), B); rownames(sim) <- paste0("s", seq_len(B))
  nul <- factor_moment_table(sim, expo)
  c(excess = obs$excess, null_excess = mean(nul$excess, na.rm = TRUE), ratio = obs$k3 / obs$k3_gamma, null_ratio = mean(nul$k3 / nul$k3_gamma, na.rm = TRUE),
    z = (obs$excess - mean(nul$excess, na.rm = TRUE)) / sd(nul$excess, na.rm = TRUE),
    p = { d <- nul$excess - mean(nul$excess, na.rm = TRUE); d <- d[!is.na(d)]; (1 + sum(abs(d) >= abs(obs$excess - mean(nul$excess, na.rm = TRUE)))) / (1 + length(d)) })
}

## top_cell_tally: L7, for every cell of one group the number of genes for which it is among the top frac of cells, ranked by the upper-tail probability
## P(Y >= y) of its count under the gene's fitted NB (mean mu O_i, dispersion phi; Poisson when phi = 0). The tail probability puts cells of every depth on
## one scale, so under the model each cell is top for about frac x genes whatever its library; a cell top for many more genes carries counts that are
## extreme across the transcriptome. mu and phi are named by gene. Genes are processed in blocks.
top_cell_tally <- function(mat, expo, genes, frac, mu, phi, block = 200) {
  k <- max(1, ceiling(frac * length(expo))); tally <- integer(length(expo))
  for (rows in split(genes, ceiling(seq_along(genes) / block))) {
    y <- as.matrix(mat[rows, , drop = FALSE]); M <- outer(mu[rows], expo); ph <- phi[rows]
    lp <- matrix(NA_real_, nrow(y), ncol(y))
    for (j in seq_along(rows)) lp[j, ] <- if (is.finite(ph[j]) && ph[j] > 0) pnbinom(y[j, ] - 1, size = 1 / ph[j], mu = M[j, ], lower.tail = FALSE, log.p = TRUE) else ppois(y[j, ] - 1, M[j, ], lower.tail = FALSE, log.p = TRUE)
    top <- apply(lp, 1, function(v) order(v)[seq_len(k)])
    tally <- tally + tabulate(as.vector(top), nbins = length(expo))
  }
  tally
}

## depth_slope_gene: L8, how one gene's counts scale with cell depth in one group: the slope beta of log E[y] = alpha + beta log O (quasi-Poisson fit). The
## library-size offset assumes beta = 1, every gene a fixed share of the library; beta < 1 or > 1 means the gene's share falls or rises with depth, so the
## offset leaves a depth-dependent misfit in the counts that the NB reads as extra variance. Returns beta, its SE and the mean count per cell.
depth_slope_gene <- function(g, mat, expo) {
  y <- as.numeric(mat[g, ]); lo <- log(expo)
  if (sum(y) == 0) return(c(beta = NA, beta_se = NA, mbar = 0))
  f <- tryCatch(suppressWarnings(glm.fit(cbind(1, lo), y, family = quasipoisson())), error = function(e) NULL)
  if (is.null(f) || !f$converged) return(c(beta = NA, beta_se = NA, mbar = mean(y)))
  disp <- sum(f$weights * f$residuals^2) / f$df.residual
  V <- tryCatch(solve(crossprod(cbind(1, lo) * sqrt(f$weights))) * disp, error = function(e) NULL)
  c(beta = unname(f$coefficients[2]), beta_se = if (is.null(V)) NA else sqrt(V[2, 2]), mbar = mean(y))
}

## ============================================================
## Data check helpers (checks_data.R)
## ============================================================

## data_boot_gene: B bootstrap replicates of one gene's fits in every contrast dataset, from pre-drawn indices (make_draws()). Each replicate refits mu and
## phi with the pipeline estimator on the offsets of its resampled cells, as boot_contrasts_one() does. Returns a B x (2 x datasets) matrix of mu and phi.
data_boot_gene <- function(g, mats, expos, draws, groups = .CONTRAST.GROUPS) {
  out <- matrix(NA_real_, length(draws), 2 * length(groups), dimnames = list(NULL, c(paste0("mu.", groups), paste0("phi.", groups))))
  for (b in seq_along(draws)) {
    d <- draws[[b]]
    for (k in groups) {
      ix <- d[[.DRAW.KEY[[k]]]]
      f <- fit_dispersion(mats[[k]][g, ix], expos[[k]][ix], "NB")
      out[b, paste0("mu.", k)] <- f[["mu"]]; out[b, paste0("phi.", k)] <- f[["disp"]]
    }
  }
  out
}

## boot_gene_stats: the summaries of one gene's bootstrap replicates (data_boot_gene()) that A4, A6, C7 and D8 read. Per dataset of datasets: cor(mu, phi) on the raw
## scale (a zero phi included) and on the log2 scale (finite only), cor(log2 beta, log2 alpha) and cor(log2 kappa, log2 mu) with beta = mu phi,
## alpha = 1 / phi and kappa = alpha / beta, and the SE ratios SE(log2 kappa) / SE(log2 alpha) and SE(log phi) / SE(log mu) (SDs of finite log values).
## Per reported mode (from the contrast datasets, groups): cor(Delta mu, Delta phi) of the mean contrast (mean partition) with the dispersion contrast of its noise source and of its kinetic
## balance source and of its burst size source (each from one partition's cells), and the SE of the log2 dispersion contrast (finite replicates). The allele
## means are per-genome rates, so the contrasts take them as fitted.
boot_gene_stats <- function(D, groups = .CONTRAST.GROUPS, datasets = groups) {
  cf <- function(a, b) { ok <- is.finite(a) & is.finite(b); if (sum(ok) > 3 && sd(a[ok]) > 0 && sd(b[ok]) > 0) cor(a[ok], b[ok]) else NA_real_ }
  sdf <- function(a) { a <- a[is.finite(a)]; if (length(a) > 3) sd(a) else NA_real_ }
  out <- list()
  for (k in datasets) {
    mu <- D[, paste0("mu.", k)]; ph <- D[, paste0("phi.", k)]; lm_ <- log2(mu); lp <- ifelse(ph > 0, log2(ph), NA_real_)
    out[[paste0("cor_mu_phi_raw.", k)]] <- cf(mu, ph); out[[paste0("cor_mu_phi_log2.", k)]] <- cf(lm_, lp)
    out[[paste0("cor_beta_alpha.", k)]] <- cf(lm_ + lp, -lp); out[[paste0("cor_kappa_mu.", k)]] <- cf(-lm_ - 2 * lp, lm_)
    out[[paste0("se_ratio_kappa_alpha.", k)]] <- sdf(-lm_ - 2 * lp) / sdf(-lp); out[[paste0("se_ratio_logphi_logmu.", k)]] <- sdf(lp) / sdf(lm_)
  }
  mc <- lapply(seq_len(nrow(D)), function(b) .mode_contrasts(as.list(D[b, paste0("mu.", groups)]) |> setNames(groups), as.list(D[b, paste0("phi.", groups)]) |> setNames(groups)))
  arr <- function(md, col) vapply(mc, function(m) m[md, col], numeric(1))
  for (md in .OUT_MODES) {
    dm <- arr(md, "mean")
    out[[paste0("cor_dmu_dphi_noise.", md)]] <- cf(dm, arr(.DISP_SOURCE[[md]], "disp"))
    out[[paste0("cor_dmu_dphi_kbal.", md)]] <- cf(arr(.KBAL_SOURCE[[md]], "mean"), arr(.KBAL_SOURCE[[md]], "disp"))
    out[[paste0("cor_dmu_dphi_bsize.", md)]] <- cf(arr(.BSIZE_SOURCE[[md]], "mean"), arr(.BSIZE_SOURCE[[md]], "disp"))
    out[[paste0("se_disp.", md)]] <- sdf(arr(.DISP_SOURCE[[md]], "disp"))
  }
  out$cor_mu_Hc_phi_He_kbal <- cf(D[, "mu.HYC.SC.K"], D[, "phi.HYC.SE.K"]); out$cor_mu_He_phi_Hc_kbal <- cf(D[, "mu.HYC.SE.K"], D[, "phi.HYC.SC.K"])
  out$cor_mu_Hc_phi_He_bsize <- cf(D[, "mu.HYC.SC.Z"], D[, "phi.HYC.SE.Z"]); out$cor_mu_He_phi_Hc_bsize <- cf(D[, "mu.HYC.SE.Z"], D[, "phi.HYC.SC.Z"])
  unlist(out)
}

## tercile_phi_gene: A7 data arm for one gene in one group: phi fitted within each depth tercile of the cells, with the depth offset and with a constant
## offset. With an adequate offset the fit with offsets is flat across terciles; the constant-offset fit absorbs the depth variation within a tercile.
tercile_phi_gene <- function(g, mat, expo, terc) {
  y <- as.numeric(mat[g, ])
  c(vapply(1:3, function(t) fit_dispersion(y[terc == t], expo[terc == t])[["disp"]], numeric(1)),
    vapply(1:3, function(t) fit_dispersion(y[terc == t], rep(1, sum(terc == t)))[["disp"]], numeric(1)))
}

## subsample_cis_var_gene: C2 for one gene: for each subsample of hybrid cells (a list of index vectors, one per fraction), the bootstrap variance of the cis
## log2 contrasts of the mean and of phi (both alleles refitted on the same resampled cells, each on its own library offset expos$HYB.SC or expos$HYB.SE;
## boot holds B resample vectors per subsample). The hybrid part of the trans contrast is the same allele
## ratio on the trans cells, so its variance follows the same 1 / n law.
subsample_cis_var_gene <- function(g, yc, ye, expos, subs, boot) {
  t(vapply(seq_along(subs), function(j) {
    v <- t(vapply(boot[[j]], function(ix) { ii <- subs[[j]][ix]
      fc <- fit_dispersion(yc[g, ii], expos$HYB.SC[ii]); fe <- fit_dispersion(ye[g, ii], expos$HYB.SE[ii])
      c(mean = log2(fc[["mu"]] / fe[["mu"]]), disp = if (fc[["disp"]] > 0 && fe[["disp"]] > 0) log2(fc[["disp"]] / fe[["disp"]]) else NA_real_) }, c(mean = 0, disp = 0)))
    c(n = length(subs[[j]]), var_mean = var(v[is.finite(v[, "mean"]), "mean"]), var_disp = var(v[is.finite(v[, "disp"]), "disp"]))
  }, c(n = 0, var_mean = 0, var_disp = 0)))
}

## split_mean_calls: C6, one random partition of the hybrid cells at partition fraction chi within depth deciles: the cis and trans log2 mean contrasts of every gene
## (allele means of each subset on their own library offsets expo_c and expo_e, per-genome rates) and their calls |estimate / se| > 1.96 with the observed
## bootstrap SEs of BOOT.CONTRASTS (a Wald approximation of the sign tests, enough to read call stability). Returns a genes x 2 logical matrix of calls.
split_mean_calls <- function(s, genes, yc, ye, expo_c, expo_e, depth, chi, mu_pc, mu_pe, se_cis, se_trans, streams) with_stream(streams[[s]], {
  dec <- cut(rank(depth, ties.method = "first"), 10, labels = FALSE)
  cc <- unlist(lapply(split(seq_along(depth), dec), function(ix) ix[sample.int(length(ix), round(chi * length(ix)))])); tt <- setdiff(seq_along(depth), cc)
  m <- function(y, ix, e) rowSums(y[genes, ix, drop = FALSE]) / sum(e[ix])
  cis <- log2(m(yc, cc, expo_c) / m(ye, cc, expo_e)); trans <- log2(mu_pc / mu_pe) - log2(m(yc, tt, expo_c) / m(ye, tt, expo_e))
  cbind(cis = abs(cis / se_cis) > 1.96, trans = abs(trans / se_trans) > 1.96)
})

## col_quartiles: the 25%, 50% and 75% quantiles across genes (rows) of the selected columns of a statistics matrix, one row per column.
col_quartiles <- function(M, cols) t(apply(M[, cols, drop = FALSE], 2, quantile, c(0.25, 0.5, 0.75), na.rm = TRUE))

## ============================================================
## Text audit helpers (checks_text.R)
## ============================================================

## crossref_record: the Crossref metadata of one DOI (https://api.crossref.org/works/<doi>): title, author family names, container title, volume, first page
## or article number, and year (print, else online, else issued). retrieved is FALSE with the error message when the record cannot be read.
crossref_record <- function(doi) {
  x <- tryCatch(jsonlite::fromJSON(paste0("https://api.crossref.org/works/", utils::URLencode(doi, reserved = FALSE)))$message, error = function(e) conditionMessage(e))
  if (is.character(x)) return(data.frame(doi = doi, retrieved = FALSE, error = x, title = NA, authors = NA, journal = NA, volume = NA, page = NA, year = NA))
  yr <- c(x$`published-print`$`date-parts`[1], x$`published-online`$`date-parts`[1], x$issued$`date-parts`[1])
  data.frame(doi = doi, retrieved = TRUE, error = "", title = paste(x$title, collapse = " "), authors = paste(x$author$family, collapse = ", "),
             journal = paste(x$`container-title`, collapse = " "), volume = if (is.null(x$volume)) NA else x$volume,
             page = if (!is.null(x$page)) sub("-.*", "", x$page) else if (!is.null(x$`article-number`)) x$`article-number` else NA,
             year = if (length(yr) && length(yr[[1]])) yr[[1]][1] else NA)
}

## reference_match: compares one parsed citation (a row with authors, year, title, journal, volume, page) with its Crossref record: year, volume and first
## page equal, every cited family name among the record's authors, and the share of the cited title's words found in the record's title.
reference_match <- function(cit, rec) {
  words <- function(x) unique(strsplit(gsub("[^a-z0-9 ]", " ", tolower(x)), " +")[[1]])
  fam <- trimws(sub(" [A-Z]+$", "", trimws(strsplit(sub(" et al\\.?", "", cit$authors), ",")[[1]])))
  tw <- setdiff(words(cit$title), ""); rw <- words(rec$title)
  data.frame(doi = cit$doi, retrieved = rec$retrieved, year_ok = isTRUE(as.character(cit$year) == as.character(rec$year)),
             volume_ok = isTRUE(as.character(cit$volume) == as.character(rec$volume)) || is.na(cit$volume),
             page_ok = isTRUE(sub("^e", "", tolower(cit$page)) == sub("^e", "", tolower(rec$page))) || is.na(cit$page),
             authors_ok = all(vapply(fam, function(f) grepl(f, rec$authors, fixed = TRUE), logical(1))),
             title_word_share = if (length(tw)) mean(tw %in% rw) else NA_real_, record_title = rec$title, record_journal = rec$journal, record_year = rec$year,
             record_volume = rec$volume, record_page = rec$page, record_authors = rec$authors, error = rec$error)
}

## ============================================================
## State-conditioned dispersion (state_conditioned.R)
## ============================================================

## state_cr_glm: the NB dispersion of counts y with log E[y] = off + X b, phi the maximizer over log(phi) of the Cox-Reid adjusted profile likelihood
## sum NB loglik(y; m(b_phi), phi) - 1/2 log det(X' W X), W = m / (1 + phi m), with b_phi from IRLS at each phi (warm-started from the previous phi). With X a
## single column of ones this is the pipeline's Cox-Reid fit, except that the mean is the NB maximum likelihood value instead of the ratio sum(y) /
## sum(exp(off)); state_conditioned.R fits both models with this function so that the covariates are the only difference. phi = 0 (the Poisson limit)
## when the adjusted likelihood at 0 is at least its interior maximum. Returns phi, the adjusted log likelihood at phi and the coefficients.
state_cr_glm <- function(y, off, X, lrange = LOG.PHI.RANGE, maxit = 50, tol = 1e-8) {
  stopifnot(is.numeric(y), all(y >= 0), length(off) == length(y), is.matrix(X), nrow(X) == length(y))
  b <- c(log(sum(y) / sum(exp(off))), rep(0, ncol(X) - 1)); lfy <- lgamma(y + 1)
  irls <- function(phi) {
    for (it in seq_len(maxit)) {
      lp <- off + drop(X %*% b); m <- exp(lp); w <- m / (1 + phi * m)
      bn <- tryCatch(drop(solve(crossprod(X, w * X), crossprod(X, w * (lp - off + (y - m) / m)))), error = function(e) NULL)
      if (is.null(bn) || any(!is.finite(bn))) return(FALSE)
      done <- max(abs(bn - b)) < tol; b <<- bn
      if (done) break
    }
    TRUE
  }
  adj_ll <- function(phi) {
    if (!irls(phi)) return(-Inf)
    m <- exp(off + drop(X %*% b)); w <- m / (1 + phi * m)
    ll <- if (phi == 0) sum(y * log(m) - m - lfy) else { k <- 1 / phi; sum(lgamma(y + k) - lgamma(k) - lfy + k * log(k / (k + m)) + y * log(m / (k + m))) }
    ld <- determinant(crossprod(X, w * X), logarithm = TRUE)$modulus
    ll - 0.5 * as.numeric(ld)
  }
  if (sum(y) == 0) return(list(phi = NA_real_, adj_ll = NA_real_, coef = rep(NA_real_, ncol(X))))
  ll0 <- adj_ll(0); b0 <- b
  opt <- optimize(function(lp) adj_ll(exp(lp)), lrange, maximum = TRUE, tol = 1e-4)
  if (!is.finite(opt$objective) || ll0 >= opt$objective) { b <- b0; return(list(phi = 0, adj_ll = ll0, coef = b0)) }
  phi <- exp(opt$maximum); val <- adj_ll(phi)                 # refit at the maximum, so b belongs to it
  list(phi = phi, adj_ll = val, coef = b)
}

## state_gene: one gene in every group, its dispersion without and with the cell-state covariates. totals[[k]] is a cells x modules matrix of each module's
## summed counts per cell (in the hybrid cells both alleles together, so the state is the cell's and the two alleles share it); members[[s]] holds the
## genes of module s. The gene's own counts are left out of every module it belongs to, so its own variance never defines its state. Each covariate is
## log2((module counts + 0.5) / depth), standardized within the group, with depth the group's offset (zexpos, default expos; for the hybrid alleles the cell's
## whole hybrid depth, so both alleles of a cell share one score); a constant covariate is dropped. Both fits use the group's own offsets, as the pipeline
## does. Returns, per group, mu (ratio estimate), mbar, phi_pipe (fit_dispersion(), the
## pipeline fit), phi0 (state_cr_glm(), intercept only), phiZ (with the covariates), lr (twice the gain in adjusted log likelihood) and one coefficient
## per module (change in log mean per SD of the state score).
state_gene <- function(g, mats, expos, totals, members, zexpos = expos) {
  out <- c()
  for (k in names(mats)) {
    y <- as.numeric(mats[[k]][g, ]); e <- expos[[k]]
    own <- if (k %in% c("Hc", "He")) as.numeric(mats$Hc[g, ]) + as.numeric(mats$He[g, ]) else y
    Z <- vapply(names(members), function(s) log2(totals[[k]][, s] - (if (g %in% members[[s]]) own else 0) + 0.5) - log2(zexpos[[k]]), numeric(length(e)))
    Z <- scale(Z); keep <- apply(Z, 2, function(v) all(is.finite(v)))
    f0 <- state_cr_glm(y, log(e), matrix(1, length(y), 1))
    fz <- state_cr_glm(y, log(e), cbind(1, Z[, keep, drop = FALSE]))
    beta <- setNames(rep(NA_real_, length(members)), names(members)); beta[keep] <- fz$coef[-1]
    mu <- sum(y) / sum(e)
    out[paste(k, c("mu", "mbar", "phi_pipe", "phi0", "phiZ", "lr", paste0("beta_", names(members))), sep = ".")] <-
      c(mu, mu * mean(e), fit_dispersion(y, e, "NB")[["disp"]], f0$phi, fz$phi,
        2 * (fz$adj_ll - f0$adj_ll), beta)
  }
  out
}

## ============================================================
## Estimator mean squared error and rare states (estimator_mse.R M1 to M3; M4 run by analysis/doc_checks.R)
## ============================================================

## mse_cell: one cell of the estimator comparison, row i of grid (group, family, mu, phi). R datasets are simulated on the group's observed offsets
## (expos[[group]], the Section 2 depth factors), each count Poisson with mean O mu a and the expression factor a of mean one and variance phi drawn from the
## family (sim_pos_factor(): gamma gives NB counts, lognormal and bimodal factors depart from the NB in their third moment). Each dataset is fitted with the
## pipeline's Cox-Reid estimator (fit_dispersion(method = "NB")) and the Appendix C weighted method of moments (method = "weighted"), both truncated at zero as
## in the pipeline. The replicates are dealt into nbatch equal batches; in each batch the bias (mean estimate minus phi), the variance and the mean squared
## error of the estimates are computed, and the result is their mean over batches with its SE (SD over batches / sqrt(nbatch)). Relative versions divide the
## bias by phi and the variance and MSE by phi^2, so genes of different phi share one scale. Returns one row per estimator with the share of estimates at
## zero and the number of finite estimates.
mse_cell <- function(i, grid, expos, R, nbatch, streams) with_stream(streams[[i]], {
  g <- grid[i, ]; e <- expos[[as.character(g$group)]]; n <- length(e)
  stopifnot(is.numeric(R), R >= 2 * nbatch, nbatch >= 2, g$mu > 0, g$phi > 0)
  est <- vapply(seq_len(R), function(r) { y <- rpois(n, g$mu * e * sim_pos_factor(n, as.character(g$family), 1, g$phi))
    c(NB = fit_dispersion(y, e, "NB")[["disp"]], weighted = fit_dispersion(y, e, "weighted")[["disp"]]) }, numeric(2))
  b <- rep(seq_len(nbatch), length.out = R)
  do.call(rbind, lapply(rownames(est), function(m) {
    x <- est[m, ]; ok <- is.finite(x)
    st <- vapply(seq_len(nbatch), function(k) { z <- x[b == k & ok]; c(bias = mean(z) - g$phi, var = var(z), mse = mean((z - g$phi)^2)) }, numeric(3))
    av <- rowMeans(st); se <- apply(st, 1, sd) / sqrt(nbatch); sc <- c(bias = g$phi, var = g$phi^2, mse = g$phi^2)
    data.frame(g, estimator = m, n_cells = n, mbar = g$mu * mean(e), n_ok = sum(ok), zero = mean(x[ok] == 0),
               bias = av[["bias"]], bias_se = se[["bias"]], var = av[["var"]], var_se = se[["var"]], mse = av[["mse"]], mse_se = se[["mse"]],
               rel_bias = av[["bias"]] / sc[["bias"]], rel_bias_se = se[["bias"]] / sc[["bias"]], rel_var = av[["var"]] / sc[["var"]], rel_var_se = se[["var"]] / sc[["var"]],
               rel_mse = av[["mse"]] / sc[["mse"]], rel_mse_se = se[["mse"]] / sc[["mse"]], row.names = NULL)
  }))
})

## mse_contrast_cell: one cell of the contrast-level comparison (M2 of estimator_mse.R), row i of grid (family, mu, phi, design, effect). Each of R
## datasets simulates the two parents on their observed offsets (expos$Pc, expos$Pe) and the two alleles of every hybrid cell on one allele offset (expos$H,
## the Sc allele's library over D, so both alleles have the depth of an allele; no library split error is simulated),
## all with mean count O mu. The alleles of a cell share an extrinsic factor of variance ext_share x the smaller allele dispersion and carry private factors
## that bring each allele to its dispersion ((1 + phi) = (1 + s2d)(1 + v_q)); every factor has mean one and the family's shape (sim_pos_factor()). The design
## sets the true log2 dispersion ratios: "null" all equal; "cis" alleles and parents both differ by 2^effect (cis = total = effect, trans = 0); "trans" only
## the parents differ (trans = total = effect, cis = 0). The hybrid cells are split as in the pipeline into cis cells and trans cells (hyb_split, positions in
## expos$H). Each dataset is fitted with both estimators, truncated at zero, and the three log2 contrasts are formed: total = log2 phi_Pc - log2 phi_Pe,
## cis on the cis cells, trans = total - the allele ratio on the trans cells. A contrast is defined when every group it uses has phi > 0 (a zero gives
## +-Inf); the bias, variance and MSE against the true contrast are computed over the defined datasets, averaged over nbatch batches with their SE, and the
## share of defined datasets is returned with them. Returns one row per estimator and contrast.
mse_contrast_cell <- function(i, grid, expos, hyb_split, R, nbatch, ext_share, streams) with_stream(streams[[i]], {
  g <- grid[i, ]; r <- 2^g$effect; fam <- as.character(g$family)
  stopifnot(R >= 2 * nbatch, nbatch >= 2, g$mu > 0, g$phi > 0, ext_share >= 0, ext_share <= 1)
  phi <- switch(as.character(g$design), null = c(Pc = g$phi, Pe = g$phi, Hc = g$phi, He = g$phi), cis = c(Pc = g$phi, Pe = g$phi / r, Hc = g$phi, He = g$phi / r),
                trans = c(Pc = g$phi, Pe = g$phi / r, Hc = g$phi, He = g$phi))
  truth <- c(total = log2(phi[["Pc"]] / phi[["Pe"]]), cis = log2(phi[["Hc"]] / phi[["He"]]),
             trans = log2(phi[["Pc"]] / phi[["Pe"]]) - log2(phi[["Hc"]] / phi[["He"]]))
  eP1 <- expos$Pc; eP2 <- expos$Pe; eH <- expos$H; nH <- length(eH)
  e <- list(Pc = eP1, Pe = eP2, H = eH); all_ix <- list(Pc = seq_along(eP1), Pe = seq_along(eP2), c = hyb_split$c, t = hyb_split$t)
  s2d <- ext_share * min(phi[["Hc"]], phi[["He"]]); vq <- function(p) max((1 + p) / (1 + s2d) - 1, 0)
  ests <- c("NB", "weighted"); cons <- c("total", "cis", "trans")
  est <- vapply(seq_len(R), function(rep) {
    yPc <- rpois(length(eP1), g$mu * eP1 * sim_pos_factor(length(eP1), fam, 1, phi[["Pc"]]))
    yPe <- rpois(length(eP2), g$mu * eP2 * sim_pos_factor(length(eP2), fam, 1, phi[["Pe"]]))
    d <- sim_pos_factor(nH, fam, 1, s2d)
    yHc <- rpois(nH, g$mu * eH * d * sim_pos_factor(nH, fam, 1, vq(phi[["Hc"]])))
    yHe <- rpois(nH, g$mu * eH * d * sim_pos_factor(nH, fam, 1, vq(phi[["He"]])))
    y <- list(Pc = yPc, Pe = yPe, Hc = yHc, He = yHe)
    unlist(lapply(ests, function(m) six_contrasts(fit_six(y, e, all_ix, m)[, "phi"])))
  }, numeric(length(ests) * length(cons)))
  rownames(est) <- paste(rep(ests, each = length(cons)), cons, sep = ".")
  b <- rep(seq_len(nbatch), length.out = R)
  do.call(rbind, lapply(rownames(est), function(k) {
    x <- est[k, ]; ok <- is.finite(x); tr <- truth[[sub("^[^.]+\\.", "", k)]]
    st <- vapply(seq_len(nbatch), function(j) { z <- x[b == j & ok]; c(bias = mean(z) - tr, var = var(z), mse = mean((z - tr)^2)) }, numeric(3))
    av <- rowMeans(st, na.rm = TRUE); se <- apply(st, 1, sd, na.rm = TRUE) / sqrt(rowSums(is.finite(st)))   # batches with too few defined datasets drop out
    data.frame(g, estimator = sub("\\..*$", "", k), contrast = sub("^[^.]+\\.", "", k), truth = tr, defined = mean(ok),
               bias = av[["bias"]], bias_se = se[["bias"]], var = av[["var"]], var_se = se[["var"]], mse = av[["mse"]], mse_se = se[["mse"]], row.names = NULL)
  }))
})

## mse_rare_cell: one cell of M3 (estimator_mse.R), the type I error of the pipeline's dispersion test when a rare cell state occurs at the same frequency p in
## every group (row i of grid: mu, phi, p, J). Each of R datasets draws, per group, which cells are in the rare state (binomial with probability p per cell: the
## parents separately, and once per hybrid cell, so both alleles of a hybrid cell share it) and multiplies their expression factor by J; the bulk factor is
## gamma with dispersion phi (the hybrid alleles share an extrinsic part of variance ext_share x phi). All groups have the same mu, phi, p and J, so every
## true contrast is zero and any rejection is a false positive. The hybrid cells are split into cis and trans cells (hyb_split). For each estimator the
## observed log2 contrasts are total (Pc - Pe), cis (alleles of the cis cells) and trans (total minus the allele ratio of the trans cells; six_contrasts()).
## The test is the pipeline's bootstrap sign test (sign_boot_p()): B resamples of the parents and of the undivided hybrid cells (each copy keeping its cis or
## trans membership), every group refitted (fit_six()), a failed refit counting as zero and a zero as -Inf on the log2 scale. A contrast is tested, as in
## analysis.R, when every group it uses has an observed phi > 0. Returns, per estimator and contrast: the share of datasets tested, the rejection rate
## (p <= alpha, as P1) at 0.05 and 0.01 among them with binomial SEs, the ratio of the SD of the observed contrast over the tested datasets to their median
## bootstrap SD (above 1 means the bootstrap is too narrow), and the rejection rate among tested datasets whose rare-cell counts differ between the parents by
## at least two (rare_split).
mse_rare_cell <- function(i, grid, expos, hyb_split, R, B, ext_share, estimators, streams) with_stream(streams[[i]], {
  g <- grid[i, ]
  stopifnot(R >= 10, B >= 20, g$mu > 0, g$phi > 0, g$p >= 0, g$p < 1, g$J >= 1, all(estimators %in% c("NB", "weighted")))
  e1 <- expos$Pc; e2 <- expos$Pe; eH <- expos$H; n1 <- length(e1); n2 <- length(e2); nH <- length(eH); ic <- hyb_split$c; it <- hyb_split$t
  e <- list(Pc = e1, Pe = e2, H = eH); all_ix <- list(Pc = seq_len(n1), Pe = seq_len(n2), c = ic, t = it)
  s2d <- ext_share * g$phi; vq <- max((1 + g$phi) / (1 + s2d) - 1, 0)
  cons <- c("total", "cis", "trans")
  used <- list(total = c("Pc", "Pe"), cis = c("Hcc", "Hec"), trans = c("Pc", "Pe", "Hct", "Het"))
  res <- array(NA_real_, c(length(estimators), length(cons), R, 4), dimnames = list(estimators, cons, NULL, c("p", "obs", "boot_sd", "tested")))
  split2 <- logical(R)
  for (r in seq_len(R)) {
    k1 <- rbinom(n1, 1, g$p); k2 <- rbinom(n2, 1, g$p); kH <- rbinom(nH, 1, g$p); split2[r] <- abs(sum(k1) - sum(k2)) >= 2
    d <- sim_pos_factor(nH, "gamma", 1, s2d) * ifelse(kH == 1, g$J, 1)
    y <- list(Pc = rpois(n1, g$mu * e1 * sim_pos_factor(n1, "gamma", 1, g$phi) * ifelse(k1 == 1, g$J, 1)),
              Pe = rpois(n2, g$mu * e2 * sim_pos_factor(n2, "gamma", 1, g$phi) * ifelse(k2 == 1, g$J, 1)),
              Hc = rpois(nH, g$mu * eH * d * sim_pos_factor(nH, "gamma", 1, vq)), He = rpois(nH, g$mu * eH * d * sim_pos_factor(nH, "gamma", 1, vq)))
    draws <- lapply(seq_len(B), function(b) { h <- sample.int(nH, nH, replace = TRUE)
      list(Pc = sample.int(n1, n1, replace = TRUE), Pe = sample.int(n2, n2, replace = TRUE), c = h[h %in% ic], t = h[h %in% it]) })
    for (m in estimators) {
      fo <- fit_six(y, e, all_ix, m)[, "phi"]; obs <- six_contrasts(fo)
      fb <- vapply(draws, function(ix) fit_six(y, e, ix, m)[, "phi"], numeric(6)); fb[!is.finite(fb)] <- 0     # a failed refit counts as zero
      cb <- apply(fb, 2, six_contrasts)
      for (j in seq_along(cons)) {
        ok <- isTRUE(all(fo[used[[cons[j]]]] > 0))
        res[m, j, r, ] <- c(if (ok) sign_boot_p(cb[j, ], sign(obs[j])) else NA_real_, obs[j], sd(cb[j, is.finite(cb[j, ])]), ok)
      }
    }
  }
  do.call(rbind, lapply(estimators, function(m) do.call(rbind, lapply(cons, function(cn) {
    x <- res[m, cn, , ]; t <- x[, "tested"] == 1; pv <- x[t, "p"]; nt <- sum(t); r05 <- mean(pv <= 0.05); r01 <- mean(pv <= 0.01)
    ps <- x[t & split2, "p"]
    data.frame(g, estimator = m, contrast = cn, datasets = R, tested = mean(t), type1_05 = r05, type1_05_se = binom_se(r05, nt), type1_01 = r01, type1_01_se = binom_se(r01, nt),
               sd_ratio = sd(x[t, "obs"]) / median(x[t, "boot_sd"]), rare_split_share = mean(split2[t]), type1_05_rare_split = if (length(ps)) mean(ps <= 0.05) else NA_real_,
               type1_05_rare_split_se = if (length(ps)) binom_se(mean(ps <= 0.05), length(ps)) else NA_real_, row.names = NULL)
  }))))
})

## rare_cond_cell: one cell of M4, whether the state-conditioned layer (analysis.R Section 2.5) catches the false calls that a rare state makes (M3). Row
## i of grid gives mu, phi, the rare-state frequency p, its fold J and the scenario: "shared" (the state at frequency p in every group, as in M3) or
## "parents" (the state in the parents only, the two-culture case of the data). Each dataset draws the state per cell (once per hybrid cell), multiplies the
## gene's expression factor by J in state cells, and draws the cell's program-module count (the 20 markers) at 40 counts per unit offset, J_mod times higher in
## state cells, with a gamma noise of variance 0.3; the score is the log2 module count per unit offset centred at the tube's median (each parent separately),
## as state_scores() builds it. The gene's true contrasts are all zero. Every group is fitted without and with the score (fit_dispersion(z = )), on all cells
## and on B resamples (parents and undivided hybrid cells, cis or trans membership kept). The unconditioned log2 dispersion contrasts (total, cis, trans) are
## tested with the bootstrap sign test (a failed refit counting as zero, no test where an observed fit is zero, rejection at p <= 0.05), as the pipeline
## does; a significant call is flagged when the conditioned 95% percentile interval contains zero and the interval of the paired change excludes zero. Returns, per contrast: the share tested, the type I error at 0.05, the share of
## false calls flagged, the type I error after flagged calls are set aside, the coverage of zero by the conditioned interval, and the share of all datasets
## flagged (the false-flag rate when p = 0).
rare_cond_cell <- function(i, grid, expos, hyb_split, R, B, ext_share = 0.5, J_mod = 20, streams) with_stream(streams[[i]], {
  g <- grid[i, ]
  stopifnot(R >= 10, B >= 20, g$mu > 0, g$phi > 0, g$p >= 0, g$p < 1, g$J >= 1, g$scenario %in% c("shared", "parents"))
  e1 <- expos$Pc; e2 <- expos$Pe; eH <- expos$H; n1 <- length(e1); n2 <- length(e2); nH <- length(eH); ic <- hyb_split$c; it <- hyb_split$t
  e <- list(Pc = e1, Pe = e2, H = eH)
  s2d <- ext_share * g$phi; vq <- max((1 + g$phi) / (1 + s2d) - 1, 0)
  cons <- c("total", "cis", "trans")
  score <- function(k, e) { L <- log2(rpois(length(e), 40 * e * ifelse(k == 1, J_mod, 1) * sim_pos_factor(length(e), "gamma", 1, 0.3)) + 0.5) - log2(e); L - median(L) }
  used <- list(total = c("Pc", "Pe"), cis = c("Hcc", "Hec"), trans = c("Pc", "Pe", "Hct", "Het"))
  res <- array(NA_real_, c(length(cons), R, 4), dimnames = list(cons, NULL, c("p", "tested", "flag", "cover")))
  for (r in seq_len(R)) {
    k1 <- rbinom(n1, 1, g$p); k2 <- rbinom(n2, 1, g$p); kH <- if (g$scenario == "shared") rbinom(nH, 1, g$p) else integer(nH)
    d <- sim_pos_factor(nH, "gamma", 1, s2d) * ifelse(kH == 1, g$J, 1)
    y <- list(Pc = rpois(n1, g$mu * e1 * sim_pos_factor(n1, "gamma", 1, g$phi) * ifelse(k1 == 1, g$J, 1)),
              Pe = rpois(n2, g$mu * e2 * sim_pos_factor(n2, "gamma", 1, g$phi) * ifelse(k2 == 1, g$J, 1)),
              Hc = rpois(nH, g$mu * eH * d * sim_pos_factor(nH, "gamma", 1, vq)), He = rpois(nH, g$mu * eH * d * sim_pos_factor(nH, "gamma", 1, vq)))
    z <- list(Pc = score(k1, e1), Pe = score(k2, e2), H = score(kH, 2 * eH))
    draws <- lapply(seq_len(B), function(b) { h <- sample.int(nH, nH, replace = TRUE)
      list(Pc = sample.int(n1, n1, replace = TRUE), Pe = sample.int(n2, n2, replace = TRUE), c = h[h %in% ic], t = h[h %in% it]) })
    all_ix <- list(Pc = seq_len(n1), Pe = seq_len(n2), c = ic, t = it)
    fu <- fit_six(y, e, all_ix)[, "phi"]; ou <- six_contrasts(fu); oc <- six_contrasts(fit_six(y, e, all_ix, z = z)[, "phi"])
    bu <- vapply(draws, function(ix) fit_six(y, e, ix)[, "phi"], numeric(6)); bc <- vapply(draws, function(ix) fit_six(y, e, ix, z = z)[, "phi"], numeric(6))
    bu[!is.finite(bu)] <- 0; bc[!is.finite(bc)] <- 0                                     # a failed refit counts as zero
    cu <- apply(bu, 2, six_contrasts); cc <- apply(bc, 2, six_contrasts)
    for (j in seq_along(cons)) {
      ok <- isTRUE(all(fu[used[[cons[j]]]] > 0))
      pv <- if (ok) sign_boot_p(cu[j, ], sign(ou[j])) else NA_real_
      ci <- quantile(cc[j, ], c(0.025, 0.975), type = 1, na.rm = TRUE, names = FALSE)
      di <- quantile(cu[j, ] - cc[j, ], c(0.025, 0.975), type = 1, na.rm = TRUE, names = FALSE)
      cover <- isTRUE(ci[1] <= 0 && ci[2] >= 0)
      res[j, r, ] <- c(pv, ok, isTRUE(ok && pv <= 0.05 && cover && (di[1] > 0 || di[2] < 0)), cover)
    }
  }
  do.call(rbind, lapply(cons, function(cn) {
    x <- res[cn, , ]; t <- x[, "tested"] == 1; rej <- t & x[, "p"] <= 0.05; nt <- sum(t)
    data.frame(g, contrast = cn, datasets = R, tested = mean(t), type1_05 = mean(x[t, "p"] <= 0.05), type1_05_se = binom_se(mean(x[t, "p"] <= 0.05), nt),
               flagged_of_false_calls = if (sum(rej)) mean(x[rej, "flag"] == 1) else NA_real_,
               type1_05_unflagged = mean(rej[t] & x[t, "flag"] == 0), cond_cover0 = mean(x[, "cover"] == 1), flag_rate = mean(x[, "flag"] == 1), row.names = NULL)
  }))
})

## ============================================================
## State groups (analysis/checks/state_groups.R)
## ============================================================

## state_assign: one label per cell on each of three state axes, from the cell's module z-scores (one column per module, named by level). Metabolism:
## derepressed when the derepression score exceeds thr, otherwise respiratory when the respiration score exceeds thr, otherwise fermentative, the
## default of glucose-grown cells; derepression is checked first because derepressed cells also raise respiration. Cell cycle: the phase with the
## highest score, since every cell is at some phase. Stress: stressed when the stress score exceeds thr.
state_assign <- function(z, thr, cycle_levels) {
  stopifnot(is.matrix(z), is.numeric(thr), length(thr) == 1, is.finite(thr), all(c("Derepressed", "Respiratory", "Stressed", cycle_levels) %in% colnames(z)))
  data.frame(metabolism = factor(ifelse(z[, "Derepressed"] > thr, "Derepressed", ifelse(z[, "Respiratory"] > thr, "Respiratory", "Fermentative")),
                                 levels = c("Fermentative", "Respiratory", "Derepressed")),
             cycle      = factor(cycle_levels[max.col(z[, cycle_levels, drop = FALSE], ties.method = "first")], levels = cycle_levels),
             stress     = factor(ifelse(z[, "Stressed"] > thr, "Stressed", "Unstressed"), levels = c("Unstressed", "Stressed")),
             row.names  = rownames(z))
}

## ============================================================
## Midparent design shift and the shared shift curve (mid_shift_check.R MID1, dom_shift_bins_ckpt1.R MID5, dom_shift_fit_ckpt1.R MID6)
## ============================================================

## median_se: the large-sample standard error of the median of x, 1.2533 MAD / sqrt(n) (exact for normal data, the MAD being scaled to the SD).
median_se <- function(x) 1.2533 * mad(x) / sqrt(length(x))

## shift_curve_fit: one candidate curve for the hybrid noise shift, fitted to a data frame of genes with columns x (log2 mu_H) and d (the dominance contrast of
## log2 phi): "line" and "quadratic" by least squares; "robust line" and "robust quadratic" by bisquare M-estimation (MASS::rlm), which gives far-off genes
## little weight (the robust line is the pipeline's shift, dom_shift_curve());
## "exp decay" d = a + b exp(-c x) by nls; "loess <span>" and "robust loess <span>" (family symmetric); "gam" a penalized regression spline (mgcv, basis
## dimension 10) whose smoothness REML chooses from the data. Returns the fit, or NULL when it does not converge (MID6).
shift_curve_fit <- function(curve, dd) {
  stopifnot(is.data.frame(dd), all(c("x", "d") %in% names(dd)), nrow(dd) >= 20)
  if (startsWith(curve, "loess") || startsWith(curve, "robust loess"))
    return(loess(d ~ x, dd, span = as.numeric(sub(".* ", "", curve)), degree = 2, family = if (startsWith(curve, "robust")) "symmetric" else "gaussian"))
  switch(curve,
    line = lm(d ~ x, dd), quadratic = lm(d ~ x + I(x^2), dd), `robust line` = MASS::rlm(d ~ x, dd, psi = MASS::psi.bisquare, maxit = 100),
    `robust quadratic` = MASS::rlm(d ~ x + I(x^2), dd, psi = MASS::psi.bisquare, maxit = 100),
    `exp decay` = tryCatch(nls(d ~ a + b * exp(-c * x), dd, start = list(a = min(dd$d), b = diff(range(quantile(dd$d, c(0.1, 0.9)))), c = 0.3)), error = function(e) NULL),
    gam = mgcv::gam(d ~ s(x, k = 10), data = dd, method = "REML"),
    stop("unknown curve ", curve))
}

## shift_curve_df: the effective number of parameters of a fitted shift curve: the coefficients of lm, rlm and nls, the equivalent number of parameters of a
## loess, the summed effective degrees of freedom of a gam.
shift_curve_df <- function(fit) if (inherits(fit, "loess")) fit$enp else if (inherits(fit, "gam")) sum(fit$edf) else length(coef(fit))

## shift_curve_predict: a fitted shift curve (lm, rlm, nls, loess or gam of d on x) evaluated at x, with x held within the range r of the genes it was fitted to, so the
## curve keeps its end values beyond them rather than extrapolating (MID6).
shift_curve_predict <- function(fit, x, r) {
  stopifnot(is.numeric(x), length(r) == 2, r[1] <= r[2])
  as.numeric(predict(fit, newdata = data.frame(x = pmin(pmax(x, r[1]), r[2]))))
}

## mid_shift_gene: one gene's log2 midparent contrasts d (the per-genome hybrid against the mean of the two parents; .mode_contrasts(), mode "mid") of the
## mean and of the dispersion in every cell-bootstrap replicate. draws holds the pre-drawn index sets (Pc, Pe, H: parental cells and undivided hybrid cells),
## drawn once for all genes so the median over genes can be taken replicate by replicate. Each replicate refits the four groups with the pipeline's NB
## estimator, the hybrid alleles on their own library offsets; the allele fits
## of all hybrid cells take the place of the trans cells of the mid contrast. A failed refit counts as a zero dispersion. Returns a B x 2 matrix (mean, disp);
## a zero dispersion gives +-Inf in disp, an undefined value NA.
mid_shift_gene <- function(g, mats, expos, draws) {
  t(vapply(draws, function(d) {
    ix <- list(MIX.SC = d$Pc, MIX.SE = d$Pe, HYB.SC = d$H, HYB.SE = d$H)
    f <- lapply(setNames(names(ix), names(ix)), function(k) .fit_one(mats[[k]][g, ix[[k]]], expos[[k]][ix[[k]]]))
    mu <- lapply(f, function(x) unname(x[["mu"]])); ph <- lapply(f, function(x) { v <- unname(x[["disp"]]); if (is.finite(v)) v else 0 })
    names(mu) <- names(ph) <- c("MIX.SC", "MIX.SE", "HYT.SC", "HYT.SE")
    .mode_contrasts(mu, ph, modes = "mid")["mid", c("mean", "disp")]
  }, numeric(2)))
}

## ============================================================
## Dominance bias run by analysis/doc_checks.R (DOM1)
## ============================================================

## dominance_bias_cell: one cell of DOM1, the bias of the dominance contrasts (mid, par_sc, par_se) and of the full-cell total, cis and trans contrasts when
## the hybrid truly differs from its parents. Row i of grid gives the parental mean count per cell (mean), the dispersion (phi), the expression-factor
## family and omega. Each of G genes draws its parental per-genome rates (the Sc rate at mean / mean offset times a lognormal spread of SD 0.3, the Se rate
## 2^N(0, 0.7) times that) and dispersions (phi times the spread, Se 2^N(0, 0.5) times it), and its hybrid alleles depart from their parents by 2^N(0, 0.5)
## in rate and in dispersion, so every dominance contrast has a known nonzero truth. The cells are one sim_design() of the observed design; every group is
## fitted with the pipeline's NB estimator on all of its cells, the alleles on their own library offsets, and the contrasts
## (total, cis, trans, mid, par_sc, par_se, inh_c, inh_e) are built by .mode_contrasts() from the fits and from the true values, the all-cell allele fits
## standing in for both the cis and the trans cells. Returns, per
## quantity (mean, disp, bsize, kbal) and contrast, the mean of estimate - truth over genes with its SE, the SD over genes and bias / SD.
dominance_bias_cell <- function(i, grid, pools, G, streams) with_stream(streams[[i]], {
  g <- grid[i, ]
  stopifnot(G >= 10, g$mean > 0, g$phi > 0)
  ds <- sim_design(pools)
  modes <- c("total", "cis", "trans", "mid", "par_sc", "par_se", "inh_c", "inh_e")
  est <- tru <- array(NA_real_, c(G, length(modes), 4), dimnames = list(NULL, modes, c("mean", "disp", "bsize", "kbal")))
  ## part: the all-cell allele values standing in for the cis (HYC) and trans (HYT) cells
  part <- function(v) { v[c("HYC.SC", "HYT.SC", "HYC.SE", "HYT.SE")] <- v[c("HYB.SC", "HYB.SC", "HYB.SE", "HYB.SE")]; v }
  for (j in seq_len(G)) {
    s <- exp(rnorm(1, 0, 0.3)); mPc <- g$mean * s / mean(ds$O_Pc); mPe <- mPc * 2^rnorm(1, 0, 0.7)
    pPc <- g$phi * exp(rnorm(1, 0, 0.3)); pPe <- pPc * 2^rnorm(1, 0, 0.5)
    mu <- c(Pc = mPc, Pe = mPe, Hc = mPc * 2^rnorm(1, 0, 0.5), He = mPe * 2^rnorm(1, 0, 0.5))
    phi <- c(Pc = pPc, Pe = pPe, Hc = pPc * 2^rnorm(1, 0, 0.5), He = pPe * 2^rnorm(1, 0, 0.5))
    sim <- sim_hybrid_dataset(ds, mu, phi, omega = g$omega, family = g$family)
    f <- list(MIX.SC = .fit_one(sim$y$Pc, sim$O$Pc), MIX.SE = .fit_one(sim$y$Pe, sim$O$Pe),
              HYB.SC = .fit_one(sim$y$Hc, sim$O$Hc), HYB.SE = .fit_one(sim$y$He, sim$O$He))
    gm <- lapply(f, function(x) unname(x[["mu"]])); gp <- lapply(f, function(x) unname(x[["disp"]]))
    tm <- list(MIX.SC = mu[["Pc"]], MIX.SE = mu[["Pe"]], HYB.SC = mu[["Hc"]], HYB.SE = mu[["He"]])
    tp <- list(MIX.SC = phi[["Pc"]], MIX.SE = phi[["Pe"]], HYB.SC = phi[["Hc"]], HYB.SE = phi[["He"]])
    oe <- .mode_contrasts(part(gm), part(gp), modes); ot <- .mode_contrasts(part(tm), part(tp), modes)
    est[j, , ] <- cbind(oe[, "mean"], oe[, "disp"], oe[, "mean"] + oe[, "disp"], -oe[, "mean"] - 2 * oe[, "disp"])
    tru[j, , ] <- cbind(ot[, "mean"], ot[, "disp"], ot[, "mean"] + ot[, "disp"], -ot[, "mean"] - 2 * ot[, "disp"])
  }
  out <- list()
  for (q in dimnames(est)[[3]]) for (md in modes) {
    d <- est[, md, q] - tru[, md, q]; fin <- is.finite(d)
    out[[paste(q, md)]] <- data.frame(g, quantity = q, contrast = md, genes = sum(fin), infinite = sum(!fin), bias = if (sum(fin) > 2) mean(d[fin]) else NA_real_,
                                      bias_se = if (sum(fin) > 2) sd(d[fin]) / sqrt(sum(fin)) else NA_real_, sd = if (sum(fin) > 2) sd(d[fin]) else NA_real_, row.names = NULL)
  }
  out <- do.call(rbind, out); out$bias_over_sd <- out$bias / out$sd; out
})

## ============================================================
## DOM2: the dominance contrast through the pipeline's route, with the shared shift (analysis/checks/dom_shift_sim.R, cluster/scripts/dom_shift_sim_grid.R)
## ============================================================

## DOM2.GENE.COLS: the columns of one simulated gene (dom_sim_task()): its experiment and class, the true values (log2 mu_H, Delta_dom of the log2 mean and
## the log2 dispersion before the shift, the planted log2 Xi) and the pipeline's estimates (log2 mu_H from the allele means on all hybrid cells, Delta_dom
## of the log2 mean on the trans cells of the mean partition and of the log2 dispersion on the trans cells of the dispersion partition, the total and trans
## log2 dispersion contrasts) with their bootstrap sign-test and equivalence p-values.
DOM2.GENE.COLS <- c("task", "experiment", "gene", "dominance", "lmuH_true", "dmean_true", "ddisp_true", "lxi_true", "lmuH_hat", "dmean_hat", "ddisp_hat",
                    "total_hat", "trans_hat", "p_total", "p_trans", "pe_total", "pe_trans")

## dom_sim_task: one task of DOM2, a block of genes of one simulated experiment. Row i of tasks names the scenario (a row of set$scen: the expression-factor
## family and the planted shift log2 Xi = xi_a + xi_b log2 mu_H), the experiment and its genes (gene_from to gene_to of set$G). The experiment is rebuilt from
## its own stream (set$exp_streams), so every block of it sees the same cells and gene values: one design of the observed depths with binomial library
## splits at the observed share (sim_design()), its hybrid cells in depth order (depth_order_design()) and partitioned at chi_mean and chi_disp
## (split_indices_by_depth()), and G genes. Each gene takes its parental rates and dispersions from set$genes (rows drawn at random) or, without them, from
## the generator (log2 mean count per Pc cell uniform on -3 to 6, log2 phi_Pc = -1.5 - 0.25 log2 count + N(0, 0.5^2), Se rate 2^N(0, 0.7^2) and Se phi
## 2^N(0, 0.5^2) times the Sc values) and a class from set$class_share: "conserved" (phi_Pe = phi_Pc, the alleles at their parents' rates and dispersions),
## "none" (the alleles at their parents' values, so a parental difference is all cis) and "dominance" (each allele's rate and dispersion moved from its
## parent's by a factor shared by the two alleles, 2^N(0, 0.4^2), times an allele factor 2^N(0, 0.3^2)). Every hybrid-allele dispersion is then multiplied
## by the planted Xi at the gene's true log2 mu_H, the geometric mean of the allele rates. Counts come from sim_hybrid_dataset() (intrinsic fraction
## set$omega). Each gene is estimated as analysis.R Section 2.3 does on its first stage: the NB fits (fit_dispersion()) of each parent on all its cells and of
## each allele on the trans cells of the dispersion partition, the ratio means of the alleles on the trans cells of
## the mean partition and on all hybrid cells (log2 mu_H), and the contrasts of .mode_contrasts(). B bootstrap replicates resample each parent and the
## undivided hybrid cells (a copy keeps its partition membership) and refit the four dispersion groups, a failed refit counting as phi = 0; they give the sign
## test (sign_boot_p()) and the equivalence test against set$margin (equiv_boot_p()) of the total and trans log2 dispersion contrasts, which need phi > 0 in
## every observed group they use. The genes draw from the task's stream. Returns one row per gene (DOM2.GENE.COLS).
dom_sim_task <- function(i, tasks, set, streams) {
  tk <- tasks[i, ]; sc <- set$scen[set$scen$scenario == tk$scenario, ]
  stopifnot(nrow(sc) == 1, set$G >= 20, set$B >= 20, all(set$chi[c("mean", "disp")] > 0 & set$chi[c("mean", "disp")] <= 0.5), set$margin > 0,
            set$omega >= 0, set$omega <= 1, all(set$class_share >= 0), tk$gene_from >= 1, tk$gene_to <= set$G, tk$gene_from <= tk$gene_to)
  G <- set$G
  ex <- with_stream(set$exp_streams[[tk$exp_id]], {
    ds <- depth_order_design(sim_design(set$pools))
    if (is.null(set$genes)) {
      lc <- runif(G, -3, 6); mPc <- 2^lc / mean(ds$O_Pc); pPc <- 2^(-1.5 - 0.25 * lc + rnorm(G, 0, 0.5)); mPe <- mPc * 2^rnorm(G, 0, 0.7); pPe <- pPc * 2^rnorm(G, 0, 0.5)
    } else {
      j <- sample.int(nrow(set$genes), G, replace = TRUE)
      mPc <- set$genes$mu_Pc[j]; pPc <- set$genes$phi_Pc[j]; mPe <- set$genes$mu_Pe[j]; pPe <- set$genes$phi_Pe[j]
    }
    cls <- sample(names(set$class_share), G, replace = TRUE, prob = set$class_share)
    pPe[cls == "conserved"] <- pPc[cls == "conserved"]
    dom <- cls == "dominance"
    sm <- rnorm(G, 0, 0.4); sp <- rnorm(G, 0, 0.4); am <- matrix(rnorm(2 * G, 0, 0.3), G); ap <- matrix(rnorm(2 * G, 0, 0.3), G)
    mHc <- mPc * 2^(dom * (sm + am[, 1])); mHe <- mPe * 2^(dom * (sm + am[, 2]))
    lmuH <- 0.5 * (log2(mHc) + log2(mHe)); lxi <- sc$xi_a + sc$xi_b * lmuH
    pHc <- pPc * 2^(dom * (sp + ap[, 1]) + lxi); pHe <- pPe * 2^(dom * (sp + ap[, 2]) + lxi)
    list(ds = ds, par = data.frame(cls, mPc, pPc, mPe, pPe, mHc, mHe, pHc, pHe, lmuH, lxi))
  })
  ds <- ex$ds; nH <- length(ds$S)
  tr_m <- split_indices_by_depth(nH, set$chi[["mean"]])$t; tr_d <- split_indices_by_depth(nH, set$chi[["disp"]])$t
  in_t <- logical(nH); in_t[tr_d] <- TRUE
  nPc <- length(ds$O_Pc); nPe <- length(ds$O_Pe)
  rows <- with_stream(streams[[i]], lapply(tk$gene_from:tk$gene_to, function(j) {
    p <- ex$par[j, ]
    x <- sim_hybrid_dataset(ds, mu = c(Pc = p$mPc, Pe = p$mPe, Hc = p$mHc, He = p$mHe), phi = c(Pc = p$pPc, Pe = p$pPe, Hc = p$pHc, He = p$pHe),
                            omega = set$omega, family = sc$family)
    fit4 <- function(ic, ie, it) {
      f <- rbind(fit_dispersion(x$y$Pc[ic], x$O$Pc[ic])[c("mu", "disp")], fit_dispersion(x$y$Pe[ie], x$O$Pe[ie])[c("mu", "disp")],
                 fit_dispersion(x$y$Hc[it], x$O$Hc[it])[c("mu", "disp")], fit_dispersion(x$y$He[it], x$O$He[it])[c("mu", "disp")])
      dimnames(f) <- list(c("MIX.SC", "MIX.SE", "HYT.SC", "HYT.SE"), c("mu", "phi")); f
    }
    fo <- fit4(seq_len(nPc), seq_len(nPe), tr_d)
    oc <- .mode_contrasts(as.list(fo[, "mu"]), as.list(fo[, "phi"]), c("total", "trans", "mid"))[, "disp"]
    gm <- list(MIX.SC = fo[["MIX.SC", "mu"]], MIX.SE = fo[["MIX.SE", "mu"]], HYT.SC = sum(x$y$Hc[tr_m]) / sum(x$O$Hc[tr_m]), HYT.SE = sum(x$y$He[tr_m]) / sum(x$O$He[tr_m]))
    dmean <- .mode_contrasts(gm, as.list(fo[, "phi"]), "mid")[, "mean"]
    lmuH_hat <- 0.5 * (log2(sum(x$y$Hc) / sum(x$O$Hc)) + log2(sum(x$y$He) / sum(x$O$He)))
    ok_total <- all(is.finite(fo[1:2, "phi"]) & fo[1:2, "phi"] > 0); ok_trans <- all(is.finite(fo[, "phi"]) & fo[, "phi"] > 0)
    pv <- c(p_total = NA_real_, p_trans = NA_real_, pe_total = NA_real_, pe_trans = NA_real_)
    if (ok_total) {
      xb <- vapply(seq_len(set$B), function(b) { h <- sample.int(nH, nH, replace = TRUE)
        f <- fit4(sample.int(nPc, nPc, replace = TRUE), sample.int(nPe, nPe, replace = TRUE), h[in_t[h]])
        f[!is.finite(f[, "phi"]), "phi"] <- 0
        .mode_contrasts(as.list(f[, "mu"]), as.list(f[, "phi"]), c("total", "trans"))[, "disp"] }, numeric(2))
      pv[c("p_total", "pe_total")] <- c(sign_boot_p(xb["total", ], sign(oc[["total"]])), equiv_boot_p(xb["total", ], set$margin))
      if (ok_trans) pv[c("p_trans", "pe_trans")] <- c(sign_boot_p(xb["trans", ], sign(oc[["trans"]])), equiv_boot_p(xb["trans", ], set$margin))
    }
    c(task = i, experiment = tk$exp_id, gene = j, dominance = as.numeric(p$cls == "dominance"), lmuH_true = p$lmuH,
      dmean_true = 0.5 * (log2(p$mHc) + log2(p$mHe) - log2(p$mPc) - log2(p$mPe)), ddisp_true = 0.5 * (log2(p$pHc) + log2(p$pHe) - log2(p$pPc) - log2(p$pPe)),
      lxi_true = p$lxi, lmuH_hat = lmuH_hat, dmean_hat = unname(dmean), ddisp_hat = if (ok_trans) unname(oc[["mid"]]) else NA_real_,
      total_hat = if (ok_total) unname(oc[["total"]]) else NA_real_, trans_hat = if (ok_trans) unname(oc[["trans"]]) else NA_real_, pv)
  }))
  out <- as.data.frame(do.call(rbind, rows)); out$scenario <- tk$scenario
  out[, c("scenario", DOM2.GENE.COLS)]
}

## dom_sim_summary: DOM2 from the genes of every simulated experiment (rows of dom_sim_task(), one scenario or several). Within each experiment, as
## analysis.R Section 2.3 does: BH across genes of the equivalence and sign-test p-values of the total and trans log2 dispersion contrasts; the calibrators
## (both equivalence q < sig, finite log2 mu_H and Delta_dom) and the line log2 Xi of dom_shift_curve(extend = TRUE) fitted on them, and for comparison the line
## on the merely non-significant calibrators (both sign-test q >= sig) held at its end values; an experiment with fewer than 20 calibrators has no line, as
## dom_shift_curve() requires. Each gene's error before the scaling is the estimated Delta_dom of log2 phi minus its true Delta_dom (the planted shift
## included), and after it the shifted estimate (minus the fitted line at the estimated log2 mu_H) minus the true Delta_dom beyond the planted shift, which is
## zero for every gene without dominance; the mean contrast carries no shift. Genes fall into n_dec equal-count deciles of the estimated log2 mu_H (genes with a
## finite Delta_dom of log2 phi) within their experiment. Returns deciles: per scenario, decile and gene set (all genes, genes without dominance, genes with
## dominance) and quantity (disp_before, disp_after, disp_after_nonsig, mean), the mean error over the experiments with a value, its Monte Carlo SE (the SD
## of the experiments' decile means over the square root of their number when there are at least 3, else the SD over the genes over the square root of
## their number), the median error, the genes and experiments, and the decile's log2 mu_H range; and lines: per experiment, the calibrator counts, the share
## of dominance genes among the calibrators, the fitted and the planted line (intercept, slope) and its error at the decile midpoints.
dom_sim_summary <- function(tab, sig = 0.05, n_dec = 10) {
  stopifnot(is.data.frame(tab), all(c("scenario", DOM2.GENE.COLS) %in% names(tab)), is.numeric(sig), sig > 0, sig < 1, n_dec >= 2)
  per_exp <- split(tab, paste(tab$scenario, tab$experiment))
  ge <- list(); ln <- list()
  for (k in names(per_exp)) {
    d <- per_exp[[k]]
    qe_t <- p.adjust(d$pe_trans, "BH"); qe_T <- p.adjust(d$pe_total, "BH"); q_t <- p.adjust(d$p_trans, "BH"); q_T <- p.adjust(d$p_total, "BH")
    fin <- is.finite(d$lmuH_hat) & is.finite(d$ddisp_hat)
    cal <- (qe_t < sig) %in% TRUE & (qe_T < sig) %in% TRUE & fin
    cal_ns <- (q_t >= sig) %in% TRUE & (q_T >= sig) %in% TRUE & fin
    line <- if (sum(cal) >= 20) dom_shift_curve(d$ddisp_hat, d$lmuH_hat, cal, extend = TRUE) else rep(NA_real_, nrow(d))
    line_ns <- if (sum(cal_ns) >= 20) dom_shift_curve(d$ddisp_hat, d$lmuH_hat, cal_ns, extend = FALSE) else rep(NA_real_, nrow(d))
    cf <- attr(line, "coef"); cf_ns <- attr(line_ns, "coef")
    d$err_disp_before <- d$ddisp_hat - d$ddisp_true
    d$err_disp_after <- (d$ddisp_hat - line) - (d$ddisp_true - d$lxi_true)
    d$err_disp_after_nonsig <- (d$ddisp_hat - line_ns) - (d$ddisp_true - d$lxi_true)
    d$err_mean <- d$dmean_hat - d$dmean_true
    d$decile <- NA_integer_; d$decile[fin] <- pmin(n_dec, ceiling(rank(d$lmuH_hat[fin], ties.method = "first") / sum(fin) * n_dec))
    ge[[k]] <- d
    xa <- d$scenario[1]; xb <- unique(d$experiment)
    true_ab <- if (sum(fin) >= 2) coef(lm(lxi_true ~ lmuH_true, data = d))[1:2] else c(NA_real_, NA_real_)
    ln[[k]] <- data.frame(scenario = xa, experiment = xb, genes = nrow(d), finite = sum(fin), calibrators = sum(cal), calibrators_dominance = mean(d$dominance[cal] == 1),
                          calibrators_nonsig = sum(cal_ns), intercept = if (is.null(cf)) NA_real_ else cf[["intercept"]], slope = if (is.null(cf)) NA_real_ else cf[["slope"]],
                          x_min = if (is.null(cf)) NA_real_ else cf[["x_min"]], x_max = if (is.null(cf)) NA_real_ else cf[["x_max"]],
                          intercept_nonsig = if (is.null(cf_ns)) NA_real_ else cf_ns[["intercept"]], slope_nonsig = if (is.null(cf_ns)) NA_real_ else cf_ns[["slope"]],
                          intercept_true = unname(true_ab[1]), slope_true = unname(true_ab[2]), stringsAsFactors = FALSE)
  }
  ge <- do.call(rbind, ge); rownames(ge) <- NULL
  qcol <- c(disp_before = "err_disp_before", disp_after = "err_disp_after", disp_after_nonsig = "err_disp_after_nonsig", mean = "err_mean")
  sets <- list(all = function(x) rep(TRUE, nrow(x)), no_dominance = function(x) x$dominance == 0, dominance = function(x) x$dominance == 1)
  out <- list()
  for (sn in unique(ge$scenario)) for (dc in seq_len(n_dec)) for (st in names(sets)) for (q in names(qcol)) {
    x <- ge[ge$scenario == sn & ge$decile %in% dc, , drop = FALSE]; x <- x[sets[[st]](x), , drop = FALSE]
    v <- x[[qcol[[q]]]]; ok <- is.finite(v)
    em <- tapply(v[ok], x$experiment[ok], mean); ne <- length(em)
    out[[length(out) + 1]] <- data.frame(scenario = sn, decile = dc, genes_set = st, quantity = q, genes = sum(ok), experiments = ne,
                                         lmuH_from = if (nrow(x)) min(x$lmuH_hat) else NA_real_, lmuH_to = if (nrow(x)) max(x$lmuH_hat) else NA_real_,
                                         bias = if (ne) mean(em) else NA_real_,
                                         bias_se = if (ne >= 3) sd(em) / sqrt(ne) else if (sum(ok) > 2) sd(v[ok]) / sqrt(sum(ok)) else NA_real_,
                                         se_source = if (ne >= 3) "experiments" else "genes", median_error = if (sum(ok)) median(v[ok]) else NA_real_, stringsAsFactors = FALSE)
  }
  out <- do.call(rbind, out); out$z <- out$bias / out$bias_se
  list(deciles = out, lines = do.call(rbind, ln), genes = ge)
}

## dom_sim_headline: the headline of a DOM2 summary (dom_sim_summary()) for check_save(): per scenario, the calibrator counts and the fitted against the
## planted line, and, for the genes without dominance, the range of the decile biases of Delta_dom of log2 phi before and after the scaling (both lines) and
## of log2 mu, with the largest |bias| / SE and the number of deciles beyond 2 SE.
dom_sim_headline <- function(sm) {
  stopifnot(is.list(sm), all(c("deciles", "lines") %in% names(sm)))
  unlist(lapply(unique(sm$deciles$scenario), function(sn) {
    ln <- sm$lines[sm$lines$scenario == sn, ]; d <- sm$deciles[sm$deciles$scenario == sn & sm$deciles$genes_set == "no_dominance", ]
    big <- function(q) { x <- d[d$quantity == q & is.finite(d$z), ]
      if (!nrow(x)) return(sprintf("%s: no value", q))
      k <- which.max(abs(x$z)); sprintf("%s: bias %.3f to %.3f, largest |z| %.1f (decile %d, bias %.3f, SE %.3f), |z| > 2 in %d of %d deciles", q, min(x$bias), max(x$bias),
                                        abs(x$z[k]), x$decile[k], x$bias[k], x$bias_se[k], sum(abs(x$z) > 2), nrow(x)) }
    c(sprintf("%s: equivalent calibrators %s per experiment (line in %d of %d), fitted line %.2f %+.3f against planted %.2f %+.3f; non-significant calibrators %s", sn,
              paste(range(ln$calibrators), collapse = " to "), sum(is.finite(ln$intercept)), nrow(ln), median(ln$intercept, na.rm = TRUE), median(ln$slope, na.rm = TRUE),
              ln$intercept_true[1], ln$slope_true[1], paste(range(ln$calibrators_nonsig), collapse = " to ")),
      sprintf("%s, genes without dominance, %s", sn, vapply(c("disp_before", "disp_after", "disp_after_nonsig", "mean"), big, "")))
  }))
}

## ============================================================
## MD1: correlation of the mean and dispersion errors (analysis/checks/mean_disp_cor.R)
## ============================================================

## MD1.ARMS: the cell sets of MD1 for each level, the mean and the dispersion of each from the cells the pipeline uses or from disjoint halves.
##   same       each parent's mean and dispersion on all its cells (parents: Pc, total), as every partition of the pipeline uses them
##   partitions the hybrid alleles' mean on the cells of the mean partition (chi_mean) and their dispersion on those of the dispersion partition (chi_disp),
##              which overlap: the mean and dispersion contrasts of the pipeline
##   kbal, bsize the mean and the dispersion on the same cells of the kinetic balance (chi_kbal) or burst size (chi_bsize) partition
##   disjoint   every cell set split at random in halves, the mean from one and the dispersion from the other (the parents' and the cis and trans cells of the
##              dispersion partition)
MD1.ARMS <- list(same = c("Pc", "total"), partitions = c("Hc", "cis", "trans"), kbal = c("Hc", "cis", "trans"), bsize = c("Hc", "cis", "trans"),
                 disjoint = c("Pc", "Hc", "total", "cis", "trans"))

## mean_disp_cor_stats: the log2 mean and log2 dispersion of every level and arm of MD1.ARMS for one dataset or bootstrap replicate. x is a simulated gene
## (sim_hybrid_dataset(): counts y and offsets O of Pc, Pe, Hc, He) and cells the cell indices of each set: Pc, Pe (all cells), PcA, PcB,
## PeA, PeB (halves) and, for the hybrid, mc, mt, nc, nt, kc, kt, zc, zt (cis and trans cells of the mean, dispersion, kinetic balance and burst size
## partitions) and ncA, ncB, ntA, ntB (halves of the dispersion partition's cis and trans cells). Means are the pipeline's ratio means and dispersions its NB
## fits (fit_dispersion()), a failed fit giving NA. A level's log2 mean and dispersion are those of the
## group (Pc, Hc on the cis cells) or of the contrast (total Pc - Pe; cis Hc - He on the cis cells; trans total minus Hc - He on the trans cells), a zero
## giving +-Inf. Returns a named vector <arm>.<level>.mean and <arm>.<level>.disp.
mean_disp_cor_stats <- function(x, cells) {
  stopifnot(all(c("Pc", "Pe", "Hc", "He") %in% names(x$y)), all(c("Pc", "Pe", "PcA", "PcB", "PeA", "PeB", "mc", "mt", "nc", "nt", "kc", "kt", "zc", "zt",
                                                               "ncA", "ncB", "ntA", "ntB") %in% names(cells)))
  par <- function(k) if (k %in% c("Pc", "PcA", "PcB")) "Pc" else "Pe"
  lm_ <- function(g, set) { ix <- cells[[set]]; suppressWarnings(log2(sum(x$y[[g]][ix]) / sum(x$O[[g]][ix]))) }
  ld_ <- function(g, set) { ix <- cells[[set]]; suppressWarnings(log2(fit_dispersion(x$y[[g]][ix], x$O[[g]][ix])[["disp"]])) }
  ## the parents: means on all cells and on half A, dispersions on all cells and on half B
  pm <- c(Pc = lm_("Pc", "Pc"), Pe = lm_("Pe", "Pe"), PcA = lm_("Pc", "PcA"), PeA = lm_("Pe", "PeA"))
  pd <- c(Pc = ld_("Pc", "Pc"), Pe = ld_("Pe", "Pe"), PcB = ld_("Pc", "PcB"), PeB = ld_("Pe", "PeB"))
  ## the hybrid alleles: means and dispersions on the cell sets each arm uses
  hm <- sapply(c("mc", "mt", "kc", "kt", "zc", "zt", "ncA", "ntA"), function(st) c(Hc = lm_("Hc", st), He = lm_("He", st)))
  hd <- sapply(c("nc", "nt", "kc", "kt", "zc", "zt", "ncB", "ntB"), function(st) c(Hc = ld_("Hc", st), He = ld_("He", st)))
  arm_sets <- list(partitions = c("mc", "mt", "nc", "nt", "Pc", "Pe", "Pc", "Pe"), kbal = c("kc", "kt", "kc", "kt", "Pc", "Pe", "Pc", "Pe"),
                   bsize = c("zc", "zt", "zc", "zt", "Pc", "Pe", "Pc", "Pe"), disjoint = c("ncA", "ntA", "ncB", "ntB", "PcA", "PeA", "PcB", "PeB"))
  out <- c(same.Pc.mean = pm[["Pc"]], same.Pc.disp = pd[["Pc"]], same.total.mean = pm[["Pc"]] - pm[["Pe"]], same.total.disp = pd[["Pc"]] - pd[["Pe"]],
           disjoint.Pc.mean = pm[["PcA"]], disjoint.Pc.disp = pd[["PcB"]], disjoint.total.mean = pm[["PcA"]] - pm[["PeA"]], disjoint.total.disp = pd[["PcB"]] - pd[["PeB"]])
  for (a in names(arm_sets)) {
    s <- arm_sets[[a]]
    tm <- pm[[s[5]]] - pm[[s[6]]]; td <- pd[[s[7]]] - pd[[s[8]]]
    out <- c(out, setNames(c(hm["Hc", s[1]], hd["Hc", s[3]], hm["Hc", s[1]] - hm["He", s[1]], hd["Hc", s[3]] - hd["He", s[3]],
                             tm - (hm["Hc", s[2]] - hm["He", s[2]]), td - (hd["Hc", s[4]] - hd["He", s[4]])),
                           paste(a, rep(c("Hc", "cis", "trans"), each = 2), c("mean", "disp"), sep = ".")))
  }
  out[is.nan(out)] <- NA
  out
}

## mean_disp_cor_cell: one cell of MD1, the correlation of the errors of the log2 mean and the log2 dispersion of one group and of the total, cis and trans
## contrasts, for each arm of MD1.ARMS. Row i of grid gives the expression-factor family (sim_pos_factor()), the mean count per parental cell (mean) and the
## dispersion phi of every group (no true contrast), set the design pools, the partition fractions chi (mean, disp, kbal, bsize), the intrinsic fraction omega
## of the hybrid alleles (a shared extrinsic factor and a private one, sim_hybrid_dataset()), the R datasets and B bootstrap replicates of each. Each dataset
## is one design of the observed depths with binomial library splits (sim_design(), hybrid cells in depth order and partitioned by split_indices_by_depth()),
## with random halves of each parent and of the dispersion partition's cis and trans cells; each replicate resamples each parent and the undivided hybrid
## cells, each copy keeping its partition and half memberships (as the pipeline's draw plans keep them). Returns, per arm and level: the Monte Carlo
## correlation of the estimates over the datasets (finite pairs) with its Fisher SE 1 / sqrt(n - 3), the bootstrap correlation (over the replicates of each
## dataset, averaged over the datasets) with its SE (SD over datasets / sqrt(R)), the Monte Carlo covariance with its SE, the share of datasets with a
## non-finite estimate, and, for the parent Pc, the first-order covariance of the moment estimator on shared cells with equal offsets,
## (E[(a - 1)^3] - 2 phi^2) / (N phi (log 2)^2) on the log2 scale (Methods: Separate partitions for each quantity; check A4_theory), zero on disjoint
## halves; the overlap of the mean and dispersion cis cells of the partitions arm is |c_mean & c_disp| / sqrt(|c_mean| |c_disp|).
mean_disp_cor_cell <- function(i, grid, set, R, B, streams) with_stream(streams[[i]], {
  g <- grid[i, ]
  stopifnot(g$family %in% c("gamma", "lognormal", "bimodal"), g$mean > 0, g$phi > 0, R >= 10, B >= 20, all(c("mean", "disp", "kbal", "bsize") %in% names(set$chi)),
            all(set$chi > 0 & set$chi <= 0.5), set$omega >= 0, set$omega <= 1)
  a3 <- mean((sim_pos_factor(4e6, g$family, 1, g$phi) - 1)^3)
  obs <- NULL; bcor <- NULL
  for (r in seq_len(R)) {
    ds <- depth_order_design(sim_design(set$pools))
    nPc <- length(ds$O_Pc); nPe <- length(ds$O_Pe); nH <- length(ds$S); mu <- g$mean / mean(ds$O_Pc)
    x <- sim_hybrid_dataset(ds, mu = c(Pc = mu, Pe = mu, Hc = mu, He = mu), phi = c(Pc = g$phi, Pe = g$phi, Hc = g$phi, He = g$phi), omega = set$omega, family = g$family)
    memb <- lapply(set$chi[c("mean", "disp", "kbal", "bsize")], function(ch) { v <- logical(nH); v[split_indices_by_depth(nH, ch)$c] <- TRUE; v })
    aPc <- sample(c(TRUE, FALSE), nPc, replace = TRUE); aPe <- sample(c(TRUE, FALSE), nPe, replace = TRUE); aH <- sample(c(TRUE, FALSE), nH, replace = TRUE)
    cells_of <- function(ip, ie, h) list(Pc = ip, Pe = ie, PcA = ip[aPc[ip]], PcB = ip[!aPc[ip]], PeA = ie[aPe[ie]], PeB = ie[!aPe[ie]],
                                         mc = h[memb$mean[h]], mt = h[!memb$mean[h]], nc = h[memb$disp[h]], nt = h[!memb$disp[h]],
                                         kc = h[memb$kbal[h]], kt = h[!memb$kbal[h]], zc = h[memb$bsize[h]], zt = h[!memb$bsize[h]],
                                         ncA = h[memb$disp[h] & aH[h]], ncB = h[memb$disp[h] & !aH[h]], ntA = h[!memb$disp[h] & aH[h]], ntB = h[!memb$disp[h] & !aH[h]])
    o <- mean_disp_cor_stats(x, cells_of(seq_len(nPc), seq_len(nPe), seq_len(nH)))
    xb <- vapply(seq_len(B), function(b) mean_disp_cor_stats(x, cells_of(sample.int(nPc, nPc, TRUE), sample.int(nPe, nPe, TRUE), sample.int(nH, nH, TRUE))), numeric(length(o)))
    pairs <- sub("\\.mean$", "", names(o)[endsWith(names(o), ".mean")])
    bc <- vapply(pairs, function(p) { a <- xb[paste0(p, ".mean"), ]; d <- xb[paste0(p, ".disp"), ]; ok <- is.finite(a) & is.finite(d)
      if (sum(ok) > 3 && sd(a[ok]) > 0 && sd(d[ok]) > 0) cor(a[ok], d[ok]) else NA_real_ }, numeric(1))
    obs <- rbind(obs, o); bcor <- rbind(bcor, bc)
  }
  ov <- with(list(mc = split_indices_by_depth(nH, set$chi[["mean"]])$c, nc = split_indices_by_depth(nH, set$chi[["disp"]])$c), length(intersect(mc, nc)) / sqrt(length(mc) * length(nc)))
  do.call(rbind, lapply(colnames(bcor), function(p) {
    a <- obs[, paste0(p, ".mean")]; d <- obs[, paste0(p, ".disp")]; ok <- is.finite(a) & is.finite(d); n <- sum(ok)
    cp <- if (n > 3) (a[ok] - mean(a[ok])) * (d[ok] - mean(d[ok])) else NA_real_
    arm <- sub("\\..*$", "", p); lev <- sub("^[^.]*\\.", "", p)
    data.frame(g, arm = arm, level = lev, N_Pc = nPc, N_H = nH, overlap = if (arm == "partitions") ov else if (arm == "disjoint") 0 else 1,
               cor_mc = if (n > 3) cor(a[ok], d[ok]) else NA_real_, cor_mc_se = if (n > 3) 1 / sqrt(n - 3) else NA_real_,
               cor_boot = mean(bcor[, p], na.rm = TRUE), cor_boot_se = sd(bcor[, p], na.rm = TRUE) / sqrt(sum(is.finite(bcor[, p]))),
               cov_mc = if (n > 3) sum(cp) / (n - 1) else NA_real_, cov_mc_se = if (n > 3) sd(cp) / sqrt(n) else NA_real_,
               cov_formula = if (lev == "Pc") (if (arm == "disjoint") 0 else (a3 - 2 * g$phi^2) / (nPc * g$phi * log(2)^2)) else NA_real_,
               third_moment = a3, nonfinite_share = 1 - n / nrow(obs), datasets = n, row.names = NULL, stringsAsFactors = FALSE)
  }))
})

## ============================================================
## P1: the bootstrap sign test for the mean and dispersion-family contrasts (analysis/checks/sign_boot_test.R, cluster/scripts/sign_boot_grid.R)
## ============================================================

## SIGN.BOOT.STATS: the 27 statistics one dataset yields, contrast x quantity x scale. The quantities are the dispersion phi, the burst frequency
## alpha = 1 / phi, the burst size beta = mu phi and the kinetic balance kappa = alpha / beta = 1 / (mu phi^2), each on the log2 and raw scales, and the
## mean mu on the log2 scale, the one scale the pipeline tests it on; the contrasts are total (Pc - Pe), cis (the alleles of the cis cells) and trans (total
## minus the allele contrast of the trans cells). The 24 dispersion-family statistics come first, in the order of the earlier runs.
SIGN.BOOT.STATS <- c(as.vector(outer(outer(c("total", "cis", "trans"), c("phi", "alpha", "beta", "kappa"), paste, sep = "."), c("log2", "raw"), paste, sep = ".")),
                     paste(c("total", "cis", "trans"), "mean", "log2", sep = "."))

## sign_boot_stats: the 27 statistics (SIGN.BOOT.STATS) from the fitted (mu, phi) of the six groups (rows Pc, Pe, Hcc, Hec, Hct, Het; columns mu, phi).
## A zero phi gives log2 phi = -Inf and alpha = Inf, and a zero mean log2 mu = -Inf; +Inf - Inf gives NaN, the undefined value the test counts on the null
## side.
sign_boot_stats <- function(f) {
  stopifnot(all(c("Pc", "Pe", "Hcc", "Hec", "Hct", "Het") %in% rownames(f)), all(c("mu", "phi") %in% colnames(f)))
  q <- cbind(phi = f[, "phi"], alpha = 1 / f[, "phi"], beta = f[, "mu"] * f[, "phi"], kappa = 1 / (f[, "mu"] * f[, "phi"]^2))
  out <- numeric(0)
  for (sc in c("log2", "raw")) {
    v <- if (sc == "log2") suppressWarnings(log2(q)) else q
    tot <- v["Pc", ] - v["Pe", ]; cis <- v["Hcc", ] - v["Hec", ]; tra <- tot - (v["Hct", ] - v["Het", ])
    out <- c(out, setNames(c(tot, cis, tra), paste(rep(c("total", "cis", "trans"), each = 4), colnames(q), sc, sep = ".")))
  }
  lm <- suppressWarnings(log2(f[, "mu"])); mt <- lm[["Pc"]] - lm[["Pe"]]
  out <- c(out, setNames(c(mt, lm[["Hcc"]] - lm[["Hec"]], mt - (lm[["Hct"]] - lm[["Het"]])), paste(c("total", "cis", "trans"), "mean", "log2", sep = ".")))
  out[SIGN.BOOT.STATS]
}

## sign_boot_cell: one cell of P1, the type I error and power of the bootstrap sign test. Row i of grid gives the cells per group N (each parent N
## cells, the hybrid N cells split half cis and half trans by depth, as split_indices_by_depth() does), the mean count per parental cell (mean), the
## dispersion phi, a dispersion effect ratio and its target ("none": every group has phi; "total": Pc has ratio x phi; "cis": the Sc allele has ratio x phi,
## in the cis and the trans cells), a mean effect mean_ratio and its target mean_target (the same three targets, moving the per-genome rate instead), the
## expression-factor family (gamma, lognormal or bimodal, sim_pos_factor(); a grid without the columns family, mean_ratio and mean_target runs as gamma with
## no mean effect, as before they existed) and R, the datasets of the cell. With both ratios 1 every quantity's true contrast is zero; with a mean effect
## alone the true phi and alpha contrasts stay zero, so their rejection rate is the leak of a mean difference into the dispersion tests. Offsets are drawn from
## the pools (the observed depths); the hybrid alleles share an extrinsic factor of variance ext_share x the smaller allele phi and each allele carries the
## private variance that gives it its phi (phi = 0: Poisson counts), both from the family. Each dataset fits the six groups with the pipeline's NB
## estimator (fit_six()), then B bootstrap replicates resample each parent and the undivided hybrid cells (a copy keeps its cis or trans membership) and
## refit every group, a failed refit counting as phi = 0 and a group whose resampled counts are all zero having mean 0. As in the pipeline: a dataset with a
## failed observed fit has no dispersion contrast, the log2 dispersion estimate exists only with every phi > 0, and the mean contrasts need a positive
## observed mean in every group. The dispersion test reads the observed sign of the log2 contrast (+-Inf allowed), or of the raw one when the log2 value is
## undefined, so it also tests a log2 contrast at an observed zero, which the pipeline leaves untested (log2_estimate gives the share the pipeline tests).
## Returns per statistic: the share of datasets with a contrast and with a log2 estimate, the rejection rates at 0.05 and 0.01 (p <= alpha) under the
## pipeline's rule and under the tie-splitting variant with binomial SEs, the coverage of the true contrast by the 95% percentile interval (undefined
## replicates dropped; NA where the truth is undefined, log2 at phi = 0), and the mean shares of tied and undefined replicates.
sign_boot_cell <- function(i, grid, pools, B, ext_share = 0.5, streams) with_stream(streams[[i]], {
  g <- grid[i, ]
  fam <- if (is.null(g$family)) "gamma" else as.character(g$family)
  mr  <- if (is.null(g$mean_ratio)) 1 else g$mean_ratio
  mtg <- if (is.null(g$mean_target)) "none" else as.character(g$mean_target)
  stopifnot(g$N >= 50, g$mean > 0, g$phi >= 0, g$ratio >= 1, g$target %in% c("none", "total", "cis"), g$R >= 10, B >= 20,
            fam %in% c("gamma", "lognormal", "bimodal"), is.numeric(mr), mr >= 1, mtg %in% c("none", "total", "cis"))
  N <- g$N; mu <- g$mean / median(c(pools$O_Pc, pools$O_Pe))
  phi <- c(Pc = g$phi, Pe = g$phi, Hc = g$phi, He = g$phi)
  if (g$target == "total") phi[["Pc"]] <- g$phi * g$ratio
  if (g$target == "cis")   phi[["Hc"]] <- g$phi * g$ratio
  mus <- c(Pc = mu, Pe = mu, Hc = mu, He = mu)
  if (mtg == "total") mus[["Pc"]] <- mu * mr
  if (mtg == "cis")   mus[["Hc"]] <- mu * mr
  s2d <- ext_share * min(phi[["Hc"]], phi[["He"]]); vq <- pmax((1 + phi[c("Hc", "He")]) / (1 + s2d) - 1, 0)
  ## true statistics: each group's per-genome rate (each hybrid allele is offset by an allele library, so the allele rate is the per-genome rate)
  tf <- cbind(mu = c(Pc = mus[["Pc"]], Pe = mus[["Pe"]], Hcc = mus[["Hc"]], Hec = mus[["He"]], Hct = mus[["Hc"]], Het = mus[["He"]]),
              phi = c(Pc = phi[["Pc"]], Pe = phi[["Pe"]], Hcc = phi[["Hc"]], Hec = phi[["He"]], Hct = phi[["Hc"]], Het = phi[["He"]]))
  truth <- sign_boot_stats(tf)
  ns <- length(SIGN.BOOT.STATS); is_mean <- grepl("\\.mean\\.", SIGN.BOOT.STATS)
  res <- array(NA_real_, c(ns, g$R, 7), dimnames = list(SIGN.BOOT.STATS, NULL, c("tested", "log2_est", "p_null", "p_split", "cover", "ties", "undef")))
  for (r in seq_len(g$R)) {
    e <- list(Pc = sample(pools$O_Pc, N, replace = TRUE), Pe = sample(pools$O_Pe, N, replace = TRUE), H = sort(sample(pools$O_H, N, replace = TRUE), decreasing = TRUE))
    sp <- split_indices_by_depth(N, 0.5)
    d <- sim_pos_factor(N, fam, 1, s2d)
    y <- list(Pc = rpois(N, mus[["Pc"]] * e$Pc * sim_pos_factor(N, fam, 1, phi[["Pc"]])), Pe = rpois(N, mus[["Pe"]] * e$Pe * sim_pos_factor(N, fam, 1, phi[["Pe"]])),
              Hc = rpois(N, mus[["Hc"]] * e$H * d * sim_pos_factor(N, fam, 1, vq[["Hc"]])), He = rpois(N, mus[["He"]] * e$H * d * sim_pos_factor(N, fam, 1, vq[["He"]])))
    fo <- fit_six(y, e, list(Pc = seq_len(N), Pe = seq_len(N), c = sp$c, t = sp$t))
    tested_disp <- all(is.finite(fo[, "phi"])); tested_mean <- all(is.finite(fo[, "mu"]) & fo[, "mu"] > 0)
    obs <- sign_boot_stats(fo)
    xb <- vapply(seq_len(B), function(b) { h <- sample.int(N, N, replace = TRUE)
      f <- fit_six(y, e, list(Pc = sample.int(N, N, replace = TRUE), Pe = sample.int(N, N, replace = TRUE), c = h[h %in% sp$c], t = h[h %in% sp$t]))
      f[!is.finite(f[, "phi"]), "phi"] <- 0; sign_boot_stats(f) }, numeric(ns))
    for (k in seq_len(ns)) {
      st <- SIGN.BOOT.STATS[k]; x <- xb[k, ]
      tested <- if (is_mean[k]) tested_mean else tested_disp
      raw_twin <- sub("\\.log2$", ".raw", st)
      s <- if ((is.nan(obs[[k]]) || is.na(obs[[k]])) && raw_twin %in% names(obs)) sign(obs[[raw_twin]]) else sign(obs[[k]])
      ci <- if (any(!is.na(x))) quantile(x, c(0.025, 0.975), type = 1, na.rm = TRUE, names = FALSE) else c(NA_real_, NA_real_)
      res[k, r, ] <- c(tested, tested && is.finite(obs[[k]]),
                       if (tested) sign_boot_p(x, s, "null") else NA_real_, if (tested) sign_boot_p(x, s, "split") else NA_real_,
                       if (tested && is.finite(truth[[k]]) && all(!is.na(ci))) as.numeric(ci[1] <= truth[[k]] && truth[[k]] <= ci[2]) else NA_real_,
                       mean(x == 0, na.rm = TRUE), mean(is.na(x)))
    }
  }
  g$family <- fam; g$mean_ratio <- mr; g$mean_target <- mtg
  do.call(rbind, lapply(SIGN.BOOT.STATS, function(st) {
    x <- res[st, , ]; t <- x[, "tested"] == 1; nt <- sum(t); parts <- strsplit(st, ".", fixed = TRUE)[[1]]
    rj <- function(col, a) if (nt) mean(x[t, col] <= a) else NA_real_
    data.frame(g, contrast = parts[1], quantity = parts[2], scale = parts[3], truth = truth[[st]], tested = mean(t), log2_estimate = mean(x[, "log2_est"] == 1),
               reject_05 = rj("p_null", 0.05), reject_05_se = binom_se(rj("p_null", 0.05), nt), reject_01 = rj("p_null", 0.01), reject_01_se = binom_se(rj("p_null", 0.01), nt),
               reject_05_split = rj("p_split", 0.05), reject_01_split = rj("p_split", 0.01), coverage = mean(x[, "cover"], na.rm = TRUE),
               tie_share = mean(x[, "ties"], na.rm = TRUE), undefined_share = mean(x[, "undef"], na.rm = TRUE), row.names = NULL)
  }))
})

## ============================================================
## Finite-library bias at the observed libraries (finite_library.R, FL1)
## ============================================================

## finite_library_task: one task of FL1, row i of tasks (gene, group, mu, phi): R datasets of one gene on the group's observed offset libraries libs[[group]]
## (L for a parent, L_Hc or L_He for a hybrid allele). Each cell's expected library is its observed one, L_i; the gene's count is Poisson around
## m_i z_i with m_i = mu L_i / depth and z_i a gamma factor of mean one and variance phi, and the rest of the library is Poisson around L_i - m_i, so the
## simulated library L_sim = y + rest holds the gene's own count as the data's libraries do. Each dataset is fitted twice with the pipeline's Cox-Reid
## estimator: on the observed offsets L_sim / depth (the pipeline) and on the true offsets L_i / depth (the oracle, free of the finite library). The paired
## difference isolates the finite-library bias, the floor (finite_library_floor() at the true phi and means) is its closed-form part, and the remainder is the
## compositional term of the gene's own share of its library. Returns one row: the task, the mean of each fit, the SD of the oracle fit, the mean paired
## difference with its SE, the floor and the share of pipeline fits at zero.
finite_library_task <- function(i, tasks, libs, depth, R, streams) with_stream(streams[[i]], {
  tk <- tasks[i, ]; L <- libs[[as.character(tk$group)]]; n <- length(L)
  stopifnot(is.numeric(R), R >= 10, tk$mu > 0, tk$phi > 0, is.numeric(depth), depth > 0, all(L > 0))
  m <- tk$mu * L / depth
  f <- vapply(seq_len(R), function(r) {
    y <- rpois(n, m * rgamma(n, 1 / tk$phi, 1 / tk$phi)); Ls <- y + rpois(n, pmax(L - m, 0))
    c(obs = fit_dispersion(y, pmax(Ls, 1) / depth, "NB")[["disp"]], orc = fit_dispersion(y, L / depth, "NB")[["disp"]])
  }, numeric(2))
  d <- f["obs", ] - f["orc", ]; ok <- is.finite(d)
  data.frame(tk, mean_phi_pipeline = mean(f["obs", ], na.rm = TRUE), mean_phi_oracle = mean(f["orc", ], na.rm = TRUE), sd_phi_oracle = sd(f["orc", ], na.rm = TRUE),
             bias = mean(d[ok]), bias_se = sd(d[ok]) / sqrt(sum(ok)), floor = finite_library_floor(m, tk$phi, L), zero_share = mean(f["obs", ] == 0, na.rm = TRUE),
             row.names = NULL)
})

## sel_task: one setting i of SEL1 (tasks: Mbar, the parental mean count per cell, and phi), the selection on positive dispersion estimates under equal true
## dispersions. R datasets on the observed design (sim_design(pools), cells in depth order, depth_order_design()), each with one per-genome rate and one
## dispersion in all four groups, so every true contrast is zero; each dataset is fitted as the pipeline fits it (fit_dispersion(): each parent on its
## cells, each hybrid allele on its own allele offsets in the cis and in the trans cells of the noise partition chi, split_indices_by_depth()). A log2 contrast exists only where its groups'
## estimates are positive, and the matched set needs phi > 0 in all six, so near zero these keep the datasets whose estimates erred upward; groups with
## smaller libraries or fewer cells (the alleles, the cis cells) reach zero more often and are kept more selectively, which can give a nonzero mean contrast
## at equal true dispersions. Returns, per contrast (total, cis, trans, mid: the per-genome hybrid on the trans cells against the midparent), the share of
## datasets with the contrast defined, the mean of the log2 contrast where defined and where all six are positive, with their Monte Carlo SEs, the SD of
## the defined contrasts, and the mean of the raw contrast over every dataset (zeros kept), against a true value of zero.
sel_task <- function(i, tasks, pools, chi, R, streams) with_stream(streams[[i]], {
  tk <- tasks[i, ]
  fits <- lapply(seq_len(R), function(r) {
    ds <- depth_order_design(sim_design(pools)); nH <- length(ds$S); sp <- split_indices_by_depth(nH, chi)
    mu <- tk$Mbar / mean(ds$O_Pc)
    x <- sim_hybrid_dataset(ds, mu = c(Pc = mu, Pe = mu, Hc = mu, He = mu), phi = c(Pc = tk$phi, Pe = tk$phi, Hc = tk$phi, He = tk$phi))
    sets <- list(Pc = list("Pc", seq_along(ds$O_Pc)), Pe = list("Pe", seq_along(ds$O_Pe)), Hcc = list("Hc", sp$c), Hec = list("He", sp$c),
                 Hct = list("Hc", sp$t), Het = list("He", sp$t))
    vapply(sets, function(s) fit_dispersion(x$y[[s[[1]]]][s[[2]]], x$O[[s[[1]]]][s[[2]]], "NB")[["disp"]], numeric(1))
  })
  P <- do.call(rbind, fits)                                          # R x 6: Pc, Pe, Hcc, Hec, Hct, Het
  lg <- log2(P); all6 <- rowSums(P > 0) == 6
  con <- list(total = list(g = c("Pc", "Pe"), l = lg[, "Pc"] - lg[, "Pe"], r = P[, "Pc"] - P[, "Pe"]),
              cis = list(g = c("Hcc", "Hec"), l = lg[, "Hcc"] - lg[, "Hec"], r = P[, "Hcc"] - P[, "Hec"]),
              trans = list(g = c("Pc", "Pe", "Hct", "Het"), l = (lg[, "Pc"] - lg[, "Pe"]) - (lg[, "Hct"] - lg[, "Het"]),
                           r = (P[, "Pc"] - P[, "Pe"]) - (P[, "Hct"] - P[, "Het"])),
              mid = list(g = c("Pc", "Pe", "Hct", "Het"), l = 0.5 * (lg[, "Hct"] + lg[, "Het"]) - 0.5 * (lg[, "Pc"] + lg[, "Pe"]),
                         r = 0.5 * (P[, "Hct"] + P[, "Het"]) - 0.5 * (P[, "Pc"] + P[, "Pe"])))
  do.call(rbind, lapply(names(con), function(k) {
    d <- rowSums(P[, con[[k]]$g, drop = FALSE] > 0) == length(con[[k]]$g); l <- con[[k]]$l
    mse <- function(v) if (length(v) > 1) sd(v) / sqrt(length(v)) else NA_real_
    data.frame(tk, contrast = k, datasets = R, share_defined = mean(d), share_all_positive = mean(all6),
               mean_log2_defined = if (any(d)) mean(l[d]) else NA_real_, mc_se_defined = mse(l[d]),
               mean_log2_all_positive = if (any(all6)) mean(l[all6]) else NA_real_, mc_se_all_positive = mse(l[all6]),
               sd_log2_defined = if (sum(d) > 1) sd(l[d]) else NA_real_, mean_raw_all = mean(con[[k]]$r), mc_se_raw = mse(con[[k]]$r),
               phi_share_zero = mean(P == 0), row.names = NULL)
  }))
})

## ============================================================
## Allele mis-assignment from the parents' minority reads (check MA1)
## ============================================================

## misassign_rates: the per-gene rate at which reads of a cell's own genome are assigned to the other genome, from the single-species cells of the mixed
## parent sample. In a cell of species A, the reads of gene g assigned to genome B (other, m_gi) come from A molecules of g assigned to B, at rate rho_g
## per A read kept (rho = e / (1 - e - d), e the share assigned to B and d the share discarded as ambiguous), and from ambient B molecules captured by the
## droplet. Summed over cells the two cannot be told apart: any split of the B reads into ambient and mis-assigned reads fits the sums. They differ
## within cells. Given the cell's expression rate lambda_gi of the gene, its kept reads c_gi and its mis-assigned reads are independent Poisson counts
## with means lambda_gi and rho_g lambda_gi, while the ambient reads do not depend on the cell's own expression of the gene. With both counts residualized
## on the cell's own library L_i (and an intercept), so that only the gene's own fluctuation between cells remains,
##   Cov(m_g, c_g | L) = rho_g Var(lambda_g | L),   Var(c_g | L) = Var(lambda_g | L) + E[c_g],
## so rho_cov = Cov(m, c | L) / (Var(c | L) - mean(c)), the covariance over the biological variance of the kept reads (the Poisson part removed). It needs
## no ambient profile and is defined where the biological variance is positive. A gene with little biological variance gives an unstable ratio, so the
## genome-wide rate is a ratio of sums over genes, each gene's covariance and biological variance divided by its mean kept count c-bar_g:
##   rho_pool = sum_g Cov_g / c-bar_g / sum_g Bio_g / c-bar_g,
## a weighted mean of the per-gene rates with weights Bio_g / c-bar_g (about phi_g c-bar_g), close to the weights c-bar_g of the kept reads. It fixes the
## total ambient reads A = sum_i M_i - rho_pool sum_g C_g (M_i the cell's B reads, C_g the gene's kept reads over cells), and with the ambient reads
## following the gene profile q of the B cells,
##   rho_prof,g = (S_g - q_g A) / C_g,   S_g the gene's B reads over cells.
## w weights the cells (multinomial counts for a bootstrap replicate). own and other are genes x cells (dense or sparse) with the same rows and columns,
## and q sums to one over the genes. Returns rho_cov, the biological share of the kept reads' variance (bio_share), rho_pool, rho_prof, the ambient total A, and per
## gene the B reads (sum_m), their ambient part (sum_amb = q A) and the kept reads (sum_c), all weighted by w.
misassign_rates <- function(own, other, q, w = rep(1, ncol(own))) {
  stopifnot(identical(dim(own), dim(other)), is.numeric(q), length(q) == nrow(own), all(q >= 0), abs(sum(q) - 1) < 1e-8,
            is.numeric(w), length(w) == ncol(own), all(w >= 0), sum(w) > 3)
  L <- as.numeric(Matrix::colSums(own)); M <- as.numeric(Matrix::colSums(other))
  X <- cbind(1, L); XtWX_inv <- solve(crossprod(X, X * w))
  CW <- own %*% Matrix::Diagonal(x = w)
  CX <- as.matrix(CW %*% X); MX <- as.matrix((other %*% Matrix::Diagonal(x = w)) %*% X)
  nw <- sum(w)
  sum_c <- as.numeric(CW %*% rep(1, ncol(own))); sum_m <- as.numeric(other %*% w)
  cov_cm <- (Matrix::rowSums(CW * other) - rowSums((CX %*% XtWX_inv) * MX)) / (nw - 2)
  var_c <- (Matrix::rowSums(CW * own) - rowSums((CX %*% XtWX_inv) * CX)) / (nw - 2)
  bio <- var_c - sum_c / nw
  rho_cov <- ifelse(bio > 0 & sum_c > 0, cov_cm / bio, NA_real_)
  k <- sum_c > 0; cbar <- sum_c[k] / nw
  rho_pool <- sum(cov_cm[k] / cbar) / sum(bio[k] / cbar)
  A <- sum(w * M) - rho_pool * sum(sum_c)
  list(rho_cov = setNames(rho_cov, rownames(own)), bio_share = ifelse(var_c > 0, pmax(bio, 0) / var_c, NA_real_), rho_pool = rho_pool,
       rho_prof = setNames(ifelse(sum_c > 0, (sum_m - q * A) / sum_c, NA_real_), rownames(own)), A = A,
       sum_m = sum_m, sum_amb = q * A, sum_c = sum_c)
}

## misassign_shift: how far mis-assignment at the rates rho_c (Sc reads assigned to Se, per Sc read kept) and rho_e (Se reads assigned to Sc) moves the
## hybrid's moment estimates of each gene, and their values once it is undone. Given the expression rates of a hybrid cell, every molecule is assigned
## to one allele independently, so the two observed allele counts are independent Poisson counts at the rates
##   r_Hc,obs = r_c + rho_e r_e,   r_He,obs = rho_c r_c + r_e,   i.e. r_obs = A r with A = [[1, rho_e], [rho_c, 1]],
## r the rates of the reads each genome keeps (a share kept that differs by genome thins an allele, which leaves phi, sigma2_v and omega unchanged and
## enters the mean cis contrast as in the parents, so it is left out). The mean rates and the second-moment matrix of the observed rates are estimated
## from the counts on the whole-cell offsets H = L_H / D, which mis-assignment leaves unchanged: mu = sum(y) / sum(H), and the cell averages of
## y_c (y_c - 1), y_e (y_e - 1) and y_c y_e over H^2 (1 - 1 / L_H), the factor of counts drawn within the cell's library L_H. Undoing the assignment
## gives mu = A^-1 mu_obs and E[r r'] = A^-1 E[r_obs r_obs'] A^-T, from which each allele's moment dispersion phi = E[r^2] / mu^2 - 1, the allele
## covariance sigma2_v = E[r_c r_e] / (mu_c mu_e) - 1, sigma2_q = (phi_c + phi_e) / 2 - sigma2_v, and omega = sigma2_q / (sigma2_v + sigma2_q) with both
## truncated at zero, as Appendix D does. yc and ye are genes x cells (the same cells), lib the whole-cell libraries, depth D, rho_c and rho_e one value
## per gene (zero gives the observed values). Returns, per gene, the observed and corrected log2 cis mean and dispersion contrasts, sigma2_v and omega,
## and their differences (corrected minus observed).
misassign_shift <- function(yc, ye, lib, depth, rho_c, rho_e) {
  stopifnot(identical(dim(yc), dim(ye)), is.numeric(lib), length(lib) == ncol(yc), all(lib > 1), is.numeric(depth), depth > 0,
            length(rho_c) == nrow(yc), length(rho_e) == nrow(yc), all(rho_c >= 0), all(rho_e >= 0), all(rho_c * rho_e < 1))
  H <- lib / depth; f <- 1 / (H^2 * (1 - 1 / lib))
  mc <- as.numeric(Matrix::rowSums(yc)) / sum(H); me <- as.numeric(Matrix::rowSums(ye)) / sum(H)
  Mcc <- as.numeric((yc * (yc - 1)) %*% f) / length(H); Mee <- as.numeric((ye * (ye - 1)) %*% f) / length(H)
  Mce <- as.numeric((yc * ye) %*% f) / length(H)
  obs <- .misassign_moments(mc, me, Mcc, Mee, Mce)
  det <- 1 - rho_c * rho_e
  tc <- (mc - rho_e * me) / det; te <- (me - rho_c * mc) / det
  Tcc <- (Mcc - 2 * rho_e * Mce + rho_e^2 * Mee) / det^2
  Tee <- (Mee - 2 * rho_c * Mce + rho_c^2 * Mcc) / det^2
  Tce <- ((1 + rho_c * rho_e) * Mce - rho_c * Mcc - rho_e * Mee) / det^2
  corr <- .misassign_moments(tc, te, Tcc, Tee, Tce)
  out <- data.frame(gene = rownames(yc), setNames(obs, paste0(names(obs), "_obs")), setNames(corr, paste0(names(corr), "_cor")), row.names = NULL)
  for (k in names(obs)) out[[paste0("d_", k)]] <- corr[[k]] - obs[[k]]
  out
}

## .misassign_moments: the quantities misassign_shift() reports, from the mean rates of the two alleles and the second moments of their rates (observed
## or with the mis-assignment undone): the log2 cis contrasts of the mean and of the moment dispersion, sigma2_v and omega (Appendix D, both variances
## truncated at zero).
.misassign_moments <- function(mc, me, Mcc, Mee, Mce) {
  pc <- Mcc / mc^2 - 1; pe <- Mee / me^2 - 1; sv <- Mce / (mc * me) - 1; sq <- (pc + pe) / 2 - sv
  ok <- mc > 0 & me > 0; okd <- ok & pc > 0 & pe > 0
  cm <- cd <- rep(NA_real_, length(mc)); cm[ok] <- log2(mc[ok] / me[ok]); cd[okd] <- log2(pc[okd] / pe[okd])
  data.frame(cis_mean = cm, cis_disp = cd,
             sigma2_v = ifelse(ok, sv, NA_real_),
             omega = ifelse(ok & pmax(sv, 0) + pmax(sq, 0) > 0, pmax(sq, 0) / (pmax(sv, 0) + pmax(sq, 0)), NA_real_))
}

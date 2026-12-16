###############################################################
### sign_boot_test.R
### P1: the pipeline's bootstrap sign test (sign_boot_p()) for the log2 mean contrast and every dispersion-family contrast (phi, alpha, beta, kappa, on the
### log2 and raw scales): its type I error near zero dispersion and at low counts, its power, the cost of counting ties and undefined replicates on the null
### side, and the leak of a mean difference into the dispersion tests. The procedure under test (sign_boot_cell(), sign_boot_p()):
###   1. Observed fits: a failed fit gives no dispersion contrast; a zero phi gives no log2 estimate, while the raw estimate stands; the mean contrasts need a
###      positive mean in every group. P1 tests the log2 dispersion contrast at an observed zero too (the pipeline does not; log2_estimate gives the share of
###      datasets the pipeline tests).
###   2. Bootstrap: resample cells (each parent; the undivided hybrid cells, a copy keeping its cis or trans membership), refit every group, compute the
###      contrast per replicate with +-Inf allowed on log2, a failed refit counting as zero dispersion and an all-zero resampled group as zero mean.
###   3. Interval: the 2.5% and 97.5% percentiles of the replicates.
###   4. p = min(1, 2 (1 + n0) / (1 + B)), n0 the replicates on the null side of zero (opposite the observed sign), ties and undefined values (0/0,
###      +Inf - Inf) counted on the null side. The observed sign is that of the log2 contrast (+-Inf allowed), or of the raw contrast when the log2 value
###      is undefined.
### Measured, at the observed depths (Section 1 checkpoint, offsets of Section 2 by library_offsets(); stand-in offsets otherwise) and 1000 or 2000 cells per
### group:
###   type I error at 0.05 and 0.01 when every group is Poisson (phi = 0) or shares a small dispersion (0.01, 0.03, 0.1, and 0.5 below), at mean counts of
###   0.2, 1 and 5 per parental cell, for the total, cis and trans contrasts of every quantity, the log2 mean included;
###   the log2 mean at low counts (0.005 and 0.02 per parental cell, where a group's counts can all be zero in the data or in a replicate), Poisson or at
###   phi 0.1, and with equal means and unequal dispersions (the dispersion effect cells below);
###   power when one group's phi is 1.5 or 2 times the others' (effect on Pc, which moves total and trans, or on the Sc allele, which moves cis and
###   trans), under the pipeline's rule and under a variant that splits ties and drops undefined replicates (the cost of counting them on the null side);
###   with equal means these cells give the type I error of the mean test under unequal dispersions;
###   the leak: equal dispersions (phi 0.1 or 0.5) and a twofold mean difference (on Pc, moving the total and trans means, or on the Sc allele, moving the
###   cis and trans means) under gamma, lognormal and bimodal expression factors (sim_pos_factor(), a shared and a private part for the two alleles), against
###   the null of the same family with equal means: the rejection rate of the phi and alpha contrasts, whose truth stays zero, is the leak of the mean
###   difference into the dispersion tests (the burst size and kappa contrasts truly change with the mean);
###   the coverage of the percentile interval, the share of datasets with a contrast and with a log2 estimate, and the shares of tied and undefined
###   replicates.
### Blocks (P1.RUN): INPUTS writes sign_boot_inputs.rda for the cluster array (cluster/scripts/sign_boot_grid.R, cluster/submit/sign_boot.sub); LOCAL runs
### a reduced grid here (P1_local, status "reduced"); MERGE reads the array outputs and writes P1, results/checks/P1_sign_boot.csv and
### figures/extra/check_P1_sign_boot.pdf. Both hybrid alleles of a cell share one allele offset and carry no library split error, so the split correction is
### not part of this test. MERGE needs outputs that cover every cell of the current grid (the Nov 20 outputs cover the first 72 cells without the mean
### statistics, so the array reruns in full) and reads burst size as beta, also from outputs that name it zeta.
###############################################################
library(here); source(here("R", "setup.R")); source(here("R", "functions_checks.R"))
library(parallel)

CHECK.SCRIPT <- "analysis/checks/sign_boot_test.R"
CORES        <- if (.Platform$OS.type == "windows") 1 else max(1, detectCores() - 1)   # mclapply forks, so Windows runs on one core
SEED.P1      <- 9200
if (!exists("P1.RUN")) P1.RUN <- c("INPUTS", "LOCAL", "MERGE")
if (!exists("P1.B"))       P1.B       <- 499   # bootstrap replicates per dataset (smallest p 2 / 500 = 0.004)
if (!exists("P1.R.NULL"))  P1.R.NULL  <- 500   # datasets per null cell (binomial SE 0.010 at 0.05)
if (!exists("P1.R.ALT"))   P1.R.ALT   <- 200   # datasets per power cell
if (!exists("P1.R.LEAK"))  P1.R.LEAK  <- 300   # datasets per non-gamma null cell and per mean-effect (leak) cell (binomial SE 0.013 at 0.05)
if (!exists("P1.LOCAL.R")) P1.LOCAL.R <- 40; if (!exists("P1.LOCAL.B")) P1.LOCAL.B <- 199   # reduced local run; a value set before sourcing is kept
set.seed(SEED.SECTION + 28)

## ---- Observed depths ----
P1.POOLS <- if (file.exists(ckpt_path(1))) local({
  e <- new.env(); load(ckpt_path(1), envir = e)
  o <- lapply(library_offsets(colSums(e$MIX.SC), colSums(e$MIX.SE), colSums(e$HYB.SC), colSums(e$HYB.SE))$expos, unname)
  list(O_Pc = o$Pc, O_Pe = o$Pe, O_H = o$Hc, source = "observed")   # O_H: Sc allele offset
}) else local({ p <- check_design_pools(env = new.env()); list(O_Pc = p$O_Pc, O_Pe = p$O_Pe, O_H = p$O_H, source = "stand-in") })
cat(sprintf("P1 depths: %s (Pc %d, Pe %d, hybrid %d cells in the pools)\n", P1.POOLS$source, length(P1.POOLS$O_Pc), length(P1.POOLS$O_Pe), length(P1.POOLS$O_H)))

## ---- The grid: null cells (every true contrast zero), power cells, low-count cells for the mean, and the leak cells ----
## The first 72 cells are those of the Nov 20 run, in the same order with the same streams (gamma factors, no mean effect); the low-count, non-gamma null and
## leak cells follow.
P1.GRID <- rbind(
  transform(expand.grid(N = c(1000, 2000), mean = c(0.2, 1, 5), phi = c(0, 0.01, 0.03, 0.1), ratio = 1, target = "none", family = "gamma", mean_ratio = 1,
                        mean_target = "none", stringsAsFactors = FALSE), R = P1.R.NULL),
  transform(expand.grid(N = c(1000, 2000), mean = c(0.2, 1, 5), phi = c(0.03, 0.1), ratio = c(1.5, 2), target = c("total", "cis"), family = "gamma", mean_ratio = 1,
                        mean_target = "none", stringsAsFactors = FALSE), R = P1.R.ALT),
  ## low counts for the mean test: Poisson or phi 0.1, equal means, with equal or unequal dispersions
  transform(expand.grid(N = c(1000, 2000), mean = c(0.005, 0.02), phi = c(0, 0.1), ratio = 1, target = "none", family = "gamma", mean_ratio = 1, mean_target = "none",
                        stringsAsFactors = FALSE), R = P1.R.NULL),
  transform(expand.grid(N = c(1000, 2000), mean = c(0.005, 0.02), phi = 0.1, ratio = 2, target = c("total", "cis"), family = "gamma", mean_ratio = 1, mean_target = "none",
                        stringsAsFactors = FALSE), R = P1.R.ALT),
  ## nulls of each family at phi 0.1 and 0.5 (gamma at 0.1 is above), then the leak: the same with a twofold mean difference
  subset(transform(expand.grid(N = c(1000, 2000), mean = c(0.2, 1, 5), phi = c(0.1, 0.5), ratio = 1, target = "none", family = c("gamma", "lognormal", "bimodal"),
                               mean_ratio = 1, mean_target = "none", stringsAsFactors = FALSE), R = P1.R.LEAK), !(family == "gamma" & phi == 0.1)),
  transform(expand.grid(N = c(1000, 2000), mean = c(0.2, 1, 5), phi = c(0.1, 0.5), ratio = 1, target = "none", family = c("gamma", "lognormal", "bimodal"),
                        mean_ratio = 2, mean_target = c("total", "cis"), stringsAsFactors = FALSE), R = P1.R.LEAK))
rownames(P1.GRID) <- NULL
P1.GRID$task <- seq_len(nrow(P1.GRID))
P1.STREAMS <- check_streams(nrow(P1.GRID), SEED.P1)

if ("INPUTS" %in% P1.RUN) {
  save(P1.GRID, P1.B, P1.POOLS, P1.STREAMS, file = file.path(INPUT.DIR, "sign_boot_inputs.rda"))
  cat(sprintf("Saved sign_boot_inputs.rda: %d cells, %d datasets, B = %d\n", nrow(P1.GRID), sum(P1.GRID$R), P1.B))
}

## ---- Reduced local run: Poisson and small-phi nulls, one power cell, one low-count mean cell and one leak cell with its null, at 1000 cells ----
if ("LOCAL" %in% P1.RUN) {
  LOC <- P1.GRID[P1.GRID$N == 1000 & P1.GRID$family == "gamma" & P1.GRID$mean_ratio == 1 &
                   ((P1.GRID$mean == 1 & P1.GRID$target == "none" & P1.GRID$phi %in% c(0, 0.03)) | (P1.GRID$mean == 1 & P1.GRID$target == "total" & P1.GRID$phi == 0.1 & P1.GRID$ratio == 2) |
                    (P1.GRID$mean == 0.005 & P1.GRID$target == "none" & P1.GRID$phi == 0)), ]
  LOC <- rbind(LOC, P1.GRID[P1.GRID$N == 1000 & P1.GRID$mean == 1 & P1.GRID$phi == 0.5 & P1.GRID$family == "lognormal" & P1.GRID$mean_target %in% c("none", "total"), ])
  LOC$R <- P1.LOCAL.R
  t0 <- Sys.time()
  P1.LOCAL <- do.call(rbind, mclapply(seq_len(nrow(LOC)), sign_boot_cell, grid = LOC, pools = P1.POOLS, B = P1.LOCAL.B, streams = P1.STREAMS[LOC$task],
                                      mc.cores = CORES, mc.preschedule = FALSE))
  cat(sprintf("P1 local: %d cells x %d datasets x %d replicates in %.1f min\n", nrow(LOC), P1.LOCAL.R, P1.LOCAL.B, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  print(P1.LOCAL[P1.LOCAL$quantity %in% c("phi", "kappa", "mean") & P1.LOCAL$scale == "log2", c("mean", "phi", "family", "target", "ratio", "mean_target", "mean_ratio", "contrast",
                                                                                                    "quantity", "tested", "log2_estimate", "reject_05", "reject_05_split", "coverage", "tie_share", "undefined_share")],
        digits = 3, row.names = FALSE)
  P1.LOCAL.HL <- P1.LOCAL[P1.LOCAL$quantity %in% c("phi", "mean") & P1.LOCAL$scale == "log2", ]
  check_save("P1_local", P1.LOCAL, "reduced",
             headline = sprintf("%s mean %g phi %g, %s x%g, mean %s x%g: %s.%s.log2 reject at 0.05 %.3f (SE %.3f), ties split %.3f", P1.LOCAL.HL$family, P1.LOCAL.HL$mean,
                                P1.LOCAL.HL$phi, P1.LOCAL.HL$target, P1.LOCAL.HL$ratio, P1.LOCAL.HL$mean_target, P1.LOCAL.HL$mean_ratio, P1.LOCAL.HL$contrast,
                                P1.LOCAL.HL$quantity, P1.LOCAL.HL$reject_05, P1.LOCAL.HL$reject_05_se, P1.LOCAL.HL$reject_05_split),
             mc_error = sprintf("binomial SE over %d datasets; %d replicates per dataset", P1.LOCAL.R, P1.LOCAL.B), script = CHECK.SCRIPT)
}

## ---- The array outputs ----
if ("MERGE" %in% P1.RUN) {
  P1.FILES <- list.files(OUTPUT.DIR, "^sign_boot_output_[0-9]+of[0-9]+\\.rda$", full.names = TRUE)
  if (!length(P1.FILES)) {
    check_save("P1", NULL, "not run", headline = "no sign_boot_output files in OUTPUT.DIR (cluster job pending)", script = CHECK.SCRIPT)
  } else {
    P1 <- list(); for (f in P1.FILES) { e <- new.env(); load(f, envir = e); P1[[f]] <- e$P1.PART }
    P1 <- do.call(rbind, P1); rownames(P1) <- NULL
    P1$quantity[P1$quantity == "zeta"] <- "beta"                                       # outputs written before the rename of burst size
    stopifnot("sign_boot outputs do not cover every cell of the inputs" = setequal(unique(P1$task), P1.GRID$task))
    write.csv(P1, file.path(CHECK.DIR, "P1_sign_boot.csv"), row.names = FALSE)
    GAM <- P1$family == "gamma" & P1$mean_ratio == 1
    ## Nulls of the dispersion family: gamma factors, every group the same
    NUL <- P1[GAM & P1$target == "none" & P1$quantity != "mean", ]
    ## Power at mean counts 0.2, 1 and 5: the contrasts the effect moves, the effect on Pc for total and trans and on the Sc allele for cis
    POW <- P1[GAM & P1$quantity != "mean" & P1$mean %in% c(0.2, 1, 5) & ((P1$target == "total" & P1$contrast %in% c("total", "trans")) | (P1$target == "cis" & P1$contrast == "cis")), ]
    ## The log2 mean test: every gamma cell without a mean effect, equal means with equal or unequal dispersions
    MNUL <- P1[GAM & P1$quantity == "mean", ]
    ## The leak: a mean effect with equal dispersions, against the null of the same family, depth, mean count and phi (phi and alpha, whose truth is zero)
    FNUL <- P1[P1$target == "none" & P1$mean_ratio == 1 & P1$phi %in% c(0.1, 0.5) & P1$mean %in% c(0.2, 1, 5), ]
    LEAK <- merge(P1[P1$mean_ratio > 1 & P1$quantity %in% c("phi", "alpha"), ],
                  FNUL[, c("N", "mean", "phi", "family", "contrast", "quantity", "scale", "reject_05", "reject_05_se")], by = c("N", "mean", "phi", "family", "contrast", "quantity", "scale"),
                  suffixes = c("", "_null"))
    LEAK$excess_05 <- LEAK$reject_05 - LEAK$reject_05_null; LEAK$excess_05_se <- sqrt(LEAK$reject_05_se^2 + LEAK$reject_05_se_null^2)
    LEAK$moved <- (LEAK$mean_target == "total" & LEAK$contrast %in% c("total", "trans")) | (LEAK$mean_target == "cis" & LEAK$contrast %in% c("cis", "trans"))
    write.csv(LEAK, file.path(CHECK.DIR, "P1_leak.csv"), row.names = FALSE)
    hl_null <- vapply(split(NUL, paste(NUL$contrast, NUL$quantity, NUL$scale)), function(d)
      sprintf("%s %s %s null: type I at 0.05 from %.3f to %.3f (largest at phi %g, mean %g, N %d), above 0.05 + 2 SE in %d of %d cells", d$contrast[1], d$quantity[1], d$scale[1],
              min(d$reject_05), max(d$reject_05), d$phi[which.max(d$reject_05)], d$mean[which.max(d$reject_05)], d$N[which.max(d$reject_05)],
              sum(d$reject_05 > 0.05 + 2 * d$reject_05_se, na.rm = TRUE), nrow(d)), "")
    hl_pow <- vapply(split(POW, paste(POW$contrast, POW$quantity, POW$scale)), function(d)
      sprintf("%s %s %s power at 0.05: median %.3f (ties on the null side) against %.3f (ties split); largest loss %.3f", d$contrast[1], d$quantity[1], d$scale[1],
              median(d$reject_05), median(d$reject_05_split), max(d$reject_05_split - d$reject_05)), "")
    hl_mean <- vapply(split(MNUL, MNUL$contrast), function(d)
      sprintf("%s log2 mean, equal means (equal or unequal phi): type I at 0.05 from %.3f to %.3f (largest at mean %g, phi %g, %s x%g, N %d), above 0.05 + 2 SE in %d of %d cells; tested share at mean count 0.005: %.2f to %.2f",
              d$contrast[1], min(d$reject_05, na.rm = TRUE), max(d$reject_05, na.rm = TRUE), d$mean[which.max(d$reject_05)], d$phi[which.max(d$reject_05)], d$target[which.max(d$reject_05)],
              d$ratio[which.max(d$reject_05)], d$N[which.max(d$reject_05)], sum(d$reject_05 > 0.05 + 2 * d$reject_05_se, na.rm = TRUE), sum(is.finite(d$reject_05)),
              min(d$tested[d$mean == 0.005]), max(d$tested[d$mean == 0.005])), "")
    FN <- FNUL[FNUL$quantity %in% c("phi", "mean") & FNUL$scale == "log2" & FNUL$family != "gamma", ]
    hl_fam <- vapply(split(FN, paste(FN$family, FN$contrast, FN$quantity)), function(d)
      sprintf("%s %s log2 %s null: type I at 0.05 up to %.3f (SE %.3f), above 0.05 + 2 SE in %d of %d cells", d$family[1], d$contrast[1], d$quantity[1], max(d$reject_05),
              d$reject_05_se[which.max(d$reject_05)], sum(d$reject_05 > 0.05 + 2 * d$reject_05_se, na.rm = TRUE), nrow(d)), "")
    LK <- LEAK[LEAK$moved & LEAK$quantity == "phi", ]
    hl_leak <- vapply(split(LK, paste(LK$family, LK$contrast, LK$scale)), function(d)
      sprintf("leak, %s %s phi %s, twofold mean: type I at 0.05 from %.3f to %.3f against %.3f to %.3f in the null; largest excess %.3f (SE %.3f) at mean %g, phi %g, N %d",
              d$family[1], d$contrast[1], d$scale[1], min(d$reject_05), max(d$reject_05), min(d$reject_05_null), max(d$reject_05_null), max(d$excess_05),
              d$excess_05_se[which.max(d$excess_05)], d$mean[which.max(d$excess_05)], d$phi[which.max(d$excess_05)], d$N[which.max(d$excess_05)]), "")
    check_save("P1", list(cells = P1, leak = LEAK, grid = P1.GRID, settings = list(B = P1.B, pools = P1.POOLS$source)), "run", headline = c(hl_null, hl_pow, hl_mean, hl_fam, hl_leak),
               mc_error = sprintf("binomial SE over %d datasets per null cell, %d per power cell and %d per non-gamma null and leak cell (excess: SE of the difference of two rates); %d replicates per dataset",
                                  P1.R.NULL, P1.R.ALT, P1.R.LEAK, P1.B), script = CHECK.SCRIPT)

    ## Figure (figures/extra/check_P1_sign_boot.pdf). Page 1: type I error at 0.05 against the common phi (0 = Poisson), one panel per contrast (rows) and
    ## quantity-scale (columns), a line per mean count of 0.2, 1 and 5 (single-hue ramp), solid at 2000 cells and dashed at 1000, the nominal 0.05 dashed
    ## grey. Page 2: power at 0.05 against the effect ratio at phi 0.1 and 2000 cells, solid under the pipeline's rule and dashed with ties split.
    QS <- c("phi.log2", "phi.raw", "beta.log2", "beta.raw", "kappa.log2", "kappa.raw")
    MC <- setNames(colorRampPalette(c("#9ECAE1", "#08306B"))(3), c(0.2, 1, 5))
    fig_pdf("extra/check_P1_sign_boot.pdf", 2.6 * length(QS), 2.6 * 3 + 0.6)
    par(mfrow = c(3, length(QS)), mar = c(3.6, 3.8, 2.2, 0.6), mgp = c(2.1, 0.6, 0), cex.axis = 0.8)
    PH <- sort(unique(NUL$phi))
    for (cn in c("total", "cis", "trans")) for (qs in QS) {
      d <- NUL[NUL$contrast == cn & paste(NUL$quantity, NUL$scale, sep = ".") == qs, ]
      plot(NA, xlim = c(1, length(PH)), ylim = c(0, max(0.1, d$reject_05 + d$reject_05_se, na.rm = TRUE)), xaxt = "n", xlab = "common phi", ylab = "type I error at 0.05",
           main = sprintf("%s, %s", cn, qs), cex.main = 0.85, las = 1)
      axis(1, at = seq_along(PH), labels = PH); abline(h = 0.05, lty = 2, col = COLOR.GREY[["mid"]])
      for (m in names(MC)) for (n in c(1000, 2000)) { s <- d[d$mean == as.numeric(m) & d$N == n, ]; s <- s[order(s$phi), ]
        lines(match(s$phi, PH), s$reject_05, col = MC[[m]], lty = if (n == 2000) 1 else 2, lwd = 1.5) }
    }
    par(mfrow = c(3, length(QS)))
    for (cn in c("total", "cis", "trans")) for (qs in QS) {
      d <- POW[POW$contrast == cn & paste(POW$quantity, POW$scale, sep = ".") == qs & POW$phi == 0.1 & POW$N == 2000, ]
      plot(NA, xlim = c(1.5, 2), ylim = c(0, 1), xlab = "effect ratio", ylab = "power at 0.05", main = sprintf("%s, %s", cn, qs), cex.main = 0.85, las = 1)
      for (m in names(MC)) { s <- d[d$mean == as.numeric(m), ]; s <- s[order(s$ratio), ]
        lines(s$ratio, s$reject_05, col = MC[[m]], lwd = 1.5); lines(s$ratio, s$reject_05_split, col = MC[[m]], lwd = 1.5, lty = 2) }
    }
    ## Page 3: the leak. Type I error at 0.05 of the log2 phi contrasts against the mean count at 2000 cells, one panel per contrast (rows) and family
    ## (columns), a colour per phi; dotted the null of the family (equal means), solid a twofold mean on Pc (moves total and trans), dashed on the Sc allele
    ## (moves cis and trans).
    PC <- setNames(c("#6F97D9", "#132057"), c(0.1, 0.5)); MM <- c(0.2, 1, 5)
    par(mfrow = c(3, 3))
    for (cn in c("total", "cis", "trans")) for (fm in c("gamma", "lognormal", "bimodal")) {
      d <- LEAK[LEAK$contrast == cn & LEAK$family == fm & LEAK$quantity == "phi" & LEAK$scale == "log2" & LEAK$N == 2000, ]
      plot(NA, xlim = c(1, 3), ylim = c(0, max(0.1, d$reject_05, d$reject_05_null, na.rm = TRUE)), xaxt = "n", xlab = "mean count per parental cell",
           ylab = "type I error at 0.05", main = sprintf("%s, %s, log2 phi", cn, fm), cex.main = 0.85, las = 1)
      axis(1, at = 1:3, labels = MM); abline(h = 0.05, lty = 2, col = COLOR.GREY[["mid"]])
      for (ph in names(PC)) for (tg in c("total", "cis")) { s <- d[d$phi == as.numeric(ph) & d$mean_target == tg, ]; s <- s[order(s$mean), ]
        lines(match(s$mean, MM), s$reject_05, col = PC[[ph]], lty = if (tg == "total") 1 else 2, lwd = 1.5)
        if (tg == "total") lines(match(s$mean, MM), s$reject_05_null, col = PC[[ph]], lty = 3, lwd = 1.5) }
    }
    ## Page 4: the log2 mean test with equal means. Type I error at 0.05 against the mean count (log scale), one panel per contrast; filled circles every
    ## group at one phi, open triangles a dispersion effect on Pc, open squares on the Sc allele; grey at 1000 cells, black at 2000.
    par(mfrow = c(1, 3))
    for (cn in c("total", "cis", "trans")) {
      d <- MNUL[MNUL$contrast == cn & is.finite(MNUL$reject_05), ]
      plot(d$mean, d$reject_05, log = "x", pch = c(none = 16, total = 2, cis = 0)[d$target], col = ifelse(d$N == 2000, COLOR.ACCENT, COLOR.GREY[["mid"]]),
           ylim = c(0, max(0.1, d$reject_05 + d$reject_05_se)), xlab = "mean count per parental cell", ylab = "type I error at 0.05", main = sprintf("%s, log2 mean", cn),
           cex.main = 0.85, las = 1)
      abline(h = 0.05, lty = 2, col = COLOR.GREY[["mid"]])
    }
    dev.off()
  }
}

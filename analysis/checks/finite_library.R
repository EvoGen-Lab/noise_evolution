###############################################################
### finite_library.R
### FL1: the finite-library bias of the dispersion fits at the observed libraries, for the most highly expressed genes. Every fit is offset by the cell's
### observed library, which holds the gene's own count, so the fit falls below phi. Section 1.2 reports the closed-form floor (1 + phi) / L_eff
### (finite_library_floor()) for a gene sample (FINITE.LIB); the floor leaves out the compositional term of the gene's own share of its library, which grows
### with the mean count. FL1 sizes the whole bias by simulation for the top genes of FINITE.LIB: each gene and group is simulated FL1.R times at its fitted
### rate and dispersion on the group's observed offset libraries (L for a parent, L_Hc or L_He for a hybrid allele), with the gene's count inside the
### simulated library, and fitted on the observed offsets and on the true offsets (finite_library_task()). Reported per gene and group: the bias, its SE,
### bias / SD of the fit, the floor and bias / floor; per group the median and largest bias / SD and relative bias; per allele against its parent the log2
### shift that the bias puts into their log2 dispersion contrast, against the dispersion margin log2(1.15).
### Needs the Section 1 checkpoint (MIX.SC, MIX.SE, HYB.SC, HYB.SE, DEPTH.REF, FINITE.LIB). Runs locally; no cluster output.
### Writes results/checks/FL1_genes.csv, FL1.rds and a row in summary.csv.
###############################################################
library(here); source(here("R", "setup.R")); source(here("R", "functions_checks.R"))
library(parallel)

CHECK.SCRIPT <- "analysis/checks/finite_library.R"
CORES <- if (.Platform$OS.type == "windows") 1 else max(1, detectCores() - 1)   # mclapply forks, so Windows runs on one core
if (!exists("FL1.R"))   FL1.R   <- 200   # simulated datasets per gene and group
if (!exists("FL1.TOP")) FL1.TOP <- 50    # the top genes of FINITE.LIB to simulate
set.seed(SEED.SECTION + 61)

stopifnot("finite_library.R needs the Section 1 checkpoint" = file.exists(ckpt_path(1)))
load(ckpt_path(1))      # MIX.SC, MIX.SE, HYB.SC, HYB.SE, DEPTH.REF, FINITE.LIB
stopifnot("the Section 1 checkpoint holds no FINITE.LIB; rerun Section 1" = exists("FINITE.LIB"))

## The offset libraries of Section 2: a parent's library and each hybrid allele's own genome library, over the reference depth D
FL1.LIBS <- list(Pc = colSums(MIX.SC), Pe = colSums(MIX.SE), Hc = colSums(HYB.SC), He = colSums(HYB.SE))

## Tasks: the top genes of FINITE.LIB in every group with a positive dispersion, at the fitted per-genome rate mu = mean count / mean offset and phi
FL1.TASKS <- local({
  tg <- FINITE.LIB$genes[FINITE.LIB$genes$top, , drop = FALSE]
  tg <- head(tg[order(-rowMeans(as.matrix(tg[, paste0(names(FL1.LIBS), ".mbar")]))), , drop = FALSE], FL1.TOP)
  rows <- lapply(names(FL1.LIBS), function(k) data.frame(gene = tg$gene, group = k, mbar = tg[[paste0(k, ".mbar")]],
                                                         mu = tg[[paste0(k, ".mbar")]] / mean(FL1.LIBS[[k]] / DEPTH.REF), phi = tg[[paste0(k, ".phi")]]))
  tk <- do.call(rbind, rows); tk[is.finite(tk$phi) & tk$phi > 0 & is.finite(tk$mu) & tk$mu > 0, , drop = FALSE]
})
rownames(FL1.TASKS) <- NULL
cat(sprintf("FL1: %d gene-group tasks (%d genes), %d datasets each\n", nrow(FL1.TASKS), length(unique(FL1.TASKS$gene)), FL1.R))

## Every task draws from its own stream, so the results do not depend on the number of cores
FL1.STREAMS <- check_streams(nrow(FL1.TASKS), SEED.SECTION + 62)
t0 <- Sys.time()
FL1.GENES <- do.call(rbind, mclapply(seq_len(nrow(FL1.TASKS)), finite_library_task, tasks = FL1.TASKS, libs = FL1.LIBS, depth = DEPTH.REF, R = FL1.R,
                                     streams = FL1.STREAMS, mc.cores = CORES, mc.preschedule = FALSE))
cat(sprintf("FL1 simulations: %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
FL1.GENES$bias_over_sd    <- FL1.GENES$bias / FL1.GENES$sd_phi_oracle
FL1.GENES$relative_bias   <- FL1.GENES$bias / FL1.GENES$phi
FL1.GENES$bias_over_floor <- -FL1.GENES$bias / FL1.GENES$floor

## Per group, and per allele against its parent: the log2 shift log2(1 + bias_allele / phi_allele) - log2(1 + bias_parent / phi_parent) of each gene
FL1.GROUPS <- do.call(rbind, lapply(split(FL1.GENES, FL1.GENES$group), function(d)
  data.frame(group = d$group[1], tasks = nrow(d), median_bias_over_sd = median(d$bias_over_sd), max_abs_bias_over_sd = max(abs(d$bias_over_sd)),
             median_relative_bias = median(d$relative_bias), min_relative_bias = min(d$relative_bias), median_bias_over_floor = median(d$bias_over_floor))))
FL1.PAIRS <- do.call(rbind, lapply(list(Hc_vs_Pc = c("Hc", "Pc"), He_vs_Pe = c("He", "Pe")), function(p) {
  a <- FL1.GENES[FL1.GENES$group == p[1], ]; b <- FL1.GENES[FL1.GENES$group == p[2], ]; g <- intersect(a$gene, b$gene)
  sh <- log2(1 + a$relative_bias[match(g, a$gene)]) - log2(1 + b$relative_bias[match(g, b$gene)])
  data.frame(comparison = paste(p, collapse = "_vs_"), genes = length(g), median_log2_shift = median(sh), min_log2_shift = min(sh),
             share_beyond_quarter_margin = mean(abs(sh) > 0.25 * log2(1.15)))
}))
rownames(FL1.GROUPS) <- rownames(FL1.PAIRS) <- NULL
print(FL1.GROUPS, digits = 3, row.names = FALSE); print(FL1.PAIRS, digits = 3, row.names = FALSE)
dir.create(CHECK.DIR, recursive = TRUE, showWarnings = FALSE)
write.csv(FL1.GENES, file.path(CHECK.DIR, "FL1_genes.csv"), row.names = FALSE)
check_save("FL1", list(genes = FL1.GENES, groups = FL1.GROUPS, pairs = FL1.PAIRS, R = FL1.R), "run",
           headline = c(sprintf("%s: median bias / SD %.3f (largest |bias| / SD %.3f), median relative bias %.4f, median bias / floor %.2f", FL1.GROUPS$group,
                                FL1.GROUPS$median_bias_over_sd, FL1.GROUPS$max_abs_bias_over_sd, FL1.GROUPS$median_relative_bias, FL1.GROUPS$median_bias_over_floor),
                        sprintf("%s: median log2 shift %.4f, most negative %.4f, share beyond a quarter of log2(1.15) %.3f", FL1.PAIRS$comparison,
                                FL1.PAIRS$median_log2_shift, FL1.PAIRS$min_log2_shift, FL1.PAIRS$share_beyond_quarter_margin)),
           mc_error = sprintf("paired SE per task (bias_se); median %.2g", median(FL1.GENES$bias_se)), script = CHECK.SCRIPT)

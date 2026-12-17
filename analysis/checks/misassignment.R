###############################################################
### misassignment.R
### MA1: the rate at which reads are assigned to the wrong genome, from the minority reads of the single-species cells of the mixed parent sample,
### and how far mis-assignment at those rates moves the hybrid's allele estimates.
### In the hybrid, a read assigned to the other allele mixes the two alleles: the observed Hc count holds Sc molecules kept by Sc and Se molecules
### assigned to Sc. The mixing pulls the cis contrasts of the mean and the dispersion toward zero, adds to the allele covariance and lowers omega,
### and the hybrid has it but the parents do not. Reads that map to both genomes and are discarded only thin each allele, which leaves phi unchanged
### and enters the mean contrasts of the hybrid and the parents alike; that loss is not what MA1 measures.
### The parents were sequenced as one mixed sample, so a pure Sc cell's reads assigned to Se come from Sc molecules assigned to Se and from ambient Se
### molecules. Summed over cells the two cannot be told apart, but within cells the mis-assigned reads follow the cell's own expression of the gene and
### the ambient reads do not. misassign_rates() gives two estimates of the rate rho_c (per Sc read kept): rho_cov, the covariance between cells of a
### gene's Se and Sc reads over the biological variance of its Sc reads, both residualized on the cell's library, which needs no ambient profile; and
### rho_prof, which fixes the total ambient reads from the pooled rho_cov and gives each gene the reads beyond its share of the ambient, the ambient
### following the gene profile of the Se cells. rho_prof is the more precise and is the main estimate; their agreement checks the ambient profile. The
### Se cells give rho_e the same way. Each rate gets a cell bootstrap interval.
### misassign_shift() then undoes mis-assignment at these rates in the hybrid's allele counts and reports, per gene, the change in the log2 cis contrasts
### of the mean and of the moment dispersion, in sigma2_v and in omega, at the point estimates and at the upper 97.5% bounds of the rates.
### Cells: chosen from the raw matrices before Section 1 removes any cell, since Section 1 drops the cells whose minority fraction passes
### MINORITY.FRAC.THRESHOLD as cross-species cells, and with them the singlets that carry the most ambient or mis-assigned reads. A cell belongs to the
### species with more of its reads (mitochondrial rows left out); it is kept as a singlet when its minority fraction lies below the density valley
### between the ambient and the cross-species modes (minority_frac_valley(), or MA1.FRAC.MAX when set) and its own library reaches the smallest
### library of that species' cells in checkpoint 1, which leaves out droplets too small to pass the Section 1 filters. A cell absent from the other
### genome's raw matrix has no recorded minority reads; the main estimate uses the cells present in both matrices. A second estimate adds the absent cells' own reads to the denominator with no minority
### reads, keeping the shared cells' ambient estimate, which is the rate if absence means no minority reads; the two bracket the rate if absence means
### few minority reads.
### Needs the raw parent count matrices (data/single_cell/MixSc_..., MixSe_...) and the Section 1 checkpoint (MIX.SC, MIX.SE, HYB.SC, HYB.SE, LIB.HYB,
### DEPTH.REF, GENE.QC). Runs locally. Writes results/checks/MA1_genes.csv, MA1.rds, figures/extra/MA1_misassignment.pdf and a row in summary.csv.
###############################################################
library(here); source(here("R", "setup.R")); source(here("R", "functions_checks.R"))
library(Matrix)

CHECK.SCRIPT <- "analysis/checks/misassignment.R"
if (!exists("MA1.B"))       MA1.B       <- 200   # cell bootstrap replicates of the rates
if (!exists("MA1.MIN.OWN")) MA1.MIN.OWN <- 200   # own-genome reads a gene needs in the cells of a species for its rate to be reported
if (!exists("MA1.MIN.CELLS")) MA1.MIN.CELLS <- 50 # singlet cells a species needs in both raw matrices for its rates to be estimated
MA1.SECTION1.FRAC <- 0.005                         # MINORITY.FRAC.THRESHOLD of Section 1, above which it removes a cell, for the report only
set.seed(SEED.SECTION + 65)

stopifnot("misassignment.R needs the Section 1 checkpoint" = file.exists(ckpt_path(1)))
MA1.RAW.FILES <- setNames(file.path(SC.DIR, c("MixSc_for_genes_percell_pergene_count.csv", "MixSe_for_genes_percell_pergene_count.csv")), c("Sc", "Se"))
stopifnot("misassignment.R needs the raw parent count matrices in data/single_cell" = all(file.exists(MA1.RAW.FILES)))
load(ckpt_path(1))      # MIX.SC, MIX.SE (for the library floors), HYB.SC, HYB.SE, and LIB.HYB, DEPTH.REF, GENE.QC where present

## The raw parent matrices hold every cell with reads on each genome, before Section 1 removes the minority-species columns. The rows are the
## ortholog-matched genes, named alike on both genomes; the mitochondrial rows are left out, since their reads are not shared between the genomes.
MA1.RAW <- lapply(MA1.RAW.FILES, function(f) Matrix(as.matrix(read.csv(f, row.names = 1)), sparse = TRUE))
MA1.GENES <- Reduce(intersect, list(rownames(MA1.RAW$Sc), rownames(MA1.RAW$Se), rownames(HYB.SC), rownames(HYB.SE)))
MA1.GENES <- MA1.GENES[!grepl("^MT_", MA1.GENES)]
stopifnot("the raw matrices and the checkpoint share too few genes" = length(MA1.GENES) >= 100)

## Every barcode's reads on each genome (non-mitochondrial rows), its majority species and its minority fraction, before any cell is removed
MA1.CELLS.ALL <- union(colnames(MA1.RAW$Sc), colnames(MA1.RAW$Se))
MA1.NONMT <- lapply(MA1.RAW, function(m) m[!grepl("^MT_", rownames(m)), , drop = FALSE])
MA1.LIB <- cbind(Sc = lib_by_cell(MA1.NONMT$Sc, MA1.CELLS.ALL), Se = lib_by_cell(MA1.NONMT$Se, MA1.CELLS.ALL))
MA1.MAJOR <- ifelse(MA1.LIB[, "Sc"] >= MA1.LIB[, "Se"], "Sc", "Se")
MA1.FRAC <- apply(MA1.LIB, 1, min) / rowSums(MA1.LIB)
MA1.IN.BOTH <- MA1.CELLS.ALL %in% intersect(colnames(MA1.RAW$Sc), colnames(MA1.RAW$Se))
MA1.CUT <- if (exists("MA1.FRAC.MAX")) MA1.FRAC.MAX else minority_frac_valley(MA1.FRAC[MA1.IN.BOTH])
stopifnot("no density valley between the ambient and cross-species modes of the minority fraction; set MA1.FRAC.MAX" = is.finite(MA1.CUT))
MA1.FLOOR <- c(Sc = min(colSums(MIX.SC)), Se = min(colSums(MIX.SE)))
cat(sprintf("MA1 singlet cutoff on the minority fraction: %.4f (%s); Section 1 removes cells above %.4f\n", MA1.CUT,
            if (exists("MA1.FRAC.MAX")) "MA1.FRAC.MAX" else "density valley", MA1.SECTION1.FRAC))
rm(MA1.NONMT)

## For each species, the own-genome counts of its singlet cells and the other-genome counts of those present in both raw matrices (shared). q is the
## ambient profile of the other species: the share of each gene in its singlet cells' own counts.
MA1.SPECIES <- list(Sc = list(own = "Sc", other = "Se"), Se = list(own = "Se", other = "Sc"))
for (sp in names(MA1.SPECIES))
  MA1.SPECIES[[sp]]$cells <- MA1.CELLS.ALL[which(MA1.MAJOR == sp & is.finite(MA1.FRAC) & MA1.FRAC <= MA1.CUT & MA1.LIB[, sp] >= MA1.FLOOR[[sp]])]
MA1.INPUT <- list()
for (sp in names(MA1.SPECIES)) {
  s <- MA1.SPECIES[[sp]]; o <- MA1.SPECIES[[s$other]]
  cells <- s$cells
  shared <- intersect(cells, colnames(MA1.RAW[[s$other]]))
  qo <- Matrix::rowSums(MA1.RAW[[o$own]][MA1.GENES, o$cells, drop = FALSE])
  MA1.INPUT[[sp]] <- list(own = MA1.RAW[[s$own]][MA1.GENES, cells, drop = FALSE], other = MA1.RAW[[s$other]][MA1.GENES, shared, drop = FALSE],
                          shared = cells %in% shared, q = as.numeric(qo / sum(qo)))
  fr <- MA1.FRAC[match(shared, MA1.CELLS.ALL)]
  cat(sprintf("MA1 %s singlets: %d cells, %d (%.1f%%) also in the raw %s matrix; of these, %d have a minority fraction above %.4f (removed by Section 1), median fraction %.4f; %d of the %d cells are in checkpoint 1\n",
              sp, length(cells), length(shared), 100 * length(shared) / max(1, length(cells)), s$other, sum(fr > MA1.SECTION1.FRAC), MA1.SECTION1.FRAC, median(fr),
              sum(cells %in% colnames(if (sp == "Sc") MIX.SC else MIX.SE)), length(cells)))
}
rm(MA1.RAW)

## Rates per gene: the point estimate on the shared cells, the estimate with the absent cells' own reads added and no minority reads (ambient reads
## from the shared cells), and a cell bootstrap of the first, each replicate a multinomial reweighting of the shared cells started from the point
## estimate's ambient reads
## A species with fewer than MA1.MIN.CELLS shared cells has no rates; its direction is left out of the hybrid correction (rates of zero), so the
## hybrid changes are then a lower bound
MA1.RATES <- list(); MA1.GENOME.BOOT <- list()
for (sp in names(MA1.INPUT)) {
  x <- MA1.INPUT[[sp]]; own <- x$own[, x$shared, drop = FALSE]; other <- x$other
  if (ncol(own) < MA1.MIN.CELLS) {
    cat(sprintf("MA1 %s: %d shared cells, below MA1.MIN.CELLS = %d; no rates for %s reads assigned to %s\n", sp, ncol(own), MA1.MIN.CELLS, sp, MA1.SPECIES[[sp]]$other))
    next
  }
  pt <- misassign_rates(own, other, x$q)
  n <- ncol(own); bp <- bc <- matrix(NA_real_, nrow(own), MA1.B, dimnames = list(MA1.GENES, NULL)); gb <- numeric(MA1.B)
  for (b in seq_len(MA1.B)) {
    rb <- misassign_rates(own, other, x$q, w = tabulate(sample.int(n, n, replace = TRUE), n))
    bp[, b] <- rb$rho_prof; bc[, b] <- rb$rho_cov; gb[b] <- rb$rho_pool
  }
  MA1.GENOME.BOOT[[sp]] <- c(est = pt$rho_pool, se = sd(gb))
  MA1.RATES[[sp]] <- data.frame(gene = MA1.GENES, own_reads = pt$sum_c, minority_reads = pt$sum_m, ambient_reads = pt$sum_amb, rho = pt$rho_prof,
                                rho_se = apply(bp, 1, sd, na.rm = TRUE), rho_lo = apply(bp, 1, quantile, 0.025, na.rm = TRUE),
                                rho_hi = apply(bp, 1, quantile, 0.975, na.rm = TRUE), rho_cov = pt$rho_cov, rho_cov_se = apply(bc, 1, sd, na.rm = TRUE),
                                bio_share = pt$bio_share, rho_absent_zero = (pt$sum_m - pt$sum_amb) / as.numeric(Matrix::rowSums(x$own)),
                                q = x$q, reported = pt$sum_c >= MA1.MIN.OWN, estimated = TRUE, row.names = NULL)
  cat(sprintf("MA1 %s: %.1f%% of the minority reads ambient; genome-wide rate %.4f (SE %.4f)\n", sp, 100 * pt$A / sum(pt$sum_m),
              MA1.GENOME.BOOT[[sp]][["est"]], MA1.GENOME.BOOT[[sp]][["se"]]))
}
MA1.ESTIMATED <- names(MA1.RATES); MA1.MISSING <- setdiff(names(MA1.INPUT), MA1.ESTIMATED)
stopifnot("MA1 has no species with enough shared cells for a rate" = length(MA1.ESTIMATED) > 0)
for (sp in MA1.MISSING) MA1.RATES[[sp]] <- data.frame(gene = MA1.GENES, rho = 0, rho_lo = 0, rho_hi = 0, reported = TRUE, estimated = FALSE)

## Per-species summary: the genome-wide rate with its bootstrap SE, quantiles of the per-gene rates, the shares above 1% and 5%, the genes whose lower
## bound exceeds 1%, and the agreement of the two estimates: the Spearman correlation and the median difference, against its typical SE
MA1.SUMMARY <- do.call(rbind, lapply(MA1.ESTIMATED, function(sp) {
  r <- MA1.RATES[[sp]]; k <- r$reported
  data.frame(direction = paste0(sp, " reads assigned to ", MA1.SPECIES[[sp]]$other), genes = sum(k),
             genome_rate = MA1.GENOME.BOOT[[sp]][["est"]], genome_rate_se = MA1.GENOME.BOOT[[sp]][["se"]], median_rho = median(r$rho[k]),
             q90_rho = unname(quantile(r$rho[k], 0.9)), q99_rho = unname(quantile(r$rho[k], 0.99)),
             share_above_1pct = mean(r$rho[k] > 0.01), share_above_5pct = mean(r$rho[k] > 0.05), lower_bound_above_1pct = sum(r$rho_lo[k] > 0.01),
             median_rho_absent_zero = median(r$rho_absent_zero[k]), spearman_cov_prof = cor(r$rho_cov[k], r$rho[k], method = "spearman", use = "complete.obs"),
             median_cov_minus_prof = median(r$rho_cov[k] - r$rho[k], na.rm = TRUE), median_rho_cov_se = median(r$rho_cov_se[k], na.rm = TRUE),
             median_bio_share = median(r$bio_share[k], na.rm = TRUE), row.names = NULL)
}))

## The hybrid: undo mis-assignment at the point estimates and at the upper bounds of the rates (rates below zero set to zero) for the genes kept by
## the gene filter with a reported rate in every estimated direction, on the whole-cell libraries; a direction without rates enters at zero
## The libraries and gene filter of Section 1, rebuilt with the same formulas where the checkpoint predates them: LIB.HYB the whole hybrid library,
## DEPTH.REF the median library over all cells, and GENE.QC$genes the genes kept by the gene filter (else every gene with reads on both alleles)
if (!exists("LIB.HYB")) LIB.HYB <- colSums(HYB.SC) + colSums(HYB.SE)
if (!exists("DEPTH.REF")) DEPTH.REF <- median(c(colSums(MIX.SC), colSums(MIX.SE), LIB.HYB))
MA1.QC.GENES <- if (exists("GENE.QC")) GENE.QC$genes else rownames(HYB.SC)[rowSums(HYB.SC) > 0 & rowSums(HYB.SE[rownames(HYB.SC), , drop = FALSE]) > 0]
if (!exists("GENE.QC")) cat("MA1: the Section 1 checkpoint holds no GENE.QC; the hybrid part uses every gene with reads on both alleles\n")
MA1.HYB.GENES <- MA1.GENES[MA1.GENES %in% MA1.QC.GENES & MA1.RATES$Sc$reported & MA1.RATES$Se$reported]
MA1.HYB <- local({
  i <- match(MA1.HYB.GENES, MA1.GENES); yc <- Matrix(HYB.SC[MA1.HYB.GENES, ], sparse = TRUE); ye <- Matrix(HYB.SE[MA1.HYB.GENES, ], sparse = TRUE)
  stopifnot(identical(colnames(HYB.SC), names(LIB.HYB)) || is.null(names(LIB.HYB)))
  pt <- misassign_shift(yc, ye, LIB.HYB, DEPTH.REF, pmax(MA1.RATES$Sc$rho[i], 0), pmax(MA1.RATES$Se$rho[i], 0))
  hi <- misassign_shift(yc, ye, LIB.HYB, DEPTH.REF, pmax(MA1.RATES$Sc$rho_hi[i], 0), pmax(MA1.RATES$Se$rho_hi[i], 0))
  out <- pt; for (k in grep("^d_", names(hi), value = TRUE)) out[[paste0(k, "_hi")]] <- hi[[k]]
  out$log2_mu_H <- log2(sqrt(Matrix::rowSums(yc) * Matrix::rowSums(ye)) / sum(LIB.HYB / DEPTH.REF))
  out
})

## The changes against a quarter of the dispersion margin log2(1.15), for the cis contrasts; omega and sigma2_v as their median and 95th percentile
MA1.QUARTER <- 0.25 * log2(1.15)
MA1.SHIFT <- NULL
for (lev in c("point", "upper")) {
  sfx <- if (lev == "point") "" else "_hi"
  dm <- MA1.HYB[[paste0("d_cis_mean", sfx)]]; dp <- MA1.HYB[[paste0("d_cis_disp", sfx)]]; do <- MA1.HYB[[paste0("d_omega", sfx)]]
  MA1.SHIFT <- rbind(MA1.SHIFT, data.frame(rates = lev, directions = paste(MA1.ESTIMATED, collapse = " and "), genes = nrow(MA1.HYB),
    median_d_cis_mean = median(dm, na.rm = TRUE), q95_abs_d_cis_mean = unname(quantile(abs(dm), 0.95, na.rm = TRUE)),
    share_cis_mean_beyond_quarter = mean(abs(dm) > MA1.QUARTER, na.rm = TRUE),
    median_d_cis_disp = median(dp, na.rm = TRUE), q95_abs_d_cis_disp = unname(quantile(abs(dp), 0.95, na.rm = TRUE)),
    share_cis_disp_beyond_quarter = mean(abs(dp) > MA1.QUARTER, na.rm = TRUE),
    median_d_sigma2_v = median(MA1.HYB[[paste0("d_sigma2_v", sfx)]], na.rm = TRUE), median_d_omega = median(do, na.rm = TRUE),
    q95_abs_d_omega = unname(quantile(abs(do), 0.95, na.rm = TRUE)), row.names = NULL))
}
print(MA1.SUMMARY, digits = 3, row.names = FALSE); print(MA1.SHIFT, digits = 3, row.names = FALSE)

## Figure: each rate against the gene's own reads, with its bootstrap interval, and the change in the cis dispersion contrast against expression
fig_pdf("extra/MA1_misassignment.pdf", 10, 3.6)
par(mfrow = c(1, 3), mar = c(4.2, 4.2, 2.2, 0.8))
for (sp in MA1.ESTIMATED) {
  r <- MA1.RATES[[sp]][MA1.RATES[[sp]]$reported, ]
  plot(log10(r$own_reads), r$rho, pch = 19, cex = 0.3, col = adjustcolor("grey30", 0.5), ylim = range(c(r$rho_lo, r$rho_hi), finite = TRUE),
       xlab = sprintf("log10 %s reads in %s cells", sp, sp), ylab = expression(hat(rho)), main = sprintf("%s reads assigned to %s", sp, MA1.SPECIES[[sp]]$other))
  segments(log10(r$own_reads), r$rho_lo, log10(r$own_reads), r$rho_hi, col = adjustcolor("grey60", 0.3))
  abline(h = c(0, 0.01), lty = c(1, 2), col = c("black", COLOR.ACCENT))
}
plot(MA1.HYB$log2_mu_H, MA1.HYB$d_cis_disp, pch = 19, cex = 0.3, col = adjustcolor("grey30", 0.5), xlab = expression(log[2] ~ mu[H]),
     ylab = "corrected - observed cis log2 phi", main = "Cis dispersion contrast, point rates")
abline(h = c(-1, 1) * MA1.QUARTER, lty = 2, col = COLOR.ACCENT); abline(h = 0)
dev.off()

dir.create(CHECK.DIR, recursive = TRUE, showWarnings = FALSE)
MA1.GENES.OUT <- merge(merge(setNames(MA1.RATES$Sc, c("gene", paste0(names(MA1.RATES$Sc)[-1], "_c"))),
                             setNames(MA1.RATES$Se, c("gene", paste0(names(MA1.RATES$Se)[-1], "_e"))), by = "gene"), MA1.HYB, by = "gene", all.x = TRUE)
write.csv(MA1.GENES.OUT, file.path(CHECK.DIR, "MA1_genes.csv"), row.names = FALSE)
check_save("MA1", list(rates = MA1.RATES, genome = MA1.GENOME.BOOT, summary = MA1.SUMMARY, hybrid = MA1.HYB, shift = MA1.SHIFT, B = MA1.B, min_own = MA1.MIN.OWN), "run",
           headline = c(sprintf("%s: genome rate %.4f (SE %.4f), median rho %.4f, 99th percentile %.4f, share above 1%% %.3f, lower bound above 1%% in %d genes; Spearman of the two estimates %.2f",
                                MA1.SUMMARY$direction, MA1.SUMMARY$genome_rate, MA1.SUMMARY$genome_rate_se, MA1.SUMMARY$median_rho, MA1.SUMMARY$q99_rho,
                                MA1.SUMMARY$share_above_1pct, MA1.SUMMARY$lower_bound_above_1pct, MA1.SUMMARY$spearman_cov_prof),
                        if (length(MA1.MISSING)) sprintf("no rates for %s reads (too few shared cells): the hybrid changes leave that direction out and are a lower bound", MA1.MISSING),
                        sprintf("hybrid, %s rates: median change of cis log2 phi %.4f (share beyond a quarter of log2(1.15) %.3f), of cis log2 mu %.4f (%.3f), of omega %.4f",
                                MA1.SHIFT$rates, MA1.SHIFT$median_d_cis_disp, MA1.SHIFT$share_cis_disp_beyond_quarter, MA1.SHIFT$median_d_cis_mean,
                                MA1.SHIFT$share_cis_mean_beyond_quarter, MA1.SHIFT$median_d_omega)),
           mc_error = sprintf("cell bootstrap, %d replicates; median rho SE %s", MA1.B,
                              paste(sprintf("%.2g", sapply(MA1.RATES[MA1.ESTIMATED], function(r) median(r$rho_se[r$reported], na.rm = TRUE))), collapse = " and ")),
           script = CHECK.SCRIPT)

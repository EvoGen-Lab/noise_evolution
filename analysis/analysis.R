##############################################################################
## SINGLE-CELL DATA ANALYSIS                                                ##
##############################################################################
###   1. DATA PROCESSING
###     1.1 Data Import
###   2. NEGATIVE BINOMIAL FITS
###     2.1 Internal split fraction
###     2.2 Split-dependent NB fits
###     2.3 Per-gene contrasts, bootstrap SEs, intervals and sign tests
###     2.4 Bootstrap adequacy check
###     2.5 State-conditioned sensitivity
###     2.6 Check of the hybrid normalization
###     2.7 Dropout check
###   3. REGULATORY AND DOMINANCE RESULTS
###     3.1 Regulatory classification
###     3.2 Significance histograms for total, cis, and trans effects
###     3.3 Dominance classification
###     3.4 Mean against dispersion and burst size, parents and hybrids
###     3.5 Class relationship heatmaps
###     3.6 Gene-identity overlap
###   4. CO-EXPRESSION
###     4.1 Gene set, residuals, and point-estimate correlation matrices
###     4.2 Bootstrap for coexpression
###     4.3 Bootstrap reliability check
###     4.4 Bootstrap adequacy check
###     4.5 Pair-level classification
###     4.6 Co-expression null: permutation (total, cis, trans) and within-genome reassignment (dom)
###     4.7 Rank check and candidate axes
###     4.8 Mixture model and GO enrichment for candidate axes
###     4.9 Axis validation against the null
###     4.10 Total Axis 1
###     4.11 Total Axis 2
###     4.12 Dispersion/size consistency among co-expressed genes
###     4.13 Cis and trans candidate axes
###   5. INTRINSIC / EXTRINSIC NOISE
###     5.1 Reliability calibration
###     5.2 Depth confound check
###     5.3 Per-gene fractions
###     5.4 Regulatory and dominance class summaries
###     5.5 Burst kinetics relationship 
###   6. PROMOTER ARCHITECTURE
###     6.1 Genomes, annotations, and per-species promoter scores
###     6.2 Validation of individual features
###     6.3 Between-species divergence in architecture
###     6.4 Directional concordance of features
###     6.5 Candidate genes
###   7. BROAD CELLULAR DIFFERENCES IN EXPRESSION AND REGULATION
###     7.1 Build Seurat objects
###     7.2 Normalize, select features, and reduce dimensionality
###     7.3 Cluster each dataset
###     7.4 Cluster composition: identity, marker enrichment, and consistency
###     7.5 Within/between-cluster noise partitioning
###     7.6 Cell-state scores: cell cycle, metabolism and the derepression and stress program
###     7.7 Covariate-noise diagnostic
###     7.8 Species composition comparison and confound bound
###   8. GO ENRICHMENT
###     8.1 Overall parental divergence
###     8.2 Regulatory classes, split by direction
###     8.3 Any-cis / any-trans, pooled across class
###     8.4 Enrichment for each set
###     8.5 Summary table
###     8.6 Gene set enrichment
###     8.7 Intrinsic / extrinsic noise
###   Sections 9 and 10 run as their own scripts, after the Section 2 checkpoint exists:
###     external_validation.R   9. EXTERNAL NOISE VALIDATION (published data), functions in R/functions_external.R
###     power_analysis.R       10. POWER ANALYSIS, functions in R/functions_power.R
###
### Main Figure Locations
### Figure 1: Section 3.1        Figure 5: Section 3.4
### Figure 2: Section 3.1        Figure 6: Section 3.4
### Figure 3: Section 3.4        Figure 7: Section 3.4
### Figure 4: Section 3.4        Figure 8: Section 5.4
### Figure 11: Section 4.7
### Figure numbers 9 and 10 are held for the power-analysis figures
### drawn by power_analysis.R.
###############################################################

# here() anchors every path to the project root, so R/setup.R loads from any working
# directory. setup.R checks renv, defines the project paths, class names and color
# palettes, and sources R/functions.R.
library(here)
source(here("R", "setup.R"))

# Packages
suppressWarnings(suppressPackageStartupMessages({
  library(MASS)
  library(parallel)
  library(future)
  library(ggplot2)
  library(Seurat)
  library(clusterProfiler)
  library(org.Sc.sgd.db)
  library(enrichplot)
  library(mixtools)
  library(Biostrings)
  library(rtracklayer)
  library(cluster)
  library(mclust)
}))

console_start(1)
set.seed(SEED.SECTION + 1)
##############################################################################
## 1. DATA PROCESSING                                                       ##
##############################################################################
## 1.1 Data
# MIX is a mixture of S.eubayanus (SE) and S.cerevisiae (SC)
# HYB is a hybrid of S.eubayanus (SE) x S.cerevisiae (SC)

# Read in count data matrices
MIX.SC <- as.matrix(read.csv(file = file.path(SC.DIR, "MixSc_for_genes_percell_pergene_count.csv"), row.names = 1))
MIX.SE <- as.matrix(read.csv(file = file.path(SC.DIR, "MixSe_for_genes_percell_pergene_count.csv"), row.names = 1))
HYB.SC <- as.matrix(read.csv(file = file.path(SC.DIR, "HybSc_for_genes_percell_pergene_count.csv"), row.names = 1))
HYB.SE <- as.matrix(read.csv(file = file.path(SC.DIR, "HybSe_for_genes_percell_pergene_count.csv"), row.names = 1))

# Composition of the mixed parent sample before any cell is removed. A cell is an Sc cell when most of its reads map to the Sc genome. If a
# fraction rho of droplets hold two cells drawn at random, the share of droplets that hold one cell of each species is 2 p_c p_e rho, so the
# observed share of cross-species cells (below) estimates rho and with it the multiplet rate of this loading, homotypic doublets included.
MIX.CELLS.ALL <- union(colnames(MIX.SC), colnames(MIX.SE))
MIX.LIB.SC.ALL <- setNames(numeric(length(MIX.CELLS.ALL)), MIX.CELLS.ALL); MIX.LIB.SC.ALL[colnames(MIX.SC)] <- colSums(MIX.SC)
MIX.LIB.SE.ALL <- setNames(numeric(length(MIX.CELLS.ALL)), MIX.CELLS.ALL); MIX.LIB.SE.ALL[colnames(MIX.SE)] <- colSums(MIX.SE)
MIX.P.SC <- mean(MIX.LIB.SC.ALL > MIX.LIB.SE.ALL)

# Remove cells that have substantial reads from both species in the mixed
# parent sample. For cells with only a small fraction of reads from the
# minority species, remove from the minority species only
MIX.SHARED.CELLS <- intersect(colnames(MIX.SC), colnames(MIX.SE))
MIX.SC.SHARED.SUM <- colSums(MIX.SC[, MIX.SHARED.CELLS, drop = FALSE])
MIX.SE.SHARED.SUM <- colSums(MIX.SE[, MIX.SHARED.CELLS, drop = FALSE])
MIX.MINORITY.FRAC <- pmin(MIX.SC.SHARED.SUM, MIX.SE.SHARED.SUM) / (MIX.SC.SHARED.SUM + MIX.SE.SHARED.SUM)

# Sweep of minority-read-fraction thresholds
MIX.FRAC.SWEEP <- 10^seq(log10(0.001), log10(0.5), length.out = 200)
MINORITY.FRAC.THRESHOLD <- 0.005
MIX.FRAC.SWEEP.N.EXCEED <- sapply(MIX.FRAC.SWEEP, function(t) sum(MIX.MINORITY.FRAC > t))
fig_pdf("extra/S_mix_shared_cell_contamination_sweep.pdf", 6, 5)
plot(MIX.FRAC.SWEEP * 100, MIX.FRAC.SWEEP.N.EXCEED, log = "x", type = "l",
     xlab = "Minority-species read fraction threshold (%, log scale)",
     ylab = "# of shared cells exceeding threshold",
     main = "Contamination fraction among cells shared between MIX.SC and MIX.SE")
rect(MINORITY.FRAC.THRESHOLD * 100, par("usr")[3], 10^par("usr")[2], par("usr")[4],
     col = adjustcolor(COLOR.ACCENT, alpha.f = 0.1), border = NA)
abline(v = MINORITY.FRAC.THRESHOLD * 100, col = COLOR.ACCENT, lwd = 2, lty = 2)
legend("topright",
       legend = sprintf("cutoff = %.1f%% (%d cells removed as doublets)",
                         MINORITY.FRAC.THRESHOLD * 100, sum(MIX.MINORITY.FRAC > MINORITY.FRAC.THRESHOLD)),
       col = COLOR.ACCENT, lwd = 2, lty = 2, bty = "n")
dev.off()

# Where the minority fraction separates ambient contamination from cross-species cells: the density of log10(minority fraction) among shared cells
# has an ambient mode at small fractions and a doublet mode near the cells' own share of the other species. MIX.FRAC.VALLEY is the density minimum
# between the two highest modes (NA without a valley); compare it with MINORITY.FRAC.THRESHOLD, which is set by eye from the sweep above.
MIX.FRAC.VALLEY <- local({
  x <- log10(MIX.MINORITY.FRAC[is.finite(MIX.MINORITY.FRAC) & MIX.MINORITY.FRAC > 0])
  if (length(x) < 50) return(NA_real_)
  d <- density(x, adjust = 1.5)
  pk <- which(diff(sign(diff(d$y))) == -2) + 1
  if (length(pk) < 2) return(NA_real_)
  top2 <- sort(pk[order(d$y[pk], decreasing = TRUE)[1:2]])
  10^d$x[top2[1] + which.min(d$y[top2[1]:top2[2]]) - 1]
})
cat(sprintf("Cross-species threshold %.2f%%; density valley of the minority fraction: %s\n", 100 * MINORITY.FRAC.THRESHOLD,
            if (is.na(MIX.FRAC.VALLEY)) "none found" else sprintf("%.2f%%", 100 * MIX.FRAC.VALLEY)))

# Cells with substantial reads from both species: drop from both matrices
MIX.DOUBLET.CELLS <- MIX.SHARED.CELLS[MIX.MINORITY.FRAC > MINORITY.FRAC.THRESHOLD]
MIX.DOUBLET.LIB <- MIX.LIB.SC.ALL[MIX.DOUBLET.CELLS] + MIX.LIB.SE.ALL[MIX.DOUBLET.CELLS]       # library and detected genes of the cross-species cells, kept for the multiplet calibration
MIX.DOUBLET.DET <- colSums(MIX.SC[, MIX.DOUBLET.CELLS, drop = FALSE] > 0) + colSums(MIX.SE[, MIX.DOUBLET.CELLS, drop = FALSE] > 0)
MIX.DOUBLET.RATE <- min(0.4, max(0.01, length(MIX.DOUBLET.CELLS) / length(MIX.CELLS.ALL) / (2 * MIX.P.SC * (1 - MIX.P.SC))))
cat(sprintf("Cross-species cells: %d of %d (%.2f%%); Sc share %.2f, so the multiplet rate of the loading is about %.1f%%\n",
            length(MIX.DOUBLET.CELLS), length(MIX.CELLS.ALL), 100 * length(MIX.DOUBLET.CELLS) / length(MIX.CELLS.ALL), MIX.P.SC, 100 * MIX.DOUBLET.RATE))
# Cells with only minor cross-contamination: drop from the minority species only
MIX.MINOR.CONTAM.CELLS <- MIX.SHARED.CELLS[MIX.MINORITY.FRAC <= MINORITY.FRAC.THRESHOLD]
MIX.MINOR.CONTAM.IN.SC <- MIX.MINOR.CONTAM.CELLS[MIX.SC.SHARED.SUM[MIX.MINOR.CONTAM.CELLS] < MIX.SE.SHARED.SUM[MIX.MINOR.CONTAM.CELLS]]
MIX.MINOR.CONTAM.IN.SE <- MIX.MINOR.CONTAM.CELLS[MIX.SE.SHARED.SUM[MIX.MINOR.CONTAM.CELLS] < MIX.SC.SHARED.SUM[MIX.MINOR.CONTAM.CELLS]]

MIX.SC <- MIX.SC[, !(colnames(MIX.SC) %in% c(MIX.DOUBLET.CELLS, MIX.MINOR.CONTAM.IN.SC))]
MIX.SE <- MIX.SE[, !(colnames(MIX.SE) %in% c(MIX.DOUBLET.CELLS, MIX.MINOR.CONTAM.IN.SE))]

# Combine mitochondrial directions
HYB.SC['MT_F',] <- HYB.SC['MT_F',]+HYB.SC['MT_R',]; HYB.SC <- HYB.SC[!(row.names(HYB.SC) %in% c('MT_R')),]
HYB.SE['MT_F',] <- HYB.SE['MT_F',]+HYB.SE['MT_R',]; HYB.SE <- HYB.SE[!(row.names(HYB.SE) %in% c('MT_R')),]
MIX.SC['MT_F',] <- MIX.SC['MT_F',]+MIX.SC['MT_R',]; MIX.SC <- MIX.SC[!(row.names(MIX.SC) %in% c('MT_R')),]
MIX.SE['MT_F',] <- MIX.SE['MT_F',]+MIX.SE['MT_R',]; MIX.SE <- MIX.SE[!(row.names(MIX.SE) %in% c('MT_R')),]

# Mitochondrial ratios in hybrid
# MITO.IGNORE flags hybrid cells with zero Sc or Se mitochondrial reads.
# The two histograms plot the per-cell log2(Sc/Se) mitochondrial read ratio, 
# and total Sc read depth split by whether a cell was flagged in MITO.IGNORE.
HYB.MITO.CELLS <- intersect(colnames(HYB.SC), colnames(HYB.SE))
HYB.SC.MITO <- HYB.SC['MT_F', HYB.MITO.CELLS]
HYB.SE.MITO <- HYB.SE['MT_F', HYB.MITO.CELLS]
MITO.IGNORE <- which(HYB.SC.MITO == 0 | HYB.SE.MITO == 0)
MITO.OK     <- setdiff(seq_along(HYB.MITO.CELLS), MITO.IGNORE)       # an index set, so an empty MITO.IGNORE removes nothing
MITO.RATIO  <- log2(HYB.SC.MITO[MITO.OK]/HYB.SE.MITO[MITO.OK])
fig_pdf("extra/S_mito_ratio_hybrid.pdf", 6, 5)
par(mfrow=c(1,1))
hist(MITO.RATIO,breaks=40,xlab="log2(Sc/Se) mitochondrial ratio in hybrid",main="")
abline(v=mean(MITO.RATIO),col=COLOR.ACCENT,lwd=2,lty=2)
dev.off()
cat("Mitochondrial log2(Sc/Se) ratio in hybrid, quantiles:\n")
print(round(quantile(MITO.RATIO, probs = c(0, 0.25, 0.5, 0.75, 1)), 3))

fig_pdf("extra/S_mito_ignore_depth.pdf", 6, 5)
hist(colSums(HYB.SC[,HYB.MITO.CELLS[MITO.OK]]),breaks=seq(0,max(80000, colSums(HYB.SC)),2500), xlab="Hybrid Sc Reads/cell",main="")
if (length(MITO.IGNORE) > 0) hist(colSums(HYB.SC[,HYB.MITO.CELLS[MITO.IGNORE], drop = FALSE]),breaks=seq(0,max(80000, colSums(HYB.SC)),2500),col=COLOR.GREY[["dark"]],add=TRUE)
dev.off()

# Dying cells. A cell that has lost its cytoplasm keeps its mitochondrial transcripts, so its mitochondrial fraction rises while its library falls.
# A cell is flagged when its logit mitochondrial fraction lies above median + MITO.MAD.K MAD and its library is below the median (qc_mito_flag()).
# Respiring yeast cells also have a high mitochondrial fraction but a normal or large library, so they are kept, and no fixed fraction is a cutoff.
# The fractions are taken here, before the mitochondrial rows are removed; hybrid cells pool the two alleles' reads.
MITO.MAD.K <- 5
HYB.MITO.ALL <- union(colnames(HYB.SC), colnames(HYB.SE))
HYB.MITO.READS <- setNames(numeric(length(HYB.MITO.ALL)), HYB.MITO.ALL); HYB.MITO.LIB <- HYB.MITO.READS
HYB.MITO.READS[colnames(HYB.SC)] <- HYB.SC["MT_F", ]; HYB.MITO.READS[colnames(HYB.SE)] <- HYB.MITO.READS[colnames(HYB.SE)] + HYB.SE["MT_F", ]
HYB.MITO.LIB[colnames(HYB.SC)] <- colSums(HYB.SC); HYB.MITO.LIB[colnames(HYB.SE)] <- HYB.MITO.LIB[colnames(HYB.SE)] + colSums(HYB.SE)
MITO.QC <- lapply(list(MIX.SC = list(mito = MIX.SC["MT_F", ], lib = colSums(MIX.SC)), MIX.SE = list(mito = MIX.SE["MT_F", ], lib = colSums(MIX.SE)),
                       HYB = list(mito = HYB.MITO.READS, lib = HYB.MITO.LIB)), qc_mito_flag, k = MITO.MAD.K)
MITO.DYING <- lapply(MITO.QC, function(x) names(x$flag)[x$flag])
MITO.SUMMARY <- data.frame(n_cells = vapply(MITO.QC, function(x) length(x$flag), integer(1)), n_flagged = vapply(MITO.DYING, length, integer(1)),
                           median_fraction = vapply(MITO.QC, function(x) median(x$frac, na.rm = TRUE), numeric(1)), fraction_at_limit = vapply(MITO.QC, `[[`, numeric(1), "cut"))
cat("Mitochondrial fraction and dying-cell flags (high fraction and below-median library)\n"); print(round(MITO.SUMMARY, 4))
fig_pdf("extra/S_mito_fraction_dying_cells.pdf", 12, 4)
par(mfrow = c(1, 3))
for (nm in names(MITO.QC)) {
  x <- MITO.QC[[nm]]; lib <- if (nm == "HYB") HYB.MITO.LIB else colSums(get(nm))
  plot(lib, x$frac, log = "x", pch = 19, cex = 0.5, col = ifelse(x$flag, COLOR.ACCENT, COLOR.GREY[["dark"]]), xlab = "Count per cell (with mitochondrial)", ylab = "Mitochondrial fraction", main = nm)
  abline(h = x$cut, v = median(lib[lib > 0]), col = COLOR.ACCENT, lty = 2)
}
dev.off()

# Remove mitochondrial reads from remainder of analyses.
MIX.SC <- MIX.SC[rownames(MIX.SC) != "MT_F", , drop = FALSE]
MIX.SE <- MIX.SE[rownames(MIX.SE) != "MT_F", , drop = FALSE]
HYB.SC <- HYB.SC[rownames(HYB.SC) != "MT_F", , drop = FALSE]
HYB.SE <- HYB.SE[rownames(HYB.SE) != "MT_F", , drop = FALSE]

# Remove low-quality cells and low-information genes
# Thresholds is based on each dataset's depth and cell number
CELL.MAD.K     <- 3     # keep cells above median - 3 MAD on the log10 scale
GENE.LAMBDA0   <- 0.10  # mean reads per cell required at the shallowest dataset
GENE.CELL.FRAC <- 0.10  # detected-cell floor as a fraction of the smallest dataset

# Hybrid alleles come from the same cells, so they share one QC decision. A hybrid cell holds reads from both genomes in a narrow range of allele
# shares (the Sc share of its reads varies by well under a percent around one half). A cell with no reads from one genome, or whose share lies beyond
# HYB.SHARE.Z.CUT standard deviations of the population's, is not a clean hybrid cell (a parental cell, a cell that lost a genome, or a mixed droplet)
# and is removed. The standard deviation of a cell's logit share is its binomial term 1 / (L p (1 - p)) plus the population's extra spread tau^2, read
# from the MAD of the logit shares, so low-depth cells get wider limits and the cut works at every depth.
HYB.SHARE.Z.CUT <- 5
HYB.ALL.CELLS <- union(colnames(HYB.SC), colnames(HYB.SE))
HYB.LIB.SC <- setNames(numeric(length(HYB.ALL.CELLS)), HYB.ALL.CELLS); HYB.LIB.SC[colnames(HYB.SC)] <- colSums(HYB.SC)
HYB.LIB.SE <- setNames(numeric(length(HYB.ALL.CELLS)), HYB.ALL.CELLS); HYB.LIB.SE[colnames(HYB.SE)] <- colSums(HYB.SE)
HYB.SHARE.Z <- local({
  both <- HYB.LIB.SC > 0 & HYB.LIB.SE > 0
  lg <- qlogis(HYB.LIB.SC[both] / (HYB.LIB.SC[both] + HYB.LIB.SE[both]))
  p0 <- plogis(median(lg))
  v  <- 1 / ((HYB.LIB.SC[both] + HYB.LIB.SE[both]) * p0 * (1 - p0))
  tau2 <- max(0, mad(lg)^2 - median(v))
  z <- setNames(rep(Inf, length(HYB.ALL.CELLS)), HYB.ALL.CELLS)
  z[both] <- abs(lg - median(lg)) / sqrt(v + tau2)
  z
})
HYB.SHARE.SWEEP <- c(3, 4, 5, 6, 8, 10, 15, 20)
HYB.SHARE.SWEEP.N <- sapply(HYB.SHARE.SWEEP, function(t) sum(HYB.SHARE.Z > t))
fig_pdf("extra/S_hybrid_allele_share_filter.pdf", 11, 4.5)
par(mfrow = c(1, 2))
hist(pmin(HYB.SHARE.Z[is.finite(HYB.SHARE.Z)], 30), breaks = 60, xlab = "|z| of the logit Sc share (capped at 30)", main = "Hybrid cells: allele share")
abline(v = HYB.SHARE.Z.CUT, col = COLOR.ACCENT, lwd = 2, lty = 2)
plot(HYB.SHARE.SWEEP, HYB.SHARE.SWEEP.N, type = "b", log = "y", xlab = "z cutoff", ylab = "cells beyond the cutoff (log scale)", main = "Sweep of the share cutoff")
abline(v = HYB.SHARE.Z.CUT, col = COLOR.ACCENT, lwd = 2, lty = 2)
dev.off()
cat(sprintf("Hybrid cells: %d with reads from one genome only, %d more beyond |z| > %g of %d; removed\n", sum(!is.finite(HYB.SHARE.Z)),
            sum(is.finite(HYB.SHARE.Z) & HYB.SHARE.Z > HYB.SHARE.Z.CUT), HYB.SHARE.Z.CUT, length(HYB.SHARE.Z)))
HYB.CELLS <- intersect(colnames(HYB.SC), names(HYB.SHARE.Z)[HYB.SHARE.Z <= HYB.SHARE.Z.CUT])
HYB.SC <- HYB.SC[, HYB.CELLS]; HYB.SE <- HYB.SE[, HYB.CELLS]

## Cell QC from precomputed library size (lib). A vector input lets hybrid alleles
## be pooled so each cell receives one keep/drop decision. Only the lower tail is
## trimmed (median - k MAD on the log10 scale), which retains large G2 cells that
## carry more RNA. min_reads is a floor for empty barcodes that rarely binds in
## typical data. Returns list(keep = logical per cell, lib_cut = cutoff used).
# Cells are filtered first, on all genes, so depth reflects the full library
QC.STATS <- list(
  MIX.SC = list(lib = colSums(MIX.SC), det = colSums(MIX.SC > 0)),
  MIX.SE = list(lib = colSums(MIX.SE), det = colSums(MIX.SE > 0)),
  HYB    = list(lib = colSums(HYB.SC) + colSums(HYB.SE),
                det = colSums(HYB.SC > 0) + colSums(HYB.SE > 0)))
QC.CELLS <- lapply(QC.STATS, qc_cell_cutoff, k = CELL.MAD.K)
QC.TITLES <- c(MIX.SC = "Sc Parent", MIX.SE = "Se Parent", HYB = "Hybrid (alleles pooled)")
fig_pdf("extra/S_cell_count_threshold_qc.pdf", 12, 4)
par(mfrow=c(1,3))
for (nm in names(QC.STATS)) {
  plot(QC.STATS[[nm]]$lib, QC.STATS[[nm]]$det, log = "xy", pch=19, cex=0.6, xlab="Count per Cell", ylab="Number of Genes", main=QC.TITLES[[nm]])
  abline(v=QC.CELLS[[nm]]$lib_cut, col=COLOR.ACCENT, lty=2)
}
dev.off()
QC.CELLS$MIX.SC$keep <- QC.CELLS$MIX.SC$keep & !(colnames(MIX.SC) %in% MITO.DYING$MIX.SC)
QC.CELLS$MIX.SE$keep <- QC.CELLS$MIX.SE$keep & !(colnames(MIX.SE) %in% MITO.DYING$MIX.SE)
QC.CELLS$HYB$keep    <- QC.CELLS$HYB$keep    & !(colnames(HYB.SC) %in% MITO.DYING$HYB)
MIX.SC <- MIX.SC[, QC.CELLS$MIX.SC$keep]; MIX.SE <- MIX.SE[, QC.CELLS$MIX.SE$keep]
HYB.SC <- HYB.SC[, QC.CELLS$HYB$keep];    HYB.SE <- HYB.SE[, QC.CELLS$HYB$keep]

# Multiplets. Two cells in one droplet add their counts, which no cell-level model of one cell's noise describes, and they inflate library size and
# dispersion. The cross-species cells of the mixed parent sample and the hybrid cells without a clean allele share are removed above; what remains
# are multiplets of two cells of one kind, which composition cannot see. Three signals, computed on the cells that passed the lower-tail filter:
#   library and detected-gene outliers: above median + MULTIPLET.MAD.K MAD on the log10 scale (qc_upper_outliers());
#   a simulated-doublet score: the posterior probability (doublet_score_knn()) that the cell is a doublet, at the multiplet rate the mixed parent
#     sample implies (MIX.DOUBLET.RATE; the hybrid sample is assumed to have the same loading).
# A cell is removed when it is high on both counts, or when the doublet posterior reaches MULTIPLET.POST and one count is high. A G2 cell raises
# the library more than the gene count and an unusual cell state alone does not raise the score, so a single signal does not remove a cell.
# The thresholds are deliberately conservative: a cell that is simply large, or in a rare state, carries real noise, and trimming the upper tail
# of a variable would bias dispersion downward.
MULTIPLET.MAD.K <- 4
MULTIPLET.POST  <- 0.5
MULTIPLET.MATS <- list(MIX.SC = MIX.SC, MIX.SE = MIX.SE, HYB = HYB.SC[intersect(rownames(HYB.SC), rownames(HYB.SE)), ] + HYB.SE[intersect(rownames(HYB.SC), rownames(HYB.SE)), ])
MULTIPLET.STATS <- lapply(MULTIPLET.MATS, function(m) list(lib = colSums(m), det = colSums(m > 0)))
MULTIPLET.COUNT <- lapply(MULTIPLET.STATS, qc_upper_outliers, k = MULTIPLET.MAD.K)
MULTIPLET.SCORE <- lapply(MULTIPLET.MATS, doublet_score_knn, rho = MIX.DOUBLET.RATE, seed = SEED.SECTION + 11)
MULTIPLET.FLAG <- Map(function(cnt, sc) (cnt$lib_hi & cnt$det_hi) | (sc$score >= MULTIPLET.POST & (cnt$lib_hi | cnt$det_hi)), MULTIPLET.COUNT, MULTIPLET.SCORE)
MULTIPLET.SUMMARY <- data.frame(
  n_cells = vapply(MULTIPLET.MATS, ncol, integer(1)),
  lib_cut = vapply(MULTIPLET.COUNT, `[[`, numeric(1), "lib_cut"), det_cut = vapply(MULTIPLET.COUNT, `[[`, numeric(1), "det_cut"),
  n_lib_hi = vapply(MULTIPLET.COUNT, function(x) sum(x$lib_hi), integer(1)), n_det_hi = vapply(MULTIPLET.COUNT, function(x) sum(x$det_hi), integer(1)),
  n_score_hi = vapply(MULTIPLET.SCORE, function(x) sum(x$score >= MULTIPLET.POST), integer(1)),
  n_removed = vapply(MULTIPLET.FLAG, sum, integer(1)))
MULTIPLET.SUMMARY$frac_removed <- MULTIPLET.SUMMARY$n_removed / MULTIPLET.SUMMARY$n_cells
# Calibration against the cross-species cells, which are known two-cell droplets (their library and gene count are the sum over both genomes). Their
# library relative to a single cell's shows whether doublets sit near twice a cell's library. MULTIPLET.K.SWEEP gives, for each cutoff k, the share of
# those droplets above both count cutoffs of the Sc parent (the recall of the count signal for two-cell droplets) and the share of all cells in each
# dataset above both cutoffs (the cost): a k that recovers the known droplets removes that share of every dataset's cells, and a cutoff set below the
# spread of cell size removes large single cells with them.
MULTIPLET.K.SWEEP <- do.call(rbind, lapply(c(2, 2.5, 3, 3.5, 4, 5, 6), function(k) {
  cuts <- lapply(MULTIPLET.STATS, qc_upper_outliers, k = k)
  c(k = k, recall_two_cell = mean(MIX.DOUBLET.LIB > cuts$MIX.SC$lib_cut & MIX.DOUBLET.DET > cuts$MIX.SC$det_cut),
    vapply(cuts, function(x) mean(x$lib_hi & x$det_hi), numeric(1)))
}))
MULTIPLET.CALIBRATION <- c(
  doublet_lib_ratio = unname(median(MIX.DOUBLET.LIB) / median(MULTIPLET.STATS$MIX.SC$lib)),
  recall_two_cell = unname(MULTIPLET.K.SWEEP[MULTIPLET.K.SWEEP[, "k"] == MULTIPLET.MAD.K, "recall_two_cell"]),
  expected_homotypic_cells = unname(length(MIX.DOUBLET.CELLS) * (MIX.P.SC^2 + (1 - MIX.P.SC)^2) / (2 * MIX.P.SC * (1 - MIX.P.SC))))
cat("Multiplet filter\n"); print(round(MULTIPLET.SUMMARY, 4))
cat(sprintf("Cross-species (two-cell) droplets: median library %.2fx a single cell's, %.0f%% above both count cutoffs at k = %g; about %.0f same-species doublets expected in the mixed sample against %d removed by the filter\n",
            MULTIPLET.CALIBRATION[["doublet_lib_ratio"]], 100 * MULTIPLET.CALIBRATION[["recall_two_cell"]], MULTIPLET.MAD.K, MULTIPLET.CALIBRATION[["expected_homotypic_cells"]],
            sum(MULTIPLET.SUMMARY[c("MIX.SC", "MIX.SE"), "n_removed"])))
cat("Count cutoff sweep (recall of two-cell droplets; share of each dataset's cells above both cutoffs):\n"); print(round(MULTIPLET.K.SWEEP, 4))
fig_pdf("extra/S_multiplet_filter.pdf", 12, 8)
par(mfrow = c(2, 3))
for (nm in names(MULTIPLET.MATS)) {
  st <- MULTIPLET.STATS[[nm]]; cnt <- MULTIPLET.COUNT[[nm]]
  plot(st$lib, st$det, log = "xy", pch = 19, cex = 0.5, col = ifelse(MULTIPLET.FLAG[[nm]], COLOR.ACCENT, COLOR.GREY[["dark"]]), xlab = "Count per cell", ylab = "Genes detected", main = nm)
  abline(v = cnt$lib_cut, h = cnt$det_cut, col = COLOR.ACCENT, lty = 2)
}
for (nm in names(MULTIPLET.MATS)) {
  hist(MULTIPLET.SCORE[[nm]]$score, breaks = seq(0, 1, 0.05), xlab = "Doublet posterior", main = nm, col = COLOR.GREY[["dark"]])
  abline(v = MULTIPLET.POST, col = COLOR.ACCENT, lwd = 2, lty = 2)
}
dev.off()
MIX.SC <- MIX.SC[, !MULTIPLET.FLAG$MIX.SC, drop = FALSE]; MIX.SE <- MIX.SE[, !MULTIPLET.FLAG$MIX.SE, drop = FALSE]
HYB.SC <- HYB.SC[, !MULTIPLET.FLAG$HYB, drop = FALSE];    HYB.SE <- HYB.SE[, !MULTIPLET.FLAG$HYB, drop = FALSE]

# Genes are filtered second, using the retained cells and one relative abundance floor. The floors only remove genes with too little data to
# estimate a mean and a noise level at all: a gene is informative in a dataset when it meets the abundance floor (GENE.LAMBDA0 at the shallowest
# dataset, scaled by depth) and the detection floor there, and it is kept when it is informative in at least one dataset (the union). A gene that is low
# in one dataset therefore stays, and Section 2 asks of each comparison whether the datasets it needs are informative for that gene.
GENE.QC <- qc_gene_keep(list(MIX.SC = MIX.SC, MIX.SE = MIX.SE, HYB.SC = HYB.SC, HYB.SE = HYB.SE),
                        lambda0 = GENE.LAMBDA0, cell_frac = GENE.CELL.FRAC, rule = "any")
fig_pdf("extra/S_gene_count_threshold_qc.pdf", 8, 8)
par(mfrow=c(2,2))
GENE.QC.MATS <- list(MIX.SC = MIX.SC, MIX.SE = MIX.SE, HYB.SC = HYB.SC, HYB.SE = HYB.SE)
GENE.QC.TITLES <- c(MIX.SC = "Sc Parent", MIX.SE = "Se Parent", HYB.SC = "Sc Hybrid", HYB.SE = "Se Hybrid")
for (nm in names(GENE.QC.MATS)) {
  m <- GENE.QC.MATS[[nm]]
  plot(rowSums(m) + 1, rowSums(m > 0), log = "x", pch=19, cex=0.6, ylim=c(0,ncol(m)), xlab="Count per Gene (+1)", ylab="Number of Cells with >=1 Count", main=GENE.QC.TITLES[[nm]])
  abline(v=GENE.QC$p_min * sum(m) + 1, col=COLOR.ACCENT, lty=2); abline(h=GENE.QC$n_min, col=COLOR.ACCENT, lty=2)
}
dev.off()

# Which datasets each gene is informative in (columns MIX.SC MIX.SE HYB.SC HYB.SE, 1 = informative). The genes kept are those with at least one 1; the
# patterns count how many genes each combination holds, and a gene absent from a dataset's comparisons is handled by the per-comparison flags in Section 2.
GENE.QC.PATTERN <- table(apply(GENE.QC$pass, 1, function(r) paste(as.integer(r), collapse = "")))
cat("Genes by the datasets they are informative in (MIX.SC MIX.SE HYB.SC HYB.SE); the all-zero pattern is dropped:\n"); print(GENE.QC.PATTERN[order(-GENE.QC.PATTERN)])

# Subset to the same set of genes across all samples, in the same order
GENE.SET <- GENE.QC$genes
MIX.SC <- MIX.SC[GENE.SET,]; MIX.SE <- MIX.SE[GENE.SET,]
HYB.SC <- HYB.SC[GENE.SET,]; HYB.SE <- HYB.SE[GENE.SET,]

# Comparability check. Retained depth should differ by dataset while the
# implied mean count floor scales with depth.
QC.SUMMARY <- data.frame(
  n_cells  = c(ncol(MIX.SC), ncol(MIX.SE), ncol(HYB.SC), ncol(HYB.SE)),
  reads_per_cell = c(sum(MIX.SC)/ncol(MIX.SC), sum(MIX.SE)/ncol(MIX.SE), sum(HYB.SC)/ncol(HYB.SC), sum(HYB.SE)/ncol(HYB.SE)),
  mean_count_floor = unname(GENE.QC$exp_mean),
  row.names = c("MIX.SC", "MIX.SE", "HYB.SC", "HYB.SE"))
cat("Cell and gene QC summary\n"); print(round(QC.SUMMARY, 3))
cat(sprintf("Genes retained: %d, minimum detected cells: %d\n", length(GENE.SET), GENE.QC$n_min))

## 1.2 Transcriptome share and the library split
# s-hat_i = L_Hc / L_H is the observed fraction of a hybrid cell's UMIs assigned to the Sc genome (L is a library size), and its mean s-bar is the genome-wide
# balance of the two species. Section 2 offsets each hybrid allele by the library of its own genome, L_Hc / D and L_He / D (Methods: Library split correction),
# so each allele mean is a per-genome rate on the parents' scale and s-bar enters no contrast. Given the hybrid library L_H, the Sc library is a binomial draw
# around the cell's true share, so each allele offset carries a relative error with variance eta_Hc = (1 - s) / (s L_H) or eta_He = s / ((1 - s) L_H)
# (split_eta(), evaluated at s-hat_i). That error adds a split bias delta to each fitted allele dispersion phi*, which fit_dispersion(eta) subtracts. The check
# below sizes the split bias against the allele dispersions of a random sample of genes informative in both hybrid alleles, fitted with the Section 2 estimator
# and offsets, so the correction is reported next to what it corrects. SHARE.TOL is the fraction of the median allele dispersion above which the split
# correction starts to matter, and a warning is issued.
LIB.HYB  <- colSums(HYB.SC) + colSums(HYB.SE)
S.HAT    <- colSums(HYB.SC) / LIB.HYB
S.BAR    <- mean(S.HAT)
SPLIT.ETA <- split_eta(S.HAT, LIB.HYB)
N.SHARE.BOOT <- 2000; SEED.SHARE <- 1
SHARE.BOOT <- with_local_seed(SEED.SHARE, colMeans(matrix(S.HAT[matrix(sample.int(length(S.HAT), length(S.HAT) * N.SHARE.BOOT, replace = TRUE), length(S.HAT), N.SHARE.BOOT)], length(S.HAT), N.SHARE.BOOT)))   # all resamples drawn at once
SHARE.TABLE <- data.frame(
  quantity = c("n hybrid cells", "s-bar, mean Sc share", "95% CI of s-bar, low", "95% CI of s-bar, high", "SD of the observed share across cells",
               "log2[s-bar / (1 - s-bar)], the genome-wide Sc:Se balance (enters no contrast)", "median eta_Hc", "median eta_He", "median eta_x"),
  value = c(length(S.HAT), S.BAR, quantile(SHARE.BOOT, 0.025), quantile(SHARE.BOOT, 0.975), sd(S.HAT), log2(S.BAR / (1 - S.BAR)),
            median(SPLIT.ETA$Hc), median(SPLIT.ETA$He), median(SPLIT.ETA$x)))
cat("Transcriptome share of the hybrid cells\n"); print(SHARE.TABLE, digits = 4, row.names = FALSE)
write.csv(SHARE.TABLE, file.path(TABLE.DIR, "transcriptome_share.csv"), row.names = FALSE)
fig_pdf("extra/S_transcriptome_share.pdf", 10, 4.5)
par(mfrow = c(1, 2))
hist(S.HAT, breaks = 60, col = COLOR.GREY[["light"]], border = "white", main = "", xlab = "observed Sc share, L_Hc / (L_Hc + L_He)", ylab = "# of hybrid cells")
abline(v = S.BAR, col = COLOR.ACCENT, lwd = 2); abline(v = quantile(SHARE.BOOT, c(0.025, 0.975)), col = COLOR.ACCENT, lty = 2)
plot(log10(LIB.HYB), S.HAT, pch = 19, cex = 0.3, col = "grey40", xlab = "log10 hybrid library size", ylab = "observed Sc share")
abline(h = S.BAR, col = COLOR.ACCENT, lwd = 2)
dev.off()

# Size of the split correction in the allele dispersions. For each hybrid allele: the median fitted phi* (before the correction), the median split bias delta
# over the genes with phi* > 0, the bias at the median as a fraction of the median phi* (the quantity compared with SHARE.TOL), the median per-gene fraction
# delta / phi* and the share of genes above SHARE.TOL, and the shares of genes at the Poisson limit before and after the correction.
SHARE.TOL <- 0.01; N.SHARE.GENES <- 1000
SHARE.DISP <- local({
  informative <- rownames(GENE.QC$pass)[GENE.QC$pass[, "HYB.SC"] & GENE.QC$pass[, "HYB.SE"]]
  genes <- sort(with_local_seed(SEED.SHARE, sample(informative, min(N.SHARE.GENES, length(informative)))))
  depth <- median(c(colSums(MIX.SC), colSums(MIX.SE)))
  sets <- list(HYB.SC = list(m = HYB.SC, o = colSums(HYB.SC) / depth, eta = SPLIT.ETA$Hc), HYB.SE = list(m = HYB.SE, o = colSums(HYB.SE) / depth, eta = SPLIT.ETA$He))
  do.call(rbind, lapply(names(sets), function(ds) {
    st <- sets[[ds]]
    f <- t(vapply(genes, function(g) fit_dispersion(st$m[g, ], st$o, st$eta, "NB")[c("disp_app", "split_bias", "disp")], numeric(3)))
    pos <- is.finite(f[, "disp_app"]) & f[, "disp_app"] > 0
    data.frame(dataset = ds, n_genes = length(genes), median_phi_star = median(f[pos, "disp_app"]), median_split_bias = median(f[pos, "split_bias"]),
               bias_over_median_phi = median(f[pos, "split_bias"]) / median(f[pos, "disp_app"]), median_gene_fraction = median(f[pos, "split_bias"] / f[pos, "disp_app"]),
               share_genes_above_tol = mean(f[pos, "split_bias"] / f[pos, "disp_app"] > SHARE.TOL), share_at_poisson_limit_before = mean(f[is.finite(f[, "disp_app"]), "disp_app"] == 0),
               share_at_poisson_limit_after = mean(f[is.finite(f[, "disp"]), "disp"] == 0), row.names = NULL)
  }))
})
cat(sprintf("Split correction delta of the hybrid allele dispersions (%d sampled genes; tolerance %g of the median phi*)\n", N.SHARE.GENES, SHARE.TOL))
print(SHARE.DISP, digits = 3, row.names = FALSE)
write.csv(SHARE.DISP, file.path(TABLE.DIR, "split_correction_check.csv"), row.names = FALSE)
if (any(SHARE.DISP$bias_over_median_phi > SHARE.TOL))
  warning(sprintf("the split correction is %.2g of the median allele dispersion, above SHARE.TOL = %g", max(SHARE.DISP$bias_over_median_phi), SHARE.TOL))

# Checkpoint
save(MIX.SC, MIX.SE, HYB.SC, HYB.SE, QC.SUMMARY, MULTIPLET.SUMMARY, MULTIPLET.CALIBRATION, MULTIPLET.K.SWEEP, GENE.QC.PATTERN, HYB.SHARE.SWEEP.N, MITO.SUMMARY,
     S.HAT, S.BAR, SPLIT.ETA, SHARE.BOOT, SHARE.TABLE, SHARE.DISP, MITO.QC, MULTIPLET.SCORE, MIX.DOUBLET.RATE, file = ckpt_path(1))

console_start(2)
set.seed(SEED.SECTION + 2)
##############################################################################
## 2. NEGATIVE BINOMIAL FITS                                                ##
##############################################################################
# Order hybrid cells by total reads
HYB.ORD <- order(colSums(HYB.SC) + colSums(HYB.SE), decreasing = TRUE)

# Reorder the two hybrid alleles by depth, then sum them into a single
# pooled hybrid matrix for analyses that don't need the alleles kept separate
HYB.SC   <- HYB.SC[, HYB.ORD]
HYB.SE   <- HYB.SE[, HYB.ORD]
HYB.COMB <- HYB.SC + HYB.SE

# Per-cell offsets of the negative binomial fits are direct library-size factors (Methods: Library split correction). L is a library size (UMI count) and
# D = DEPTH.REF the median library size over all cells, parental and hybrid (a hybrid cell's library is L_H, both genomes), so a fitted mean is the
# expected count of a cell at depth D. D is one constant shared by every group, so it sets only the units of mu and cancels in every log2 contrast and
# in every dispersion. Each parent uses L / D. Each hybrid allele is
# offset by the library of its own genome, L_Hc / D or L_He / D, so its fitted mean is a per-genome rate on the parents' scale with no rescaling, and the
# genome-wide Sc:Se balance s-bar enters no contrast. The summed counts HYB.COMB, fitted for reporting only, take the whole hybrid library L_H / D.
LIB.HYB     <- colSums(HYB.SC) + colSums(HYB.SE)
DEPTH.REF   <- median(c(colSums(MIX.SC), colSums(MIX.SE), LIB.HYB))
EXPO.MIX.SC <- colSums(MIX.SC) / DEPTH.REF
EXPO.MIX.SE <- colSums(MIX.SE) / DEPTH.REF
EXPO.HYB    <- LIB.HYB / DEPTH.REF
EXPO.HYB.SC <- colSums(HYB.SC) / DEPTH.REF
EXPO.HYB.SE <- colSums(HYB.SE) / DEPTH.REF
stopifnot(all(c(EXPO.MIX.SC, EXPO.MIX.SE, EXPO.HYB.SC, EXPO.HYB.SE) > 0))

## 2.0 The library split of the hybrid cells
# The share S.HAT and the split variances SPLIT.ETA of every hybrid cell (Section 1.2) follow the cells' depth order. Every allele dataset carries the split
# variances of its own cells (eta_Hc for the Sc allele, eta_He for the Se allele) and every parental dataset 0; fit_dispersion(eta) subtracts the split bias
# from each fitted allele dispersion, and each bootstrap replicate recomputes it on its resampled cells.
S.HAT <- S.HAT[HYB.ORD]; SPLIT.ETA <- lapply(SPLIT.ETA, function(v) v[HYB.ORD])
stopifnot(isTRUE(all.equal(S.HAT, colSums(HYB.SC) / LIB.HYB)))
# The two-allele decomposition of the hybrid's noise (Methods Appendix D), from all hybrid cells: per gene the extrinsic and intrinsic variances (split
# corrected) and the log2 and raw ploidy shifts Lambda and Lambda_raw (the fall in dispersion when the two alleles are summed). They are reported only.
PLOIDY.COMP <- ploidy_components(HYB.SC, HYB.SE, EXPO.HYB.SC, EXPO.HYB.SE, SPLIT.ETA)
cat(sprintf("Ploidy shift: median Lambda %.3f (log2), median Lambda_raw %.4f\n", median(PLOIDY.COMP$Lambda, na.rm = TRUE), median(PLOIDY.COMP$Lambda_raw, na.rm = TRUE)))

# Seeds and resample counts for the bootstrap and the coexpression steps
N.BOOT <- 1000; SEED.BOOT <- 1            # bootstrap resamples B; the smallest sign-test p-value is 2 / (B + 1)
N.BOOT.REP <- 2                           # bootstrap replicates at seeds SEED.BOOT, SEED.BOOT + 1, ...; replicate 1 is reported, the rest check seed adequacy
N.COEXPR <- 5000; SEED.COEXPR <- 1        # Coexpression

## 2.1 Internal split fraction
# Builds a rough gene set from raw count for an exploratory NB fit. Used to 
# choose the split of cells that should be used so that cis and trans estimates
# have similar power to detect significant differences
PILOT.MATS  <- list(MIX.SC = MIX.SC, MIX.SE = MIX.SE, HYB.SC = HYB.SC, HYB.SE = HYB.SE)
PILOT.EXPOS <- list(MIX.SC = EXPO.MIX.SC, MIX.SE = EXPO.MIX.SE, HYB.SC = EXPO.HYB.SC, HYB.SE = EXPO.HYB.SE)
PILOT.GENES <- qc_gene_keep(PILOT.MATS, lambda0 = 0.001, cell_frac = 0.10, rule = "all")$genes   # the split fraction needs genes informative in all four datasets

# The five datasets that need no hybrid split (parents, hybrid alleles, summed hybrid) are fitted first, with the split correction of the allele datasets, and
# reused in 2.2. SPLIT.FIT.ETAS holds the split variance of every cell of every dataset: eta_Hc or eta_He for an allele dataset, 0 for the parents and for the
# summed counts (reported only, fitted without a correction).
SPLIT.FIT.MATS  <- list(MIX.SC = MIX.SC, MIX.SE = MIX.SE, HYB.SC = HYB.SC, HYB.SE = HYB.SE, HYB.COMB = HYB.COMB)
SPLIT.FIT.EXPOS <- list(MIX.SC = EXPO.MIX.SC, MIX.SE = EXPO.MIX.SE, HYB.SC = EXPO.HYB.SC, HYB.SE = EXPO.HYB.SE, HYB.COMB = EXPO.HYB)
SPLIT.FIT.ETAS  <- list(MIX.SC = 0, MIX.SE = 0, HYB.SC = SPLIT.ETA$Hc, HYB.SE = SPLIT.ETA$He, HYB.COMB = 0)
NUM.CORES.LOCAL <- max(1, detectCores() - 1)
cl <- makeCluster(NUM.CORES.LOCAL, type = "PSOCK")
SPLIT.FIT.RESULTS <- list()
for (nm in names(SPLIT.FIT.MATS)) {
  cat(sprintf("[%s] fitting %-10s %d genes, %d cells\n", format(Sys.time(), "%H:%M:%S"), nm, nrow(SPLIT.FIT.MATS[[nm]]), ncol(SPLIT.FIT.MATS[[nm]])))
  flush.console()
  SPLIT.FIT.RESULTS[[nm]] <- fit_counts_offset(SPLIT.FIT.MATS[[nm]], SPLIT.FIT.EXPOS[[nm]], cl = cl, eta = SPLIT.FIT.ETAS[[nm]])
}

## ---- Cluster round trip: Rscript gene_pilot.R ----
## Reads gene_pilot_inputs.rda (saved below), writes gene_pilot_output.rda (PILOT.SE)
save(PILOT.MATS, PILOT.EXPOS, PILOT.GENES, N.BOOT, SEED.BOOT, file = file.path(INPUT.DIR, "gene_pilot_inputs.rda"))
load(file.path(OUTPUT.DIR, "gene_pilot_output.rda"))
## ---- end cluster round trip ----
# The dispersion, kinetic balance and burst size partitions pool gamma over the genes with no zero or failed pilot bootstrap replicate in any of the four datasets
# (Methods: Estimating partition fractions; a failed refit counts as zero), because log2 phi, log2 kappa and log2 beta are undefined at a zero dispersion.
PILOT.RESOLVED <- PILOT.SE$gene[Reduce(`&`, lapply(names(PILOT.MATS), function(k) (PILOT.SE[[paste0("zero_", k)]] == 0) %in% TRUE))]

## Pooled f* for the mean and noise axes. A and B are pooled across
## genes BEFORE the ratio and sqrt, not averaged per-gene afterward,
## because squaring a bootstrap SE roughly doubles its relative
## error, and a per-gene ratio of two such squared, independently
## noisy quantities amplifies sampling noise, worse for size than for
## mean, since dispersion estimates are inherently noisier to begin
## with. Median pooling is used because both A and B are right-
## skewed: low expression inflates the mean axis, low true
## overdispersion inflates the noise axis. Neither is a reason to
## drop a gene, since both just mean less information for that gene's
## Sc/Se contrast, the same way a small true effect size makes
## detection harder without indicating a problem with the gene.
##
## A is the per-cell variance of the hybrid allele contrast, n_h times
## var(SC) + var(SE) - 2 cov(SC, SE): the two alleles are measured in the same
## cells, so their estimates co-vary and the contrast variance is smaller than
## the sum of the two marginal variances. B is the parental term; the parents
## are different cells, so its two variances add.
## pilot: PILOT.SE table from gene_pilot.R; n_h: number of hybrid cells.
## Returns f_mean / f_disp (split fractions), r_mean / r_disp (B * Nh / A), the
## number of genes pooled on each axis, and the median allele correlation
## (cor_mean / cor_disp) that the covariance term removes.
# Estimate split fraction for mean, noise, kinetic balance and burst size
SPLIT.FRAC <- local({
  pilot <- PILOT.SE
  n_h <- ncol(HYB.SC)
  ## Closed-form balance point. With A the hybrid-driven variance
  ## coefficient and B the fixed, non-tunable parent-driven term,
  ## setting SE_cis(f) = SE_trans(f) gives a quadratic in f whose root
  ## in (0, 0.5] is f* = [(2+r) - sqrt(r^2+4)] / (2r), r = B*Nh/A.
  ## r -> 0 (parent term negligible) recovers f* -> 0.5, the even
  ## split, correctly, since there is then no asymmetry to correct for.
  ## The dispersion axis, the kinetic balance axis (log kappa = -log mu - 2 log phi) and the burst size axis (log beta = log mu + log phi) pool only the genes
  ## with no zero or failed replicate in the parents and both alleles (PILOT.RESOLVED).

  cov_cols <- c("HYB_logmu_cov", "HYB_logdisp_cov", "HYB_logkbal_cov", "HYB_logbsize_cov")
  if (!all(cov_cols %in% names(pilot)))
    stop("PILOT.SE has no hybrid-allele covariance columns (", paste(cov_cols, collapse = ", "),
         "); rerun gene_pilot.R so it records them.")
  A_mean <- n_h * (pilot$HYB.SC_logmu_se^2   + pilot$HYB.SE_logmu_se^2   - 2 * pilot$HYB_logmu_cov)
  B_mean <-        pilot$MIX.SC_logmu_se^2   + pilot$MIX.SE_logmu_se^2
  A_disp <- n_h * (pilot$HYB.SC_logdisp_se^2 + pilot$HYB.SE_logdisp_se^2 - 2 * pilot$HYB_logdisp_cov)
  B_disp <-        pilot$MIX.SC_logdisp_se^2 + pilot$MIX.SE_logdisp_se^2
  A_kbal <- n_h * (pilot$HYB.SC_logkbal_se^2 + pilot$HYB.SE_logkbal_se^2 - 2 * pilot$HYB_logkbal_cov)
  B_kbal <-        pilot$MIX.SC_logkbal_se^2 + pilot$MIX.SE_logkbal_se^2
  A_bsize <- n_h * (pilot$HYB.SC_logbsize_se^2 + pilot$HYB.SE_logbsize_se^2 - 2 * pilot$HYB_logbsize_cov)
  B_bsize <-        pilot$MIX.SC_logbsize_se^2 + pilot$MIX.SE_logbsize_se^2

  ok_mean <- is.finite(A_mean) & is.finite(B_mean) & A_mean > 0
  ok_disp <- is.finite(A_disp) & is.finite(B_disp) & A_disp > 0 & pilot$gene %in% PILOT.RESOLVED
  ok_kbal <- is.finite(A_kbal) & is.finite(B_kbal) & A_kbal > 0 & pilot$gene %in% PILOT.RESOLVED
  ok_bsize <- is.finite(A_bsize) & is.finite(B_bsize) & A_bsize > 0 & pilot$gene %in% PILOT.RESOLVED

  r_mean <- median(B_mean[ok_mean]) * n_h / median(A_mean[ok_mean])
  r_disp <- median(B_disp[ok_disp]) * n_h / median(A_disp[ok_disp])
  r_kbal <- median(B_kbal[ok_kbal]) * n_h / median(A_kbal[ok_kbal])
  r_bsize <- median(B_bsize[ok_bsize]) * n_h / median(A_bsize[ok_bsize])

  list(f_mean = fstar_from_r(r_mean), f_disp = fstar_from_r(r_disp), f_kbal = fstar_from_r(r_kbal), f_bsize = fstar_from_r(r_bsize),
       r_mean = r_mean, r_disp = r_disp, r_kbal = r_kbal, r_bsize = r_bsize,
       n_genes_mean = sum(ok_mean), n_genes_disp = sum(ok_disp), n_genes_kbal = sum(ok_kbal), n_genes_bsize = sum(ok_bsize),
       cor_mean = median((pilot$HYB_logmu_cov   / (pilot$HYB.SC_logmu_se   * pilot$HYB.SE_logmu_se))[ok_mean],   na.rm = TRUE),
       cor_disp = median((pilot$HYB_logdisp_cov / (pilot$HYB.SC_logdisp_se * pilot$HYB.SE_logdisp_se))[ok_disp], na.rm = TRUE),
       cor_kbal = median((pilot$HYB_logkbal_cov / (pilot$HYB.SC_logkbal_se * pilot$HYB.SE_logkbal_se))[ok_kbal], na.rm = TRUE),
       cor_bsize = median((pilot$HYB_logbsize_cov / (pilot$HYB.SC_logbsize_se * pilot$HYB.SE_logbsize_se))[ok_bsize], na.rm = TRUE))
})

## 2.2 Split-dependent NB fits
# Partitions the hybrid cells four times, each a depth-balanced split of the same cells (Methods: Separate partitions for each quantity):
# HYC/HYT at SPLIT.FRAC$f_mean, used for the mean (MU) axis,
# HYC.N/HYT.N at SPLIT.FRAC$f_disp, used for the noise (DISP) axis,
# HYC.K/HYT.K at SPLIT.FRAC$f_kbal, used for kinetic balance, and HYC.Z/HYT.Z at SPLIT.FRAC$f_bsize, used for burst size; each of these two fits the mean and
# the dispersion on the same cells.
SPLIT.IDX.MEAN  <- split_indices_by_depth(ncol(HYB.SC), SPLIT.FRAC$f_mean)
SPLIT.IDX.DISP  <- split_indices_by_depth(ncol(HYB.SC), SPLIT.FRAC$f_disp)
SPLIT.IDX.KBAL  <- split_indices_by_depth(ncol(HYB.SC), SPLIT.FRAC$f_kbal)
SPLIT.IDX.BSIZE <- split_indices_by_depth(ncol(HYB.SC), SPLIT.FRAC$f_bsize)

# The Sc share of each subset of hybrid cells, reported only: each allele is offset by its own library, so the share enters no contrast, and the depth-matched
# splits keep the subsets' shares close to that of all cells.
SPLIT.OFFSET <- data.frame(
  subset = c("all hybrid cells", "HYC", "HYT", "HYC.N", "HYT.N", "HYC.K", "HYT.K", "HYC.Z", "HYT.Z"),
  share_log2 = sapply(list(seq_along(S.HAT), SPLIT.IDX.MEAN$c, SPLIT.IDX.MEAN$t, SPLIT.IDX.DISP$c, SPLIT.IDX.DISP$t, SPLIT.IDX.KBAL$c, SPLIT.IDX.KBAL$t,
                           SPLIT.IDX.BSIZE$c, SPLIT.IDX.BSIZE$t), function(ix) log2(mean(S.HAT[ix]) / (1 - mean(S.HAT[ix])))))
SPLIT.OFFSET$difference_from_all <- SPLIT.OFFSET$share_log2 - SPLIT.OFFSET$share_log2[1]
cat("Sc:Se balance log2[s-bar / (1 - s-bar)] of each hybrid cell subset\n"); print(SPLIT.OFFSET, digits = 4, row.names = FALSE)

# The four partitions: gamma-hat (the parental variance in units of the best hybrid precision, median-pooled over genes), the cis fraction f and the resulting
# numbers of cis and trans cells for the mean, dispersion, kinetic balance and burst size axes. The Methods drop terms of order 1/N on the basis that every group keeps about
# PARTITION.MIN.CELLS cells or more, so a smaller partition is flagged. The median pilot SE of log phi per dataset documents how imprecisely phi is estimated.
PARTITION.MIN.CELLS <- 800
PARTITION.REPORT <- data.frame(
  quantity = c("mean", "dispersion", "kinetic balance", "burst size"), gamma = c(SPLIT.FRAC$r_mean, SPLIT.FRAC$r_disp, SPLIT.FRAC$r_kbal, SPLIT.FRAC$r_bsize),
  f = c(SPLIT.FRAC$f_mean, SPLIT.FRAC$f_disp, SPLIT.FRAC$f_kbal, SPLIT.FRAC$f_bsize),
  genes_pooled = c(SPLIT.FRAC$n_genes_mean, SPLIT.FRAC$n_genes_disp, SPLIT.FRAC$n_genes_kbal, SPLIT.FRAC$n_genes_bsize),
  n_cis = c(length(SPLIT.IDX.MEAN$c), length(SPLIT.IDX.DISP$c), length(SPLIT.IDX.KBAL$c), length(SPLIT.IDX.BSIZE$c)),
  n_trans = c(length(SPLIT.IDX.MEAN$t), length(SPLIT.IDX.DISP$t), length(SPLIT.IDX.KBAL$t), length(SPLIT.IDX.BSIZE$t)))
PARTITION.REPORT$below_min_cells <- pmin(PARTITION.REPORT$n_cis, PARTITION.REPORT$n_trans) < PARTITION.MIN.CELLS
PILOT.LOGPHI.SE <- vapply(c("MIX.SC", "MIX.SE", "HYB.SC", "HYB.SE"), function(k) median(PILOT.SE[[paste0(k, "_logdisp_se")]], na.rm = TRUE), numeric(1))
cat("Partitions of the hybrid cells\n"); print(PARTITION.REPORT, digits = 4, row.names = FALSE)
if (any(PARTITION.REPORT$below_min_cells)) warning(sprintf("a partition holds fewer than %d cells; the O(1/N) terms the Methods drop may matter there", PARTITION.MIN.CELLS))
cat("Median bootstrap SE of log phi in the pilot (natural log):\n"); print(round(PILOT.LOGPHI.SE, 3))
## How imprecise the dispersion is next to the mean (Methods: Burst kinetics). Per group, the median pilot bootstrap SE of log2 phi and of log2 mu over the
## genes with no zero or failed pilot replicate (PILOT.RESOLVED), and the median of their per-gene ratio, the factor by which the dispersion is less precise than the mean.
PILOT.PRECISION <- local({
  rows <- list()
  for (k in c("MIX.SC", "MIX.SE", "HYB.SC", "HYB.SE")) {
    i <- PILOT.SE$gene %in% PILOT.RESOLVED
    sp <- PILOT.SE[[paste0(k, "_logdisp_se")]][i] / log(2); sm <- PILOT.SE[[paste0(k, "_logmu_se")]][i] / log(2)
    rows[[k]] <- data.frame(dataset = k, genes = sum(is.finite(sp)), median_se_log2_phi = median(sp, na.rm = TRUE), median_se_log2_mu = median(sm, na.rm = TRUE),
                            median_ratio_phi_to_mu = median(sp / sm, na.rm = TRUE), row.names = NULL)
  }
  do.call(rbind, rows)
})
cat("Precision of the dispersion against the mean (pilot bootstrap, genes without zero replicates, log2 scale):\n"); print(PILOT.PRECISION, digits = 3, row.names = FALSE)
write.csv(PILOT.PRECISION, file.path(TABLE.DIR, "pilot_precision.csv"), row.names = FALSE)
write.csv(PARTITION.REPORT, file.path(TABLE.DIR, "partition_report.csv"), row.names = FALSE)

# SPLIT.FIT.MATS/SPLIT.FIT.EXPOS/SPLIT.FIT.ETAS hold 21 datasets, each with its own offsets (a hybrid allele its own library L_Hc / D or L_He / D,
# HYB.COMB the summed L_H / D) and the split variances of its cells:
# 5 split-independent (MIX.SC, MIX.SE, HYB.SC, HYB.SE, HYB.COMB), already fitted in 2.1
# 4 at f_mean (HYC/HYT x SC/SE)
# 4 at f_disp (HYC.N/HYT.N x SC/SE)
# 4 at f_kbal (HYC.K/HYT.K x SC/SE)
# 4 at f_bsize (HYC.Z/HYT.Z x SC/SE)
for (sp in list(list(idx = SPLIT.IDX.MEAN, tag = ""), list(idx = SPLIT.IDX.DISP, tag = ".N"), list(idx = SPLIT.IDX.KBAL, tag = ".K"), list(idx = SPLIT.IDX.BSIZE, tag = ".Z")))
  for (side in c("c", "t")) for (al in c("SC", "SE")) {
    nm <- paste0("HY", toupper(side), ".", al, sp$tag)
    SPLIT.FIT.MATS[[nm]]  <- list(SC = HYB.SC, SE = HYB.SE)[[al]][, sp$idx[[side]]]
    SPLIT.FIT.EXPOS[[nm]] <- list(SC = EXPO.HYB.SC, SE = EXPO.HYB.SE)[[al]][sp$idx[[side]]]
    SPLIT.FIT.ETAS[[nm]]  <- list(SC = SPLIT.ETA$Hc, SE = SPLIT.ETA$He)[[al]][sp$idx[[side]]]
  }
stopifnot(setequal(names(SPLIT.FIT.MATS), names(.DRAW.KEY)))

t0 <- Sys.time()
for (nm in setdiff(names(SPLIT.FIT.MATS), names(SPLIT.FIT.RESULTS))) {
  cat(sprintf("[%s] fitting %-10s %d genes, %d cells\n", format(Sys.time(), "%H:%M:%S"), nm, nrow(SPLIT.FIT.MATS[[nm]]), ncol(SPLIT.FIT.MATS[[nm]])))
  flush.console()
  SPLIT.FIT.RESULTS[[nm]] <- fit_counts_offset(SPLIT.FIT.MATS[[nm]], SPLIT.FIT.EXPOS[[nm]], cl = cl, eta = SPLIT.FIT.ETAS[[nm]])
}
cat(sprintf("split fits done: %d datasets in %.1f min\n", length(SPLIT.FIT.RESULTS), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
stopCluster(cl)
## ---- end local parallel cluster ----

# The 21 fits in the order of the datasets of .DRAW.KEY
SPLIT.FITS <- SPLIT.FIT.RESULTS[names(.DRAW.KEY)]
SPLIT.FIT.MATS <- SPLIT.FIT.MATS[names(.DRAW.KEY)]; SPLIT.FIT.EXPOS <- SPLIT.FIT.EXPOS[names(.DRAW.KEY)]; SPLIT.FIT.ETAS <- SPLIT.FIT.ETAS[names(.DRAW.KEY)]

NCELLS <- vapply(SPLIT.FIT.MATS, ncol, integer(1))

## 2.3 Per-gene contrasts, bootstrap SEs, intervals and sign tests

## Information floors of the 21 datasets. They are the Section 1 floors applied to each dataset: a raw mean count above the relative abundance
## floor times the dataset's depth, and detection in at least GENE.QC$n_min cells, one absolute number, so every dataset faces the same information
## requirement (enough data to estimate a mean). A mean is informative in a dataset when the gene meets both floors. The fit tables must be gene-aligned.
SPLIT.DEPTH <- vapply(SPLIT.FIT.MATS, function(m) sum(m) / ncol(m), numeric(1))
FILTER.GROUPS <- names(SPLIT.FITS)
stopifnot(all(FILTER.GROUPS %in% names(NCELLS)), all(FILTER.GROUPS %in% names(SPLIT.DEPTH)),
          all(vapply(SPLIT.FITS, function(f) identical(rownames(f), rownames(SPLIT.FITS[[1]])), logical(1))))
FILTER.FLOOR <- GENE.QC$p_min * SPLIT.DEPTH[FILTER.GROUPS]   # the Section 1 relative abundance floor times each dataset's depth, so it is the same rule at every depth
FILTER.NMIN  <- GENE.QC$n_min                                 # the Section 1 detected-cell floor, one number for every dataset

## Fit summary of every dataset: the genes with a dispersion estimate, those at the Poisson limit (phi = 0), the fits whose maximum reached either end of the
## search range, and the genes whose split correction moved a positive fit to zero.
FIT.COUNTS <- data.frame(dataset = FILTER.GROUPS, genes = vapply(SPLIT.FITS, function(f) sum(is.finite(f$DISP)), numeric(1)),
                         phi_zero = vapply(SPLIT.FITS, function(f) sum(f$DISP %in% 0), numeric(1)), hit_range = vapply(SPLIT.FITS, function(f) sum(f$HIT_RANGE %in% 1), numeric(1)),
                         zero_after_split_correction = vapply(SPLIT.FITS, function(f) sum(f$DISP %in% 0 & f$DISP_APP > 0, na.rm = TRUE), numeric(1)), row.names = NULL)
print(FIT.COUNTS, row.names = FALSE)
write.csv(FIT.COUNTS, file.path(TABLE.DIR, "dispersion_fit_counts.csv"), row.names = FALSE)

## Weighted method-of-moments fits of every gene in the 21 datasets, in the layout of SPLIT.FITS (MU, DISP; MEAN_CT and N_EXPR are shared), local
## and serial (a few seconds per dataset per thousand genes). They carry the same split corrections as the NB fits and share the NB definition flags.
SPLIT.FITS.W <- lapply(setNames(FILTER.GROUPS, FILTER.GROUPS), function(g) {
  f <- fit_counts_dispersion(SPLIT.FIT.MATS[[g]], SPLIT.FIT.EXPOS[[g]], SPLIT.FIT.ETAS[[g]], "weighted")
  data.frame(MU = f[, "mu"], DISP = f[, "disp"], BOUNDARY = f[, "boundary"], CONVERGED = f[, "converged"],
             MEAN_CT = SPLIT.FITS[[g]]$MEAN_CT, N_EXPR = SPLIT.FITS[[g]]$N_EXPR, row.names = rownames(f))
})

## Master gene table: every fitted gene, whether or not it enters inference. Each dataset keeps its fitted mean and dispersion, the fit status
## (gene_fit_status(): positive, zero_boundary, failed, no_information, missing), the information floor (info_ok: mean count and detected cells) and whether the
## fit reached an end of the search range (.hit_range), so a zero-boundary estimate is a valid result and a failed fit a separate state.
## Each reported mode then gets one definition flag per scale from the datasets that feed it (.MODES, with the noise axis read through .DISP_SOURCE, burst size
## through .BSIZE_SOURCE and kinetic balance through .KBAL_SOURCE); every dataset a flag reads must be informative (info_ok): mean_<mode>_valid needs finite
## means; raw_<mode>_valid a fitted phi >= 0 in every noise dataset; log_<mode>_valid a fitted phi > 0 there, which the log2 scale needs; bsize_<mode>_valid and
## kbal_<mode>_valid phi > 0 and finite means in every dataset of their source, and rbsize_<mode>_valid phi >= 0 (b = mu phi is defined at zero). These flags
## apply the observed-fit rules of the Methods (Contrasts): a failed observed fit leaves no estimate, interval or p-value on either scale, and a zero observed
## estimate none on the log2 scale and none for raw theta or kappa (rtheta reads the log flag, rkbal the kbal flag); every defined contrast is tested.
## inference_set marks the genes the bootstrap jobs run on (GENES.INFER): every gene for which at least one contrast is defined. in_matched_set marks the genes
## with every contrast defined: an informative mean and a fitted phi > 0 in every contrast dataset, the single gene set of the main-text comparisons (GENES).
GENE.TABLE <- local({
  fits <- SPLIT.FITS
  genes <- rownames(fits[[1]])
  tab <- data.frame(gene = genes, row.names = genes, stringsAsFactors = FALSE)
  status <- sapply(FILTER.GROUPS, gene_fit_status, fits = fits)
  info   <- sapply(FILTER.GROUPS, function(g) is.finite(fits[[g]]$MEAN_CT) & fits[[g]]$MEAN_CT >= FILTER.FLOOR[[g]] & fits[[g]]$N_EXPR >= FILTER.NMIN)
  rownames(status) <- rownames(info) <- genes
  mu  <- sapply(FILTER.GROUPS, function(g) as.numeric(as.character(fits[[g]]$MU))); rownames(mu) <- genes
  phi <- sapply(FILTER.GROUPS, function(g) as.numeric(as.character(fits[[g]]$DISP))); rownames(phi) <- genes
  for (g in FILTER.GROUPS) {
    tab[[paste0(g, ".mu")]]     <- mu[, g]
    tab[[paste0(g, ".disp")]]   <- phi[, g]
    tab[[paste0(g, ".status")]] <- status[, g]
    tab[[paste0(g, ".info_ok")]] <- info[, g]
    tab[[paste0(g, ".hit_range")]] <- fits[[g]]$HIT_RANGE
  }
  pos <- info & is.finite(phi) & phi > 0; nonneg <- info & is.finite(phi) & phi >= 0
  all_of <- function(groups, ok) rowSums(ok[, groups, drop = FALSE]) == length(groups)
  mean_ok <- function(groups) all_of(groups, info & is.finite(mu))
  for (md in .OUT_MODES) {
    noise <- .MODES[[.DISP_SOURCE[[md]]]]; bs <- .BSIZE_SOURCE[[md]]; kb <- .KBAL_SOURCE[[md]]
    tab[[paste0("mean_", md, "_valid")]]   <- mean_ok(.MODES.MEAN[[md]])
    tab[[paste0("raw_", md, "_valid")]]    <- all_of(noise, nonneg)
    tab[[paste0("log_", md, "_valid")]]    <- all_of(noise, pos)
    tab[[paste0("bsize_", md, "_valid")]]  <- all_of(.MODES[[bs]], pos) & mean_ok(.MODES.MEAN[[bs]])
    tab[[paste0("rbsize_", md, "_valid")]] <- all_of(.MODES[[bs]], nonneg) & mean_ok(.MODES.MEAN[[bs]])
    tab[[paste0("kbal_", md, "_valid")]]   <- all_of(.MODES[[kb]], pos) & mean_ok(.MODES.MEAN[[kb]])
  }
  flags <- grep("^(mean|raw|log|bsize|rbsize|kbal)_.*_valid$", names(tab))
  tab$inference_set <- rowSums(tab[, flags]) > 0
  tab$in_matched_set <- all_of(.CONTRAST.GROUPS, pos & is.finite(mu))
  ## The statuses of the weighted method of moments (SPLIT.FITS.W) on the same datasets, for reference; its contrasts use the NB flags.
  wstatus <- sapply(FILTER.GROUPS, gene_fit_status, fits = SPLIT.FITS.W)
  rownames(wstatus) <- genes
  for (g in FILTER.GROUPS) { tab[[paste0(g, ".w_disp")]] <- SPLIT.FITS.W[[g]]$DISP; tab[[paste0(g, ".w_status")]] <- wstatus[, g] }
  tab
})
GENES.INFER <- GENE.TABLE$gene[GENE.TABLE$inference_set]
## GENES is the matched set, the genes every log2 analysis and every main-text comparison uses
GENES <- GENE.TABLE$gene[GENE.TABLE$in_matched_set]

# Create the bootstrap input file. The jobs run on the inference set (GENES.INFER), the genes for which at least one contrast is defined, so each
# *.INFER object below holds those genes; after the cluster round trip the objects of the same names without the suffix are rebuilt on GENES (the matched set).
CONTRAST.MATS.INFER <- lapply(SPLIT.FIT.MATS[names(.DRAW.KEY)], function(m) m[GENES.INFER, , drop = FALSE])

CONTRAST.EXPOS <- SPLIT.FIT.EXPOS       # offsets keyed by dataset, as the fits used them

CONTRAST.FITS.INFER <- lapply(SPLIT.FITS, function(fr) data.frame(MU = as.numeric(as.character(fr[GENES.INFER, "MU"])), DISP = as.numeric(as.character(fr[GENES.INFER, "DISP"])), row.names = GENES.INFER))

# The split variance of every cell of every dataset (0 for the parents), which every bootstrap replicate reads for its resampled cells. The ploidy shifts of the
# summed counts are reported only (PLOIDY.SHIFT, PLOIDY.SHIFT.RAW: Lambda and Lambda_raw, Methods Appendix D).
CONTRAST.ETAS <- SPLIT.FIT.ETAS
PLOIDY.SHIFT.INFER <- setNames(PLOIDY.COMP$Lambda, rownames(PLOIDY.COMP))[GENES.INFER]; PLOIDY.SHIFT.RAW.INFER <- setNames(PLOIDY.COMP$Lambda_raw, rownames(PLOIDY.COMP))[GENES.INFER]

# The contrasts the fits of each gene define (GENE.TABLE flags by scale and mode): the jobs set every other contrast of the gene to NA (apply_gate()).
GATES <- as.matrix(GENE.TABLE[match(GENES.INFER, GENE.TABLE$gene), grep("^(mean|raw|log|bsize|rbsize|kbal)_.*_valid$", names(GENE.TABLE))])
colnames(GATES) <- sub("_valid$", "", colnames(GATES)); rownames(GATES) <- GENES.INFER

## ---- The staged bootstrap (Methods: Bootstrap tests of significance) ----
## Replicates are drawn in stages, and a gene gets more replicates only where they could change a call. Every gene gets N.BOOT.STAGE[1] replicates. A family
## (the mean contrasts, or those that need a dispersion fit) continues to N.BOOT.STAGE[2] fresh replicates, and then to N.BOOT.STAGE[3], while some test that
## decides a call is unsettled: the Monte Carlo bound on its p-value (level 1 - STAGE.EPS, from its null-side count) reaches the band where its BH cutoff lies,
## so more replicates could move it across the cutoff (stage_unsettled()). The tests that decide calls are every sign test in its genome-wide BH family and the
## equivalence and split tests of the gene's current branch in each classification scheme, within that branch. A clearly significant, clearly equivalent or
## clearly null gene stops after the first stage. The p-value and interval of each contrast come from its gene's final stage, the mean and the
## dispersion family staged separately, so a mean contrast that needs more replicates forces no dispersion refits. Each stage's draws come from its own draw
## plan (make_draw_plan(): parents and undivided hybrid cells resampled, each copy keeping its partition memberships, draw b seeded from the plan's seed and b),
## so the jobs draw their own indices and later stages are fresh. Stage 1 runs N.BOOT.REP seed replicates; replicate 1 is the first stage and the others
## check seed adequacy.
N.BOOT.STAGE <- c(N.BOOT, 10000, 100000)    # replicates of the three stages
STAGE.EPS    <- 0.001                      # Monte Carlo error level of the bound on each p-value: a family continues while a call-deciding test's bound meets its BH cutoff band
N.STAGE.ARRAY <- 20                         # gene blocks of stages 3 and 4, one array task each (gene_boot_stage.sub --array=1-20)
DRAW.SPLITS <- list(HYC = SPLIT.IDX.MEAN$c, HYC.N = SPLIT.IDX.DISP$c, HYC.K = SPLIT.IDX.KBAL$c, HYC.Z = SPLIT.IDX.BSIZE$c)
BOOT.PLANS <- list(rep = lapply(SEED.BOOT + seq_len(N.BOOT.REP) - 1, function(seed) make_draw_plan(NCELLS, N.BOOT.STAGE[1], seed, splits = DRAW.SPLITS)),
                   stage3 = make_draw_plan(NCELLS, N.BOOT.STAGE[2], SEED.BOOT + 1000, splits = DRAW.SPLITS),
                   stage4 = make_draw_plan(NCELLS, N.BOOT.STAGE[3], SEED.BOOT + 2000, splits = DRAW.SPLITS))
## The first-stage draws as index lists, for gene_cond.R, which conditions on exactly these replicates (plan_draw() gives the same draws in gene_boot.R).
DRAWS.STAGE1 <- make_draws(NCELLS, N.BOOT.STAGE[1], SEED.BOOT, splits = DRAW.SPLITS)

## Margins of the classes (Methods: Classification). An equivalence test asks whether a contrast lies within +-delta of zero (equiv_boot_p()). The log2
## dispersion and burst size take delta = log2(1.15), a 15% change, the effect the power analysis was designed to detect (burst frequency, alpha = 1 / phi, has
## the dispersion's log2 contrasts with the sign reversed and so the same margin); kinetic balance, kappa = 1 / (mu phi^2), carries phi squared and takes twice
## that. log2 beta and log2 kappa also carry the mean contrast (log2 beta = log2 mu + log2 phi, log2 kappa = -log2 mu - 2 log2 phi); their margins are the change
## a delta_phi change in phi alone produces, which exceeds the change the mean alone produces at its own margin as long as delta_mu < delta_phi, which holds when
## log2 mu is estimated more precisely than log2 phi and is checked below. The mean takes the margin that is the same multiple of its median SE as the dispersion margin is of the dispersion's, so the mean and the noise are
## tested alike: delta_mu = delta_phi median SE(log2 mu) / median SE(log2 phi), each SE that of the parental contrast (the pilot SEs of the two parents
## combined), both medians over the same pilot genes, those with no zero or failed replicate (PILOT.RESOLVED). The pilot fixes the margins before
## any bootstrap job, and the jobs compute the equivalence p-values with them.
CLASS.DELTA.PHI <- log2(1.15)
CLASS.MARGIN <- local({
  res <- PILOT.SE$gene %in% PILOT.RESOLVED
  se_mu  <- median(sqrt(PILOT.SE$MIX.SC_logmu_se^2 + PILOT.SE$MIX.SE_logmu_se^2)[res], na.rm = TRUE)
  se_phi <- median(sqrt(PILOT.SE$MIX.SC_logdisp_se^2 + PILOT.SE$MIX.SE_logdisp_se^2)[res], na.rm = TRUE)
  structure(c(mean = CLASS.DELTA.PHI * se_mu / se_phi, disp = CLASS.DELTA.PHI, bsize = CLASS.DELTA.PHI, kbal = 2 * CLASS.DELTA.PHI, mdisp = CLASS.DELTA.PHI),
            se_phi = se_phi)            # the median SE of the parental log2 phi contrast, which also scales the co-expression margin (Section 4)
})
stopifnot(all(names(CLASS.MARGIN) == .CLASS.QUANTITIES), all(is.finite(CLASS.MARGIN) & CLASS.MARGIN > 0),
          "the mean margin must be below the dispersion margin, so the margins of burst size and kinetic balance can rest on their phi part" =
            CLASS.MARGIN[["mean"]] < CLASS.MARGIN[["disp"]])
cat("Margins of the equivalence tests (log2):\n"); print(round(CLASS.MARGIN, 4))

## Mean-adjusted dispersion (Methods: Mean-adjusted dispersion; supplement). log2 phi falls with log2 mu across genes, so a gene whose mean changes also moves
## its expected phi. Each group (Pc, Pe, Hc, He) gets its own trend of log2 phi in log2 mu, fitted once on the observed fits of all its cells (the hybrid
## alleles on all hybrid cells, split-corrected and unscaled) and held fixed; every replicate takes the residual of log2 phi from its group's trend at its own
## mean (boot_contrasts_one(trend = )), giving the quantity mdisp. Group-specific trends remove any shift shared by the hybrid alleles, so mdisp needs no
## shared shift and its inheritance contrasts compare each genome with its own trend.
MDISP.TREND <- lapply(c(Pc = "MIX.SC", Pe = "MIX.SE", Hc = "HYB.SC", He = "HYB.SE"), function(k) mdisp_trend_fit(CONTRAST.FITS.INFER[[k]]))

## ---- Cluster round trip 1: Rscript gene_boot.R, stage 1 (job array, one task per seed replicate) ----
## gene_boot.R reads gene_boot_inputs.rda and writes gene_boot_output_<k>of<K>.rda (BOOT.CONTRASTS) for seed replicate k, unshifted.
## Every p-value is the bootstrap sign test on these replicates (sign_boot_p(), Methods: Tests of contrasts), computed in the job beside each estimate and interval,
## with each replicate's side of zero read from products of its fitted values (.all_signs()).
## The cluster scripts read the objects under their plain names, with GENES the genes to run, so the inputs are saved from an environment that
## holds the inference-set objects under those names.
JOB.INPUTS <- list2env(list(CONTRAST.MATS = CONTRAST.MATS.INFER, CONTRAST.EXPOS = CONTRAST.EXPOS, CONTRAST.FITS = CONTRAST.FITS.INFER, GENES = GENES.INFER,
                            BOOT.PLANS = BOOT.PLANS, N.BOOT = N.BOOT, CONTRAST.ETAS = CONTRAST.ETAS, GATES = GATES, CLASS.MARGIN = CLASS.MARGIN,
                            MDISP.TREND = MDISP.TREND))
save(list = c("CONTRAST.MATS", "CONTRAST.EXPOS", "CONTRAST.FITS", "GENES", "BOOT.PLANS", "N.BOOT", "CONTRAST.ETAS", "GATES", "CLASS.MARGIN", "MDISP.TREND"), envir = JOB.INPUTS, file = file.path(INPUT.DIR, "gene_boot_inputs.rda"))
BOOT.CONTRASTS.REPS.INFER <- load_replicates("gene_boot", "BOOT.CONTRASTS", N.BOOT.REP, expected = length(GENES.INFER))
stopifnot(identical(sort(BOOT.CONTRASTS.REPS.INFER[[1]]$gene), sort(GENES.INFER)))
## ---- end cluster round trip 1 ----

## Shared shift (Methods: Hybrid noise shift). Both hybrid alleles are noisier than the parents by an amount that falls with expression (checks MID1 to MID6). Xi
## is one straight line, fitted by bisquare robust regression, of the mid log2 dispersion contrast Delta_dom on log2 mu_H, the geometric per-genome hybrid mean of
## the allele fits on all hybrid cells, over calibrator genes (DOM.ADJ.CAL) whose Delta_dom should sit near zero but for the shared shift: genes whose trans and
## total log2 dispersion contrasts are both shown equivalent to zero at the first stage (equivalence p-values against CLASS.MARGIN, BH across genes, q <
## DOM.ADJ.SIG), the rule the classes use, and whose observed Delta_dom is finite (no zero dispersion in any group). Both contrasts are free of Xi. Equivalence
## needs precision, so the calibrators lean toward high expression; the line is therefore evaluated at every gene's log2 mu_H, beyond their range too
## (dom_shift_curve(extend = TRUE)). The calibrator set and the line are fixed from the observed data, and DOM.SHIFT holds each gene's Xi: every later stage
## applies the same Xi in the observed data and in every replicate, so the tests and intervals treat Xi as known. For comparison, DOM.SHIFT.NONSIG is the line
## on the genes whose trans and total contrasts are merely not significant, held at its end values (the earlier rule); it enters no contrast.
DOM.ADJ.SIG  <- 0.05      # BH level of the calibrator genes' equivalence tests (trans and total log2 dispersion contrasts both below it)
BOOT.STAGE1 <- BOOT.CONTRASTS.REPS.INFER[[1]]
STAGE1.Q <- lapply(c(trans = "disp_trans_p", total = "disp_total_p"), function(k) p.adjust(BOOT.STAGE1[[k]], method = "BH"))
STAGE1.QE <- lapply(c(trans = "disp_trans_pe", total = "disp_total_pe"), function(k) p.adjust(BOOT.STAGE1[[k]], method = "BH"))
DOM.ADJ.X <- local({
  l <- 0.5 * (log2(CONTRAST.FITS.INFER$HYB.SC$MU) + log2(CONTRAST.FITS.INFER$HYB.SE$MU)); l[!is.finite(l)] <- NA
  setNames(l, rownames(CONTRAST.FITS.INFER$HYB.SC))[BOOT.STAGE1$gene]
})
DOM.ADJ.FIN <- is.finite(DOM.ADJ.X) & is.finite(BOOT.STAGE1$disp_mid_est)
DOM.ADJ.CAL <- (STAGE1.QE$trans < DOM.ADJ.SIG) %in% TRUE & (STAGE1.QE$total < DOM.ADJ.SIG) %in% TRUE & DOM.ADJ.FIN
DOM.ADJ.CAL.NONSIG <- (STAGE1.Q$trans >= DOM.ADJ.SIG) %in% TRUE & (STAGE1.Q$total >= DOM.ADJ.SIG) %in% TRUE & DOM.ADJ.FIN
DOM.SHIFT <- dom_shift_curve(BOOT.STAGE1$disp_mid_est, DOM.ADJ.X, DOM.ADJ.CAL, extend = TRUE)
DOM.SHIFT.COEF <- attr(DOM.SHIFT, "coef"); DOM.SHIFT <- setNames(as.vector(DOM.SHIFT), BOOT.STAGE1$gene)
DOM.SHIFT.NONSIG <- dom_shift_curve(BOOT.STAGE1$disp_mid_est, DOM.ADJ.X, DOM.ADJ.CAL.NONSIG, extend = FALSE)
DOM.SHIFT.NONSIG.COEF <- attr(DOM.SHIFT.NONSIG, "coef"); DOM.SHIFT.NONSIG <- setNames(as.vector(DOM.SHIFT.NONSIG), BOOT.STAGE1$gene)
DOM.SHIFT <- DOM.SHIFT[is.finite(DOM.SHIFT)]      # a gene without a finite log2 mu_H has no shift and no shifted contrasts
cat(sprintf("Shared shift: %d equivalent calibrator genes of %d; Xi = %.3f %+.3f log2 mu_H, fitted over log2 mu_H %.2f to %.2f and extended beyond\n",
            sum(DOM.ADJ.CAL), nrow(BOOT.STAGE1), DOM.SHIFT.COEF[["intercept"]], DOM.SHIFT.COEF[["slope"]], DOM.SHIFT.COEF[["x_min"]], DOM.SHIFT.COEF[["x_max"]]))
cat(sprintf("For comparison, on the %d non-significant calibrators: Xi = %.3f %+.3f log2 mu_H, held outside %.2f to %.2f\n", sum(DOM.ADJ.CAL.NONSIG),
            DOM.SHIFT.NONSIG.COEF[["intercept"]], DOM.SHIFT.NONSIG.COEF[["slope"]], DOM.SHIFT.NONSIG.COEF[["x_min"]], DOM.SHIFT.NONSIG.COEF[["x_max"]]))

## ---- Cluster round trip 2: Rscript gene_boot.R with GENE_BOOT_STAGE=2 (one task) ----
## The second stage reads gene_boot_inputs.rda and gene_shift_inputs.rda (DOM.SHIFT), reruns the first-stage draws with the fixed shift, and writes
## gene_boot_shift_output.rda (BOOT.CONTRASTS: every first-stage column, the shifted contrasts a<quantity>_<mode>_* and the degrees of dominance k_<quantity>_*
## and kt_<quantity>_*). Its unshifted columns repeat replicate 1 of the first stage exactly, which is checked below.
save(DOM.SHIFT, file = file.path(INPUT.DIR, "gene_shift_inputs.rda"))
load_cluster_output(file.path(OUTPUT.DIR, "gene_boot_shift_output.rda"), "gene_boot.R (stage 2)")
BOOT.SHIFT.INFER <- BOOT.CONTRASTS; rm(BOOT.CONTRASTS)
stopifnot(identical(BOOT.SHIFT.INFER$gene, BOOT.STAGE1$gene),
          isTRUE(all.equal(BOOT.SHIFT.INFER[names(BOOT.STAGE1)], BOOT.STAGE1, check.attributes = FALSE)))
BOOT.SHIFT.INFER$n_boot_mean <- BOOT.SHIFT.INFER$n_boot_disp <- BOOT.SHIFT.INFER$n_boot
## ---- end cluster round trip 2 ----

## ---- Cluster round trips 3 and 4: Rscript gene_boot.R with GENE_BOOT_STAGE=3, then 4 (job arrays over gene blocks, gene_boot_stage.sub) ----
## Each stage reads gene_stage<s>_inputs.rda (STAGE.JOBS: the genes of each family that continue, STAGE.PLAN, STAGE.KEY, N.STAGE.ARRAY) and writes one
## gene_boot_stage<s>_output_<k>of<K>.rda per block (BOOT.MEAN, BOOT.DISP). The later stage's SE, interval and p-value replace those of the earlier one for the
## genes that reached it (merge_boot_stage()); the estimates are the observed contrasts and stay as they are. A stage continues only the genes of the stage
## before it (stage_unsettled(B_only = )). The cutoffs are recomputed after each stage from the p-values then in hand.
BOOT.STAGED.INFER <- BOOT.SHIFT.INFER
STAGE.GENES <- list()
for (st in 3:4) {
  STAGE.JOBS <- lapply(setNames(names(.BOOT.FAMILIES), names(.BOOT.FAMILIES)), function(fam) stage_unsettled(BOOT.STAGED.INFER, fam, STAGE.EPS, B_only = N.BOOT.STAGE[st - 2]))
  STAGE.PLAN <- paste0("stage", st)
  STAGE.KEY  <- list(stage = st, jobs = STAGE.JOBS, plan = BOOT.PLANS[[STAGE.PLAN]][c("seed", "B")], shift = DOM.SHIFT)
  STAGE.GENES[[STAGE.PLAN]] <- STAGE.JOBS
  cat(sprintf("Bootstrap stage %d: %d genes continue for the mean, %d for the dispersion family (%d replicates)\n", st, length(STAGE.JOBS$mean), length(STAGE.JOBS$disp), N.BOOT.STAGE[st - 1]))
  save(STAGE.JOBS, STAGE.PLAN, STAGE.KEY, N.STAGE.ARRAY, file = file.path(INPUT.DIR, sprintf("gene_stage%d_inputs.rda", st)))
  STAGE.OUT <- load_stage_blocks(st, N.STAGE.ARRAY, STAGE.KEY, c("BOOT.MEAN", "BOOT.DISP"))
  stopifnot(setequal(STAGE.OUT$BOOT.MEAN$gene, STAGE.JOBS$mean), setequal(STAGE.OUT$BOOT.DISP$gene, STAGE.JOBS$disp))
  BOOT.STAGED.INFER <- merge_boot_stage(merge_boot_stage(BOOT.STAGED.INFER, STAGE.OUT$BOOT.MEAN, "mean"), STAGE.OUT$BOOT.DISP, "disp")
}
rm(STAGE.OUT, STAGE.JOBS, STAGE.PLAN, STAGE.KEY)
## ---- end cluster round trips 3 and 4 ----
BOOT.STAGE.COUNTS <- data.frame(family = names(.BOOT.FAMILIES),
                                t(vapply(names(.BOOT.FAMILIES), function(fam) table(factor(BOOT.STAGED.INFER[[paste0("n_boot_", fam)]], levels = N.BOOT.STAGE)), integer(3))),
                                row.names = NULL, check.names = FALSE)
# Genes whose calls are still unsettled after the last stage: their Monte Carlo bound still meets the BH cutoff band at N.BOOT.STAGE[3] replicates, so a call
# rests on Monte Carlo error at about the level of STAGE.EPS. They are counted, not run further.
BOOT.STAGE.COUNTS$unsettled_after_last <- vapply(names(.BOOT.FAMILIES), function(fam) length(stage_unsettled(BOOT.STAGED.INFER, fam, STAGE.EPS, B_only = N.BOOT.STAGE[3])), integer(1))
cat("Genes by the final stage of each family (columns: replicates), and genes still unsettled after the last stage:\n"); print(BOOT.STAGE.COUNTS, row.names = FALSE)
write.csv(BOOT.STAGE.COUNTS, file.path(TABLE.DIR, "bootstrap_stage_counts.csv"), row.names = FALSE)
BOOT.CONTRASTS.INFER <- BOOT.STAGED.INFER

## CV2 and Fano factor of every gene in each full dataset and in the per-genome hybrid, reported only: they enter no contrast and no test (Methods: Negative
## binomial model). Both are model values at the reference depth (offset 1), from the per-genome mean rate mu (each allele offset by its own library) and the
## split-corrected dispersion phi: CV2 = 1 / mu + phi, the Poisson part plus the excess, and Fano = 1 + phi mu, which depends on the depth
## it is evaluated at. The per-genome hybrid takes mu_H = (mu_Hc + mu_He) / 2 and, CV2 being a raw-scale quantity, the arithmetic mean of the two allele
## dispersions (Methods: Per-genome hybrid estimates). A phi of zero gives the Poisson values 1 / mu and 1.
GENE.TABLE <- local({
  tab <- GENE.TABLE
  mu <- lapply(setNames(nm = c("MIX.SC", "MIX.SE", "HYB.SC", "HYB.SE")), function(k) tab[[paste0(k, ".mu")]])
  for (k in names(mu)) {
    ph <- tab[[paste0(k, ".disp")]]
    tab[[paste0(k, ".cv2")]]  <- ifelse(mu[[k]] > 0, 1 / mu[[k]] + ph, NA_real_)
    tab[[paste0(k, ".fano")]] <- 1 + ph * mu[[k]]
  }
  mu_h <- (mu$HYB.SC + mu$HYB.SE) / 2; ph_h <- (tab$HYB.SC.disp + tab$HYB.SE.disp) / 2
  tab$H.cv2  <- ifelse(mu_h > 0, 1 / mu_h + ph_h, NA_real_)
  tab$H.fano <- 1 + ph_h * mu_h
  tab
})
stopifnot(all(GENES %in% GENES.INFER))

## The reach of every comparison. EXCLUDED.COUNTS gives, per contrast and scale, the genes whose fits define it (each of which is tested) and the genes excluded
## by reason (no fit, zero estimate, low mean). GENE.SET.SIZES lists the size of every per-contrast set (supplementary tables use each set) and of the matched set
## (main text). No gene is dropped silently: each analysis states the set it used.
EXCLUDED.COUNTS <- do.call(rbind, Map(exclusion_row, rep(.OUT_MODES, each = 6), rep(c("mean", "raw", "log", "bsize", "rbsize", "kbal"), times = length(.OUT_MODES)), MoreArgs = list(tab = GENE.TABLE)))
flag_cols <- grep("^(mean|raw|log|bsize|rbsize|kbal)_.*_valid$", names(GENE.TABLE), value = TRUE)
GENE.SET.SIZES <- data.frame(set = c(flag_cols, "inference_set", "in_matched_set"), genes = c(colSums(GENE.TABLE[, flag_cols]), sum(GENE.TABLE$inference_set), sum(GENE.TABLE$in_matched_set)),
                             of = nrow(GENE.TABLE), row.names = NULL)
print(EXCLUDED.COUNTS, row.names = FALSE)
print(GENE.SET.SIZES, row.names = FALSE)
cat(sprintf("Matched set: %d of %d genes (informative mean and phi > 0 in every contrast dataset)\n", length(GENES), nrow(GENE.TABLE)))

write.csv(GENE.TABLE,             file.path(TABLE.DIR, "gene_master_table.csv"),          row.names = FALSE)
write.csv(EXCLUDED.COUNTS,        file.path(TABLE.DIR, "gene_excluded_counts.csv"),       row.names = FALSE)
write.csv(GENE.SET.SIZES,         file.path(TABLE.DIR, "gene_set_sizes.csv"),             row.names = FALSE)

## BURST.CONTRASTS holds, per gene and mode, the observed estimate, the bootstrap SE and 95% percentile interval (_est, _se, _lo, _hi) of every contrast, and for
## the NB estimator the sign-test p-value (_p, sign_boot_p()): the mean (log2), the dispersion (disp, log2 phi; rdisp, raw phi), the raw burst frequency (rtheta,
## theta = 1 / phi, from the noise partition), the burst size (bsize, mean plus disp in log2 space, and rbsize, raw mu phi, both from the burst size partition)
## and the kinetic balance (kbal, minus mean minus 2 disp, and rkbal, raw 1 / (mu phi^2), both from the kinetic balance partition), in the modes total, cis,
## trans, mid (Delta_dom), par_sc and par_se (Delta_H,Pc and Delta_H,Pe) and inh_c and inh_e (the allelic inheritance contrasts); every mode on the hybrid alleles
## but cis uses the trans cells. log2 theta = -log2 phi, so it takes the disp estimate with its sign reversed and the disp p-value. A replicate at a zero mean or
## dispersion stays in the draws as +-Inf, so a log2 interval can be one-sided or unbounded. The a<quantity>_<mode> columns are the same contrasts after the
## shared shift (DOM.SHIFT), in the modes it moves (.SHIFT.QUANTITIES); k_<quantity>_* and kt_<quantity>_* the degrees of dominance from them, descriptors
## that enter no test. For the classified quantities (mean, disp, bsize, kbal), <quantity>_cmt_* is cis minus trans with its sign-test p-value, and _pe the
## equivalence p-value against CLASS.MARGIN of every contrast the classes use (total, cis, trans, cmt and the shifted hybrid contrasts). The w* columns
## repeat the dispersion quantities with the weighted method of moments (Methods Appendix C) on the same resamples, estimates and intervals only, and
## w<quantity>_<mode>_flag marks a moment estimate outside the Cox-Reid percentile interval. A contrast the observed fits do not define (GATES) is NA throughout.
## The SE, interval and p-value of each contrast come from its gene's final bootstrap stage, the mean family and the dispersion family staged separately
## (n_boot_mean, n_boot_disp: 1,000, 10,000 or 100,000 replicates); the moment columns and the mean-dispersion correlations come from the first stage;
## fs_<dataset>_* count the fitted, boundary and failed refits of the final stage.
## PR holds the sign-test p-values with their BH q-values (Methods: Multiple testing): one family per p column, every contrast (the parental and inheritance
## contrasts included) and every quantity, before and after the shared shift, each adjusted over the genes that have a p-value in it. The equivalence p-values
## (_pe) and the split tests of the classes, cis - trans (_cmt_) among them, are adjusted within the branches of the classification instead (classify_two_test(),
## Section 3), so cis - trans has no genome-wide family.
BURST.CONTRASTS.INFER <- cbind(BOOT.CONTRASTS.INFER, log2_mu_H = unname(DOM.ADJ.X[BOOT.CONTRASTS.INFER$gene]), dom_calibrator = DOM.ADJ.CAL[match(BOOT.CONTRASTS.INFER$gene, BOOT.STAGE1$gene)],
                               dom_shift = unname(DOM.SHIFT[BOOT.CONTRASTS.INFER$gene]))
PR.INFER <- local({
  df <- BURST.CONTRASTS.INFER[, c("gene", grep("_p$", grep("_cmt_", names(BURST.CONTRASTS.INFER), value = TRUE, invert = TRUE), value = TRUE))]
  for (nm in setdiff(names(df), "gene")) df[[sub("_p$", "_q", nm)]] <- p.adjust(df[[nm]], method = "BH")
  df
})

## Fit status of every contrast dataset: the observed fits and the bootstrap refits of the final stage of the dispersion family, each fitted (phi > 0), on the
## boundary (phi = 0, from the zero rule or from truncation after the split correction) or failed (no finite phi; a failed refit counts as zero).
FIT.STATUS.COUNTS <- do.call(rbind, lapply(.CONTRAST.GROUPS, function(grp) {
  ph <- CONTRAST.FITS.INFER[[grp]]$DISP
  data.frame(dataset = grp, obs_fitted = sum(ph > 0, na.rm = TRUE), obs_boundary = sum(ph == 0, na.rm = TRUE), obs_failed = sum(!is.finite(ph)),
             boot_fitted = sum(BURST.CONTRASTS.INFER[[paste0("fs_", grp, "_fit")]], na.rm = TRUE), boot_boundary = sum(BURST.CONTRASTS.INFER[[paste0("fs_", grp, "_bnd")]], na.rm = TRUE),
             boot_failed = sum(BURST.CONTRASTS.INFER[[paste0("fs_", grp, "_fail")]], na.rm = TRUE), row.names = NULL)
}))
cat("Fit status by dataset (observed genes; bootstrap refits summed over genes and replicates):\n"); print(FIT.STATUS.COUNTS, row.names = FALSE)
write.csv(FIT.STATUS.COUNTS, file.path(TABLE.DIR, "fit_status_counts.csv"), row.names = FALSE)

## The shared shift reported by its median within equal-count deciles of log2 mu_H (all genes with a finite log2 mu_H), with the calibrator count and the median
## Delta_dom(log2 phi) of the calibrators before and after the shift in each decile, and the calibrator count and median shift under the non-significance rule
## (DOM.SHIFT.NONSIG), so the deciles where the equivalent calibrators are few show how far the two lines differ; and per mode the median Delta_dom and the significant calls before and after.
DOM.SHIFT.DECILES <- local({
  x <- BURST.CONTRASTS.INFER$log2_mu_H; ok <- is.finite(x)
  dec <- cut(x, unique(quantile(x[ok], 0:10 / 10)), include.lowest = TRUE, labels = FALSE)
  cal <- BURST.CONTRASTS.INFER$dom_calibrator; d <- BURST.CONTRASTS.INFER$disp_mid_est; a <- BURST.CONTRASTS.INFER$adisp_mid_est
  i0 <- match(BURST.CONTRASTS.INFER$gene, BOOT.STAGE1$gene); calns <- DOM.ADJ.CAL.NONSIG[i0] %in% TRUE; shns <- DOM.SHIFT.NONSIG[BURST.CONTRASTS.INFER$gene]
  do.call(rbind, lapply(sort(unique(dec[ok])), function(k) { i <- dec %in% k
    data.frame(decile = k, log2_mu_H_from = min(x[i]), log2_mu_H_to = max(x[i]), genes = sum(i), median_shift = median(BURST.CONTRASTS.INFER$dom_shift[i], na.rm = TRUE),
               calibrators = sum(cal[i]), median_dom_calibrators = median(d[i & cal], na.rm = TRUE), median_adjusted_dom_calibrators = median(a[i & cal], na.rm = TRUE),
               calibrators_nonsig = sum(calns[i]), median_shift_nonsig = median(shns[i], na.rm = TRUE), row.names = NULL) }))
})
DOM.ADJ.SUMMARY <- do.call(rbind, lapply(.DOM.MODES, function(md) {
  d <- BURST.CONTRASTS.INFER[[paste0("disp_", md, "_est")]]; a <- BURST.CONTRASTS.INFER[[paste0("adisp_", md, "_est")]]
  data.frame(mode = md, genes = sum(is.finite(d)), median_d = median(d, na.rm = TRUE), median_adjusted_d = median(a, na.rm = TRUE),
             significant_unadjusted = sum(PR.INFER[[paste0("disp_", md, "_q")]] < 0.05, na.rm = TRUE),
             significant_adjusted = sum(PR.INFER[[paste0("adisp_", md, "_q")]] < 0.05, na.rm = TRUE), row.names = NULL)
}))
cat("Shared shift Xi by decile of log2 mu_H:\n"); print(DOM.SHIFT.DECILES, digits = 3, row.names = FALSE)
cat("Log2 dispersion contrasts of the hybrid with the parents before and after the shared shift:\n"); print(DOM.ADJ.SUMMARY, digits = 3, row.names = FALSE)
write.csv(DOM.SHIFT.DECILES, file.path(TABLE.DIR, "shared_shift_deciles.csv"), row.names = FALSE)
write.csv(DOM.ADJ.SUMMARY, file.path(TABLE.DIR, "dominance_dispersion_adjustment.csv"), row.names = FALSE)

## Status of every gene for every quantity and mode, in one long table, so each analysis reports the genes it could use and how far each got:
## eligible (defined from the fits), run (went through the jobs), est_ok, ci_ok (a bootstrap interval exists), test_ok (a sign-test p-value exists) and sig
## (BH q < 0.05); the moment-estimator quantities (w*) are never tested, and the shifted quantities (a*) exist only in the modes the shift moves. ANALYSIS.COUNTS tallies them per quantity and mode. Nothing here removes a gene; an analysis selects on the flags it needs.
ANALYSIS.QUANTITIES <- names(.QUANTITY.GATE)
ANALYSIS.STATUS <- do.call(rbind, Map(analysis_status_rows, rep(ANALYSIS.QUANTITIES, each = length(.OUT_MODES)), rep(.OUT_MODES, times = length(ANALYSIS.QUANTITIES)),
                                      MoreArgs = list(tab = GENE.TABLE, burst = BURST.CONTRASTS.INFER, pr = PR.INFER)))
ANALYSIS.COUNTS <- aggregate(cbind(eligible, run, est_ok, ci_ok, test_ok, sig) ~ quantity + mode, data = ANALYSIS.STATUS, FUN = sum)
ANALYSIS.COUNTS$eligible_and_run <- aggregate(eligible & run ~ quantity + mode, data = ANALYSIS.STATUS, FUN = sum)[[3]]
ANALYSIS.COUNTS <- ANALYSIS.COUNTS[order(match(ANALYSIS.COUNTS$quantity, ANALYSIS.QUANTITIES), match(ANALYSIS.COUNTS$mode, .OUT_MODES)), ]
print(ANALYSIS.COUNTS, row.names = FALSE)
write.csv(ANALYSIS.COUNTS, file.path(TABLE.DIR, "analysis_status_counts.csv"), row.names = FALSE)

## Which genes the later sections use. The effect tables (BURST.CONTRASTS, PR and the bootstrap tables) hold the whole inference set,
## and every classification is made per comparison: a gene is classified for a quantity only when the two primary contrasts of its scheme have a p-value
## (classify_two_test(): cis and trans; the shifted H - Pe and H - Pc; the shifted He - Pe and Hc - Pc), and its class is NA otherwise. A quantity a gene's datasets cannot support is NA
## in the tables, and the plots and counts below drop such genes quantity by quantity. The objects that are indexed by position against GENES
## (the fits, the count matrices, the ploidy shifts) stay on GENES, the genes with informative means and phi > 0 in all 18 contrast datasets, which the sections that
## need every dataset (co-expression, intrinsic and extrinsic noise) use. The BH q-values come from the full inference set.
CONTRAST.MATS  <- lapply(CONTRAST.MATS.INFER, function(m) m[GENES, , drop = FALSE])
CONTRAST.FITS  <- lapply(CONTRAST.FITS.INFER, function(f) f[GENES, , drop = FALSE])
PLOIDY.SHIFT   <- PLOIDY.SHIFT.INFER[GENES]
PLOIDY.SHIFT.RAW <- PLOIDY.SHIFT.RAW.INFER[GENES]
BOOT.CONTRASTS.REPS <- lapply(BOOT.CONTRASTS.REPS.INFER, function(d) { d <- d[match(GENES.INFER, d$gene), ]; rownames(d) <- NULL; d })
BOOT.CONTRASTS <- BOOT.CONTRASTS.REPS[[1]]
BURST.CONTRASTS <- BURST.CONTRASTS.INFER[match(GENES.INFER, BURST.CONTRASTS.INFER$gene), ]; rownames(BURST.CONTRASTS) <- NULL
PR             <- PR.INFER[match(GENES.INFER, PR.INFER$gene), ]; rownames(PR) <- NULL
stopifnot(identical(BURST.CONTRASTS$gene, GENES.INFER), identical(PR$gene, GENES.INFER), all(GENES %in% GENES.INFER))
local({
  modes <- c("cis", "trans", "total")
  B <- 2000
  ## Gene-resampling bootstrap CI for statistics of eiv_components(). The CI is NA when more than half
  ## of the draws are non-finite.
  do.call(rbind, lapply(modes, eiv_mode_ci_row, contrasts = BURST.CONTRASTS, B = B))
})

# Diagnostic panel, before classification exists: top row cis vs trans
# (mean, dispersion, burst size), middle row mean vs dispersion
# (total, cis, trans), bottom row burst kinetics (total, cis,
# trans)
fig_pdf("extra/contrasts_panels.pdf", 13, 13, useDingbats = TRUE)
par(mfrow = c(3, 3), mar = c(4, 4, 3, 1))
for (panel in list(c("cis_trans", "mean"), c("cis_trans", "disp"), c("cis_trans", "bsize"),
                   c("mean_disp", "total"), c("mean_disp", "cis"), c("mean_disp", "trans"),
                   c("burst_kinetics", "total"), c("burst_kinetics", "cis"), c("burst_kinetics", "trans")))
  plot_contrast_scatter(BURST.CONTRASTS, panel[1], panel[2])
dev.off()

## 2.4 Bootstrap adequacy check
# Compares per-gene bootstrap SEs between replicates 1 and 2 loaded in 2.3
BURST.CONTRASTS2 <- BOOT.CONTRASTS.REPS[[2]]

fig_pdf("extra/S_gene_seed_compare.pdf", 6, 9)
par(mfrow = c(3, 2))
SEED.CHECK <- setNames(lapply(c("total", "cis", "trans"), function(m) list(mean = gene_seed_compare(BURST.CONTRASTS, BURST.CONTRASTS2, "mean", m), disp = gene_seed_compare(BURST.CONTRASTS, BURST.CONTRASTS2, "disp", m))), c("total", "cis", "trans"))
dev.off()

# Expect correlation 0.9+ and a tight SE ratio 
do.call(rbind, lapply(names(SEED.CHECK), seed_check_rows, checks = SEED.CHECK, count_label = "n_genes"))

## 2.5 State-conditioned sensitivity
# The parents were grown in one tube and the hybrid in another, so every contrast between parents and hybrid (trans, mid, par) also carries any difference
# between the two cultures, which the design cannot separate from the genotype (Methods Appendix E: State-conditioned estimates). One such difference is measured
# in the cells: a program of glucose derepression and stress response (the 20 marker genes below, chosen in analysis/checks/state_groups.R before any noise
# result) that a few percent of parental cells and almost no hybrid cells enter, and that inflates dispersion contrasts when it is rare and unevenly sampled
# (check M3). Every contrast of every quantity is refitted here with the program's cell-level score in the NB mean, on the bootstrap draws of the reported
# replicate, together with the unconditioned fit, so each gene gets a conditioned estimate with its interval and the paired change that conditioning makes.
# The unconditioned estimates and their tests stay the main analysis. A significant call is flagged (stateflag_<quantity>_<mode> in BURST.CONTRASTS) when its
# conditioned 95% interval contains zero and its change under conditioning excludes zero: the program carries it. For trans, mid and par that marks an effect
# confounded with the culture; for total and cis, where both groups share a culture, an effect of the program itself. The figures draw flagged genes as open
# triangles (STATE.PCH).
STATE.PROGRAM <- c(YER065C = "ICL1", YNL117W = "MLS1", YCR005C = "CIT2", YOL126C = "MDH2", YAL054C = "ACS1", YKR009C = "FOX2", YMR303C = "ADH2",
                   YLR174W = "IDP2", YKL217W = "JEN1", YOR374W = "ALD4",                                    # glucose derepression
                   YFL014W = "HSP12", YBR072W = "HSP26", YDR171W = "HSP42", YLL026W = "HSP104", YGR088W = "CTT1", YBR126C = "TPS1", YDR074W = "TPS2",
                   YLR258W = "GSY2", YOL151W = "GRE2", YER103W = "SSA4")                                    # induced stress response
STATE.MEMBERS <- intersect(names(STATE.PROGRAM), rownames(MIX.SC))
stopifnot("the program needs at least 10 of its marker genes in the data" = length(STATE.MEMBERS) >= 10, identical(rownames(HYB.SC), rownames(MIX.SC)))
STATE.FLAG.SIG <- 0.05      # BH q-value of the unconditioned call that a flag reads
N.COND.ARRAY   <- 4         # gene blocks of gene_cond.R, one array task each; gene_cond.sub runs --array=1-4

## The program score's inputs per tube: each cell's summed count of the marker genes (both alleles in a hybrid cell) and its depth factor, named by barcode.
## state_scores() builds each gene's score from them, leaving the gene's own count out when it is a marker.
STATE.COND <- list(cells = list(Pc = list(total = colSums(MIX.SC[STATE.MEMBERS, , drop = FALSE]), lib = EXPO.MIX.SC),
                                Pe = list(total = colSums(MIX.SE[STATE.MEMBERS, , drop = FALSE]), lib = EXPO.MIX.SE),
                                H  = list(total = colSums(HYB.SC[STATE.MEMBERS, , drop = FALSE]) + colSums(HYB.SE[STATE.MEMBERS, , drop = FALSE]), lib = EXPO.HYB)),
                   members = STATE.MEMBERS, pseudo = 0.5)
STATE.SCORE.SUMMARY <- local({
  out <- list()
  for (tb in names(STATE.COND$cells)) {
    sc <- log2(STATE.COND$cells[[tb]]$total + STATE.COND$pseudo) - log2(STATE.COND$cells[[tb]]$lib); sc <- sc - median(sc)
    out[[tb]] <- data.frame(tube = tb, cells = length(sc), mean_count = mean(STATE.COND$cells[[tb]]$total), q90 = unname(quantile(sc, 0.9)),
                            q99 = unname(quantile(sc, 0.99)), max = max(sc), row.names = NULL)
  }
  do.call(rbind, out)
})
cat("Program score per tube (log2, centred at the tube median):\n"); print(STATE.SCORE.SUMMARY, digits = 3, row.names = FALSE)

## ---- Cluster round trip: Rscript gene_cond.R (job array over gene blocks) ----
## gene_cond.R reads gene_cond_inputs.rda and writes gene_cond_output_<k>of<K>.rda (COND.CONTRASTS for gene block k, and COND.KEY). It uses the draws of
## the first bootstrap stage (DRAWS.STAGE1, seed replicate 1), so its unconditioned estimates are those of BURST.CONTRASTS and the paired changes compare the two fits on the same
## cells. COND.KEY fingerprints the inputs.
COND.KEY <- list(genes = GENES.INFER, n_draws = length(DRAWS.STAGE1), members = STATE.MEMBERS, totals = vapply(STATE.COND$cells, function(x) sum(x$total), numeric(1)),
                 blocks = N.COND.ARRAY, shift = DOM.SHIFT)
JOB.INPUTS <- list2env(list(CONTRAST.MATS = CONTRAST.MATS.INFER, CONTRAST.EXPOS = CONTRAST.EXPOS, GENES = GENES.INFER, DRAWS = DRAWS.STAGE1, CONTRAST.ETAS = CONTRAST.ETAS,
                            GATES = GATES, STATE.COND = STATE.COND, COND.KEY = COND.KEY, N.COND.ARRAY = N.COND.ARRAY, DOM.SHIFT = DOM.SHIFT))
save(list = ls(JOB.INPUTS), envir = JOB.INPUTS, file = file.path(INPUT.DIR, "gene_cond_inputs.rda"))
COND.CONTRASTS <- local({
  out <- list()
  for (k in seq_len(N.COND.ARRAY)) {
    file <- sprintf("gene_cond_output_%dof%d.rda", k, N.COND.ARRAY); env <- new.env()
    load_cluster_output(file.path(OUTPUT.DIR, file), "gene_cond.R", envir = env)
    check_cluster_key(env$COND.KEY, COND.KEY, file, "gene_cond.R")
    out[[k]] <- env$COND.CONTRASTS
  }
  do.call(rbind, out)
})
stopifnot(identical(sort(COND.CONTRASTS$gene), sort(GENES.INFER)))
COND.CONTRASTS <- COND.CONTRASTS[match(BURST.CONTRASTS$gene, COND.CONTRASTS$gene), ]; rownames(COND.CONTRASTS) <- NULL
## ---- end cluster round trip ----

## The unconditioned estimates of gene_cond.R are those of the reported bootstrap: same estimator, same cells.
local({
  dev <- max(abs((COND.CONTRASTS$cdisp_trans_est + COND.CONTRASTS$ddisp_trans_est) - BURST.CONTRASTS$disp_trans_est), na.rm = TRUE)
  cat(sprintf("Largest difference between gene_cond.R's unconditioned trans dispersion and BURST.CONTRASTS: %.2e\n", dev))
  stopifnot(dev < 1e-6)
})

## Flags. For every tested quantity (the log2 mean, the log2 and raw dispersion, the raw burst frequency, the log2 and raw burst size and kinetic balance) and
## mode: a significant unconditioned call (BH q below STATE.FLAG.SIG) whose conditioned 95% bootstrap interval contains zero and whose paired change excludes zero.
## The shifted contrasts (a<quantity>, the modes the shared shift moves) are flagged from their own conditioned fits, which carry the same fixed shift.
STATE.FLAG.QUANTITIES <- c("mean", "disp", "rdisp", "rtheta", "bsize", "rbsize", "kbal", "rkbal", paste0("a", names(.SHIFT.QUANTITIES)))
BURST.CONTRASTS <- local({
  bc <- BURST.CONTRASTS
  for (q in STATE.FLAG.QUANTITIES) for (md in .OUT_MODES) {
    if (!paste0(q, "_", md, "_q") %in% names(PR)) next      # a shifted quantity in a mode the shift leaves unchanged
    sig   <- PR[[paste0(q, "_", md, "_q")]] < STATE.FLAG.SIG
    cover <- COND.CONTRASTS[[paste0("c", q, "_", md, "_lo")]] <= 0 & COND.CONTRASTS[[paste0("c", q, "_", md, "_hi")]] >= 0
    moved <- COND.CONTRASTS[[paste0("d", q, "_", md, "_lo")]] > 0 | COND.CONTRASTS[[paste0("d", q, "_", md, "_hi")]] < 0
    bc[[paste0("stateflag_", q, "_", md)]] <- (sig & cover & moved) %in% TRUE
  }
  bc
})
## Per quantity and mode: the significant calls, the flagged ones, those whose conditioned interval still excludes zero, and the median change among the calls.
## The flagged calls, one row per gene, quantity and mode, with both estimates and the change (STATE.FLAGGED).
STATE.FLAG.TABLES <- local({
  STATE.FLAG.SUMMARY <- list(); STATE.FLAGGED <- list()
  for (q in STATE.FLAG.QUANTITIES) for (md in .OUT_MODES) {
    if (!paste0(q, "_", md, "_q") %in% names(PR)) next
    sig <- (PR[[paste0(q, "_", md, "_q")]] < STATE.FLAG.SIG) %in% TRUE
    lo <- COND.CONTRASTS[[paste0("c", q, "_", md, "_lo")]]; hi <- COND.CONTRASTS[[paste0("c", q, "_", md, "_hi")]]
    fl <- BURST.CONTRASTS[[paste0("stateflag_", q, "_", md)]]
    STATE.FLAG.SUMMARY[[paste(q, md)]] <- data.frame(quantity = q, mode = md, reading = if (md %in% c("total", "cis")) "program effect" else "culture-confounded",
                                                     significant = sum(sig), flagged = sum(fl), survive_conditioning = sum(sig & ((lo > 0 | hi < 0) %in% TRUE)),
                                                     median_change_sig = median(COND.CONTRASTS[[paste0("d", q, "_", md, "_est")]][sig], na.rm = TRUE), row.names = NULL)
    i <- which(fl)
    if (length(i)) STATE.FLAGGED[[paste(q, md)]] <- data.frame(
      gene = BURST.CONTRASTS$gene[i], quantity = q, mode = md, estimate = BURST.CONTRASTS[[paste0(q, "_", md, "_est")]][i], q_value = PR[[paste0(q, "_", md, "_q")]][i],
      conditioned = COND.CONTRASTS[[paste0("c", q, "_", md, "_est")]][i], conditioned_lo = lo[i], conditioned_hi = hi[i],
      change = COND.CONTRASTS[[paste0("d", q, "_", md, "_est")]][i], change_lo = COND.CONTRASTS[[paste0("d", q, "_", md, "_lo")]][i],
      change_hi = COND.CONTRASTS[[paste0("d", q, "_", md, "_hi")]][i], marker = BURST.CONTRASTS$gene[i] %in% STATE.MEMBERS, row.names = NULL)
  }
  STATE.FLAG.SUMMARY <- do.call(rbind, STATE.FLAG.SUMMARY); rownames(STATE.FLAG.SUMMARY) <- NULL
  STATE.FLAGGED <- if (length(STATE.FLAGGED)) do.call(rbind, STATE.FLAGGED) else data.frame(gene = character(0)); rownames(STATE.FLAGGED) <- NULL
  list(summary = STATE.FLAG.SUMMARY, flagged = STATE.FLAGGED)
})
STATE.FLAG.SUMMARY <- STATE.FLAG.TABLES$summary; STATE.FLAGGED <- STATE.FLAG.TABLES$flagged
print(STATE.FLAG.SUMMARY, digits = 3, row.names = FALSE)
write.csv(COND.CONTRASTS,     file.path(TABLE.DIR, "state_conditioned_contrasts.csv"), row.names = FALSE)
write.csv(STATE.FLAG.SUMMARY, file.path(TABLE.DIR, "state_flag_summary.csv"),          row.names = FALSE)
write.csv(STATE.FLAGGED,      file.path(TABLE.DIR, "state_flagged_calls.csv"),         row.names = FALSE)

## Conditioned against unconditioned estimates of the noise contrasts, flagged calls as open triangles.
fig_pdf("extra/S_state_conditioned_disp.pdf", 16, 8)
par(mfrow = c(2, 4), mar = c(4.5, 4.5, 3, 1), pty = "s")
local(for (md in .OUT_MODES) {
  x <- BURST.CONTRASTS[[paste0("disp_", md, "_est")]]; y <- COND.CONTRASTS[[paste0("cdisp_", md, "_est")]]; fl <- BURST.CONTRASTS[[paste0("stateflag_disp_", md)]]
  ok <- is.finite(x) & is.finite(y); lim <- range(c(x[ok], y[ok]))
  plot(x[ok], y[ok], pch = ifelse(fl[ok], STATE.PCH[["flagged"]], STATE.PCH[["unflagged"]]), cex = 0.5, col = ifelse(fl[ok], COLOR.ACCENT, adjustcolor(COLOR.GREY[["dark"]], 0.4)),
       xlim = lim, ylim = lim, xlab = "dispersion contrast (log2)", ylab = "state-conditioned (log2)", main = sprintf("%s: %d flagged", md, sum(fl[ok])))
  abline(0, 1, lty = 3, col = COLOR.GREY[["mid"]]); abline(h = 0, v = 0, col = COLOR.GREY[["mid"]])
})
dev.off()

## 2.6 Check of the hybrid normalization
# Each hybrid allele is offset by its own library (L_Hc / D, L_He / D) and the summed hybrid by the whole library (L_H / D), so the mean rate of the summed fit is
# the library-weighted average of the two allele rates, mu_sum = s-bar_w mu_Hc + (1 - s-bar_w) mu_He with s-bar_w = sum(L_Hc) / sum(L_H) (Methods Appendix D).
# The table gives the largest |log2 difference| between the summed fit and that average over the analysed genes, which is zero to rounding, with the
# transcriptome share (Section 1.2).
WEIGHT.CHECK <- local({
  sw <- sum(EXPO.HYB.SC) / sum(EXPO.HYB)
  data.frame(max_abs_diff_log2 = max(abs(log2(CONTRAST.FITS$HYB.COMB[GENES, "MU"]) - log2(sw * CONTRAST.FITS$HYB.SC[GENES, "MU"] + (1 - sw) * CONTRAST.FITS$HYB.SE[GENES, "MU"])), na.rm = TRUE),
             s_bar_weighted = sw, s_bar = S.BAR, s_bar_ci_low = unname(quantile(SHARE.BOOT, 0.025)), s_bar_ci_high = unname(quantile(SHARE.BOOT, 0.975)), s_sd = sd(S.HAT),
             median_eta_Hc = median(SPLIT.ETA$Hc), median_eta_He = median(SPLIT.ETA$He))
})
cat("Summed hybrid mean against the library-weighted average of the allele means, with the transcriptome share\n")
print(WEIGHT.CHECK, digits = 3, row.names = FALSE)
stopifnot(WEIGHT.CHECK$max_abs_diff_log2 < 1e-8)
write.csv(WEIGHT.CHECK, file.path(TABLE.DIR, "hybrid_mean_weighting_check.csv"), row.names = FALSE)

# The ploidy shift assumes the two hybrid alleles share one dispersion. log2(phi_Hc / phi_He)
# per gene, from the full-hybrid allele fits, is read against its bootstrap SE from the internal pilot (the two alleles
# share their resampled cells, so the SE carries their covariance). If the alleles share a dispersion, about 5% of
# genes have |z| above 1.96 and the centre of the distribution sits at zero.
ALLELE.DISP <- local({
  ph_c <- CONTRAST.FITS$HYB.SC[GENES, "DISP"]; ph_e <- CONTRAST.FITS$HYB.SE[GENES, "DISP"]
  ok <- is.finite(ph_c) & is.finite(ph_e) & ph_c > 0 & ph_e > 0
  ratio <- setNames(log2(ph_c / ph_e), GENES)[ok]
  pil   <- PILOT.SE[match(names(ratio), PILOT.SE$gene), ]
  se    <- sqrt(pmax(pil$HYB.SC_logdisp_se^2 + pil$HYB.SE_logdisp_se^2 - 2 * pil$HYB_logdisp_cov, 0)) / log(2)
  z     <- ratio / se
  list(ratio = ratio, z = z, summary = data.frame(
    n_genes = length(ratio), median = median(ratio), q25 = unname(quantile(ratio, 0.25)), q75 = unname(quantile(ratio, 0.75)),
    q05 = unname(quantile(ratio, 0.05)), q95 = unname(quantile(ratio, 0.95)), share_beyond_1_log2 = mean(abs(ratio) > 1),
    median_se = median(se[is.finite(se)]), share_abs_z_above_1.96 = mean(abs(z[is.finite(z)]) > 1.96), row.names = NULL))
})
cat("log2(phi_Hc / phi_He) across genes (equal allele dispersions: median 0, share |z| > 1.96 near 0.05)\n")
print(ALLELE.DISP$summary, digits = 3, row.names = FALSE)
write.csv(ALLELE.DISP$summary, file.path(TABLE.DIR, "allele_dispersion_check.csv"), row.names = FALSE)

# Appendix D quantities, reported only: per gene the Hc share of the summed count (pi), the split-corrected extrinsic and intrinsic variances (sigma_v, sigma_q),
# the intrinsic share omega, the log2 and raw ploidy shifts (Lambda, Lambda_raw) and the dispersion of the summed counts phi_sum (fitted without a split
# correction). ROUTE.CHECK compares the per-genome hybrid dispersion that every dominance contrast uses (the geometric mean of the two split-corrected allele
# dispersions) with the route through the summed counts (log2 phi_sum + Lambda) on the matched set: their Spearman correlation and the median and spread of their
# log2 difference. PHI.MU.COR is the Spearman correlation of phi with the fitted mean across the genes with an informative mean and phi > 0 in each dataset.
APPENDIX.D <- data.frame(gene = rownames(PLOIDY.COMP), PLOIDY.COMP[, c("pi", "sigma_v", "sigma_q", "omega", "Lambda", "Lambda_raw")],
                         phi_sum = SPLIT.FITS$HYB.COMB[rownames(PLOIDY.COMP), "DISP"], row.names = NULL)
cat("Appendix D quantities (medians over genes with both allele means positive):\n")
print(round(sapply(APPENDIX.D[PLOIDY.COMP$good, -1], median, na.rm = TRUE), 5))
write.csv(APPENDIX.D, file.path(TABLE.DIR, "appendix_d_quantities.csv"), row.names = FALSE)
ROUTE.CHECK <- local({
  a <- 0.5 * (log2(SPLIT.FITS$HYB.SC[GENES, "DISP"]) + log2(SPLIT.FITS$HYB.SE[GENES, "DISP"]))
  b <- log2(SPLIT.FITS$HYB.COMB[GENES, "DISP"]) + PLOIDY.SHIFT[GENES]
  ok <- is.finite(a) & is.finite(b)
  data.frame(n_genes = sum(ok), spearman = cor(a[ok], b[ok], method = "spearman"), median_log2_diff = median(a[ok] - b[ok]), mad_log2_diff = mad(a[ok] - b[ok]))
})
cat("Per-genome hybrid dispersion: allele geometric mean against the summed counts plus the ploidy shift\n"); print(ROUTE.CHECK, digits = 3, row.names = FALSE)
PHI.MU.POS <- sapply(.CONTRAST.GROUPS, function(k) (GENE.TABLE[[paste0(k, ".info_ok")]] & GENE.TABLE[[paste0(k, ".disp")]] > 0) %in% TRUE)
PHI.MU.COR <- data.frame(dataset = .CONTRAST.GROUPS, spearman = vapply(.CONTRAST.GROUPS, function(k) { i <- PHI.MU.POS[, k]; cor(GENE.TABLE[[paste0(k, ".disp")]][i], GENE.TABLE[[paste0(k, ".mu")]][i], method = "spearman") }, numeric(1)),
                         genes = colSums(PHI.MU.POS), row.names = NULL)
cat("Spearman correlation of phi and mu across genes with an informative mean and phi > 0:\n"); print(PHI.MU.COR, digits = 3, row.names = FALSE)
write.csv(ROUTE.CHECK, file.path(TABLE.DIR, "route_check.csv"), row.names = FALSE)
write.csv(PHI.MU.COR, file.path(TABLE.DIR, "phi_mu_correlation.csv"), row.names = FALSE)
fig_pdf("extra/S_allele_dispersion_ratio.pdf", 10, 4.5)
par(mfrow = c(1, 2))
hist(pmax(pmin(ALLELE.DISP$ratio, 4), -4), breaks = seq(-4, 4, by = 0.1), col = COLOR.GREY[["light"]], border = "white", main = "",
     xlab = "log2(phi_Hc / phi_He)", ylab = "# of genes"); abline(v = 0, col = COLOR.ACCENT, lwd = 2)
hist(pmax(pmin(ALLELE.DISP$z[is.finite(ALLELE.DISP$z)], 6), -6), breaks = seq(-6, 6, by = 0.25), col = COLOR.GREY[["light"]], border = "white", main = "",
     xlab = "z = ratio / bootstrap SE", ylab = "# of genes"); abline(v = c(-1.96, 0, 1.96), col = COLOR.ACCENT, lty = c(2, 1, 2))
dev.off()

## 2.7 Dropout check
# UMI counts are usually taken to need no zero inflation beyond the NB. For a random subsample of the matched genes (DROPOUT.GENES per dataset, its own
# seeded stream), each full dataset is fitted by maximum likelihood with and without a dropout probability pi (nb_dropout_aic()). A positive dAIC favours
# the dropout term; the table gives the share of genes above 2 and 10 and the median pi. The subsample keeps the run to minutes (about 0.2 s per gene at 2800 cells).
DROPOUT.GENES <- 500; SEED.DROPOUT <- 7
DROPOUT.AIC <- local({
  g <- with_local_seed(SEED.DROPOUT, sample(GENES, min(DROPOUT.GENES, length(GENES))))
  rows <- list(); per_gene <- list()
  for (k in c("MIX.SC", "MIX.SE", "HYB.SC", "HYB.SE")) {
    r <- t(vapply(g, function(gn) nb_dropout_aic(CONTRAST.MATS[[k]][gn, ], CONTRAST.EXPOS[[k]]), numeric(4)))
    per_gene[[k]] <- data.frame(dataset = k, gene = g, r, row.names = NULL)
    rows[[k]] <- data.frame(dataset = k, genes = sum(is.finite(r[, "dAIC"])), share_dAIC_above_2 = mean(r[, "dAIC"] > 2, na.rm = TRUE),
                            share_dAIC_above_10 = mean(r[, "dAIC"] > 10, na.rm = TRUE), median_pi = median(r[, "pi"], na.rm = TRUE),
                            q90_pi = unname(quantile(r[, "pi"], 0.9, na.rm = TRUE)), row.names = NULL)
  }
  list(summary = do.call(rbind, rows), genes = do.call(rbind, per_gene))
})
cat("NB against zero-inflated NB by AIC (dAIC > 0 favours a dropout term):\n"); print(DROPOUT.AIC$summary, digits = 3, row.names = FALSE)
write.csv(DROPOUT.AIC$summary, file.path(TABLE.DIR, "dropout_aic.csv"), row.names = FALSE)

# Checkpoint: the fitted NB models, per-gene contrasts, and every Section 2
# object that later sections read.
save(GENES, GENES.INFER, GENE.TABLE, SPLIT.FITS.W, CONTRAST.FITS.INFER, PLOIDY.SHIFT.INFER, PLOIDY.SHIFT.RAW.INFER, ANALYSIS.STATUS, ANALYSIS.COUNTS, FIT.COUNTS, EXCLUDED.COUNTS, GENE.SET.SIZES, CONTRAST.ETAS, SPLIT.FIT.ETAS, PLOIDY.COMP, GATES, HYB.COMB, CONTRAST.FITS, CONTRAST.MATS, CONTRAST.EXPOS, SPLIT.FITS,
     BOOT.CONTRASTS, BURST.CONTRASTS, PR, PLOIDY.SHIFT, PLOIDY.SHIFT.RAW, N.BOOT,
     HYB.SC, HYB.SE, EXPO.MIX.SC, EXPO.MIX.SE, EXPO.HYB.SC, EXPO.HYB.SE, EXPO.HYB, S.HAT, S.BAR, SPLIT.ETA, SHARE.BOOT, SHARE.TABLE, SHARE.DISP, SPLIT.OFFSET,
     WEIGHT.CHECK, ALLELE.DISP,
     N.COEXPR, SEED.COEXPR,
     SPLIT.IDX.MEAN, SPLIT.IDX.DISP, SPLIT.IDX.KBAL, SPLIT.IDX.BSIZE, SPLIT.FRAC, PILOT.RESOLVED, PARTITION.REPORT, PILOT.LOGPHI.SE, APPENDIX.D, ROUTE.CHECK, PHI.MU.COR,
     STATE.PROGRAM, STATE.MEMBERS, STATE.COND, STATE.SCORE.SUMMARY, COND.CONTRASTS, STATE.FLAG.SUMMARY, STATE.FLAGGED, STATE.FLAG.SIG,
     PILOT.PRECISION, DROPOUT.AIC, DOM.ADJ.SUMMARY, DOM.ADJ.SIG, DOM.ADJ.CAL, DOM.SHIFT, DOM.SHIFT.COEF, DOM.ADJ.CAL.NONSIG, DOM.SHIFT.NONSIG, DOM.SHIFT.NONSIG.COEF, DOM.SHIFT.DECILES, BOOT.STAGE1,
     N.BOOT.STAGE, STAGE.EPS, STAGE.GENES, BOOT.STAGE.COUNTS, FIT.STATUS.COUNTS, CLASS.DELTA.PHI, CLASS.MARGIN, MDISP.TREND,
     file = ckpt_path(2))

console_start(3)
set.seed(SEED.SECTION + 3)
##############################################################################
## 3. REGULATORY AND DOMINANCE RESULTS                                      ##
##############################################################################
# Built on BURST.CONTRASTS (effects) and PR (sign-test p-values and BH q-values)

## 3.1 Classification: mean, dispersion, burst size, kinetic balance
# Methods: Classification. Each scheme classifies a gene from two primary contrasts tested for a difference by the sign test (BH over the genome, PR):
# regulation from cis and trans, inheritance from the per-genome hybrid against each parent (H - Pe and H - Pc), trans inheritance from each hybrid allele
# against its own parent (He - Pe and Hc - Pc), the hybrid contrasts after the shared shift. Equivalence tests against the margin of the quantity
# (CLASS.MARGIN) split the outcomes: a gene that differs in neither primary is No difference: conserved when both are equivalent to zero, and No difference
# otherwise; a gene that differs in one takes that contrast's group, with the sub-label "only" (or "dominant") when the other is equivalent to zero and the
# bare group otherwise; a gene that differs in both is split by X - Y (cis - trans, the total, or the trans contrast) when the two share a sign and by X + Y
# (the total, or 2 Delta_dom) when they oppose (classify_two_test()). Every split contrast X +- Y is tested against the margin of its quantity, so Delta_dom
# against half of it. Each split test is adjusted by BH over the genes of its branch. REG.VEC, DOM.VEC and TDOM.VEC
# hold the classes, with every split (REG.CLASS, DOM.CLASS, TDOM.CLASS, the order and colours of every figure); CLASS.TABLE$group keeps the group of the two
# primary tests. The descriptors, never tested, are each scheme's share and ratio: pct_cis and k_cis (regulation), pct_sc and k_dom (inheritance),
# pct_sc_trans and k_dom_trans (trans inheritance). CLASS.TABLE.UNSHIFTED holds the inheritance classes of the noise quantities before the shared shift, a
# supplement that shows how much of the over- and underdominance the shift decides.
# REG.VEC$kbal classifies kbal (= -mean - 2 disp, the log2 of theta / b), the rotated quantity that
# replaces a direct disp-vs-bsize comparison everywhere one would
# otherwise be tempted below: disp and bsize are not independent
# (bsize = mean + disp by construction), so classifying and comparing
# them side by side mostly re-tests the size of disp's own variance
# across genes, not biology. kbal and mean are the well-posed pair.
QUANTITIES <- .CLASS.QUANTITIES
CLASS.GRID <- expand.grid(quantity = QUANTITIES, scheme = names(.TWO.TEST.LABELS), stringsAsFactors = FALSE)
CLASS.TABLE <- do.call(rbind, Map(two_test_class, quantity = CLASS.GRID$quantity, scheme = CLASS.GRID$scheme, MoreArgs = list(BURST.CONTRASTS = BURST.CONTRASTS, PR = PR)))
CLASS.GRID.UNSHIFTED <- expand.grid(quantity = intersect(QUANTITIES, names(.SHIFT.QUANTITIES)), scheme = c("inheritance", "trans_inh"), stringsAsFactors = FALSE)
CLASS.TABLE.UNSHIFTED <- do.call(rbind, Map(two_test_class, quantity = CLASS.GRID.UNSHIFTED$quantity, scheme = CLASS.GRID.UNSHIFTED$scheme,
                                            MoreArgs = list(BURST.CONTRASTS = BURST.CONTRASTS, PR = PR, shifted = FALSE)))
REG.VEC <- lapply(setNames(QUANTITIES, QUANTITIES), function(q) CLASS.TABLE$class[CLASS.TABLE$quantity == q & CLASS.TABLE$scheme == "regulation"])
stopifnot(all(CLASS.TABLE$group[CLASS.TABLE$scheme == "regulation"] %in% c(REG.GROUP, "Ambiguous", NA)), all(CLASS.TABLE$group[CLASS.TABLE$scheme != "regulation"] %in% c(DOM.GROUP, "Ambiguous", NA)),
          all(CLASS.TABLE$class[CLASS.TABLE$scheme == "regulation"] %in% c(REG.CLASS, "Ambiguous", NA)), all(CLASS.TABLE$class[CLASS.TABLE$scheme == "inheritance"] %in% c(DOM.CLASS, "Ambiguous", NA)),
          all(CLASS.TABLE$class[CLASS.TABLE$scheme == "trans_inh"] %in% c(TDOM.CLASS, "Ambiguous", NA)))
# Counts of every class by quantity and scheme, with the group each class belongs to, and every gene's class with its descriptor.
CLASS.COUNTS <- local({
  t <- CLASS.TABLE[!is.na(CLASS.TABLE$class), ]
  ct <- aggregate(list(genes = rep(1L, nrow(t))), t[c("scheme", "quantity", "group", "class")], sum)
  ct[order(match(ct$scheme, names(.TWO.TEST.LABELS)), match(ct$quantity, QUANTITIES), match(ct$class, unique(c(REG.CLASS, DOM.CLASS, TDOM.CLASS, "Ambiguous")))), ]
})
cat("Classes by scheme and quantity:\n"); print(CLASS.COUNTS, row.names = FALSE)
write.csv(CLASS.COUNTS, file.path(TABLE.DIR, "class_counts.csv"), row.names = FALSE)
write.csv(CLASS.TABLE, file.path(TABLE.DIR, "gene_classes.csv"), row.names = FALSE)
# The inheritance classes before the shared shift (supplement): counts beside those after it show how many over- and underdominant calls the shift moves.
CLASS.COUNTS.UNSHIFTED <- with(CLASS.TABLE.UNSHIFTED, as.data.frame(table(scheme = scheme, quantity = quantity, class = factor(class, levels = c(DOM.CLASS, "Ambiguous"))),
                                                                    responseName = "genes"))
write.csv(CLASS.COUNTS.UNSHIFTED, file.path(TABLE.DIR, "class_counts_unshifted.csv"), row.names = FALSE)
write.csv(CLASS.TABLE.UNSHIFTED, file.path(TABLE.DIR, "gene_classes_unshifted.csv"), row.names = FALSE)
# Precision of the primary contrasts beside the class counts. A class with "only" or "dominant" needs the other primary shown equivalent to zero, so the less
# precise primary makes the other side's "only" class harder to reach (for cis and trans, the power asymmetry of the project context). For every scheme and
# quantity: the median SE of X and of Y and the share of genes precise enough to be shown equivalent (SE < margin / 1.645), overall and by decile of log2 mu_H.
CLASS.PRECISION <- do.call(rbind, Map(class_precision, quantity = CLASS.GRID$quantity, scheme = CLASS.GRID$scheme, delta = CLASS.MARGIN[CLASS.GRID$quantity],
                                      MoreArgs = list(BURST.CONTRASTS = BURST.CONTRASTS, expr = BURST.CONTRASTS$log2_mu_H)))
cat("Precision of the primary contrasts (all genes):\n"); print(CLASS.PRECISION[CLASS.PRECISION$decile == "all", ], digits = 3, row.names = FALSE)
write.csv(CLASS.PRECISION, file.path(TABLE.DIR, "class_precision.csv"), row.names = FALSE)
# Margin sensitivity: the classes rebuilt with the equivalence tests at 0.75 and 1.5 times each margin (.MARGIN.SENS), the counts at the three margins side by
# side. The primary sign tests do not depend on the margin, so only the splits within each group move.
CLASS.GRID.SENS <- merge(CLASS.GRID, data.frame(margin = names(.MARGIN.SENS)))
CLASS.TABLE.SENS <- do.call(rbind, Map(function(q, sc, m) cbind(margin = m, two_test_class(BURST.CONTRASTS, PR, q, sc, margin = m)),
                                       CLASS.GRID.SENS$quantity, CLASS.GRID.SENS$scheme, CLASS.GRID.SENS$margin))
CLASS.COUNTS.MARGIN <- local({
  t <- rbind(cbind(margin = "main", CLASS.TABLE[c("scheme", "quantity", "class")]), CLASS.TABLE.SENS[c("margin", "scheme", "quantity", "class")])
  t <- t[!is.na(t$class), ]
  ct <- aggregate(list(genes = rep(1L, nrow(t))), t[c("scheme", "quantity", "class", "margin")], sum)
  w <- reshape(ct, idvar = c("scheme", "quantity", "class"), timevar = "margin", direction = "wide")
  for (m in c("lo", "main", "hi")) { k <- paste0("genes.", m); w[[k]] <- if (k %in% names(w)) ifelse(is.na(w[[k]]), 0L, w[[k]]) else 0L }
  w <- w[c("scheme", "quantity", "class", "genes.lo", "genes.main", "genes.hi")]
  w[order(match(w$scheme, names(.TWO.TEST.LABELS)), match(w$quantity, QUANTITIES), match(w$class, unique(c(REG.CLASS, DOM.CLASS, "Ambiguous")))), ]
})
cat("Class counts at 0.75, 1 and 1.5 times the margin:\n"); print(CLASS.COUNTS.MARGIN, row.names = FALSE)
write.csv(CLASS.COUNTS.MARGIN, file.path(TABLE.DIR, "class_counts_margin.csv"), row.names = FALSE)
# Comparing quantities measured with different precision. log2 mu is estimated far more precisely than log2 phi, so at one true effect the mean is called more
# often and class counts overstate how much more often it diverges. For each quantity and contrast, an empirical Bayes deconvolution estimates the
# distribution of the true effects from the estimates and their bootstrap SEs (eb_effect_share(), the adaptive shrinkage prior of Stephens 2016), so every gene
# counts at its own precision: the share of genes whose true effect exceeds the quantity's own margin and the common margin log2(1.15), and the SD of the true
# effects, with gene-bootstrap intervals. These, not the class counts, compare the mean with the noise quantities.
EFFECT.GRID <- expand.grid(quantity = QUANTITIES, mode = c("total", "cis", "trans", "mid"), stringsAsFactors = FALSE)
EFFECT.SIZES <- do.call(rbind, Map(effect_share_row, EFFECT.GRID$quantity, EFFECT.GRID$mode,
                                   MoreArgs = list(bc = BURST.CONTRASTS, margin = CLASS.MARGIN, B = 100, seed = SEED.SECTION + 33)))
cat("True effects by quantity and contrast (empirical Bayes):\n"); print(EFFECT.SIZES, digits = 3, row.names = FALSE)
write.csv(EFFECT.SIZES, file.path(TABLE.DIR, "effect_sizes_by_quantity.csv"), row.names = FALSE)

## Figure S: the class counts of every scheme and quantity, kinetic balance and trans inheritance included
fig_pdf("extended/S_class_counts.pdf", 4 * length(QUANTITIES), 15)
par(mfrow = c(3, length(QUANTITIES)), mar = c(13, 4.5, 2, 1))
for (sc in names(.TWO.TEST.LABELS)) for (q in QUANTITIES) {
  lv <- switch(sc, regulation = COLOR.LIST.1, inheritance = COLOR.LIST.2, trans_inh = COLOR.LIST.2T)
  class_count_barplot(CLASS.TABLE$class[CLASS.TABLE$quantity == q & CLASS.TABLE$scheme == sc], names(lv), lv, paste0(QUANTITY.LABEL[[q]], ": ", sc))
}
dev.off()

## Figure S: the inheritance and trans inheritance classes of the noise quantities before the shared shift, laid out as the shifted ones above
fig_pdf("extended/S_class_counts_unshifted.pdf", 12, 10)
par(mfrow = c(2, 3), mar = c(13, 4.5, 2, 1))
for (sc in c("inheritance", "trans_inh")) for (q in intersect(QUANTITIES, names(.SHIFT.QUANTITIES))) {
  lv <- switch(sc, inheritance = COLOR.LIST.2, trans_inh = COLOR.LIST.2T)
  class_count_barplot(CLASS.TABLE.UNSHIFTED$class[CLASS.TABLE.UNSHIFTED$quantity == q & CLASS.TABLE.UNSHIFTED$scheme == sc], names(lv), lv,
                      paste0(QUANTITY.LABEL[[q]], ": ", sc, ", before the shift"))
}
dev.off()

## Figure S: the share and the ratio of every gene within its class, one page per scheme (regulation, inheritance, trans inheritance), one row per quantity.
# The class fixes the quadrant of (X, Y), so within a class the share and the ratio carry the same information; together they show where genes sit inside
# each class (how much cis within Cis + trans, how far toward a parent between the parents). The ratio is drawn bounded, the smaller diagonal over the larger:
# k_cis where cis and trans add and 1/k_cis (net over gross change) where they oppose; d/a between the parents and a/d beyond both (class_descriptor_plot()).
fig_pdf("extended/S_class_descriptors.pdf", 16, 24)
par(mfrow = c(length(QUANTITIES), 2), mar = c(12, 4.5, 2.5, 1))
for (sc in names(.TWO.TEST.LABELS)) for (q in QUANTITIES) for (w in c("share", "ratio")) {
  lv <- switch(sc, regulation = COLOR.LIST.1, inheritance = COLOR.LIST.2, trans_inh = COLOR.LIST.2T)
  class_descriptor_plot(CLASS.TABLE, sc, q, w, names(lv), unname(lv), main = paste0(QUANTITY.LABEL[[q]], ": ", sc, ", ", w))
}
dev.off()

## Figure 1: cis vs trans scatter above class counts, mean/dispersion/
# burst size. Scatter row on top, class-count barplots below
fig_pdf("main/01_cis_trans.pdf", 13, 12)
par(mfrow = c(2, 3), mar = c(5, 4.5, 2, 1))
plot_cis_trans_class(BURST.CONTRASTS, PR, "mean")
plot_cis_trans_class(BURST.CONTRASTS, PR, "disp")
plot_cis_trans_class(BURST.CONTRASTS, PR, "bsize")
par(mar = c(13, 4.5, 2, 1))
for (q in c("mean", "disp", "bsize")) class_count_barplot(REG.VEC[[q]], REG.CLASS, COLOR.LIST.1, QUANTITY.LABEL[[q]])
dev.off()

# BH FDR level for the class-overlap heatmaps below
OVERLAP.FDR <- 0.01

## Figure 2: regulatory class overlap heatmaps, all pairings.
# Cell text = fold enrichment (obs/exp); * = BH-corrected q < OVERLAP.FDR
# (0.01), adjusted across the cells of each heatmap.
# Color ramp = log2(obs/exp), diverging through white at zero.
# The classes are tested at the two levels they are built at: the groups of the two primary tests (main figure) and every class with its split (supplement).
REG.GVEC <- lapply(setNames(QUANTITIES, QUANTITIES), function(q) CLASS.TABLE$group[CLASS.TABLE$quantity == q & CLASS.TABLE$scheme == "regulation"])
DOM.GVEC <- lapply(setNames(QUANTITIES, QUANTITIES), function(q) CLASS.TABLE$group[CLASS.TABLE$quantity == q & CLASS.TABLE$scheme == "inheritance"])
class_overlap_triptych("main/02_overlap_regulatory.pdf", REG.GVEC, REG.GROUP, width = 15, height = 5.5, mar = c(8, 8, 1, 1))
class_overlap_triptych("extended/S_02_overlap_regulatory_classes.pdf", REG.VEC, REG.CLASS, width = 24, height = 8.5, mar = c(13, 13, 1, 1))

## 3.2 Significance histograms for total, cis, and trans effects
fig_pdf("extra/S_reg_sig_hist.pdf", 12, 10)
par(mfrow = c(3, 3))
SIG.HIST.YMAX <- list(total = c(mean = 300, disp = 600, bsize = 300), cis = c(mean = 400, disp = 600, bsize = 400), trans = c(mean = 400, disp = 400, bsize = 400))
for (md in c("total", "cis", "trans"))
  for (q in c("mean", "disp", "bsize")) sig_hist_panel(BURST.CONTRASTS, PR, md, q, SIG.HIST.YMAX[[md]][[q]])
dev.off()

## 3.3 Inheritance and trans inheritance: mean, dispersion, burst size, kinetic balance
# Methods: Classification. DOM.VEC holds the inheritance classes (the per-genome hybrid against each parent, H - Pe and H - Pc, after the shared shift for the
# noise quantities) and TDOM.VEC the trans inheritance classes (each hybrid allele against its own parent, He - Pe and Hc - Pc), both from CLASS.TABLE (3.1).
# The equivalence splits separate Sc or Se dominance from a move toward a parent with the other comparison unresolved, additive from partial dominance (by
# Delta_dom) and over- and underdominance with alike or different parents (by the total, or for trans inheritance by the trans contrast). The degrees of
# dominance k = 2 Delta_dom / total and k_trans = 2 Delta_dom / trans are descriptors and enter no class.
DOM.VEC  <- lapply(setNames(QUANTITIES, QUANTITIES), function(q) CLASS.TABLE$class[CLASS.TABLE$quantity == q & CLASS.TABLE$scheme == "inheritance"])
TDOM.VEC <- lapply(setNames(QUANTITIES, QUANTITIES), function(q) CLASS.TABLE$class[CLASS.TABLE$quantity == q & CLASS.TABLE$scheme == "trans_inh"])

# Genes classified for each quantity. A class is NA when a primary contrast has no p-value, so the counts below show how many genes each classification covers;
# they differ by quantity because eligibility does (the log2 and kappa quantities need phi > 0 where the mean does not).
CLASSIFIED.COUNTS <- data.frame(quantity = QUANTITIES,
                                reg_classified = vapply(REG.VEC, function(v) sum(!is.na(v)), integer(1)), reg_unclassified = vapply(REG.VEC, function(v) sum(is.na(v)), integer(1)),
                                dom_classified = vapply(DOM.VEC, function(v) sum(!is.na(v)), integer(1)), dom_unclassified = vapply(DOM.VEC, function(v) sum(is.na(v)), integer(1)),
                                trans_dom_classified = vapply(TDOM.VEC, function(v) sum(!is.na(v)), integer(1)), row.names = NULL)
cat("Genes classified per quantity (regulatory and inheritance):\n"); print(CLASSIFIED.COUNTS, row.names = FALSE)
write.csv(CLASSIFIED.COUNTS, file.path(TABLE.DIR, "classified_gene_counts.csv"), row.names = FALSE)
CLASS.VEC <- list(REG = REG.VEC, DOM = DOM.VEC)
TDOM.TABLE <- sapply(TDOM.VEC, function(v) table(factor(v, levels = c(TDOM.CLASS, "Ambiguous"))))
cat("Trans inheritance classes per quantity:\n"); print(TDOM.TABLE)
write.csv(TDOM.TABLE, file.path(TABLE.DIR, "trans_dominance_classes.csv"))

# The ploidy shift of the summed counts (Methods Appendix D) is reported only: the dominance calls compare the per-genome hybrid with the parents. PLOIDY.CHECK gives
# its median and that of the par dispersion contrasts.
PLOIDY.CHECK <- data.frame(
  median_shift = median(PLOIDY.SHIFT, na.rm = TRUE), median_shift_raw = median(PLOIDY.SHIFT.RAW, na.rm = TRUE),
  par_sc = median(BURST.CONTRASTS$disp_par_sc_est, na.rm = TRUE), par_se = median(BURST.CONTRASTS$disp_par_se_est, na.rm = TRUE),
  par_sc_shifted = median(BURST.CONTRASTS$adisp_par_sc_est, na.rm = TRUE), par_se_shifted = median(BURST.CONTRASTS$adisp_par_se_est, na.rm = TRUE))
PLOIDY.CHECK

## 3.4 Mean against dispersion and burst size, parents and hybrids
# Burst size is the composite of the two (bsize = mean + disp in log2
# space)
# The mean axis of par shares the parental scale, so the three views compare
# directly.
fig_pdf("extra/S_mean_vs_disp_bsize_all_modes.pdf", 13, 18)
par(mfrow = c(3, 2), mar = c(4.5, 4.5, 2, 1))
plot_mean_disp_class(BURST.CONTRASTS, PR, "total",   reg_class = REG.VEC$mean, dom_class = DOM.VEC$mean, y_quantity = "disp", main = "mean vs dispersion: parents")
plot_mean_disp_class(BURST.CONTRASTS, PR, "total",   reg_class = REG.VEC$mean, dom_class = DOM.VEC$mean, y_quantity = "bsize", main = "mean vs burst size: parents")
plot_mean_disp_class(BURST.CONTRASTS, PR, "par_sc", reg_class = REG.VEC$mean, dom_class = DOM.VEC$mean, y_quantity = "disp", main = "mean vs dispersion: hybrid vs Sc")
plot_mean_disp_class(BURST.CONTRASTS, PR, "par_sc", reg_class = REG.VEC$mean, dom_class = DOM.VEC$mean, y_quantity = "bsize", main = "mean vs burst size: hybrid vs Sc")
plot_mean_disp_class(BURST.CONTRASTS, PR, "par_se", reg_class = REG.VEC$mean, dom_class = DOM.VEC$mean, y_quantity = "disp", main = "mean vs dispersion: hybrid vs Se")
plot_mean_disp_class(BURST.CONTRASTS, PR, "par_se", reg_class = REG.VEC$mean, dom_class = DOM.VEC$mean, y_quantity = "bsize", main = "mean vs burst size: hybrid vs Se")
dev.off()

## Figure 3, supplement: mean against dispersion and burst size,
# per-class slopes for the parental (total) contrast. Points neutral
# gray. Solid lines mark regulatory classes, dashed lines mark dominance. 
fig_pdf(file.path("extended", "S_03_mean_vs_disp_bsize.pdf"), 13, 6)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 2, 1))
plot_mean_disp_class(BURST.CONTRASTS, PR, "total", reg_class = REG.VEC$mean, dom_class = DOM.VEC$mean, y_quantity = "disp")
plot_mean_disp_class(BURST.CONTRASTS, PR, "total", reg_class = REG.VEC$mean, dom_class = DOM.VEC$mean, y_quantity = "bsize")
dev.off()

## Figure 5: dominance scatter above class counts, mean/dispersion/burst size. 
fig_pdf("main/05_dominance.pdf", 13, 12)
par(mfrow = c(2, 3), mar = c(5, 4.5, 2, 1))
plot_dom_class(BURST.CONTRASTS, PR, "mean",  frame = "parent")
plot_dom_class(BURST.CONTRASTS, PR, "disp", frame = "parent")
plot_dom_class(BURST.CONTRASTS, PR, "bsize", frame = "parent")
par(mar = c(13, 4.5, 2, 1))
for (q in c("mean", "disp", "bsize")) class_count_barplot(DOM.VEC[[q]], DOM.CLASS, COLOR.LIST.2, QUANTITY.LABEL[[q]])
dev.off()

## Figure 6: dominance class overlap heatmaps, all three pairings.
class_overlap_triptych("main/06_overlap_dominance.pdf", DOM.GVEC, DOM.GROUP, width = 16, height = 6, mar = c(9, 9, 1, 1))
class_overlap_triptych("extended/S_06_overlap_dominance_classes.pdf", DOM.VEC, DOM.CLASS, width = 26, height = 9, mar = c(14, 14, 1, 1))

## Figure 4: rotated burst kinetics. Left, net mean change (x) against kinetic balance (y = -mean - 2 disp)
## with SE bars, read from the mean_ and kbal_ columns add_burst_contrasts() stores. The rotation
## separates the two burst kinetics: movement along x is a change in total mean, movement along y is a
## shift between frequency and size. A gene is significant when its kinetic balance has sign-test
## q < sig (PR$kbal_<mode>_q, Benjamini-Hochberg across genes, the q used for every gene call in the pipeline);
## significant points are drawn black over grey n.s. points. KS keeps gene, y, sy, q and direction
## (sig_pos, sig_neg or ns) for the companion barplot at right.
fig_pdf("main/04_burst_kinetics.pdf", 9, 5)
par(mfrow = c(1, 2), mar = c(5, 4.5, 2, 1))
KS <- local({
  mode <- "total"
  sig <- 0.05
  main <- NULL
  bar_col <- adjustcolor(COLOR.GREY[["dark"]], 0.25)
  sig_col <- "black"
  ns_col <- COLOR.GREY[["mid"]]
  x <- BURST.CONTRASTS[[paste0("mean_", mode, "_est")]]; sx <- BURST.CONTRASTS[[paste0("mean_", mode, "_se")]]
  y <- BURST.CONTRASTS[[paste0("kbal_", mode, "_est")]]; sy <- BURST.CONTRASTS[[paste0("kbal_", mode, "_se")]]
  q <- PR[[paste0("kbal_", mode, "_q")]]    # PR rows follow BURST.CONTRASTS$gene
  stopifnot(identical(PR$gene, BURST.CONTRASTS$gene), !is.null(q))
  ok <- is.finite(x) & is.finite(y) & is.finite(sx) & is.finite(sy)
  genes <- BURST.CONTRASTS$gene[ok]; x <- x[ok]; sx <- sx[ok]; y <- y[ok]; sy <- sy[ok]; q <- q[ok]
  dir <- ifelse(!is.finite(q) | q >= sig, "ns", ifelse(y > 0, "sig_pos", "sig_neg"))
  ks  <- data.frame(gene = genes, y = y, sy = sy, q = q, direction = dir, stringsAsFactors = FALSE)
  sig_idx <- dir != "ns"
  if (is.null(main)) main <- paste0("burst kinetics: ", mode)
  op <- par(pty = "s"); on.exit(par(op))
  plot(NA, xlim = c(-1, 1) * max(abs(c(x + sx, x - sx))), ylim = c(-1, 1) * max(abs(c(y + sy, y - sy))), xlab = "net mean change (log2)", ylab = "frequency - amplitude (kinetic balance)", main = main)
  abline(h = 0, v = 0, col = COLOR.GREY[["dark"]])
  segments(x - sx, y, x + sx, y, col = bar_col)        # bars first
  segments(x, y - sy, x, y + sy, col = bar_col)
  points(x[!sig_idx], y[!sig_idx], pch = 16, cex = 0.5, col = ns_col)  # ns below
  points(x[ sig_idx], y[ sig_idx], pch = 16, cex = 0.5, col = sig_col)  # sig on top
  legend("topleft", legend = c(paste0("sig (q<", sig, ")"), "n.s."), col = c(sig_col, ns_col), pch = 16, bty = "n", cex = 0.8)
  invisible(ks)
})   # returns the gene/y/sy/q/direction table
bp_counts <- table(factor(KS$direction, levels = c("sig_pos","sig_neg","ns")))
barplot(bp_counts,
        col    = c(sig_pos = "black", sig_neg = COLOR.GREY[["dark"]], ns = COLOR.GREY[["light"]]),
        names.arg = c("sig > 0", "sig < 0", "n.s."),
        ylab   = "# of genes", las = 1, border = NA)
dev.off()

## Figure 7 (supplement): ggplot2 violins of kinetic balance by regulatory class (left panel) and
## dominance class (right panel). Values range roughly -1 to 1 (log2 units).
KBAL <- BURST.CONTRASTS$kbal_total_est   # kinetic balance, total; add_burst_contrasts() already derives this
fig_pdf(file.path("extended", "S_07_violins.pdf"), 8, 4.5)
print(local({
  value <- KBAL
  reg_class <- REG.VEC$mean
  dom_class <- DOM.VEC$mean
  ylab <- "kinetic balance (burst frequency - amplitude)"
  stopifnot(requireNamespace("ggplot2", quietly=TRUE))
  df <- rbind(
    data.frame(value=value, class=factor(reg_class,levels=REG.CLASS), panel="Regulatory"),
    data.frame(value=value, class=factor(dom_class, levels=DOM.CLASS), panel="Dominance"))
  df <- df[is.finite(df$value) & !is.na(df$class), ]
  df$panel <- factor(df$panel, levels=c("Regulatory","Dominance"))
  cols <- c(COLOR.LIST.1, COLOR.LIST.2[setdiff(names(COLOR.LIST.2),names(COLOR.LIST.1))])
  ggplot2::ggplot(df, ggplot2::aes(class, value, fill=class)) +
    ggplot2::geom_hline(yintercept=0, colour=COLOR.GREY[["mid"]], linewidth=0.3) +
    ggplot2::geom_violin(scale="width", trim=TRUE, colour=COLOR.GREY[["dark"]], linewidth=0.3) +
    ggplot2::geom_boxplot(width=0.12, outlier.size=0.3, fill="white", colour=COLOR.GREY[["dark"]], linewidth=0.3) +
    ggplot2::facet_wrap(~panel, scales="free_x") +
    ggplot2::scale_fill_manual(values=cols) +
    ggplot2::labs(x=NULL, y=ylab) +
    ggplot2::theme_classic(base_size=11) +
    ggplot2::theme(axis.text.x=ggplot2::element_text(angle=35, hjust=1), legend.position="none", strip.background=ggplot2::element_blank())
}))
dev.off()

## 3.5 Class relationship heatmaps
# log2 observed/expected, BH-corrected significance. 
HEATMAP.PANELS <- data.frame(
  y_kind = c(rep("REG", 3), rep("DOM", 3), "REG", "REG", "REG"), y_q = c("mean", "mean", "mean", "mean", "mean", "mean", "mean", "disp", "kbal"),
  x_kind = c(rep("REG", 3), rep("DOM", 3), "DOM", "DOM", "DOM"), x_q = c("disp", "bsize", "kbal", "disp", "bsize", "kbal", "mean", "disp", "kbal"))
class_heatmap_grid("extra/S_class_heatmaps.pdf", HEATMAP.PANELS, CLASS.VEC, OVERLAP.FDR, width = 13, height = 13, mfrow = c(3, 3))

## 3.6 Gene-identity overlap
# class_identity_overlap() computes Cohen's kappa (chance-corrected
# agreement between two class vectors across the whole table), a
# permutation null on kappa, and a per-class Jaccard overlap on gene
# membership. The comparison runs at the two levels the classes are built at: the groups of the two primary tests, and within each group its classes
# (class_overlap_within(), REG.OVERLAP.WITHIN), so agreement on the sub-labels is read apart from agreement on the groups.
REG.OVERLAP.MEAN.DISP  <- class_identity_overlap(clean_reg(REG.GVEC$mean),  clean_reg(REG.GVEC$disp), levels = REG.GROUP, nperm = 2000)
REG.OVERLAP.MEAN.BSIZE  <- class_identity_overlap(clean_reg(REG.GVEC$mean),  clean_reg(REG.GVEC$bsize), levels = REG.GROUP, nperm = 2000)
REG.OVERLAP.DISP.BSIZE <- class_identity_overlap(clean_reg(REG.GVEC$disp), clean_reg(REG.GVEC$bsize), levels = REG.GROUP, nperm = 2000)
REG.OVERLAP.MEAN.KBAL   <- class_identity_overlap(clean_reg(REG.GVEC$mean),  clean_reg(REG.GVEC$kbal),  levels = REG.GROUP, nperm = 2000)
REG.OVERLAP.PAIRS <- list(c("mean", "disp"), c("mean", "bsize"), c("disp", "bsize"), c("mean", "kbal"))
REG.OVERLAP.WITHIN <- do.call(rbind, lapply(REG.OVERLAP.PAIRS, function(p) cbind(comparison = paste(p, collapse = " vs "),
                                                                                 class_overlap_within(REG.VEC[[p[1]]], REG.VEC[[p[2]]], levels = REG.CLASS))))
cat("Agreement of the regulatory classes within each group:\n"); print(REG.OVERLAP.WITHIN, digits = 3, row.names = FALSE)
write.csv(REG.OVERLAP.WITHIN, file.path(TABLE.DIR, "gene_identity_overlap_within_groups.csv"), row.names = FALSE)

# Structural disp-bsize correlation: for one mode, compares the observed disp-vs-bsize correlation with the
# one forced by bsize = mean + disp. Algebra gives Cov(disp, bsize) = Cov(disp, mean) + Var(disp).
# Setting Cov(disp, mean) = 0 yields the correlation expected with no biological coupling,
# rho_null = Var(disp) / sqrt(Var(disp) * Var(bsize)). Vm, Vs and Cms come from eiv_components(),
# so the attenuation-corrected observed correlation is compared with that null on the same scale.
# STRUCT.DISP.BSIZE is a flat list with the fixed fields listed in STRUCT.FIELDS below.
STRUCT.FIELDS <- c("n", "Vm", "Vf", "Vs_bsize", "rho_disp_bsize_observed", "rho_disp_bsize_null", "excess_over_null")
STRUCT.DISP.BSIZE      <- local({
  mode <- "total"
  e <- eiv_components(BURST.CONTRASTS, mode)
  Vm <- unname(e["Vm"]); Vf <- unname(e["Vs"]); Cmf <- unname(e["Cms"])   # Vs/Cms here are disp's, not bsize's
  Vs_bsize <- Vm + Vf + 2 * Cmf
  rho_obs  <- suppressWarnings((Cmf + Vf) / sqrt(Vf * Vs_bsize))
  rho_null <- suppressWarnings(Vf / sqrt(Vf * Vs_bsize))
  list(n = unname(e["n"]), Vm = Vm, Vf = Vf, Vs_bsize = Vs_bsize,
       rho_disp_bsize_observed = rho_obs, rho_disp_bsize_null = rho_null,
       excess_over_null = rho_obs - rho_null)
})
stopifnot("disp_bsize_structural() fields differ from STRUCT.FIELDS; update the function and the call sites together" =
          identical(names(STRUCT.DISP.BSIZE), STRUCT.FIELDS))

# Structural mean-kappa correlation, the same comparison for kinetic balance. kappa = -mean - 2 disp gives Cov(kappa, mean) = -Var(mean) - 2 Cov(mean, disp)
# and Var(kappa) = Var(mean) + 4 Var(disp) + 4 Cov(mean, disp). With Cov(mean, disp) = 0 the correlation forced by the definition alone is
# rho_null = -Var(mean) / sqrt(Var(mean) Var(kappa)); the attenuation-corrected observed correlation is read against it on the same scale (eiv_components()).
# The total contrast takes mean and dispersion from the same cells, so its kappa is the main kinetic balance contrast.
STRUCT.MEAN.KBAL <- local({
  e <- eiv_components(BURST.CONTRASTS, "total")
  Vm <- unname(e["Vm"]); Vf <- unname(e["Vs"]); Cmf <- unname(e["Cms"])
  Vk <- Vm + 4 * Vf + 4 * Cmf
  list(n = unname(e["n"]), Vm = Vm, Vf = Vf, Vk = Vk,
       rho_mean_kbal_observed = suppressWarnings((-Vm - 2 * Cmf) / sqrt(Vm * Vk)), rho_mean_kbal_null = suppressWarnings(-Vm / sqrt(Vm * Vk)),
       excess_over_null = suppressWarnings((-Vm - 2 * Cmf) / sqrt(Vm * Vk) + Vm / sqrt(Vm * Vk)))
})

## The same comparisons with a test, for total, cis and trans: each excess over its definitional null gets a gene-resampling 95% interval
## (struct_coupling_row()); an interval that excludes zero is coupling between the mean and the dispersion beyond what bsize = mean + disp and
## kbal = -mean - 2 disp force.
STRUCT.COUPLING <- do.call(rbind, lapply(c("total", "cis", "trans"), struct_coupling_row, contrasts = BURST.CONTRASTS, B = 2000, seed = SEED.SECTION + 31))
cat("Structural coupling against its definitional null, with gene-resampling 95% intervals of the excess:\n"); print(STRUCT.COUPLING, digits = 3, row.names = FALSE)
write.csv(STRUCT.COUPLING, file.path(TABLE.DIR, "structural_coupling_tests.csv"), row.names = FALSE)

REG.OVERLAP.SUMMARY <- rbind(
  summarize_class_overlap(REG.OVERLAP.MEAN.DISP,  label = "Mean vs dispersion"),
  summarize_class_overlap(REG.OVERLAP.MEAN.BSIZE,  label = "Mean vs burst size"),
  summarize_class_overlap(REG.OVERLAP.DISP.BSIZE, label = "Dispersion vs burst size (structural, see STRUCT.DISP.BSIZE)"),
  summarize_class_overlap(REG.OVERLAP.MEAN.KBAL,   label = "Mean vs frequency-size balance"))
print(REG.OVERLAP.SUMMARY)
cat(sprintf("Disp-vs-bsize correlation: observed (attenuation-corrected) rho = %.3f, expected from the mean/disp variance imbalance alone (Cov(mean,disp) = 0) rho = %.3f, excess over that null = %.3f\n",
  STRUCT.DISP.BSIZE[["rho_disp_bsize_observed"]], STRUCT.DISP.BSIZE[["rho_disp_bsize_null"]], STRUCT.DISP.BSIZE[["excess_over_null"]]))
cat(sprintf("Mean-vs-kappa correlation (total): observed (attenuation-corrected) rho = %.3f, expected from the definition alone (Cov(mean,disp) = 0) rho = %.3f, excess over that null = %.3f\n",
  STRUCT.MEAN.KBAL[["rho_mean_kbal_observed"]], STRUCT.MEAN.KBAL[["rho_mean_kbal_null"]], STRUCT.MEAN.KBAL[["excess_over_null"]]))
write.csv(REG.OVERLAP.SUMMARY, file.path(TABLE.DIR, "gene_identity_overlap_mean_disp_bsize.csv"), row.names = FALSE)

fig_pdf("extra/S_reg_overlap_kappa_null.pdf", 20, 5)
par(mfrow = c(1, 4))
for (ov in list(list(ov = REG.OVERLAP.MEAN.DISP,  lab = "mean vs dispersion"),
                list(ov = REG.OVERLAP.MEAN.BSIZE,  lab = "mean vs burst size"),
                list(ov = REG.OVERLAP.DISP.BSIZE, lab = "dispersion vs burst size (structural)"),
                list(ov = REG.OVERLAP.MEAN.KBAL,   lab = "mean vs frequency-size balance"))) {
  hist(ov$ov$kappa_null, breaks = 40, col = COLOR.GREY[["light"]], border = "white", main = paste0("Permutation null: ", ov$lab), xlab = "kappa (reshuffled labels)", xlim = range(c(ov$ov$kappa_null, ov$ov$kappa)))
  abline(v = ov$ov$kappa, col = COLOR.ACCENT, lwd = 2, lty = 2)
  legend("topright", bty = "n", cex = 0.8, legend = sprintf("observed kappa = %.3f (p = %.4f)", ov$ov$kappa, ov$ov$kappa_p))
}
dev.off()

# Checkpoint
save(REG.VEC, DOM.VEC, TDOM.VEC, CLASS.TABLE, CLASS.COUNTS, CLASS.TABLE.UNSHIFTED, CLASS.COUNTS.UNSHIFTED, REG.GVEC, DOM.GVEC, REG.OVERLAP.WITHIN,
     CLASS.PRECISION, CLASS.TABLE.SENS, CLASS.COUNTS.MARGIN, EFFECT.SIZES,
     REG.OVERLAP.MEAN.DISP, REG.OVERLAP.MEAN.BSIZE, REG.OVERLAP.DISP.BSIZE, REG.OVERLAP.MEAN.KBAL,
     STRUCT.DISP.BSIZE, STRUCT.MEAN.KBAL, STRUCT.COUPLING, REG.OVERLAP.SUMMARY,
     file = ckpt_path(3))

console_start(4)
set.seed(SEED.SECTION + 4)
##############################################################################
## 4. CO-EXPRESSION                                                         ##
##############################################################################
## 4.1 Gene set, residuals, and point-estimate correlation matrices
# RESID holds, for each gene and cell, the standardized residual from the
# fitted NB model: (observed count - fitted mean) / fitted SD. This is
# the part of a cell's count NOT explained by that gene's own average
# expression level. Correlating
# these residuals across genes measures co-fluctuation: whether cells
# that are unexpectedly high for gene A also tend to be unexpectedly
# high for gene B.
#
# Reliability (RHO.ALL) is, for each gene, the fraction of its total
# count variance that is real cell-to-cell expression variation rather
# than Poisson counting noise: rho = mu / (mu + k), from the fitted NB
# mean and dispersion. A gene with low rho is dominated by counting
# noise, so its residual mostly reflects that noise rather than true
# co-fluctuation, and correlating two such genes would be measuring
# noise against noise. CO.GENES keeps every gene reliable enough for
# that correlation to be meaningful: the union of the top CO.TOP genes by
# expression in each of the four groups (Pc, Pe, Hc, He), so neither species
# sets the list, plus any other gene with rho > 0.3 in every group (RHO.ALL is
# the minimum over the groups, since a pair is compared in every group).
CO.TOP <- 300
RHO.ALL <- gene_reliability(CONTRAST.FITS[c("MIX.SC", "MIX.SE", "HYB.SC", "HYB.SE")], GENES)
CO.GENES <- union(unlist(lapply(CONTRAST.FITS[c("MIX.SC", "MIX.SE", "HYB.SC", "HYB.SE")], function(f) GENES[order(f[GENES, "MU"], decreasing = TRUE)][seq_len(CO.TOP)])),
                  names(RHO.ALL)[RHO.ALL > 0.3])
length(CO.GENES)

# Pearson residuals (Methods: Co-expression), each from its offset NB fit: the parents with their library offsets and each hybrid allele with its own library
# offset and its split-corrected dispersion. Pairs take the cis and trans partition of the dispersion (noise) axis, as single genes do (SPLIT.IDX.DISP): the cis
# contrast compares the two alleles in the cis cells, and trans, dom and the inheritance contrasts use the trans cells, each fitted on its own cells
# (HYC.SC.N / HYC.SE.N, HYT.SC.N / HYT.SE.N), so no contrast built on the hybrid alleles shares cells with cis.
RESID <- list(
  MIX.SC = nb_residuals(MIX.SC[CO.GENES, ], EXPO.MIX.SC, CONTRAST.FITS$MIX.SC[CO.GENES, ]),
  MIX.SE = nb_residuals(MIX.SE[CO.GENES, ], EXPO.MIX.SE, CONTRAST.FITS$MIX.SE[CO.GENES, ]),
  HYC.SC = nb_residuals(CONTRAST.MATS$HYC.SC.N[CO.GENES, ], CONTRAST.EXPOS$HYC.SC.N, CONTRAST.FITS$HYC.SC.N[CO.GENES, ]),
  HYC.SE = nb_residuals(CONTRAST.MATS$HYC.SE.N[CO.GENES, ], CONTRAST.EXPOS$HYC.SE.N, CONTRAST.FITS$HYC.SE.N[CO.GENES, ]),
  HYT.SC = nb_residuals(CONTRAST.MATS$HYT.SC.N[CO.GENES, ], CONTRAST.EXPOS$HYT.SC.N, CONTRAST.FITS$HYT.SC.N[CO.GENES, ]),
  HYT.SE = nb_residuals(CONTRAST.MATS$HYT.SE.N[CO.GENES, ], CONTRAST.EXPOS$HYT.SE.N, CONTRAST.FITS$HYT.SE.N[CO.GENES, ]))
stopifnot(identical(ncol(RESID$HYC.SC), length(SPLIT.IDX.DISP$c)), identical(ncol(RESID$HYT.SC), length(SPLIT.IDX.DISP$t)))

# Shared shift of the pair dominance contrast. The hybrid is noisier, so its within-genome correlations can differ from the parental ones by a shift shared by
# most pairs. Pairs are grouped into equal-count deciles of the average observed log2 mu_H of their two genes (log2 mu_H the geometric per-genome hybrid mean of
# the allele fits on all hybrid cells), and the median dom of the pairs of each decile is the shift, computed once from the observed data (COEXPR.DOM.SHIFT) and
# subtracted unchanged from dom and from both inheritance contrasts in the observed matrices and in every bootstrap replicate (coexpr_decompose()).
COEXPR.DOM.BINS <- local({
  lmu <- 0.5 * (log2(CONTRAST.FITS$HYB.SC[CO.GENES, "MU"]) + log2(CONTRAST.FITS$HYB.SE[CO.GENES, "MU"]))
  stopifnot(all(is.finite(lmu)))
  up <- which(upper.tri(matrix(0, length(CO.GENES), length(CO.GENES))), arr.ind = TRUE)
  x <- 0.5 * (lmu[up[, 1]] + lmu[up[, 2]])
  cut(x, unique(quantile(x, 0:10 / 10)), include.lowest = TRUE, labels = FALSE)
})
attr(RESID, "dom_bins") <- COEXPR.DOM.BINS

# COEXPR.POINT is the point estimate of the pairwise residual correlation matrices (plain Pearson correlations, for the pair contrasts and tests), decomposed into total (parents), cis (the two genomes in the cis cells),
# trans (the parental difference minus the allele difference of the trans cells), dom (the hybrid's average within-genome correlation in the trans cells against
# the parental average, after the shared shift) and the inheritance contrasts inh_c and inh_e (each genome in the hybrid against its parent), with the decile
# shifts ($shift), which every replicate then reuses (attr(RESID, "dom_shift")).
COEXPR.POINT <- .coexpr_split_parts(coexpr_decompose(RESID, shift = NULL))
COEXPR.DOM.SHIFT <- COEXPR.POINT$shift
attr(RESID, "dom_shift") <- COEXPR.DOM.SHIFT
cat("Shared shift of the pair dominance contrast by decile of the pairs' log2 mu_H:\n"); print(round(COEXPR.DOM.SHIFT, 4))

# The axes of divergence decompose the divergence rather than test single pairs, so they use shrunk correlations (shrink_cor(), which steadies matrices with
# many genes and fewer cells) with the hybrid alleles on the undivided hybrid cells, passed as both the cis and the trans cells: total = cis + trans then holds
# exactly, and the eigenvalue of any total axis divides exactly into its cis and trans parts. RESID.AXIS carries the same pair deciles and its own decile shift.
RESID.AXIS <- list(MIX.SC = RESID$MIX.SC, MIX.SE = RESID$MIX.SE,
                   HYC.SC = nb_residuals(HYB.SC[CO.GENES, ], EXPO.HYB.SC, CONTRAST.FITS$HYB.SC[CO.GENES, ]),
                   HYC.SE = nb_residuals(HYB.SE[CO.GENES, ], EXPO.HYB.SE, CONTRAST.FITS$HYB.SE[CO.GENES, ]))
RESID.AXIS$HYT.SC <- RESID.AXIS$HYC.SC; RESID.AXIS$HYT.SE <- RESID.AXIS$HYC.SE
attr(RESID.AXIS, "dom_bins") <- COEXPR.DOM.BINS
COEXPR.AXIS.POINT <- coexpr_decompose(RESID.AXIS, shift = NULL, shrink = TRUE)
stopifnot(max(abs(COEXPR.AXIS.POINT$total - COEXPR.AXIS.POINT$cis - COEXPR.AXIS.POINT$trans)) < 1e-10)

# Asks if the total correlation matrix is well described by a single shared
# factor or is pair-specific with no such structure? The rank-1 component is the
# eigenpair of largest |eigenvalue|, the same ordering as Axis 1 and Axis 2 below
# (coexpr_rank_check() sorts once).
fig_pdf("extra/S_coexpr_rank_check.pdf", 5, 5)
RANK.CHECK <- coexpr_rank_check(COEXPR.AXIS.POINT$total, k = 1)
dev.off()
RANK.CHECK$r2 

## 4.2 Bootstrap for coexpression
# Replicates at consecutive seeds with the same B; replicate 1 is reported and replicate 2 feeds the adequacy check in 4.4
## ---- Cluster round trip: Rscript coexpr_boot.R (job array, one task per replicate) ----
## Reads coexpr_boot_inputs.rda and writes coexpr_boot_output_<k>of<K>.rda (CB: $total, $cis, $trans, $dom, $inh_c, $inh_e, $cmt, $par_sc, $par_se, each with est,
## se, the sign-test p and the equivalence pe; $k, $kt, $shift, $lambda)
## for replicate k, resampled with DRAWS.COEXPR.REPS[[k]] (seed SEED.COEXPR + k - 1). Each CB must hold one row per
## pair of CO.GENES.
DRAWS.COEXPR.REPS <- lapply(SEED.COEXPR + seq_len(N.BOOT.REP) - 1, function(seed)
  make_coexpr_draws(ncol(RESID$MIX.SC), ncol(RESID$MIX.SE), ncol(HYB.SC), N.COEXPR, seed, cis = SPLIT.IDX.DISP$c))
# The margin of the pair equivalence tests, set as the mean margin of single genes is: the dispersion margin times the ratio of the median SEs, here of the
# parental correlation difference (the large-sample SE of a correlation, (1 - r^2) / sqrt(n - 1), from the observed unshrunk parental correlations of every
# pair) to that of the parental log2 phi contrast, so an equivalent pair contrast lies within the same multiple of its SE as an equivalent dispersion
# contrast. It is fixed from point estimates before the bootstrap.
COEXPR.MARGIN <- local({
  rc <- cor(t(RESID$MIX.SC)); re <- cor(t(RESID$MIX.SE)); up <- upper.tri(rc)
  se <- sqrt((1 - rc[up]^2)^2 / (ncol(RESID$MIX.SC) - 1) + (1 - re[up]^2)^2 / (ncol(RESID$MIX.SE) - 1))
  CLASS.DELTA.PHI * median(se, na.rm = TRUE) / attr(CLASS.MARGIN, "se_phi")
})
stopifnot(is.finite(COEXPR.MARGIN), COEXPR.MARGIN > 0)
cat(sprintf("Co-expression equivalence margin: %.4f (correlation difference)\n", COEXPR.MARGIN))
save(RESID, COEXPR.POINT, DRAWS.COEXPR.REPS, COEXPR.MARGIN, file = file.path(INPUT.DIR, "coexpr_boot_inputs.rda"))
CB.REPS <- load_replicates("coexpr_boot", "CB", N.BOOT.REP, expected = choose(length(CO.GENES), 2), size = function(cb) nrow(cb$total))
CB <- CB.REPS[[1]]
CB2 <- CB.REPS[[2]]
## ---- end cluster round trip ----

## 4.3 Bootstrap reliability check

## Checks that the observed bootstrap SE of co-expression pairs tracks the NB-predicted attenuation
## factor sqrt(rho_i * rho_j), to guide a rho floor for gene-set inclusion. Draws the SE-vs-attenuation
## scatter with binned medians on the open device.
## pairs: one of CB$total/cis/trans (data.frame with gene_i, gene_j, se). rho: named vector from
## gene_reliability() covering all genes in pairs. floors: candidate rho cutoffs, each reported with
## its retained pair count and median SE so the floor can be read off where SE stabilizes.
# Tests whether pairwise bootstrap SE tracks the NB-predicted
# attenuation factor sqrt(rho_i * rho_j).
RHO.TOTAL <- gene_reliability(CONTRAST.FITS[c("MIX.SC", "MIX.SE")], GENES)
fig_pdf("extra/S_coexpr_reliability_check.pdf", 7, 6)
REL.CHECK <- local({
  pairs <- CB$total
  rho <- RHO.TOTAL[CO.GENES]
  n_bins <- 10
  floors <- seq(0.1, 0.8, by = 0.1)
  attn <- sqrt(rho[pairs$gene_i] * rho[pairs$gene_j])
  ok   <- is.finite(attn) & is.finite(pairs$se)
  attn <- attn[ok]; se <- pairs$se[ok]

  bins  <- cut(attn, breaks = quantile(attn, seq(0, 1, length.out = n_bins + 1)), include.lowest = TRUE)
  bin_x <- tapply(attn, bins, median)
  bin_y <- tapply(se,   bins, median)
  bin_n <- tapply(se,   bins, length)

  floor_summary <- do.call(rbind, lapply(floors, se_floor_row, attn = attn, se = list(se = se)))

 plot(attn, se, pch = 19, cex = 0.4, col = COLOR.GREY[["mid"]], xlab = expression(sqrt(rho[i] * rho[j])), ylab = "bootstrap SE", main = "Co-expression SE vs predicted reliability")
  lines(bin_x, bin_y, type = "b", pch = 19, lwd = 2)

  list(spearman = cor(attn, se, method = "spearman"),
       bins = data.frame(x = bin_x, y = bin_y, n = bin_n),
       floor_summary = floor_summary)
})
dev.off()

REL.CHECK$spearman        
REL.CHECK$floor_summary

## 4.4 Bootstrap adequacy check

## Two-seed adequacy check that the bootstrap SE has converged at N.COEXPR, one panel per contrast. If SE has not
## converged at this B, SEs underestimated by chance in one run can make many pairs look spuriously
## significant. CB and CB2 are two CB objects at the same B and gene set that differ only in seed; rows
## share the same gene_i/gene_j order (true when both come from the same CO.GENES and upper.tri() call).
fig_pdf("extra/S_coexpr_seed_compare.pdf", 18, 3.2)
par(mfrow = c(1, length(.COEXPR.PARTS)))
SEED.CHECK <- setNames(lapply(.COEXPR.PARTS, coexpr_seed_check, cb1 = CB, cb2 = CB2), .COEXPR.PARTS)
dev.off()

# expect correlation 0.9+ and a tight SE ratio
do.call(rbind, lapply(names(SEED.CHECK), seed_check_rows, checks = SEED.CHECK, count_label = "n_pairs"))

## 4.5 Pair-level classification

## Pair-level classification (Methods: Co-expression, Inference for pairs), the analogue of the gene classes (Section 3): in each scheme the primaries X and
## Y are tested by the sign test with BH across pairs, and equivalence and split tests, adjusted within each branch, split the outcome with the labels of the
## genes (coexpr_two_test_class(), classify_two_test()). CB.CLASS holds the regulatory classes, CB.DOM.CLASS the inheritance classes and CB.TDOM.CLASS the
## trans inheritance classes, each with the share and bounded ratio of its scheme. CB.Q holds the genome-wide q-value of every pair contrast.
CB.Q <- lapply(setNames(.COEXPR.TEST.PARTS, .COEXPR.TEST.PARTS), function(nm) p.adjust(CB[[nm]]$p, "BH"))
CB.CLASS      <- coexpr_two_test_class(CB, "regulation")
CB.DOM.CLASS  <- coexpr_two_test_class(CB, "inheritance")
CB.TDOM.CLASS <- coexpr_two_test_class(CB, "trans_inh")

fig_pdf("extra/S_coexpr_dom_class.pdf", 6, 11)
par(mfrow = c(2, 1), mar = c(12, 4.5, 2, 1))
plot_coexpr_scatter(CB.DOM.CLASS, "inheritance")
class_count_barplot(CB.DOM.CLASS$class, DOM.CLASS, COLOR.LIST.2, "Co-expression pair inheritance class", ylab = "# of pairs")
dev.off()

table(factor(CB.DOM.CLASS$class, levels = c(DOM.CLASS, "Ambiguous")))
table(factor(CB.TDOM.CLASS$class, levels = c(TDOM.CLASS, "Ambiguous")))

## 4.6 Co-expression null: permutation (total, cis, trans) and within-genome reassignment (dom)

## Draws for the joint null of the total, cis, trans and dom spectra (rank-matched axis testing); one draw yields all four null spectra (coexpr_perm_one()).
## The total null re-splits the pooled parent cells into pseudo-Sc and pseudo-Se groups of the original sizes; the cis null swaps the two alleles' residuals in a
## random subset of the hybrid cells (an independent coin flip per cell); the trans null is the total null minus the cis null, the same swaps on the same
## cells, so total = cis + trans holds in every draw as for the observed axes. The dominance null pools the Sc parent's cells with the Sc residuals of the hybrid
## cells and the Se parent's cells with the Se residuals, reassigns
## each pool to parental and hybrid groups of the original sizes, and recomputes dom with the decile-median adjustment applied to the draw itself (under the null
## the pooled cells are exchangeable, so the observed shift is not subtracted). The draws are pre-drawn from their own seed streams.
N.SC  <- ncol(RESID$MIX.SC)
N.SE  <- ncol(RESID$MIX.SE)
N.HYB <- ncol(RESID.AXIS$HYC.SC)      # the axis nulls work on the undivided hybrid cells, as the axes do, with one set of allele swaps for cis and trans
stopifnot(ncol(RESID.AXIS$HYT.SC) == N.HYB)
N.KEEP        <- 15
N.PERM.COEXPR <- 10000
SEED.COEXPR.PERM <- 2     # permutation draws (total, cis)
SEED.COEXPR.NULL <- 3     # within-genome reassignments of the dominance null
DRAWS.PERM.COEXPR <- with_local_seed(SEED.COEXPR.PERM, lapply(seq_len(N.PERM.COEXPR), coexpr_perm_draw, nH = N.HYB, n_tot = N.SC + N.SE))
DRAWS.DOM.COEXPR  <- with_local_seed(SEED.COEXPR.NULL, lapply(seq_len(N.PERM.COEXPR), coexpr_dom_draw, nSC = N.SC, nSE = N.SE, nT = N.HYB))
## ---- Cluster round trip: Rscript coexpr_perm.R ----
## Reads coexpr_perm_inputs.rda (saved below), writes coexpr_perm_output.rda (NULL.TOTAL.RANKS, NULL.CIS.RANKS, NULL.TRANS.RANKS, NULL.DOM.RANKS)
save(RESID.AXIS, N.SC, N.SE, N.KEEP, DRAWS.PERM.COEXPR, DRAWS.DOM.COEXPR, file = file.path(INPUT.DIR, "coexpr_perm_inputs.rda"))
load(file.path(OUTPUT.DIR, "coexpr_perm_output.rda"))   # NULL.TOTAL.RANKS, NULL.CIS.RANKS, NULL.TRANS.RANKS, NULL.DOM.RANKS
## ---- end cluster round trip ----

## 4.7 Rank check and candidate axes
# Runs coexpr_rank_check() on each of the five divergence matrices and
# identifies candidate axes: the top 40
# axes by |eigenvalue|, filtered to a 1% variance floor and the
# MIN.EFFECTIVE.GENES participation-ratio floor. coexpr_rank_check() sorts the
# eigenpairs by |eigenvalue| once, so axis k means the same axis in the rank check, the
# candidate table, the mixtures, the null comparison and Axis 1 and 2 below.

## Figure 11: cis vs trans scatter above class counts
fig_pdf("main/11_coexpr_cis_trans.pdf", 6, 11)
par(mfrow = c(2, 1), mar = c(5, 4.5, 2, 1))
plot_coexpr_scatter(CB.CLASS, "regulation")
par(mar = c(13, 4.5, 2, 1))
class_count_barplot(CB.CLASS$class, REG.CLASS, COLOR.LIST.1, "co-expression pair regulatory class", ylab = "# of pairs")
dev.off()

MIN.EFFECTIVE.GENES <- 10
COEXPR.AXES   <- c("total", "cis", "trans", "dom")

RANK.CHECK.LIST <- list()
CANDIDATE.LIST  <- list()

## Candidate axes from the rank check: the top n_candidate (40) axes by |eigenvalue|, each with its
## share of total squared-eigenvalue variance (axis_var) and its effective number of driving genes
## (axis_pr, the participation ratio 1/sum(loading^4) of a unit-length loading vector). sig_axes keeps
## axes with axis_var >= 0.01 and axis_pr >= MIN.EFFECTIVE.GENES; a dropped axis is named on the console.
## The table lists the top N.KEEP axes.
for (ax in COEXPR.AXES) {
  fig_pdf(sprintf("extra/S_coexpr_rank_check_%s_own.pdf", ax), 5, 5)
  RANK.CHECK.LIST[[ax]] <- coexpr_rank_check(COEXPR.AXIS.POINT[[ax]], k = 1)
  dev.off()
  cat(sprintf("%s: rank-1 R^2 = %.3f\n", ax, RANK.CHECK.LIST[[ax]]$r2))

  CANDIDATE.LIST[[ax]] <- local({
    rank_check <- RANK.CHECK.LIST[[ax]]
    n_candidate <- 40
    var_floor <- 0.01
    eff_genes_min <- MIN.EFFECTIVE.GENES
    label <- ax
    n_candidate <- min(n_candidate, length(rank_check$values) - 1)
    axis_order  <- order(abs(rank_check$values), decreasing = TRUE)[1:n_candidate]   # 1:n_candidate, since the values are already sorted
    axis_var    <- setNames(rank_check$values[axis_order]^2 / sum(rank_check$values^2), axis_order)
    axis_pr     <- setNames(sapply(axis_order, function(k) 1 / sum(rank_check$vectors[, k]^4)), axis_order)

    sig_axes <- as.integer(names(axis_var)[axis_var >= var_floor])
    dropped  <- sig_axes[axis_pr[as.character(sig_axes)] < eff_genes_min]
    if (length(dropped) > 0)
    cat(sprintf("%s: dropping axis %d (eff_genes = %.1f, below floor of %d)\n", label, dropped, axis_pr[as.character(dropped)], eff_genes_min), sep = "")
    sig_axes <- setdiff(sig_axes, dropped)

    list(axis_var = axis_var, axis_pr = axis_pr, sig_axes = sig_axes,
         table = data.frame(axis = axis_order, var = axis_var, eff_genes = axis_pr)[1:N.KEEP, ])
  })
  cat(sprintf("\n-- %s: candidate axes --\n", ax))
  print(CANDIDATE.LIST[[ax]]$table)
cat(sprintf("%s: axes clearing the variance and participation-ratio floors: %s\n", ax, paste(CANDIDATE.LIST[[ax]]$sig_axes, collapse = ", ")))
}


## 4.8 Mixture model and GO enrichment for candidate axes 
# Fits a two-component mixture to each axis's loading vector, splits
# genes into two poles by posterior probability, and enriches each pole
# against CO.GENES

EXTRA.AXES.LIST <- list()

## Fits a two-component Gaussian mixture (mixtools::normalmixEM) to each candidate
## axis's gene loadings, starting EM from the data (means at the 25th and 75th percentiles of the loadings,
## SDs of half the loadings' SD, equal weights), so the fit, the poles and the enrichment sets are the same on every run, assigns genes to the low or high pole by posterior probability (> 0.5), and
## runs BP GO enrichment on each pole (>= 5 genes) against co_genes. Writes one page per axis to
## pdf_path and returns a named list (axis<k>) with variance and participation-ratio stats, mixture
## parameters, the two gene sets and their enrichment results.
for (ax in COEXPR.AXES) {
  EXTRA.AXES.LIST[[ax]] <- local({
    rank_check <- RANK.CHECK.LIST[[ax]]
    mat <- COEXPR.AXIS.POINT[[ax]]
    sig_axes <- CANDIDATE.LIST[[ax]]$sig_axes
    axis_var <- CANDIDATE.LIST[[ax]]$axis_var
    axis_pr <- CANDIDATE.LIST[[ax]]$axis_pr
    co_genes <- CO.GENES
    pdf_path <- sprintf(file.path(FIGURE.DIR, "extra/S_coexpr_%s_axis_mixtures.pdf"), ax)
    axis_label <- ax
    out <- list()
    pdf(pdf_path, width = 6, height = 5, useDingbats = FALSE)
    for (k in sig_axes) {
      load_k <- setNames(rank_check$vectors[, k], rownames(mat))
      mix_k  <- tryCatch(normalmixEM(load_k, k = 2, lambda = c(0.5, 0.5), mu = unname(quantile(load_k, c(0.25, 0.75))), sigma = rep(sd(load_k) / 2, 2)), error = function(e) NULL)
      if (is.null(mix_k)) next
      n_iter <- length(mix_k$all.loglik) - 1
      if (n_iter >= 1000) message(sprintf("%s axis %d: the mixture fit did not converge in %d EM iterations", axis_label, k, n_iter))

      plot(mix_k, loglik = FALSE, density = TRUE, xlab2 = sprintf("loading on %s %d", axis_label, k))

      lo <- which.min(mix_k$mu); hi <- which.max(mix_k$mu)
      post_lo  <- setNames(mix_k$posterior[, lo], names(load_k))
      post_hi  <- setNames(mix_k$posterior[, hi], names(load_k))
      genes_lo <- names(post_lo)[post_lo > 0.5]
      genes_hi <- names(post_hi)[post_hi > 0.5]

      enrich_lo <- axis_pole_enrichment(genes_lo, co_genes, "BP", min_genes = 5)
      enrich_hi <- axis_pole_enrichment(genes_hi, co_genes, "BP", min_genes = 5)

      out[[paste0("axis", k)]] <- list(
        var_explained = axis_var[as.character(k)], eff_genes = axis_pr[as.character(k)],
        mu = mix_k$mu[c(lo, hi)], sigma = mix_k$sigma[c(lo, hi)], lambda = mix_k$lambda[c(lo, hi)],
        loglik = mix_k$loglik, n_iter = n_iter,
        genes_lo = genes_lo, genes_hi = genes_hi, enrich_lo = enrich_lo, enrich_hi = enrich_hi)
    }
    dev.off()
    out
  })

  cat(sprintf("\n-- %s: axis mixture components --\n", ax))
  print(round(sapply(EXTRA.AXES.LIST[[ax]], axis_mixture_summary), 3))
}

## 4.9 Axis validation against the null
# Validates the candidate axes of each matrix: the k-th largest
# candidate axis (by variance share) is tested against the null's own
# k-th largest squared eigenvalue, rank-matched 
NULL.RANKS.LIST <- list(total = NULL.TOTAL.RANKS, cis = NULL.CIS.RANKS, trans = NULL.TRANS.RANKS, dom = NULL.DOM.RANKS)

VALIDATED.LIST <- list()

## Tests each of the top N.KEEP candidate axes against its own null (permutation for total, cis and trans,
## within-genome reassignment for dom): the k-th largest
## candidate axis (by variance share) against the null's k-th largest squared eigenvalue (rank-matched,
## no single shared threshold). p-values use the add-one rule, BH q-values run across the candidate
## axes, and the mixture-derived extra axes (EXTRA.AXES.LIST) are restricted to axes with q < alpha.
## VALIDATED.LIST keeps that list with the p-value table and the validated axis numbers.
for (ax in COEXPR.AXES) {
  VALIDATED.LIST[[ax]] <- local({
    rank_check <- RANK.CHECK.LIST[[ax]]
    axis_var <- CANDIDATE.LIST[[ax]]$axis_var
    null_ranks <- NULL.RANKS.LIST[[ax]]
    extra_axes <- EXTRA.AXES.LIST[[ax]]
    n_top <- N.KEEP
    alpha <- 0.05
    total_ss       <- sum(rank_check$values^2)
    candidate_axes <- as.integer(names(axis_var)[1:n_top])
    candidate_raw  <- axis_var[as.character(candidate_axes)] * total_ss
    ## Add-one correction (as in class_identity_overlap()'s kappa_p),
    ## since a leading axis routinely beats every one of the permutation
    ## draws: without it, mean(null >= obs) reports an exact 0 that
    ## overstates precision no finite number of null draws can support,
    ## rather than the true floor of 1 / (n_perm + 1)
    candidate_p    <- sapply(seq_along(candidate_raw), function(k) (1 + sum(null_ranks[, k] >= candidate_raw[k])) / (1 + nrow(null_ranks)))

    ## Benjamini-Hochberg FDR across the candidate axes of this matrix.
    ## Rank-matched nulls make the axis tests positively related, the
    ## setting in which BH keeps the false discovery rate at its nominal level.
    candidate_q    <- p.adjust(candidate_p, method = "BH")
    validated_axes <- candidate_axes[candidate_q < alpha]

    list(table = data.frame(axis = candidate_axes, raw = candidate_raw, p_value = candidate_p, q_value = candidate_q),
         validated_axes = validated_axes,
         extra_axes = extra_axes[intersect(paste0("axis", validated_axes), names(extra_axes))])
  })

  cat(sprintf("\n-- %s: axis validation --\n", ax))
  VT <- VALIDATED.LIST[[ax]]$table
  VT$p_value <- signif(VT$p_value, 4)   # default rounding hides the floor (1 / (N.PERM.COEXPR + 1)) as 0.000
  VT$q_value <- signif(VT$q_value, 4)   # BH FDR across the candidate axes; validated axes are those with q below alpha
  print(VT)
  cat(sprintf("%s: validated axes = %s\n", ax, paste(VALIDATED.LIST[[ax]]$validated_axes, collapse = ", ")))
}

# Mixture and enrichment results for the validated total axes. 
EXTRA.AXES <- VALIDATED.LIST$total$extra_axes

# Enrichment results for every validated total axis, at BH q < 0.05 (axis_pole_enrichment())
for (nm in names(EXTRA.AXES)) {
  cat(sprintf("\n-- total %s: enrichment, low-loading pole (top terms, BH q < 0.05) --\n", nm))
  print_enrich_brief(EXTRA.AXES[[nm]]$enrich_lo, q = 0.05)
  cat(sprintf("\n-- total %s: enrichment, high-loading pole (top terms, BH q < 0.05) --\n", nm))
  print_enrich_brief(EXTRA.AXES[[nm]]$enrich_hi, q = 0.05)
}

## 4.10 Total Axis 1
# Axis 1 is the eigenpair of largest |eigenvalue| of the total matrix (RANK.CHECK$loading1)
# Add MF, CC, and KEGG enrichment for Total axis 1
AXIS1 <- EXTRA.AXES$axis1
NEG.LOAD.GENES <- AXIS1$genes_lo
POS.LOAD.GENES <- AXIS1$genes_hi
length(NEG.LOAD.GENES); length(POS.LOAD.GENES); length(CO.GENES)

AXIS1.ENRICH <- lapply(list(NEG = list(genes = NEG.LOAD.GENES, bp = AXIS1$enrich_lo), POS = list(genes = POS.LOAD.GENES, bp = AXIS1$enrich_hi)), function(pole)
  c(list(BP = pole$bp), lapply(c(MF = "MF", CC = "CC", KEGG = "KEGG"), axis_pole_enrichment, genes = pole$genes, universe = CO.GENES)))

# Growth-rate check: log2 fold change in mean expression (Sc/Se) for
# each loading group
POS.MU.LOG2FC <- setNames(log2(CONTRAST.FITS$MIX.SC[POS.LOAD.GENES, "MU"] / CONTRAST.FITS$MIX.SE[POS.LOAD.GENES, "MU"]), POS.LOAD.GENES)   # ribosome / translation
NEG.MU.LOG2FC <- setNames(log2(CONTRAST.FITS$MIX.SC[NEG.LOAD.GENES, "MU"] / CONTRAST.FITS$MIX.SE[NEG.LOAD.GENES, "MU"]), NEG.LOAD.GENES)   # glycolysis / fermentation
summary(POS.MU.LOG2FC); summary(NEG.MU.LOG2FC)

fig_pdf("extra/S_coexpr_growth_check.pdf", 5, 5)
boxplot(list(POS = POS.MU.LOG2FC, NEG = NEG.MU.LOG2FC), ylab = "log2(Sc MU / Se MU)", main = "mean expression shift by loading group")
abline(h = 0, lty = 2, col = COLOR.GREY[["dark"]])
dev.off()

# Per-species mean expression level for the NEG group
NEG.MU.SC <- setNames(log2(CONTRAST.FITS$MIX.SC[NEG.LOAD.GENES, "MU"]), NEG.LOAD.GENES)
NEG.MU.SE <- setNames(log2(CONTRAST.FITS$MIX.SE[NEG.LOAD.GENES, "MU"]), NEG.LOAD.GENES)
summary(NEG.MU.SC); summary(NEG.MU.SE)

fig_pdf("extra/S_coexpr_neg_group_by_species.pdf", 5, 5)
boxplot(list(Sc = NEG.MU.SC, Se = NEG.MU.SE), ylab = "log2(MU)", main = "NEG group (glycolysis/fermentation): level by species")
dev.off()

NEG.LOG2FC.SORTED <- sort(NEG.MU.LOG2FC, decreasing = TRUE)
head(NEG.LOG2FC.SORTED, 15)   # most Sc-elevated / Se-depressed genes in the set

fig_pdf("extra/S_coexpr_neg_log2fc_hist.pdf", 6, 5)
hist(NEG.MU.LOG2FC, breaks = 30, xlab = "log2(Sc MU / Se MU)", main = "NEG group, per-gene expression shift")
abline(v = 0, lty = 2, col = COLOR.GREY[["dark"]])
dev.off()

# Enrichment for the genes at least 2-fold Sc-elevated within the NEG group
NEG.TAIL.GENES <- names(NEG.MU.LOG2FC)[NEG.MU.LOG2FC > 1]
length(NEG.TAIL.GENES)

NEG.TAIL.ENRICH <- lapply(c(BP = "BP", CC = "CC"), axis_pole_enrichment, genes = NEG.TAIL.GENES, universe = CO.GENES)

# Cis/trans decomposition of axis 1's eigenvalue
AXIS1.CT <- coexpr_axis_cis_trans(RANK.CHECK$loading1, COEXPR.AXIS.POINT)
AXIS1.CT

## 4.11 Total Axis 2
# Axis 2 is the second largest |eigenvalue| (RANK.CHECK$vectors[, 2])
# RESP.LOAD.GENES is axis 2's smaller pole (cellular respiration,
# oxidative phosphorylation, ion transport). AXIS2.BULK.GENES is the
# larger, translation-annotated pole.
RESP.LOAD.GENES  <- EXTRA.AXES$axis2$genes_hi
AXIS2.BULK.GENES <- EXTRA.AXES$axis2$genes_lo
length(RESP.LOAD.GENES); length(AXIS2.BULK.GENES)

# Per-species mean expression level for the respiration/OXPHOS group
RESP.MU.SC <- setNames(log2(CONTRAST.FITS$MIX.SC[RESP.LOAD.GENES, "MU"]), RESP.LOAD.GENES)
RESP.MU.SE <- setNames(log2(CONTRAST.FITS$MIX.SE[RESP.LOAD.GENES, "MU"]), RESP.LOAD.GENES)
summary(RESP.MU.SC); summary(RESP.MU.SE)
wilcox.test(RESP.MU.SC, RESP.MU.SE, paired = TRUE)

fig_pdf("extra/S_coexpr_resp_group_by_species.pdf", 5, 5)
boxplot(list(Sc = RESP.MU.SC, Se = RESP.MU.SE), ylab = "log2(MU)", main = "respiration/OXPHOS group: level by species")
dev.off()

# Cis/trans decomposition of axis 2's eigenvalue
AXIS2.CT <- coexpr_axis_cis_trans(RANK.CHECK$vectors[, 2], COEXPR.AXIS.POINT)
AXIS2.CT

# For pairs within the ribosome group, within the
# glycolysis/fermentation group, and pairs crossing between them, how do
# they classify under the existing five-class scheme (CB.CLASS)?
CB.CLASS$grp_i <- ifelse(CB.CLASS$gene_i %in% POS.LOAD.GENES, "POS", ifelse(CB.CLASS$gene_i %in% NEG.LOAD.GENES, "NEG", NA))
CB.CLASS$grp_j <- ifelse(CB.CLASS$gene_j %in% POS.LOAD.GENES, "POS", ifelse(CB.CLASS$gene_j %in% NEG.LOAD.GENES, "NEG", NA))
CB.CLASS$pair_type <- with(CB.CLASS, ifelse(is.na(grp_i) | is.na(grp_j), NA, ifelse(grp_i == grp_j, paste0("within_", grp_i), "cross")))

table(CB.CLASS$pair_type, CB.CLASS$class)

## 4.12 Dispersion/size consistency among co-expressed genes
# Does a gene's dispersion class agree with its burst-size class as
# often within the co-expressed subset as it does genome-wide, or does
# the co-expressed population behave differently? CO.MEAN.KBAL
# is the comparison that isolates a real shift, since kbal does not
# inherit the same structural link to disp that bsize does.
CO.IDX         <- match(CO.GENES, BURST.CONTRASTS$gene)
CO.VEC         <- lapply(REG.VEC, function(v) v[CO.IDX])

DISP.BSIZE.OVERLAP.CO <- class_identity_overlap(clean_reg(CO.VEC$disp), clean_reg(CO.VEC$bsize), levels = REG.CLASS, nperm = 2000)
MEAN.KBAL.OVERLAP.CO   <- class_identity_overlap(clean_reg(CO.VEC$mean),  clean_reg(CO.VEC$kbal),  levels = REG.CLASS, nperm = 2000)

cat(sprintf("Disp vs bsize class concordance (structural, see STRUCT.DISP.BSIZE): genome-wide = %.3f (n = %d, kappa = %.3f, p = %.4f), CO.GENES = %.3f (n = %d, kappa = %.3f, p = %.4f)\n",
  REG.OVERLAP.DISP.BSIZE$concordance, REG.OVERLAP.DISP.BSIZE$n_genes, REG.OVERLAP.DISP.BSIZE$kappa, REG.OVERLAP.DISP.BSIZE$kappa_p,
  DISP.BSIZE.OVERLAP.CO$concordance,  DISP.BSIZE.OVERLAP.CO$n_genes,  DISP.BSIZE.OVERLAP.CO$kappa,  DISP.BSIZE.OVERLAP.CO$kappa_p))
cat(sprintf("Mean vs frequency-size balance class concordance: genome-wide = %.3f (n = %d, kappa = %.3f, p = %.4f), CO.GENES = %.3f (n = %d, kappa = %.3f, p = %.4f)\n",
  REG.OVERLAP.MEAN.KBAL$concordance, REG.OVERLAP.MEAN.KBAL$n_genes, REG.OVERLAP.MEAN.KBAL$kappa, REG.OVERLAP.MEAN.KBAL$kappa_p,
  MEAN.KBAL.OVERLAP.CO$concordance,  MEAN.KBAL.OVERLAP.CO$n_genes,  MEAN.KBAL.OVERLAP.CO$kappa,  MEAN.KBAL.OVERLAP.CO$kappa_p))

class_heatmap_grid("extra/S_coexpr_burst_mechanism_heatmap.pdf",
                   data.frame(y_kind = "REG", y_q = c("disp", "mean"), x_kind = "REG", x_q = c("bsize", "kbal")),
                   list(REG = CO.VEC), OVERLAP.FDR, width = 10, height = 5, mfrow = c(1, 2), kind_words = c(REG = ""), suffix = " (CO.GENES)")

AXIS.POLE.GROUPS <- list(Axis1.Ribosome    = POS.LOAD.GENES,
                        Axis1.Glycolysis  = NEG.LOAD.GENES,
                        Axis2.Respiration = RESP.LOAD.GENES,
                        Axis2.Bulk        = AXIS2.BULK.GENES)

# Fraction of each pole classified any-trans on each burst-kinetics axis
t(sapply(AXIS.POLE.GROUPS, pole_trans_fractions, contrasts = BURST.CONTRASTS, disp_class = REG.VEC$disp, bsize_class = REG.VEC$bsize, kbal_class = REG.VEC$kbal))

## 4.13 Cis and trans candidate axes
# Runs the detailed enrichment on
# every cis and trans axis that cleared validation
for (ax_mode in c("cis", "trans")) {
  validated <- VALIDATED.LIST[[ax_mode]]$validated_axes
  extra <- VALIDATED.LIST[[ax_mode]]$extra_axes
  if (length(validated) == 0) {
    cat(sprintf("\n-- %s: no validated axes --\n", ax_mode))
    next
  }
  for (nm in validated) {
    key <- paste0("axis", nm)
    cat(sprintf("\n-- %s %s: enrichment, low-loading pole (top terms, BH q < 0.05) --\n", ax_mode, nm))
    print_enrich_brief(extra[[key]]$enrich_lo, q = 0.05)
    cat(sprintf("\n-- %s %s: enrichment, high-loading pole (top terms, BH q < 0.05) --\n", ax_mode, nm))
    print_enrich_brief(extra[[key]]$enrich_hi, q = 0.05)
  }
}

# Checkpoint
save(RESID, RESID.AXIS, COEXPR.DOM.BINS, COEXPR.DOM.SHIFT, COEXPR.POINT, COEXPR.AXIS.POINT, COEXPR.MARGIN, CB, CB2, CB.Q, CB.CLASS, CB.DOM.CLASS, CB.TDOM.CLASS,
     RANK.CHECK.LIST, CANDIDATE.LIST, EXTRA.AXES.LIST, VALIDATED.LIST,
     AXIS1.CT, AXIS2.CT, DISP.BSIZE.OVERLAP.CO, AXIS1.ENRICH, NEG.TAIL.ENRICH,
     file = ckpt_path(4))

console_start(5)
set.seed(SEED.SECTION + 5)
##############################################################################
## 5. INTRINSIC / EXTRINSIC NOISE (allele-level co-expression)             ##
##############################################################################
## 5.1 Reliability calibration
# Diagnostic only, run to determine reliability floor for the
# allele-pair correlation analysis. 
RESID.ALLELE <- list(
  HYB.SC = nb_residuals(HYB.SC[GENES, ], EXPO.HYB.SC, CONTRAST.FITS$HYB.SC[GENES, ]),
  HYB.SE = nb_residuals(HYB.SE[GENES, ], EXPO.HYB.SE, CONTRAST.FITS$HYB.SE[GENES, ]))

# Per-allele reliability
RHO.HYB.SC <- gene_reliability(CONTRAST.FITS["HYB.SC"], GENES)
RHO.HYB.SE <- gene_reliability(CONTRAST.FITS["HYB.SE"], GENES)

## sc, se: HYB.SC / HYB.SE residual matrices, genes x cells, same cell columns, built over all genes
## (the allele-pair correlation is per gene and needs no shared gene set). rho_sc, rho_se:
## gene_reliability() on the HYB.SC and HYB.SE fits separately, since the two alleles' reliabilities
## enter the attenuation sqrt(rho_Sc * rho_Se) individually. Returns the sampled genes, raw and
## disattenuated correlations with their SEs, the attenuation, and a floor summary.
fig_pdf("extra/S_intrinsic_reliability_check.pdf", 9, 4.5)
INTR.REL.CHECK <- local({
  sc <- RESID.ALLELE$HYB.SC
  se <- RESID.ALLELE$HYB.SE
  rho_sc <- RHO.HYB.SC
  rho_se <- RHO.HYB.SE
  n_per_bin <- 40
  n_bins <- 10
  B <- 300
  seed <- 1
  floors <- seq(0.05, 0.6, by = 0.05)
  ## A reliability-stratified sample of genes for the calibration check: up to n_per_bin genes from each
  ## quantile bin of the attenuation, so the low-reliability end (sparse among genes overall) is
  ## represented well enough to see whether the SE flattens there. Seeded for reproducibility.
  genes <- intersect(rownames(sc), rownames(se))
  attn  <- sqrt(rho_sc[genes] * rho_se[genes])
  samp  <- local({
    ok    <- is.finite(attn)
    bins  <- cut(attn[ok], breaks = quantile(attn[ok], seq(0, 1, length.out = n_bins + 1)), include.lowest = TRUE)
    genes <- names(attn)[ok]
    with_local_seed(seed, unname(unlist(tapply(genes, bins, function(g) sample(g, min(n_per_bin, length(g)))))))
  })

  rho_obs <- row_cor(sc[samp, , drop = FALSE], se[samp, , drop = FALSE])
  ## Bootstrap SE of each row's allele-residual correlation: B hybrid-cell resamples per gene, with the
  ## SD of the resampled correlations returned per row. Looped per gene since it runs on the few hundred
  ## genes of the calibration sample.
  se_obs  <- local({
    sc <- sc[samp, , drop = FALSE]
    se <- se[samp, , drop = FALSE]
    n <- ncol(sc)
    with_local_seed(seed, vapply(seq_len(nrow(sc)), allele_cor_boot_se_row, numeric(1), B = B, n = n, sc = sc, se = se))
  })
  a       <- attn[samp]
  rho_true <- rho_obs / a
  ## Exact error propagation for a fixed-scale division: SE(x/a) = SE(x)/a
  se_true  <- se_obs / a

  bins  <- cut(a, breaks = quantile(a, seq(0, 1, length.out = n_bins + 1)), include.lowest = TRUE)
  bin_x <- tapply(a, bins, median)

  floor_summary <- do.call(rbind, lapply(floors, se_floor_row, attn = a, se = list(se_obs = se_obs, se_true = se_true), count_label = "n_genes"))

  op <- par(mfrow = c(1, 2)); on.exit(par(op))
  plot(a, se_obs, pch = 19, cex = 0.4, col = COLOR.GREY[["mid"]], xlab = expression(sqrt(rho[Sc] * rho[Se])), ylab = "bootstrap SE, raw correlation", main = "Raw allele correlation")
  lines(bin_x, tapply(se_obs, bins, median), type = "b", pch = 19, lwd = 2)

 plot(a, se_true, pch = 19, cex = 0.4, col = COLOR.GREY[["mid"]], xlab = expression(sqrt(rho[Sc] * rho[Se])), ylab = "bootstrap SE, disattenuated", main = "Disattenuated allele correlation")
  lines(bin_x, tapply(se_true, bins, median), type = "b", pch = 19, lwd = 2)

  list(genes = samp, rho_obs = rho_obs, se_obs = se_obs,
       rho_true = rho_true, se_true = se_true, attn = a,
       floor_summary = floor_summary)
})
dev.off()

INTR.REL.CHECK$floor_summary 

## 5.2 Depth confound check
# Both alleles of a gene share the same cell and therefore the same
# sequencing depth, so a positive allele-pair correlation could reflect
# depth-correlated structure the NB offset left in the residuals rather
# than shared biological noise. Check whether each allele's
# residuals correlate with total cell depth on their own, and whether the
# allele-pair correlation survives once depth is partialled out.
DEPTH.CELL <- EXPO.HYB
INTR.SAMP  <- INTR.REL.CHECK$genes

DEPTH.COR.SC <- sapply(INTR.SAMP, function(g) cor(RESID.ALLELE$HYB.SC[g, ], DEPTH.CELL))
DEPTH.COR.SE <- sapply(INTR.SAMP, function(g) cor(RESID.ALLELE$HYB.SE[g, ], DEPTH.CELL))

summary(DEPTH.COR.SC); summary(DEPTH.COR.SE)   # expect both centered near 0, no strong depth bias left in the residuals
mean(DEPTH.COR.SC > 0); mean(DEPTH.COR.SE > 0)   # expect close to 0.5 if depth bias is not systematic in one direction

## Correlation between two residual vectors with a third variable (per-cell
## depth) partialled out. Used to test whether an allele-pair correlation
## reflects shared biological noise or leftover depth structure the NB
## offset failed to remove; if depth is the driver, this collapses toward
## zero relative to the raw correlation, and if not, it tracks the raw
## correlation closely.
RHO.PARTIAL <- sapply(INTR.SAMP, partial_cor_depth, resid = RESID.ALLELE, depth = DEPTH.CELL)

fig_pdf("extra/S_intrinsic_depth_partial.pdf", 5, 5)
plot(INTR.REL.CHECK$rho_obs, RHO.PARTIAL, pch = 19, cex = 0.5, xlab = "raw allele correlation", ylab = "allele correlation, depth partialled out")
abline(0, 1, col = COLOR.ACCENT, lty = 2); abline(h = 0, lty = 2)
dev.off()

# How far the depth-partialled correlation moves from the raw correlation.
summary(RHO.PARTIAL - INTR.REL.CHECK$rho_obs)

## 5.3 Per-gene fractions
# Under a symmetric shared-factor model, where
# each allele's standardized residual noise splits into a component
# shared across both alleles and a component private to that allele, the
# shared fraction of variance equals the correlation between the two
# alleles. The disattenuated allele-pair correlation is therefore read
# directly as the extrinsic fraction, and its complement as the
# intrinsic fraction.
FLOOR <- 0.10
ATTN.FULL <- sqrt(RHO.HYB.SC[GENES] * RHO.HYB.SE[GENES])

keep        <- ATTN.FULL >= FLOOR
GENES.NOISE <- GENES[keep]

RHO.OBS.FULL  <- row_cor(RESID.ALLELE$HYB.SC[GENES.NOISE, , drop = FALSE], RESID.ALLELE$HYB.SE[GENES.NOISE, , drop = FALSE])
ATTN.KEEP     <- ATTN.FULL[keep]
RHO.TRUE.FULL <- RHO.OBS.FULL / ATTN.KEEP

# Disattenuation can push an estimate slightly outside [0, 1] from
# sampling noise alone, particularly near the floor
# Need to correct and flag these genes
EXTRINSIC.FRAC <- pmin(pmax(RHO.TRUE.FULL, 0), 1)
INTRINSIC.FRAC <- 1 - EXTRINSIC.FRAC

NOISE.DECOMP <- data.frame(gene = GENES.NOISE, rho_obs = RHO.OBS.FULL, attn = ATTN.KEEP, rho_true = RHO.TRUE.FULL, extrinsic_frac = EXTRINSIC.FRAC, intrinsic_frac = INTRINSIC.FRAC, clipped = RHO.TRUE.FULL < 0 | RHO.TRUE.FULL > 1)

# How many genes needed clipping? 
table(NOISE.DECOMP$clipped)

fig_pdf("extra/S_extrinsic_fraction_hist.pdf", 5, 5)
hist(NOISE.DECOMP$extrinsic_frac, breaks = 30, main = "Extrinsic noise fraction across genes", xlab = "estimated extrinsic fraction", col = COLOR.GREY[["mid"]], border = "white")
abline(v = median(NOISE.DECOMP$extrinsic_frac), col = COLOR.ACCENT, lwd = 2, lty = 2)
dev.off()

summary(NOISE.DECOMP$extrinsic_frac)

# Second copy of the decomposition excluding genes whose disattenuated
# correlation needed clipping to [0, 1]
NOISE.DECOMP.CLEAN <- NOISE.DECOMP[!NOISE.DECOMP$clipped, ]

## 5.4 Regulatory and dominance class summaries
# Mean and variance of the extrinsic fraction within each class of the
# existing five-class regulatory scheme and six-class dominance scheme,
# for mean, dispersion, and burst size
class_idx       <- match(NOISE.DECOMP$gene,       BURST.CONTRASTS$gene)
class_idx_clean <- match(NOISE.DECOMP.CLEAN$gene, BURST.CONTRASTS$gene)

EXTFRAC.BY.CLASS <- class_stats(class_mean_var, NOISE.DECOMP$extrinsic_frac, CLASS.VEC, class_idx)

EXTFRAC.BY.CLASS.CLEAN <- class_stats(class_mean_var, NOISE.DECOMP.CLEAN$extrinsic_frac, CLASS.VEC, class_idx_clean)

EXTFRAC.BY.CLASS
EXTFRAC.BY.CLASS.CLEAN

# Ambiguous classifications can arise where a significant sign-test
# p-value pairs with an unresolved bootstrap sign, on any of the three
# quantities. Exclude these from the ANOVA/Tukey tests and GO analysis.
AMBIG.GENES <- BURST.CONTRASTS$gene[Reduce(`|`, lapply(c(REG.VEC[c("mean", "disp", "bsize")], DOM.VEC[c("mean", "disp", "bsize")]), function(v) !is.na(v) & v == "Ambiguous"))]   # an unclassified gene (NA) is not ambiguous

NOISE.DECOMP.NOAMBIG       <- NOISE.DECOMP[!(NOISE.DECOMP$gene %in% AMBIG.GENES), ]
NOISE.DECOMP.CLEAN.NOAMBIG <- NOISE.DECOMP.CLEAN[!(NOISE.DECOMP.CLEAN$gene %in% AMBIG.GENES), ]

class_idx_noambig       <- match(NOISE.DECOMP.NOAMBIG$gene,       BURST.CONTRASTS$gene)
class_idx_clean_noambig <- match(NOISE.DECOMP.CLEAN.NOAMBIG$gene, BURST.CONTRASTS$gene)

# One-way ANOVA per classification, testing whether the class means
# reflect a real overall difference rather than sampling noise.
# Tukey pairwise comparisons follow automatically wherever the omnibus
# test clears sig 
ANOVA.BY.CLASS <- class_stats(class_anova, NOISE.DECOMP.NOAMBIG$extrinsic_frac, CLASS.VEC, class_idx_noambig)

ANOVA.BY.CLASS.CLEAN <- class_stats(class_anova, NOISE.DECOMP.CLEAN.NOAMBIG$extrinsic_frac, CLASS.VEC, class_idx_clean_noambig)

# Omnibus F, p, and eta-squared per classification
t(sapply(ANOVA.BY.CLASS,       function(a) c(F = a$f, df1 = a$df1, df2 = a$df2, p = a$p, eta_sq = a$eta_sq)))
t(sapply(ANOVA.BY.CLASS.CLEAN, function(a) c(F = a$f, df1 = a$df1, df2 = a$df2, p = a$p, eta_sq = a$eta_sq)))

# Pairwise Tukey tables
lapply(ANOVA.BY.CLASS,       `[[`, "tukey")
lapply(ANOVA.BY.CLASS.CLEAN, `[[`, "tukey")

## Figure 8: intrinsic / extrinsic fraction histogram, Poisson shot-noise corrected. The fraction is
## intr / (intr + max(extr, 0)) per gene, the share of allele-pair noise that is private to each allele.
## A gene with no measurable intrinsic noise has fraction 0; genes without positive allele means, or
## with no intrinsic and no extrinsic noise, are NA. INTR.FRAC is a numeric vector named by gene.
INTR.FRAC <- local({
  mats <- CONTRAST.MATS
  expos <- CONTRAST.EXPOS
  ie   <- intrinsic_extrinsic_components(mats, expos, SPLIT.ETA)
  frac <- ie$intr / (ie$intr + pmax(ie$extr, 0))
  frac[!ie$good | !is.finite(frac)] <- NA_real_
  setNames(frac, ie$gene)
})[BURST.CONTRASTS$gene]
INTR.FRAC[ATTN.FULL < FLOOR] <- NA_real_
fig_pdf("main/08_intrinsic_fraction.pdf", 7, 5)
par(mar = c(5, 4.5, 2, 1))
## Histogram of the intrinsic fraction (genes with a fraction in [0, 1]), with regulatory-class medians
## (triangles above) and dominance-class medians (inverted triangles below). The legend sits at topleft,
## clear of the tall bars on the right.
local({
  frac <- INTR.FRAC
  reg_class <- REG.VEC$mean
  dom_class <- DOM.VEC$mean
  brk <- 30
  main <- NULL
  ok <- is.finite(frac) & frac>=0 & frac<=1
  f  <- frac[ok]; rc <- reg_class[ok]; dc <- dom_class[ok]
  h  <- hist(f, breaks=seq(0,1,length.out=brk+1), plot=FALSE)
  top <- max(h$counts)
  plot(h, col=COLOR.GREY[["light"]], border="white", xlim=c(0, 1), ylim=c(-top*0.06, top*1.20), xlab="intrinsic / (intrinsic + extrinsic)", ylab="# of genes", main=if(is.null(main)) "" else main)
  rm <- vapply(REG.CLASS, function(k) median(f[rc == k], na.rm = TRUE), numeric(1))   # median score within each class
  dm <- vapply(DOM.CLASS, function(k) median(f[dc == k], na.rm = TRUE), numeric(1))
  yR <- top*1.10; yD <- -top*0.04
  for (i in seq_along(rm))
    if (is.finite(rm[i])) segments(rm[i],0,rm[i],yR, col=COLOR.LIST.1[i], lty=3, lwd=0.7)
  points(rm, rep(yR,length(rm)), pch=17, col=COLOR.LIST.1, cex=1.1, xpd=NA)
  points(dm, rep(yD,length(dm)), pch=25, col=COLOR.LIST.2, bg=COLOR.LIST.2, cex=1.1, xpd=NA)
  legend("topleft", legend=c(REG.CLASS, NA, DOM.CLASS), col=c(COLOR.LIST.1, NA, COLOR.LIST.2), pch=c(rep(17, length(REG.CLASS)), NA, rep(25, length(DOM.CLASS))), pt.bg=c(rep(NA, length(REG.CLASS)), NA, COLOR.LIST.2), bty="n", cex=0.72)
})
dev.off()

## 5.5 Burst kinetics relationship
# Tests whether genes with a larger species difference in burst
# frequency or burst size also carry a different extrinsic fraction.
DISP.EXTFRAC.COR <- cor.test(abs(BURST.CONTRASTS$disp_total_est[class_idx]), NOISE.DECOMP$extrinsic_frac, method = "spearman", exact = FALSE)
BSIZE.EXTFRAC.COR <- cor.test(abs(BURST.CONTRASTS$bsize_total_est[class_idx]), NOISE.DECOMP$extrinsic_frac, method = "spearman", exact = FALSE)
KBAL.EXTFRAC.COR  <- cor.test(abs(BURST.CONTRASTS$kbal_total_est[class_idx]),  NOISE.DECOMP$extrinsic_frac, method = "spearman", exact = FALSE)
DISP.EXTFRAC.COR.CLEAN <- cor.test(abs(BURST.CONTRASTS$disp_total_est[class_idx_clean]), NOISE.DECOMP.CLEAN$extrinsic_frac, method = "spearman", exact = FALSE)
BSIZE.EXTFRAC.COR.CLEAN <- cor.test(abs(BURST.CONTRASTS$bsize_total_est[class_idx_clean]), NOISE.DECOMP.CLEAN$extrinsic_frac, method = "spearman", exact = FALSE)
KBAL.EXTFRAC.COR.CLEAN  <- cor.test(abs(BURST.CONTRASTS$kbal_total_est[class_idx_clean]),  NOISE.DECOMP.CLEAN$extrinsic_frac, method = "spearman", exact = FALSE)

DISP.EXTFRAC.COR;       BSIZE.EXTFRAC.COR;       KBAL.EXTFRAC.COR
DISP.EXTFRAC.COR.CLEAN; BSIZE.EXTFRAC.COR.CLEAN; KBAL.EXTFRAC.COR.CLEAN

# Checkpoint
save(NOISE.DECOMP, NOISE.DECOMP.CLEAN, NOISE.DECOMP.NOAMBIG, NOISE.DECOMP.CLEAN.NOAMBIG, AMBIG.GENES,
     EXTFRAC.BY.CLASS, EXTFRAC.BY.CLASS.CLEAN, ANOVA.BY.CLASS, ANOVA.BY.CLASS.CLEAN,
     DISP.EXTFRAC.COR, BSIZE.EXTFRAC.COR, KBAL.EXTFRAC.COR,
     DISP.EXTFRAC.COR.CLEAN, BSIZE.EXTFRAC.COR.CLEAN, KBAL.EXTFRAC.COR.CLEAN,
     file = ckpt_path(5))

console_start(6)
set.seed(SEED.SECTION + 6)
##############################################################################
## 6. PROMOTER ARCHITECTURE                                                 ##
##############################################################################
# Three sequence-based features: a position frequency matrix (Bucher
# 1990) score for the TATA box, the longest poly(dA:dT) tract, and
# predicted nucleosome occupancy from NuPoP (Xi et al. 2010) 

## 6.1 Genomes, annotations, and per-species promoter scores
# Promoters are defined as the sequence immediately upstream of each gene's start codon, 
# up to PROM.MAX.BP or the distance to the nearest neighboring gene,
# whichever is shorter.
PROM.MAX.BP <- 300
PROM.MIN.BP <- 50

GENOME.SC <- read_genome_fasta(file.path(GENOME.DIR, "S.cerevisiae_YPS1000_V3.2.fasta"))
GENOME.SE <- read_genome_fasta(file.path(GENOME.DIR, "S.eubayanus_CBS12357^T_V3.2.fasta"))
GENES.SC  <- read_gff_genes(file.path(GENOME.DIR, "S.cerevisiae_YPS1000_V3.2.gff"))
GENES.SE  <- read_gff_genes(file.path(GENOME.DIR, "S.eubayanus_CBS12357^T_V3.2.gff"))

# Mitochondrial genes are excluded
MITO.PATTERN <- "(^|_)(chr)?(mt|mito|mitochondrion|mitochondrial)$"
GENES.SC <- GENES.SC[!grepl(MITO.PATTERN, GENES.SC$seqid, ignore.case = TRUE), ]
GENES.SE <- GENES.SE[!grepl(MITO.PATTERN, GENES.SE$seqid, ignore.case = TRUE), ]

PROM.SC <- extract_promoters(GENOME.SC, GENES.SC, max_bp = PROM.MAX.BP, min_bp = PROM.MIN.BP)
PROM.SE <- extract_promoters(GENOME.SE, GENES.SE, max_bp = PROM.MAX.BP, min_bp = PROM.MIN.BP)
cat(sprintf("Sc: %d of %d promoters extended past the neighbor boundary to reach %d bp\n", sum(attr(PROM.SC, "extended")), length(PROM.SC), PROM.MIN.BP))
cat(sprintf("Se: %d of %d promoters extended past the neighbor boundary to reach %d bp\n", sum(attr(PROM.SE, "extended")), length(PROM.SE), PROM.MIN.BP))

SCORE.SC <- score_promoters(PROM.SC)
SCORE.SE <- score_promoters(PROM.SE)

# NuPoP occupancy
# NuPoP runs on the cluster. The inputs carry each species' chromosomes
# and promoter coordinates.
NUPOP.INPUTS.SC <- nupop_cluster_inputs(GENOME.SC, PROM.SC)
NUPOP.INPUTS.SE <- nupop_cluster_inputs(GENOME.SE, PROM.SE)

## ---- Cluster round trip: Rscript nupop_occupancy.R ----
## Reads nupop_inputs.rda (saved below), writes nupop_output.rda (NUPOP.OCC.SC, NUPOP.OCC.SE)
save(NUPOP.INPUTS.SC, NUPOP.INPUTS.SE, file = file.path(INPUT.DIR, "nupop_inputs.rda"))
load(file.path(OUTPUT.DIR, "nupop_output.rda"))
## ---- end cluster round trip ----
OCC.SC <- score_promoters_nupop(PROM.SC, NUPOP.OCC.SC)
OCC.SE <- score_promoters_nupop(PROM.SE, NUPOP.OCC.SE)
attr(OCC.SC, "failed_regions"); attr(OCC.SE, "failed_regions")
SCORE.SC <- merge(SCORE.SC, OCC.SC, by = "gene")
SCORE.SE <- merge(SCORE.SE, OCC.SE, by = "gene")

## 6.2 Validation: does each feature associate with dispersion?
# Uses each species' own allele within the hybrid (SPLIT.FITS$HYC.SC.N/
# HYC.SE.N, Section 2.2). Each feature is tested against dispersion (DISP = phi) with
# mean expression (MU) as the covariate. Burst size is not tested separately: with MU as
# the covariate, log BSIZE = log MU + log DISP makes the BSIZE test the DISP test.
TATA.SC      <- setNames(SCORE.SC$tata_score, SCORE.SC$gene)
TATA.SE      <- setNames(SCORE.SE$tata_score, SCORE.SE$gene)
POLYAT.SC    <- setNames(SCORE.SC$polyat_len, SCORE.SC$gene)
POLYAT.SE    <- setNames(SCORE.SE$polyat_len, SCORE.SE$gene)
OCC.SC.SCORE <- setNames(SCORE.SC$occ_score,  SCORE.SC$gene)
OCC.SE.SCORE <- setNames(SCORE.SE$occ_score,  SCORE.SE$gene)

NOISE.VALIDATE <- rbind(
  cbind(species = "Sc", parameter = "disp", architecture_noise_check(SPLIT.FITS$HYC.SC.N, TATA.SC,      "TATA score",                   response = "DISP")),
  cbind(species = "Sc", parameter = "disp", architecture_noise_check(SPLIT.FITS$HYC.SC.N, POLYAT.SC,    "poly(dA:dT) length",           response = "DISP")),
  cbind(species = "Sc", parameter = "disp", architecture_noise_check(SPLIT.FITS$HYC.SC.N, OCC.SC.SCORE, "nucleosome occupancy (NuPoP)", response = "DISP")),
  cbind(species = "Se", parameter = "disp", architecture_noise_check(SPLIT.FITS$HYC.SE.N, TATA.SE,      "TATA score",                   response = "DISP")),
  cbind(species = "Se", parameter = "disp", architecture_noise_check(SPLIT.FITS$HYC.SE.N, POLYAT.SE,    "poly(dA:dT) length",           response = "DISP")),
  cbind(species = "Se", parameter = "disp", architecture_noise_check(SPLIT.FITS$HYC.SE.N, OCC.SE.SCORE, "nucleosome occupancy (NuPoP)", response = "DISP")))
print(NOISE.VALIDATE)

## 6.3 Between-species divergence in architecture

## Merges Sc and Se promoter scores on gene identity (inner join: genes
## present in both tables, whether or not their scores are NA) and adds the
## between-species shift (Se minus Sc) in each feature. Columns carry _sc/_se
## suffixes, including tata_motif and polyat_tract, the best-matching
## sequences. tata_pos_delta and polyat_pos_delta give the shift in where
## each best match sits (bp upstream of the ATG): a large score or length
## shift with a small position shift points to a substitution at about the
## same site, while a large position shift with a small score or length
## shift is more consistent with an indel moving a similar element, or a
## jump to a different site. Both score tables must already carry the
## occ_score column (merge score_promoters_nupop()'s output first).
##
## occ_delta is the raw occupancy shift. occ_access_delta flips its sign
## so that a positive value means more accessible for all three features: a
## higher TATA score or longer poly(dA:dT) tract and a lower occupancy all
## mean a more open promoter. The direction tests, concordance bins and
## candidate tables (analysis.R Sections 6.2 to 6.5) use occ_access_delta
## for this reason.
# Per-gene promoter divergence between the species, merged on gene identity
ARCH <- local({
  sc_scores <- SCORE.SC
  se_scores <- SCORE.SE
  m <- merge(sc_scores, se_scores, by = "gene", suffixes = c("_sc", "_se"))
  m$tata_delta        <- m$tata_score_se - m$tata_score_sc
  m$tata_pos_delta    <- m$tata_pos_se   - m$tata_pos_sc
  m$polyat_delta      <- m$polyat_len_se - m$polyat_len_sc
  m$polyat_pos_delta  <- m$polyat_pos_se - m$polyat_pos_sc
  m$occ_delta         <- m$occ_score_se  - m$occ_score_sc
  m$occ_access_delta  <- -m$occ_delta
  m
})
ARCH <- ARCH[match(BURST.CONTRASTS$gene, ARCH$gene), ]

## 6.4 Directional concordance: does the promoter shift point the right way? (dispersion primary, burst size secondary)
# Tests whether the allele with the stronger promoter feature carries the predicted noise
# direction, across all three features (promoter_direction_test()). Dispersion is the
# primary, prespecified test: sign(delta) = -sign(disp_cis_est), since a stronger TATA box or
# longer poly(dA:dT) tract goes with higher DISP (Section 6.2). Burst size is the secondary test,
# sign(delta) = -sign(bsize_cis_est), from log BSIZE = log MU + log DISP: a feature
# raising DISP at fixed mean moves BSIZE the same way. The bsize test follows from the
# disp prediction and is read with the mean contrast in mind. Frequency-size balance (kbal) has no independent
# prediction and is not tested (.PROMOTER_PREDICTED_SIGN).
PROM.DIRECTION.TEST.DISP <- promoter_direction_test(BURST.CONTRASTS, ARCH, REG.VEC$disp, quantity = "disp")
PROM.DIRECTION.TEST.BSIZE <- promoter_direction_test(BURST.CONTRASTS, ARCH, REG.VEC$bsize, quantity = "bsize")
print(PROM.DIRECTION.TEST.DISP)
print(PROM.DIRECTION.TEST.BSIZE)

# Does concordance rise toward the largest promoter shifts? Bins the
# same gene set by |delta| magnitude and checks whether concordance
# rises from the smallest bin toward the largest, for dispersion
# (primary) and burst size (predicted sign flipped)
TATA.CONCORD.BINS.DISP   <- concordance_by_magnitude(ARCH$tata_delta,        BURST.CONTRASTS$disp_cis_est, REG.VEC$disp, quantity = "disp")
POLYAT.CONCORD.BINS.DISP <- concordance_by_magnitude(ARCH$polyat_delta,      BURST.CONTRASTS$disp_cis_est, REG.VEC$disp, quantity = "disp")
OCC.CONCORD.BINS.DISP    <- concordance_by_magnitude(ARCH$occ_access_delta,  BURST.CONTRASTS$disp_cis_est, REG.VEC$disp, quantity = "disp")
TATA.CONCORD.BINS.BSIZE   <- concordance_by_magnitude(ARCH$tata_delta,        BURST.CONTRASTS$bsize_cis_est, REG.VEC$bsize, quantity = "bsize")
POLYAT.CONCORD.BINS.BSIZE <- concordance_by_magnitude(ARCH$polyat_delta,      BURST.CONTRASTS$bsize_cis_est, REG.VEC$bsize, quantity = "bsize")
OCC.CONCORD.BINS.BSIZE    <- concordance_by_magnitude(ARCH$occ_access_delta,  BURST.CONTRASTS$bsize_cis_est, REG.VEC$bsize, quantity = "bsize")
cat("\n-- TATA score: concordance by magnitude, dispersion --\n")
print(TATA.CONCORD.BINS.DISP)
cat("\n-- poly(dA:dT) length: concordance by magnitude, dispersion --\n")
print(POLYAT.CONCORD.BINS.DISP)
cat("\n-- nucleosome occupancy (NuPoP): concordance by magnitude, dispersion --\n")
print(OCC.CONCORD.BINS.DISP)
cat("\n-- TATA score: concordance by magnitude, burst size (predicted sign flipped) --\n")
print(TATA.CONCORD.BINS.BSIZE)
cat("\n-- poly(dA:dT) length: concordance by magnitude, burst size (predicted sign flipped) --\n")
print(POLYAT.CONCORD.BINS.BSIZE)
cat("\n-- nucleosome occupancy (NuPoP): concordance by magnitude, burst size (predicted sign flipped) --\n")
print(OCC.CONCORD.BINS.BSIZE)

fig_pdf("extra/S_promoter_concordance_by_magnitude.pdf", 13, 9)
par(mfrow = c(2, 3))
plot_concordance_by_magnitude(TATA.CONCORD.BINS.DISP,   main = "TATA (dispersion)")
plot_concordance_by_magnitude(POLYAT.CONCORD.BINS.DISP, main = "poly(dA:dT) (dispersion)")
plot_concordance_by_magnitude(OCC.CONCORD.BINS.DISP,    main = "nucleosome occupancy (dispersion)")
plot_concordance_by_magnitude(TATA.CONCORD.BINS.BSIZE,   main = "TATA (burst size, sign flipped)")
plot_concordance_by_magnitude(POLYAT.CONCORD.BINS.BSIZE, main = "poly(dA:dT) (burst size, sign flipped)")
plot_concordance_by_magnitude(OCC.CONCORD.BINS.BSIZE,    main = "nucleosome occupancy (burst size, sign flipped)")
dev.off()

## 6.5 Candidate genes (dispersion, burst size)
# Intersects a significant cis component of divergence (the Cis, Cis + trans
# and Opposing groups, .CIS_CLASSES) with a large shift in a promoter feature,
# ranked by |<quantity>_cis_est|. The concordant column follows the predicted sign of each quantity
# (dispersion and burst size: both opposite in sign to the cis estimate).
PROM.NOISE.CANDIDATES.DISP <- promoter_noise_candidates(BURST.CONTRASTS, PR, ARCH, REG.VEC$disp, quantity = "disp")
PROM.NOISE.CANDIDATES.BSIZE <- promoter_noise_candidates(BURST.CONTRASTS, PR, ARCH, REG.VEC$bsize, quantity = "bsize")
write.csv(PROM.NOISE.CANDIDATES.DISP$tata,   file.path(TABLE.DIR, "tata_disp_candidates.csv"),   row.names = FALSE)
write.csv(PROM.NOISE.CANDIDATES.DISP$polyat, file.path(TABLE.DIR, "polyat_disp_candidates.csv"), row.names = FALSE)
write.csv(PROM.NOISE.CANDIDATES.DISP$occ,    file.path(TABLE.DIR, "occ_disp_candidates.csv"),    row.names = FALSE)
write.csv(PROM.NOISE.CANDIDATES.BSIZE$tata,   file.path(TABLE.DIR, "tata_bsize_candidates.csv"),   row.names = FALSE)
write.csv(PROM.NOISE.CANDIDATES.BSIZE$polyat, file.path(TABLE.DIR, "polyat_bsize_candidates.csv"), row.names = FALSE)
write.csv(PROM.NOISE.CANDIDATES.BSIZE$occ,    file.path(TABLE.DIR, "occ_bsize_candidates.csv"),    row.names = FALSE)

# Checkpoint
save(SCORE.SC, SCORE.SE, ARCH, NOISE.VALIDATE,
     PROM.DIRECTION.TEST.DISP, PROM.DIRECTION.TEST.BSIZE,
     TATA.CONCORD.BINS.DISP, POLYAT.CONCORD.BINS.DISP, OCC.CONCORD.BINS.DISP,
     TATA.CONCORD.BINS.BSIZE, POLYAT.CONCORD.BINS.BSIZE, OCC.CONCORD.BINS.BSIZE,
     PROM.NOISE.CANDIDATES.DISP, PROM.NOISE.CANDIDATES.BSIZE,
     file = ckpt_path(6))

console_start(7)
set.seed(SEED.SECTION + 7)
##############################################################################
## 7. BROAD CELLULAR DIFFERENCES IN EXPRESSION AND REGULATION               ##
##############################################################################
## 7.1 Build Seurat objects
# Combines the parental and hybrid count matrices into merged matrices
# for joint clustering (PARENT, HYBRID, MERGE), with a per-sample
# prefix on cell names so no two samples share a column name once
# combined.
# The seven datasets (single samples, then the combined sets) share one pipeline below; YSC, HVG, PCS,
# RES.SWEEP and BOOT hold their Seurat object, variable-feature elbow, retained PCs, resolution sweep and
# bootstrap-validated clustering, each as a list named by dataset.
DS.NAMES   <- c("MIX.SC", "MIX.SE", "HYB.SC", "HYB.SE", "PARENT", "HYBRID", "MERGE")
DS.LABELS  <- c(MIX.SC = "Sc parent", MIX.SE = "Se parent", HYB.SC = "Hybrid, Sc allele", HYB.SE = "Hybrid, Se allele",
                PARENT = "Both parents combined", HYBRID = "Hybrid combined", MERGE = "All four merged")
YSC <- list()
MIX.SC.M <- MIX.SC; colnames(MIX.SC.M) <- paste0("MIXSC_", colnames(MIX.SC.M))
MIX.SE.M <- MIX.SE; colnames(MIX.SE.M) <- paste0("MIXSE_", colnames(MIX.SE.M))
HYB.SC.M <- HYB.SC; colnames(HYB.SC.M) <- paste0("HYBSC_", colnames(HYB.SC.M))
HYB.SE.M <- HYB.SE; colnames(HYB.SE.M) <- paste0("HYBSE_", colnames(HYB.SE.M))
HYBRID <- cbind(HYB.SC.M,HYB.SE.M)
PARENT <- cbind(MIX.SC.M,MIX.SE.M)
MERGE <- cbind(PARENT,HYBRID)

# Convert a count matrix to a Seurat-ready sparse matrix with dash-
# delimited feature names.
YSC$MIX.SC <- CreateSeuratObject(counts = to_seurat_counts(MIX.SC))
YSC$MIX.SE <- CreateSeuratObject(counts = to_seurat_counts(MIX.SE))
YSC$HYB.SC <- CreateSeuratObject(counts = to_seurat_counts(HYB.SC))
YSC$HYB.SE <- CreateSeuratObject(counts = to_seurat_counts(HYB.SE))

YSC$PARENT <- CreateSeuratObject(counts = to_seurat_counts(PARENT)); YSC.cells <- Cells(YSC$PARENT)
Idents(object = YSC$PARENT, cells = YSC.cells[1:ncol(MIX.SC)]) <- "Sc Parent"
Idents(object = YSC$PARENT, cells = YSC.cells[(1+ncol(MIX.SC)):(ncol(MIX.SC)+ncol(MIX.SE))]) <- "Se Parent"

YSC$HYBRID <- CreateSeuratObject(counts = to_seurat_counts(HYBRID)); YSC.cells <- Cells(YSC$HYBRID)
Idents(object = YSC$HYBRID, cells = YSC.cells[1:ncol(HYB.SC)]) <- "Sc Hybrid"
Idents(object = YSC$HYBRID, cells = YSC.cells[(1+ncol(HYB.SC)):(ncol(HYB.SC)+ncol(HYB.SE))]) <- "Se Hybrid"

YSC$MERGE <- CreateSeuratObject(counts = to_seurat_counts(MERGE)); YSC.cells <- Cells(YSC$MERGE)
Idents(object = YSC$MERGE, cells = YSC.cells[1:ncol(MIX.SC)]) <- "Sc Parent"
Idents(object = YSC$MERGE, cells = YSC.cells[(1+ncol(MIX.SC)):(ncol(MIX.SC)+ncol(MIX.SE))]) <- "Se Parent"
Idents(object = YSC$MERGE, cells = YSC.cells[(1+ncol(MIX.SC)+ncol(MIX.SE)):(ncol(MIX.SC)+ncol(MIX.SE)+ncol(HYB.SC))]) <- "Sc Hybrid"
Idents(object = YSC$MERGE, cells = YSC.cells[(1+ncol(MIX.SC)+ncol(MIX.SE)+ncol(HYB.SC)):(ncol(MIX.SC)+ncol(MIX.SE)+ncol(HYB.SC)+ncol(HYB.SE))]) <- "Se Hybrid"

## 7.2 Normalize, select features, and reduce dimensionality
# Log-normalize each dataset, select variable features by a
# data-driven elbow on the ranked standardized-variance curve, scale,
# and run PCA. MIN.CLUSTER.CELLS is the minimum number of cells any
# cluster may contain in the resolution sweep and bootstrap steps that follow.
MIN.CLUSTER.CELLS <- 50

PREP <- lapply(setNames(DS.NAMES, DS.NAMES), function(d) prepare_dataset(YSC[[d]], d, rownames(YSC$MERGE), FIGURE.DIR))
YSC <- lapply(PREP, `[[`, "obj")
HVG <- lapply(PREP, `[[`, "hvg")

# Number of PCs to retain per dataset (elbow_pcs()): the elbow of the ranked percent-variance curve.
ELBOW.INPUTS <- lapply(YSC, elbow_pcs)
PCS <- sapply(ELBOW.INPUTS, `[[`, "pcs")

fig_pdf("extra/S_pca_elbow.pdf", 6, 5)
for (nm in names(ELBOW.INPUTS)) {
  e <- ELBOW.INPUTS[[nm]]
  plot_df <- data.frame(pct = e$pct, cumu = e$cumu, rank = seq_along(e$pct))
  print(ggplot(plot_df, aes(cumu, pct, label = rank, color = rank > e$pcs)) +
    geom_text() +
    scale_color_manual(values = c("TRUE" = COLOR.GREY[["mid"]], "FALSE" = COLOR.ACCENT), name = "beyond chosen PCs") +
    geom_vline(xintercept = 90, color = COLOR.GREY[["mid"]]) +
    geom_hline(yintercept = min(e$pct[e$pct > 5]), color = COLOR.GREY[["mid"]]) +
    ggtitle(nm) +
    theme_bw())
}
dev.off()

## 7.3 Cluster each dataset
# Clusters cells in PCA space restricted to the retained dimensions, at
# the coarsest resolution within tolerance of the observed maximum
# silhouette (sweep_cluster_resolution()), checks bootstrap stability
# against the sweep's highest-silhouette plateau
# (cluster_stability.R on the cluster), and keeps whichever candidate
# has the higher bootstrap mean ARI as the final clustering.
RES.SWEEP <- lapply(setNames(DS.NAMES, DS.NAMES), cluster_dataset, ysc = YSC, pcs = PCS, labels = DS.LABELS,
                    min_cells = MIN.CLUSTER.CELLS, figure_dir = FIGURE.DIR)
YSC <- lapply(RES.SWEEP, `[[`, "obj")

## ---- Cluster execution of the stability bootstrap (Section 7.3) ----
## CSTAB.INPUTS packages everything cluster_stability.R needs. For each dataset it records the
## candidate resolutions (chosen, plus the coarsest point of the highest-silhouette plateau), the
## reference partition at each candidate (computed here on the fitted neighbor graph, so the local and
## cluster sides share one labelling), sparse counts, and the pre-drawn resample matrix. key
## fingerprints the inputs so the returning output can be matched to them.
# Stability bootstrap on the cluster. The sweeps above fix the
# candidate resolutions and reference partitions. cluster_stability.R
# refits every replicate in parallel, picks each dataset's final
# resolution by bootstrap mean ARI, and runs the Section 7.4 marker
# enrichment on the four single datasets at that final resolution.
N.CLUSTER.BOOT <- 500; SEED.CLUSTER.BOOT <- 1
CSTAB.INPUTS <- local({
  sweeps <- RES.SWEEP
  counts <- setNames(mget(DS.NAMES), DS.NAMES)
  nfeatures <- sapply(HVG, `[[`, "n_features")
  dims_n <- PCS
  B <- N.CLUSTER.BOOT
  seed <- SEED.CLUSTER.BOOT
  metric <- "manhattan"
  ds <- names(sweeps)
  tasks <- do.call(rbind, lapply(ds, stability_task_rows, sweeps = sweeps))
  tasks$task <- sprintf("%s@%.2f", tasks$dataset, tasks$res)
  ref <- setNames(lapply(seq_len(nrow(tasks)), function(k) Idents(FindClusters(sweeps[[tasks$dataset[k]]]$obj, resolution = tasks$res[k], verbose = FALSE))), tasks$task)
  data <- setNames(lapply(ds, stability_dataset_inputs, counts = counts, dims_n = dims_n, metric = metric, nfeatures = nfeatures, sweeps = sweeps), ds)
  ## ---- Cluster-stability bootstrap ----
  ## A stable partition survives resampling of the cells. Each replicate
  ## resamples cells with replacement from the raw count matrix (a fitted
  ## Seurat object cannot represent a cell drawn twice), builds a fresh
  ## Seurat object with uniquified barcodes, and reruns Normalize /
  ## FindVariableFeatures / Scale / PCA / Neighbors / Clusters at the SAME
  ## nfeatures, dims, resolution and metric as the original fit, so the
  ## comparison isolates sampling variation. The resampled clustering is
  ## compared with the original labels of the same resampled cells (in draw
  ## order) by adjusted Rand index. A high mean ARI means the partition is
  ## reproducible rather than a boundary Louvain draws through continuous
  ## variation; a low or widely spread ARI marks the practical resolution
  ## limit for the dataset's cell count.
  ##
  ## Every resample is drawn up front, one matrix per dataset, from one seeded stream (boot_resample_matrix()).
  ## Fixing the draws before any Seurat call keeps each replicate an independent resample, and the same
  ## matrix serves every candidate resolution of a dataset, so the resolution comparison is paired.
  idx <- setNames(lapply(ds, boot_resample_matrix, B = B, counts = counts, seed = seed), ds)
  key <- list(tasks = tasks, cells = lapply(counts, colnames), B = B, seed = seed)
  list(tasks = tasks, ref = ref, data = data, idx = idx, key = key)
})
MARKER.DS <- c("MIX.SC", "MIX.SE", "HYB.SC", "HYB.SE")
CSTAB.MARKER.OBJS <- lapply(YSC[MARKER.DS], diet_for_markers)
KEGG.DATA <- kegg_local("sce")

## ---- Cluster round trip: Rscript cluster_stability.R ----
## Reads cluster_stability_inputs.rda (saved below), writes
## cluster_stability_output.rda (CSTAB.ARI, CSTAB.MARKERS, CSTAB.KEY)
save(CSTAB.INPUTS, CSTAB.MARKER.OBJS, DS.LABELS, KEGG.DATA, file = file.path(INPUT.DIR, "cluster_stability_inputs.rda"))

## Loads the cluster output and checks its key against the inputs. For each dataset the loop below then
## prints the bootstrap comparison table (assembled by assemble_cluster_stability()) and, if the
## bootstrap-validated final resolution differs from the one the resolution sweep chose, a note naming
## the override and the bootstrap mean ARI at each, so the switch is traceable in the log rather than
## silent.
load_cluster_output(file.path(OUTPUT.DIR, "cluster_stability_output.rda"), "cluster_stability.R")   # CSTAB.ARI, CSTAB.MARKERS, CSTAB.KEY
check_cluster_key(CSTAB.KEY, CSTAB.INPUTS$key, "cluster_stability_output.rda", "cluster_stability.R")
## ---- end cluster round trip ----
BOOT <- list()
for (d in DS.NAMES) {
  boot <- assemble_cluster_stability(CSTAB.INPUTS, CSTAB.ARI, d, RES.SWEEP[[d]]$obj)
  local({
    label <- DS.LABELS[[d]]
    cat(sprintf("%s: bootstrap comparison across candidate resolutions\n", label)); print(boot$table)
    chosen_row <- boot$table[boot$table$role == "chosen", ]
    if (boot$final_res != chosen_row$res) {
      final_ari <- boot$table$boot_mean_ari[boot$table$res == boot$final_res]
      cat(sprintf("%s: switching to resolution %.2f (bootstrap mean ARI %.3f vs %.3f at the originally chosen %.2f)\n",
                  label, boot$final_res, final_ari, chosen_row$boot_mean_ari, chosen_row$res))
    }
  })
  BOOT[[d]] <- boot
  YSC[[d]] <- boot$final_obj
}

## Robustness check on the annoy.metric choice. Clusters the same retained PCs under each of two metrics
## at the same resolution and records both partitions plus the adjusted Rand index between them. A high ARI means the metric does not change which cells
## group together and either is defensible; a low ARI makes the metric a
## decision to state and justify in Methods.
METRIC.CHECK.MIX.SC <- local({
  obj <- YSC$MIX.SC
  dims <- 1:PCS[["MIX.SC"]]
  resolution <- BOOT$MIX.SC$final_res
  metrics <- c("manhattan", "euclidean")
  cl <- lapply(metrics, metric_clusters, dims = dims, obj = obj, resolution = resolution)
  names(cl) <- metrics
  list(clusters = cl, ari = adjustedRandIndex(as.integer(cl[[1]]), as.integer(cl[[2]])))
})
cat(sprintf("Sc parent: Manhattan vs Euclidean ARI = %.3f\n", METRIC.CHECK.MIX.SC$ari))

fig_pdf("extra/S_umap_clustering_checks.pdf", 6, 5)
UMAP.TITLES <- c(MIX.SC = "Sc parent (mono-culture)", MIX.SE = "Se parent (mono-culture)", HYB.SC = "Hybrid, Sc allele counts",
                 HYB.SE = "Hybrid, Se allele counts", PARENT = "Both parents combined (Sc + Se)",
                 HYBRID = "Hybrid, both allele views combined", MERGE = "All four samples merged, clusters")
for (d in DS.NAMES) YSC[[d]] <- umap_dataset(YSC[[d]], PCS[[d]], UMAP.TITLES[[d]])
dev.off()

## 7.4 Cluster composition: identity, marker enrichment, and consistency
# Identifies which cells belong to which cluster within each dataset,
# tests what distinguishes each cluster from the rest of its own
# dataset by marker gene GO/KEGG enrichment, and checks how consistent
# clustering is between the hybrid allele views and their corresponding
# parents.
YSC.IDENTS <- as.numeric(Idents(YSC$MERGE)) - 1
SC.PAR.ID  <- 1:(ncol(MIX.SC))
SE.PAR.ID  <- (1+ncol(MIX.SC)):(ncol(MIX.SC)+ncol(MIX.SE))
SC.HYB.ID  <- (1+ncol(MIX.SC)+ncol(MIX.SE)):(ncol(MIX.SC)+ncol(MIX.SE)+ncol(HYB.SC))
SE.HYB.ID  <- (1+ncol(MIX.SC)+ncol(MIX.SE)+ncol(HYB.SC)):(ncol(MIX.SC)+ncol(MIX.SE)+ncol(HYB.SC)+ncol(HYB.SE))

## Cluster ids holding at least MIN.CLUSTER.CELLS of each dataset's cells
BIG.CLUSTERS <- lapply(list(SC.PAR = SC.PAR.ID, SE.PAR = SE.PAR.ID, SC.HYB = SC.HYB.ID, SE.HYB = SE.HYB.ID),
                       function(id) { tab <- table(YSC.IDENTS[id]); as.integer(names(tab)[tab >= MIN.CLUSTER.CELLS]) })
SC.PAR.CLUSTERS <- BIG.CLUSTERS$SC.PAR; SE.PAR.CLUSTERS <- BIG.CLUSTERS$SE.PAR
SC.HYB.CLUSTERS <- BIG.CLUSTERS$SC.HYB; SE.HYB.CLUSTERS <- BIG.CLUSTERS$SE.HYB
cat(sprintf("Clusters with at least %d cells, by dataset:\n", MIN.CLUSTER.CELLS))
cat("Sc parent:", SC.PAR.CLUSTERS, "\nSe parent:", SE.PAR.CLUSTERS, "\nHybrid Sc allele:", SC.HYB.CLUSTERS, "\nHybrid Se allele:", SE.HYB.CLUSTERS, "\n")

RES.MIX.SC <- CSTAB.MARKERS$MIX.SC
plot_cluster_marker_enrichment(RES.MIX.SC, "Sc parent", file.path(FIGURE.DIR, "extra/S_mix_sc_cluster_marker_enrichment.pdf"))

RES.MIX.SE <- CSTAB.MARKERS$MIX.SE
plot_cluster_marker_enrichment(RES.MIX.SE, "Se parent", file.path(FIGURE.DIR, "extra/S_mix_se_cluster_marker_enrichment.pdf"))

RES.HYB.SC <- CSTAB.MARKERS$HYB.SC
plot_cluster_marker_enrichment(RES.HYB.SC, "Hybrid, Sc allele", file.path(FIGURE.DIR, "extra/S_hyb_sc_cluster_marker_enrichment.pdf"))

RES.HYB.SE <- CSTAB.MARKERS$HYB.SE
plot_cluster_marker_enrichment(RES.HYB.SE, "Hybrid, Se allele", file.path(FIGURE.DIR, "extra/S_hyb_se_cluster_marker_enrichment.pdf"))

# Pseudobulk correlation of each hybrid-allele cluster against each
# corresponding parent cluster. The parents were grown in one culture and the
# hybrid in another, so a hybrid cluster that matches no parental cluster can
# reflect the culture as well as the genotype (Methods Appendix E).
cat("Hybrid against parental clusters: the two come from different cultures, so their differences include the culture.\n")
fig_pdf("extra/S_sc_hybrid_cluster_consistency_scatter.pdf", 4*length(SC.HYB.CLUSTERS), 4*length(SC.PAR.CLUSTERS))
par(mfrow=c(length(SC.PAR.CLUSTERS), length(SC.HYB.CLUSTERS)))
for (pc in SC.PAR.CLUSTERS) for (hc in SC.HYB.CLUSTERS) {
  x <- rowSums(MIX.SC[,YSC.IDENTS[SC.PAR.ID] == pc]); y <- rowSums(HYB.SC[,YSC.IDENTS[SC.HYB.ID] == hc])
  plot(x, y, pch=19,cex=0.8,xlab=paste("Sc Cluster", pc),ylab=paste("Sc Hyb Cluster", hc))
  cat(sprintf("Sc cluster %d vs Sc hybrid cluster %d: cor = %.3f\n", pc, hc, cor(x, y)))
}
dev.off()

fig_pdf("extra/S_se_hybrid_cluster_consistency_scatter.pdf", 4*length(SE.HYB.CLUSTERS), 4*length(SE.PAR.CLUSTERS))
par(mfrow=c(length(SE.PAR.CLUSTERS), length(SE.HYB.CLUSTERS)))
for (pc in SE.PAR.CLUSTERS) for (hc in SE.HYB.CLUSTERS) {
  x <- rowSums(MIX.SE[,YSC.IDENTS[SE.PAR.ID] == pc]); y <- rowSums(HYB.SE[,YSC.IDENTS[SE.HYB.ID] == hc])
  plot(x, y, pch=19,cex=0.8,xlab=paste("Se Cluster", pc),ylab=paste("Se Hyb Cluster", hc))
  cat(sprintf("Se cluster %d vs Se hybrid cluster %d: cor = %.3f\n", pc, hc, cor(x, y)))
}
dev.off()

# Pseudobulk correlation of each Sc-parent cluster against all of Se,
# identifying which Sc-parent cluster is the species comparison point.
fig_pdf("extra/S_sc_cluster_vs_se_scatter.pdf", 6, 4*length(SC.PAR.CLUSTERS))
par(mfrow=c(length(SC.PAR.CLUSTERS),1))
SC.PAR.VS.SE.COR <- setNames(numeric(length(SC.PAR.CLUSTERS)), SC.PAR.CLUSTERS)
for (pc in SC.PAR.CLUSTERS) {
  x <- rowSums(MIX.SC[,YSC.IDENTS[SC.PAR.ID] == pc]); y <- rowSums(MIX.SE)
  plot(x, y, pch=19,cex=0.8,xlab=paste("Sc Cluster", pc),ylab="Se")
  SC.PAR.VS.SE.COR[as.character(pc)] <- cor(x, y)
  cat(sprintf("Sc cluster %d vs Se (all): cor = %.3f\n", pc, SC.PAR.VS.SE.COR[as.character(pc)]))
}
dev.off()

if (length(SE.PAR.CLUSTERS) == 1 && length(SC.PAR.VS.SE.COR) > 0) {
  SC.SPECIES.CLUSTER <- as.integer(names(SC.PAR.VS.SE.COR)[which.max(SC.PAR.VS.SE.COR)])
  SE.SPECIES.CLUSTER <- SE.PAR.CLUSTERS[1]
} else {
  cat(sprintf("Found %d Se-parent cluster(s) (expected 1); species-cluster identification skipped.\n", length(SE.PAR.CLUSTERS)))
  SC.SPECIES.CLUSTER <- NA_integer_
  SE.SPECIES.CLUSTER <- NA_integer_
}

# Consistent pairing between the Sc-allele and Se-allele hybrid
# clusters: for each Sc-hybrid cluster, the Se-hybrid cluster the same
# cells most often carry, kept as a pair only if that agreement runs
# both ways.
HYB.CROSSTAB <- table(Sc = YSC.IDENTS[SC.HYB.ID], Se = YSC.IDENTS[SE.HYB.ID])
sc_best_se <- apply(HYB.CROSSTAB, 1, function(row) as.integer(names(which.max(row))))
se_best_sc <- apply(HYB.CROSSTAB, 2, function(col) as.integer(names(which.max(col))))
CONSISTENT.PAIRS <- do.call(rbind, lapply(names(sc_best_se), consistent_pair_row, sc_best_se = sc_best_se, se_best_sc = se_best_sc))
N.CONSISTENT.PAIRS <- nrow(CONSISTENT.PAIRS)
cat(sprintf("%d mutually-consistent hybrid cluster pair(s) found. Sc-by-Se hybrid cluster crosstab:\n", N.CONSISTENT.PAIRS))
print(HYB.CROSSTAB)
print(CONSISTENT.PAIRS)

HYBRID.CONSISTENT.CLUSTER.CELLS <- which(mapply(function(sc, se) any(CONSISTENT.PAIRS$sc == sc & CONSISTENT.PAIRS$se == se), YSC.IDENTS[SC.HYB.ID], YSC.IDENTS[SE.HYB.ID]))
cat(sprintf("%d / %d hybrid cells (%.1f%%) fall in a consistent cluster pair\n", length(HYBRID.CONSISTENT.CLUSTER.CELLS), length(SC.HYB.ID), 100*length(HYBRID.CONSISTENT.CLUSTER.CELLS)/length(SC.HYB.ID)))

## 7.5 Within/between-cluster noise partitioning
# Partitions each gene's variance into within- and between-cluster
# components using each dataset's own final clustering, relates the
# within/between ratio to burst kinetics, compares the ratio between
# species, and relates it to the regulatory and dominance classification.
CL.MIX.SC <- Idents(YSC$MIX.SC)[colnames(CONTRAST.MATS$MIX.SC)]
WB.MIX.SC <- within_between_decomp(CONTRAST.MATS$MIX.SC, CONTRAST.EXPOS$MIX.SC, CL.MIX.SC)
cat("Sc parent: cells per cluster\n"); print(WB.MIX.SC$cluster_n)

fig_pdf("extra/S_within_between_hist_MIX.SC.pdf", 6, 5)
WB.HIST.MIX.SC <- plot_within_between_hist(WB.MIX.SC, main = "Sc parent: within/between-cluster variance ratio")
dev.off()
cat(sprintf("Sc parent: within/between ratio, n = %d genes (%d with within = 0), %.1f%% with within > between (ratio > 1)\n",
            WB.HIST.MIX.SC$n, WB.HIST.MIX.SC$n_zero, 100 * WB.HIST.MIX.SC$frac_above_1))

BF.MIX.SC         <- CONTRAST.FITS$MIX.SC
MU.LOG2.MIX.SC    <- setNames(log2(BF.MIX.SC$MU), rownames(BF.MIX.SC))
DISP.LOG2.MIX.SC <- setNames(log2(BF.MIX.SC$DISP), rownames(BF.MIX.SC))
BSIZE.LOG2.MIX.SC <- setNames(log2(BF.MIX.SC$MU * BF.MIX.SC$DISP), rownames(BF.MIX.SC))

fig_pdf("extra/S_within_between_vs_burst_MIX.SC.pdf", 15, 5)
par(mfrow = c(1, 3), mar = c(5, 4.5, 2, 1))
WB.VS.MU.MIX.SC    <- plot_within_between_vs_quantity(WB.MIX.SC, MU.LOG2.MIX.SC,    xlab = "log2(mean)")
WB.VS.DISP.MIX.SC <- plot_within_between_vs_quantity(WB.MIX.SC, DISP.LOG2.MIX.SC, xlab = "log2(dispersion)")
WB.VS.BSIZE.MIX.SC <- plot_within_between_vs_quantity(WB.MIX.SC, BSIZE.LOG2.MIX.SC, xlab = "log2(burst size)")
dev.off()

cat(sprintf("Sc parent: within/between vs mean,       n = %d, Spearman rho = %.3f\n", WB.VS.MU.MIX.SC$n,    WB.VS.MU.MIX.SC$rho))
cat(sprintf("Sc parent: within/between vs dispersion, n = %d, Spearman rho = %.3f\n", WB.VS.DISP.MIX.SC$n, WB.VS.DISP.MIX.SC$rho))
cat(sprintf("Sc parent: within/between vs burst size, n = %d, Spearman rho = %.3f\n", WB.VS.BSIZE.MIX.SC$n, WB.VS.BSIZE.MIX.SC$rho))

CL.MIX.SE <- Idents(YSC$MIX.SE)[colnames(CONTRAST.MATS$MIX.SE)]
WB.MIX.SE <- within_between_decomp(CONTRAST.MATS$MIX.SE, CONTRAST.EXPOS$MIX.SE, CL.MIX.SE)
cat("Se parent: cells per cluster\n"); print(WB.MIX.SE$cluster_n)

fig_pdf("extra/S_within_between_hist_MIX.SE.pdf", 6, 5)
WB.HIST.MIX.SE <- plot_within_between_hist(WB.MIX.SE, main = "Se parent: within/between-cluster variance ratio")
dev.off()
cat(sprintf("Se parent: within/between ratio, n = %d genes (%d with within = 0), %.1f%% with within > between (ratio > 1)\n",
            WB.HIST.MIX.SE$n, WB.HIST.MIX.SE$n_zero, 100 * WB.HIST.MIX.SE$frac_above_1))

BF.MIX.SE         <- CONTRAST.FITS$MIX.SE
MU.LOG2.MIX.SE    <- setNames(log2(BF.MIX.SE$MU), rownames(BF.MIX.SE))
DISP.LOG2.MIX.SE <- setNames(log2(BF.MIX.SE$DISP), rownames(BF.MIX.SE))
BSIZE.LOG2.MIX.SE <- setNames(log2(BF.MIX.SE$MU * BF.MIX.SE$DISP), rownames(BF.MIX.SE))

fig_pdf("extra/S_within_between_vs_burst_MIX.SE.pdf", 15, 5)
par(mfrow = c(1, 3), mar = c(5, 4.5, 2, 1))
WB.VS.MU.MIX.SE    <- plot_within_between_vs_quantity(WB.MIX.SE, MU.LOG2.MIX.SE,    xlab = "log2(mean)")
WB.VS.DISP.MIX.SE <- plot_within_between_vs_quantity(WB.MIX.SE, DISP.LOG2.MIX.SE, xlab = "log2(dispersion)")
WB.VS.BSIZE.MIX.SE <- plot_within_between_vs_quantity(WB.MIX.SE, BSIZE.LOG2.MIX.SE, xlab = "log2(burst size)")
dev.off()

cat(sprintf("Se parent: within/between vs mean,       n = %d, Spearman rho = %.3f\n", WB.VS.MU.MIX.SE$n,    WB.VS.MU.MIX.SE$rho))
cat(sprintf("Se parent: within/between vs dispersion, n = %d, Spearman rho = %.3f\n", WB.VS.DISP.MIX.SE$n, WB.VS.DISP.MIX.SE$rho))
cat(sprintf("Se parent: within/between vs burst size, n = %d, Spearman rho = %.3f\n", WB.VS.BSIZE.MIX.SE$n, WB.VS.BSIZE.MIX.SE$rho))

## Cross-species scatter of within_between_decomp()'s ratio (log10), one
## point per ortholog gene pair, for two datasets whose gene sets are
## already ortholog-matched by name (e.g. MIX.SC vs MIX.SE, both indexed
## by the shared GENES ortholog-pair set built earlier in the pipeline,
## so no additional ortholog mapping is needed here). Spearman rho
## reported on the ratios of every gene with a finite ratio in both datasets, zeros
## included, same rank-based convention used throughout this section; genes with
## a zero ratio in either dataset cannot be placed on the log axes, so they count
## in n and rho but are not drawn.
fig_pdf("extra/S_within_between_cross_species.pdf", 6, 6)
WB.CROSS.SPECIES <- local({
  wb_a <- WB.MIX.SC
  wb_b <- WB.MIX.SE
  lab_a <- "Sc"
  lab_b <- "Se"
  main <- "Within/between ratio: Sc vs Se parent"
  m  <- merge(wb_a$table[, c("gene", "ratio_within_between")], wb_b$table[, c("gene", "ratio_within_between")], by = "gene", suffixes = c("_a", "_b"))
  fin <- is.finite(m$ratio_within_between_a) & is.finite(m$ratio_within_between_b)
  rho <- suppressWarnings(cor(m$ratio_within_between_a[fin], m$ratio_within_between_b[fin], method = "spearman"))
  ok <- fin & m$ratio_within_between_a > 0 & m$ratio_within_between_b > 0
  x   <- log10(m$ratio_within_between_a[ok]); y <- log10(m$ratio_within_between_b[ok])
  plot(x, y, pch = 16, cex = 0.4, col = adjustcolor(COLOR.GREY[["dark"]], 0.38),
       xlab = sprintf("log10(within / between), %s", lab_a), ylab = sprintf("log10(within / between), %s", lab_b), main = main)
  abline(0, 1, lty = 3, col = COLOR.GREY[["mid"]])
  abline(lm(y ~ x), col = COLOR.ACCENT, lty = 2)
  invisible(list(n = sum(fin), rho = rho))
})
dev.off()
cat(sprintf("Within/between ratio, Sc vs Se parent, n = %d genes, Spearman rho = %.3f\n",
            WB.CROSS.SPECIES$n, WB.CROSS.SPECIES$rho))

## Clusters against the program of Section 2.5. If a parent's clusters split its cells along the derepression and stress program, the genes whose mean
## follows the program (large |tau|, the log2 change per log2 unit of the program score, COND.CONTRASTS cslope_<dataset>) carry more between-cluster
## variance. The Spearman correlation of the between-cluster share, between / (within + between) = 1 / (1 + ratio), with |tau| measures that.
WB.VS.PROGRAM <- local({
  rows <- list()
  for (k in c("MIX.SC", "MIX.SE")) {
    wb <- if (k == "MIX.SC") WB.MIX.SC else WB.MIX.SE
    b <- setNames(abs(COND.CONTRASTS[[paste0("cslope_", k)]]), COND.CONTRASTS$gene)
    share <- setNames(1 / (1 + wb$table$ratio_within_between), wb$table$gene)
    g <- intersect(names(share)[is.finite(share)], names(b)[is.finite(b)])
    rows[[k]] <- data.frame(dataset = k, genes = length(g), spearman = suppressWarnings(cor(share[g], b[g], method = "spearman")), row.names = NULL)
  }
  do.call(rbind, rows)
})
cat("Between-cluster share of variance against the gene's program dependence |beta|:\n"); print(WB.VS.PROGRAM, digits = 3, row.names = FALSE)

CLASS.LEVELS <- list(REG = REG.CLASS, DOM = DOM.CLASS)
CLASS.COLORS <- list(REG = COLOR.LIST.1, DOM = COLOR.LIST.2)
for (kind in c("REG", "DOM"))
  for (q in c("mean", "disp", "bsize"))
    report_within_between_by_class(WB.MIX.SC, WB.MIX.SE, CLASS.VEC[[kind]][[q]], BURST.CONTRASTS$gene,
      CLASS.LEVELS[[kind]], CLASS.COLORS[[kind]], "Sc parent", "Se parent",
      sprintf("%s class (%s)", c(REG = "regulatory", DOM = "dominance")[[kind]], QUANTITY.LABEL[[q]]),
      file.path(FIGURE.DIR, sprintf("extra/S_within_between_by_%s_%s_class.pdf", tolower(kind), q)))

## 7.6 Cell-state scores: cell cycle, metabolism and the derepression and stress program
# Scores every cell on the four cell-cycle waves (CELL.CYCLE.CANDIDATES: G1/S, the histone genes of S, G2/M, M/G1; the first 10 markers of each present
# in the data), on three metabolic modules (glycolysis, oxidative phosphorylation, ribosome biogenesis) and on the derepression and stress program that
# Section 2.5 conditions on (STATE.MEMBERS), with the depth-aware z of module_z(): the distance of the log2 module count per unit depth from the group
# median, over the counting SD at the cell's own depth plus the group's biological SD. Groups sequenced to different depths then share one scale. A hybrid
# cell is scored on its summed allele counts, so both allele views carry the cell's state. Each cell's phase is the wave with the highest z.
CYCLE.SETS <- lapply(CELL.CYCLE.CANDIDATES, marker_orfs, present = rownames(MIX.SC))
stopifnot("every cell-cycle wave needs at least 5 marker genes in the data" = all(lengths(CYCLE.SETS) >= 5))
STATE.MODULE.SETS <- c(CYCLE.SETS, list(Glycolysis = go_gene_set("GO:0006096"),   # glycolytic process
                                        OXPHOS     = go_gene_set("GO:0006119"),   # oxidative phosphorylation
                                        RiBi       = go_gene_set("GO:0042254"),   # ribosome biogenesis
                                        Program    = STATE.MEMBERS))              # glucose derepression and induced stress response (Section 2.5)
cat("State modules (marker genes):", paste(sprintf("%s %d", names(STATE.MODULE.SETS), lengths(lapply(STATE.MODULE.SETS, intersect, rownames(MIX.SC)))), collapse = ", "), "\n")
MET.SCORE.NAMES <- paste0(c("Glycolysis", "OXPHOS", "RiBi", "Program"), ".z")
STATE.PROGRAM.Z <- 2.5   # program z above which a cell counts as in the program (check ST1)

# The four datasets that feed CONTRAST.MATS directly; every step below maps over them by name.
COV.DS <- c("MIX.SC", "MIX.SE", "HYB.SC", "HYB.SE")
STATE.Z7 <- list(MIX.SC = module_z_matrix(MIX.SC, EXPO.MIX.SC[colnames(MIX.SC)], STATE.MODULE.SETS),
                 MIX.SE = module_z_matrix(MIX.SE, EXPO.MIX.SE[colnames(MIX.SE)], STATE.MODULE.SETS),
                 HYB.SC = module_z_matrix(HYB.SC + HYB.SE, EXPO.HYB[colnames(HYB.SC)], STATE.MODULE.SETS))
STATE.Z7$HYB.SE <- STATE.Z7$HYB.SC
YSC[COV.DS] <- Map(add_state_scores, YSC[COV.DS], STATE.Z7[COV.DS], DS.LABELS[COV.DS], file.path(FIGURE.DIR, sprintf("extra/S_state_scores_%s.pdf", COV.DS)))

## Clusters named by state: each cluster's phase composition, its share of program cells and its mean module z.
STATE.CLUSTER.TABLE <- do.call(rbind, Map(state_cluster_table, YSC[COV.DS], COV.DS, MoreArgs = list(thr = STATE.PROGRAM.Z)))
print(STATE.CLUSTER.TABLE, digits = 3, row.names = FALSE)
write.csv(STATE.CLUSTER.TABLE, file.path(TABLE.DIR, "cluster_state_table.csv"), row.names = FALSE)

## Which principal components the states follow: Spearman correlation of each dataset's first five PCs (7.2) with every module z. In the Sc parent the
## first PC follows the program (check ST1), so its clusters can split the culture along it.
STATE.PC.COR <- lapply(setNames(COV.DS, COV.DS), function(k) cor(Embeddings(YSC[[k]], "pca")[, 1:5], as.matrix(YSC[[k]][[paste0(names(STATE.MODULE.SETS), ".z")]]), method = "spearman"))
for (k in COV.DS) { cat(sprintf("%s: Spearman correlation of PCs 1 to 5 with the state scores\n", DS.LABELS[[k]])); print(round(STATE.PC.COR[[k]], 2)) }

## How often each culture enters the program (z above STATE.PROGRAM.Z), with Fisher tests between groups. The parents share one culture and the hybrid
## grew in another, so a parent against hybrid difference is a culture-confounded phenotype, not a hybrid effect (Methods Appendix E). Its effect on the
## contrasts is in STATE.FLAG.SUMMARY (Section 2.5).
STATE.PROGRAM.FREQ <- local({
  hi <- c(Pc = sum(STATE.Z7$MIX.SC[, "Program"] > STATE.PROGRAM.Z), Pe = sum(STATE.Z7$MIX.SE[, "Program"] > STATE.PROGRAM.Z), H = sum(STATE.Z7$HYB.SC[, "Program"] > STATE.PROGRAM.Z))
  n  <- c(Pc = nrow(STATE.Z7$MIX.SC), Pe = nrow(STATE.Z7$MIX.SE), H = nrow(STATE.Z7$HYB.SC))
  pairs <- list(c("Pc", "Pe"), c("Pc", "H"), c("Pe", "H"))
  list(freq = data.frame(group = names(n), cells = n, program_cells = hi, pct = 100 * hi / n, row.names = NULL),
       tests = data.frame(comparison = c("Pc vs Pe (same culture)", "Pc vs H (different cultures)", "Pe vs H (different cultures)"),
                          fisher_p = vapply(pairs, function(ab) fisher.test(matrix(c(hi[[ab[1]]], n[[ab[1]]] - hi[[ab[1]]], hi[[ab[2]]], n[[ab[2]]] - hi[[ab[2]]]), 2))$p.value, numeric(1)),
                          row.names = NULL))
})
print(STATE.PROGRAM.FREQ$freq, digits = 3, row.names = FALSE); print(STATE.PROGRAM.FREQ$tests, digits = 3, row.names = FALSE)
cat("Calls that the program carries (Section 2.5):\n"); print(STATE.FLAG.SUMMARY[STATE.FLAG.SUMMARY$flagged > 0, ], digits = 3, row.names = FALSE)

## 7.7 Covariate-noise diagnostic
# Tests whether per-cell NB Pearson residual noise, from the already-
# fit exposure-offset NB model, depends on a cell's cell-cycle position
# (single continuous axis, first PC of the G1/S and G2/M phase z), its metabolic
# state (discrete, joint k-means on the glycolysis, OXPHOS, ribosome biogenesis
# and program z) or its derepression and stress program z, the covariate that
# Section 2.5 conditions every contrast on. Run on the four datasets that feed
# CONTRAST.MATS directly.
CC.AXIS   <- lapply(YSC[COV.DS], cell_cycle_continuum)
MET.STATE <- lapply(YSC[COV.DS], metabolic_state_cluster, score_names = MET.SCORE.NAMES)
PROGRAM.Z <- lapply(YSC[COV.DS], function(o) setNames(o$Program.z, Cells(o)))

COV.DIAG <- Map(covariate_noise_diagnostic, CONTRAST.MATS[COV.DS], CONTRAST.EXPOS[COV.DS], CONTRAST.FITS[COV.DS],
                CC.AXIS, MET.STATE, DS.LABELS[COV.DS], PROGRAM.Z)

fig_pdf("extra/S_covariate_noise_diagnostic.pdf", 9, 4.5)
invisible(Map(plot_covariate_noise_diagnostic, COV.DIAG, DS.LABELS[COV.DS]))
dev.off()

## 7.8 Species composition comparison and confound bound
# Compares Sc and Se parents on the cell-cycle axis and the metabolic and program
# scores (Cohen's d with a descriptive rank-sum test), and multiplies each
# composition difference by the matching 7.7 noise-association effect size to bound the
# expected noise shift, in residual-SD units (bound_sd = |d| x effect size, about rho x d), that a
# composition difference of that size could produce. The bound, not the p-value, is the informative
# output: with thousands of cells any test rejects. Each genome is also compared between its parent and its hybrid allele
# (COMP.BOUND.TRANS), the composition difference that the trans contrast carries. The two hybrid alleles share their cells and so their state scores
# (7.6 scores the cell), so the hybrid needs no Sc against Se comparison: the cis contrast shares the state by construction. Every group's scores are
# centered at its own median, so a comparison between groups measures differences in spread and in the tails, such as a rare program state, and not a
# shift of the typical level, which the species' marker expression would confound.
MET.SCORE <- lapply(YSC[COV.DS], function(o) as.matrix(o[[MET.SCORE.NAMES]]))

CC.SHARED.PARENT <- cell_cycle_continuum_shared(YSC$MIX.SC, YSC$MIX.SE)

COMP.BOUND.PARENT <- species_composition_report(CC.SHARED.PARENT$x1, CC.SHARED.PARENT$x2, MET.SCORE$MIX.SC, MET.SCORE$MIX.SE, COV.DIAG$MIX.SC, COV.DIAG$MIX.SE, "Sc vs Se parent")

# Parent against hybrid, one genome at a time. The parents grew in one culture and the hybrid in another, so these comparisons measure the culture as
# well as the genotype (Methods Appendix E). The trans contrast compares the two cultures, so a difference in cell-state composition between them enters
# trans directly, while the cis contrast compares two alleles in the same cells and shares their state. Each genome is compared in its parent and in its
# hybrid allele (different cells, so the rank-sum test); the hybrid cell's score counts both genomes.
CC.SHARED.GENOME <- list(SC = cell_cycle_continuum_shared(YSC$MIX.SC, YSC$HYB.SC), SE = cell_cycle_continuum_shared(YSC$MIX.SE, YSC$HYB.SE))
COMP.BOUND.TRANS <- rbind(
  species_composition_report(CC.SHARED.GENOME$SC$x1, CC.SHARED.GENOME$SC$x2, MET.SCORE$MIX.SC, MET.SCORE$HYB.SC, COV.DIAG$MIX.SC, COV.DIAG$HYB.SC, "Sc parent vs hybrid Sc allele (different cultures)"),
  species_composition_report(CC.SHARED.GENOME$SE$x1, CC.SHARED.GENOME$SE$x2, MET.SCORE$MIX.SE, MET.SCORE$HYB.SE, COV.DIAG$MIX.SE, COV.DIAG$HYB.SE, "Se parent vs hybrid Se allele (different cultures)"))

fig_pdf("extra/S_species_composition_bound.pdf", 12, 4.5)
par(mfrow = c(1, 3), mar = c(8, 4.5, 3, 1))
barplot(setNames(COMP.BOUND.PARENT$bound_sd, COMP.BOUND.PARENT$axis), las = 2, col = COLOR.GREY[["mid"]], border = NA,
        ylab = "bound on expected noise shift (residual SD units)", main = "Sc vs Se parent")
for (lb in unique(COMP.BOUND.TRANS$label)) { x <- COMP.BOUND.TRANS[COMP.BOUND.TRANS$label == lb, ]
  barplot(setNames(x$bound_sd, x$axis), las = 2, col = COLOR.GREY[["mid"]], border = NA, ylab = "bound on expected noise shift (residual SD units)", main = lb) }
dev.off()

# Checkpoint
save(CC.AXIS, MET.STATE, MET.SCORE, COV.DIAG, CC.SHARED.PARENT, CC.SHARED.GENOME, COMP.BOUND.PARENT, COMP.BOUND.TRANS,
     STATE.MODULE.SETS, STATE.Z7, STATE.CLUSTER.TABLE, STATE.PC.COR, STATE.PROGRAM.FREQ, PROGRAM.Z, WB.VS.PROGRAM,
     file = ckpt_path(7))

console_start(8)
set.seed(SEED.SECTION + 8)
##############################################################################
## 8. GO ENRICHMENT                                                         ##
##############################################################################
# Universe is BURST.CONTRASTS$gene throughout. GO.SIG is the
# sign-test q / class-call threshold used to build every gene set
# below.
GO.SIG  <- 0.05
GO.FDR <- 0.2   # Benjamini-Hochberg cutoff on each enrichment test's adjusted p-value (p.adjust); the Storey q-value is not used

## 8.1 Overall parental divergence: mean, dispersion, burst size
# Baseline sets per quantity: any gene with a significant parent-vs-
# parent difference, split by direction
MEAN.LFC       <- setNames(BURST.CONTRASTS$mean_total_est, BURST.CONTRASTS$gene)
MEAN.LFC       <- MEAN.LFC[is.finite(MEAN.LFC)]      # only genes with a defined parental contrast are ranked
MEAN.ORD       <- sort(MEAN.LFC, decreasing = TRUE)
SIG.MEAN.TOTAL <- setNames(PR$mean_total_q, BURST.CONTRASTS$gene)[names(MEAN.ORD)]
MEAN.SC.UP     <- names(MEAN.ORD)[which(SIG.MEAN.TOTAL < GO.SIG & MEAN.ORD > 0)]
MEAN.SE.UP     <- names(MEAN.ORD)[which(SIG.MEAN.TOTAL < GO.SIG & MEAN.ORD < 0)]

DISP.LFC       <- setNames(BURST.CONTRASTS$disp_total_est, BURST.CONTRASTS$gene)
DISP.LFC       <- DISP.LFC[is.finite(DISP.LFC)]      # only genes with a defined parental contrast are ranked
DISP.ORD       <- sort(DISP.LFC, decreasing = TRUE)
SIG.DISP.TOTAL <- setNames(PR$disp_total_q, BURST.CONTRASTS$gene)[names(DISP.ORD)]
DISP.SC.UP     <- names(DISP.ORD)[which(SIG.DISP.TOTAL < GO.SIG & DISP.ORD > 0)]
DISP.SE.UP     <- names(DISP.ORD)[which(SIG.DISP.TOTAL < GO.SIG & DISP.ORD < 0)]

BSIZE.LFC       <- setNames(BURST.CONTRASTS$bsize_total_est, BURST.CONTRASTS$gene)
BSIZE.LFC       <- BSIZE.LFC[is.finite(BSIZE.LFC)]
BSIZE.ORD       <- sort(BSIZE.LFC, decreasing = TRUE)
SIG.BSIZE.TOTAL <- setNames(PR$bsize_total_q, BURST.CONTRASTS$gene)[names(BSIZE.ORD)]
BSIZE.SC.UP     <- names(BSIZE.ORD)[which(SIG.BSIZE.TOTAL < GO.SIG & BSIZE.ORD > 0)]
BSIZE.SE.UP     <- names(BSIZE.ORD)[which(SIG.BSIZE.TOTAL < GO.SIG & BSIZE.ORD < 0)]

GO.SETS <- list(Mean_Total_Sc  = MEAN.SC.UP,  Mean_Total_Se  = MEAN.SE.UP,
                Disp_Total_Sc = DISP.SC.UP, Disp_Total_Se = DISP.SE.UP,
                Bsize_Total_Sc = BSIZE.SC.UP, Bsize_Total_Se = BSIZE.SE.UP)

## 8.2 Regulatory classes, each split by direction: mean, dispersion,
## burst size, frequency-size balance (the direction of a dispersion class is that of phi, the opposite of burst frequency theta = 1 / phi)
# The classes are tested at the two levels they are built at: each group of the two primary tests (No difference, Cis, Trans, Cis + trans,
# Opposing) and, within it, each resolved sub-label, both by direction (the species whose allele or trans environment is higher;
# build_reg_go_sets()), for each of four quantities.
REG.SETS.MEAN  <- build_reg_go_sets(BURST.CONTRASTS, PR, universe = BURST.CONTRASTS$gene, quantity = "mean",  sig = GO.SIG)
REG.SETS.DISP <- build_reg_go_sets(BURST.CONTRASTS, PR, universe = BURST.CONTRASTS$gene, quantity = "disp", sig = GO.SIG)
REG.SETS.BSIZE <- build_reg_go_sets(BURST.CONTRASTS, PR, universe = BURST.CONTRASTS$gene, quantity = "bsize", sig = GO.SIG)
REG.SETS.KBAL  <- build_reg_go_sets(BURST.CONTRASTS, PR, universe = BURST.CONTRASTS$gene, quantity = "kbal",  sig = GO.SIG)
names(REG.SETS.MEAN)  <- paste0("Mean_",  names(REG.SETS.MEAN))
names(REG.SETS.DISP) <- paste0("Disp_", names(REG.SETS.DISP))
names(REG.SETS.BSIZE) <- paste0("Bsize_", names(REG.SETS.BSIZE))
names(REG.SETS.KBAL)  <- paste0("Kbal_",  names(REG.SETS.KBAL))
GO.SETS <- c(GO.SETS, REG.SETS.MEAN, REG.SETS.DISP, REG.SETS.BSIZE, REG.SETS.KBAL)

## 8.3 Any-cis / any-trans, pooled across class: mean, dispersion,
## burst size, frequency-size balance
ANY.SETS.MEAN  <- c(build_component_go_sets(BURST.CONTRASTS, PR, universe = BURST.CONTRASTS$gene, component = "cis",   quantity = "mean",  sig = GO.SIG),
                    build_component_go_sets(BURST.CONTRASTS, PR, universe = BURST.CONTRASTS$gene, component = "trans", quantity = "mean",  sig = GO.SIG))
ANY.SETS.DISP <- c(build_component_go_sets(BURST.CONTRASTS, PR, universe = BURST.CONTRASTS$gene, component = "cis",   quantity = "disp", sig = GO.SIG),
                    build_component_go_sets(BURST.CONTRASTS, PR, universe = BURST.CONTRASTS$gene, component = "trans", quantity = "disp", sig = GO.SIG))
ANY.SETS.BSIZE <- c(build_component_go_sets(BURST.CONTRASTS, PR, universe = BURST.CONTRASTS$gene, component = "cis",   quantity = "bsize", sig = GO.SIG),
                    build_component_go_sets(BURST.CONTRASTS, PR, universe = BURST.CONTRASTS$gene, component = "trans", quantity = "bsize", sig = GO.SIG))
ANY.SETS.KBAL  <- c(build_component_go_sets(BURST.CONTRASTS, PR, universe = BURST.CONTRASTS$gene, component = "cis",   quantity = "kbal",  sig = GO.SIG),
                    build_component_go_sets(BURST.CONTRASTS, PR, universe = BURST.CONTRASTS$gene, component = "trans", quantity = "kbal",  sig = GO.SIG))
names(ANY.SETS.MEAN)  <- paste0("Mean_",  names(ANY.SETS.MEAN))
names(ANY.SETS.DISP) <- paste0("Disp_", names(ANY.SETS.DISP))
names(ANY.SETS.BSIZE) <- paste0("Bsize_", names(ANY.SETS.BSIZE))
names(ANY.SETS.KBAL)  <- paste0("Kbal_",  names(ANY.SETS.KBAL))
GO.SETS <- c(GO.SETS, ANY.SETS.MEAN, ANY.SETS.DISP, ANY.SETS.BSIZE, ANY.SETS.KBAL)

## 8.4 Run enrichment for every set
INTR.SETS       <- frac_group_sets(NOISE.DECOMP.NOAMBIG$gene,       NOISE.DECOMP.NOAMBIG$intrinsic_frac)
INTR.SETS.CLEAN <- frac_group_sets(NOISE.DECOMP.CLEAN.NOAMBIG$gene, NOISE.DECOMP.CLEAN.NOAMBIG$intrinsic_frac)
GO.INPUTS <- list(GO.SETS = GO.SETS, GO.UNIVERSE = BURST.CONTRASTS$gene,
                  INTR.SETS = INTR.SETS, INTR.UNIVERSE = NOISE.DECOMP.NOAMBIG$gene,
                  INTR.SETS.CLEAN = INTR.SETS.CLEAN, INTR.UNIVERSE.CLEAN = NOISE.DECOMP.CLEAN.NOAMBIG$gene,
                  GSE.LISTS = list(MEAN = MEAN.ORD, DISP = DISP.ORD, BSIZE = BSIZE.ORD),
                  GO.FDR = GO.FDR, SEED.GO = 1)
if (!exists("KEGG.DATA")) KEGG.DATA <- kegg_local("sce")

## ---- Cluster round trip: Rscript go_enrich.R ----
## Reads go_enrich_inputs.rda (saved below), writes go_enrich_output.rda
## (GO.ENRICH, INTR.GO, INTR.GO.CLEAN, GO.GSE, GO.KEY)
save(GO.INPUTS, KEGG.DATA, file = file.path(INPUT.DIR, "go_enrich_inputs.rda"))

load_cluster_output(file.path(OUTPUT.DIR, "go_enrich_output.rda"), "go_enrich.R")   # GO.ENRICH, INTR.GO, INTR.GO.CLEAN, GO.GSE, GO.KEY
check_cluster_key(GO.KEY, GO.INPUTS, "go_enrich_output.rda", "go_enrich.R")
## ---- end cluster round trip ----
cat(sprintf("GO/KEGG enrichment loaded for %d gene sets against a universe of %d genes\n", length(GO.ENRICH), length(BURST.CONTRASTS$gene)))


## 8.5 Summary table: significant terms per set, per ontology

## Summary table: one row per set, gene set size plus significant-term counts for BP/CC/MF/KEGG.
## GO.SETS and GO.ENRICH are the matched gene-set list and run_enrichment output (same names, same order).
GO.SUMMARY <- local({
  sets <- GO.SETS
  enrich <- GO.ENRICH
  q <- GO.FDR
  data.frame(
    set     = names(sets),
    n_genes = vapply(sets, length, integer(1)),
    GO_BP   = vapply(lapply(enrich, `[[`, "BP"), n_sig_terms, integer(1), q = q),
    GO_CC   = vapply(lapply(enrich, `[[`, "CC"), n_sig_terms, integer(1), q = q),
    GO_MF   = vapply(lapply(enrich, `[[`, "MF"), n_sig_terms, integer(1), q = q),
    KEGG    = vapply(lapply(enrich, `[[`, "KEGG"), n_sig_terms, integer(1), q = q),
    row.names = NULL
  )
})
print(GO.SUMMARY)
write.csv(GO.SUMMARY, file.path(TABLE.DIR, "go_kegg_summary.csv"), row.names = FALSE)

## 8.6 Gene set enrichment (rank-based, no significance cutoff)
# GO.GSE holds GO.GSE.MEAN.BP through GO.GSE.BSIZE.CC from go_enrich.R
list2env(GO.GSE, envir = environment())

## 8.7 Intrinsic / extrinsic noise: GO enrichment by intrinsic fraction
# Low, average, and high intrinsic-fraction sets,
# enriched by go_enrich.R

sapply(INTR.GO,       function(s) sapply(s, n_sig_terms, q = GO.FDR))
sapply(INTR.GO.CLEAN, function(s) sapply(s, n_sig_terms, q = GO.FDR))

# Checkpoint
save(GO.SETS, GO.ENRICH, GO.SUMMARY,
     INTR.SETS, INTR.SETS.CLEAN, INTR.GO, INTR.GO.CLEAN,
     GO.GSE.MEAN.BP, GO.GSE.MEAN.MF, GO.GSE.MEAN.CC,
     GO.GSE.DISP.BP, GO.GSE.DISP.MF, GO.GSE.DISP.CC,
     GO.GSE.BSIZE.BP, GO.GSE.BSIZE.MF, GO.GSE.BSIZE.CC,
     file = ckpt_path(8))

cat(sprintf("figures written to figures/main, figures/extended, figures/extra  (%s)\n", date()))

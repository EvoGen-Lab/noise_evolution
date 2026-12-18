##############################################################################
## SINGLE-CELL DATA ANALYSIS                                                ##
##############################################################################
###   1. DATA PROCESSING
###     1.1 Data import and quality control
###     1.2 Transcriptome share and the library split
###   2. NEGATIVE BINOMIAL FITS
###     2.0 The library split of the hybrid cells
###     2.1 Internal split fraction
###     2.2 Split-dependent NB fits
###     2.3 Per-gene contrasts, bootstrap SEs, intervals and sign tests
###     2.4 Bootstrap adequacy check
###     2.5 State-conditioned sensitivity
###     2.6 Check of the hybrid normalization
###     2.7 Dropout check
###   3. REGULATORY AND INHERITANCE RESULTS
###     3.1 Classification
###     3.2 Significance histograms for total, cis, and trans effects
###     3.3 Inheritance classification
###     3.4 Burst kinetics
###     3.5 Mean against dispersion and burst size, parents and hybrids
###     3.6 Class relationship heatmaps
###     3.7 Gene-identity overlap and structural coupling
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
###     5.4 Regulatory and inheritance class summaries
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
### Main Figure Locations (figures/main)
### Figure 1: Section 3.1        Figure 5: Section 3.3
### Figure 2: Section 3.1        Figure 6: Section 3.3
### Figure 4: Section 3.4        Figure 8: Section 5.4
### Figure 11: Section 4.5
### Extended Figure Locations (figures/extended)
### Figure 3: Section 3.5        Figure 7: Section 3.4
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
## 1.1 Data import and quality control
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
MIX.LIB.SC.ALL <- lib_by_cell(MIX.SC, MIX.CELLS.ALL)
MIX.LIB.SE.ALL <- lib_by_cell(MIX.SE, MIX.CELLS.ALL)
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
# Library and detected genes of the cross-species cells, kept for the multiplet calibration. They are counted without the mitochondrial rows, as the
# single-cell libraries they are compared with (MULTIPLET.STATS) are. A cross-species droplet's detected genes add the orthologs of two genomes, so its
# gene count runs higher than a same-species doublet's, and the recall of the count signal it gives is an upper bound for the homotypic doublets.
MIX.DOUBLET.LIB <- colSums(MIX.SC[!grepl("^MT_", rownames(MIX.SC)), MIX.DOUBLET.CELLS, drop = FALSE]) +
  colSums(MIX.SE[!grepl("^MT_", rownames(MIX.SE)), MIX.DOUBLET.CELLS, drop = FALSE])
MIX.DOUBLET.DET <- colSums(MIX.SC[!grepl("^MT_", rownames(MIX.SC)), MIX.DOUBLET.CELLS, drop = FALSE] > 0) +
  colSums(MIX.SE[!grepl("^MT_", rownames(MIX.SE)), MIX.DOUBLET.CELLS, drop = FALSE] > 0)
MIX.DOUBLET.RATE.RANGE <- c(0.01, 0.4)   # the multiplet rate is held within this range, inside the prior doublet_score_knn() accepts (rho < 0.5)
MIX.DOUBLET.RATE <- min(MIX.DOUBLET.RATE.RANGE[2], max(MIX.DOUBLET.RATE.RANGE[1], length(MIX.DOUBLET.CELLS) / length(MIX.CELLS.ALL) / (2 * MIX.P.SC * (1 - MIX.P.SC))))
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
local({
  breaks <- seq(0, 2500 * ceiling(max(80000, colSums(HYB.SC)) / 2500), 2500)   # 2500-read bins up to the deepest cell, at least 80,000
  hist(colSums(HYB.SC[, HYB.MITO.CELLS[MITO.OK], drop = FALSE]), breaks = breaks, xlab = "Hybrid Sc Reads/cell", main = "")
  if (length(MITO.IGNORE) > 0) hist(colSums(HYB.SC[, HYB.MITO.CELLS[MITO.IGNORE], drop = FALSE]), breaks = breaks, col = COLOR.GREY[["dark"]], add = TRUE)
})
dev.off()

# Dying cells. A cell that has lost its cytoplasm keeps its mitochondrial transcripts, so its mitochondrial fraction rises while its library falls.
# A cell is flagged when its logit mitochondrial fraction lies above median + MITO.MAD.K MAD and its library is below the median (qc_mito_flag()).
# Respiring yeast cells also have a high mitochondrial fraction but a normal or large library, so they are kept, and no fixed fraction is a cutoff.
# The fractions and libraries count every gene, the mitochondrial ones included; hybrid cells pool the two alleles' reads.
MITO.MAD.K <- 5
HYB.ALL.CELLS <- union(colnames(HYB.SC), colnames(HYB.SE))   # every hybrid barcode with reads from either genome (the rows removed below leave it unchanged)
HYB.MITO.READS <- lib_by_cell(HYB.SC["MT_F", , drop = FALSE], HYB.ALL.CELLS) + lib_by_cell(HYB.SE["MT_F", , drop = FALSE], HYB.ALL.CELLS)
HYB.MITO.LIB   <- lib_by_cell(HYB.SC, HYB.ALL.CELLS) + lib_by_cell(HYB.SE, HYB.ALL.CELLS)
MITO.QC <- lapply(list(MIX.SC = list(mito = MIX.SC["MT_F", ], lib = colSums(MIX.SC)), MIX.SE = list(mito = MIX.SE["MT_F", ], lib = colSums(MIX.SE)),
                       HYB = list(mito = HYB.MITO.READS, lib = HYB.MITO.LIB)), qc_mito_flag, k = MITO.MAD.K)
MITO.DYING <- lapply(MITO.QC, function(x) names(x$flag)[x$flag])
MITO.SUMMARY <- data.frame(n_cells = vapply(MITO.QC, function(x) length(x$flag), integer(1)), n_flagged = vapply(MITO.DYING, length, integer(1)),
                           median_fraction = vapply(MITO.QC, function(x) median(x$frac, na.rm = TRUE), numeric(1)), fraction_at_limit = vapply(MITO.QC, `[[`, numeric(1), "cut"))
cat("Mitochondrial fraction and dying-cell flags (high fraction and below-median library)\n"); print(round(MITO.SUMMARY, 4))
fig_pdf("extra/S_mito_fraction_dying_cells.pdf", 12, 4)
par(mfrow = c(1, 3))
local(for (nm in names(MITO.QC)) {
  x <- MITO.QC[[nm]]; lib <- if (nm == "HYB") HYB.MITO.LIB else colSums(get(nm))
  plot(lib, x$frac, log = "x", pch = 19, cex = 0.5, col = ifelse(x$flag, COLOR.ACCENT, COLOR.GREY[["dark"]]), xlab = "Count per cell (with mitochondrial)", ylab = "Mitochondrial fraction", main = nm)
  abline(h = x$cut, v = median(lib[lib > 0]), col = COLOR.ACCENT, lty = 2)
})
dev.off()

# Remove low-quality cells and low-information genes
# Thresholds scale with each dataset's depth and cell number
CELL.MAD.K     <- 3     # keep cells above median - 3 MAD on the log10 scale
GENE.LAMBDA0   <- 0.10  # mean reads per cell required at the shallowest dataset
GENE.CELL.FRAC <- 0.10  # detected-cell floor as a fraction of the smallest dataset

# Hybrid alleles come from the same cells, so they share one QC decision. A hybrid cell holds reads from both genomes in a narrow range of allele
# shares (the Sc share of its reads varies by well under a percent around one half). A cell with no reads from one genome, or whose share lies beyond
# HYB.SHARE.Z.CUT standard deviations of the population's, is not a clean hybrid cell (a parental cell, a cell that lost a genome, or a mixed droplet)
# and is removed. The standard deviation of a cell's logit share is its binomial term 1 / (L p (1 - p)) plus the population's extra spread tau^2, read
# from the MAD of the logit shares, so low-depth cells get wider limits and the cut works at every depth.
HYB.SHARE.Z.CUT <- 5
HYB.LIB.SC <- lib_by_cell(HYB.SC, HYB.ALL.CELLS)
HYB.LIB.SE <- lib_by_cell(HYB.SE, HYB.ALL.CELLS)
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

# Cell QC on library size: cells below median - CELL.MAD.K MAD of the log10 library are removed (qc_cell_cutoff()); only the lower tail is trimmed,
# so large G2 cells stay. Hybrid alleles are pooled, so each cell gets one decision. Cells are filtered first, on all genes, so depth reflects the full library.
QC.STATS <- list(
  MIX.SC = list(lib = colSums(MIX.SC), det = colSums(MIX.SC > 0)),
  MIX.SE = list(lib = colSums(MIX.SE), det = colSums(MIX.SE > 0)),
  HYB    = list(lib = colSums(HYB.SC) + colSums(HYB.SE),
                det = colSums(HYB.SC > 0) + colSums(HYB.SE > 0)))
QC.CELLS <- lapply(QC.STATS, qc_cell_cutoff, k = CELL.MAD.K)
QC.TITLES <- c(MIX.SC = "Sc Parent", MIX.SE = "Se Parent", HYB = "Hybrid (alleles pooled)")
fig_pdf("extra/S_cell_count_threshold_qc.pdf", 12, 4)
par(mfrow=c(1,3))
local(for (nm in names(QC.STATS)) {
  plot(QC.STATS[[nm]]$lib, QC.STATS[[nm]]$det, log = "xy", pch=19, cex=0.6, xlab="Count per Cell", ylab="Number of Genes", main=QC.TITLES[[nm]])
  abline(v=QC.CELLS[[nm]]$lib_cut, col=COLOR.ACCENT, lty=2)
})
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
# The doublet score reads expression profiles, so it uses the nuclear genes; the count signals above use the whole library.
MULTIPLET.SCORE <- lapply(lapply(MULTIPLET.MATS, function(m) m[rownames(m) != "MT_F", , drop = FALSE]), doublet_score_knn, rho = MIX.DOUBLET.RATE, seed = SEED.SECTION + 11)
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
MULTIPLET.K.SWEEP <- local({
  rows <- list()
  for (k in c(2, 2.5, 3, 3.5, 4, 5, 6)) {
    cuts <- lapply(MULTIPLET.STATS, qc_upper_outliers, k = k)
    rows[[length(rows) + 1]] <- c(k = k, recall_two_cell = mean(MIX.DOUBLET.LIB > cuts$MIX.SC$lib_cut & MIX.DOUBLET.DET > cuts$MIX.SC$det_cut),
                                  vapply(cuts, function(x) mean(x$lib_hi & x$det_hi), numeric(1)))
  }
  do.call(rbind, rows)
})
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
local(for (nm in names(MULTIPLET.MATS)) {
  st <- MULTIPLET.STATS[[nm]]; cnt <- MULTIPLET.COUNT[[nm]]
  plot(st$lib, st$det, log = "xy", pch = 19, cex = 0.5, col = ifelse(MULTIPLET.FLAG[[nm]], COLOR.ACCENT, COLOR.GREY[["dark"]]), xlab = "Count per cell", ylab = "Genes detected", main = nm)
  abline(v = cnt$lib_cut, h = cnt$det_cut, col = COLOR.ACCENT, lty = 2)
})
local(for (nm in names(MULTIPLET.MATS)) {
  hist(MULTIPLET.SCORE[[nm]]$score, breaks = seq(0, 1, 0.05), xlab = "Doublet posterior", main = nm, col = COLOR.GREY[["dark"]])
  abline(v = MULTIPLET.POST, col = COLOR.ACCENT, lwd = 2, lty = 2)
})
dev.off()
MIX.SC <- MIX.SC[, !MULTIPLET.FLAG$MIX.SC, drop = FALSE]; MIX.SE <- MIX.SE[, !MULTIPLET.FLAG$MIX.SE, drop = FALSE]
HYB.SC <- HYB.SC[, !MULTIPLET.FLAG$HYB, drop = FALSE];    HYB.SE <- HYB.SE[, !MULTIPLET.FLAG$HYB, drop = FALSE]

# Remove mitochondrial reads from the remainder of the analyses, once the cell filters are done. Every cell filter (dying cells, allele share,
# depth and multiplets) reads one library per cell, its UMIs over all genes with the mitochondrial ones included.
MIX.SC <- MIX.SC[rownames(MIX.SC) != "MT_F", , drop = FALSE]
MIX.SE <- MIX.SE[rownames(MIX.SE) != "MT_F", , drop = FALSE]
HYB.SC <- HYB.SC[rownames(HYB.SC) != "MT_F", , drop = FALSE]
HYB.SE <- HYB.SE[rownames(HYB.SE) != "MT_F", , drop = FALSE]

# Genes are filtered second, using the retained cells and one relative abundance floor. The floors only remove genes with too little data to
# estimate a mean and a noise level at all: a gene is informative in a dataset when it meets the abundance floor (GENE.LAMBDA0 at the shallowest
# dataset, scaled by depth) and the detection floor there, and it is kept when it is informative in at least one dataset (the union). A gene that is low
# in one dataset therefore stays, and Section 2 asks of each comparison whether the datasets it needs are informative for that gene.
GENE.QC.MATS <- list(MIX.SC = MIX.SC, MIX.SE = MIX.SE, HYB.SC = HYB.SC, HYB.SE = HYB.SE)
GENE.QC <- qc_gene_keep(GENE.QC.MATS, lambda0 = GENE.LAMBDA0, cell_frac = GENE.CELL.FRAC, rule = "any")
fig_pdf("extra/S_gene_count_threshold_qc.pdf", 8, 8)
par(mfrow=c(2,2))
GENE.QC.TITLES <- c(MIX.SC = "Sc Parent", MIX.SE = "Se Parent", HYB.SC = "Sc Hybrid", HYB.SE = "Se Hybrid")
local(for (nm in names(GENE.QC.MATS)) {
  m <- GENE.QC.MATS[[nm]]
  plot(rowSums(m) + 1, rowSums(m > 0), log = "x", pch=19, cex=0.6, ylim=c(0,ncol(m)), xlab="Count per Gene (+1)", ylab="Number of Cells with >=1 Count", main=GENE.QC.TITLES[[nm]])
  abline(v=GENE.QC$p_min * sum(m) + 1, col=COLOR.ACCENT, lty=2); abline(h=GENE.QC$n_min, col=COLOR.ACCENT, lty=2)
})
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

## 1.2 Transcriptome share and the finite-library bias
# s-hat_i = L_Hc / L_H is the observed fraction of a hybrid cell's UMIs assigned to the Sc genome (L is a library size), and its mean s-bar is the genome-wide
# balance of the two species. Section 2 offsets each hybrid allele by the library of its own genome, L_Hc / D and L_He / D (Methods: Hybrid allele offsets),
# so each allele mean is a per-genome rate on the parents' scale and s-bar enters no contrast. The UMIs of a cell are a multinomial sample of its molecules,
# so given its allele library a gene's count is binomial within that library: the allele library is the conditioning offset, as a parent's library is, and
# the binomial split of a hybrid cell's library between the genomes needs no correction.
# LIB.HYB is each hybrid cell's whole library L_H. DEPTH.REF is the reference depth D of every offset (Section 2): the median library size over all cells,
# parental and hybrid, taken here on the final cells and genes of Section 1.1.
LIB.HYB   <- colSums(HYB.SC) + colSums(HYB.SE)
DEPTH.REF <- median(c(colSums(MIX.SC), colSums(MIX.SE), LIB.HYB))
S.HAT     <- colSums(HYB.SC) / LIB.HYB
S.BAR     <- mean(S.HAT)
N.SHARE.BOOT <- 2000; SEED.SHARE <- 1
# Bootstrap of s-bar over the hybrid cells, every resample drawn at once from one seeded stream
SHARE.BOOT <- with_local_seed(SEED.SHARE, colMeans(matrix(S.HAT[sample.int(length(S.HAT), length(S.HAT) * N.SHARE.BOOT, replace = TRUE)], length(S.HAT))))
SHARE.TABLE <- data.frame(
  quantity = c("n hybrid cells", "s-bar, mean Sc share", "95% CI of s-bar, low", "95% CI of s-bar, high", "SD of the observed share across cells",
               "log2[s-bar / (1 - s-bar)], the genome-wide Sc:Se balance (enters no contrast)"),
  value = c(length(S.HAT), S.BAR, quantile(SHARE.BOOT, 0.025), quantile(SHARE.BOOT, 0.975), sd(S.HAT), log2(S.BAR / (1 - S.BAR))))
cat("Transcriptome share of the hybrid cells\n"); print(SHARE.TABLE, digits = 4, row.names = FALSE)
write.csv(SHARE.TABLE, file.path(TABLE.DIR, "transcriptome_share.csv"), row.names = FALSE)
fig_pdf("extra/S_transcriptome_share.pdf", 10, 4.5)
par(mfrow = c(1, 2))
hist(S.HAT, breaks = 60, col = COLOR.GREY[["light"]], border = "white", main = "", xlab = "observed Sc share, L_Hc / (L_Hc + L_He)", ylab = "# of hybrid cells")
abline(v = S.BAR, col = COLOR.ACCENT, lwd = 2); abline(v = quantile(SHARE.BOOT, c(0.025, 0.975)), col = COLOR.ACCENT, lty = 2)
plot(log10(LIB.HYB), S.HAT, pch = 19, cex = 0.3, col = "grey40", xlab = "log10 hybrid library size", ylab = "observed Sc share")
abline(h = S.BAR, col = COLOR.ACCENT, lwd = 2)
dev.off()

# Size of the finite-library bias in the dispersion fits. A count drawn within a finite library is slightly sub-Poisson, so every fit falls below phi by about
# (1 + phi) / L_eff, L_eff the harmonic mean of the cells' offset libraries weighted by M^2 / (1 + phi M)^2 (finite_library_floor()). The bias is reported, not
# corrected. Two groups differ in it only through their libraries, so it enters the contrasts of a hybrid allele with a parent most (an allele library is
# about half a hybrid cell's) and makes the alleles look less noisy than the parents. Each group of a random sample of genes informative in all four
# datasets, joined by the N.FINITE.TOP most highly expressed of them, is fitted with the Section 2 estimator and offsets (finite_library_gene()). The relative
# bias of a gene in a group is floor / (phi + floor), the share of its true phi the fit misses. FINITE.LIB$groups gives per group the median floor and
# relative bias, the shares of genes above 1% and 5%, and the median and largest relative bias of the top genes; FINITE.LIB$pairs gives, for each allele
# against its parent, the log2 shift log2(1 - rel_allele) - log2(1 - rel_parent) that the bias puts into their log2 dispersion contrast, by quantile, and the
# share of genes whose shift exceeds FINITE.LIB.TOL of the dispersion margin log2(1.15) (CLASS.DELTA.PHI, Section 2.3), which raises a warning when the 5%
# quantile passes it. The floor leaves out the gene's own share of its library, a compositional term that grows with the mean count; check FL1
# (analysis/checks/finite_library.R) sizes the whole bias by simulation at the observed libraries for the top genes.
FINITE.LIB.TOL <- 0.25; FINITE.LIB.MARGIN <- log2(1.15); N.FINITE.GENES <- 1000; N.FINITE.TOP <- 50
FINITE.LIB <- local({
  mats <- list(Pc = MIX.SC, Pe = MIX.SE, Hc = HYB.SC, He = HYB.SE)
  libs <- list(Pc = colSums(MIX.SC), Pe = colSums(MIX.SE), Hc = colSums(HYB.SC), He = colSums(HYB.SE))
  informative <- rownames(GENE.QC$pass)[rowSums(GENE.QC$pass) == ncol(GENE.QC$pass)]
  expr <- Reduce(`+`, lapply(mats, function(m) rowSums(m) / ncol(m))) / length(mats)          # mean count per cell, averaged over the four groups
  top <- names(sort(expr[informative], decreasing = TRUE))[seq_len(min(N.FINITE.TOP, length(informative)))]
  genes <- sort(union(with_local_seed(SEED.SHARE, sample(informative, min(N.FINITE.GENES, length(informative)))), top))
  res <- do.call(rbind, lapply(genes, finite_library_gene, mats = mats, libs = libs, depth = DEPTH.REF)); rownames(res) <- genes
  rel <- sapply(names(mats), function(k) ifelse(res[, paste0(k, ".phi")] > 0, res[, paste0(k, ".floor")] / (res[, paste0(k, ".phi")] + res[, paste0(k, ".floor")]), NA_real_))
  istop <- genes %in% top
  shift <- cbind(Hc_vs_Pc = log2(1 - rel[, "Hc"]) - log2(1 - rel[, "Pc"]), He_vs_Pe = log2(1 - rel[, "He"]) - log2(1 - rel[, "Pe"]))
  list(groups = data.frame(group = colnames(rel), genes = colSums(is.finite(rel)), median_floor = apply(res[, paste0(colnames(rel), ".floor")], 2, median, na.rm = TRUE),
                           median_relative_bias = apply(rel, 2, median, na.rm = TRUE), share_above_1pct = colMeans(rel > 0.01, na.rm = TRUE),
                           share_above_5pct = colMeans(rel > 0.05, na.rm = TRUE), median_relative_bias_top = apply(rel[istop, , drop = FALSE], 2, median, na.rm = TRUE),
                           max_relative_bias_top = apply(rel[istop, , drop = FALSE], 2, max, na.rm = TRUE), row.names = NULL),
       pairs = data.frame(comparison = colnames(shift), genes = colSums(is.finite(shift)), median_log2_shift = apply(shift, 2, median, na.rm = TRUE),
                          q05_log2_shift = apply(shift, 2, quantile, 0.05, na.rm = TRUE, names = FALSE),
                          share_beyond_tol = colMeans(abs(shift) > FINITE.LIB.TOL * FINITE.LIB.MARGIN, na.rm = TRUE),
                          median_log2_shift_top = apply(shift[istop, , drop = FALSE], 2, median, na.rm = TRUE), row.names = NULL),
       genes = data.frame(gene = genes, top = istop, res, row.names = NULL, check.names = FALSE))
})
cat(sprintf("Finite-library bias of the dispersion fits (%d genes, %d of them the most highly expressed)\n", nrow(FINITE.LIB$genes), sum(FINITE.LIB$genes$top)))
print(FINITE.LIB$groups, digits = 3, row.names = FALSE); print(FINITE.LIB$pairs, digits = 3, row.names = FALSE)
write.csv(FINITE.LIB$groups, file.path(TABLE.DIR, "finite_library_groups.csv"), row.names = FALSE)
write.csv(FINITE.LIB$pairs, file.path(TABLE.DIR, "finite_library_pairs.csv"), row.names = FALSE)
if (any(abs(FINITE.LIB$pairs$q05_log2_shift) > FINITE.LIB.TOL * FINITE.LIB.MARGIN, na.rm = TRUE))
  warning(sprintf("the 5%% quantile of the finite-library log2 shift between an allele and its parent passes %g of the margin log2(1.15)", FINITE.LIB.TOL))

# Checkpoint: the QC'd count matrices, the gene QC floors and the libraries that Section 2 reads (GENE.QC, LIB.HYB, DEPTH.REF, S.HAT, S.BAR, SHARE.BOOT), the
# finite-library sizing that check FL1 reads (FINITE.LIB), and the Section 1 report tables. The checks of analysis/checks/ read the matrices, S.HAT, MITO.QC and
# MULTIPLET.SCORE.
save(MIX.SC, MIX.SE, HYB.SC, HYB.SE, GENE.QC, LIB.HYB, DEPTH.REF, QC.SUMMARY, MULTIPLET.SUMMARY, MULTIPLET.CALIBRATION, MULTIPLET.K.SWEEP, GENE.QC.PATTERN,
     HYB.SHARE.SWEEP.N, MITO.SUMMARY, S.HAT, S.BAR, SHARE.BOOT, SHARE.TABLE, FINITE.LIB, MITO.QC, MULTIPLET.SCORE, file = ckpt_path(1))

console_start(2)
set.seed(SEED.SECTION + 2)
##############################################################################
## 2. NEGATIVE BINOMIAL FITS                                                ##
##############################################################################
# The hybrid cells are ordered by depth (whole library L_H, largest first), so every depth-balanced partition below reads one cell order. HYB.COMB, the summed
# counts, is fitted for reporting only (Methods Appendix D).
HYB.ORD  <- order(LIB.HYB, decreasing = TRUE)
HYB.SC   <- HYB.SC[, HYB.ORD]
HYB.SE   <- HYB.SE[, HYB.ORD]
LIB.HYB  <- LIB.HYB[HYB.ORD]
HYB.COMB <- HYB.SC + HYB.SE

# Per-cell offsets of the negative binomial fits are direct library-size factors (Methods: Hybrid allele offsets). L is a library size (UMI count) and
# D = DEPTH.REF (Section 1.2) the median library size over all cells, parental and hybrid (a hybrid cell's library is L_H, both genomes), so a fitted mean is
# the expected count of a cell at depth D. D is one constant shared by every group, so it sets only the units of mu and cancels in every log2 contrast and
# in every dispersion. Each parent uses L / D. Each hybrid allele is offset by the library of its own genome, L_Hc / D or L_He / D, so its fitted mean is a
# per-genome rate on the parents' scale with no rescaling, and the genome-wide Sc:Se balance s-bar enters no contrast. The summed counts HYB.COMB take the
# whole hybrid library L_H / D.
EXPO.MIX.SC <- colSums(MIX.SC) / DEPTH.REF
EXPO.MIX.SE <- colSums(MIX.SE) / DEPTH.REF
EXPO.HYB    <- LIB.HYB / DEPTH.REF
EXPO.HYB.SC <- colSums(HYB.SC) / DEPTH.REF
EXPO.HYB.SE <- colSums(HYB.SE) / DEPTH.REF
stopifnot(all(c(EXPO.MIX.SC, EXPO.MIX.SE, EXPO.HYB.SC, EXPO.HYB.SE) > 0))

## 2.0 The transcriptome share of the hybrid cells
# The share S.HAT of every hybrid cell (Section 1.2) follows the cells' depth order. It enters no fit: each allele is offset by its own genome's library.
S.HAT <- S.HAT[HYB.ORD]
stopifnot(isTRUE(all.equal(S.HAT, colSums(HYB.SC) / LIB.HYB)))

# Seeds and resample counts of the gene bootstrap
N.BOOT <- 1000; SEED.BOOT <- 1            # bootstrap resamples B; the smallest sign-test p-value is 2 / (B + 1)
N.BOOT.REP <- 2                           # seed replicates of stage 1 (and of the co-expression bootstrap, Section 4); replicate 1 is reported, the rest check seed adequacy

## 2.1 Internal split fraction
# PILOT.GENES: the genes detected in all four datasets, whose pilot bootstrap SEs set the partition fractions so that cis and trans have comparable power.
# The pilot reads variance components only, so its genes need detection in every dataset (PILOT.CELL.FRAC, the detection floor of Section 1) rather than a
# mean floor (PILOT.LAMBDA0, far below GENE.LAMBDA0).
PILOT.LAMBDA0 <- 0.001; PILOT.CELL.FRAC <- 0.10
PILOT.MATS  <- list(MIX.SC = MIX.SC, MIX.SE = MIX.SE, HYB.SC = HYB.SC, HYB.SE = HYB.SE)
PILOT.EXPOS <- list(MIX.SC = EXPO.MIX.SC, MIX.SE = EXPO.MIX.SE, HYB.SC = EXPO.HYB.SC, HYB.SE = EXPO.HYB.SE)
PILOT.GENES <- qc_gene_keep(PILOT.MATS, lambda0 = PILOT.LAMBDA0, cell_frac = PILOT.CELL.FRAC, rule = "all")$genes

## ---- Cluster round trip: Rscript gene_pilot.R ----
## Reads gene_pilot_inputs.rda (saved below), writes gene_pilot_output.rda (PILOT.SE, PILOT.KEY). PILOT.KEY fingerprints the inputs (genes, cells, total
## counts and offsets of each dataset, B and the seed); the job echoes it and check_cluster_key() confirms the output was built from these inputs.
PILOT.KEY <- list(genes = PILOT.GENES, cells = vapply(PILOT.MATS, ncol, integer(1)), counts = vapply(PILOT.MATS, function(m) as.numeric(sum(m)), numeric(1)),
                  expos = vapply(PILOT.EXPOS, sum, numeric(1)), n_boot = N.BOOT, seed = SEED.BOOT)
save(PILOT.MATS, PILOT.EXPOS, PILOT.GENES, N.BOOT, SEED.BOOT, PILOT.KEY, file = file.path(INPUT.DIR, "gene_pilot_inputs.rda"))
PILOT.SE <- local({
  env <- new.env()
  load_cluster_output(file.path(OUTPUT.DIR, "gene_pilot_output.rda"), "gene_pilot.R", envir = env)   # PILOT.SE, PILOT.KEY
  check_cluster_key(env$PILOT.KEY, PILOT.KEY, "gene_pilot_output.rda", "gene_pilot.R")
  env$PILOT.SE
})
## ---- end cluster round trip ----
# The dispersion, kinetic balance and burst size partitions pool gamma over the genes with no zero or failed pilot bootstrap replicate in any of the four datasets
# (Methods: Estimating partition fractions; a failed refit counts as zero), because log2 phi, log2 kappa and log2 beta are undefined at a zero dispersion.
PILOT.RESOLVED <- PILOT.SE$gene[Reduce(`&`, lapply(names(PILOT.MATS), function(k) (PILOT.SE[[paste0("zero_", k)]] == 0) %in% TRUE))]

## Pooled partition fractions (Methods: Estimating partition fractions), for the mean, the dispersion, kinetic balance (log kappa = -log mu - 2 log phi) and
## burst size (log beta = log mu + log phi). Per gene, A = n_h Var(log x_Hc - log x_He), the per-cell variance of the allele contrast (the alleles share
## cells, so their covariance is subtracted), and B = Var(log x_Pc) + Var(log x_Pe), the parental term (different cells, so the variances add).
## gamma = n_h median(B) / median(A): the medians are pooled before the ratio because per-gene ratios of squared bootstrap SEs are noisy and right-skewed.
## chi = [(2 + gamma) - sqrt(gamma^2 + 4)] / (2 gamma) equalises the cis and trans variances (chi_from_gamma()); gamma -> 0 gives the even split 0.5.
## The dispersion, kinetic balance and burst size pool only PILOT.RESOLVED. cor_<quantity> is the median allele correlation that the covariance term removes.
SPLIT.FRAC <- local({
  n_h <- ncol(HYB.SC)
  axes <- c(mean = "logmu", disp = "logdisp", kbal = "logkbal", bsize = "logbsize")
  cov_cols <- paste0("HYB_", axes, "_cov")
  if (!all(cov_cols %in% names(PILOT.SE)))
    stop("PILOT.SE has no hybrid-allele covariance columns (", paste(cov_cols, collapse = ", "), "); rerun gene_pilot.R so it records them.")
  resolved <- PILOT.SE$gene %in% PILOT.RESOLVED
  out <- list()
  for (q in names(axes)) {
    sd_c <- PILOT.SE[[paste0("HYB.SC_", axes[[q]], "_se")]]; sd_e <- PILOT.SE[[paste0("HYB.SE_", axes[[q]], "_se")]]
    cv <- PILOT.SE[[paste0("HYB_", axes[[q]], "_cov")]]
    a <- n_h * (sd_c^2 + sd_e^2 - 2 * cv)
    b <- PILOT.SE[[paste0("MIX.SC_", axes[[q]], "_se")]]^2 + PILOT.SE[[paste0("MIX.SE_", axes[[q]], "_se")]]^2
    ok <- is.finite(a) & is.finite(b) & a > 0 & (q == "mean" | resolved)
    gamma <- median(b[ok]) * n_h / median(a[ok])
    out[[paste0("chi_", q)]] <- chi_from_gamma(gamma)
    out[[paste0("gamma_", q)]] <- gamma
    out[[paste0("n_genes_", q)]] <- sum(ok)
    out[[paste0("cor_", q)]] <- median((cv / (sd_c * sd_e))[ok], na.rm = TRUE)
  }
  out[c(paste0("chi_", names(axes)), paste0("gamma_", names(axes)), paste0("n_genes_", names(axes)), paste0("cor_", names(axes)))]
})

## 2.2 Split-dependent NB fits
# Partitions the hybrid cells four times, each a depth-balanced split of the same cells (Methods: Separate partitions for each quantity):
# HYC/HYT at SPLIT.FRAC$chi_mean, used for the mean (MU) axis,
# HYC.N/HYT.N at SPLIT.FRAC$chi_disp, used for the noise (DISP) axis,
# HYC.K/HYT.K at SPLIT.FRAC$chi_kbal, used for kinetic balance, and HYC.Z/HYT.Z at SPLIT.FRAC$chi_bsize, used for burst size; each of these two fits the mean and
# the dispersion on the same cells.
SPLIT.IDX.MEAN  <- split_indices_by_depth(ncol(HYB.SC), SPLIT.FRAC$chi_mean)
SPLIT.IDX.DISP  <- split_indices_by_depth(ncol(HYB.SC), SPLIT.FRAC$chi_disp)
SPLIT.IDX.KBAL  <- split_indices_by_depth(ncol(HYB.SC), SPLIT.FRAC$chi_kbal)
SPLIT.IDX.BSIZE <- split_indices_by_depth(ncol(HYB.SC), SPLIT.FRAC$chi_bsize)
SPLIT.IDX <- list(mean = SPLIT.IDX.MEAN, disp = SPLIT.IDX.DISP, kbal = SPLIT.IDX.KBAL, bsize = SPLIT.IDX.BSIZE)

# The Sc share of each subset of hybrid cells, reported only: each allele is offset by its own library, so the share enters no contrast, and the depth-matched
# splits keep the subsets' shares close to that of all cells.
SPLIT.OFFSET <- data.frame(
  subset = c("all hybrid cells", "HYC", "HYT", "HYC.N", "HYT.N", "HYC.K", "HYT.K", "HYC.Z", "HYT.Z"),
  share_log2 = sapply(list(seq_along(S.HAT), SPLIT.IDX.MEAN$c, SPLIT.IDX.MEAN$t, SPLIT.IDX.DISP$c, SPLIT.IDX.DISP$t, SPLIT.IDX.KBAL$c, SPLIT.IDX.KBAL$t,
                           SPLIT.IDX.BSIZE$c, SPLIT.IDX.BSIZE$t), function(ix) log2(mean(S.HAT[ix]) / (1 - mean(S.HAT[ix])))))
SPLIT.OFFSET$difference_from_all <- SPLIT.OFFSET$share_log2 - SPLIT.OFFSET$share_log2[1]
cat("Sc:Se balance log2[s-bar / (1 - s-bar)] of each hybrid cell subset\n"); print(SPLIT.OFFSET, digits = 4, row.names = FALSE)

# The four partitions: gamma-hat (the parental variance in units of the best hybrid precision, median-pooled over genes), the cis fraction chi and the resulting
# numbers of cis and trans cells for the mean, dispersion, kinetic balance and burst size axes. The Methods drop terms of order 1/N on the basis that every group keeps about
# PARTITION.MIN.CELLS cells or more, so a smaller partition is flagged. The median pilot SE of log phi per dataset documents how imprecisely phi is estimated.
PARTITION.MIN.CELLS <- 800
PARTITION.REPORT <- data.frame(
  quantity = c("mean", "dispersion", "kinetic balance", "burst size"),
  gamma = unlist(SPLIT.FRAC[paste0("gamma_", names(SPLIT.IDX))], use.names = FALSE),
  chi = unlist(SPLIT.FRAC[paste0("chi_", names(SPLIT.IDX))], use.names = FALSE),
  genes_pooled = unlist(SPLIT.FRAC[paste0("n_genes_", names(SPLIT.IDX))], use.names = FALSE),
  n_cis = vapply(SPLIT.IDX, function(ix) length(ix$c), integer(1), USE.NAMES = FALSE),
  n_trans = vapply(SPLIT.IDX, function(ix) length(ix$t), integer(1), USE.NAMES = FALSE))
PARTITION.REPORT$below_min_cells <- pmin(PARTITION.REPORT$n_cis, PARTITION.REPORT$n_trans) < PARTITION.MIN.CELLS
PILOT.LOGPHI.SE <- vapply(c("MIX.SC", "MIX.SE", "HYB.SC", "HYB.SE"), function(k) median(PILOT.SE[[paste0(k, "_logdisp_se")]], na.rm = TRUE), numeric(1))
cat("Partitions of the hybrid cells\n"); print(PARTITION.REPORT, digits = 4, row.names = FALSE)
if (any(PARTITION.REPORT$below_min_cells)) warning(sprintf("a partition holds fewer than %d cells; the O(1/N) terms the Methods drop may matter there", PARTITION.MIN.CELLS))
cat("Median bootstrap SE of log phi in the pilot (natural log):\n"); print(round(PILOT.LOGPHI.SE, 3))
## How imprecise the dispersion is next to the mean (Methods: Burst kinetics). Per group, the median pilot bootstrap SE of log2 phi and of log2 mu over the
## genes with no zero or failed pilot replicate (PILOT.RESOLVED), and the median of their per-gene ratio, the factor by which the dispersion is less precise than the mean.
PILOT.PRECISION <- local({
  rows <- list()
  i <- PILOT.SE$gene %in% PILOT.RESOLVED
  for (k in c("MIX.SC", "MIX.SE", "HYB.SC", "HYB.SE")) {
    sp <- PILOT.SE[[paste0(k, "_logdisp_se")]][i] / log(2); sm <- PILOT.SE[[paste0(k, "_logmu_se")]][i] / log(2)
    rows[[k]] <- data.frame(dataset = k, genes = sum(is.finite(sp)), median_se_log2_phi = median(sp, na.rm = TRUE), median_se_log2_mu = median(sm, na.rm = TRUE),
                            median_ratio_phi_to_mu = median(sp / sm, na.rm = TRUE), row.names = NULL)
  }
  do.call(rbind, rows)
})
cat("Precision of the dispersion against the mean (pilot bootstrap, genes without zero replicates, log2 scale):\n"); print(PILOT.PRECISION, digits = 3, row.names = FALSE)
write.csv(PILOT.PRECISION, file.path(TABLE.DIR, "pilot_precision.csv"), row.names = FALSE)
write.csv(PARTITION.REPORT, file.path(TABLE.DIR, "partition_report.csv"), row.names = FALSE)

# SPLIT.FIT.MATS/SPLIT.FIT.EXPOS hold 21 datasets, each with its own offsets (a hybrid allele its own library L_Hc / D or L_He / D, HYB.COMB, which is
# reported only, the summed L_H / D):
# 5 split-independent (MIX.SC, MIX.SE, HYB.SC, HYB.SE, HYB.COMB)
# 4 at chi_mean (HYC/HYT x SC/SE)
# 4 at chi_disp (HYC.N/HYT.N x SC/SE)
# 4 at chi_kbal (HYC.K/HYT.K x SC/SE)
# 4 at chi_bsize (HYC.Z/HYT.Z x SC/SE)
SPLIT.FIT.MATS  <- list(MIX.SC = MIX.SC, MIX.SE = MIX.SE, HYB.SC = HYB.SC, HYB.SE = HYB.SE, HYB.COMB = HYB.COMB)
SPLIT.FIT.EXPOS <- list(MIX.SC = EXPO.MIX.SC, MIX.SE = EXPO.MIX.SE, HYB.SC = EXPO.HYB.SC, HYB.SE = EXPO.HYB.SE, HYB.COMB = EXPO.HYB)
for (q in names(SPLIT.IDX)) {
  for (side in c("c", "t")) {
    for (al in c("SC", "SE")) {
      nm  <- paste0("HY", toupper(side), ".", al, c(mean = "", disp = ".N", kbal = ".K", bsize = ".Z")[[q]])
      idx <- SPLIT.IDX[[q]][[side]]
      SPLIT.FIT.MATS[[nm]]  <- list(SC = HYB.SC, SE = HYB.SE)[[al]][, idx]
      SPLIT.FIT.EXPOS[[nm]] <- list(SC = EXPO.HYB.SC, SE = EXPO.HYB.SE)[[al]][idx]
    }
  }
}
stopifnot(setequal(names(SPLIT.FIT.MATS), names(.DRAW.KEY)))
SPLIT.FIT.MATS <- SPLIT.FIT.MATS[names(.DRAW.KEY)]; SPLIT.FIT.EXPOS <- SPLIT.FIT.EXPOS[names(.DRAW.KEY)]

# The NB fits of every gene in the 21 datasets, in the order of .DRAW.KEY, on a local PSOCK cluster (closed when the fits end)
SPLIT.FITS <- local({
  cl <- makeCluster(max(1, detectCores() - 1), type = "PSOCK")
  on.exit(stopCluster(cl))
  t0 <- Sys.time(); fits <- list()
  for (nm in names(SPLIT.FIT.MATS)) {
    cat(sprintf("[%s] fitting %-10s %d genes, %d cells\n", format(Sys.time(), "%H:%M:%S"), nm, nrow(SPLIT.FIT.MATS[[nm]]), ncol(SPLIT.FIT.MATS[[nm]])))
    flush.console()
    fits[[nm]] <- fit_counts_offset(SPLIT.FIT.MATS[[nm]], SPLIT.FIT.EXPOS[[nm]], cl = cl)
  }
  cat(sprintf("split fits done: %d datasets in %.1f min\n", length(fits), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  fits
})

NCELLS <- vapply(SPLIT.FIT.MATS, ncol, integer(1))

## The cost of the ratio mean (Methods: Estimating mu and phi). Every group's mean is the ratio estimate mu-hat = sum(y) / sum(O), free of phi. Its variance exceeds
## that of the NB maximum likelihood mean by a factor between 1 and the cap 1 + CV^2(O) = N sum O^2 / (sum O)^2 (CV the population CV of the group's offsets),
## the factor at which mu-hat is as precise as the NB mean would be with N_eff = (sum O)^2 / sum O^2 cells. OFFSET.CAP gives the CV and the cap of each group
## (the parents on their offsets L / D, each hybrid allele on its allele offsets L_Hc / D or L_He / D, all cells) and the quartiles of each gene's realized ratio
## (var_ratio_gene() at its fitted mu and phi, the allele's own fit for an allele) over the genes with a positive mean and a fitted phi; VAR.RATIO holds the
## per-gene ratios. A ratio sits near 1 when phi M is small (low expression or phi near zero) and approaches the cap as phi M grows.
VAR.RATIO <- local({
  grp <- c(Pc = "MIX.SC", Pe = "MIX.SE", Hc = "HYB.SC", He = "HYB.SE")
  g <- rownames(SPLIT.FITS$MIX.SC)
  data.frame(gene = g, sapply(grp, function(k) vapply(g, var_ratio_gene, numeric(1), expo = SPLIT.FIT.EXPOS[[k]], fit = SPLIT.FITS[[k]])), row.names = NULL)
})
OFFSET.CAP <- local({
  rows <- list(); grp <- c(Pc = "MIX.SC", Pe = "MIX.SE", Hc = "HYB.SC", He = "HYB.SE")
  for (nm in names(grp)) {
    gr <- grp[[nm]]; e <- SPLIT.FIT.EXPOS[[gr]]; r <- VAR.RATIO[[nm]]
    cv <- sqrt(mean((e - mean(e))^2)) / mean(e)
    stopifnot("the realized variance ratio lies between 1 and the offset cap" = all(r[is.finite(r)] >= 1 - 1e-9 & r[is.finite(r)] <= (1 + cv^2) * (1 + 1e-9)))
    rows[[nm]] <- data.frame(group = nm, dataset = gr, cells = length(e), cv_offset = cv, cap = 1 + cv^2, n_eff = sum(e)^2 / sum(e^2), genes = sum(is.finite(r)),
                             ratio_q25 = quantile(r, 0.25, na.rm = TRUE, names = FALSE), ratio_median = median(r, na.rm = TRUE),
                             ratio_q75 = quantile(r, 0.75, na.rm = TRUE, names = FALSE), ratio_max = max(r, na.rm = TRUE), row.names = NULL)
  }
  do.call(rbind, rows)
})
cat("Offset caps 1 + CV^2(O) and realized variance ratios of the ratio mean over the NB mean, by group:\n"); print(OFFSET.CAP, digits = 3, row.names = FALSE)
write.csv(OFFSET.CAP, file.path(TABLE.DIR, "offset_caps.csv"), row.names = FALSE)

## 2.3 Per-gene contrasts, bootstrap SEs, intervals and sign tests

## Information floors of the 21 datasets. They are the Section 1 floors applied to each dataset: a raw mean count above the relative abundance
## floor times the dataset's depth, and detection in at least GENE.QC$n_min cells, one absolute number, so every dataset faces the same information
## requirement (enough data to estimate a mean). A mean is informative in a dataset when the gene meets both floors. The fit tables must be gene-aligned.
SPLIT.DEPTH <- vapply(SPLIT.FIT.MATS, function(m) sum(m) / ncol(m), numeric(1))
FILTER.GROUPS <- names(SPLIT.FITS)
stopifnot(all(FILTER.GROUPS %in% names(NCELLS)), all(FILTER.GROUPS %in% names(SPLIT.DEPTH)),
          all(vapply(SPLIT.FITS, function(f) identical(rownames(f), rownames(SPLIT.FITS[[1]])), logical(1))))
FILTER.FLOOR <- GENE.QC$p_min * SPLIT.DEPTH[FILTER.GROUPS]   # the Section 1 relative abundance floor times each dataset's depth (taken after the gene filter, so the
                                                              # rule matches Section 1's within the count share of the genes Section 1 drops)
FILTER.NMIN  <- GENE.QC$n_min                                 # the Section 1 detected-cell floor, one number for every dataset

## Fit summary of every dataset: the genes with a dispersion estimate, those at the Poisson limit (phi = 0) and the fits whose maximum reached either end of
## the search range.
FIT.COUNTS <- data.frame(dataset = FILTER.GROUPS, genes = vapply(SPLIT.FITS, function(f) sum(is.finite(f$DISP)), numeric(1)),
                         phi_zero = vapply(SPLIT.FITS, function(f) sum(f$DISP %in% 0), numeric(1)), hit_range = vapply(SPLIT.FITS, function(f) sum(f$HIT_RANGE %in% 1), numeric(1)),
                         row.names = NULL)
print(FIT.COUNTS, row.names = FALSE)
write.csv(FIT.COUNTS, file.path(TABLE.DIR, "dispersion_fit_counts.csv"), row.names = FALSE)

## Weighted method-of-moments fits of every gene in the 21 datasets, in the layout of SPLIT.FITS (MU, DISP; MEAN_CT and N_EXPR are shared), local
## and serial (a few seconds per dataset per thousand genes). They use the same offsets as the NB fits and share the NB definition flags.
SPLIT.FITS.W <- local({
  out <- list()
  for (g in FILTER.GROUPS) {
    f <- fit_counts_offset(SPLIT.FIT.MATS[[g]], SPLIT.FIT.EXPOS[[g]], method = "weighted")
    out[[g]] <- data.frame(MU = f$MU, DISP = f$DISP, BOUNDARY = f$BOUNDARY, CONVERGED = f$CONVERGED,
                           MEAN_CT = SPLIT.FITS[[g]]$MEAN_CT, N_EXPR = SPLIT.FITS[[g]]$N_EXPR, row.names = rownames(f))
  }
  out
})

## Master gene table: every fitted gene, whether or not it enters inference. Each dataset keeps its fitted mean and dispersion, the fit status
## (gene_fit_status(): positive, zero_boundary, failed, no_information, missing), the information floor (info_ok: mean count and detected cells) and whether the
## fit reached an end of the search range (.hit_range), so a zero-boundary estimate is a valid result and a failed fit a separate state.
## Each reported mode then gets one definition flag per scale from the datasets that feed it (.MODES, with the noise axis read through .DISP_SOURCE, burst size
## through .BSIZE_SOURCE and kinetic balance through .KBAL_SOURCE); every dataset a flag reads must be informative (info_ok): mean_<mode>_valid needs finite
## means; raw_<mode>_valid a fitted phi >= 0 in every noise dataset; log_<mode>_valid a fitted phi > 0 there, which the log2 scale needs; bsize_<mode>_valid and
## kbal_<mode>_valid phi > 0 and finite means in every dataset of their source, and rbsize_<mode>_valid phi >= 0 (b = mu phi is defined at zero). These flags
## apply the observed-fit rules of the Methods (Contrasts): a failed observed fit leaves no estimate, interval or p-value on either scale, and a zero observed
## estimate none on the log2 scale and none for raw alpha or kappa (ralpha reads the log flag, rkbal the kbal flag); every defined contrast is tested.
## inference_set marks the genes the bootstrap jobs run on (GENES.INFER): every gene for which at least one contrast is defined. in_matched_set marks the genes
## with every contrast defined: an informative mean and a fitted phi > 0 in every contrast dataset, the single gene set of the main-text comparisons (GENES).
## CV2 and the Fano factor of every gene in each full dataset and in the per-genome hybrid are reported only: they enter no contrast and no test (Methods:
## Negative binomial model). Both are model values at the reference depth (offset 1), from the per-genome mean rate mu (each allele offset by its own library)
## and the dispersion phi: CV2 = 1 / mu + phi, the Poisson part plus the excess, and Fano = 1 + phi mu, which depends on the depth it is
## evaluated at. The per-genome hybrid takes mu_H = (mu_Hc + mu_He) / 2 and, CV2 being a raw-scale quantity, the arithmetic mean of the two allele
## dispersions (Methods: Per-genome hybrid estimates). A phi of zero gives the Poisson values 1 / mu and 1.
VALID.SCALES <- c("mean", "raw", "log", "bsize", "rbsize", "kbal")   # the scales of the definition flags <scale>_<mode>_valid
GENE.TABLE <- local({
  fits <- SPLIT.FITS
  genes <- rownames(fits[[1]])
  tab <- data.frame(gene = genes, row.names = genes, stringsAsFactors = FALSE)
  status <- sapply(FILTER.GROUPS, gene_fit_status, fits = fits)
  info   <- sapply(FILTER.GROUPS, function(g) is.finite(fits[[g]]$MEAN_CT) & fits[[g]]$MEAN_CT >= FILTER.FLOOR[[g]] & fits[[g]]$N_EXPR >= FILTER.NMIN)
  rownames(status) <- rownames(info) <- genes
  mu  <- sapply(FILTER.GROUPS, function(g) fits[[g]]$MU);   rownames(mu)  <- genes
  phi <- sapply(FILTER.GROUPS, function(g) fits[[g]]$DISP); rownames(phi) <- genes
  for (g in FILTER.GROUPS) {
    tab[[paste0(g, ".mu")]]     <- mu[, g]
    tab[[paste0(g, ".disp")]]   <- phi[, g]
    tab[[paste0(g, ".status")]] <- status[, g]
    tab[[paste0(g, ".info_ok")]] <- info[, g]
    tab[[paste0(g, ".hit_range")]] <- fits[[g]]$HIT_RANGE
  }
  for (k in c("MIX.SC", "MIX.SE", "HYB.SC", "HYB.SE")) {
    tab[[paste0(k, ".cv2")]]  <- ifelse(mu[, k] > 0, 1 / mu[, k] + phi[, k], NA_real_)
    tab[[paste0(k, ".fano")]] <- 1 + phi[, k] * mu[, k]
  }
  mu_h <- (mu[, "HYB.SC"] + mu[, "HYB.SE"]) / 2; ph_h <- (phi[, "HYB.SC"] + phi[, "HYB.SE"]) / 2
  tab$H.cv2  <- ifelse(mu_h > 0, 1 / mu_h + ph_h, NA_real_)
  tab$H.fano <- 1 + ph_h * mu_h
  ## Definition flags. A flag needs every dataset it reads to be informative (info) with a finite mean (mean_fin), or a fitted phi >= 0 (nonneg) or > 0 (pos).
  pos <- info & is.finite(phi) & phi > 0; nonneg <- info & is.finite(phi) & phi >= 0; mean_fin <- info & is.finite(mu)
  for (md in .OUT_MODES) {
    noise <- .MODES[[.DISP_SOURCE[[md]]]]; bs <- .MODES[[.BSIZE_SOURCE[[md]]]]; kb <- .MODES[[.KBAL_SOURCE[[md]]]]
    tab[[paste0("mean_", md, "_valid")]]   <- apply(mean_fin[, .MODES[[md]], drop = FALSE], 1, all)
    tab[[paste0("raw_", md, "_valid")]]    <- apply(nonneg[, noise, drop = FALSE], 1, all)
    tab[[paste0("log_", md, "_valid")]]    <- apply(pos[, noise, drop = FALSE], 1, all)
    tab[[paste0("bsize_", md, "_valid")]]  <- apply(pos[, bs, drop = FALSE] & mean_fin[, bs, drop = FALSE], 1, all)
    tab[[paste0("rbsize_", md, "_valid")]] <- apply(nonneg[, bs, drop = FALSE] & mean_fin[, bs, drop = FALSE], 1, all)
    tab[[paste0("kbal_", md, "_valid")]]   <- apply(pos[, kb, drop = FALSE] & mean_fin[, kb, drop = FALSE], 1, all)
  }
  flags <- grep(paste0("^(", paste(VALID.SCALES, collapse = "|"), ")_.*_valid$"), names(tab))
  tab$inference_set <- rowSums(tab[, flags]) > 0
  tab$in_matched_set <- apply(pos[, .CONTRAST.GROUPS, drop = FALSE] & is.finite(mu[, .CONTRAST.GROUPS, drop = FALSE]), 1, all)
  ## The statuses of the weighted method of moments (SPLIT.FITS.W) on the same datasets, for reference; its contrasts use the NB flags.
  wstatus <- sapply(FILTER.GROUPS, gene_fit_status, fits = SPLIT.FITS.W)
  rownames(wstatus) <- genes
  for (g in FILTER.GROUPS) { tab[[paste0(g, ".w_disp")]] <- SPLIT.FITS.W[[g]]$DISP; tab[[paste0(g, ".w_status")]] <- wstatus[, g] }
  tab
})
VALID.COLS <- grep(paste0("^(", paste(VALID.SCALES, collapse = "|"), ")_.*_valid$"), names(GENE.TABLE), value = TRUE)
GENES.INFER <- GENE.TABLE$gene[GENE.TABLE$inference_set]
## GENES is the matched set, the genes every log2 analysis and every main-text comparison uses
GENES <- GENE.TABLE$gene[GENE.TABLE$in_matched_set]

## The reach of every comparison. EXCLUDED.COUNTS gives, per contrast and scale, the genes whose fits define it (each of which is tested) and the genes excluded
## by reason (no fit, zero estimate, low mean). GENE.SET.SIZES lists the size of every per-contrast set (supplementary tables use each set) and of the matched set
## (main text). No gene is dropped silently: each analysis states the set it used.
EXCLUDED.COUNTS <- do.call(rbind, Map(exclusion_row, rep(.OUT_MODES, each = length(VALID.SCALES)), rep(VALID.SCALES, times = length(.OUT_MODES)), MoreArgs = list(tab = GENE.TABLE)))
GENE.SET.SIZES <- data.frame(set = c(VALID.COLS, "inference_set", "in_matched_set"), genes = c(colSums(GENE.TABLE[, VALID.COLS]), sum(GENE.TABLE$inference_set), sum(GENE.TABLE$in_matched_set)),
                             of = nrow(GENE.TABLE), row.names = NULL)
print(EXCLUDED.COUNTS, row.names = FALSE)
print(GENE.SET.SIZES, row.names = FALSE)
cat(sprintf("Matched set: %d of %d genes (informative mean and phi > 0 in every contrast dataset)\n", length(GENES), nrow(GENE.TABLE)))

write.csv(GENE.TABLE,             file.path(TABLE.DIR, "gene_master_table.csv"),          row.names = FALSE)
write.csv(EXCLUDED.COUNTS,        file.path(TABLE.DIR, "gene_excluded_counts.csv"),       row.names = FALSE)
write.csv(GENE.SET.SIZES,         file.path(TABLE.DIR, "gene_set_sizes.csv"),             row.names = FALSE)

# Create the bootstrap input file. The jobs run on the inference set (GENES.INFER), the genes for which at least one contrast is defined, so each
# *.INFER object below holds those genes; after the cluster round trip the objects of the same names without the suffix are rebuilt on GENES (the matched set).
# The jobs read the offsets (CONTRAST.EXPOS, keyed by dataset as the fits used them), which every bootstrap replicate reads for its resampled cells.
CONTRAST.MATS.INFER <- lapply(SPLIT.FIT.MATS, function(m) m[GENES.INFER, , drop = FALSE])
CONTRAST.EXPOS <- SPLIT.FIT.EXPOS
CONTRAST.FITS.INFER <- lapply(SPLIT.FITS, function(fr) data.frame(MU = fr[GENES.INFER, "MU"], DISP = fr[GENES.INFER, "DISP"], row.names = GENES.INFER))

# The contrasts the fits of each gene define (GENE.TABLE flags by scale and mode): the jobs set every other contrast of the gene to NA (apply_gate()).
GATES <- as.matrix(GENE.TABLE[match(GENES.INFER, GENE.TABLE$gene), VALID.COLS])
colnames(GATES) <- sub("_valid$", "", colnames(GATES)); rownames(GATES) <- GENES.INFER

## ---- The staged bootstrap (Methods: Bootstrap tests of significance) ----
## Replicates are drawn in stages, and a gene gets more replicates only where they could change a call. Every gene gets N.BOOT.STAGE[["stage1"]] replicates. A
## family (the mean contrasts, or those that need a dispersion fit) continues to N.BOOT.STAGE[["stage3"]] fresh replicates, and then to N.BOOT.STAGE[["stage4"]], while some test that
## decides a call is unsettled: the Monte Carlo bound on its p-value (level 1 - STAGE.EPS, from its null-side count) reaches the band where its BH cutoff lies,
## so more replicates could move it across the cutoff (stage_unsettled()). The tests that decide calls are every sign test in its genome-wide BH family and the
## equivalence and split tests of the gene's current branch in each classification scheme, within that branch. A clearly significant, clearly equivalent or
## clearly null gene stops after the first stage. The p-value and interval of each contrast come from its gene's final stage, the mean and the
## dispersion family staged separately, so a mean contrast that needs more replicates forces no dispersion refits. Each stage's draws come from its own draw
## plan (make_draw_plan(): parents and undivided hybrid cells resampled, each copy keeping its partition memberships, draw b seeded from the plan's seed and b),
## so the jobs draw their own indices and later stages are fresh. Stage 1 runs N.BOOT.REP seed replicates; replicate 1 is the first stage and the others
## check seed adequacy.
N.BOOT.STAGE <- c(stage1 = N.BOOT, stage3 = 10000, stage4 = 100000)   # replicates of stage 1 (rerun with the shift as stage 2), stage 3 and stage 4
STAGE.EPS    <- 0.001                      # Monte Carlo error level of the bound on each p-value: a family continues while a call-deciding test's bound meets its BH cutoff band
N.STAGE.ARRAY <- 20                         # gene blocks of stages 3 and 4, one array task each (gene_boot_stage.sub --array=1-20)
DRAW.SPLITS <- list(HYC = SPLIT.IDX.MEAN$c, HYC.N = SPLIT.IDX.DISP$c, HYC.K = SPLIT.IDX.KBAL$c, HYC.Z = SPLIT.IDX.BSIZE$c)
BOOT.PLANS <- list(rep = lapply(SEED.BOOT + seq_len(N.BOOT.REP) - 1, function(seed) make_draw_plan(NCELLS, N.BOOT.STAGE[["stage1"]], seed, splits = DRAW.SPLITS)),
                   stage3 = make_draw_plan(NCELLS, N.BOOT.STAGE[["stage3"]], SEED.BOOT + 1000, splits = DRAW.SPLITS),
                   stage4 = make_draw_plan(NCELLS, N.BOOT.STAGE[["stage4"]], SEED.BOOT + 2000, splits = DRAW.SPLITS))

## Margins of the classes (Methods: Classification). An equivalence test asks whether a contrast lies within +-delta of zero (equiv_boot_p()). The log2
## dispersion and burst size take delta = log2(1.15), a 15% change in phi (burst frequency, alpha = 1 / phi, has the dispersion's log2 contrasts with the sign
## reversed and so the same margin); kinetic balance, kappa = 1 / (mu phi^2), carries phi squared and takes twice
## that. log2 beta and log2 kappa also carry the mean contrast (log2 beta = log2 mu + log2 phi, log2 kappa = -log2 mu - 2 log2 phi); their margins are the change
## a delta_phi change in phi alone produces, which exceeds the change the mean alone produces at its own margin as long as delta_mu < delta_phi, which holds when
## log2 mu is estimated more precisely than log2 phi and is checked below. The mean takes the margin that is the same multiple of its median SE as the dispersion margin is of the dispersion's, so the mean and the noise are
## tested alike: delta_mu = delta_phi median SE(log2 mu) / median SE(log2 phi), each SE that of the parental contrast (the pilot SEs of the two parents
## combined), both medians over the same pilot genes, those with no zero or failed replicate (PILOT.RESOLVED). The pilot SEs are of natural logs, so each
## is divided by log(2) to give log2 SEs. The pilot fixes the margins before any bootstrap job, and the jobs compute the equivalence p-values with them.
CLASS.DELTA.PHI <- log2(1.15)
CLASS.MARGIN <- local({
  res <- PILOT.SE$gene %in% PILOT.RESOLVED
  se_mu  <- median(sqrt(PILOT.SE$MIX.SC_logmu_se^2 + PILOT.SE$MIX.SE_logmu_se^2)[res], na.rm = TRUE) / log(2)
  se_phi <- median(sqrt(PILOT.SE$MIX.SC_logdisp_se^2 + PILOT.SE$MIX.SE_logdisp_se^2)[res], na.rm = TRUE) / log(2)
  structure(c(mean = CLASS.DELTA.PHI * se_mu / se_phi, disp = CLASS.DELTA.PHI, bsize = CLASS.DELTA.PHI, kbal = 2 * CLASS.DELTA.PHI, mdisp = CLASS.DELTA.PHI),
            se_phi = se_phi)            # the median SE of the parental log2 phi contrast, which also scales the co-expression margin (Section 4)
})
stopifnot(all(names(CLASS.MARGIN) == .CLASS.QUANTITIES), all(is.finite(CLASS.MARGIN) & CLASS.MARGIN > 0),
          "the mean margin must be below the dispersion margin, so the margins of burst size and kinetic balance can rest on their phi part" =
            CLASS.MARGIN[["mean"]] < CLASS.MARGIN[["disp"]])
cat("Margins of the equivalence tests (log2):\n"); print(round(CLASS.MARGIN, 4))

## Mean-adjusted dispersion (Methods: Mean-adjusted dispersion; supplement). log2 phi falls with log2 mu across genes, so a gene whose mean changes also moves
## its expected phi. Each group (Pc, Pe, Hc, He) gets its own trend of log2 phi in log2 mu, fitted once on the observed fits of all its cells (the hybrid
## alleles on all hybrid cells, unscaled) and held fixed; every replicate takes the residual of log2 phi from its group's trend at its own
## mean (boot_contrasts_one(trend = )), giving the quantity mdisp. Group-specific trends remove any shift shared by the hybrid alleles, so mdisp needs no
## shared shift and its inheritance contrasts compare each genome with its own trend.
MDISP.TREND <- lapply(c(Pc = "MIX.SC", Pe = "MIX.SE", Hc = "HYB.SC", He = "HYB.SE"), function(k) mdisp_trend_fit(CONTRAST.FITS.INFER[[k]]))

## ---- Cluster round trip 1: Rscript gene_boot.R, stage 1 (job array, one task per seed replicate) ----
## gene_boot.R reads gene_boot_inputs.rda and writes gene_boot_output_<k>of<K>.rda (BOOT.CONTRASTS) for seed replicate k, unshifted.
## Every p-value is the bootstrap sign test on these replicates (sign_boot_p(), Methods: Tests of contrasts), computed in the job beside each estimate and interval,
## with each replicate's side of zero read from products of its fitted values (.all_signs()).
## The cluster scripts read the objects under their plain names, with GENES the genes to run, so the inputs are saved from an environment that
## holds the inference-set objects under those names.
## boot_contrasts_one() refits the 18 contrast groups only (.CONTRAST.GROUPS), so the job receives their count matrices alone.
JOB.INPUTS <- list2env(list(CONTRAST.MATS = CONTRAST.MATS.INFER[.CONTRAST.GROUPS], CONTRAST.EXPOS = CONTRAST.EXPOS, CONTRAST.FITS = CONTRAST.FITS.INFER, GENES = GENES.INFER,
                            BOOT.PLANS = BOOT.PLANS, GATES = GATES, CLASS.MARGIN = CLASS.MARGIN, MDISP.TREND = MDISP.TREND))
save(list = ls(JOB.INPUTS), envir = JOB.INPUTS, file = file.path(INPUT.DIR, "gene_boot_inputs.rda"))
BOOT.CONTRASTS.REPS.INFER <- load_replicates("gene_boot", "BOOT.CONTRASTS", N.BOOT.REP, expected = length(GENES.INFER))
stopifnot(identical(sort(BOOT.CONTRASTS.REPS.INFER[[1]]$gene), sort(GENES.INFER)))
## ---- end cluster round trip 1 ----

## Shared shift (Methods: Hybrid noise shift). Both hybrid alleles are noisier than the parents by an amount that falls with expression (checks MID1 to MID6). log2 Xi
## is one straight line, fitted by bisquare robust regression, of the mid log2 dispersion contrast Delta_dom on log2 mu_H, the geometric per-genome hybrid mean of
## the allele fits on all hybrid cells, over calibrator genes (DOM.ADJ.CAL) whose Delta_dom should sit near zero but for the shared shift: genes whose trans and
## total log2 dispersion contrasts are both shown equivalent to zero at the first stage (equivalence p-values against CLASS.MARGIN, BH across genes, q <
## DOM.ADJ.SIG), the rule the classes use, and whose observed Delta_dom is finite (no zero dispersion in any group). Both contrasts are free of Xi. Equivalence
## needs precision, so the calibrators lean toward high expression; the line is therefore evaluated at every gene's log2 mu_H, beyond their range too
## (dom_shift_curve(extend = TRUE)). The calibrator set and the line are fixed from the observed data, and DOM.SHIFT holds each gene's log2 Xi: every later stage
## applies the same log2 Xi in the observed data and in every replicate, so the tests and intervals treat Xi as known. For comparison, DOM.SHIFT.NONSIG is the line
## on the genes whose trans and total contrasts are merely not significant, held at its end values; it enters no contrast. LOG2.MU.H is each gene's log2 mu_H.
DOM.ADJ.SIG  <- 0.05      # BH level of the calibrator genes' equivalence tests (trans and total log2 dispersion contrasts both below it)
BOOT.STAGE1 <- BOOT.CONTRASTS.REPS.INFER[[1]]
STAGE1.Q <- lapply(c(trans = "disp_trans_p", total = "disp_total_p"), function(k) p.adjust(BOOT.STAGE1[[k]], method = "BH"))
STAGE1.QE <- lapply(c(trans = "disp_trans_pe", total = "disp_total_pe"), function(k) p.adjust(BOOT.STAGE1[[k]], method = "BH"))
LOG2.MU.H <- local({
  l <- 0.5 * (log2(CONTRAST.FITS.INFER$HYB.SC$MU) + log2(CONTRAST.FITS.INFER$HYB.SE$MU)); l[!is.finite(l)] <- NA
  setNames(l, rownames(CONTRAST.FITS.INFER$HYB.SC))[BOOT.STAGE1$gene]
})
DOM.ADJ.FIN <- is.finite(LOG2.MU.H) & is.finite(BOOT.STAGE1$disp_mid_est)
DOM.ADJ.CAL <- (STAGE1.QE$trans < DOM.ADJ.SIG) %in% TRUE & (STAGE1.QE$total < DOM.ADJ.SIG) %in% TRUE & DOM.ADJ.FIN
DOM.ADJ.CAL.NONSIG <- (STAGE1.Q$trans >= DOM.ADJ.SIG) %in% TRUE & (STAGE1.Q$total >= DOM.ADJ.SIG) %in% TRUE & DOM.ADJ.FIN
DOM.SHIFT <- dom_shift_curve(BOOT.STAGE1$disp_mid_est, LOG2.MU.H, DOM.ADJ.CAL, extend = TRUE)
DOM.SHIFT.COEF <- attr(DOM.SHIFT, "coef"); DOM.SHIFT <- setNames(as.vector(DOM.SHIFT), BOOT.STAGE1$gene)
DOM.SHIFT.NONSIG <- dom_shift_curve(BOOT.STAGE1$disp_mid_est, LOG2.MU.H, DOM.ADJ.CAL.NONSIG, extend = FALSE)
DOM.SHIFT.NONSIG.COEF <- attr(DOM.SHIFT.NONSIG, "coef"); DOM.SHIFT.NONSIG <- setNames(as.vector(DOM.SHIFT.NONSIG), BOOT.STAGE1$gene)
DOM.SHIFT <- DOM.SHIFT[is.finite(DOM.SHIFT)]      # a gene without a finite log2 mu_H has no shift and no shifted contrasts
cat(sprintf("Shared shift: %d equivalent calibrator genes of %d; log2 Xi = %.3f %+.3f log2 mu_H, fitted over log2 mu_H %.2f to %.2f and extended beyond\n",
            sum(DOM.ADJ.CAL), nrow(BOOT.STAGE1), DOM.SHIFT.COEF[["intercept"]], DOM.SHIFT.COEF[["slope"]], DOM.SHIFT.COEF[["x_min"]], DOM.SHIFT.COEF[["x_max"]]))
cat(sprintf("For comparison, on the %d non-significant calibrators: log2 Xi = %.3f %+.3f log2 mu_H, held outside %.2f to %.2f\n", sum(DOM.ADJ.CAL.NONSIG),
            DOM.SHIFT.NONSIG.COEF[["intercept"]], DOM.SHIFT.NONSIG.COEF[["slope"]], DOM.SHIFT.NONSIG.COEF[["x_min"]], DOM.SHIFT.NONSIG.COEF[["x_max"]]))
# The genes whose shift rests on extrapolation (DOM.SHIFT.EXTRAP): those with log2 mu_H outside the calibrators' range, how far the extended line departs
# there from the same line held at its end values, and the share of them whose departure exceeds a quarter of the dispersion margin, which is the size of
# change that can move an equivalence or sign decision. The shifted contrasts of these genes are the ones the choice to extend the line decides.
DOM.SHIFT.EXTRAP <- local({
  x <- LOG2.MU.H[names(DOM.SHIFT)]; lo <- DOM.SHIFT.COEF[["x_min"]]; hi <- DOM.SHIFT.COEF[["x_max"]]
  held <- DOM.SHIFT.COEF[["intercept"]] + DOM.SHIFT.COEF[["slope"]] * pmin(pmax(x, lo), hi); dev <- DOM.SHIFT - held
  out <- x < lo | x > hi
  data.frame(genes = length(x), below_range = sum(x < lo), above_range = sum(x > hi), median_abs_departure = median(abs(dev[out])),
             max_abs_departure = max(c(0, abs(dev[out]))), share_beyond_quarter_margin = mean(abs(dev[out]) > 0.25 * CLASS.DELTA.PHI), row.names = NULL)
})
cat("Genes outside the calibrators' range of log2 mu_H, where the line is extended:\n"); print(DOM.SHIFT.EXTRAP, digits = 3, row.names = FALSE)

## ---- Cluster round trip 2: Rscript gene_boot.R with GENE_BOOT_STAGE=2 (one task) ----
## The second stage reads gene_boot_inputs.rda and gene_shift_inputs.rda (DOM.SHIFT), reruns the first-stage draws with the fixed shift, and writes
## gene_boot_shift_output.rda (BOOT.CONTRASTS: every first-stage column, the shifted contrasts a<quantity>_<mode>_* and the degrees of dominance k_<quantity>_*
## and kt_<quantity>_*). Its unshifted columns repeat replicate 1 of the first stage exactly, which is checked below.
save(DOM.SHIFT, file = file.path(INPUT.DIR, "gene_shift_inputs.rda"))
load_cluster_output(file.path(OUTPUT.DIR, "gene_boot_shift_output.rda"), "gene_boot.R (stage 2)")
BOOT.CONTRASTS.INFER <- BOOT.CONTRASTS; rm(BOOT.CONTRASTS)
stopifnot(identical(BOOT.CONTRASTS.INFER$gene, BOOT.STAGE1$gene),
          isTRUE(all.equal(BOOT.CONTRASTS.INFER[names(BOOT.STAGE1)], BOOT.STAGE1, check.attributes = FALSE)))
BOOT.CONTRASTS.INFER$n_boot_mean <- BOOT.CONTRASTS.INFER$n_boot_disp <- BOOT.CONTRASTS.INFER$n_boot
## ---- end cluster round trip 2 ----

## ---- Cluster round trips 3 and 4: Rscript gene_boot.R with GENE_BOOT_STAGE=3, then 4 (job arrays over gene blocks, gene_boot_stage.sub) ----
## Each stage reads gene_stage<s>_inputs.rda (STAGE.JOBS: the genes of each family that continue, STAGE.PLAN, STAGE.KEY, N.STAGE.ARRAY) and writes one
## gene_boot_stage<s>_output_<k>of<K>.rda per block (BOOT.MEAN, BOOT.DISP). The later stage's SE, interval and p-value replace those of the earlier one for the
## genes that reached it (merge_boot_stage()); the estimates are the observed contrasts and stay as they are. A stage continues only the genes of the stage
## before it (stage_unsettled(B_only = )), at that stage's replicate count. The cutoffs are recomputed after each stage from the p-values then in hand.
for (st in 3:4) BOOT.CONTRASTS.INFER <- local({
  STAGE.PLAN <- paste0("stage", st)
  b_prev <- N.BOOT.STAGE[[c("stage1", "stage3")[st - 2]]]
  STAGE.JOBS <- lapply(setNames(names(.BOOT.FAMILIES), names(.BOOT.FAMILIES)), function(fam) stage_unsettled(BOOT.CONTRASTS.INFER, fam, STAGE.EPS, B_only = b_prev))
  STAGE.KEY  <- list(stage = st, jobs = STAGE.JOBS, plan = BOOT.PLANS[[STAGE.PLAN]][c("seed", "B")], shift = DOM.SHIFT)
  cat(sprintf("Bootstrap stage %d: %d genes continue for the mean, %d for the dispersion family (%d replicates)\n", st, length(STAGE.JOBS$mean), length(STAGE.JOBS$disp),
              N.BOOT.STAGE[[STAGE.PLAN]]))
  save(STAGE.JOBS, STAGE.PLAN, STAGE.KEY, N.STAGE.ARRAY, file = file.path(INPUT.DIR, sprintf("gene_stage%d_inputs.rda", st)))
  out <- load_stage_blocks(st, N.STAGE.ARRAY, STAGE.KEY, c("BOOT.MEAN", "BOOT.DISP"))
  stopifnot(setequal(out$BOOT.MEAN$gene, STAGE.JOBS$mean), setequal(out$BOOT.DISP$gene, STAGE.JOBS$disp))
  merge_boot_stage(merge_boot_stage(BOOT.CONTRASTS.INFER, out$BOOT.MEAN, "mean"), out$BOOT.DISP, "disp")
})
## ---- end cluster round trips 3 and 4 ----
# Genes by the final stage of each family (columns B_<replicates>), and genes whose calls are still unsettled after the last stage: their Monte Carlo bound
# still meets the BH cutoff band at N.BOOT.STAGE[["stage4"]] replicates, so a call rests on Monte Carlo error at about the level of STAGE.EPS. They are counted,
# not run further.
BOOT.STAGE.COUNTS <- data.frame(family = names(.BOOT.FAMILIES),
                                t(vapply(names(.BOOT.FAMILIES), function(fam) table(factor(BOOT.CONTRASTS.INFER[[paste0("n_boot_", fam)]], levels = N.BOOT.STAGE,
                                                                                          labels = paste0("B_", format(N.BOOT.STAGE, scientific = FALSE, trim = TRUE)))),
                                         integer(length(N.BOOT.STAGE)))),
                                row.names = NULL, check.names = FALSE)
BOOT.STAGE.COUNTS$unsettled_after_last <- vapply(names(.BOOT.FAMILIES), function(fam) length(stage_unsettled(BOOT.CONTRASTS.INFER, fam, STAGE.EPS, B_only = N.BOOT.STAGE[["stage4"]])), integer(1))
cat("Genes by the final stage of each family (columns: replicates), and genes still unsettled after the last stage:\n"); print(BOOT.STAGE.COUNTS, row.names = FALSE)
write.csv(BOOT.STAGE.COUNTS, file.path(TABLE.DIR, "bootstrap_stage_counts.csv"), row.names = FALSE)
# How far Monte Carlo error could still move each BH family (BH.MC.RANGE, bh_mc_family()): the discoveries R at the final p-values and the range [R_min,
# R_max] with every test at the upper or the lower end of its Clopper-Pearson bound (level 1 - STAGE.EPS). The staging rule judges each test against the band
# where the cutoff lies, a band that moves with the other tests, so this range is the family-level check of that rule.
BH.MC.RANGE <- do.call(rbind, lapply(names(.BOOT.FAMILIES), bh_mc_family, bc = BOOT.CONTRASTS.INFER, eps = STAGE.EPS, sig = CLASS.SIG))
cat(sprintf("BH families whose discoveries could move within the Monte Carlo bounds: %d of %d (largest range %d)\n",
            sum(BH.MC.RANGE$R_max > BH.MC.RANGE$R_min), nrow(BH.MC.RANGE), max(BH.MC.RANGE$R_max - BH.MC.RANGE$R_min)))
write.csv(BH.MC.RANGE, file.path(TABLE.DIR, "bh_monte_carlo_range.csv"), row.names = FALSE)

## The moment-estimator flag (Methods Appendix C). w<quantity>_<mode>_flag is TRUE when the weighted moment estimate of a dispersion-family contrast lies
## outside the 95% percentile interval of its Cox-Reid contrast, read from the gene's final bootstrap stage, so the flag compares the moment estimate with the
## interval the tables report. NA when the moment estimate or either bound is undefined. The moment columns come from the first stage; the flag is set here,
## after the stages are merged, and replaces any flag column a first-stage output carries.
BOOT.CONTRASTS.INFER <- local({
  bc <- BOOT.CONTRASTS.INFER
  nm <- as.vector(outer(setdiff(names(.NB.QUANTITIES), "mean"), .OUT_MODES, paste, sep = "_"))
  for (k in nm[paste0("w", nm, "_est") %in% names(bc)]) {
    we <- bc[[paste0("w", k, "_est")]]; lo <- bc[[paste0(k, "_lo")]]; hi <- bc[[paste0(k, "_hi")]]
    bc[[paste0("w", k, "_flag")]] <- ifelse(is.na(we) | is.na(lo) | is.na(hi), NA, we < lo | we > hi)
  }
  bc
})



## BURST.CONTRASTS holds, per gene and mode, the observed estimate, the bootstrap SE and 95% percentile interval (_est, _se, _lo, _hi) of every contrast, and for
## the NB estimator the sign-test p-value (_p, sign_boot_p()): the mean (log2), the dispersion (disp, log2 phi; rdisp, raw phi), the raw burst frequency (ralpha,
## alpha = 1 / phi, from the noise partition), the burst size (bsize, mean plus disp in log2 space, and rbsize, raw mu phi, both from the burst size partition)
## and the kinetic balance (kbal, minus mean minus 2 disp, and rkbal, raw 1 / (mu phi^2), both from the kinetic balance partition), in the modes total, cis,
## trans, mid (Delta_dom), par_sc and par_se (Delta_H,Pc and Delta_H,Pe) and inh_c and inh_e (the allelic inheritance contrasts); every mode on the hybrid alleles
## but cis uses the trans cells. log2 alpha = -log2 phi, so it takes the disp estimate with its sign reversed and the disp p-value. A replicate at a zero mean or
## dispersion stays in the draws as +-Inf, so a log2 interval can be one-sided or unbounded. The a<quantity>_<mode> columns are the same contrasts after the
## shared shift (DOM.SHIFT), in the modes it moves (.SHIFT.QUANTITIES); k_<quantity>_* and kt_<quantity>_* the degrees of dominance from them, descriptors
## that enter no test. For the classified quantities (mean, disp, bsize, kbal), <quantity>_cmt_* is cis minus trans with its sign-test p-value, and _pe the
## equivalence p-value against CLASS.MARGIN of every contrast the classes use (total, cis, trans, cmt and the shifted hybrid contrasts). The w* columns
## repeat the dispersion quantities with the weighted method of moments (Methods Appendix C) on the same resamples, estimates and intervals only, and
## w<quantity>_<mode>_flag marks a moment estimate outside the Cox-Reid percentile interval of the final stage (set above). A contrast the observed fits do
## not define (GATES) is NA throughout.
## The SE, interval and p-value of each contrast come from its gene's final bootstrap stage, the mean family and the dispersion family staged separately
## (n_boot_mean, n_boot_disp: 1,000, 10,000 or 100,000 replicates); the moment columns and the mean-dispersion correlations come from the first stage;
## fs_<dataset>_* count the fitted, boundary and failed refits of the final stage.
## PR holds the sign-test p-values with their BH q-values (Methods: Multiple testing): one family per p column, every contrast (the parental and inheritance
## contrasts included) and every quantity, before and after the shared shift, each adjusted over the genes that have a p-value in it. The equivalence p-values
## (_pe) and the split tests of the classes, cis - trans (_cmt_) among them, are adjusted within the branches of the classification instead (classify_two_test(),
## Section 3), so cis - trans has no genome-wide family. CLASS.SIG is the BH level of every significant call and of the classes (Sections 2, 3 and 8).
CLASS.SIG <- 0.05
BURST.CONTRASTS.INFER <- cbind(BOOT.CONTRASTS.INFER, log2_mu_H = unname(LOG2.MU.H[BOOT.CONTRASTS.INFER$gene]), dom_calibrator = DOM.ADJ.CAL[match(BOOT.CONTRASTS.INFER$gene, BOOT.STAGE1$gene)],
                               dom_shift = unname(DOM.SHIFT[BOOT.CONTRASTS.INFER$gene]))
PR.INFER <- local({
  df <- BURST.CONTRASTS.INFER[, c("gene", grep("_p$", grep("_cmt_", names(BURST.CONTRASTS.INFER), value = TRUE, invert = TRUE), value = TRUE))]
  for (nm in setdiff(names(df), "gene")) df[[sub("_p$", "_q", nm)]] <- p.adjust(df[[nm]], method = "BH")
  df
})

## Fit status of every contrast dataset: the observed fits and the bootstrap refits of the final stage of the dispersion family, each fitted (phi > 0), on the
## boundary (phi = 0, from the zero rule) or failed (no finite phi; a failed refit counts as zero).
FIT.STATUS.COUNTS <- local({
  rows <- list()
  for (grp in .CONTRAST.GROUPS) {
    ph <- CONTRAST.FITS.INFER[[grp]]$DISP
    fs <- vapply(c("fit", "bnd", "fail"), function(k) sum(BURST.CONTRASTS.INFER[[paste0("fs_", grp, "_", k)]], na.rm = TRUE), numeric(1))
    rows[[length(rows) + 1]] <- data.frame(dataset = grp, obs_fitted = sum(ph > 0, na.rm = TRUE), obs_boundary = sum(ph == 0, na.rm = TRUE), obs_failed = sum(!is.finite(ph)),
                                           boot_fitted = fs[["fit"]], boot_boundary = fs[["bnd"]], boot_failed = fs[["fail"]], row.names = NULL)
  }
  do.call(rbind, rows)
})
cat("Fit status by dataset (observed genes; bootstrap refits summed over genes and replicates):\n"); print(FIT.STATUS.COUNTS, row.names = FALSE)
write.csv(FIT.STATUS.COUNTS, file.path(TABLE.DIR, "fit_status_counts.csv"), row.names = FALSE)
# A failed refit counts as a zero dispersion, which puts a log2 contrast at +-Inf on the side of the group that failed; failures are expected only where counts
# are low and the noise is near the Poisson limit, but a failure in one group pushes a contrast one way. The rates that make this acceptable are set here,
# before the results are read: FIT.FAIL.MAX for the share of a dataset's refits that fail, and FIT.FAIL.GENE for one gene's share in any of its datasets.
# FIT.FAIL.FLAG marks the genes above FIT.FAIL.GENE, and FIT.FAIL.SUMMARY counts their significant dispersion-family calls, which rest partly on failures.
FIT.FAIL.MAX <- 0.01; FIT.FAIL.GENE <- 0.05
FIT.STATUS.COUNTS$boot_fail_share <- FIT.STATUS.COUNTS$boot_failed / (FIT.STATUS.COUNTS$boot_fitted + FIT.STATUS.COUNTS$boot_boundary + FIT.STATUS.COUNTS$boot_failed)
if (any(FIT.STATUS.COUNTS$boot_fail_share > FIT.FAIL.MAX, na.rm = TRUE))
  warning(sprintf("bootstrap refits fail in more than %.0f%% of the replicates of %s; inspect those fits before reading their contrasts", 100 * FIT.FAIL.MAX,
                  paste(FIT.STATUS.COUNTS$dataset[FIT.STATUS.COUNTS$boot_fail_share > FIT.FAIL.MAX], collapse = ", ")), call. = FALSE)
FIT.FAIL.FLAG <- local({
  bc <- BURST.CONTRASTS.INFER; flag <- rep(FALSE, nrow(bc))
  for (grp in .CONTRAST.GROUPS) flag <- flag | (bc[[paste0("fs_", grp, "_fail")]] / bc$n_boot_disp > FIT.FAIL.GENE) %in% TRUE
  setNames(flag, bc$gene)
})
FIT.FAIL.SUMMARY <- local({
  sig <- rep(FALSE, nrow(PR.INFER))
  for (k in grep("^a?(disp|bsize|kbal|rdisp|ralpha|rbsize|rkbal)_.*_q$", names(PR.INFER), value = TRUE)) sig <- sig | (PR.INFER[[k]] < CLASS.SIG) %in% TRUE
  data.frame(genes_flagged = sum(FIT.FAIL.FLAG), significant_disp_calls_flagged = sum(FIT.FAIL.FLAG[PR.INFER$gene] & sig))
})
cat(sprintf("Genes with refits failing in more than %.0f%% of replicates in a dataset: %d (with a significant dispersion-family call: %d)\n",
            100 * FIT.FAIL.GENE, FIT.FAIL.SUMMARY$genes_flagged, FIT.FAIL.SUMMARY$significant_disp_calls_flagged))

## Correlation of the mean and dispersion errors on shared cells (Methods Appendix F). Fitted on the same cells, the errors of mu and phi are uncorrelated only
## when the counts follow the NB (a gamma expression factor); disjoint cells leave them uncorrelated whatever the factor. The stage-1 job records, per gene,
## the correlation over its replicates of log2 mu and log2 phi in every contrast group (mdcor_<dataset>) and of the log2 mean and log2 dispersion contrasts
## of cis and trans in each partition, the mean (chi_mu), dispersion (chi_phi), kinetic balance (chi_kappa) and burst size (chi_beta) partitions
## (mdcor_<mode>, .MDCOR.MODES), each pair fitted on the same cells; the parental contrast is cor_total, the same in every partition. MD.COR.SUMMARY gives
## their quartiles across genes, one row per group (unit Pc, Pe, Hc, He with its cells and partition) and per contrast (unit total, cis, trans). Kinetic balance and burst size fit the mean and dispersion of each group on the same cells, so a correlation away from zero
## enters the variance of their contrasts, which the bootstrap SEs carry.
MD.COR.SUMMARY <- local({
  bc <- BURST.CONTRASTS.INFER; ds <- .CONTRAST.GROUPS; md <- c("total", .MDCOR.MODES)
  part <- c(none = "mean", N = "dispersion", K = "kinetic balance", Z = "burst size", n = "dispersion", k = "kinetic balance", z = "burst size")
  dsx <- ifelse(grepl("\\.[NKZ]$", ds), sub(".*\\.", "", ds), "none"); mdx <- ifelse(grepl("_[nkz]$", md), sub(".*_", "", md), "none")
  spec <- rbind(
    data.frame(level = "group", item = ds, column = paste0("mdcor_", ds),
               unit = ifelse(ds == "MIX.SC", "Pc", ifelse(ds == "MIX.SE", "Pe", ifelse(grepl("\\.SC", ds), "Hc", "He"))),
               cells = ifelse(startsWith(ds, "MIX"), "all parental", ifelse(startsWith(ds, "HYC"), "cis", "trans")),
               partition = ifelse(startsWith(ds, "MIX"), "parents", unname(part[dsx]))),
    data.frame(level = "contrast", item = md, column = ifelse(md == "total", "cor_total", paste0("mdcor_", md)), unit = sub("_[nkz]$", "", md),
               cells = ifelse(md == "total", "all parental", ifelse(startsWith(md, "cis"), "cis", "parents and trans")),
               partition = ifelse(md == "total", "parents", unname(part[mdx]))))
  stopifnot("the gene_boot.R stage-1 output lacks the mdcor_* columns; rerun stage 1 with the current R/functions.R" = all(spec$column %in% names(bc)))
  spec$genes <- vapply(spec$column, function(k) sum(is.finite(bc[[k]])), integer(1))
  q <- t(vapply(spec$column, function(k) quantile(bc[[k]], c(0.25, 0.5, 0.75), na.rm = TRUE, names = FALSE), numeric(3)))
  data.frame(spec, q25 = q[, 1], median = q[, 2], q75 = q[, 3], row.names = NULL)
})
cat("Correlation of the mean and dispersion errors over the bootstrap replicates, on shared cells (quartiles across genes):\n"); print(MD.COR.SUMMARY, digits = 3, row.names = FALSE)
write.csv(MD.COR.SUMMARY, file.path(TABLE.DIR, "mean_disp_error_correlation.csv"), row.names = FALSE)

## The shared shift reported by its median within equal-count deciles of log2 mu_H (all genes with a finite log2 mu_H), with the calibrator count and the median
## Delta_dom(log2 phi) of the calibrators before and after the shift in each decile, and the calibrator count and median shift under the non-significance rule
## (DOM.SHIFT.NONSIG), so the deciles where the equivalent calibrators are few show how far the two lines differ; and per mode the median Delta_dom and the significant calls before and after.
DOM.SHIFT.DECILES <- local({
  x <- BURST.CONTRASTS.INFER$log2_mu_H; ok <- is.finite(x)
  dec <- cut(x, unique(quantile(x[ok], 0:10 / 10)), include.lowest = TRUE, labels = FALSE)
  cal <- BURST.CONTRASTS.INFER$dom_calibrator; d <- BURST.CONTRASTS.INFER$disp_mid_est; a <- BURST.CONTRASTS.INFER$adisp_mid_est
  i0 <- match(BURST.CONTRASTS.INFER$gene, BOOT.STAGE1$gene); calns <- DOM.ADJ.CAL.NONSIG[i0] %in% TRUE; shns <- DOM.SHIFT.NONSIG[BURST.CONTRASTS.INFER$gene]
  rows <- list()
  for (k in sort(unique(dec[ok]))) {
    i <- dec %in% k
    rows[[length(rows) + 1]] <- data.frame(
      decile = k, log2_mu_H_from = min(x[i]), log2_mu_H_to = max(x[i]), genes = sum(i), median_shift = median(BURST.CONTRASTS.INFER$dom_shift[i], na.rm = TRUE),
      calibrators = sum(cal[i]), median_dom_calibrators = median(d[i & cal], na.rm = TRUE), median_adjusted_dom_calibrators = median(a[i & cal], na.rm = TRUE),
      calibrators_nonsig = sum(calns[i]), median_shift_nonsig = median(shns[i], na.rm = TRUE), row.names = NULL)
  }
  do.call(rbind, rows)
})
DOM.ADJ.SUMMARY <- local({
  rows <- list()
  for (md in .DOM.MODES) {
    d <- BURST.CONTRASTS.INFER[[paste0("disp_", md, "_est")]]; a <- BURST.CONTRASTS.INFER[[paste0("adisp_", md, "_est")]]
    rows[[length(rows) + 1]] <- data.frame(mode = md, genes = sum(is.finite(d)), median_d = median(d, na.rm = TRUE), median_adjusted_d = median(a, na.rm = TRUE),
                                           significant_unadjusted = sum(PR.INFER[[paste0("disp_", md, "_q")]] < CLASS.SIG, na.rm = TRUE),
                                           significant_adjusted = sum(PR.INFER[[paste0("adisp_", md, "_q")]] < CLASS.SIG, na.rm = TRUE), row.names = NULL)
  }
  do.call(rbind, rows)
})
cat("Shared shift log2 Xi by decile of log2 mu_H:\n"); print(DOM.SHIFT.DECILES, digits = 3, row.names = FALSE)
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
## (the fits and the count matrices) stay on GENES, the genes with informative means and phi > 0 in all 18 contrast datasets, which the sections that
## need every dataset (co-expression, intrinsic and extrinsic noise) use. The BH q-values come from the full inference set.
CONTRAST.MATS  <- lapply(CONTRAST.MATS.INFER, function(m) m[GENES, , drop = FALSE])
CONTRAST.FITS  <- lapply(CONTRAST.FITS.INFER, function(f) f[GENES, , drop = FALSE])
BOOT.CONTRASTS.REPS <- lapply(BOOT.CONTRASTS.REPS.INFER, function(d) { d <- d[match(GENES.INFER, d$gene), ]; rownames(d) <- NULL; d })
BOOT.CONTRASTS <- BOOT.CONTRASTS.REPS[[1]]
BURST.CONTRASTS <- BURST.CONTRASTS.INFER[match(GENES.INFER, BURST.CONTRASTS.INFER$gene), ]; rownames(BURST.CONTRASTS) <- NULL
PR             <- PR.INFER[match(GENES.INFER, PR.INFER$gene), ]; rownames(PR) <- NULL
stopifnot(identical(BURST.CONTRASTS$gene, GENES.INFER), identical(PR$gene, GENES.INFER), all(GENES %in% GENES.INFER))
## Errors-in-variables correlation of the mean and dispersion contrasts per mode, with a gene-resampling 95% interval (eiv_mode_ci_row(); NA when more than
## half the resamples fail).
EIV.CI <- do.call(rbind, lapply(c("cis", "trans", "total"), eiv_mode_ci_row, contrasts = BURST.CONTRASTS, B = 2000))
cat("Mean-dispersion coupling corrected for measurement error, with gene-resampling 95% intervals:\n"); print(EIV.CI, digits = 3, row.names = FALSE)
write.csv(EIV.CI, file.path(TABLE.DIR, "eiv_mean_disp_intervals.csv"), row.names = FALSE)

# Diagnostic panel, before classification exists: top row cis vs trans
# (mean, dispersion, burst size), middle row mean vs dispersion
# (total, cis, trans), bottom row burst kinetics (total, cis,
# trans)
fig_pdf("extra/contrasts_panels.pdf", 13, 13, useDingbats = TRUE)
par(mfrow = c(3, 3), mar = c(4, 4, 3, 1))
local(for (panel in list(c("cis_trans", "mean"), c("cis_trans", "disp"), c("cis_trans", "bsize"),
                         c("mean_disp", "total"), c("mean_disp", "cis"), c("mean_disp", "trans"),
                         c("burst_kinetics", "total"), c("burst_kinetics", "cis"), c("burst_kinetics", "trans")))
  plot_contrast_scatter(BURST.CONTRASTS, panel[1], panel[2]))
dev.off()

## 2.4 Bootstrap adequacy check
# Compares per-gene stage-1 bootstrap SEs between seed replicates 1 and 2 (N.BOOT replicates each, BOOT.CONTRASTS.REPS); the staged SEs are not compared.
# Seed-adequate SEs correlate at 0.9 or more between the replicates, with an SE ratio near 1.
fig_pdf("extra/S_gene_seed_compare.pdf", 6, 9)
par(mfrow = c(3, 2))
GENE.SEED.CHECK <- lapply(c(total = "total", cis = "cis", trans = "trans"), function(m)
  list(mean = gene_seed_compare(BOOT.CONTRASTS.REPS[[1]], BOOT.CONTRASTS.REPS[[2]], "mean", m), disp = gene_seed_compare(BOOT.CONTRASTS.REPS[[1]], BOOT.CONTRASTS.REPS[[2]], "disp", m)))
dev.off()
GENE.SEED.CHECK.TABLE <- do.call(rbind, lapply(names(GENE.SEED.CHECK), seed_check_rows, checks = GENE.SEED.CHECK, count_label = "n_genes"))
cat("Gene bootstrap SEs, seed replicate 1 against 2:\n"); print(GENE.SEED.CHECK.TABLE, digits = 3, row.names = FALSE)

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

## The program score's inputs per group (each parent and the hybrid cells): each cell's summed count of the marker genes (both alleles in a hybrid cell) and its depth factor, named by barcode.
## state_scores() builds each gene's score from them, leaving the gene's own count out when it is a marker.
STATE.COND <- list(cells = list(Pc = list(total = colSums(MIX.SC[STATE.MEMBERS, , drop = FALSE]), lib = EXPO.MIX.SC),
                                Pe = list(total = colSums(MIX.SE[STATE.MEMBERS, , drop = FALSE]), lib = EXPO.MIX.SE),
                                H  = list(total = colSums(HYB.SC[STATE.MEMBERS, , drop = FALSE]) + colSums(HYB.SE[STATE.MEMBERS, , drop = FALSE]), lib = EXPO.HYB)),
                   members = STATE.MEMBERS, pseudo = 0.5)
STATE.SCORE.SUMMARY <- local({
  out <- list()
  for (grp in names(STATE.COND$cells)) {
    sc <- log2(STATE.COND$cells[[grp]]$total + STATE.COND$pseudo) - log2(STATE.COND$cells[[grp]]$lib); sc <- sc - median(sc)
    out[[grp]] <- data.frame(group = grp, cells = length(sc), mean_count = mean(STATE.COND$cells[[grp]]$total), q90 = unname(quantile(sc, 0.9)),
                             q99 = unname(quantile(sc, 0.99)), max = max(sc), row.names = NULL)
  }
  do.call(rbind, out)
})
cat("Program score per group (log2, centred at the group median):\n"); print(STATE.SCORE.SUMMARY, digits = 3, row.names = FALSE)

## ---- Cluster round trip: Rscript gene_cond.R (job array over gene blocks) ----
## gene_cond.R reads gene_cond_inputs.rda and writes gene_cond_output_<k>of<K>.rda (COND.CONTRASTS for gene block k, and COND.KEY). It uses the draws of
## the first bootstrap stage (DRAWS.STAGE1, seed replicate 1), so its unconditioned estimates are those of BURST.CONTRASTS and the paired changes compare the two fits on the same
## cells. COND.KEY fingerprints the inputs. gene_cond.R refits the 18 contrast groups and reads the hybrid alleles on all cells for the program score of a
## marker gene (state_scores()), so the job receives those count matrices. DRAWS.STAGE1 lists the first-stage draws (plan_draw() gives the same draws in gene_boot.R).
DRAWS.STAGE1 <- make_draws(NCELLS, N.BOOT.STAGE[["stage1"]], SEED.BOOT, splits = DRAW.SPLITS)
COND.KEY <- list(genes = GENES.INFER, n_draws = length(DRAWS.STAGE1), members = STATE.MEMBERS, totals = vapply(STATE.COND$cells, function(x) sum(x$total), numeric(1)),
                 blocks = N.COND.ARRAY, shift = DOM.SHIFT)
JOB.INPUTS <- list2env(list(CONTRAST.MATS = CONTRAST.MATS.INFER[c(.CONTRAST.GROUPS, "HYB.SC", "HYB.SE")], CONTRAST.EXPOS = CONTRAST.EXPOS, GENES = GENES.INFER,
                            DRAWS = DRAWS.STAGE1,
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
  stopifnot(is.finite(dev), dev < 1e-6)
})

## Flags. For every tested quantity (the log2 mean, the log2 and raw dispersion, the raw burst frequency, the log2 and raw burst size and kinetic balance) and
## mode: a significant unconditioned call (BH q below STATE.FLAG.SIG) whose conditioned 95% bootstrap interval contains zero and whose paired change excludes zero.
## The shifted contrasts (a<quantity>, the modes the shared shift moves) are flagged from their own conditioned fits, which carry the same fixed shift.
STATE.FLAG.QUANTITIES <- c("mean", "disp", "rdisp", "ralpha", "bsize", "rbsize", "kbal", "rkbal", paste0("a", names(.SHIFT.QUANTITIES)))
## Per quantity and mode the flags go into BURST.CONTRASTS, and two tables are built: STATE.FLAG.SUMMARY, the significant calls, the flagged ones, those whose
## conditioned interval still excludes zero and the median change among the calls; STATE.FLAGGED, the flagged calls, one row per gene, quantity and mode, with
## both estimates and the change.
STATE.FLAG.TABLES <- local({
  bc <- BURST.CONTRASTS; summary <- list(); flagged <- list()
  for (q in STATE.FLAG.QUANTITIES) for (md in .OUT_MODES) {
    if (!paste0(q, "_", md, "_q") %in% names(PR)) next      # a shifted quantity in a mode the shift leaves unchanged
    sig   <- (PR[[paste0(q, "_", md, "_q")]] < STATE.FLAG.SIG) %in% TRUE
    lo <- COND.CONTRASTS[[paste0("c", q, "_", md, "_lo")]]; hi <- COND.CONTRASTS[[paste0("c", q, "_", md, "_hi")]]
    d_lo <- COND.CONTRASTS[[paste0("d", q, "_", md, "_lo")]]; d_hi <- COND.CONTRASTS[[paste0("d", q, "_", md, "_hi")]]
    fl <- (sig & lo <= 0 & hi >= 0 & (d_lo > 0 | d_hi < 0)) %in% TRUE
    bc[[paste0("stateflag_", q, "_", md)]] <- fl
    summary[[paste(q, md)]] <- data.frame(quantity = q, mode = md, reading = if (md %in% c("total", "cis")) "program effect" else "culture-confounded",
                                          significant = sum(sig), flagged = sum(fl), survive_conditioning = sum(sig & ((lo > 0 | hi < 0) %in% TRUE)),
                                          median_change_sig = median(COND.CONTRASTS[[paste0("d", q, "_", md, "_est")]][sig], na.rm = TRUE), row.names = NULL)
    i <- which(fl)
    if (length(i)) flagged[[paste(q, md)]] <- data.frame(
      gene = bc$gene[i], quantity = q, mode = md, estimate = bc[[paste0(q, "_", md, "_est")]][i], q_value = PR[[paste0(q, "_", md, "_q")]][i],
      conditioned = COND.CONTRASTS[[paste0("c", q, "_", md, "_est")]][i], conditioned_lo = lo[i], conditioned_hi = hi[i],
      change = COND.CONTRASTS[[paste0("d", q, "_", md, "_est")]][i], change_lo = d_lo[i], change_hi = d_hi[i], marker = bc$gene[i] %in% STATE.MEMBERS, row.names = NULL)
  }
  summary <- do.call(rbind, summary); rownames(summary) <- NULL
  flagged <- if (length(flagged)) do.call(rbind, flagged) else data.frame(gene = character(0)); rownames(flagged) <- NULL
  list(burst = bc, summary = summary, flagged = flagged)
})
BURST.CONTRASTS <- STATE.FLAG.TABLES$burst; STATE.FLAG.SUMMARY <- STATE.FLAG.TABLES$summary; STATE.FLAGGED <- STATE.FLAG.TABLES$flagged
rm(STATE.FLAG.TABLES)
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
             s_bar_weighted = sw, s_bar = S.BAR, s_bar_ci_low = unname(quantile(SHARE.BOOT, 0.025)), s_bar_ci_high = unname(quantile(SHARE.BOOT, 0.975)), s_sd = sd(S.HAT))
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

# The two-allele decomposition of the hybrid's noise (Methods Appendix D), from all hybrid cells: per gene the extrinsic and intrinsic variances and the log2 and raw ploidy shifts Lambda and Lambda_raw (the fall in dispersion when the two alleles are summed), on the matched set in
# PLOIDY.SHIFT and PLOIDY.SHIFT.RAW. They are reported only: the inheritance calls compare the per-genome hybrid with the parents.
PLOIDY.COMP <- ploidy_components(HYB.SC, HYB.SE, EXPO.HYB.SC, EXPO.HYB.SE, colSums(HYB.SC), colSums(HYB.SE))
PLOIDY.SHIFT     <- setNames(PLOIDY.COMP$Lambda, rownames(PLOIDY.COMP))[GENES]
PLOIDY.SHIFT.RAW <- setNames(PLOIDY.COMP$Lambda_raw, rownames(PLOIDY.COMP))[GENES]
cat(sprintf("Ploidy shift: median Lambda %.3f (log2), median Lambda_raw %.4f\n", median(PLOIDY.COMP$Lambda, na.rm = TRUE), median(PLOIDY.COMP$Lambda_raw, na.rm = TRUE)))

# Appendix D quantities, reported only: per gene the Hc share of the summed count (c_share, the document's c), the extrinsic and intrinsic variances (sigma2_v,
# sigma2_q, truncated at zero, with their untruncated values sigma2_v_raw and sigma2_q_raw), the intrinsic share omega, the log2 and raw ploidy shifts (Lambda,
# Lambda_raw) and the dispersion of the summed counts phi_sum. The share of genes truncated is printed beside the medians, since truncation lifts a variance near
# zero and piles omega at 0 or 1. ROUTE.CHECK compares the per-genome hybrid dispersion that every dominance contrast uses (the geometric mean of the two allele
# dispersions) with the route through the summed counts (log2 phi_sum + Lambda) on the matched set: their Spearman correlation and the median and spread of their
# log2 difference. The allele and summed fits keep their finite-library floors while sigma2_q is exact, so the route check carries the difference of the floors. PHI.MU.COR is the Spearman correlation of phi with the fitted mean across the genes with an informative mean and phi > 0 in each dataset.
APPENDIX.D <- data.frame(gene = rownames(PLOIDY.COMP), PLOIDY.COMP[, c("c_share", "sigma2_v", "sigma2_q", "omega", "Lambda", "Lambda_raw", "sigma2_v_raw", "sigma2_q_raw")],
                         phi_sum = SPLIT.FITS$HYB.COMB[rownames(PLOIDY.COMP), "DISP"], row.names = NULL)
cat("Appendix D quantities (medians over genes with both allele means positive):\n")
print(round(sapply(APPENDIX.D[PLOIDY.COMP$good, -1], median, na.rm = TRUE), 5))
cat(sprintf("Truncated at zero: sigma2_v %.3f, sigma2_q %.3f of genes with both allele means positive; omega at 0 %.3f, at 1 %.3f\n",
            mean(PLOIDY.COMP$sigma2_v_raw[PLOIDY.COMP$good] < 0), mean(PLOIDY.COMP$sigma2_q_raw[PLOIDY.COMP$good] < 0),
            mean(PLOIDY.COMP$omega[PLOIDY.COMP$good] == 0, na.rm = TRUE), mean(PLOIDY.COMP$omega[PLOIDY.COMP$good] == 1, na.rm = TRUE)))
write.csv(APPENDIX.D, file.path(TABLE.DIR, "appendix_d_quantities.csv"), row.names = FALSE)
ROUTE.CHECK <- local({
  a <- 0.5 * (log2(SPLIT.FITS$HYB.SC[GENES, "DISP"]) + log2(SPLIT.FITS$HYB.SE[GENES, "DISP"]))
  b <- log2(SPLIT.FITS$HYB.COMB[GENES, "DISP"]) + PLOIDY.SHIFT[GENES]
  ok <- is.finite(a) & is.finite(b)
  data.frame(n_genes = sum(ok), spearman = cor(a[ok], b[ok], method = "spearman"), median_log2_diff = median(a[ok] - b[ok]), mad_log2_diff = mad(a[ok] - b[ok]))
})
cat("Per-genome hybrid dispersion: allele geometric mean against the summed counts plus the ploidy shift\n"); print(ROUTE.CHECK, digits = 3, row.names = FALSE)
PHI.MU.POS <- sapply(.CONTRAST.GROUPS, function(k) (GENE.TABLE[[paste0(k, ".info_ok")]] & GENE.TABLE[[paste0(k, ".disp")]] > 0) %in% TRUE)
PHI.MU.COR <- data.frame(dataset = .CONTRAST.GROUPS,
                         spearman = vapply(.CONTRAST.GROUPS, function(k) cor(GENE.TABLE[[paste0(k, ".disp")]][PHI.MU.POS[, k]], GENE.TABLE[[paste0(k, ".mu")]][PHI.MU.POS[, k]],
                                                                            method = "spearman"), numeric(1)),
                         genes = colSums(PHI.MU.POS), row.names = NULL)
cat("Spearman correlation of phi and mu across genes with an informative mean and phi > 0:\n"); print(PHI.MU.COR, digits = 3, row.names = FALSE)
write.csv(ROUTE.CHECK, file.path(TABLE.DIR, "route_check.csv"), row.names = FALSE)
write.csv(PHI.MU.COR, file.path(TABLE.DIR, "phi_mu_correlation.csv"), row.names = FALSE)
# The median ploidy shift beside the median par dispersion contrasts before and after the shared shift.
PLOIDY.CHECK <- data.frame(
  median_shift = median(PLOIDY.SHIFT, na.rm = TRUE), median_shift_raw = median(PLOIDY.SHIFT.RAW, na.rm = TRUE),
  par_sc = median(BURST.CONTRASTS$disp_par_sc_est, na.rm = TRUE), par_se = median(BURST.CONTRASTS$disp_par_se_est, na.rm = TRUE),
  par_sc_shifted = median(BURST.CONTRASTS$adisp_par_sc_est, na.rm = TRUE), par_se_shifted = median(BURST.CONTRASTS$adisp_par_se_est, na.rm = TRUE))
cat("Ploidy shift and par dispersion contrasts (medians):\n"); print(PLOIDY.CHECK, digits = 3, row.names = FALSE)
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

# Checkpoint: the fits, gene sets, contrasts and tests that later sections and the checks of analysis/checks/ read (the hybrid matrices, offsets and shares
# in depth order, the partitions and the margins), and the Section 2 report tables.
save(GENES, GENE.TABLE, SPLIT.FITS, SPLIT.FITS.W, CONTRAST.FITS, CONTRAST.MATS, CONTRAST.EXPOS, BOOT.CONTRASTS, BURST.CONTRASTS, PR,
     N.BOOT, N.BOOT.REP, N.BOOT.STAGE, STAGE.EPS, HYB.SC, HYB.SE, EXPO.MIX.SC, EXPO.MIX.SE, EXPO.HYB.SC, EXPO.HYB.SE, EXPO.HYB, S.HAT,
     SPLIT.IDX.MEAN, SPLIT.IDX.DISP, SPLIT.IDX.KBAL, SPLIT.IDX.BSIZE, SPLIT.FRAC, CLASS.DELTA.PHI, CLASS.MARGIN, CLASS.SIG,
     STATE.MEMBERS, COND.CONTRASTS, PLOIDY.COMP,
     ANALYSIS.STATUS, ANALYSIS.COUNTS, FIT.COUNTS, EXCLUDED.COUNTS, GENE.SET.SIZES, SPLIT.OFFSET, PARTITION.REPORT, PILOT.LOGPHI.SE, PILOT.PRECISION,
     DOM.SHIFT.COEF, DOM.SHIFT.DECILES, DOM.SHIFT.EXTRAP, DOM.ADJ.SUMMARY, BOOT.STAGE.COUNTS, BH.MC.RANGE, FIT.STATUS.COUNTS, FIT.FAIL.FLAG, FIT.FAIL.SUMMARY, STATE.SCORE.SUMMARY, STATE.FLAG.SUMMARY, STATE.FLAGGED,
     WEIGHT.CHECK, ALLELE.DISP, APPENDIX.D, ROUTE.CHECK, PHI.MU.COR, PLOIDY.CHECK, DROPOUT.AIC, OFFSET.CAP, VAR.RATIO, MD.COR.SUMMARY,
     file = ckpt_path(2))

console_start(3)
set.seed(SEED.SECTION + 3)
##############################################################################
## 3. REGULATORY AND INHERITANCE RESULTS                                    ##
##############################################################################
# Built on BURST.CONTRASTS (effects) and PR (sign-test p-values and BH q-values)

## 3.1 Classification: mean, dispersion, burst size, kinetic balance
# Methods: Classification. Each scheme classifies a gene from two primary contrasts tested for a difference by the sign test (BH over the genome, PR, at
# CLASS.SIG): regulation from cis and trans, inheritance from the per-genome hybrid against each parent (H - Pe and H - Pc), trans inheritance from each
# hybrid allele against its own parent (He - Pe and Hc - Pc), the hybrid contrasts after the shared shift. Equivalence tests against the margin of the
# quantity (CLASS.MARGIN) split the outcomes: a gene that differs in neither primary is No difference: conserved when both are equivalent to zero, and No
# difference otherwise; a gene that differs in one takes that contrast's group, with the sub-label "only" (or "dominant") when the other is equivalent to zero
# and the bare group otherwise; a gene that differs in both is split by X - Y (cis - trans, the total, or the trans contrast) when the two share a sign and by
# X + Y (the total, or 2 Delta_dom) when they oppose (classify_two_test()). Every split contrast X +- Y is tested against the margin of its quantity, so
# Delta_dom against half of it. Each split test is adjusted by BH over the genes of its branch. REG.VEC, DOM.VEC and TDOM.VEC hold the classes, with every
# split (REG.CLASS, DOM.CLASS, TDOM.CLASS, the order and colours of every figure); CLASS.TABLE$group keeps the group of the two primary tests. The
# descriptors, never tested, are each scheme's share and ratio: pct_cis and k_cis (regulation), pct_sc and k_dom (inheritance), pct_sc_trans and
# k_dom_trans (trans inheritance). CLASS.TABLE.UNSHIFTED holds the inheritance classes of the noise quantities before the shared shift, a supplement that
# shows how much of the over- and underdominance the shift decides.
# REG.VEC$kbal classifies kbal = -mean - 2 disp, log2(alpha / beta): the balance of burst frequency and burst size. bsize = mean + disp and
# kbal = -mean - 2 disp share terms with the mean and the dispersion, so their class agreement is read against the definitional link (3.7, STRUCT.COUPLING).
QUANTITIES <- .CLASS.QUANTITIES
OVERLAP.FDR <- 0.01       # BH level of the cells of the class-overlap heatmaps (Figures 2 and 6, 3.6, 4.12)
CLASS.GRID <- expand.grid(quantity = QUANTITIES, scheme = names(.TWO.TEST.LABELS), stringsAsFactors = FALSE)
CLASS.TABLE <- do.call(rbind, Map(two_test_class, quantity = CLASS.GRID$quantity, scheme = CLASS.GRID$scheme,
                                  MoreArgs = list(contrasts = BURST.CONTRASTS, pr = PR, sig = CLASS.SIG)))
CLASS.GRID.UNSHIFTED <- expand.grid(quantity = intersect(QUANTITIES, names(.SHIFT.QUANTITIES)), scheme = c("inheritance", "trans_inh"), stringsAsFactors = FALSE)
CLASS.TABLE.UNSHIFTED <- do.call(rbind, Map(two_test_class, quantity = CLASS.GRID.UNSHIFTED$quantity, scheme = CLASS.GRID.UNSHIFTED$scheme,
                                            MoreArgs = list(contrasts = BURST.CONTRASTS, pr = PR, sig = CLASS.SIG, shifted = FALSE)))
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
# The inheritance classes before the shared shift (supplement), counted as CLASS.COUNTS is: beside the counts after it they show how many over- and
# underdominant calls the shift moves.
CLASS.COUNTS.UNSHIFTED <- local({
  t <- CLASS.TABLE.UNSHIFTED[!is.na(CLASS.TABLE.UNSHIFTED$class), ]
  ct <- aggregate(list(genes = rep(1L, nrow(t))), t[c("scheme", "quantity", "group", "class")], sum)
  ct[order(match(ct$scheme, names(.TWO.TEST.LABELS)), match(ct$quantity, QUANTITIES), match(ct$class, c(DOM.CLASS, "Ambiguous"))), ]
})
write.csv(CLASS.COUNTS.UNSHIFTED, file.path(TABLE.DIR, "class_counts_unshifted.csv"), row.names = FALSE)
write.csv(CLASS.TABLE.UNSHIFTED, file.path(TABLE.DIR, "gene_classes_unshifted.csv"), row.names = FALSE)
# Precision of the primary contrasts beside the class counts. A class with "only" or "dominant" needs the other primary shown equivalent to zero, so the less
# precise primary makes the other side's "only" class harder to reach (for cis and trans, the power asymmetry of the project context). For every scheme and
# quantity: the median SE of X and of Y and the share of genes precise enough to be shown equivalent (SE < margin / 1.645), overall and by decile of log2 mu_H.
CLASS.PRECISION <- do.call(rbind, Map(class_precision, quantity = CLASS.GRID$quantity, scheme = CLASS.GRID$scheme, delta = CLASS.MARGIN[CLASS.GRID$quantity],
                                      MoreArgs = list(contrasts = BURST.CONTRASTS, expr = BURST.CONTRASTS$log2_mu_H)))
cat("Precision of the primary contrasts (all genes):\n"); print(CLASS.PRECISION[CLASS.PRECISION$decile == "all", ], digits = 3, row.names = FALSE)
write.csv(CLASS.PRECISION, file.path(TABLE.DIR, "class_precision.csv"), row.names = FALSE)
# Margin sensitivity: the classes rebuilt with the equivalence tests at 0.75 and 1.5 times each margin (.MARGIN.SENS), the counts at the three margins side by
# side. The primary sign tests do not depend on the margin, so only the splits within each group move.
CLASS.GRID.SENS <- merge(CLASS.GRID, data.frame(margin = names(.MARGIN.SENS)))
CLASS.TABLE.SENS <- do.call(rbind, Map(function(q, sc, m) cbind(margin = m, two_test_class(BURST.CONTRASTS, PR, q, sc, sig = CLASS.SIG, margin = m)),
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
local(for (sc in names(.TWO.TEST.LABELS)) for (q in QUANTITIES) {
  lv <- switch(sc, regulation = COLOR.LIST.1, inheritance = COLOR.LIST.2, trans_inh = COLOR.LIST.2T)
  class_count_barplot(CLASS.TABLE$class[CLASS.TABLE$quantity == q & CLASS.TABLE$scheme == sc], names(lv), lv, paste0(QUANTITY.LABEL[[q]], ": ", sc))
})
dev.off()

## Figure S: the inheritance and trans inheritance classes of the noise quantities before the shared shift, laid out as the shifted ones above
fig_pdf("extended/S_class_counts_unshifted.pdf", 12, 10)
par(mfrow = c(2, 3), mar = c(13, 4.5, 2, 1))
local(for (sc in c("inheritance", "trans_inh")) for (q in intersect(QUANTITIES, names(.SHIFT.QUANTITIES))) {
  lv <- switch(sc, inheritance = COLOR.LIST.2, trans_inh = COLOR.LIST.2T)
  class_count_barplot(CLASS.TABLE.UNSHIFTED$class[CLASS.TABLE.UNSHIFTED$quantity == q & CLASS.TABLE.UNSHIFTED$scheme == sc], names(lv), lv,
                      paste0(QUANTITY.LABEL[[q]], ": ", sc, ", before the shift"))
})
dev.off()

## Figure S: the share and the ratio of every gene within its class, one page per scheme (regulation, inheritance, trans inheritance), one row per quantity.
# The class fixes the quadrant of (X, Y), so within a class the share and the ratio carry the same information; together they show where genes sit inside
# each class (how much cis within Cis + trans, how far toward a parent between the parents). The ratio is drawn bounded, the smaller diagonal over the larger:
# k_cis where cis and trans add and 1/k_cis (net over gross change) where they oppose; d/a between the parents and a/d beyond both (class_descriptor_plot()).
fig_pdf("extended/S_class_descriptors.pdf", 16, 24)
par(mfrow = c(length(QUANTITIES), 2), mar = c(12, 4.5, 2.5, 1))
local(for (sc in names(.TWO.TEST.LABELS)) for (q in QUANTITIES) for (w in c("share", "ratio")) {
  lv <- switch(sc, regulation = COLOR.LIST.1, inheritance = COLOR.LIST.2, trans_inh = COLOR.LIST.2T)
  class_descriptor_plot(CLASS.TABLE, sc, q, w, names(lv), unname(lv), main = paste0(QUANTITY.LABEL[[q]], ": ", sc, ", ", w))
})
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

## Figure 2: regulatory class overlap heatmaps, all pairings.
# Cell text = fold enrichment (obs/exp); * = BH-corrected q < OVERLAP.FDR, adjusted across the cells of each heatmap.
# Color ramp = log2(obs/exp), diverging through white at zero.
# The classes are tested at the two levels they are built at: the groups of the two primary tests (main figure) and every class with its split (supplement).
REG.GVEC <- lapply(setNames(QUANTITIES, QUANTITIES), function(q) CLASS.TABLE$group[CLASS.TABLE$quantity == q & CLASS.TABLE$scheme == "regulation"])
class_overlap_triptych("main/02_overlap_regulatory.pdf", REG.GVEC, REG.GROUP, width = 15, height = 5.5, mar = c(8, 8, 1, 1), fdr = OVERLAP.FDR)
class_overlap_triptych("extended/S_02_overlap_regulatory_classes.pdf", REG.VEC, REG.CLASS, width = 24, height = 8.5, mar = c(13, 13, 1, 1), fdr = OVERLAP.FDR)

## 3.2 Significance histograms for total, cis, and trans effects
# One y limit per row (mode): the tallest bin of the row's three histograms, in the bins sig_hist_panel() draws (0.05 log2 units for the dispersion, 0.1
# otherwise, on a grid of multiples of the bin width), with 5% headroom.
fig_pdf("extra/S_reg_sig_hist.pdf", 12, 10)
par(mfrow = c(3, 3))
local(for (md in c("total", "cis", "trans")) {
  top <- 0
  for (q in c("mean", "disp", "bsize")) {
    x <- BURST.CONTRASTS[[paste0(q, "_", md, "_est")]]; x <- x[is.finite(x)]; brk <- if (q == "disp") 0.05 else 0.1
    b <- seq(floor((min(x) - 1e-9) / brk) * brk, ceiling((max(x) + 1e-9) / brk) * brk, by = brk)
    top <- max(top, hist(x, breaks = b, plot = FALSE)$counts)
  }
  for (q in c("mean", "disp", "bsize")) sig_hist_panel(BURST.CONTRASTS, PR, md, q, ymax = 1.05 * top, sig = CLASS.SIG)
})
dev.off()

## 3.3 Inheritance and trans inheritance: mean, dispersion, burst size, kinetic balance
# Methods: Classification. DOM.VEC holds the inheritance classes (the per-genome hybrid against each parent, H - Pe and H - Pc, after the shared shift for the
# noise quantities) and TDOM.VEC the trans inheritance classes (each hybrid allele against its own parent, He - Pe and Hc - Pc), both from CLASS.TABLE (3.1);
# DOM.GVEC the inheritance groups. The equivalence splits separate Sc or Se dominance from a move toward a parent with the other comparison unresolved,
# additive from partial dominance (by Delta_dom) and over- and underdominance with alike or different parents (by the total, or for trans inheritance by the
# trans contrast). The degrees of dominance k = 2 Delta_dom / total and k_trans = 2 Delta_dom / trans are descriptors and enter no class. CLASS.VEC holds the
# regulatory and inheritance classes of every quantity, for the heatmaps (3.6) and Sections 5 and 7.
DOM.VEC  <- lapply(setNames(QUANTITIES, QUANTITIES), function(q) CLASS.TABLE$class[CLASS.TABLE$quantity == q & CLASS.TABLE$scheme == "inheritance"])
TDOM.VEC <- lapply(setNames(QUANTITIES, QUANTITIES), function(q) CLASS.TABLE$class[CLASS.TABLE$quantity == q & CLASS.TABLE$scheme == "trans_inh"])
DOM.GVEC <- lapply(setNames(QUANTITIES, QUANTITIES), function(q) CLASS.TABLE$group[CLASS.TABLE$quantity == q & CLASS.TABLE$scheme == "inheritance"])
CLASS.VEC <- list(REG = REG.VEC, DOM = DOM.VEC)

# Genes classified for each scheme and quantity. A class is NA when a primary contrast has no p-value, so the counts show how many genes each classification
# covers; they differ by quantity because eligibility does (the log2 and kappa quantities need phi > 0 where the mean does not).
CLASSIFIED.COUNTS <- local({
  ct <- aggregate(cbind(classified = !is.na(class), unclassified = is.na(class)) ~ scheme + quantity, data = CLASS.TABLE, FUN = sum)
  ct[order(match(ct$scheme, names(.TWO.TEST.LABELS)), match(ct$quantity, QUANTITIES)), ]
})
cat("Genes classified per scheme and quantity:\n"); print(CLASSIFIED.COUNTS, row.names = FALSE)
write.csv(CLASSIFIED.COUNTS, file.path(TABLE.DIR, "classified_gene_counts.csv"), row.names = FALSE)

## Figure 5: inheritance scatter above class counts, mean/dispersion/burst size.
fig_pdf("main/05_dominance.pdf", 13, 12)
par(mfrow = c(2, 3), mar = c(5, 4.5, 2, 1))
plot_dom_class(BURST.CONTRASTS, PR, "mean",  frame = "parent")
plot_dom_class(BURST.CONTRASTS, PR, "disp", frame = "parent")
plot_dom_class(BURST.CONTRASTS, PR, "bsize", frame = "parent")
par(mar = c(13, 4.5, 2, 1))
for (q in c("mean", "disp", "bsize")) class_count_barplot(DOM.VEC[[q]], DOM.CLASS, COLOR.LIST.2, QUANTITY.LABEL[[q]])
dev.off()

## Figure 6: inheritance class overlap heatmaps, all three pairings: the groups (main figure) and every class (supplement).
class_overlap_triptych("main/06_overlap_dominance.pdf", DOM.GVEC, DOM.GROUP, width = 16, height = 6, mar = c(9, 9, 1, 1), fdr = OVERLAP.FDR)
class_overlap_triptych("extended/S_06_overlap_dominance_classes.pdf", DOM.VEC, DOM.CLASS, width = 26, height = 9, mar = c(14, 14, 1, 1), fdr = OVERLAP.FDR)

## 3.4 Burst kinetics
## Figure 4: rotated burst kinetics. Left, the net mean change (x) against kinetic balance (y = -mean - 2 disp) of the total contrast, with SE bars, read from
## the mean_ and kbal_ columns of BURST.CONTRASTS (boot_contrasts_one()). The rotation separates the two burst kinetics: movement along x is a change in total
## mean, movement along y a shift between frequency and size. A gene is significant when its kinetic balance has sign-test q < CLASS.SIG (PR$kbal_total_q, BH
## across genes, the q of every gene call); significant points are drawn black over grey n.s. points. KS keeps gene, y, sy, q and direction (sig_pos,
## sig_neg or ns) for the barplot at right.
fig_pdf("main/04_burst_kinetics.pdf", 9, 5)
par(mfrow = c(1, 2), mar = c(5, 4.5, 2, 1))
KS <- local({
  bar_col <- adjustcolor(COLOR.GREY[["dark"]], 0.25); ns_col <- COLOR.GREY[["mid"]]
  stopifnot(identical(PR$gene, BURST.CONTRASTS$gene))
  x <- BURST.CONTRASTS$mean_total_est; sx <- BURST.CONTRASTS$mean_total_se
  y <- BURST.CONTRASTS$kbal_total_est; sy <- BURST.CONTRASTS$kbal_total_se
  ok <- is.finite(x) & is.finite(y) & is.finite(sx) & is.finite(sy)
  genes <- BURST.CONTRASTS$gene[ok]; x <- x[ok]; sx <- sx[ok]; y <- y[ok]; sy <- sy[ok]; q <- PR$kbal_total_q[ok]
  sig_idx <- is.finite(q) & q < CLASS.SIG
  dir <- rep("ns", length(q)); dir[sig_idx] <- ifelse(y[sig_idx] > 0, "sig_pos", "sig_neg")
  op <- par(pty = "s"); on.exit(par(op))
  plot(NA, xlim = c(-1, 1) * max(abs(c(x + sx, x - sx))), ylim = c(-1, 1) * max(abs(c(y + sy, y - sy))), xlab = "net mean change (log2)",
       ylab = "kinetic balance, log2 (burst frequency / burst size)", main = "burst kinetics: total")
  abline(h = 0, v = 0, col = COLOR.GREY[["dark"]])
  segments(x - sx, y, x + sx, y, col = bar_col)        # bars first
  segments(x, y - sy, x, y + sy, col = bar_col)
  points(x[!sig_idx], y[!sig_idx], pch = 16, cex = 0.5, col = ns_col)    # ns below
  points(x[ sig_idx], y[ sig_idx], pch = 16, cex = 0.5, col = "black")   # sig on top
  legend("topleft", legend = c(paste0("sig (q<", CLASS.SIG, ")"), "n.s."), col = c("black", ns_col), pch = 16, bty = "n", cex = 0.8)
  data.frame(gene = genes, y = y, sy = sy, q = q, direction = dir, stringsAsFactors = FALSE)
})
barplot(table(factor(KS$direction, levels = c("sig_pos", "sig_neg", "ns"))),
        col    = c(sig_pos = "black", sig_neg = COLOR.GREY[["dark"]], ns = COLOR.GREY[["light"]]),
        names.arg = c("sig > 0", "sig < 0", "n.s."),
        ylab   = "# of genes", las = 1, border = NA)
dev.off()

## Figure 7 (supplement): ggplot2 violins of the total kinetic balance by regulatory class (left panel) and inheritance class (right panel) of the mean.
fig_pdf(file.path("extended", "S_07_violins.pdf"), 8, 4.5)
print(local({
  value <- BURST.CONTRASTS$kbal_total_est
  df <- rbind(
    data.frame(value=value, class=factor(REG.VEC$mean, levels=REG.CLASS), panel="Regulatory"),
    data.frame(value=value, class=factor(DOM.VEC$mean, levels=DOM.CLASS), panel="Inheritance"))
  df <- df[is.finite(df$value) & !is.na(df$class), ]
  df$panel <- factor(df$panel, levels=c("Regulatory","Inheritance"))
  cols <- c(COLOR.LIST.1, COLOR.LIST.2[setdiff(names(COLOR.LIST.2),names(COLOR.LIST.1))])
  ggplot2::ggplot(df, ggplot2::aes(class, value, fill=class)) +
    ggplot2::geom_hline(yintercept=0, colour=COLOR.GREY[["mid"]], linewidth=0.3) +
    ggplot2::geom_violin(scale="width", trim=TRUE, colour=COLOR.GREY[["dark"]], linewidth=0.3) +
    ggplot2::geom_boxplot(width=0.12, outlier.size=0.3, fill="white", colour=COLOR.GREY[["dark"]], linewidth=0.3) +
    ggplot2::facet_wrap(~panel, scales="free_x") +
    ggplot2::scale_fill_manual(values=cols) +
    ggplot2::labs(x=NULL, y="kinetic balance, log2 (burst frequency / burst size)") +
    ggplot2::theme_classic(base_size=11) +
    ggplot2::theme(axis.text.x=ggplot2::element_text(angle=35, hjust=1), legend.position="none", strip.background=ggplot2::element_blank())
}))
dev.off()

## 3.5 Mean against dispersion and burst size, parents and hybrids
# Burst size is the composite of the two (bsize = mean + disp in log2 space). The mean axis of par shares the parental scale, so the views compare directly.
# The hybrid against each parent here; the parental (total) contrast is Figure 3.
fig_pdf("extra/S_mean_vs_disp_bsize_hybrid.pdf", 13, 12)
par(mfrow = c(2, 2), mar = c(4.5, 4.5, 2, 1))
plot_mean_disp_class(BURST.CONTRASTS, PR, "par_sc", reg_class = REG.VEC$mean, dom_class = DOM.VEC$mean, y_quantity = "disp", main = "mean vs dispersion: hybrid vs Sc")
plot_mean_disp_class(BURST.CONTRASTS, PR, "par_sc", reg_class = REG.VEC$mean, dom_class = DOM.VEC$mean, y_quantity = "bsize", main = "mean vs burst size: hybrid vs Sc")
plot_mean_disp_class(BURST.CONTRASTS, PR, "par_se", reg_class = REG.VEC$mean, dom_class = DOM.VEC$mean, y_quantity = "disp", main = "mean vs dispersion: hybrid vs Se")
plot_mean_disp_class(BURST.CONTRASTS, PR, "par_se", reg_class = REG.VEC$mean, dom_class = DOM.VEC$mean, y_quantity = "bsize", main = "mean vs burst size: hybrid vs Se")
dev.off()

## Figure 3, supplement: mean against dispersion and burst size, per-class slopes for the parental (total) contrast. Points neutral gray. Solid lines mark
# regulatory classes, dashed lines mark inheritance classes.
fig_pdf(file.path("extended", "S_03_mean_vs_disp_bsize.pdf"), 13, 6)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 2, 1))
plot_mean_disp_class(BURST.CONTRASTS, PR, "total", reg_class = REG.VEC$mean, dom_class = DOM.VEC$mean, y_quantity = "disp")
plot_mean_disp_class(BURST.CONTRASTS, PR, "total", reg_class = REG.VEC$mean, dom_class = DOM.VEC$mean, y_quantity = "bsize")
dev.off()

## 3.6 Class relationship heatmaps
# log2 observed/expected, BH-corrected significance.
HEATMAP.PANELS <- data.frame(
  y_kind = c(rep("REG", 3), rep("DOM", 3), "REG", "REG", "REG"), y_q = c("mean", "mean", "mean", "mean", "mean", "mean", "mean", "disp", "kbal"),
  x_kind = c(rep("REG", 3), rep("DOM", 3), "DOM", "DOM", "DOM"), x_q = c("disp", "bsize", "kbal", "disp", "bsize", "kbal", "mean", "disp", "kbal"))
class_heatmap_grid("extra/S_class_heatmaps.pdf", HEATMAP.PANELS, CLASS.VEC, OVERLAP.FDR, width = 13, height = 13, mfrow = c(3, 3))

## 3.7 Gene-identity overlap and structural coupling
# class_identity_overlap() computes Cohen's kappa (chance-corrected agreement between two class vectors across the whole table), a permutation null on kappa,
# and a per-class Jaccard overlap on gene membership. The comparison runs at the two levels the classes are built at: the groups of the two primary tests
# (REG.OVERLAP, one entry per pair of quantities), and within each group its classes (class_overlap_within(), REG.OVERLAP.WITHIN), so agreement on the
# sub-labels is read apart from agreement on the groups.
REG.OVERLAP.PAIRS <- list(mean_disp = c("mean", "disp"), mean_bsize = c("mean", "bsize"), disp_bsize = c("disp", "bsize"), mean_kbal = c("mean", "kbal"))
REG.OVERLAP.LABELS <- c(mean_disp = "Mean vs dispersion", mean_bsize = "Mean vs burst size", disp_bsize = "Dispersion vs burst size (structural, see STRUCT.COUPLING)",
                        mean_kbal = "Mean vs frequency-size balance")
REG.OVERLAP <- lapply(REG.OVERLAP.PAIRS, function(p) class_identity_overlap(clean_reg(REG.GVEC[[p[1]]]), clean_reg(REG.GVEC[[p[2]]]), levels = REG.GROUP, nperm = 2000))
REG.OVERLAP.WITHIN <- do.call(rbind, lapply(unname(REG.OVERLAP.PAIRS), function(p) cbind(comparison = paste(p, collapse = " vs "),
                                                                                         class_overlap_within(REG.VEC[[p[1]]], REG.VEC[[p[2]]], levels = REG.CLASS))))
cat("Agreement of the regulatory classes within each group:\n"); print(REG.OVERLAP.WITHIN, digits = 3, row.names = FALSE)
write.csv(REG.OVERLAP.WITHIN, file.path(TABLE.DIR, "gene_identity_overlap_within_groups.csv"), row.names = FALSE)

## Structural coupling, for total, cis and trans (struct_coupling_row()). bsize = mean + disp gives Cov(disp, bsize) = Cov(disp, mean) + Var(disp), and
## kbal = -mean - 2 disp gives Cov(kbal, mean) = -Var(mean) - 2 Cov(mean, disp). The observed (attenuation-corrected, eiv_components()) correlation of the
## dispersion with burst size therefore splits into a part fixed by the definition, Var(disp) / sqrt(Var(disp) Var(bsize)), and a part from the covariance of
## the mean and dispersion contrasts, Cov(mean, disp) / sqrt(Var(disp) Var(bsize)); likewise for the mean and kinetic balance. The excess over the
## definitional part is that second part, and its gene-resampling 95% interval tests Cov(mean, disp) = 0: an interval that excludes zero is coupling between
## the mean and the dispersion beyond what the definitions force.
STRUCT.COUPLING <- do.call(rbind, lapply(c("total", "cis", "trans"), struct_coupling_row, contrasts = BURST.CONTRASTS, B = 2000, seed = SEED.SECTION + 31))
cat("Structural coupling against its definitional part, with gene-resampling 95% intervals of the excess:\n"); print(STRUCT.COUPLING, digits = 3, row.names = FALSE)
write.csv(STRUCT.COUPLING, file.path(TABLE.DIR, "structural_coupling_tests.csv"), row.names = FALSE)

REG.OVERLAP.SUMMARY <- do.call(rbind, unname(Map(summarize_class_overlap, REG.OVERLAP, label = REG.OVERLAP.LABELS)))
print(REG.OVERLAP.SUMMARY)
local({
  st <- STRUCT.COUPLING[STRUCT.COUPLING$mode == "total", ]
  cat(sprintf("Disp-vs-bsize correlation (total): observed (attenuation-corrected) rho = %.3f, definitional part = %.3f, excess from Cov(mean, disp) = %.3f\n",
              st$disp_bsize_obs, st$disp_bsize_null, st$disp_bsize_excess))
  cat(sprintf("Mean-vs-kbal correlation (total): observed (attenuation-corrected) rho = %.3f, definitional part = %.3f, excess from Cov(mean, disp) = %.3f\n",
              st$mean_kbal_obs, st$mean_kbal_null, st$mean_kbal_excess))
})
write.csv(REG.OVERLAP.SUMMARY, file.path(TABLE.DIR, "gene_identity_overlap_mean_disp_bsize.csv"), row.names = FALSE)

fig_pdf("extra/S_reg_overlap_kappa_null.pdf", 20, 5)
par(mfrow = c(1, 4))
local(for (nm in names(REG.OVERLAP)) {
  ov <- REG.OVERLAP[[nm]]; lab <- tolower(sub(", see STRUCT.COUPLING", "", REG.OVERLAP.LABELS[[nm]]))
  hist(ov$kappa_null, breaks = 40, col = COLOR.GREY[["light"]], border = "white", main = paste0("Permutation null: ", lab), xlab = "kappa (reshuffled labels)", xlim = range(c(ov$kappa_null, ov$kappa)))
  abline(v = ov$kappa, col = COLOR.ACCENT, lwd = 2, lty = 2)
  legend("topright", bty = "n", cex = 0.8, legend = sprintf("observed kappa = %.3f (p = %.4f)", ov$kappa, ov$kappa_p))
})
dev.off()

# Checkpoint: the classes, class tables and overlaps that Sections 4 to 8 and the checks read (CLASS.VEC, OVERLAP.FDR, REG.OVERLAP among them), with the
# Section 3 report tables.
save(QUANTITIES, REG.VEC, DOM.VEC, TDOM.VEC, CLASS.VEC, CLASS.TABLE, CLASS.COUNTS, CLASS.TABLE.UNSHIFTED, CLASS.COUNTS.UNSHIFTED, REG.GVEC, DOM.GVEC, OVERLAP.FDR,
     REG.OVERLAP, REG.OVERLAP.WITHIN, REG.OVERLAP.SUMMARY, STRUCT.COUPLING, CLASS.PRECISION, CLASS.TABLE.SENS, CLASS.COUNTS.MARGIN, EFFECT.SIZES, CLASSIFIED.COUNTS,
     file = ckpt_path(3))

console_start(4)
set.seed(SEED.SECTION + 4)
##############################################################################
## 4. CO-EXPRESSION                                                         ##
##############################################################################
## 4.1 Gene set, residuals, and point-estimate correlation matrices
# RESID holds, for each gene and cell, the standardized residual from the fitted NB model: (observed count - fitted mean) / fitted SD, the part of a cell's
# count that the gene's own average expression does not explain. Correlating these residuals across genes measures co-fluctuation: whether cells that are
# unexpectedly high for gene A also tend to be unexpectedly high for gene B.
#
# Reliability (RHO.ALL) is, for each gene, the fraction of its count variance that is cell-to-cell expression variation rather than Poisson counting noise:
# rho = phi mu / (1 + phi mu), from the fitted NB mean and dispersion (Var = mu + phi mu^2). The residual of a gene with low rho mostly reflects counting noise,
# so correlations between such genes measure noise against noise. Each cell's residual is standardized by its own variance, so rho is the mean over cells
# of phi M_i / (1 + phi M_i) at each cell's expected count M_i (gene_reliability(kind = "residual")). CO.GENES keeps the genes reliable enough for that correlation to be meaningful, among the
# matched genes (GENES): the union of the top CO.TOP genes by expression in each of the four groups (Pc, Pe, Hc, He), so neither species sets the list, plus
# any other gene with rho > 0.3 in every group (RHO.ALL is the minimum over the groups, since a pair is compared in every group).
CO.TOP <- 300
RHO.ALL <- gene_reliability(CONTRAST.FITS[c("MIX.SC", "MIX.SE", "HYB.SC", "HYB.SE")], GENES,
                            expos = list(MIX.SC = EXPO.MIX.SC, MIX.SE = EXPO.MIX.SE, HYB.SC = EXPO.HYB.SC, HYB.SE = EXPO.HYB.SE), kind = "residual")
CO.GENES <- union(unlist(lapply(CONTRAST.FITS[c("MIX.SC", "MIX.SE", "HYB.SC", "HYB.SE")], function(f) GENES[order(f[GENES, "MU"], decreasing = TRUE)][seq_len(CO.TOP)])),
                  names(RHO.ALL)[RHO.ALL > 0.3])
cat(sprintf("Co-expression genes (CO.GENES): %d\n", length(CO.GENES)))

# Pearson residuals (Methods: Co-expression), each from its offset NB fit: the parents with their library offsets and each hybrid allele with its own library
# offset and its fitted dispersion. Pairs take the cis and trans partition of the dispersion (noise) axis, as single genes do (SPLIT.IDX.DISP): the cis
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

# COEXPR.POINT is the point estimate of the pairwise residual correlation matrices (plain Pearson correlations, for the pair contrasts and tests), decomposed
# into total (parents), cis (the two genomes in the cis cells), trans (the parental difference minus the allele difference of the trans cells), dom (the
# hybrid's average within-genome correlation in the trans cells against the parental average, after the shared shift) and the inheritance contrasts inh_c and
# inh_e (each genome in the hybrid against its parent), with the decile shifts ($shift), which every replicate then reuses (attr(RESID, "dom_shift")).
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

## 4.2 Bootstrap for coexpression
# N.BOOT.REP replicates at consecutive seeds with the same B = N.COEXPR; replicate 1 is reported and replicate 2 feeds the adequacy check in 4.4.
N.COEXPR <- 5000; SEED.COEXPR <- 1
## ---- Cluster round trip: Rscript coexpr_boot.R (job array, one task per replicate) ----
## Reads coexpr_boot_inputs.rda and writes coexpr_boot_output_<k>of<K>.rda (CB: $total, $cis, $trans, $dom, $inh_c, $inh_e, $cmt, $par_sc, $par_se, each with est,
## se, the sign-test p and the equivalence pe; $k, $kt, $shift, $lambda)
## for replicate k, resampled with DRAWS.COEXPR.REPS[[k]] (seed SEED.COEXPR + k - 1). Each CB must hold one row per
## pair of CO.GENES.
DRAWS.COEXPR.REPS <- lapply(SEED.COEXPR + seq_len(N.BOOT.REP) - 1, function(seed)
  make_coexpr_draws(ncol(RESID$MIX.SC), ncol(RESID$MIX.SE), ncol(HYB.SC), N.COEXPR, seed, cis = SPLIT.IDX.DISP$c))
# The margin of the pair equivalence tests, set as the mean margin of single genes is: the dispersion margin times the ratio of the median SEs, here of the
# parental correlation difference (the large-sample SE of a correlation, (1 - r^2) / sqrt(n - 1), from the observed unshrunk parental correlations of every
# pair) to that of the parental log2 phi contrast (attr(CLASS.MARGIN, "se_phi")), so an equivalent pair contrast lies within the same multiple of its SE as an
# equivalent dispersion contrast. It is fixed from point estimates before the bootstrap.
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

## ---- Cluster round trips: Rscript coexpr_boot.R with COEXPR_STAGE=2, then 3 (job arrays over pair blocks, coexpr_boot_stage.sub) ----
# The sign test's p-value cannot fall below 2 / (B + 1), and with m pairs BH rejects nothing at that floor until about m (2 / (B + 1)) / CLASS.SIG pairs reach
# it, which at 5,000 replicates and hundreds of thousands of pairs is thousands of pairs. Pairs are therefore staged as genes are (Methods: Co-expression,
# Inference for pairs): after stage 1, a pair continues to COEXPR.STAGE.B[["stage2"]] fresh replicates, and then to COEXPR.STAGE.B[["stage3"]], while a test
# that decides its call is unsettled (coexpr_stage_unsettled(): the Clopper-Pearson bound at level 1 - STAGE.EPS of its p-value meets the band where its BH
# cutoff lies). Each stage reads coexpr_stage<s>_inputs.rda (STAGE.PAIRS: the row in CB, the residual rows of the two genes and the pair's fixed shared shift;
# STAGE.EST; STAGE.PLAN, whose draws are made inside the job; STAGE.KEY; N.COEXPR.STAGE.ARRAY) and writes one coexpr_stage<s>_output_<k>of<K>.rda per pair
# block. The later stage's SE, p and pe replace those of the earlier one for the pairs that reached it; the estimates, k and k_trans stay from stage 1.
COEXPR.STAGE.B <- c(stage1 = N.COEXPR, stage2 = 20000, stage3 = 100000)
CB$n_boot <- rep(N.COEXPR, nrow(CB$total))
for (st in 2:3) CB <- local({
  rows <- coexpr_stage_unsettled(CB, STAGE.EPS, CLASS.SIG, B_only = COEXPR.STAGE.B[[st - 1]])
  cat(sprintf("Co-expression stage %d: %d pairs continue (%d replicates)\n", st, length(rows), COEXPR.STAGE.B[[st]]))
  if (!length(rows)) return(CB)
  gn <- rownames(RESID$MIX.SC)
  STAGE.PAIRS <- data.frame(row = rows, i = match(CB$total$gene_i[rows], gn), j = match(CB$total$gene_j[rows], gn),
                            shift = unname(attr(RESID, "dom_shift")[as.character(attr(RESID, "dom_bins")[rows])]))
  STAGE.EST <- lapply(setNames(.COEXPR.TEST.PARTS, .COEXPR.TEST.PARTS), function(nm) CB[[nm]]$est[rows])
  STAGE.PLAN <- list(nSC = ncol(RESID$MIX.SC), nSE = ncol(RESID$MIX.SE), nH = ncol(HYB.SC), cis = sort(SPLIT.IDX.DISP$c),
                     tr = setdiff(seq_len(ncol(HYB.SC)), SPLIT.IDX.DISP$c), seed = SEED.COEXPR + 100 + st, B = COEXPR.STAGE.B[[st]])
  N.COEXPR.STAGE.ARRAY <- min(10L, length(rows))
  STAGE.KEY <- list(stage = st, rows = rows, plan = STAGE.PLAN[c("seed", "B")], margin = COEXPR.MARGIN)
  save(RESID, COEXPR.MARGIN, STAGE.PAIRS, STAGE.EST, STAGE.PLAN, STAGE.KEY, N.COEXPR.STAGE.ARRAY, file = file.path(INPUT.DIR, sprintf("coexpr_stage%d_inputs.rda", st)))
  cb <- CB
  for (k in seq_len(N.COEXPR.STAGE.ARRAY)) {
    file <- sprintf("coexpr_stage%d_output_%dof%d.rda", st, k, N.COEXPR.STAGE.ARRAY); env <- new.env()
    load_cluster_output(file.path(OUTPUT.DIR, file), sprintf("coexpr_boot.R (stage %d)", st), envir = env)
    check_cluster_key(env$STAGE.KEY, STAGE.KEY, file, sprintf("coexpr_boot.R (stage %d)", st))
    for (nm in .COEXPR.TEST.PARTS) {
      stopifnot(isTRUE(all.equal(cb[[nm]]$est[env$ROWS], env$CBS[[nm]]$est)))
      cb[[nm]][env$ROWS, c("se", "p", "pe")] <- env$CBS[[nm]][c("se", "p", "pe")]
    }
    cb$n_boot[env$ROWS] <- COEXPR.STAGE.B[[st]]
  }
  stopifnot(sum(cb$n_boot == COEXPR.STAGE.B[[st]]) == length(rows))
  cb
})
## ---- end cluster round trips ----
# Monte Carlo resolution of the pair tests (COEXPR.RESOLUTION): per contrast the pairs tested (m), the p-value floor 2 / (B + 1) at each stage and the number
# of pairs BH needs at that floor before it can reject any (m floor / CLASS.SIG), the pairs at their final floor, the pairs by final stage and the pairs still
# unsettled after the last stage, whose calls rest on Monte Carlo error at about STAGE.EPS.
COEXPR.RESOLUTION <- do.call(rbind, lapply(setdiff(.COEXPR.TEST.PARTS, "cmt"), function(nm) {
  p <- CB[[nm]]$p; ok <- !is.na(p); m <- sum(ok); fl <- 2 / (COEXPR.STAGE.B + 1)
  data.frame(contrast = nm, m = m, floor_stage1 = fl[[1]], bh_need_stage1 = ceiling(m * fl[[1]] / CLASS.SIG), floor_last = fl[[length(fl)]],
             bh_need_last = ceiling(m * fl[[length(fl)]] / CLASS.SIG), at_floor = sum(ok & p <= 2 / (CB$n_boot + 1) + 1e-15),
             significant = sum(p.adjust(p[ok], "BH") < CLASS.SIG), row.names = NULL)
}))
COEXPR.RESOLUTION$unsettled_after_last <- length(coexpr_stage_unsettled(CB, STAGE.EPS, CLASS.SIG, B_only = COEXPR.STAGE.B[["stage3"]]))
COEXPR.RESOLUTION <- cbind(COEXPR.RESOLUTION, do.call(rbind, lapply(COEXPR.RESOLUTION$contrast, function(nm) t(bh_mc_range(CB[[nm]]$p, CB$n_boot, 2, STAGE.EPS, CLASS.SIG))[, c("R_min", "R_max"), drop = FALSE])))
cat("Pairs by final stage:\n"); print(table(factor(CB$n_boot, levels = COEXPR.STAGE.B)))
cat("Monte Carlo resolution of the pair tests:\n"); print(COEXPR.RESOLUTION, digits = 3, row.names = FALSE)
write.csv(COEXPR.RESOLUTION, file.path(TABLE.DIR, "coexpr_resolution.csv"), row.names = FALSE)

## 4.3 Bootstrap reliability check
# Bootstrap SE of each pair against its predicted attenuation sqrt(rho_i rho_j): the floor where the SE stops falling guides the reliability floor of CO.GENES.
# REL.CHECK holds the Spearman correlation of the two, the binned medians drawn over the scatter, and per candidate floor the pairs kept and their median SE.
RHO.TOTAL <- gene_reliability(CONTRAST.FITS[c("MIX.SC", "MIX.SE")], GENES, expos = list(MIX.SC = EXPO.MIX.SC, MIX.SE = EXPO.MIX.SE), kind = "residual")
fig_pdf("extra/S_coexpr_reliability_check.pdf", 7, 6)
REL.CHECK <- local({
  rho <- RHO.TOTAL[CO.GENES]
  n_bins <- 10
  attn <- sqrt(rho[CB$total$gene_i] * rho[CB$total$gene_j])
  ok   <- is.finite(attn) & is.finite(CB$total$se)
  attn <- attn[ok]; se <- CB$total$se[ok]

  bins  <- cut(attn, breaks = quantile(attn, seq(0, 1, length.out = n_bins + 1)), include.lowest = TRUE)
  bin_x <- tapply(attn, bins, median)
  bin_y <- tapply(se,   bins, median)
  bin_n <- tapply(se,   bins, length)

  floor_summary <- do.call(rbind, lapply(seq(0.1, 0.8, by = 0.1), se_floor_row, attn = attn, se = list(se = se)))

  plot(attn, se, pch = 19, cex = 0.4, col = COLOR.GREY[["mid"]], xlab = expression(sqrt(rho[i] * rho[j])), ylab = "bootstrap SE", main = "Co-expression SE vs predicted reliability")
  lines(bin_x, bin_y, type = "b", pch = 19, lwd = 2)

  list(spearman = cor(attn, se, method = "spearman"),
       bins = data.frame(x = bin_x, y = bin_y, n = bin_n),
       floor_summary = floor_summary)
})
dev.off()
cat(sprintf("Pair bootstrap SE against sqrt(rho_i rho_j): Spearman %.3f\n", REL.CHECK$spearman)); print(REL.CHECK$floor_summary, digits = 3, row.names = FALSE)

## 4.4 Bootstrap adequacy check
# Two-seed adequacy check that the bootstrap SE has converged at N.COEXPR, one panel per contrast: SEs that converge correlate at 0.9 or more between the seed
# replicates CB and CB2, with an SE ratio near 1, so no pair looks significant through an SE underestimated by chance. Both share one gene_i/gene_j order
# (the same CO.GENES and upper.tri()).
fig_pdf("extra/S_coexpr_seed_compare.pdf", 18, 3.2)
par(mfrow = c(1, length(.COEXPR.PARTS)))
COEXPR.SEED.CHECK <- setNames(lapply(.COEXPR.PARTS, coexpr_seed_check, cb1 = CB, cb2 = CB2), .COEXPR.PARTS)
dev.off()
COEXPR.SEED.CHECK.TABLE <- do.call(rbind, lapply(names(COEXPR.SEED.CHECK), seed_check_rows, checks = COEXPR.SEED.CHECK, count_label = "n_pairs"))
cat("Pair bootstrap SEs, seed replicate 1 against 2:\n"); print(COEXPR.SEED.CHECK.TABLE, digits = 3, row.names = FALSE)

## 4.5 Pair-level classification
## Pair-level classification (Methods: Co-expression, Inference for pairs), the analogue of the gene classes (Section 3): in each scheme the primaries X and
## Y are tested by the sign test with BH across pairs, and equivalence and split tests, adjusted within each branch, split the outcome with the labels of the
## genes (coexpr_two_test_class(), classify_two_test()). CB.CLASS holds the regulatory classes, CB.DOM.CLASS the inheritance classes and CB.TDOM.CLASS the
## trans inheritance classes, each with the share and bounded ratio of its scheme. CB.Q holds the genome-wide q-value of every pair contrast
## (coexpr_pair_q.csv).
CB.Q <- lapply(setNames(.COEXPR.TEST.PARTS, .COEXPR.TEST.PARTS), function(nm) p.adjust(CB[[nm]]$p, "BH"))
write.csv(data.frame(CB$total[c("gene_i", "gene_j")], CB.Q), file.path(TABLE.DIR, "coexpr_pair_q.csv"), row.names = FALSE)
CB.CLASS      <- coexpr_two_test_class(CB, "regulation")
CB.DOM.CLASS  <- coexpr_two_test_class(CB, "inheritance")
CB.TDOM.CLASS <- coexpr_two_test_class(CB, "trans_inh")

## 4.5b Differential attenuation of the pair correlations
# A residual correlation is the biological correlation attenuated by about sqrt(R_g R_g'), the reliabilities of the two genes in that group, and groups differ
# in depth, cell number and dispersion, so two groups with one biological correlation can differ in observed correlation. The CO.GENES floor does not equalize
# attenuation across groups. COEXPR.ATTN compares, per contrast, the observed point contrasts with those of the disattenuated correlations
# r / sqrt(R_g R_g') of each group (R from gene_reliability(kind = "residual") on the group's own fit and offsets): their Spearman correlation over pairs, the
# share of significant pairs (q < CLASS.SIG) whose disattenuated contrast keeps its sign, and the median of the attenuation difference between the groups a
# contrast compares (a_1 - a_2, a = sqrt(R_g R_g')), the contrast that a shared biological correlation of 1 would show from attenuation alone. A sensitivity
# analysis: the tests and classes stay on the observed correlations.
COEXPR.ATTN <- local({
  src <- list(MIX.SC = list(f = CONTRAST.FITS$MIX.SC, o = EXPO.MIX.SC), MIX.SE = list(f = CONTRAST.FITS$MIX.SE, o = EXPO.MIX.SE),
              HYC.SC = list(f = CONTRAST.FITS$HYC.SC.N, o = CONTRAST.EXPOS$HYC.SC.N), HYC.SE = list(f = CONTRAST.FITS$HYC.SE.N, o = CONTRAST.EXPOS$HYC.SE.N),
              HYT.SC = list(f = CONTRAST.FITS$HYT.SC.N, o = CONTRAST.EXPOS$HYT.SC.N), HYT.SE = list(f = CONTRAST.FITS$HYT.SE.N, o = CONTRAST.EXPOS$HYT.SE.N))
  up <- upper.tri(matrix(0, length(CO.GENES), length(CO.GENES)))
  a <- r <- list()
  for (k in names(src)) {
    rel <- gene_reliability(setNames(list(src[[k]]$f), k), CO.GENES, expos = setNames(list(src[[k]]$o), k), kind = "residual")
    a[[k]] <- sqrt(outer(rel, rel))[up]; r[[k]] <- suppressWarnings(cor(t(RESID[[k]])))[up]
  }
  d <- r; for (k in names(d)) d[[k]] <- r[[k]] / a[[k]]
  obs <- list(total = r$MIX.SC - r$MIX.SE, cis = r$HYC.SC - r$HYC.SE, trans = (r$MIX.SC - r$MIX.SE) - (r$HYT.SC - r$HYT.SE),
              dom = 0.5 * (r$HYT.SC + r$HYT.SE) - 0.5 * (r$MIX.SC + r$MIX.SE))
  adj <- list(total = d$MIX.SC - d$MIX.SE, cis = d$HYC.SC - d$HYC.SE, trans = (d$MIX.SC - d$MIX.SE) - (d$HYT.SC - d$HYT.SE),
              dom = 0.5 * (d$HYT.SC + d$HYT.SE) - 0.5 * (d$MIX.SC + d$MIX.SE))
  att <- list(total = a$MIX.SC - a$MIX.SE, cis = a$HYC.SC - a$HYC.SE, trans = (a$MIX.SC - a$MIX.SE) - (a$HYT.SC - a$HYT.SE),
              dom = 0.5 * (a$HYT.SC + a$HYT.SE) - 0.5 * (a$MIX.SC + a$MIX.SE))
  rows <- list()
  for (k in names(obs)) {
    ok <- is.finite(obs[[k]]) & is.finite(adj[[k]]); sg <- ok & (CB.Q[[k]] < CLASS.SIG) %in% TRUE
    rows[[k]] <- data.frame(contrast = k, pairs = sum(ok), spearman_obs_adj = cor(obs[[k]][ok], adj[[k]][ok], method = "spearman"), significant = sum(sg),
                            share_sig_same_sign = if (any(sg)) mean(sign(adj[[k]][sg]) == sign(obs[[k]][sg])) else NA_real_,
                            median_attn_difference = median(att[[k]][ok]), q10_attn_difference = unname(quantile(att[[k]][ok], 0.1)),
                            q90_attn_difference = unname(quantile(att[[k]][ok], 0.9)), row.names = NULL)
  }
  do.call(rbind, rows)
})
cat("Differential attenuation of the pair correlations (sensitivity):\n"); print(COEXPR.ATTN, digits = 3, row.names = FALSE)
write.csv(COEXPR.ATTN, file.path(TABLE.DIR, "coexpr_attenuation.csv"), row.names = FALSE)

## 4.5c Compositional covariance
# Given a cell's library, the counts of two distinct genes are multinomial, with covariance -L q_g q_h, so the sampling alone gives their residuals a negative
# correlation of at most -sqrt(q_g q_h / ((1 - q_g)(1 - q_h))) in size (the biological variance adds to the denominator), largest for the abundant genes that
# CO.GENES favours. It enters each group, so a contrast carries only its difference between groups. COEXPR.COMPOSITION gives, per group, the
# median and the most negative value of this term over the pairs (q the gene's mean share of the group's libraries), against the median |observed contrast|.
COEXPR.COMPOSITION <- local({
  mats <- list(Pc = MIX.SC, Pe = MIX.SE, Hc = HYB.SC, He = HYB.SE)
  up <- upper.tri(matrix(0, length(CO.GENES), length(CO.GENES)))
  rows <- list()
  for (k in names(mats)) {
    q <- Matrix::rowSums(mats[[k]][CO.GENES, ]) / sum(Matrix::colSums(mats[[k]])); x <- -sqrt(outer(q / (1 - q), q / (1 - q)))[up]
    rows[[k]] <- data.frame(group = k, median_term = median(x), min_term = min(x), median_abs_total_contrast = median(abs(COEXPR.POINT$total[up]), na.rm = TRUE),
                            row.names = NULL)
  }
  do.call(rbind, rows)
})
cat("Compositional correlation of pairs from multinomial sampling:\n"); print(COEXPR.COMPOSITION, digits = 3, row.names = FALSE)

## Figure 11: pair cis vs trans scatter above the regulatory class counts
fig_pdf("main/11_coexpr_cis_trans.pdf", 6, 11)
par(mfrow = c(2, 1), mar = c(5, 4.5, 2, 1))
plot_coexpr_scatter(CB.CLASS, "regulation")
par(mar = c(13, 4.5, 2, 1))
class_count_barplot(CB.CLASS$class, REG.CLASS, COLOR.LIST.1, "co-expression pair regulatory class", ylab = "# of pairs")
dev.off()

fig_pdf("extra/S_coexpr_dom_class.pdf", 6, 11)
par(mfrow = c(2, 1), mar = c(5, 4.5, 2, 1))
plot_coexpr_scatter(CB.DOM.CLASS, "inheritance")
par(mar = c(12, 4.5, 2, 1))
class_count_barplot(CB.DOM.CLASS$class, DOM.CLASS, COLOR.LIST.2, "Co-expression pair inheritance class", ylab = "# of pairs")
dev.off()

cat("Pair inheritance classes:\n"); print(table(factor(CB.DOM.CLASS$class, levels = c(DOM.CLASS, "Ambiguous"))))
cat("Pair trans inheritance classes:\n"); print(table(factor(CB.TDOM.CLASS$class, levels = c(TDOM.CLASS, "Ambiguous"))))

## 4.6 Co-expression null: permutation (total, cis, trans) and within-genome reassignment (dom)
## Draws for the joint null of the total, cis, trans and dom spectra (rank-matched axis testing); one draw yields all four null spectra (coexpr_perm_one()).
## The total null re-splits the pooled parent cells into pseudo-Sc and pseudo-Se groups of the original sizes; the cis null swaps the two alleles' residuals in a
## random subset of the hybrid cells (an independent coin flip per cell); the trans null is the total null minus the cis null, the same swaps on the same
## cells, so total = cis + trans holds in every draw as for the observed axes. The dominance null pools the Sc parent's cells with the Sc residuals of the hybrid
## cells and the Se parent's cells with the Se residuals, reassigns each pool to parental and hybrid groups of the original sizes, and recomputes dom with the
## decile-median adjustment applied to the draw itself (under the null the pooled cells are exchangeable, so the observed shift is not subtracted). The draws
## are pre-drawn from their own seed streams.
N.SC  <- ncol(RESID$MIX.SC)
N.SE  <- ncol(RESID$MIX.SE)
N.HYB <- ncol(RESID.AXIS$HYC.SC)      # the axis nulls work on the undivided hybrid cells, as the axes do, with one set of allele swaps for cis and trans
stopifnot(ncol(RESID.AXIS$HYT.SC) == N.HYB)
N.KEEP        <- 15
N.PERM.COEXPR <- 10000
SEED.COEXPR.PERM <- 2     # permutation draws (total, cis)
SEED.COEXPR.NULL <- 3     # within-genome reassignments of the dominance null
DRAWS.PERM.COEXPR <- with_local_seed(SEED.COEXPR.PERM, lapply(seq_len(N.PERM.COEXPR), coexpr_perm_draw, nH = N.HYB, n_tot = N.SC + N.SE))
DRAWS.DOM.COEXPR  <- with_local_seed(SEED.COEXPR.NULL, lapply(seq_len(N.PERM.COEXPR), coexpr_dom_draw, nSC = N.SC, nSE = N.SE, nH = N.HYB))
## ---- Cluster round trip: Rscript coexpr_perm.R ----
## Reads coexpr_perm_inputs.rda (saved below), writes coexpr_perm_output.rda (NULL.TOTAL.RANKS, NULL.CIS.RANKS, NULL.TRANS.RANKS, NULL.DOM.RANKS and
## COEXPR.PERM.KEY). COEXPR.PERM.KEY fingerprints the inputs (genes, cells and residual sums of each group, N.KEEP, the number of draws and their seeds); the
## job echoes it and check_cluster_key() confirms the output was built from these inputs.
COEXPR.PERM.KEY <- list(genes = rownames(RESID.AXIS$MIX.SC), cells = vapply(RESID.AXIS, ncol, integer(1)), resid = vapply(RESID.AXIS, sum, numeric(1)),
                        n_keep = N.KEEP, draws = N.PERM.COEXPR, seeds = c(perm = SEED.COEXPR.PERM, dom = SEED.COEXPR.NULL))
save(RESID.AXIS, N.SC, N.KEEP, DRAWS.PERM.COEXPR, DRAWS.DOM.COEXPR, COEXPR.PERM.KEY, file = file.path(INPUT.DIR, "coexpr_perm_inputs.rda"))
local({
  env <- new.env()
  load_cluster_output(file.path(OUTPUT.DIR, "coexpr_perm_output.rda"), "coexpr_perm.R", envir = env)   # NULL.*.RANKS, COEXPR.PERM.KEY
  check_cluster_key(env$COEXPR.PERM.KEY, COEXPR.PERM.KEY, "coexpr_perm_output.rda", "coexpr_perm.R")
  invisible(list2env(mget(c("NULL.TOTAL.RANKS", "NULL.CIS.RANKS", "NULL.TRANS.RANKS", "NULL.DOM.RANKS"), envir = env), envir = globalenv()))
})
## ---- end cluster round trip ----

## 4.7 Rank check and candidate axes
# Runs coexpr_rank_check() on each of the four divergence matrices (total, cis, trans, dom): whether one shared factor describes the matrix (rank-1 R^2),
# and its candidate axes, the top n_candidate (40) axes by |eigenvalue|, each with its share of the total squared-eigenvalue variance (axis_var) and its
# effective number of driving genes (axis_pr, the participation ratio 1 / sum(loading^4) of a unit-length loading vector). sig_axes keeps the axes with
# axis_var >= 0.01 and axis_pr >= MIN.EFFECTIVE.GENES; a dropped axis is named on the console. The table lists the top N.KEEP axes. coexpr_rank_check()
# sorts the eigenpairs by |eigenvalue| once, so axis k means the same axis in the rank check, the candidate table, the mixtures, the null comparison and
# Axis 1 and 2 below.
MIN.EFFECTIVE.GENES <- 10
COEXPR.AXES   <- c("total", "cis", "trans", "dom")
RANK.CHECK.LIST <- list()
CANDIDATE.LIST  <- list()
for (ax in COEXPR.AXES) {
  fig_pdf(sprintf("extra/S_coexpr_rank_check_%s_own.pdf", ax), 5, 5)
  RANK.CHECK.LIST[[ax]] <- coexpr_rank_check(COEXPR.AXIS.POINT[[ax]], k = 1)
  dev.off()
  cat(sprintf("%s: rank-1 R^2 = %.3f\n", ax, RANK.CHECK.LIST[[ax]]$r2))

  CANDIDATE.LIST[[ax]] <- local({
    rank_check <- RANK.CHECK.LIST[[ax]]
    n_candidate <- min(40, length(rank_check$values) - 1)
    axis_order  <- seq_len(n_candidate)   # coexpr_rank_check() sorts by |eigenvalue|
    axis_var    <- setNames(rank_check$values[axis_order]^2 / sum(rank_check$values^2), axis_order)
    axis_pr     <- setNames(sapply(axis_order, function(k) 1 / sum(rank_check$vectors[, k]^4)), axis_order)

    sig_axes <- as.integer(names(axis_var)[axis_var >= 0.01])
    dropped  <- sig_axes[axis_pr[as.character(sig_axes)] < MIN.EFFECTIVE.GENES]
    if (length(dropped) > 0)
      cat(sprintf("%s: dropping axis %d (eff_genes = %.1f, below floor of %d)\n", ax, dropped, axis_pr[as.character(dropped)], MIN.EFFECTIVE.GENES), sep = "")
    sig_axes <- setdiff(sig_axes, dropped)

    list(axis_var = axis_var, axis_pr = axis_pr, sig_axes = sig_axes,
         table = data.frame(axis = axis_order, var = axis_var, eff_genes = axis_pr)[seq_len(min(N.KEEP, n_candidate)), ])
  })
  cat(sprintf("\n-- %s: candidate axes --\n", ax))
  print(CANDIDATE.LIST[[ax]]$table)
  cat(sprintf("%s: axes clearing the variance and participation-ratio floors: %s\n", ax, paste(CANDIDATE.LIST[[ax]]$sig_axes, collapse = ", ")))
}

## 4.8 Mixture model and GO enrichment for candidate axes
# Fits a two-component Gaussian mixture (mixtools::normalmixEM) to the gene loadings of each axis that cleared the floors of 4.7, starting EM from the data
# (means at the 25th and 75th percentiles of the loadings, SDs of half the loadings' SD, equal weights), so the fit, the poles and the enrichment sets are the
# same on every run. Genes go to the low or high pole by posterior probability (> 0.5), and each pole (>= 5 genes) gets BP GO enrichment against CO.GENES.
# One page per axis; EXTRA.AXES.LIST holds per axis (axis<k>) the variance and participation-ratio stats, the mixture parameters, the two gene sets and their
# enrichment results. KEGG.DATA is the offline KEGG snapshot (kegg_local()), the one pathway release used by every enrichment of the run (Sections 4, 7, 8).
KEGG.DATA <- kegg_local("sce")
EXTRA.AXES.LIST <- list()
for (ax in COEXPR.AXES) {
  fig_pdf(sprintf("extra/S_coexpr_%s_axis_mixtures.pdf", ax), 6, 5)
  EXTRA.AXES.LIST[[ax]] <- local({
    rank_check <- RANK.CHECK.LIST[[ax]]
    out <- list()
    for (k in CANDIDATE.LIST[[ax]]$sig_axes) {
      load_k <- setNames(rank_check$vectors[, k], rownames(COEXPR.AXIS.POINT[[ax]]))
      mix_k  <- tryCatch(normalmixEM(load_k, k = 2, lambda = c(0.5, 0.5), mu = unname(quantile(load_k, c(0.25, 0.75))), sigma = rep(sd(load_k) / 2, 2)), error = function(e) NULL)
      if (is.null(mix_k)) next
      n_iter <- length(mix_k$all.loglik) - 1
      if (n_iter >= 1000) message(sprintf("%s axis %d: the mixture fit did not converge in %d EM iterations", ax, k, n_iter))

      plot(mix_k, loglik = FALSE, density = TRUE, xlab2 = sprintf("loading on %s %d", ax, k))

      lo <- which.min(mix_k$mu); hi <- which.max(mix_k$mu)
      genes_lo <- names(load_k)[mix_k$posterior[, lo] > 0.5]
      genes_hi <- names(load_k)[mix_k$posterior[, hi] > 0.5]

      out[[paste0("axis", k)]] <- list(
        var_explained = CANDIDATE.LIST[[ax]]$axis_var[as.character(k)], eff_genes = CANDIDATE.LIST[[ax]]$axis_pr[as.character(k)],
        mu = mix_k$mu[c(lo, hi)], sigma = mix_k$sigma[c(lo, hi)], lambda = mix_k$lambda[c(lo, hi)],
        loglik = mix_k$loglik, n_iter = n_iter,
        genes_lo = genes_lo, genes_hi = genes_hi,
        enrich_lo = axis_pole_enrichment(genes_lo, CO.GENES, "BP", min_genes = 5), enrich_hi = axis_pole_enrichment(genes_hi, CO.GENES, "BP", min_genes = 5))
    }
    out
  })
  dev.off()

  cat(sprintf("\n-- %s: axis mixture components --\n", ax))
  print(round(sapply(EXTRA.AXES.LIST[[ax]], axis_mixture_summary), 3))
}

## 4.9 Axis validation against the null
# Tests the top N.KEEP axes by variance share (whether or not they cleared the floors of 4.7) against their own null (permutation for total, cis and trans,
# within-genome reassignment for dom): the k-th largest candidate axis against the null's k-th largest squared eigenvalue (rank-matched, no single shared
# threshold). BH q-values run across the candidate axes; rank-matched nulls make the axis tests positively related, the setting in which BH keeps the false
# discovery rate at its nominal level. The mixture results (EXTRA.AXES.LIST) are kept for the axes with q < 0.05. VALIDATED.LIST keeps them with the p-value
# table and the validated axis numbers.
NULL.RANKS.LIST <- list(total = NULL.TOTAL.RANKS, cis = NULL.CIS.RANKS, trans = NULL.TRANS.RANKS, dom = NULL.DOM.RANKS)
VALIDATED.LIST <- list()
for (ax in COEXPR.AXES) {
  VALIDATED.LIST[[ax]] <- local({
    axis_var <- CANDIDATE.LIST[[ax]]$axis_var
    null_ranks <- NULL.RANKS.LIST[[ax]]
    candidate_axes <- as.integer(names(axis_var)[seq_len(min(N.KEEP, length(axis_var)))])
    candidate_raw  <- axis_var[as.character(candidate_axes)] * sum(RANK.CHECK.LIST[[ax]]$values^2)
    ## Add-one p-value (as in class_identity_overlap()): the observed axis counts as one draw of the null, so the smallest p is 1 / (N.PERM.COEXPR + 1),
    ## the resolution of the draws.
    candidate_p    <- sapply(seq_along(candidate_raw), function(k) (1 + sum(null_ranks[, k] >= candidate_raw[k])) / (1 + nrow(null_ranks)))
    candidate_q    <- p.adjust(candidate_p, method = "BH")
    validated_axes <- candidate_axes[candidate_q < 0.05]

    list(table = data.frame(axis = candidate_axes, raw = candidate_raw, p_value = candidate_p, q_value = candidate_q),
         validated_axes = validated_axes,
         extra_axes = EXTRA.AXES.LIST[[ax]][intersect(paste0("axis", validated_axes), names(EXTRA.AXES.LIST[[ax]]))])
  })

  cat(sprintf("\n-- %s: axis validation --\n", ax))
  local({
    vt <- VALIDATED.LIST[[ax]]$table
    vt$p_value <- signif(vt$p_value, 4)   # four significant digits show the floor 1 / (N.PERM.COEXPR + 1)
    vt$q_value <- signif(vt$q_value, 4)
    print(vt)
  })
  cat(sprintf("%s: validated axes = %s\n", ax, paste(VALIDATED.LIST[[ax]]$validated_axes, collapse = ", ")))
}

# Mixture and enrichment results for the validated total axes, at BH q < 0.05 (axis_pole_enrichment())
EXTRA.AXES <- VALIDATED.LIST$total$extra_axes
for (nm in names(EXTRA.AXES)) {
  cat(sprintf("\n-- total %s: enrichment, low-loading pole (top terms, BH q < 0.05) --\n", nm))
  print_enrich_brief(EXTRA.AXES[[nm]]$enrich_lo, q = 0.05)
  cat(sprintf("\n-- total %s: enrichment, high-loading pole (top terms, BH q < 0.05) --\n", nm))
  print_enrich_brief(EXTRA.AXES[[nm]]$enrich_hi, q = 0.05)
}

## 4.10 Total Axis 1
# Axis 1 is the eigenpair of largest |eigenvalue| of the total matrix (RANK.CHECK.LIST$total$loading1). POS.LOAD.GENES is its high-loading pole and
# NEG.LOAD.GENES its low-loading pole; the enrichments printed below name them. MF, CC and KEGG enrichment are added for both poles.
AXIS1 <- EXTRA.AXES$axis1
if (is.null(AXIS1)) message("total axis 1 was not validated (4.9); the axis 1 analyses below run on empty gene sets")
NEG.LOAD.GENES <- AXIS1$genes_lo
POS.LOAD.GENES <- AXIS1$genes_hi
cat(sprintf("Total axis 1: %d genes in the low-loading pole, %d in the high-loading pole, of %d CO.GENES\n", length(NEG.LOAD.GENES), length(POS.LOAD.GENES), length(CO.GENES)))

AXIS1.ENRICH <- lapply(list(NEG = list(genes = NEG.LOAD.GENES, bp = AXIS1$enrich_lo), POS = list(genes = POS.LOAD.GENES, bp = AXIS1$enrich_hi)), function(pole)
  c(list(BP = pole$bp), lapply(c(MF = "MF", CC = "CC", KEGG = "KEGG"), axis_pole_enrichment, genes = pole$genes, universe = CO.GENES, kegg_data = KEGG.DATA)))
for (pole in names(AXIS1.ENRICH)) for (o in names(AXIS1.ENRICH[[pole]])) {
  cat(sprintf("\n-- total axis 1, %s pole: %s enrichment (top terms, BH q < 0.05) --\n", pole, o))
  print_enrich_brief(AXIS1.ENRICH[[pole]][[o]], q = 0.05)
}

# Growth-rate check: log2 fold change in mean expression (Sc/Se) for each loading pole
POS.MU.LOG2FC <- setNames(log2(CONTRAST.FITS$MIX.SC[POS.LOAD.GENES, "MU"] / CONTRAST.FITS$MIX.SE[POS.LOAD.GENES, "MU"]), POS.LOAD.GENES)
NEG.MU.LOG2FC <- setNames(log2(CONTRAST.FITS$MIX.SC[NEG.LOAD.GENES, "MU"] / CONTRAST.FITS$MIX.SE[NEG.LOAD.GENES, "MU"]), NEG.LOAD.GENES)
cat("log2(Sc mu / Se mu), high-loading pole:\n"); print(summary(POS.MU.LOG2FC))
cat("log2(Sc mu / Se mu), low-loading pole:\n"); print(summary(NEG.MU.LOG2FC))

fig_pdf("extra/S_coexpr_growth_check.pdf", 5, 5)
boxplot(list(POS = POS.MU.LOG2FC, NEG = NEG.MU.LOG2FC), ylab = "log2(Sc MU / Se MU)", main = "mean expression shift by loading pole")
abline(h = 0, lty = 2, col = COLOR.GREY[["dark"]])
dev.off()

# Per-species mean expression level for the low-loading pole
NEG.MU.SC <- setNames(log2(CONTRAST.FITS$MIX.SC[NEG.LOAD.GENES, "MU"]), NEG.LOAD.GENES)
NEG.MU.SE <- setNames(log2(CONTRAST.FITS$MIX.SE[NEG.LOAD.GENES, "MU"]), NEG.LOAD.GENES)
cat("log2 mu of the low-loading pole, Sc parent:\n"); print(summary(NEG.MU.SC))
cat("log2 mu of the low-loading pole, Se parent:\n"); print(summary(NEG.MU.SE))

fig_pdf("extra/S_coexpr_neg_group_by_species.pdf", 5, 5)
boxplot(list(Sc = NEG.MU.SC, Se = NEG.MU.SE), ylab = "log2(MU)", main = "axis 1 low-loading pole: level by species")
dev.off()

cat("Low-loading pole: the 15 most Sc-elevated genes, log2(Sc mu / Se mu):\n"); print(head(sort(NEG.MU.LOG2FC, decreasing = TRUE), 15))

fig_pdf("extra/S_coexpr_neg_log2fc_hist.pdf", 6, 5)
hist(NEG.MU.LOG2FC, breaks = 30, xlab = "log2(Sc MU / Se MU)", main = "axis 1 low-loading pole, per-gene expression shift")
abline(v = 0, lty = 2, col = COLOR.GREY[["dark"]])
dev.off()

# Enrichment for the genes at least 2-fold Sc-elevated within the low-loading pole
NEG.TAIL.GENES <- names(NEG.MU.LOG2FC)[NEG.MU.LOG2FC > 1]
cat(sprintf("Low-loading pole genes at least 2-fold higher in Sc: %d\n", length(NEG.TAIL.GENES)))
NEG.TAIL.ENRICH <- lapply(c(BP = "BP", CC = "CC"), axis_pole_enrichment, genes = NEG.TAIL.GENES, universe = CO.GENES)
for (o in names(NEG.TAIL.ENRICH)) {
  cat(sprintf("\n-- low-loading pole, 2-fold Sc-elevated genes: %s enrichment (top terms, BH q < 0.05) --\n", o))
  print_enrich_brief(NEG.TAIL.ENRICH[[o]], q = 0.05)
}

# Cis/trans decomposition of axis 1's eigenvalue
AXIS1.CT <- coexpr_axis_cis_trans(RANK.CHECK.LIST$total$loading1, COEXPR.AXIS.POINT)
cat("Cis/trans decomposition of total axis 1:\n"); print(AXIS1.CT)

## 4.11 Total Axis 2
# Axis 2 is the second largest |eigenvalue| (RANK.CHECK.LIST$total$vectors[, 2]), with its high-loading (AXIS2.HI.GENES) and low-loading (AXIS2.LO.GENES)
# poles; the enrichments printed in 4.9 name them.
if (is.null(EXTRA.AXES$axis2)) message("total axis 2 was not validated (4.9); the axis 2 analyses below run on empty gene sets")
AXIS2.HI.GENES <- EXTRA.AXES$axis2$genes_hi
AXIS2.LO.GENES <- EXTRA.AXES$axis2$genes_lo
cat(sprintf("Total axis 2: %d genes in the high-loading pole, %d in the low-loading pole\n", length(AXIS2.HI.GENES), length(AXIS2.LO.GENES)))

# Per-species mean expression level for the high-loading pole
AXIS2.HI.MU.SC <- setNames(log2(CONTRAST.FITS$MIX.SC[AXIS2.HI.GENES, "MU"]), AXIS2.HI.GENES)
AXIS2.HI.MU.SE <- setNames(log2(CONTRAST.FITS$MIX.SE[AXIS2.HI.GENES, "MU"]), AXIS2.HI.GENES)
cat("log2 mu of the axis 2 high-loading pole, Sc parent:\n"); print(summary(AXIS2.HI.MU.SC))
cat("log2 mu of the axis 2 high-loading pole, Se parent:\n"); print(summary(AXIS2.HI.MU.SE))
if (length(AXIS2.HI.GENES) > 0) print(wilcox.test(AXIS2.HI.MU.SC, AXIS2.HI.MU.SE, paired = TRUE))

fig_pdf("extra/S_coexpr_resp_group_by_species.pdf", 5, 5)
boxplot(list(Sc = AXIS2.HI.MU.SC, Se = AXIS2.HI.MU.SE), ylab = "log2(MU)", main = "axis 2 high-loading pole: level by species")
dev.off()

# Cis/trans decomposition of axis 2's eigenvalue
AXIS2.CT <- coexpr_axis_cis_trans(RANK.CHECK.LIST$total$vectors[, 2], COEXPR.AXIS.POINT)
cat("Cis/trans decomposition of total axis 2:\n"); print(AXIS2.CT)

# Pairs within the axis 1 high pole, within the low pole and across them, by regulatory class (CB.CLASS).
AXIS1.PAIR.TYPE <- local({
  pole <- setNames(rep(c("POS", "NEG"), c(length(POS.LOAD.GENES), length(NEG.LOAD.GENES))), c(POS.LOAD.GENES, NEG.LOAD.GENES))
  gi <- pole[CB.CLASS$gene_i]; gj <- pole[CB.CLASS$gene_j]
  out <- rep(NA_character_, nrow(CB.CLASS))
  both <- !is.na(gi) & !is.na(gj)
  out[both] <- ifelse(gi[both] == gj[both], paste0("within_", gi[both]), "cross")
  out
})
cat("Axis 1 pole pairs by regulatory class:\n"); print(table(AXIS1.PAIR.TYPE, CB.CLASS$class))

## 4.12 Dispersion/size consistency among co-expressed genes
# Agreement of the dispersion and burst size groups, and of the mean and kinetic balance groups, within CO.GENES against the genome-wide agreement at the
# same level (groups, REG.OVERLAP of 3.7). Both pairs share terms by definition (3.7), so the comparison is between gene sets, not against zero. The heatmap
# below compares every class.
CO.IDX  <- match(CO.GENES, BURST.CONTRASTS$gene)
CO.GVEC <- lapply(REG.GVEC, function(v) v[CO.IDX])
CO.VEC  <- lapply(REG.VEC, function(v) v[CO.IDX])

DISP.BSIZE.OVERLAP.CO <- class_identity_overlap(clean_reg(CO.GVEC$disp), clean_reg(CO.GVEC$bsize), levels = REG.GROUP, nperm = 2000)
MEAN.KBAL.OVERLAP.CO  <- class_identity_overlap(clean_reg(CO.GVEC$mean), clean_reg(CO.GVEC$kbal), levels = REG.GROUP, nperm = 2000)

cat(sprintf("Disp vs bsize group concordance (structural, see STRUCT.COUPLING): genome-wide = %.3f (n = %d, kappa = %.3f, p = %.4f), CO.GENES = %.3f (n = %d, kappa = %.3f, p = %.4f)\n",
  REG.OVERLAP$disp_bsize$concordance, REG.OVERLAP$disp_bsize$n_genes, REG.OVERLAP$disp_bsize$kappa, REG.OVERLAP$disp_bsize$kappa_p,
  DISP.BSIZE.OVERLAP.CO$concordance,  DISP.BSIZE.OVERLAP.CO$n_genes,  DISP.BSIZE.OVERLAP.CO$kappa,  DISP.BSIZE.OVERLAP.CO$kappa_p))
cat(sprintf("Mean vs frequency-size balance group concordance: genome-wide = %.3f (n = %d, kappa = %.3f, p = %.4f), CO.GENES = %.3f (n = %d, kappa = %.3f, p = %.4f)\n",
  REG.OVERLAP$mean_kbal$concordance, REG.OVERLAP$mean_kbal$n_genes, REG.OVERLAP$mean_kbal$kappa, REG.OVERLAP$mean_kbal$kappa_p,
  MEAN.KBAL.OVERLAP.CO$concordance,  MEAN.KBAL.OVERLAP.CO$n_genes,  MEAN.KBAL.OVERLAP.CO$kappa,  MEAN.KBAL.OVERLAP.CO$kappa_p))

class_heatmap_grid("extra/S_coexpr_burst_mechanism_heatmap.pdf",
                   data.frame(y_kind = "REG", y_q = c("disp", "mean"), x_kind = "REG", x_q = c("bsize", "kbal")),
                   list(REG = CO.VEC), OVERLAP.FDR, width = 10, height = 5, mfrow = c(1, 2), kind_words = c(REG = ""), suffix = " (CO.GENES)")

# Fraction of each pole classified any-trans on each burst-kinetics axis
AXIS.POLE.GROUPS <- list(Axis1.High = POS.LOAD.GENES,
                         Axis1.Low  = NEG.LOAD.GENES,
                         Axis2.High = AXIS2.HI.GENES,
                         Axis2.Low  = AXIS2.LO.GENES)
cat("Share of each axis pole with a significant trans component, by quantity:\n")
print(t(sapply(AXIS.POLE.GROUPS, pole_trans_fractions, contrasts = BURST.CONTRASTS, disp_class = REG.VEC$disp, bsize_class = REG.VEC$bsize, kbal_class = REG.VEC$kbal)))

## 4.13 Cis and trans candidate axes
# The detailed enrichment of every cis and trans axis that cleared validation
local(for (ax_mode in c("cis", "trans")) {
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
})

# Checkpoint: the residuals, point estimates, pair bootstrap and classes, the axes and their enrichments, and KEGG.DATA, which Sections 7 and 8 use.
save(RESID, RESID.AXIS, COEXPR.DOM.BINS, COEXPR.DOM.SHIFT, COEXPR.POINT, COEXPR.AXIS.POINT, COEXPR.MARGIN, CB, CB2, CB.CLASS, CB.DOM.CLASS, CB.TDOM.CLASS,
     COEXPR.STAGE.B, COEXPR.RESOLUTION, COEXPR.ATTN, COEXPR.COMPOSITION,
     RANK.CHECK.LIST, CANDIDATE.LIST, EXTRA.AXES.LIST, VALIDATED.LIST,
     AXIS1.CT, AXIS2.CT, AXIS1.PAIR.TYPE, DISP.BSIZE.OVERLAP.CO, MEAN.KBAL.OVERLAP.CO, AXIS1.ENRICH, NEG.TAIL.ENRICH, KEGG.DATA,
     file = ckpt_path(4))

console_start(5)
set.seed(SEED.SECTION + 5)
##############################################################################
## 5. INTRINSIC / EXTRINSIC NOISE (two-allele decomposition, Appendix D)   ##
##############################################################################
## 5.1 Reliability calibration
# The intrinsic fraction of a gene is omega = sigma2_q / (sigma2_v + sigma2_q) of Methods Appendix D (PLOIDY.COMP, Section 2.6): the share of the hybrid's
# biological allele variance that the two alleles do not share, from the factorial second moments of the Hc and He counts within their allele libraries in all hybrid cells
# (ploidy_components()); 1 - omega is the extrinsic share, the allele covariance. omega is read from the biological variance left after the Poisson term, so
# it is imprecise where that variance is small against the counting noise. The reliability of each allele, the biological share of the variance of its
# scaled counts averaged over the cells as the estimators average them, R = phi / (phi + mean(1 / M_i)) (gene_reliability(kind = "scaled"): each cell's
# scaled count has variance phi + 1 / M_i, so the shallow cells weigh in through their larger counting noise), measures this, and the fraction is read only
# for genes whose attenuation sqrt(R_Sc R_Se) reaches a floor.
RHO.HYB.SC <- gene_reliability(CONTRAST.FITS["HYB.SC"], GENES, expos = list(HYB.SC = EXPO.HYB.SC), kind = "scaled")
RHO.HYB.SE <- gene_reliability(CONTRAST.FITS["HYB.SE"], GENES, expos = list(HYB.SE = EXPO.HYB.SE), kind = "scaled")

# Bootstrap SE of omega against the attenuation, on a reliability-stratified sample of genes (up to n_per_bin genes from each quantile bin of the attenuation,
# so the sparse low-reliability end is represented), to see where the SE flattens. Each replicate resamples the hybrid cells once, each cell keeping its two
# allele counts and offsets, and recomputes omega of every sampled gene (ploidy_components()). INTR.REL.CHECK holds the sampled genes, their
# omega and its SE, the attenuation and the floor summary; the right panel shows whether omega itself drifts with reliability.
fig_pdf("extra/S_intrinsic_reliability_check.pdf", 9, 4.5)
INTR.REL.CHECK <- local({
  n_per_bin <- 40; n_bins <- 10; B <- 300; seed <- 1
  attn  <- sqrt(RHO.HYB.SC * RHO.HYB.SE)
  samp  <- local({
    ok    <- is.finite(attn)
    bins  <- cut(attn[ok], breaks = quantile(attn[ok], seq(0, 1, length.out = n_bins + 1)), include.lowest = TRUE)
    with_local_seed(seed, unname(unlist(tapply(names(attn)[ok], bins, function(g) sample(g, min(n_per_bin, length(g)))))))
  })
  sc <- HYB.SC[samp, , drop = FALSE]; se <- HYB.SE[samp, , drop = FALSE]; n <- ncol(sc)
  om_obs  <- PLOIDY.COMP$omega[match(samp, rownames(PLOIDY.COMP))]
  om_boot <- matrix(NA_real_, length(samp), B)
  with_local_seed(seed, for (b in seq_len(B)) {
    ix <- sample.int(n, n, replace = TRUE)
    om_boot[, b] <- ploidy_components(sc[, ix, drop = FALSE], se[, ix, drop = FALSE], EXPO.HYB.SC[ix], EXPO.HYB.SE[ix],
                                      EXPO.HYB.SC[ix] * DEPTH.REF, EXPO.HYB.SE[ix] * DEPTH.REF)$omega
  })
  se_om <- apply(om_boot, 1, sd, na.rm = TRUE)
  a     <- attn[samp]

  bins  <- cut(a, breaks = quantile(a, seq(0, 1, length.out = n_bins + 1)), include.lowest = TRUE)
  bin_x <- tapply(a, bins, median)

  floor_summary <- do.call(rbind, lapply(seq(0.05, 0.6, by = 0.05), se_floor_row, attn = a, se = list(se_omega = se_om), count_label = "n_genes"))

  op <- par(mfrow = c(1, 2)); on.exit(par(op))
  plot(a, se_om, pch = 19, cex = 0.4, col = COLOR.GREY[["mid"]], xlab = expression(sqrt(rho[Sc] * rho[Se])), ylab = expression("bootstrap SE of " * omega), main = "Precision of the intrinsic fraction")
  lines(bin_x, tapply(se_om, bins, median, na.rm = TRUE), type = "b", pch = 19, lwd = 2)

  plot(a, om_obs, pch = 19, cex = 0.4, col = COLOR.GREY[["mid"]], ylim = c(0, 1), xlab = expression(sqrt(rho[Sc] * rho[Se])), ylab = expression(omega), main = "Intrinsic fraction by reliability")
  lines(bin_x, tapply(om_obs, bins, median, na.rm = TRUE), type = "b", pch = 19, lwd = 2)

  list(genes = samp, omega = om_obs, se_omega = se_om, attn = a, floor_summary = floor_summary)
})
dev.off()
cat("Bootstrap SE of omega by reliability floor:\n"); print(INTR.REL.CHECK$floor_summary, digits = 3, row.names = FALSE)

## 5.2 Depth confound check
# Both alleles of a gene share the cell and therefore its sequencing depth, so depth-correlated structure the offsets leave in the counts would enter the allele
# covariance sigma2_v as shared, extrinsic noise and lower omega. Each allele's offset-scaled counts y / O are correlated with cell depth on their own (centred
# near 0, about half positive, when the offset removes depth). omega is then recomputed within depth quintiles of the hybrid cells (OMEGA.DEPTH), each
# quintile with its own allele means and the variances pooled over quintiles by cell count: the allele covariance that runs across depth
# drops out, so omega within quintiles tracks the all-cell omega when shared biological noise drives the covariance and rises toward 1 when depth does. The
# untruncated variances are pooled and truncated once, so a quintile's negative estimate cancels against the others rather than being lifted to zero.
DEPTH.CELL <- EXPO.HYB
INTR.SAMP  <- INTR.REL.CHECK$genes

DEPTH.COR.SC <- sapply(INTR.SAMP, function(g) cor(as.numeric(HYB.SC[g, ]) / EXPO.HYB.SC, DEPTH.CELL))
DEPTH.COR.SE <- sapply(INTR.SAMP, function(g) cor(as.numeric(HYB.SE[g, ]) / EXPO.HYB.SE, DEPTH.CELL))
cat("Correlation of the offset-scaled allele counts with cell depth, Sc allele:\n"); print(summary(DEPTH.COR.SC))
cat("Correlation of the offset-scaled allele counts with cell depth, Se allele:\n"); print(summary(DEPTH.COR.SE))
cat(sprintf("Share of genes with a positive depth correlation: Sc %.3f, Se %.3f\n", mean(DEPTH.COR.SC > 0, na.rm = TRUE), mean(DEPTH.COR.SE > 0, na.rm = TRUE)))

OMEGA.DEPTH <- local({
  q <- cut(DEPTH.CELL, quantile(DEPTH.CELL, seq(0, 1, length.out = 6)), include.lowest = TRUE, labels = FALSE)
  sv <- sq <- 0
  for (i in split(seq_along(DEPTH.CELL), q)) {
    pc <- ploidy_components(HYB.SC[INTR.SAMP, i, drop = FALSE], HYB.SE[INTR.SAMP, i, drop = FALSE], EXPO.HYB.SC[i], EXPO.HYB.SE[i],
                            EXPO.HYB.SC[i] * DEPTH.REF, EXPO.HYB.SE[i] * DEPTH.REF)
    sv <- sv + length(i) * pc$sigma2_v_raw; sq <- sq + length(i) * pc$sigma2_q_raw
  }
  sv <- pmax(sv, 0); sq <- pmax(sq, 0)
  data.frame(gene = INTR.SAMP, omega = INTR.REL.CHECK$omega, omega_depth = ifelse(sv + sq > 0, sq / (sv + sq), NA_real_), row.names = NULL)
})

fig_pdf("extra/S_intrinsic_depth_check.pdf", 5, 5)
plot(OMEGA.DEPTH$omega, OMEGA.DEPTH$omega_depth, pch = 19, cex = 0.5, xlim = c(0, 1), ylim = c(0, 1), xlab = expression(omega * ", all hybrid cells"),
     ylab = expression(omega * ", within depth quintiles"))
abline(0, 1, col = COLOR.ACCENT, lty = 2)
dev.off()
cat("omega within depth quintiles minus omega on all hybrid cells:\n"); print(summary(OMEGA.DEPTH$omega_depth - OMEGA.DEPTH$omega))

## 5.3 Per-gene fractions
# omega of every gene whose attenuation reaches INTR.REL.FLOOR (GENES.NOISE). omega is 0 when no intrinsic variance is measurable and 1 when the alleles
# share none; it is NA for genes without positive allele means or with neither variance. NOISE.DECOMP holds the genes of GENES.NOISE with a defined omega,
# with sigma2_v, sigma2_q and the attenuation, and is what the class summaries and the GO sets of Section 8.7 read. INTR.FRAC is omega aligned to
# BURST.CONTRASTS (NA outside GENES.NOISE), the vector Figure 8 draws.
INTR.REL.FLOOR <- 0.10
ATTN.FULL <- sqrt(RHO.HYB.SC[GENES] * RHO.HYB.SE[GENES])
GENES.NOISE <- GENES[(ATTN.FULL >= INTR.REL.FLOOR) %in% TRUE]

NOISE.DECOMP <- local({
  pc <- PLOIDY.COMP[match(GENES.NOISE, rownames(PLOIDY.COMP)), ]
  d  <- data.frame(gene = GENES.NOISE, sigma2_v = pc$sigma2_v, sigma2_q = pc$sigma2_q, omega = pc$omega, attn = unname(ATTN.FULL[GENES.NOISE]), row.names = NULL)
  d[is.finite(d$omega), ]
})
INTR.FRAC <- setNames(NOISE.DECOMP$omega[match(BURST.CONTRASTS$gene, NOISE.DECOMP$gene)], BURST.CONTRASTS$gene)
cat(sprintf("Intrinsic fraction omega: %d genes above the reliability floor, %d with a defined omega\n", length(GENES.NOISE), nrow(NOISE.DECOMP)))
cat("omega across genes:\n"); print(summary(NOISE.DECOMP$omega))

## 5.4 Regulatory and inheritance class summaries
# Count, mean and variance of omega within each regulatory and inheritance class (every split, REG.CLASS and DOM.CLASS, with Ambiguous as its own class) of
# each classified quantity (CLASS.VEC: mean, disp, bsize, kbal, mdisp). NOISE.IDX places the genes of NOISE.DECOMP in BURST.CONTRASTS.
NOISE.IDX <- match(NOISE.DECOMP$gene, BURST.CONTRASTS$gene)
INTR.BY.CLASS <- class_stats(class_mean_var, NOISE.DECOMP$omega, CLASS.VEC, NOISE.IDX)
cat("Intrinsic fraction omega by class:\n"); print(INTR.BY.CLASS)

# One-way ANOVA per classification, testing whether the class means of omega differ beyond sampling noise; Tukey pairwise comparisons follow wherever the
# omnibus test clears its level (class_anova()).
ANOVA.BY.CLASS <- class_stats(class_anova, NOISE.DECOMP$omega, CLASS.VEC, NOISE.IDX)
cat("Intrinsic fraction ANOVA by class (F, p, eta-squared):\n")
print(t(sapply(ANOVA.BY.CLASS, function(a) c(F = a$f, df1 = a$df1, df2 = a$df2, p = a$p, eta_sq = a$eta_sq))))
cat("Tukey pairwise comparisons:\n"); print(lapply(ANOVA.BY.CLASS, `[[`, "tukey"))

## Figure 8: the intrinsic fraction omega per gene (Methods Appendix D, PLOIDY.COMP) for the genes above the reliability floor (GENES.NOISE),
## from INTR.FRAC. The histogram carries the regulatory-class medians of the mean (triangles above) and the inheritance-class medians (inverted triangles below).
fig_pdf("main/08_intrinsic_fraction.pdf", 7, 5)
par(mar = c(5, 4.5, 2, 1))
local({
  ok <- is.finite(INTR.FRAC) & INTR.FRAC >= 0 & INTR.FRAC <= 1
  f  <- INTR.FRAC[ok]; rc <- REG.VEC$mean[ok]; dc <- DOM.VEC$mean[ok]
  h  <- hist(f, breaks = seq(0, 1, length.out = 31), plot = FALSE)
  top <- max(h$counts)
  plot(h, col = COLOR.GREY[["light"]], border = "white", xlim = c(0, 1), ylim = c(-top * 0.06, top * 1.20), xlab = "intrinsic / (intrinsic + extrinsic)", ylab = "# of genes", main = "")
  med_reg <- vapply(REG.CLASS, function(k) median(f[rc == k], na.rm = TRUE), numeric(1))   # median fraction within each class
  med_inh <- vapply(DOM.CLASS, function(k) median(f[dc == k], na.rm = TRUE), numeric(1))
  yR <- top * 1.10; yD <- -top * 0.04
  for (i in seq_along(med_reg))
    if (is.finite(med_reg[i])) segments(med_reg[i], 0, med_reg[i], yR, col = COLOR.LIST.1[i], lty = 3, lwd = 0.7)
  points(med_reg, rep(yR, length(med_reg)), pch = 17, col = COLOR.LIST.1, cex = 1.1, xpd = NA)
  points(med_inh, rep(yD, length(med_inh)), pch = 25, col = COLOR.LIST.2, bg = COLOR.LIST.2, cex = 1.1, xpd = NA)
  legend("topleft", legend = c(REG.CLASS, NA, DOM.CLASS), col = c(COLOR.LIST.1, NA, COLOR.LIST.2), pch = c(rep(17, length(REG.CLASS)), NA, rep(25, length(DOM.CLASS))),
         pt.bg = c(rep(NA, length(REG.CLASS)), NA, COLOR.LIST.2), bty = "n", cex = 0.72)
})
dev.off()

## 5.5 Burst kinetics relationship
# Whether genes with a larger species difference in dispersion, burst size or kinetic balance (|total contrast|) also carry a different intrinsic fraction:
# Spearman correlations of |total| with omega over NOISE.DECOMP.
INTR.COR <- local({
  rows <- list()
  for (q in c("disp", "bsize", "kbal")) {
    r <- cor.test(abs(BURST.CONTRASTS[[paste0(q, "_total_est")]][NOISE.IDX]), NOISE.DECOMP$omega, method = "spearman", exact = FALSE)
    rows[[length(rows) + 1]] <- data.frame(quantity = q, rho = unname(r$estimate), p = r$p.value, row.names = NULL)
  }
  do.call(rbind, rows)
})
cat("Spearman correlation of |total contrast| with the intrinsic fraction omega:\n"); print(INTR.COR, digits = 3, row.names = FALSE)

# Checkpoint: the intrinsic fractions and gene set that Section 8 reads (NOISE.DECOMP), the checks of omega and the Section 5 tables.
save(NOISE.DECOMP, INTR.FRAC, GENES.NOISE, INTR.REL.CHECK, OMEGA.DEPTH, INTR.BY.CLASS, ANOVA.BY.CLASS, INTR.COR,
     file = ckpt_path(5))

console_start(6)
set.seed(SEED.SECTION + 6)
##############################################################################
## 6. PROMOTER ARCHITECTURE                                                 ##
##############################################################################
# Three sequence-based features: a position frequency matrix (Bucher
# 1990) score for the TATA box, the longest poly(dA:dT) tract, and
# predicted nucleosome occupancy from NuPoP (Xi et al. 2010), each read in
# the same window, 50 to 200 bp upstream of the ATG (PROM.WINDOW)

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
## Reads nupop_inputs.rda (saved below), writes nupop_output.rda (NUPOP.OCC.SC, NUPOP.OCC.SE, NUPOP.KEY). NUPOP.KEY fingerprints the inputs (each species'
## promoter coordinates and chromosome lengths); the job echoes it and check_cluster_key() confirms the output was built from these inputs.
NUPOP.KEY <- list(coords_sc = NUPOP.INPUTS.SC$coords, coords_se = NUPOP.INPUTS.SE$coords, chrom_sc = nchar(NUPOP.INPUTS.SC$chroms),
                  chrom_se = nchar(NUPOP.INPUTS.SE$chroms))
save(NUPOP.INPUTS.SC, NUPOP.INPUTS.SE, NUPOP.KEY, file = file.path(INPUT.DIR, "nupop_inputs.rda"))
local({
  env <- new.env()
  load_cluster_output(file.path(OUTPUT.DIR, "nupop_output.rda"), "nupop_occupancy.R", envir = env)   # NUPOP.OCC.SC, NUPOP.OCC.SE, NUPOP.KEY
  check_cluster_key(env$NUPOP.KEY, NUPOP.KEY, "nupop_output.rda", "nupop_occupancy.R")
  invisible(list2env(mget(c("NUPOP.OCC.SC", "NUPOP.OCC.SE"), envir = env), envir = globalenv()))
})
## ---- end cluster round trip ----
OCC.SC <- score_promoters_nupop(PROM.SC, NUPOP.OCC.SC)
OCC.SE <- score_promoters_nupop(PROM.SE, NUPOP.OCC.SE)
cat("Promoter regions NuPoP left unscored, Sc and Se:\n"); print(attr(OCC.SC, "failed_regions")); print(attr(OCC.SE, "failed_regions"))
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
  cbind(species = "Sc", parameter = "disp", architecture_noise_check(SPLIT.FITS$HYC.SC.N, TATA.SC,      "TATA score")),
  cbind(species = "Sc", parameter = "disp", architecture_noise_check(SPLIT.FITS$HYC.SC.N, POLYAT.SC,    "poly(dA:dT) length")),
  cbind(species = "Sc", parameter = "disp", architecture_noise_check(SPLIT.FITS$HYC.SC.N, OCC.SC.SCORE, "nucleosome occupancy (NuPoP)")),
  cbind(species = "Se", parameter = "disp", architecture_noise_check(SPLIT.FITS$HYC.SE.N, TATA.SE,      "TATA score")),
  cbind(species = "Se", parameter = "disp", architecture_noise_check(SPLIT.FITS$HYC.SE.N, POLYAT.SE,    "poly(dA:dT) length")),
  cbind(species = "Se", parameter = "disp", architecture_noise_check(SPLIT.FITS$HYC.SE.N, OCC.SE.SCORE, "nucleosome occupancy (NuPoP)")))
## The sign of each coefficient that published experiments predict (architecture_noise_check()), beside the estimate
NOISE.VALIDATE$predicted_sign <- c("TATA score" = 1, "poly(dA:dT) length" = -1, "nucleosome occupancy (NuPoP)" = 1)[NOISE.VALIDATE$feature]
print(NOISE.VALIDATE)

## 6.3 Between-species divergence in architecture

# Per-gene promoter divergence (Se minus Sc) in each feature and in the position of its best match (bp upstream of the ATG), merged on gene identity (genes in
# both score tables, aligned to BURST.CONTRASTS). A large score or length shift with a small position shift points to a substitution at about the same site; a
# large position shift with a small score shift to an indel moving a similar element, or a jump to a different site. Each feature also gets a
# noise-oriented shift (<feature>_noise_delta), positive when the Se promoter carries the value that published experiments tie to higher noise at a
# given mean: a higher TATA score (larger bursts; Hornung et al. 2012, https://doi.org/10.1101/gr.139378.112), a shorter poly(dA:dT) tract
# (nucleosome-disfavoring sequences lower noise through more frequent bursts; Dadiani et al. 2013, https://doi.org/10.1101/gr.149096.112; Sharon et al.
# 2014, https://doi.org/10.1101/gr.168773.113) and a higher nucleosome occupancy (larger bursts in promoters lacking a nucleosome-free region; Hornung
# et al. 2012). The direction tests, concordance bins and candidate tables (6.4, 6.5) read these shifts.
ARCH <- local({
  m <- merge(SCORE.SC, SCORE.SE, by = "gene", suffixes = c("_sc", "_se"))
  m$tata_delta        <- m$tata_score_se - m$tata_score_sc
  m$tata_pos_delta    <- m$tata_pos_se   - m$tata_pos_sc
  m$polyat_delta      <- m$polyat_len_se - m$polyat_len_sc
  m$polyat_pos_delta  <- m$polyat_pos_se - m$polyat_pos_sc
  m$occ_delta         <- m$occ_score_se  - m$occ_score_sc
  m$tata_noise_delta   <- m$tata_delta
  m$polyat_noise_delta <- -m$polyat_delta
  m$occ_noise_delta    <- m$occ_delta
  m
})
ARCH <- ARCH[match(BURST.CONTRASTS$gene, ARCH$gene), ]

## 6.4 Directional concordance: does the promoter shift point the right way? (dispersion primary, burst size secondary)
# Tests whether the allele whose promoter carries the feature value predicted to raise noise (a higher TATA score, a shorter
# poly(dA:dT) tract, a higher occupancy; Section 6.3) is the noisier one, across all three features (promoter_direction_test()).
# Dispersion is the primary, prespecified test: sign(noise delta) = -sign(disp_cis_est), since disp_cis_est = log2 DISP_Sc - log2 DISP_Se
# is negative when the Se allele is noisier. Burst size is the secondary test,
# sign(noise delta) = -sign(bsize_cis_est), from log BSIZE = log MU + log DISP: a feature
# raising DISP at fixed mean moves BSIZE the same way. The bsize test follows from the
# disp prediction and is read with the mean contrast in mind. Frequency-size balance (kbal) has no independent
# prediction and is not tested (.PROMOTER_PREDICTED_SIGN).
PROM.DIRECTION.TEST.DISP <- promoter_direction_test(BURST.CONTRASTS, ARCH, REG.VEC$disp, quantity = "disp")
PROM.DIRECTION.TEST.BSIZE <- promoter_direction_test(BURST.CONTRASTS, ARCH, REG.VEC$bsize, quantity = "bsize")
print(PROM.DIRECTION.TEST.DISP)
print(PROM.DIRECTION.TEST.BSIZE)

# Does concordance rise toward the largest promoter shifts? Bins the same gene set by |delta| magnitude and checks whether concordance rises from the smallest
# bin toward the largest, for dispersion (primary) and burst size (predicted sign flipped). CONCORD.BINS holds one table per feature and quantity.
PROM.FEATURES <- c(tata = "tata_noise_delta", polyat = "polyat_noise_delta", occ = "occ_noise_delta")
PROM.FEATURE.LABELS <- c(tata = "TATA score", polyat = "poly(dA:dT) length", occ = "nucleosome occupancy (NuPoP)")
CONCORD.BINS <- list()
for (q in c("disp", "bsize")) for (f in names(PROM.FEATURES))
  CONCORD.BINS[[paste(f, q, sep = "_")]] <- concordance_by_magnitude(ARCH[[PROM.FEATURES[[f]]]], BURST.CONTRASTS[[paste0(q, "_cis_est")]], REG.VEC[[q]], quantity = q)
fig_pdf("extra/S_promoter_concordance_by_magnitude.pdf", 13, 9)
par(mfrow = c(2, 3))
local(for (q in c("disp", "bsize")) for (f in names(PROM.FEATURES)) {
  qlab <- c(disp = "dispersion", bsize = "burst size (predicted sign flipped)")[[q]]
  cat(sprintf("\n-- %s: concordance by magnitude, %s --\n", PROM.FEATURE.LABELS[[f]], qlab)); print(CONCORD.BINS[[paste(f, q, sep = "_")]])
  plot_concordance_by_magnitude(CONCORD.BINS[[paste(f, q, sep = "_")]], main = sprintf("%s (%s)", PROM.FEATURE.LABELS[[f]], qlab))
})
dev.off()

## 6.5 Candidate genes (dispersion, burst size)
# Intersects a significant cis component of divergence (the Cis, Cis + trans
# and Opposing groups, .CIS_CLASSES) with a large shift in a promoter feature,
# ranked by |<quantity>_cis_est|. The concordant column follows the predicted sign of each quantity
# (dispersion and burst size: both opposite in sign to the cis estimate).
PROM.NOISE.CANDIDATES.DISP <- promoter_noise_candidates(BURST.CONTRASTS, PR, ARCH, REG.VEC$disp, quantity = "disp")
PROM.NOISE.CANDIDATES.BSIZE <- promoter_noise_candidates(BURST.CONTRASTS, PR, ARCH, REG.VEC$bsize, quantity = "bsize")
for (f in names(PROM.FEATURES)) {
  write.csv(PROM.NOISE.CANDIDATES.DISP[[f]],  file.path(TABLE.DIR, sprintf("%s_disp_candidates.csv", f)),  row.names = FALSE)
  write.csv(PROM.NOISE.CANDIDATES.BSIZE[[f]], file.path(TABLE.DIR, sprintf("%s_bsize_candidates.csv", f)), row.names = FALSE)
}

# Checkpoint
save(SCORE.SC, SCORE.SE, ARCH, NOISE.VALIDATE,
     PROM.DIRECTION.TEST.DISP, PROM.DIRECTION.TEST.BSIZE,
     CONCORD.BINS,
     PROM.NOISE.CANDIDATES.DISP, PROM.NOISE.CANDIDATES.BSIZE,
     file = ckpt_path(6))

console_start(7)
set.seed(SEED.SECTION + 7)
##############################################################################
## 7. BROAD CELLULAR DIFFERENCES IN EXPRESSION AND REGULATION               ##
##############################################################################
## 7.1 Build Seurat objects
# Combines the parental and hybrid count matrices into merged matrices for joint clustering (PARENT, HYBRID, MERGE), with a per-sample prefix on cell names so
# no two samples share a column name once combined. GROUP.ID gives the columns of MERGE that hold each sample's cells (parents first, then the hybrid's Sc and
# Se allele views). The seven datasets (single samples, then the combined sets) share one pipeline below; YSC, HVG, PCS, RES.SWEEP and BOOT hold their Seurat
# object, variable-feature elbow, retained PCs, resolution sweep and bootstrap-validated clustering, each as a list named by dataset.
# A hybrid cell enters HYBRID and MERGE twice, as its Sc allele view (HYBSC_<barcode>) and its Se allele view (HYBSE_<barcode>). Both views are clustered as
# columns, so each allele's expression places it, but the two views are one cell: cluster sizes, cell counts and the n of every test count whole cells, and
# the stability bootstrap resamples whole cells. CELL.ID names the cell of every column of MERGE (HYB_<barcode> for both views of a hybrid cell, the column
# name for a parental cell, which enters once), DS.CELL.ID the cell of every column of each dataset (each single dataset holds each cell once), and HYB.PAIR
# the MERGE columns of the two views of each hybrid cell, paired by barcode.
DS.NAMES   <- c("MIX.SC", "MIX.SE", "HYB.SC", "HYB.SE", "PARENT", "HYBRID", "MERGE")
DS.LABELS  <- c(MIX.SC = "Sc parent", MIX.SE = "Se parent", HYB.SC = "Hybrid, Sc allele", HYB.SE = "Hybrid, Se allele",
                PARENT = "Both parents combined", HYBRID = "Hybrid combined", MERGE = "All four merged")
PARENT <- cbind(`colnames<-`(MIX.SC, paste0("MIXSC_", colnames(MIX.SC))), `colnames<-`(MIX.SE, paste0("MIXSE_", colnames(MIX.SE))))
HYBRID <- cbind(`colnames<-`(HYB.SC, paste0("HYBSC_", colnames(HYB.SC))), `colnames<-`(HYB.SE, paste0("HYBSE_", colnames(HYB.SE))))
MERGE  <- cbind(PARENT, HYBRID)
GROUP.ID <- split(seq_len(ncol(MERGE)), factor(rep(c("SC.PAR", "SE.PAR", "SC.HYB", "SE.HYB"), c(ncol(MIX.SC), ncol(MIX.SE), ncol(HYB.SC), ncol(HYB.SE))),
                                              levels = c("SC.PAR", "SE.PAR", "SC.HYB", "SE.HYB")))
CELL.ID <- setNames(sub("^HYBS[CE]_", "HYB_", colnames(MERGE)), colnames(MERGE))
DS.CELL.ID <- lapply(setNames(DS.NAMES, DS.NAMES), function(d) if (d %in% c("PARENT", "HYBRID", "MERGE")) unname(CELL.ID[colnames(get(d))]) else colnames(get(d)))
HYB.PAIR <- data.frame(cell = unname(CELL.ID[GROUP.ID$SC.HYB]), sc = GROUP.ID$SC.HYB, se = GROUP.ID$SE.HYB[match(CELL.ID[GROUP.ID$SC.HYB], CELL.ID[GROUP.ID$SE.HYB])])
stopifnot("every hybrid cell has both allele views" = identical(sort(colnames(HYB.SC)), sort(colnames(HYB.SE))) && !anyNA(HYB.PAIR$se),
          "HYBRID and MERGE hold each hybrid cell twice and each parental cell once" =
            length(unique(DS.CELL.ID$HYBRID)) == ncol(HYB.SC) && length(unique(DS.CELL.ID$MERGE)) == ncol(MIX.SC) + ncol(MIX.SE) + ncol(HYB.SC))
# Each count matrix becomes a Seurat object from a sparse matrix with dash-delimited feature names (to_seurat_counts()).
YSC <- lapply(setNames(DS.NAMES, DS.NAMES), function(d) CreateSeuratObject(counts = to_seurat_counts(get(d))))

## 7.2 Normalize, select features, and reduce dimensionality
# Log-normalize each dataset, select variable features by a
# data-driven elbow on the ranked standardized-variance curve, scale,
# and run PCA. MIN.CLUSTER.CELLS is the minimum number of cells any
# cluster may contain in the resolution sweep and in the cluster sizes of 7.4,
# counted as whole cells (cluster_cell_counts()): the two allele views of a hybrid cell
# in one cluster are one cell.
MIN.CLUSTER.CELLS <- 50

PREP <- lapply(setNames(DS.NAMES, DS.NAMES), function(d) prepare_dataset(YSC[[d]], d, rownames(YSC$MERGE), FIGURE.DIR))
YSC <- lapply(PREP, `[[`, "obj")
HVG <- lapply(PREP, `[[`, "hvg")

# Number of PCs to retain per dataset (elbow_pcs()): the elbow of the ranked share of the summed PC standard deviations. The plot marks the share at the
# chosen elbow.
ELBOW.INPUTS <- lapply(YSC, elbow_pcs)
PCS <- sapply(ELBOW.INPUTS, `[[`, "pcs")

fig_pdf("extra/S_pca_elbow.pdf", 6, 5)
local(for (nm in names(ELBOW.INPUTS)) {
  e <- ELBOW.INPUTS[[nm]]
  plot_df <- data.frame(pct = e$pct, cumu = e$cumu, rank = seq_along(e$pct))
  print(ggplot(plot_df, aes(cumu, pct, label = rank, color = rank > e$pcs)) +
    geom_text() +
    scale_color_manual(values = c("TRUE" = COLOR.GREY[["mid"]], "FALSE" = COLOR.ACCENT), name = "beyond chosen PCs") +
    geom_hline(yintercept = e$pct[e$pcs], linetype = 2, color = COLOR.GREY[["mid"]]) +
    ggtitle(nm) +
    theme_bw())
})
dev.off()

## 7.3 Cluster each dataset
# Clusters cells in PCA space restricted to the retained dimensions, at
# the coarsest resolution within tolerance of the observed maximum
# silhouette (sweep_cluster_resolution()), checks bootstrap stability
# against the sweep's highest-silhouette plateau
# (cluster_stability.R on the cluster), and keeps whichever candidate
# has the higher bootstrap mean ARI as the final clustering. The size floor
# counts the whole cells of each cluster (DS.CELL.ID); the silhouette and the
# ARI score the partition of the clustered columns, both allele views included.
RES.SWEEP <- lapply(setNames(DS.NAMES, DS.NAMES), cluster_dataset, ysc = YSC, pcs = PCS, labels = DS.LABELS,
                    min_cells = MIN.CLUSTER.CELLS, figure_dir = FIGURE.DIR, cell_ids = DS.CELL.ID)
YSC <- lapply(RES.SWEEP, `[[`, "obj")

## ---- Cluster execution of the stability bootstrap (Section 7.3) ----
## Stability bootstrap on the cluster. A stable partition survives resampling of the cells. CSTAB.INPUTS packages everything cluster_stability.R needs: per
## dataset the candidate resolutions (chosen, plus the coarsest point of the highest-silhouette plateau), the reference partition at each candidate (computed
## here on the fitted neighbor graph, so the local and cluster sides share one labelling), sparse counts, and the pre-drawn resample matrix; key fingerprints
## the inputs so the returning output can be matched to them. Each replicate resamples cells with replacement from the raw count matrix (a fitted Seurat
## object cannot represent a cell drawn twice), builds a fresh Seurat object with uniquified barcodes, and reruns Normalize / FindVariableFeatures / Scale /
## PCA / Neighbors / Clusters at the same nfeatures, dims, resolution and metric as the original fit, so the comparison isolates sampling variation. The
## resampled clustering is compared with the original labels of the same resampled cells (in draw order) by adjusted Rand index: a high mean ARI means the
## partition is reproducible rather than a boundary Louvain draws through continuous variation; a low or widely spread ARI marks the practical resolution limit
## for the dataset's cell count. The resampling unit is the cell (DS.CELL.ID): a drawn hybrid cell brings both of its allele views in HYBRID and MERGE, so
## the two views, which share the cell's state and its library, never enter a replicate apart, and each parental cell is drawn once as
## before. Every resample is drawn up front, one matrix of cell draws per dataset, from one seeded stream (boot_resample_matrix()), before any Seurat call,
## so each replicate is an independent resample, and the same matrix serves every candidate resolution of a dataset, so the comparison is paired; the job
## expands each drawn cell to its columns (stability_dataset_inputs()$cell_cols) without drawing.
## cluster_stability.R picks each dataset's final resolution by bootstrap mean ARI and runs the Section 7.4 marker enrichment on the four single datasets at
## that resolution, with the offline KEGG snapshot of Section 4.8 (KEGG.DATA).
N.CLUSTER.BOOT <- 500; SEED.CLUSTER.BOOT <- 1
CSTAB.INPUTS <- local({
  counts <- setNames(mget(DS.NAMES, inherits = TRUE), DS.NAMES)   # the count matrices live in the global environment, outside this local()
  nfeatures <- sapply(HVG, `[[`, "n_features")
  metric <- "manhattan"
  ds <- names(RES.SWEEP)
  tasks <- do.call(rbind, lapply(ds, stability_task_rows, sweeps = RES.SWEEP))
  tasks$task <- sprintf("%s@%.2f", tasks$dataset, tasks$res)
  ref <- setNames(lapply(seq_len(nrow(tasks)), function(k) Idents(FindClusters(RES.SWEEP[[tasks$dataset[k]]]$obj, resolution = tasks$res[k], verbose = FALSE))), tasks$task)
  data <- setNames(lapply(ds, stability_dataset_inputs, counts = counts, cell_ids = DS.CELL.ID, dims_n = PCS, metric = metric, nfeatures = nfeatures, sweeps = RES.SWEEP), ds)
  idx <- setNames(lapply(ds, boot_resample_matrix, B = N.CLUSTER.BOOT, cell_ids = DS.CELL.ID, seed = SEED.CLUSTER.BOOT), ds)
  key <- list(tasks = tasks, cells = lapply(counts, colnames), cell_id = DS.CELL.ID[ds], B = N.CLUSTER.BOOT, seed = SEED.CLUSTER.BOOT)
  list(tasks = tasks, ref = ref, data = data, idx = idx, key = key)
})
MARKER.DS <- c("MIX.SC", "MIX.SE", "HYB.SC", "HYB.SE")
CSTAB.MARKER.OBJS <- lapply(YSC[MARKER.DS], diet_for_markers)

## ---- Cluster round trip: Rscript cluster_stability.R ----
## Reads cluster_stability_inputs.rda (saved below), writes cluster_stability_output.rda (CSTAB.ARI, CSTAB.MARKERS, CSTAB.KEY)
save(CSTAB.INPUTS, CSTAB.MARKER.OBJS, DS.LABELS, KEGG.DATA, file = file.path(INPUT.DIR, "cluster_stability_inputs.rda"))
load_cluster_output(file.path(OUTPUT.DIR, "cluster_stability_output.rda"), "cluster_stability.R")   # CSTAB.ARI, CSTAB.MARKERS, CSTAB.KEY
check_cluster_key(CSTAB.KEY, CSTAB.INPUTS$key, "cluster_stability_output.rda", "cluster_stability.R")
## ---- end cluster round trip ----
# Per dataset, the bootstrap comparison table (assemble_cluster_stability()) and, when the bootstrap-validated final resolution differs from the one the
# sweep chose, a note naming the switch and the bootstrap mean ARI at each, so the switch is traceable in the log.
BOOT <- list()
for (d in DS.NAMES) {
  BOOT[[d]] <- assemble_cluster_stability(CSTAB.INPUTS, CSTAB.ARI, d, RES.SWEEP[[d]]$obj)
  YSC[[d]] <- BOOT[[d]]$final_obj
  local({
    boot <- BOOT[[d]]; label <- DS.LABELS[[d]]
    cat(sprintf("%s: bootstrap comparison across candidate resolutions\n", label)); print(boot$table)
    chosen_row <- boot$table[boot$table$role == "chosen", ]
    if (boot$final_res != chosen_row$res) {
      final_ari <- boot$table$boot_mean_ari[boot$table$res == boot$final_res]
      cat(sprintf("%s: switching to resolution %.2f (bootstrap mean ARI %.3f vs %.3f at the originally chosen %.2f)\n",
                  label, boot$final_res, final_ari, chosen_row$boot_mean_ari, chosen_row$res))
    }
  })
}

## Robustness check on the annoy.metric choice. Clusters the same retained PCs under each of two metrics at the same resolution and records both partitions
## plus the adjusted Rand index between them. A high ARI means the metric does not change which cells group together and either is defensible; a low ARI
## makes the metric a decision to state and justify in Methods.
METRIC.CHECK.MIX.SC <- local({
  metrics <- c("manhattan", "euclidean")
  cl <- setNames(lapply(metrics, metric_clusters, dims = 1:PCS[["MIX.SC"]], obj = YSC$MIX.SC, resolution = BOOT$MIX.SC$final_res), metrics)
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
# Cluster membership of every cell in the clustering of the merged dataset (MERGE), so the parental and hybrid clusters share one set of labels; the marker
# enrichment (what distinguishes each cluster from the rest of its own dataset, by marker gene GO/KEGG enrichment) uses each dataset's own final clustering.
# The consistency checks compare the clusters of the hybrid allele views with those of their parents, and of the two allele views with each other.
YSC.IDENTS <- as.integer(as.character(Idents(YSC$MERGE)))
stopifnot(identical(Cells(YSC$MERGE), colnames(MERGE)))

## Cluster ids holding at least MIN.CLUSTER.CELLS cells of each sample, counted as whole cells (cluster_cell_counts()); each sample's columns hold each of
## its cells once, the hybrid's Sc and Se views each holding every hybrid cell
BIG.CLUSTERS <- lapply(GROUP.ID, function(id) { tab <- cluster_cell_counts(YSC.IDENTS[id], CELL.ID[id]); as.integer(names(tab)[tab >= MIN.CLUSTER.CELLS]) })
cat(sprintf("Clusters with at least %d cells, by dataset:\n", MIN.CLUSTER.CELLS))
cat("Sc parent:", BIG.CLUSTERS$SC.PAR, "\nSe parent:", BIG.CLUSTERS$SE.PAR, "\nHybrid Sc allele:", BIG.CLUSTERS$SC.HYB, "\nHybrid Se allele:", BIG.CLUSTERS$SE.HYB, "\n")

plot_cluster_marker_enrichment(CSTAB.MARKERS$MIX.SC, "Sc parent", file.path(FIGURE.DIR, "extra/S_mix_sc_cluster_marker_enrichment.pdf"))
plot_cluster_marker_enrichment(CSTAB.MARKERS$MIX.SE, "Se parent", file.path(FIGURE.DIR, "extra/S_mix_se_cluster_marker_enrichment.pdf"))
plot_cluster_marker_enrichment(CSTAB.MARKERS$HYB.SC, "Hybrid, Sc allele", file.path(FIGURE.DIR, "extra/S_hyb_sc_cluster_marker_enrichment.pdf"))
plot_cluster_marker_enrichment(CSTAB.MARKERS$HYB.SE, "Hybrid, Se allele", file.path(FIGURE.DIR, "extra/S_hyb_se_cluster_marker_enrichment.pdf"))

# Pseudobulk correlation of each hybrid-allele cluster against each corresponding parent cluster, one genome at a time. The parents were grown in one culture
# and the hybrid in another, so a hybrid cluster that matches no parental cluster can reflect the culture as well as the genotype (Methods Appendix E).
cat("Hybrid against parental clusters: the two come from different cultures, so their differences include the culture.\n")
local(for (sp in c("Sc", "Se")) {
  par_mat <- if (sp == "Sc") MIX.SC else MIX.SE; hyb_mat <- if (sp == "Sc") HYB.SC else HYB.SE
  par_id <- GROUP.ID[[paste0(toupper(sp), ".PAR")]]; hyb_id <- GROUP.ID[[paste0(toupper(sp), ".HYB")]]
  par_cl <- BIG.CLUSTERS[[paste0(toupper(sp), ".PAR")]]; hyb_cl <- BIG.CLUSTERS[[paste0(toupper(sp), ".HYB")]]
  fig_pdf(sprintf("extra/S_%s_hybrid_cluster_consistency_scatter.pdf", tolower(sp)), 4 * length(hyb_cl), 4 * length(par_cl))
  par(mfrow = c(length(par_cl), length(hyb_cl)))
  for (pc in par_cl) for (hc in hyb_cl) {
    x <- rowSums(par_mat[, YSC.IDENTS[par_id] == pc]); y <- rowSums(hyb_mat[, YSC.IDENTS[hyb_id] == hc])
    plot(x, y, pch = 19, cex = 0.8, xlab = paste(sp, "Cluster", pc), ylab = paste(sp, "Hyb Cluster", hc))
    cat(sprintf("%s cluster %d vs %s hybrid cluster %d: cor = %.3f\n", sp, pc, sp, hc, cor(x, y)))
  }
  dev.off()
})

# Pseudobulk correlation of each Sc-parent cluster against all of Se, identifying which Sc-parent cluster is the species comparison point.
fig_pdf("extra/S_sc_cluster_vs_se_scatter.pdf", 6, 4 * length(BIG.CLUSTERS$SC.PAR))
par(mfrow = c(length(BIG.CLUSTERS$SC.PAR), 1))
SC.PAR.VS.SE.COR <- local({
  out <- setNames(numeric(length(BIG.CLUSTERS$SC.PAR)), BIG.CLUSTERS$SC.PAR)
  for (pc in BIG.CLUSTERS$SC.PAR) {
    x <- rowSums(MIX.SC[, YSC.IDENTS[GROUP.ID$SC.PAR] == pc]); y <- rowSums(MIX.SE)
    plot(x, y, pch = 19, cex = 0.8, xlab = paste("Sc Cluster", pc), ylab = "Se")
    out[as.character(pc)] <- cor(x, y)
    cat(sprintf("Sc cluster %d vs Se (all): cor = %.3f\n", pc, out[as.character(pc)]))
  }
  out
})
dev.off()

# Consistent pairing between the Sc-allele and Se-allele hybrid clusters: for each Sc-hybrid cluster, the Se-hybrid cluster the same cells most often carry,
# kept as a pair only if that agreement runs both ways. The two views of each cell are paired by barcode (HYB.PAIR), so the crosstab counts each hybrid
# cell once.
HYB.CROSSTAB <- table(Sc = YSC.IDENTS[HYB.PAIR$sc], Se = YSC.IDENTS[HYB.PAIR$se])
CONSISTENT.PAIRS <- local({
  sc_best_se <- apply(HYB.CROSSTAB, 1, function(row) as.integer(names(which.max(row))))
  se_best_sc <- apply(HYB.CROSSTAB, 2, function(col) as.integer(names(which.max(col))))
  do.call(rbind, lapply(names(sc_best_se), consistent_pair_row, sc_best_se = sc_best_se, se_best_sc = se_best_sc))
})
N.CONSISTENT.PAIRS <- nrow(CONSISTENT.PAIRS)
cat(sprintf("%d mutually-consistent hybrid cluster pair(s) found. Sc-by-Se hybrid cluster crosstab:\n", N.CONSISTENT.PAIRS))
print(HYB.CROSSTAB)
print(CONSISTENT.PAIRS)

HYBRID.CONSISTENT.CLUSTER.CELLS <- HYB.PAIR$cell[mapply(function(sc, se) any(CONSISTENT.PAIRS$sc == sc & CONSISTENT.PAIRS$se == se), YSC.IDENTS[HYB.PAIR$sc], YSC.IDENTS[HYB.PAIR$se])]
cat(sprintf("%d / %d hybrid cells (%.1f%%) fall in a consistent cluster pair\n", length(HYBRID.CONSISTENT.CLUSTER.CELLS), nrow(HYB.PAIR),
            100 * length(HYBRID.CONSISTENT.CLUSTER.CELLS) / nrow(HYB.PAIR)))

## 7.5 Within/between-cluster noise partitioning
# Partitions each gene's variance into within- and between-cluster components using each parent's own final clustering (WB, one decomposition per parent),
# relates the within/between ratio to burst kinetics (log2 mu, log2 phi and log2 burst size mu phi of the parent's fit), compares the ratio between species,
# and relates it to the regulatory and inheritance classification. It then refits each gene's dispersion with the cluster means in the NB mean (CLUSTER.PHI).
WB <- list()
for (k in c("MIX.SC", "MIX.SE")) {
  lab <- DS.LABELS[[k]]
  WB[[k]] <- within_between_decomp(CONTRAST.MATS[[k]], CONTRAST.EXPOS[[k]], Idents(YSC[[k]])[colnames(CONTRAST.MATS[[k]])])
  cat(sprintf("%s: cells per cluster\n", lab)); print(WB[[k]]$cluster_n)
  local({
    fig_pdf(sprintf("extra/S_within_between_hist_%s.pdf", k), 6, 5)
    h <- plot_within_between_hist(WB[[k]], main = sprintf("%s: within/between-cluster variance ratio", lab))
    dev.off()
    cat(sprintf("%s: within/between ratio, n = %d genes (%d with within = 0), %.1f%% with within > between (ratio > 1)\n", lab, h$n, h$n_zero, 100 * h$frac_above_1))
    bf <- CONTRAST.FITS[[k]]
    burst <- list(mean = log2(bf$MU), dispersion = log2(bf$DISP), `burst size` = log2(bf$MU * bf$DISP))
    fig_pdf(sprintf("extra/S_within_between_vs_burst_%s.pdf", k), 15, 5)
    par(mfrow = c(1, 3), mar = c(5, 4.5, 2, 1))
    for (nm in names(burst)) {
      r <- plot_within_between_vs_quantity(WB[[k]], setNames(burst[[nm]], rownames(bf)), xlab = sprintf("log2(%s)", nm))
      cat(sprintf("%s: within/between vs %s, n = %d, Spearman rho = %.3f\n", lab, nm, r$n, r$rho))
    }
    dev.off()
  })
}

## Cross-species scatter of the within/between ratio (log10), one point per gene: MIX.SC and MIX.SE share the ortholog-matched gene set (GENES), so the
## genes pair by name. Spearman rho is taken on the ratios of every gene with a finite ratio in both datasets, zeros included, the rank-based convention of
## this section; genes with a zero ratio in either dataset cannot be placed on the log axes, so they count in n and rho but are not drawn.
fig_pdf("extra/S_within_between_cross_species.pdf", 6, 6)
WB.CROSS.SPECIES <- local({
  m  <- merge(WB$MIX.SC$table[, c("gene", "ratio_within_between")], WB$MIX.SE$table[, c("gene", "ratio_within_between")], by = "gene", suffixes = c("_a", "_b"))
  fin <- is.finite(m$ratio_within_between_a) & is.finite(m$ratio_within_between_b)
  rho <- suppressWarnings(cor(m$ratio_within_between_a[fin], m$ratio_within_between_b[fin], method = "spearman"))
  ok <- fin & m$ratio_within_between_a > 0 & m$ratio_within_between_b > 0
  x   <- log10(m$ratio_within_between_a[ok]); y <- log10(m$ratio_within_between_b[ok])
  plot(x, y, pch = 16, cex = 0.4, col = adjustcolor(COLOR.GREY[["dark"]], 0.38),
       xlab = "log10(within / between), Sc", ylab = "log10(within / between), Se", main = "Within/between ratio: Sc vs Se parent")
  abline(0, 1, lty = 3, col = COLOR.GREY[["mid"]])
  abline(lm(y ~ x), col = COLOR.ACCENT, lty = 2)
  list(n = sum(fin), rho = rho)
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
    tau <- setNames(abs(COND.CONTRASTS[[paste0("cslope_", k)]]), COND.CONTRASTS$gene)
    share <- setNames(1 / (1 + WB[[k]]$table$ratio_within_between), WB[[k]]$table$gene)
    g <- intersect(names(share)[is.finite(share)], names(tau)[is.finite(tau)])
    rows[[k]] <- data.frame(dataset = k, genes = length(g), spearman = suppressWarnings(cor(share[g], tau[g], method = "spearman")), row.names = NULL)
  }
  do.call(rbind, rows)
})
cat("Between-cluster share of variance against the gene's program dependence |tau|:\n"); print(WB.VS.PROGRAM, digits = 3, row.names = FALSE)

CLASS.LEVELS <- list(REG = REG.CLASS, DOM = DOM.CLASS)
CLASS.COLORS <- list(REG = COLOR.LIST.1, DOM = COLOR.LIST.2)
for (kind in c("REG", "DOM"))
  for (q in c("mean", "disp", "bsize"))
    report_within_between_by_class(WB$MIX.SC, WB$MIX.SE, CLASS.VEC[[kind]][[q]], BURST.CONTRASTS$gene,
      CLASS.LEVELS[[kind]], CLASS.COLORS[[kind]], "Sc parent", "Se parent",
      sprintf("%s class (%s)", c(REG = "regulatory", DOM = "inheritance")[[kind]], QUANTITY.LABEL[[q]]),
      file.path(FIGURE.DIR, sprintf("extra/S_within_between_by_%s_%s_class.pdf", tolower(kind), q)))

## Cell-state clusters in the NB mean. Each gene of the matched set is fitted in each group twice on the same cells with the pipeline's estimator: with one
## mean (phi, the fit every contrast uses) and with one mean per cluster of the group's final clustering and one shared dispersion phi_clust
## (cluster_phi_table(), fit_dispersion(cluster = ): ratio means within each cluster and the Cox-Reid adjustment for all the cluster means). If the expression factor is a cluster level c times a within-cluster factor, phi = (1 + Var c)(1 + phi_clust) - 1, and
## share = 1 - phi_clust / phi is the part of phi that the clusters' mean differences carry. It bounds the part of phi due to the discrete states the clusters
## resolve: clusters found on the same counts also absorb some of their noise, which raises the share, and state variation within a cluster stays in phi_clust.
## The groups are the four single datasets of Section 7, each holding each cell once, so every cluster counts whole cells (cluster_cell_counts()). A hybrid
## allele is fitted with its own allele view's clusters and, as a second labelling, with the clusters of the other allele view of the same cells, which are
## found without the allele's own counts. For a hybrid allele phi = sigma2_v + sigma2_q (Appendix D), and under that model the clusters of the other genome
## follow the allele only through the shared factor v, so the part of phi they carry lies within sigma2_v. CLUSTER.PHI holds every gene, group and labelling;
## CLUSTER.PHI.SUMMARY the quartiles of the share per group and labelling, with the genes whose phi_clust is 0 (the clusters carry all of phi);
## CLUSTER.PHI.BY.CLASS the quartiles within each group of the regulatory and inheritance classes of the dispersion (REG.GVEC, DOM.GVEC).
CLUSTER.PHI <- local({
  grp <- c(Pc = "MIX.SC", Pe = "MIX.SE", Hc = "HYB.SC", He = "HYB.SE"); other <- c(Hc = "HYB.SE", He = "HYB.SC")
  rows <- list()
  for (nm in names(grp)) for (src in c("own", if (nm %in% names(other)) "other allele")) {
    k <- grp[[nm]]; d <- if (src == "own") k else other[[nm]]; cells <- colnames(CONTRAST.MATS[[k]])
    lab <- as.character(Idents(YSC[[d]])[cells])
    stopifnot("every cell of the group carries a label of the final clustering" = !anyNA(lab))
    n_cl <- cluster_cell_counts(lab, cells)
    cat(sprintf("%s, clusters of %s: %d clusters, %d to %d cells\n", DS.LABELS[[k]], DS.LABELS[[d]], length(n_cl), min(n_cl), max(n_cl)))
    tab <- cluster_phi_table(CONTRAST.MATS[[k]], CONTRAST.EXPOS[[k]], lab)
    stopifnot("the one-mean fit repeats the Section 2 fit" = isTRUE(all.equal(tab$phi, CONTRAST.FITS[[k]][tab$gene, "DISP"], check.attributes = FALSE)))
    rows[[length(rows) + 1]] <- data.frame(group = nm, dataset = k, clusters_from = src, clustering = d, clusters = length(n_cl), min_cluster_cells = min(n_cl),
                                           tab, row.names = NULL)
  }
  do.call(rbind, rows)
})
CLUSTER.PHI.SUMMARY <- local({
  key <- paste(CLUSTER.PHI$group, CLUSTER.PHI$clusters_from); rows <- list()
  for (k in unique(key)) {
    x <- CLUSTER.PHI[key == k, ]; s <- x$share
    rows[[k]] <- data.frame(x[1, c("group", "dataset", "clusters_from", "clustering", "clusters", "min_cluster_cells")], genes = sum(is.finite(s)),
                            share_q25 = quantile(s, 0.25, na.rm = TRUE, names = FALSE), share_median = median(s, na.rm = TRUE),
                            share_q75 = quantile(s, 0.75, na.rm = TRUE, names = FALSE), phi_clust_zero = sum(x$phi_clust[is.finite(s)] == 0),
                            share_negative = sum(s < 0, na.rm = TRUE), median_phi = median(x$phi[is.finite(s)]), median_phi_clust = median(x$phi_clust[is.finite(s)]),
                            row.names = NULL)
  }
  do.call(rbind, rows)
})
CLUSTER.PHI.BY.CLASS <- local({
  key <- paste(CLUSTER.PHI$group, CLUSTER.PHI$clusters_from); rows <- list()
  for (sc in c("regulation", "inheritance")) {
    cls <- setNames((if (sc == "regulation") REG.GVEC else DOM.GVEC)[["disp"]], BURST.CONTRASTS$gene)
    lev <- if (sc == "regulation") REG.GROUP else DOM.GROUP
    for (k in unique(key)) {
      x <- CLUSTER.PHI[key == k, ]; cg <- unname(cls[x$gene])
      for (lv in c(lev, setdiff(sort(unique(cg[!is.na(cg)])), lev))) {
        s <- x$share[cg %in% lv]
        rows[[length(rows) + 1]] <- data.frame(group = x$group[1], clusters_from = x$clusters_from[1], scheme = sc, class = lv, genes = sum(is.finite(s)),
                                               share_q25 = quantile(s, 0.25, na.rm = TRUE, names = FALSE), share_median = median(s, na.rm = TRUE),
                                               share_q75 = quantile(s, 0.75, na.rm = TRUE, names = FALSE), row.names = NULL)
      }
    }
  }
  do.call(rbind, rows)
})
cat("Share of phi carried by the cluster means, 1 - phi_clust / phi, by group and clustering:\n"); print(CLUSTER.PHI.SUMMARY, digits = 3, row.names = FALSE)
cat("The same by dispersion class group:\n"); print(CLUSTER.PHI.BY.CLASS, digits = 3, row.names = FALSE)
write.csv(CLUSTER.PHI, file.path(TABLE.DIR, "cluster_phi_genes.csv"), row.names = FALSE)
write.csv(CLUSTER.PHI.SUMMARY, file.path(TABLE.DIR, "cluster_phi_summary.csv"), row.names = FALSE)
write.csv(CLUSTER.PHI.BY.CLASS, file.path(TABLE.DIR, "cluster_phi_by_class.csv"), row.names = FALSE)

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
# STATE.Z.CELLS: the module z of every cell in each dataset (the two allele views of a hybrid cell share its scores)
STATE.Z.CELLS <- list(MIX.SC = module_z_matrix(MIX.SC, EXPO.MIX.SC[colnames(MIX.SC)], STATE.MODULE.SETS),
                      MIX.SE = module_z_matrix(MIX.SE, EXPO.MIX.SE[colnames(MIX.SE)], STATE.MODULE.SETS),
                      HYB.SC = module_z_matrix(HYB.SC + HYB.SE, EXPO.HYB[colnames(HYB.SC)], STATE.MODULE.SETS))
STATE.Z.CELLS$HYB.SE <- STATE.Z.CELLS$HYB.SC
YSC[COV.DS] <- Map(add_state_scores, YSC[COV.DS], STATE.Z.CELLS[COV.DS], DS.LABELS[COV.DS], file.path(FIGURE.DIR, sprintf("extra/S_state_scores_%s.pdf", COV.DS)))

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
## contrasts is in STATE.FLAG.SUMMARY (Section 2.5). The hybrid's n is its whole cells, one row of STATE.Z.CELLS$HYB.SC each (both allele views of a cell
## carry the same scores, so HYB.SE adds no cells).
stopifnot(nrow(STATE.Z.CELLS$HYB.SC) == length(unique(DS.CELL.ID$HYBRID)))
STATE.PROGRAM.FREQ <- local({
  hi <- c(Pc = sum(STATE.Z.CELLS$MIX.SC[, "Program"] > STATE.PROGRAM.Z), Pe = sum(STATE.Z.CELLS$MIX.SE[, "Program"] > STATE.PROGRAM.Z), H = sum(STATE.Z.CELLS$HYB.SC[, "Program"] > STATE.PROGRAM.Z))
  n  <- c(Pc = nrow(STATE.Z.CELLS$MIX.SC), Pe = nrow(STATE.Z.CELLS$MIX.SE), H = nrow(STATE.Z.CELLS$HYB.SC))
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
local(for (lb in unique(COMP.BOUND.TRANS$label)) {
  x <- COMP.BOUND.TRANS[COMP.BOUND.TRANS$label == lb, ]
  barplot(setNames(x$bound_sd, x$axis), las = 2, col = COLOR.GREY[["mid"]], border = NA, ylab = "bound on expected noise shift (residual SD units)", main = lb)
})
dev.off()

# Checkpoint
save(CC.AXIS, MET.STATE, MET.SCORE, COV.DIAG, CC.SHARED.PARENT, CC.SHARED.GENOME, COMP.BOUND.PARENT, COMP.BOUND.TRANS,
     STATE.MODULE.SETS, STATE.Z.CELLS, STATE.CLUSTER.TABLE, STATE.PC.COR, STATE.PROGRAM.FREQ, PROGRAM.Z, WB.VS.PROGRAM,
     CLUSTER.PHI, CLUSTER.PHI.SUMMARY, CLUSTER.PHI.BY.CLASS,
     file = ckpt_path(7))

console_start(8)
set.seed(SEED.SECTION + 8)
##############################################################################
## 8. GO ENRICHMENT                                                         ##
##############################################################################
# Each set is tested against the genes eligible for the contrast or classification it comes from (GO.UNIVERSES, named as GO.SETS): the genes with a q-value
# for a total or component contrast, and the genes the regulatory scheme classified for a class set. Eligibility leans toward expressed, well-measured genes, so
# one common background would let that lean pass for enrichment. Every gene set is built at the class-call level CLASS.SIG (Section 2.3), so the GO classes
# are those of CLASS.TABLE. GO.QUANT names the quantities and the prefix of their sets.
GO.FDR <- 0.2   # Benjamini-Hochberg cutoff on each enrichment test's adjusted p-value (p.adjust); the Storey q-value is not used
GO.QUANT <- c(Mean = "mean", Disp = "disp", Bsize = "bsize", Kbal = "kbal")

## 8.1 Overall parental divergence: mean, dispersion, burst size
# Baseline sets per quantity: any gene with a significant parent-vs-parent difference, split by direction (<Quantity>_Total_Sc, <Quantity>_Total_Se). GSE.ORD
# holds each quantity's genes with a defined parental contrast ranked by that contrast, for the rank-based enrichment (8.6).
GO.TOTAL <- local({
  ord <- list(); sets <- list(); univ <- list()
  for (p in c("Mean", "Disp", "Bsize")) {
    lfc <- setNames(BURST.CONTRASTS[[paste0(GO.QUANT[[p]], "_total_est")]], BURST.CONTRASTS$gene)
    o   <- sort(lfc[is.finite(lfc)], decreasing = TRUE)
    sig <- setNames(PR[[paste0(GO.QUANT[[p]], "_total_q")]], BURST.CONTRASTS$gene)[names(o)] < CLASS.SIG
    ord[[toupper(p)]] <- o
    sets[[paste0(p, "_Total_Sc")]] <- names(o)[which(sig & o > 0)]
    sets[[paste0(p, "_Total_Se")]] <- names(o)[which(sig & o < 0)]
    univ[[paste0(p, "_Total_Sc")]] <- univ[[paste0(p, "_Total_Se")]] <- names(o)[!is.na(sig)]
  }
  list(ord = ord, sets = sets, univ = univ)
})
GSE.ORD <- GO.TOTAL$ord
GO.SETS <- GO.TOTAL$sets
GO.UNIVERSES <- GO.TOTAL$univ

## 8.2 Regulatory classes, each split by direction: mean, dispersion, burst size, frequency-size balance (the direction of a dispersion class is that of phi,
## the opposite of burst frequency alpha = 1 / phi)
# The classes are tested at the two levels they are built at: each group of the two primary tests (No difference, Cis, Trans, Cis + trans, Opposing) and,
# within it, each resolved sub-label, both by direction (the species whose allele or trans environment is higher; build_reg_go_sets()), for each quantity.
for (p in names(GO.QUANT)) {
  s <- build_reg_go_sets(BURST.CONTRASTS, PR, universe = BURST.CONTRASTS$gene, quantity = GO.QUANT[[p]], sig = CLASS.SIG)
  GO.SETS <- c(GO.SETS, setNames(s, paste0(p, "_", names(s))))
  GO.UNIVERSES <- c(GO.UNIVERSES, setNames(rep(list(attr(s, "universe")), length(s)), paste0(p, "_", names(s))))
}

## 8.3 Any-cis / any-trans, pooled across class: mean, dispersion, burst size, frequency-size balance
for (p in names(GO.QUANT)) {
  for (cmp in c("cis", "trans")) {
    s <- build_component_go_sets(BURST.CONTRASTS, PR, universe = BURST.CONTRASTS$gene, component = cmp, quantity = GO.QUANT[[p]], sig = CLASS.SIG)
    GO.SETS <- c(GO.SETS, setNames(s, paste0(p, "_", names(s))))
    GO.UNIVERSES <- c(GO.UNIVERSES, setNames(rep(list(attr(s, "universe")), length(s)), paste0(p, "_", names(s))))
  }
}
stopifnot(identical(names(GO.UNIVERSES), names(GO.SETS)))

## 8.4 Run enrichment for every set
# The intrinsic-fraction sets (Section 8.7): the genes of NOISE.DECOMP split at the quartiles of omega (Section 5), against all of them as the universe.
INTR.SETS <- frac_group_sets(NOISE.DECOMP$gene, NOISE.DECOMP$omega)
GO.INPUTS <- list(GO.SETS = GO.SETS, GO.UNIVERSE = GO.UNIVERSES,
                  INTR.SETS = INTR.SETS, INTR.UNIVERSE = NOISE.DECOMP$gene,
                  GSE.LISTS = GSE.ORD,
                  GO.FDR = GO.FDR, SEED.GO = 1)

## ---- Cluster round trip: Rscript go_enrich.R ----
## Reads go_enrich_inputs.rda (saved below, with the offline KEGG snapshot KEGG.DATA of Section 4.8), writes go_enrich_output.rda
## (GO.ENRICH, INTR.GO, GO.GSE, GO.KEY)
save(GO.INPUTS, KEGG.DATA, file = file.path(INPUT.DIR, "go_enrich_inputs.rda"))

load_cluster_output(file.path(OUTPUT.DIR, "go_enrich_output.rda"), "go_enrich.R")   # GO.ENRICH, INTR.GO, GO.GSE, GO.KEY
check_cluster_key(GO.KEY, GO.INPUTS, "go_enrich_output.rda", "go_enrich.R")
## ---- end cluster round trip ----
cat(sprintf("GO/KEGG enrichment loaded for %d gene sets, each against its own eligible genes (%d to %d genes)\n", length(GO.ENRICH),
            min(lengths(GO.UNIVERSES)), max(lengths(GO.UNIVERSES))))

## 8.5 Summary table: significant terms per set, per ontology
## One row per set: the gene set size, the size of its background and the significant-term counts for BP/CC/MF/KEGG at GO.FDR. GO.SETS and GO.ENRICH (run_enrichment() output) share
## their names and order.
GO.SUMMARY <- data.frame(
  set     = names(GO.SETS),
  n_genes = vapply(GO.SETS, length, integer(1)),
  n_universe = lengths(GO.UNIVERSES),
  GO_BP   = vapply(lapply(GO.ENRICH, `[[`, "BP"), n_sig_terms, integer(1), q = GO.FDR),
  GO_CC   = vapply(lapply(GO.ENRICH, `[[`, "CC"), n_sig_terms, integer(1), q = GO.FDR),
  GO_MF   = vapply(lapply(GO.ENRICH, `[[`, "MF"), n_sig_terms, integer(1), q = GO.FDR),
  KEGG    = vapply(lapply(GO.ENRICH, `[[`, "KEGG"), n_sig_terms, integer(1), q = GO.FDR),
  row.names = NULL)
print(GO.SUMMARY)
write.csv(GO.SUMMARY, file.path(TABLE.DIR, "go_kegg_summary.csv"), row.names = FALSE)

## 8.6 Gene set enrichment (rank-based, no significance cutoff)
# GO.GSE holds the gene set enrichment of the mean, dispersion and burst size rankings (GSE.ORD) in BP, MF and CC, from go_enrich.R.

## 8.7 Intrinsic / extrinsic noise: GO enrichment by intrinsic fraction
# Low, average, and high sets of the intrinsic fraction omega (below the first quartile, between the quartiles, above the third), enriched by go_enrich.R:
# significant terms per set and ontology.
cat("Significant terms of the intrinsic-fraction sets:\n"); print(sapply(INTR.GO, function(s) sapply(s, n_sig_terms, q = GO.FDR)))

# Checkpoint
save(GO.SETS, GO.ENRICH, GO.SUMMARY, GO.GSE,
     INTR.SETS, INTR.GO,
     file = ckpt_path(8))

cat(sprintf("figures written to figures/main, figures/extended, figures/extra  (%s)\n", date()))

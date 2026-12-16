###############################################################
### gene_mu_phi_table.R
### One row per gene: its ORF, its gene name and the point estimates of the mean rate mu and the dispersion phi in each group (Pc, Pe, Hc, He), from
### the Section 1 checkpoint alone; a table for reference, not a check. The fits are the pipeline's (fit_groups(), Cox-Reid NB) on all cells of each group,
### with the offsets of analysis.R Section 2 (library_offsets()): a parent's library over D, the median library over all cells, and the library of its own
### genome over D for each hybrid allele, so every mu is a per-genome rate at the pipeline's reference depth. The allele dispersions carry the library split correction (SPLIT.ETA). phi = 0 is a fit at the Poisson boundary; NA is no counts or a failed fit.
### Writes results/tables/gene_mu_phi_checkpoint1.csv (TABLE.DIR).
###############################################################
library(here); source(here("R", "setup.R")); source(here("R", "functions_checks.R"))
library(parallel); library(org.Sc.sgd.db)

CORES <- if (.Platform$OS.type == "windows") 1 else max(1, detectCores() - 1)   # mclapply forks, so Windows runs on one core
set.seed(SEED.SECTION + 47)

stopifnot("gene_mu_phi_table.R needs the Section 1 checkpoint" = file.exists(ckpt_path(1)))
load(ckpt_path(1))      # MIX.SC, MIX.SE, HYB.SC, HYB.SE (cells after QC, genes after the union filter), SPLIT.ETA

## Offsets and split variances of Section 2
TAB.MATS  <- list(Pc = MIX.SC, Pe = MIX.SE, Hc = HYB.SC, He = HYB.SE)
TAB.EXPOS <- library_offsets(colSums(MIX.SC), colSums(MIX.SE), colSums(HYB.SC), colSums(HYB.SE))$expos
TAB.ETA   <- list(Pc = 0, Pe = 0, Hc = SPLIT.ETA$Hc, He = SPLIT.ETA$He)
stopifnot(identical(rownames(MIX.SC), rownames(HYB.SC)), identical(rownames(MIX.SE), rownames(MIX.SC)), identical(rownames(HYB.SE), rownames(HYB.SC)))

GENE.FIT.TABLE <- data.frame(orf = rownames(MIX.SC), stringsAsFactors = FALSE)
GENE.FIT.TABLE$gene <- unname(suppressMessages(AnnotationDbi::mapIds(org.Sc.sgd.db, keys = GENE.FIT.TABLE$orf, keytype = "ORF", column = "GENENAME", multiVals = "first")))
GENE.FIT.TABLE$gene <- ifelse(is.na(GENE.FIT.TABLE$gene), GENE.FIT.TABLE$orf, GENE.FIT.TABLE$gene)   # ORFs without a standard name keep their ORF
TAB.FIT <- fit_groups(TAB.MATS, TAB.EXPOS, TAB.ETA, rownames(MIX.SC), CORES)
for (k in names(TAB.MATS)) {
  f <- TAB.FIT[[k]]
  GENE.FIT.TABLE[[paste0(k, "_mu")]]  <- unname(f[, "mu"])
  GENE.FIT.TABLE[[paste0(k, "_phi")]] <- unname(f[, "phi"])
  cat(sprintf("%s: %d genes fitted, %d at phi = 0, %d without an estimate\n", k, sum(is.finite(f[, "phi"])), sum(f[, "phi"] %in% 0), sum(!is.finite(f[, "phi"]))))
}

dir.create(TABLE.DIR, recursive = TRUE, showWarnings = FALSE)
write.csv(GENE.FIT.TABLE, file.path(TABLE.DIR, "gene_mu_phi_checkpoint1.csv"), row.names = FALSE)
print(head(GENE.FIT.TABLE), digits = 3, row.names = FALSE)

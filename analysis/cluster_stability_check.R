###############################################################
### cluster_stability_check.R
### Local unit checks of the cell counting and the cell resampling of Section 7 (analysis.R 7.1 to 7.4, cluster_stability.R). A hybrid cell enters the
### HYBRID and MERGE datasets twice, as its Sc and its Se allele view; both views are clustered, but cells are counted and resampled whole. Checks that
### cluster_cell_counts() counts the two views of a cell once per cluster and equals table() where each cell has one column; that boot_resample_matrix()
### draws cells, giving a dataset whose columns are its cells (a parent, a single dataset) the draws of a column resample; and that bootstrap_ari_job(),
### with only its Seurat calls mocked, takes both views of every drawn hybrid cell together, as often as the cell is drawn, and each parental cell as drawn.
### Needs   : R/functions.R. Writes nothing; stops with an error when a check fails.
###############################################################
suppressWarnings(suppressMessages(source("R/functions.R")))
suppressPackageStartupMessages(library(Matrix))   # to_seurat_counts() builds the sparse counts
set.seed(1)

## Synthetic MERGE: 6 Sc-parent cells, 5 Se-parent cells and 7 hybrid cells, each hybrid cell as its Sc view and its Se view on the same barcode,
## with the cell ids built as in analysis.R 7.1.
PC <- paste0("MIXSC_c", 1:6); PE <- paste0("MIXSE_e", 1:5); HB <- paste0("h", 1:7)
COLS <- c(PC, PE, paste0("HYBSC_", HB), paste0("HYBSE_", HB))
CELL <- setNames(sub("^HYBS[CE]_", "HYB_", COLS), COLS)
IDS <- list(MIX.SC = sub("^MIXSC_", "", PC), PARENT = unname(CELL[c(PC, PE)]), HYBRID = unname(CELL[11 + 1:14]), MERGE = unname(CELL))
stopifnot(length(unique(IDS$MERGE)) == 6 + 5 + 7, length(unique(IDS$HYBRID)) == 7)

## Cell counting: a hybrid cell with both views in one cluster counts once there; a cell whose views fall in two clusters counts once in each.
cl <- c(rep(1, 6), rep(2, 5), c(1, 1, 3, 3, 3, 2, 2), c(1, 3, 3, 3, 3, 2, 1))   # Sc views, then Se views of h1..h7
n <- cluster_cell_counts(cl, IDS$MERGE)
stopifnot(identical(as.vector(n), c(9L, 7L, 4L)), identical(names(n), c("1", "2", "3")),       # cluster 1: 6 Pc cells and h1, h2, h7 (h1 in both views)
          sum(table(cl)) == 25, as.vector(table(cl))[1] == 10)                                   # a column count would give 10
stopifnot(identical(cluster_cell_counts(cl[1:11], IDS$MERGE[1:11]), table(factor(cl[1:11]))))    # one column per cell: the plain table
stopifnot(identical(cluster_cell_counts(cl[12:18], CELL[12:18]), table(factor(cl[12:18]))))      # one allele view: each hybrid cell once

## Draws: the matrix indexes cells, so HYBRID draws 7 cells and MERGE 18; a dataset whose columns are its cells gets the column-resample draws.
B <- 40L; SEED <- 3
IDX <- lapply(setNames(names(IDS), names(IDS)), boot_resample_matrix, cell_ids = IDS, B = B, seed = SEED)
stopifnot(identical(dim(IDX$HYBRID), c(7L, B)), identical(dim(IDX$MERGE), c(18L, B)),
          identical(IDX$PARENT, with_local_seed(SEED, matrix(replicate(B, sample.int(11, 11, replace = TRUE)), nrow = 11))),
          identical(IDX$MIX.SC, with_local_seed(SEED, matrix(replicate(B, sample.int(6, 6, replace = TRUE)), nrow = 6))))

## The columns of each cell, in the order the draws index them.
COUNTS <- list(MIX.SC = matrix(rpois(4 * 6, 5), 4, dimnames = list(paste0("g_", 1:4), IDS$MIX.SC)),
               PARENT = matrix(rpois(4 * 11, 5), 4, dimnames = list(paste0("g_", 1:4), COLS[1:11])),
               HYBRID = matrix(rpois(4 * 14, 5), 4, dimnames = list(paste0("g_", 1:4), COLS[12:25])),
               MERGE  = matrix(rpois(4 * 25, 5), 4, dimnames = list(paste0("g_", 1:4), COLS)))
SWEEPS <- lapply(COUNTS, function(m) list(obj = m))
DATA <- lapply(setNames(names(IDS), names(IDS)), stability_dataset_inputs, counts = COUNTS, cell_ids = IDS, dims_n = c(MIX.SC = 2, PARENT = 2, HYBRID = 2, MERGE = 2),
               metric = "manhattan", nfeatures = c(MIX.SC = 3, PARENT = 3, HYBRID = 3, MERGE = 3), sweeps = SWEEPS)
stopifnot(identical(DATA$MERGE$cell_cols[[12]], c(12L, 19L)), identical(DATA$HYBRID$cell_cols[[7]], c(7L, 14L)),
          identical(DATA$PARENT$cell_cols, as.list(1:11)), all(lengths(DATA$MERGE$cell_cols[1:11]) == 1))

## One replicate with only the Seurat calls mocked: the mock records the columns the job resamples and clusters each by its reference label, so the ARI is
## 1 exactly when the job aligns the reference labels with the resampled columns.
SEEN <- new.env()
MOCK <- list(CreateSeuratObject = function(counts) { assign("cols", colnames(counts), envir = SEEN); list(cols = colnames(counts)) },
             NormalizeData = function(obj, ...) obj, FindVariableFeatures = function(obj, ...) obj, ScaleData = function(obj, ...) obj,
             RunPCA = function(obj, ...) obj, FindNeighbors = function(obj, ...) obj, VariableFeatures = function(obj) character(0),
             FindClusters = function(obj, ...) { obj$ident <- factor(REF[sub("\\.[0-9]+$", "", obj$cols)]); obj }, Idents = function(obj) obj$ident,
             adjustedRandIndex = function(a, b) as.numeric(identical(as.integer(a), as.integer(b))))
JOB <- bootstrap_ari_job; environment(JOB) <- list2env(MOCK, parent = globalenv())
for (d in c("MERGE", "HYBRID", "PARENT")) {
  REF <- setNames(factor(cl[match(colnames(COUNTS[[d]]), COLS)]), colnames(COUNTS[[d]]))
  INPUTS <- list(data = DATA[d], idx = IDX[d], ref = setNames(list(REF), paste0(d, "@0.10")))
  TASKS <- data.frame(dataset = d, res = 0.1, task = paste0(d, "@0.10"))
  for (b in c(1, 7, B)) {
    ari <- JOB(1, inputs = INPUTS, jobs = data.frame(b = b, k = 1), tasks = TASKS)
    stopifnot(identical(ari, 1))
    drawn <- table(factor(unique(IDS[[d]])[IDX[[d]][, b]], levels = unique(IDS[[d]])))    # draws of each cell
    got   <- sub("\\.[0-9]+$", "", SEEN$cols)                                              # resampled columns, make.unique suffix removed
    per_col <- table(factor(got, levels = colnames(COUNTS[[d]])))
    stopifnot(identical(as.vector(per_col), as.vector(drawn[IDS[[d]]])),                   # every column of a cell enters as often as the cell is drawn
              length(got) == sum(lengths(DATA[[d]]$cell_cols)[IDX[[d]][, b]]), !anyDuplicated(SEEN$cols))
    if (d == "PARENT") stopifnot(identical(got, colnames(COUNTS[[d]])[IDX[[d]][, b]]))     # parental cells: the column resample, unchanged
    if (d != "PARENT") {
      hyb <- grepl("^HYBS[CE]_", got)
      stopifnot(identical(sort(sub("^HYBSC_", "", got[grepl("^HYBSC_", got)])), sort(sub("^HYBSE_", "", got[grepl("^HYBSE_", got)]))),   # both views together
                sum(hyb) %% 2 == 0)
    }
  }
}
cat("cluster_stability_check.R: cell counting and cell resampling checks passed\n")

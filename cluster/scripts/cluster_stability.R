###############################################################
### cluster_stability.R
### Section 7.3 cluster-stability bootstrap and Section 7.4 marker
### enrichment, run on forked workers (mclapply, one bootstrap fit per job).
###
### Inputs  : cluster_stability_inputs.rda
###           (CSTAB.INPUTS, CSTAB.MARKER.OBJS, DS.LABELS, KEGG.DATA)
### Output  : cluster_stability_output.rda
###           (CSTAB.ARI, CSTAB.MARKERS, CSTAB.KEY)
###
### Every (dataset, resolution, replicate) is one job, so all cores
### stay busy across datasets of very different size. Resamples were
### drawn locally, which makes the result independent of core count
### and job order. The resampling unit is the cell: a replicate takes
### every column of each drawn cell (CSTAB.INPUTS$data[[d]]$cell_cols),
### so the two allele views of a hybrid cell in HYBRID and MERGE are
### drawn together.
###############################################################

suppressPackageStartupMessages({
  library(parallel)
  library(Matrix)
  library(Seurat)
  library(mclust)          # adjustedRandIndex()
  library(clusterProfiler)
  library(org.Sc.sgd.db)
})

source("functions.R")
write_pkg_versions("cluster_stability")   # R and package versions of this job, compared with renv.lock by check_pkg_versions()

load("cluster_stability_inputs.rda")

NUM.CORES <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = detectCores()))
TASKS <- CSTAB.INPUTS$tasks
B     <- CSTAB.INPUTS$key$B

## ---- Stage 1: bootstrap replicates ----
## b varies fastest, so replicates of one task stay contiguous and in order
JOBS <- expand.grid(b = seq_len(B), k = seq_len(nrow(TASKS)))

## Chunked so the master prints progress to the job log
CHUNKS <- split(seq_len(nrow(JOBS)), ceiling(seq_len(nrow(JOBS)) / max(NUM.CORES, ceiling(nrow(JOBS) / 40))))
cat(sprintf("stability bootstrap start: %d tasks x B=%d = %d fits, %d cores\n", nrow(TASKS), B, nrow(JOBS), NUM.CORES)); flush.console()
ARI <- numeric(0); T0 <- Sys.time()
for (ch in CHUNKS) {
  r   <- mclapply(ch, bootstrap_ari_job, mc.cores = NUM.CORES, mc.preschedule = FALSE, inputs = CSTAB.INPUTS, jobs = JOBS, tasks = TASKS)
  ARI <- c(ARI, vapply(r, function(x) if (is.numeric(x) && length(x) == 1) x else NA_real_, numeric(1)))   # a lost worker stays an NA slot
  el  <- as.numeric(difftime(Sys.time(), T0, units = "mins"))
  cat(sprintf("[%s] %d / %d fits  elapsed %.1f min  remaining %.1f min\n", format(Sys.time(), "%H:%M:%S"),
              length(ARI), nrow(JOBS), el, (nrow(JOBS) - length(ARI)) * el / length(ARI))); flush.console()
}
CSTAB.ARI <- split(ARI, factor(TASKS$task[JOBS$k], levels = TASKS$task))
cat(sprintf("replicates completed: %d / %d\n", sum(is.finite(ARI)), length(ARI)))

## ---- Stage 2: marker enrichment at each dataset's final resolution ----

## Marker genes and enrichment for every cluster of each dataset, keyed by cluster ID (see dataset_marker_enrichment()).
CSTAB.MARKERS <- lapply(setNames(names(CSTAB.MARKER.OBJS), names(CSTAB.MARKER.OBJS)), dataset_marker_enrichment, ari = CSTAB.ARI, inputs = CSTAB.INPUTS, marker_objs = CSTAB.MARKER.OBJS, labels = DS.LABELS, kegg_data = KEGG.DATA, cores = NUM.CORES)

CSTAB.KEY <- CSTAB.INPUTS$key
save(CSTAB.ARI, CSTAB.MARKERS, CSTAB.KEY, file = "cluster_stability_output.rda")
cat(sprintf("done in %.1f min\n", as.numeric(difftime(Sys.time(), T0, units = "mins"))))

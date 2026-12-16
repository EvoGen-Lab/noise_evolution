###############################################################
### gene_cond.R
### State-conditioned sensitivity (analysis.R Section 2.5): every gene's contrasts refitted with and without the cell-level score of the derepression and
### stress program in the NB mean, on the bootstrap draws of the reported replicate, on a FORK cluster.
###
### Inputs  : gene_cond_inputs.rda (CONTRAST.MATS, CONTRAST.EXPOS, GENES, DRAWS: the resamples of bootstrap replicate 1, a list of draws or its draw plan;
###           CONTRAST.ETAS: the split variance of every cell of every dataset, which every replicate reads for its resampled cells; GATES: the contrasts each
###           gene's fits define; STATE.COND: per tube each cell's
###           summed program count and depth factor, the program genes and the pseudocount; COND.KEY: the fingerprint of the inputs; N.COND.ARRAY;
###           DOM.SHIFT: the fixed shared shift log2 Xi per gene, so the shifted contrasts are conditioned too)
### Output  : gene_cond_output_<k>of<K>.rda for array task k of K, holding COND.CONTRASTS (one row per gene of block k, cond_contrasts_one()) and COND.KEY.
###           The genes are split into K consecutive blocks; a finished task leaves its file, so resubmitting the array computes only the missing blocks.
###
### Progress is printed by the master after each chunk of genes (par_chunks()), so it lands in the job log even though the workers are forked.
###############################################################

library('parallel')

source("functions.R")
write_pkg_versions("gene_cond")   # R and package versions of this job, compared with renv.lock by check_pkg_versions()

load("gene_cond_inputs.rda")      # CONTRAST.MATS, CONTRAST.EXPOS, GENES, DRAWS, CONTRAST.ETAS, GATES, STATE.COND, COND.KEY, N.COND.ARRAY, DOM.SHIFT

## Job-array position: task k runs gene block k.
ARRAY.ID <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", unset = "1"))
N.ARRAY  <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_COUNT", unset = "1"))
if (N.ARRAY != N.COND.ARRAY)
  stop(sprintf("array has %d tasks but the inputs expect %d gene blocks", N.ARRAY, N.COND.ARRAY))
OUT.FILE <- sprintf("gene_cond_output_%dof%d.rda", ARRAY.ID, N.ARRAY)
if (file.exists(OUT.FILE)) { cat(sprintf("%s already exists, nothing to do\n", OUT.FILE)); quit(save = "no") }
BLOCK <- GENES[cut(seq_along(GENES), N.ARRAY, labels = FALSE) == ARRAY.ID]

NUM.CORES <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = detectCores()))
CL <- makeCluster(NUM.CORES, type = "FORK")

cat(sprintf("state-conditioned bootstrap start: block %d of %d, %d genes, B=%d, %d cores\n",
            ARRAY.ID, N.ARRAY, length(BLOCK), if (inherits(DRAWS, "draw_plan")) DRAWS$B else length(DRAWS), NUM.CORES))
flush.console()
T0 <- Sys.time()
## One gene: every group refitted on every resample without and with the program score in the mean, and every contrast built from both sets of fits.
COND.CONTRASTS <- do.call(rbind, par_chunks(CL, BLOCK, cond_contrasts_one, expos = CONTRAST.EXPOS, mats = CONTRAST.MATS, draws = DRAWS, etas = CONTRAST.ETAS,
                                            state = STATE.COND, gates = GATES, shift = DOM.SHIFT, unit = "genes"))
save(COND.CONTRASTS, COND.KEY, file = OUT.FILE)
cat(sprintf("state-conditioned bootstrap done: %d genes in %.1f min [block %d]\n", nrow(COND.CONTRASTS),
            as.numeric(difftime(Sys.time(), T0, units = "mins")), ARRAY.ID))

stopCluster(CL)

###############################################################
### coexpr_boot.R
### Reads the co-expression bootstrap inputs, runs the B cell
### resamples on a FORK cluster, assembles and saves CB. The chunked
### FORK pattern of gene_boot.R, over draws rather than genes, since
### the gene set here is fixed (CO.GENES) and the expensive step is
### one correlation matrix per dataset per draw.
###
### Inputs  : coexpr_boot_inputs.rda (RESID, COEXPR.POINT, COEXPR.MARGIN: the margin of the equivalence tests, DRAWS.COEXPR.REPS:
###           one set of pre-drawn resamples per bootstrap replicate)
### Output  : coexpr_boot_output_<k>of<K>.rda for array task k of K, holding
###           CB (CB$total, CB$cis, CB$trans, CB$dom, CB$inh_c, CB$inh_e, CB$cmt, CB$par_sc, CB$par_se: estimate, SE, sign-test p and
###           equivalence pe per pair; CB$k and CB$kt: the degrees of dominance k = 2 dom / total and k_trans = 2 dom / trans with
###           their bootstrap distribution at -1, 0 and 1; CB$lambda) for replicate k. Task k uses DRAWS.COEXPR.REPS[[k]];
###           replicate 1 is the reported bootstrap and the others check seed
###           adequacy.
###
### Progress is printed by the master after each chunk of draws (par_chunks()),
### so it lands in the job log even though the workers are forked.
###
### Memory: each chunk's draws are folded into running sums and counts (coexpr_acc_fold()) and dropped, so memory stays at O(chunk size x pairs) instead
### of O(B x pairs), with pairs growing as the square of the gene count.
###############################################################

library('parallel')

source("functions.R")
write_pkg_versions("coexpr_boot")   # R and package versions of this job, compared with renv.lock by check_pkg_versions()

load("coexpr_boot_inputs.rda")     # RESID, COEXPR.POINT, DRAWS.COEXPR.REPS, COEXPR.MARGIN
stopifnot(is.numeric(COEXPR.MARGIN), length(COEXPR.MARGIN) == 1, all(.COEXPR.TEST.PARTS %in% names(COEXPR.POINT)))

## Job-array position: task k bootstraps replicate k, the same convention gene_boot.R
## uses. A finished task leaves its output file, so resubmitting the array only
## computes the missing replicates.
ARRAY.ID    <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", unset = "1"))
N.ARRAY     <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_COUNT", unset = "1"))
if (N.ARRAY != length(DRAWS.COEXPR.REPS))
  stop(sprintf("array has %d tasks but the inputs hold %d replicates", N.ARRAY, length(DRAWS.COEXPR.REPS)))
DRAWS.COEXPR <- DRAWS.COEXPR.REPS[[ARRAY.ID]]
OUTPUT.FILE <- sprintf("coexpr_boot_output_%dof%d.rda", ARRAY.ID, N.ARRAY)
if (file.exists(OUTPUT.FILE)) { cat(sprintf("%s already exists, nothing to do\n", OUTPUT.FILE)); quit(save = "no") }

NUM.CORES <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = detectCores()))
CL <- makeCluster(NUM.CORES, type = "FORK")

WORKER.PIDS <- unlist(clusterEvalQ(CL, Sys.getpid()))
cat(sprintf("requested %d cores, got %d worker PIDs: %s\n", NUM.CORES, length(WORKER.PIDS), paste(WORKER.PIDS, collapse = ", ")))
cat(sprintf("coexpression bootstrap start: replicate %d of %d, %d genes, B=%d, %d cores\n",
            ARRAY.ID, N.ARRAY, nrow(RESID$MIX.SC), length(DRAWS.COEXPR), NUM.CORES))
flush.console()
T0 <- Sys.time()

## One bootstrap draw per worker call. A draw (from make_coexpr_draws()) resamples the parental cells and the hybrid cells once, each copy keeping its cis or
## trans membership and the two alleles of a cell sharing one index; the shared shift of dom is the observed one, held fixed. Each call returns every contrast
## at the upper-triangle pair positions, folded into the streaming accumulator (coexpr_acc_new(), coexpr_acc_fold()): per contrast the running sum and sum of
## squares and the counts of the sign and equivalence tests, and the counts that give the bootstrap distribution of k and k_trans.
ACC <- par_chunks(CL, DRAWS.COEXPR, coexpr_bootstrap_one, resid = RESID, unit = "draws",
                  fold = function(acc, r) coexpr_acc_fold(acc, r, COEXPR.MARGIN), acc = coexpr_acc_new(choose(nrow(RESID$MIX.SC), 2)))

## Finishes the accumulator into the CB structure: for each contrast of .COEXPR.TEST.PARTS a data.frame of gene_i/gene_j/est/se/p/pe (est the point
## estimate, se the bootstrap SD, p the bootstrap sign test and pe the equivalence test against COEXPR.MARGIN, as for genes), the k and k_trans tables, the
## decile shifts and lambda.
CB <- local({
  gn <- rownames(RESID$MIX.SC); p <- length(gn)
  ij <- arrayInd(which(upper.tri(matrix(0, p, p))), c(p, p))
  base <- data.frame(gene_i = gn[ij[, 1]], gene_j = gn[ij[, 2]])
  parts <- lapply(setNames(.COEXPR.TEST.PARTS, .COEXPR.TEST.PARTS), coexpr_part_table, point = COEXPR.POINT, acc = ACC, base = base)
  c(parts, list(k = coexpr_k_table("k", COEXPR.POINT, ACC, base), kt = coexpr_k_table("kt", COEXPR.POINT, ACC, base),
                shift = COEXPR.POINT$shift, lambda = COEXPR.POINT$lambda))
})
save(CB, file = OUTPUT.FILE)

cat(sprintf("coexpression bootstrap done: %d pairs in %.1f min [replicate %d]\n",
            nrow(CB$total),
            as.numeric(difftime(Sys.time(), T0, units = "mins")),
            ARRAY.ID))

stopCluster(CL)

###############################################################
### coexpr_boot.R
### Reads the co-expression bootstrap inputs, runs the cell resamples on a FORK cluster, assembles and saves the pair tables. The chunked FORK pattern of
### gene_boot.R, over draws rather than genes, since the gene set here is fixed (CO.GENES) and the expensive step is one correlation matrix per dataset per
### draw. The replicates come in stages (Methods: Co-expression, Inference for pairs), set by the environment variable COEXPR_STAGE (default 1), as for genes:
### every pair gets the first stage, and only pairs whose call-deciding tests are still unsettled get the later ones, so the p-value floor 2 / (B + 1) can
### reach below the BH cutoffs of a family of hundreds of thousands of pairs.
###
### Stage 1 (job array over seed replicates, coexpr_boot.sub)
###   Inputs  : coexpr_boot_inputs.rda (RESID, COEXPR.POINT, COEXPR.MARGIN: the margin of the equivalence tests, DRAWS.COEXPR.REPS: one set of pre-drawn
###             resamples per bootstrap replicate)
###   Output  : coexpr_boot_output_<k>of<K>.rda for array task k of K, holding CB (CB$total, CB$cis, CB$trans, CB$dom, CB$inh_c, CB$inh_e, CB$cmt, CB$par_sc,
###             CB$par_se: estimate, SE, sign-test p and equivalence pe per pair; CB$k and CB$kt: the degrees of dominance k = 2 dom / total and
###             k_trans = 2 dom / trans with their bootstrap distribution at -1, 0 and 1; CB$lambda) for replicate k. Task k uses DRAWS.COEXPR.REPS[[k]];
###             replicate 1 is the reported bootstrap and the others check seed adequacy.
### Stages 2 and 3 (job arrays over pair blocks, coexpr_boot_stage.sub; after analysis.R Section 4.2 has written coexpr_stage<s>_inputs.rda)
###   Inputs  : coexpr_stage<s>_inputs.rda (RESID, COEXPR.MARGIN, STAGE.PAIRS: the row in CB, the residual rows i and j of the two genes and the pair's fixed
###             shared shift of each unsettled pair; STAGE.EST: their point estimates per contrast; STAGE.PLAN: the stage's draw plan, fresh draws made inside
###             the job; STAGE.KEY; N.COEXPR.STAGE.ARRAY)
###   Output  : coexpr_stage<s>_output_<k>of<K>.rda, holding CBS (per contrast the rows of the block's pairs: est, se, p, pe), ROWS (their rows in CB) and
###             STAGE.KEY.
###
### Progress is printed by the master after each chunk of draws (par_chunks()), so it lands in the job log even though the workers are forked.
###
### Memory: each chunk's draws are folded into running sums and counts (coexpr_acc_fold()) and dropped, so memory stays at O(chunk size x pairs) instead
### of O(B x pairs), with pairs growing as the square of the gene count.
###############################################################

library('parallel')
source("functions.R")
write_pkg_versions("coexpr_boot")   # R and package versions of this job, compared with renv.lock by check_pkg_versions()
COEXPR.STAGE <- as.integer(Sys.getenv("COEXPR_STAGE", unset = "1"))
stopifnot("COEXPR_STAGE must be 1, 2 or 3" = COEXPR.STAGE %in% 1:3)

## Job-array position: task k bootstraps replicate k (stage 1) or pair block k (later stages). A finished task leaves its output file, so resubmitting the
## array only computes what is missing.
ARRAY.ID    <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", unset = "1"))
N.ARRAY     <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_COUNT", unset = "1"))
if (COEXPR.STAGE == 1) {
  load("coexpr_boot_inputs.rda")     # RESID, COEXPR.POINT, DRAWS.COEXPR.REPS, COEXPR.MARGIN
  stopifnot(is.numeric(COEXPR.MARGIN), length(COEXPR.MARGIN) == 1, all(.COEXPR.TEST.PARTS %in% names(COEXPR.POINT)))
  if (N.ARRAY != length(DRAWS.COEXPR.REPS))
    stop(sprintf("array has %d tasks but the inputs hold %d replicates", N.ARRAY, length(DRAWS.COEXPR.REPS)))
  OUTPUT.FILE <- sprintf("coexpr_boot_output_%dof%d.rda", ARRAY.ID, N.ARRAY)
} else {
  load(sprintf("coexpr_stage%d_inputs.rda", COEXPR.STAGE))   # RESID, COEXPR.MARGIN, STAGE.PAIRS, STAGE.EST, STAGE.PLAN, STAGE.KEY, N.COEXPR.STAGE.ARRAY
  if (N.ARRAY != N.COEXPR.STAGE.ARRAY) stop(sprintf("array has %d tasks but the inputs ask for %d pair blocks", N.ARRAY, N.COEXPR.STAGE.ARRAY))
  OUTPUT.FILE <- sprintf("coexpr_stage%d_output_%dof%d.rda", COEXPR.STAGE, ARRAY.ID, N.ARRAY)
}
if (file.exists(OUTPUT.FILE)) { cat(sprintf("%s already exists, nothing to do\n", OUTPUT.FILE)); quit(save = "no") }

NUM.CORES <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = detectCores()))
CL <- makeCluster(NUM.CORES, type = "FORK")
WORKER.PIDS <- unlist(clusterEvalQ(CL, Sys.getpid()))
cat(sprintf("requested %d cores, got %d worker PIDs: %s\n", NUM.CORES, length(WORKER.PIDS), paste(WORKER.PIDS, collapse = ", ")))
T0 <- Sys.time()

if (COEXPR.STAGE == 1) {
  DRAWS.COEXPR <- DRAWS.COEXPR.REPS[[ARRAY.ID]]
  cat(sprintf("coexpression bootstrap start: stage 1, replicate %d of %d, %d genes, B=%d, %d cores\n",
              ARRAY.ID, N.ARRAY, nrow(RESID$MIX.SC), length(DRAWS.COEXPR), NUM.CORES))
  flush.console()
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
  cat(sprintf("coexpression bootstrap done: %d pairs in %.1f min [replicate %d]\n", nrow(CB$total), as.numeric(difftime(Sys.time(), T0, units = "mins")), ARRAY.ID))
} else {
  ## Pair block k of the unsettled pairs. Each replicate is drawn inside the job from the stage plan (coexpr_plan_draw()), so every block sees the same draws,
  ## and only the pairs of the block are multiplied (coexpr_pairs_one()), which keeps a replicate cheap however many genes CO.GENES holds.
  BLOCK <- split(seq_len(nrow(STAGE.PAIRS)), cut(seq_len(nrow(STAGE.PAIRS)), N.ARRAY, labels = FALSE))[[as.character(ARRAY.ID)]]
  PAIRS <- STAGE.PAIRS[BLOCK, , drop = FALSE]
  cat(sprintf("coexpression bootstrap start: stage %d, pair block %d of %d (%d pairs), B=%d, %d cores\n",
              COEXPR.STAGE, ARRAY.ID, N.ARRAY, nrow(PAIRS), STAGE.PLAN$B, NUM.CORES))
  flush.console()
  ACC <- par_chunks(CL, seq_len(STAGE.PLAN$B), coexpr_pairs_one, plan = STAGE.PLAN, resid = RESID, pairs = PAIRS, unit = "draws",
                    fold = function(acc, r) coexpr_acc_fold(acc, r, COEXPR.MARGIN), acc = coexpr_acc_new(nrow(PAIRS)))
  ## Per contrast the block's pairs with their stage-1 point estimates and this stage's SE, sign-test p and equivalence pe (coexpr_part_rows()).
  CBS <- lapply(setNames(.COEXPR.TEST.PARTS, .COEXPR.TEST.PARTS), function(nm) coexpr_part_rows(nm, STAGE.EST[[nm]][BLOCK], ACC, PAIRS["row"]))
  ROWS <- PAIRS$row
  save(CBS, ROWS, STAGE.KEY, file = OUTPUT.FILE)
  cat(sprintf("coexpression bootstrap done: stage %d, %d pairs in %.1f min [block %d]\n", COEXPR.STAGE, nrow(PAIRS),
              as.numeric(difftime(Sys.time(), T0, units = "mins")), ARRAY.ID))
}
stopCluster(CL)

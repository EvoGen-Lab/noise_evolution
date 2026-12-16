###############################################################
### dom_shift_sim_grid.R
### Cluster array of check DOM2 (analysis/checks/dom_shift_sim.R): the dominance contrast Delta_dom simulated through the pipeline's route, one block of
### genes of one simulated experiment per task (dom_sim_task()): the NB fits with the library split correction on the partitions, the contrasts and the
### bootstrap sign and equivalence tests of the total and trans log2 dispersion contrasts that choose the calibrators of the shared shift.
###
### Inputs  : dom_shift_sim_inputs.rda (DOM2.TASKS, DOM2.SET, DOM2.STREAMS, DOM2.KEY), written by dom_shift_sim.R block INPUTS
### Output  : dom_shift_sim_output_<k>of<K>.rda for array task k of K, holding DOM2.KEY.PART (the key of the inputs, echoed), DOM2.DONE (the tasks this array
###           task ran) and DOM2.PART (one row per gene). Tasks are dealt round-robin and spread over the cores; each task draws from its own L'Ecuyer-CMRG
###           stream and rebuilds its experiment from the experiment's stream, so the results do not depend on how the tasks are split. dom_shift_sim.R
###           block MERGE checks the key and that the outputs cover every task, then fits the shift of each experiment.
###############################################################

library('parallel')

source("functions.R")
source("functions_checks.R")
write_pkg_versions("dom_shift_sim_grid")   # R and package versions of this job, compared with renv.lock by check_pkg_versions()

load("dom_shift_sim_inputs.rda")

NUM.CORES <- max(1L, as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = detectCores() - 1L)))
ARRAY.ID  <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", unset = "1"))
N.ARRAY   <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_COUNT", unset = "1"))
OUT.FILE  <- sprintf("dom_shift_sim_output_%dof%d.rda", ARRAY.ID, N.ARRAY)
## A finished task leaves its output file, so resubmitting the array only computes the tasks that are still missing.
if (file.exists(OUT.FILE)) { cat(sprintf("%s already exists, nothing to do\n", OUT.FILE)); quit(save = "no") }

DOM2.DONE <- which((seq_len(nrow(DOM2.TASKS)) - 1L) %% N.ARRAY == ARRAY.ID - 1L)
cat(sprintf("dominance shift simulation: array task %d of %d, %d gene blocks, B = %d, %d cores\n", ARRAY.ID, N.ARRAY, length(DOM2.DONE), DOM2.SET$B, NUM.CORES))
flush.console()

t0 <- Sys.time()
DOM2.PART <- do.call(rbind, mclapply(DOM2.DONE, dom_sim_task, tasks = DOM2.TASKS, set = DOM2.SET, streams = DOM2.STREAMS, mc.cores = NUM.CORES, mc.preschedule = FALSE))
stopifnot(setequal(unique(DOM2.PART$task), DOM2.DONE))
DOM2.KEY.PART <- DOM2.KEY
save(DOM2.KEY.PART, DOM2.DONE, DOM2.PART, file = OUT.FILE)
cat(sprintf("dominance shift simulation done: %d gene blocks in %.1f min\n", length(DOM2.DONE), as.numeric(difftime(Sys.time(), t0, units = "mins"))))

###############################################################
### power_grid.R
### Reads the power-analysis grid inputs, runs one simulated
### power estimate per (MEAN.READS, N.CELLS, SIZE) row (each row
### covers every SIZE.RATIO value, on the dispersion axis, and every
### MEAN.RATIO value, on the mean axis, sharing draws across each
### sweep, with the staged bootstrap of Section 2.3), saves the
### output. A row's bootstrap is the costly part, and the later stages
### make rows unequal (the costliest about 50 times the cheapest), so
### the rows of a task run one after another and each row spreads its
### replicates over the task's cores (forked processes,
### par_boot_sign_p(), grouped by reference dataset); the results do
### not depend on the number of cores.
###
### Inputs  : power_inputs.rda
### Output  : power_output_<k>of<K>.rda for array task k of K, holding
###           ROWS.PART (the GRID rows this task computed), RESULTS.PART
###           (one power_grid_row() result per row: staged and first-stage
###           power of both axes, the mean axis's false-positive rate under
###           a dispersion difference, and the datasets that reached each
###           stage) and KEY.PART (the POWER.KEY it read, which
###           power_analysis.R Section 10.2 checks against the current
###           inputs). Rows are dealt out round-robin, so every task gets a
###           similar mix of cheap and costly rows, and Section 10.2
###           reassembles GRID order.
###
### Progress is printed after each row, so it lands in the job log.
###############################################################

library('parallel')

source("functions.R")
source("functions_power.R")
write_pkg_versions("power_grid")   # R and package versions of this job, compared with renv.lock by check_pkg_versions()

load("power_inputs.rda")
## GRID, MEAN.READS, N.CELLS, SIZE, SIZE.RATIO, MEAN.RATIO, EXPOSURE.CV, CELL.RATIO, ALPHA, NJ, N.BOOT.STAGE, STAGE.EPS, PI1, N.MIX, SEED.BASE, POWER.KEY

NUM.CORES <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = detectCores()))

## Job-array position. Each row is seeded by its own index inside power_grid_row(),
## so results are identical however the rows are split across tasks.
ARRAY.ID <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", unset = "1"))
N.ARRAY  <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_COUNT", unset = "1"))
OUT.FILE <- sprintf("power_output_%dof%d.rda", ARRAY.ID, N.ARRAY)
## A finished task leaves its output file, so resubmitting the whole array only
## computes the tasks that are still missing.
if (file.exists(OUT.FILE)) { cat(sprintf("%s already exists, nothing to do\n", OUT.FILE)); quit(save = "no") }

## The rows of this task, dealt out round-robin over the array
MY.ROWS <- which((seq_len(nrow(GRID)) - 1L) %% N.ARRAY == ARRAY.ID - 1L)

cat(sprintf("power grid start: array task %d of %d, %d rows (each covering %d SIZE.RATIO and %d MEAN.RATIO values), NJ=%d, stages of %s replicates, PI1=%.2f, %d cores\n",
            ARRAY.ID, N.ARRAY, length(MY.ROWS), length(SIZE.RATIO), length(MEAN.RATIO), NJ, paste(N.BOOT.STAGE, collapse = "/"), PI1, NUM.CORES))
flush.console()
T0 <- Sys.time()
## power_grid_row() (R/functions_power.R): staged power of one GRID row over the SIZE.RATIO and MEAN.RATIO sweeps, its replicates spread over the task's
## cores, one row after another with a progress line after each (the datasets of the row that reached the later stages, by axis)
RESULTS.PART <- vector("list", length(MY.ROWS))
for (k in seq_along(MY.ROWS)) {
  RESULTS.PART[[k]] <- power_grid_row(MY.ROWS[k], ALPHA = ALPHA, CELL.RATIO = CELL.RATIO, EXPOSURE.CV = EXPOSURE.CV, GRID = GRID, MEAN.RATIO = MEAN.RATIO,
                                      MEAN.READS = MEAN.READS, N.BOOT.STAGE = N.BOOT.STAGE, N.CELLS = N.CELLS, N.MIX = N.MIX, NJ = NJ, PI1 = PI1,
                                      SEED.BASE = SEED.BASE, SIZE = SIZE, SIZE.RATIO = SIZE.RATIO, STAGE.EPS = STAGE.EPS, CORES = NUM.CORES)
  ST <- RESULTS.PART[[k]]$reached
  ST <- tapply(ST$datasets[ST$stage > 1], paste0(ST$axis, " B=", ST$B)[ST$stage > 1], sum)
  cat(sprintf("row %d (%d of %d) done at %.1f min; datasets at the later stages: %s\n", MY.ROWS[k], k, length(MY.ROWS),
              as.numeric(difftime(Sys.time(), T0, units = "mins")), paste(names(ST), ST, sep = ": ", collapse = ", ")))
  flush.console()
}
ROWS.PART  <- MY.ROWS
KEY.PART   <- POWER.KEY
save(RESULTS.PART, ROWS.PART, KEY.PART, file = OUT.FILE)

cat(sprintf("power grid done: %d rows in %.1f min\n", length(RESULTS.PART), as.numeric(difftime(Sys.time(), T0, units = "mins"))))

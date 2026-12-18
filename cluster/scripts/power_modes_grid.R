###############################################################
### power_modes_grid.R
### Reads the cis/trans power-grid inputs, runs one simulated power
### estimate per grid row (mean reads x size x rho x chi x design x depth
### ratio) on a FORK cluster, saves the output. Each row covers every
### SIZE.RATIO value, the cis and trans contrasts on paired-allele hybrid
### data with the pipeline's bootstrap sign test and the equivalence test
### (power_modes_row()); the rows at the pipeline's partition fraction
### CLASS.CHI also store the regulation tests of four coherent worlds
### (null, cis only, trans only, equal), from which Section 10.15 forms
### the two-test classes.
### Uses the same chunked FORK pattern as power_grid.R (par_chunks()).
###
### The hybrid alleles come from the shared-gamma pair (pair_gamma()), exactly
### negative binomial, at the real design (DESIGN: N.PSC, N.PSE, N.H).
###
### Inputs  : power_modes_inputs.rda (MODES.INPUTS, a list holding GRID,
###           MEAN.READS, SIZE, RHO, CHI, DESIGN, DEPTH.RATIO, SIZE.RATIO,
###           EXPOSURE.CV, ALPHA, NJ, NI, PI1, N.MIX, SEED.BASE, MARGIN,
###           CLASS.CHI)
### Output  : power_modes_output_<k>of<K>.rda for array task k of K, holding
###           ROWS.PART (the GRID rows this task computed), RESULTS.PART
###           (one power_modes_row() result per row) and KEY.PART (the
###           MODES.INPUTS it read, which analysis/power_analysis.R Section
###           10.10 checks against the current inputs). Rows are dealt out
###           round-robin, and Section 10.10 reassembles them in GRID order.
###
### Progress is printed by the master after each chunk of rows,
### so it lands in the job log even though the workers are forked.
###############################################################

library('parallel')

source("functions.R")
source("functions_power.R")
write_pkg_versions("power_modes_grid")   # R and package versions of this job, compared with renv.lock by check_pkg_versions()

load("power_modes_inputs.rda")
list2env(MODES.INPUTS, environment())
## GRID, MEAN.READS, SIZE, RHO, CHI, DESIGN, DEPTH.RATIO, SIZE.RATIO, EXPOSURE.CV, ALPHA, NJ, NI, PI1, N.MIX, SEED.BASE, MARGIN, CLASS.CHI

NUM.CORES <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = detectCores()))

## Job-array position. Each row is seeded by its own index inside power_modes_row(),
## so results are identical however the rows are split across tasks.
ARRAY.ID <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", unset = "1"))
N.ARRAY  <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_COUNT", unset = "1"))
OUT.FILE <- sprintf("power_modes_output_%dof%d.rda", ARRAY.ID, N.ARRAY)
## A finished task leaves its output file, so resubmitting the whole array only
## computes the tasks that are still missing.
if (file.exists(OUT.FILE)) { cat(sprintf("%s already exists, nothing to do\n", OUT.FILE)); quit(save = "no") }

CL <- makeCluster(NUM.CORES, type = "FORK")

## The rows of this task, dealt out round-robin over the array
MY.ROWS <- which((seq_len(nrow(GRID)) - 1L) %% N.ARRAY == ARRAY.ID - 1L)

cat(sprintf("power modes grid start: array task %d of %d, %d rows (each covering %d SIZE.RATIO values, cis and trans), NJ=%d, NI=%d, PI1=%.2f, %d cores\n",
            ARRAY.ID, N.ARRAY, length(MY.ROWS), length(SIZE.RATIO), NJ, NI, PI1, NUM.CORES))
flush.console()
T0 <- Sys.time()
## power_modes_row() (R/functions_power.R): power of the cis and trans contrasts for one GRID row over the SIZE.RATIO sweep, applied over the rows in chunks
## with a progress line after each (par_chunks())
RESULTS.PART <- par_chunks(CL, MY.ROWS, power_modes_row, ALPHA = ALPHA, CHI = CHI, CLASS.CHI = CLASS.CHI, DEPTH.RATIO = DEPTH.RATIO, DESIGN = DESIGN,
                           EXPOSURE.CV = EXPOSURE.CV, GRID = GRID, MARGIN = MARGIN, MEAN.READS = MEAN.READS, N.MIX = N.MIX, NI = NI, NJ = NJ, PI1 = PI1,
                           RHO = RHO, SEED.BASE = SEED.BASE, SIZE = SIZE, SIZE.RATIO = SIZE.RATIO, unit = "rows")

ROWS.PART    <- MY.ROWS
KEY.PART     <- MODES.INPUTS
save(RESULTS.PART, ROWS.PART, KEY.PART, file = OUT.FILE)

cat(sprintf("power modes grid done: %d rows in %.1f min\n",
            length(RESULTS.PART), as.numeric(difftime(Sys.time(), T0, units = "mins"))))

stopCluster(CL)

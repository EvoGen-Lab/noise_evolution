###############################################################
### gene_pilot.R
### Reads the pilot inputs, runs the per-gene internal-pilot bootstrap (SEs of log mu, log phi, log kinetic balance and log burst size in the parents and
### the two hybrid alleles on all hybrid cells) on a FORK cluster, and saves the output. The same chunked FORK pattern as gene_boot.R, on the four undivided
### datasets, used only to set the cis/trans split fractions, never to test a gene.
###
### Inputs  : gene_pilot_inputs.rda  (PILOT.MATS, PILOT.EXPOS, PILOT.ETAS, PILOT.GENES, N.BOOT, SEED.BOOT, PILOT.KEY; PILOT.ETAS holds the split variance
###           of every hybrid cell for each allele and 0 for each parent, so every allele refit carries the library split correction)
### Output  : gene_pilot_output.rda  (PILOT.SE, one row per gene: bootstrap SEs of log mu, log phi, log kinetic balance and log burst size for the four
###           datasets, the fraction of replicates at a zero or failed dispersion in each (zero_<dataset>), and the bootstrap covariance of the two hybrid
###           alleles' estimates, which share their resampled cells; PILOT.KEY, the key of the inputs, which analysis.R checks)
###############################################################

library('parallel')

source("functions.R")
write_pkg_versions("gene_pilot")   # R and package versions of this job, compared with renv.lock by check_pkg_versions()

load("gene_pilot_inputs.rda")  # PILOT.MATS, PILOT.EXPOS, PILOT.ETAS, PILOT.GENES, N.BOOT, SEED.BOOT, PILOT.KEY

NUM.CORES <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = detectCores()))
CL <- makeCluster(NUM.CORES, type = "FORK")

cat(sprintf("pilot start: %d genes, B=%d, %d cores\n", length(PILOT.GENES), N.BOOT, NUM.CORES))
flush.console()
T0 <- Sys.time()
## One gene's bootstrap SEs of log mu, log phi, log kappa and log beta in the four datasets and the covariance of the two hybrid alleles, which share their
## resampled cells (pilot_split_se_one(), seeded by the gene's name, so results do not depend on chunking or core count); each allele refit subtracts the
## split bias of its resampled cells (PILOT.ETAS), as every other allele fit does. Section 2.1 pools them into the partition fractions.
PILOT.SE <- do.call(rbind, par_chunks(CL, PILOT.GENES, pilot_split_se_one, B = N.BOOT, expos = PILOT.EXPOS, mats = PILOT.MATS, etas = PILOT.ETAS, seed = SEED.BOOT,
                                      unit = "genes"))
save(PILOT.SE, PILOT.KEY, file = "gene_pilot_output.rda")

cat(sprintf("pilot done: %d genes in %.1f min\n", nrow(PILOT.SE), as.numeric(difftime(Sys.time(), T0, units = "mins"))))

stopCluster(CL)

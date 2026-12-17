###############################################################
### positive_selection.R
### SEL1: the selection on positive dispersion estimates (Methods: Contrasts and significance). A log2 contrast exists only where the estimates of its groups
### are positive, and the matched set needs phi > 0 in every contrast dataset, so near the Poisson boundary these keep the datasets whose estimates erred
### upward. Groups with smaller libraries or fewer cells, the hybrid alleles and above all the cis cells, reach zero more often and are kept more
### selectively, so the log2 contrasts can have a nonzero mean at equal true dispersions. SEL1 simulates genes with one per-genome rate and one dispersion
### in all four groups on the observed design (cell numbers, parental offsets, hybrid libraries and shares, the noise partition fraction chi_disp), fits
### them as the pipeline does, and reports per contrast (total, cis, trans, mid) the share defined, the mean log2 contrast where defined and where all six
### fits are positive, against zero, with Monte Carlo SEs, and the mean raw contrast with zeros kept (sel_task()).
### Needs the Section 1 or Section 2 checkpoint for the design (check_study_values(); stand-in pools otherwise). Runs locally; no cluster output.
### Writes results/checks/SEL1.rds and a row in summary.csv.
###############################################################
library(here); source(here("R", "setup.R")); source(here("R", "functions_checks.R"))
library(parallel)

CHECK.SCRIPT <- "analysis/checks/positive_selection.R"
CORES <- if (.Platform$OS.type == "windows") 1 else max(1, detectCores() - 1)   # mclapply forks, so Windows runs on one core
if (!exists("SEL1.R")) SEL1.R <- 300   # simulated datasets per setting
set.seed(SEED.SECTION + 63)

SV <- check_study_values()
SEL1.CHI <- if (is.null(SV$chi)) 0.3 else SV$chi[["disp"]]
cat(sprintf("SEL1: design from %s, chi_disp = %.3f\n", SV$pools$source, SEL1.CHI))
SEL1.TASKS <- expand.grid(Mbar = c(0.05, 0.1, 0.3, 1, 3), phi = c(0.01, 0.05, 0.2, 1))
SEL1.STREAMS <- check_streams(nrow(SEL1.TASKS), SEED.SECTION + 64)
t0 <- Sys.time()
SEL1 <- do.call(rbind, mclapply(seq_len(nrow(SEL1.TASKS)), sel_task, tasks = SEL1.TASKS, pools = SV$pools, chi = SEL1.CHI, R = SEL1.R, streams = SEL1.STREAMS,
                                mc.cores = CORES, mc.preschedule = FALSE))
cat(sprintf("SEL1 simulations: %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
SEL1$z_defined <- SEL1$mean_log2_defined / SEL1$mc_se_defined
SEL1$bias_over_sd <- SEL1$mean_log2_defined / SEL1$sd_log2_defined
print(SEL1[c("Mbar", "phi", "contrast", "share_defined", "share_all_positive", "mean_log2_defined", "mc_se_defined", "mean_log2_all_positive",
             "bias_over_sd", "mean_raw_all")], digits = 3, row.names = FALSE)

## per contrast, the setting with the largest mean log2 contrast where defined
SEL1.WORST <- do.call(rbind, lapply(split(SEL1, SEL1$contrast), function(d) d[which.max(abs(d$mean_log2_defined)), ]))
check_save("SEL1", list(table = SEL1, worst = SEL1.WORST, chi = SEL1.CHI, design = SV$pools$source), "run",
           headline = c(with(SEL1.WORST, sprintf("%s: largest |mean log2 contrast| where defined %.3f (z %.1f, %.2f SD) at Mbar %g, phi %g, share defined %.2f",
                                                 contrast, mean_log2_defined, z_defined, bias_over_sd, Mbar, phi, share_defined)),
                        sprintf("dispersion margin log2(1.15) = %.3f", log2(1.15))),
           mc_error = sprintf("%d datasets per setting; mc_se per row", SEL1.R), script = CHECK.SCRIPT)

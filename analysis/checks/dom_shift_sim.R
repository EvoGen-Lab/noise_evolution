###############################################################
### dom_shift_sim.R
### DOM2: the remaining bias of the dominance contrast Delta_dom (mid) of the log2 mean and the log2 dispersion, simulated through the pipeline's own route
### (Notes for revision: "Simulate known depths, library splits, means, and dispersions through the full pipeline to test the remaining bias of the
### dominance contrasts"). DOM1 (analysis/doc_checks.R, dominance_bias_cell()) measures the bias of every contrast on all-cell fits at fixed means and
### dispersions; DOM2 builds on the same generator (sim_design(), sim_hybrid_dataset()) and follows analysis.R Sections 2 and 2.3 instead:
###   1. Design: the observed depths and cell numbers (Section 2 checkpoint, else Section 1, else stand-in pools), each hybrid library split binomially between
###      the genomes at the observed share, D the median library over all cells, each allele offset by its own genome's library, the hybrid cells in depth
###      order and partitioned at chi_mean and chi_disp (SPLIT.FRAC of the Section 2 checkpoint, else 0.5).
###   2. Genes: a genome of DOM2.G genes per experiment with the study's parental means and dispersions (gene_mu_phi_table.R, else the Section 2 fits, else a
###      generator spanning mean counts 0.125 to 64 per cell), in three classes (DOM2.CLASS.SHARE): conserved (equal parental dispersions), no dominance (each
###      allele at its parent's values) and dominance (the alleles moved from their parents); every hybrid-allele dispersion carries a planted shared shift
###      log2 Xi = a + b log2 mu_H (scenario "none": no shift; "line": the Section 2 line DOM.SHIFT.COEF, else 1.5 - 0.23 log2 mu_H, of the size MID6 found).
###   3. Estimates: the pipeline's NB fits with the library split correction, the contrasts of .mode_contrasts(), Delta_dom of log2 phi on the trans cells of
###      the dispersion partition and of log2 mu on those of the mean partition, log2 mu_H from the allele means on all hybrid cells, and DOM2.B bootstrap
###      replicates for the sign and equivalence tests of the total and trans log2 dispersion contrasts (dom_sim_task()).
###   4. The shift, per experiment as Section 2.3 fits it: calibrators with both equivalence tests significant after BH across genes (margin CLASS.MARGIN of
###      the dispersion, else log2(1.15)), the bisquare line of dom_shift_curve(extend = TRUE), and for comparison the line on non-significant calibrators held
###      at its end values (dom_sim_summary()).
### Reported, per scenario and decile of the estimated log2 mu_H, for all genes, the genes without dominance and the genes with dominance: the mean error of
### Delta_dom of log2 phi before the scaling (against the true Delta_dom, shift included) and after it (against the true Delta_dom beyond the planted shift,
### zero for the genes without dominance), with the equivalent and the non-significant calibrators' lines, and of Delta_dom of log2 mu (no shift), each with
### its Monte Carlo SE over the experiments; per experiment the calibrator count and the fitted against the planted line.
### Blocks (DOM2.RUN): INPUTS writes dom_shift_sim_inputs.rda for the cluster array (cluster/scripts/dom_shift_sim_grid.R, cluster/submit/dom_shift_sim.sub);
### LOCAL runs a reduced design here (DOM2_local, status "reduced"); MERGE reads the array outputs, checks their key (DOM2.KEY), and writes DOM2,
### results/checks/DOM2_deciles.csv, DOM2_lines.csv and figures/extra/check_DOM2_dom_shift.pdf. Needs no checkpoint; uses them when present.
###############################################################
library(here); source(here("R", "setup.R")); source(here("R", "functions_checks.R"))
library(parallel)

CHECK.SCRIPT <- "analysis/checks/dom_shift_sim.R"
CORES        <- if (.Platform$OS.type == "windows") 1 else max(1, detectCores() - 1)   # mclapply forks, so Windows runs on one core
SEED.DOM2    <- 9300
## Settings; a value set before sourcing this script is kept, so a run can select blocks or sizes.
if (!exists("DOM2.RUN"))        DOM2.RUN        <- c("INPUTS", "LOCAL", "MERGE")
if (!exists("DOM2.G"))          DOM2.G          <- 1500   # genes per experiment
if (!exists("DOM2.R"))          DOM2.R          <- 10     # experiments per scenario (the Monte Carlo SE of a decile is over experiments)
if (!exists("DOM2.B"))          DOM2.B          <- 499    # bootstrap replicates per gene (the smallest equivalence p-value 1 / 500)
if (!exists("DOM2.BLOCK"))      DOM2.BLOCK      <- 100    # genes per array task
if (!exists("DOM2.LOCAL.G"))    DOM2.LOCAL.G    <- 300
if (!exists("DOM2.LOCAL.R"))    DOM2.LOCAL.R    <- 3
if (!exists("DOM2.LOCAL.B"))    DOM2.LOCAL.B    <- 199
if (!exists("DOM2.LOCAL.SCEN")) DOM2.LOCAL.SCEN <- "line_gamma"
set.seed(SEED.SECTION + 48)

## ---- The study's values: design, gene values, partition fractions, margin, intrinsic fraction and shift ----
STUDY <- check_study_values()
DOM2.CHI    <- if (is.null(STUDY$chi)) c(mean = 0.5, disp = 0.5) else STUDY$chi[c("mean", "disp")]
DOM2.MARGIN <- if (is.null(STUDY$margin)) log2(1.15) else STUDY$margin
DOM2.OMEGA  <- if (is.null(STUDY$omega)) 0.5 else STUDY$omega
DOM2.XI     <- if (is.null(STUDY$shift)) c(intercept = 1.5, slope = -0.23) else STUDY$shift
DOM2.CLASS.SHARE <- c(conserved = 0.3, none = 0.3, dominance = 0.4)
DOM2.SCEN <- data.frame(scenario = c("line_gamma", "none_gamma", "line_lognormal", "line_bimodal"), family = c("gamma", "gamma", "lognormal", "bimodal"),
                        xi_a = c(DOM2.XI[["intercept"]], 0, DOM2.XI[["intercept"]], DOM2.XI[["intercept"]]), xi_b = c(DOM2.XI[["slope"]], 0, DOM2.XI[["slope"]], DOM2.XI[["slope"]]),
                        stringsAsFactors = FALSE)
cat(sprintf("DOM2: design %s (Pc %d, Pe %d, hybrid %d cells), genes from %s, chi_mean %.3f, chi_disp %.3f, margin %.4f, omega %.2f, planted line %.2f %+.3f log2 mu_H\n",
            STUDY$pools$source, length(STUDY$pools$O_Pc), length(STUDY$pools$O_Pe), length(STUDY$pools$S), STUDY$genes_source, DOM2.CHI[["mean"]], DOM2.CHI[["disp"]],
            DOM2.MARGIN, DOM2.OMEGA, DOM2.XI[["intercept"]], DOM2.XI[["slope"]]))

## ---- The tasks: scenario x experiment x gene block, each with its own stream; every experiment has its own stream for its design and gene values ----
DOM2.EXP <- expand.grid(experiment = seq_len(DOM2.R), scenario = DOM2.SCEN$scenario, stringsAsFactors = FALSE)
DOM2.EXP$exp_id <- seq_len(nrow(DOM2.EXP))
DOM2.TASKS <- do.call(rbind, lapply(seq_len(nrow(DOM2.EXP)), function(k) data.frame(scenario = DOM2.EXP$scenario[k], exp_id = DOM2.EXP$exp_id[k],
                                     gene_from = seq(1, DOM2.G, by = DOM2.BLOCK), gene_to = pmin(seq(1, DOM2.G, by = DOM2.BLOCK) + DOM2.BLOCK - 1, DOM2.G), stringsAsFactors = FALSE)))
DOM2.TASKS$task <- seq_len(nrow(DOM2.TASKS))
DOM2.SET <- list(scen = DOM2.SCEN, pools = STUDY$pools, genes = STUDY$genes, G = DOM2.G, B = DOM2.B, chi = DOM2.CHI, margin = DOM2.MARGIN, omega = DOM2.OMEGA,
                 class_share = DOM2.CLASS.SHARE, exp_streams = check_streams(nrow(DOM2.EXP), SEED.DOM2))
DOM2.STREAMS <- check_streams(nrow(DOM2.TASKS), SEED.DOM2 + 1)
## The key of the inputs, echoed by every array task and checked by MERGE (check_cluster_key()).
DOM2.KEY <- list(tasks = DOM2.TASKS, scen = DOM2.SCEN, G = DOM2.G, B = DOM2.B, chi = DOM2.CHI, margin = DOM2.MARGIN, omega = DOM2.OMEGA, class_share = DOM2.CLASS.SHARE,
                 cells = c(Pc = length(STUDY$pools$O_Pc), Pe = length(STUDY$pools$O_Pe), H = length(STUDY$pools$S)), design = STUDY$pools$source,
                 genes = STUDY$genes_source, seed = SEED.DOM2)

if ("INPUTS" %in% DOM2.RUN) {
  save(DOM2.TASKS, DOM2.SET, DOM2.STREAMS, DOM2.KEY, file = file.path(INPUT.DIR, "dom_shift_sim_inputs.rda"))
  cat(sprintf("Saved dom_shift_sim_inputs.rda: %d tasks (%d scenarios x %d experiments x %d genes), B = %d\n", nrow(DOM2.TASKS), nrow(DOM2.SCEN), DOM2.R, DOM2.G, DOM2.B))
}

rm(STUDY)

## ---- Reduced local run ----
if ("LOCAL" %in% DOM2.RUN) {
  LOC.SET <- DOM2.SET; LOC.SET$G <- DOM2.LOCAL.G; LOC.SET$B <- DOM2.LOCAL.B; LOC.SET$scen <- DOM2.SCEN[DOM2.SCEN$scenario %in% DOM2.LOCAL.SCEN, ]
  LOC.EXP <- expand.grid(experiment = seq_len(DOM2.LOCAL.R), scenario = LOC.SET$scen$scenario, stringsAsFactors = FALSE)
  LOC.SET$exp_streams <- check_streams(nrow(LOC.EXP), SEED.DOM2 + 2)
  LOC.TASKS <- do.call(rbind, lapply(seq_len(nrow(LOC.EXP)), function(k) data.frame(scenario = LOC.EXP$scenario[k], exp_id = k,
                                      gene_from = seq(1, LOC.SET$G, by = 50), gene_to = pmin(seq(1, LOC.SET$G, by = 50) + 49, LOC.SET$G), stringsAsFactors = FALSE)))
  t0 <- Sys.time()
  DOM2.LOCAL <- do.call(rbind, mclapply(seq_len(nrow(LOC.TASKS)), dom_sim_task, tasks = LOC.TASKS, set = LOC.SET, streams = check_streams(nrow(LOC.TASKS), SEED.DOM2 + 3),
                                        mc.cores = CORES, mc.preschedule = FALSE))
  cat(sprintf("DOM2 local: %d experiments x %d genes, B = %d, in %.1f min\n", nrow(LOC.EXP), LOC.SET$G, LOC.SET$B, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  DOM2.LOCAL.SUM <- dom_sim_summary(DOM2.LOCAL)
  print(DOM2.LOCAL.SUM$lines, digits = 3, row.names = FALSE)
  print(DOM2.LOCAL.SUM$deciles[DOM2.LOCAL.SUM$deciles$genes_set == "no_dominance", c("scenario", "decile", "quantity", "genes", "lmuH_from", "lmuH_to", "bias", "bias_se", "median_error")],
        digits = 3, row.names = FALSE)
  check_save("DOM2_local", list(deciles = DOM2.LOCAL.SUM$deciles, lines = DOM2.LOCAL.SUM$lines, settings = LOC.SET[c("scen", "G", "B", "chi", "margin", "omega", "class_share")]),
             "reduced", headline = dom_sim_headline(DOM2.LOCAL.SUM),
             mc_error = sprintf("SE over %d experiments per decile (over genes when fewer than 3); %d genes per experiment, %d replicates per gene", DOM2.LOCAL.R, LOC.SET$G, LOC.SET$B),
             script = CHECK.SCRIPT)
}

## ---- The array outputs ----
if ("MERGE" %in% DOM2.RUN) {
  DOM2.FILES <- list.files(OUTPUT.DIR, "^dom_shift_sim_output_[0-9]+of[0-9]+\\.rda$", full.names = TRUE)
  if (!length(DOM2.FILES)) {
    check_save("DOM2", NULL, "not run", headline = "no dom_shift_sim_output files in OUTPUT.DIR (cluster job pending)", script = CHECK.SCRIPT)
  } else {
    DOM2.GENES <- list()
    for (f in DOM2.FILES) { e <- new.env(); load(f, envir = e)
      check_cluster_key(e$DOM2.KEY.PART, DOM2.KEY, basename(f), "cluster/scripts/dom_shift_sim_grid.R"); DOM2.GENES[[f]] <- e$DOM2.PART }
    DOM2.GENES <- do.call(rbind, DOM2.GENES); rownames(DOM2.GENES) <- NULL
    stopifnot("dom_shift_sim outputs do not cover every task of the inputs" = setequal(unique(DOM2.GENES$task), DOM2.TASKS$task),
              "dom_shift_sim outputs hold a gene twice" = !anyDuplicated(DOM2.GENES[, c("task", "gene")]))
    DOM2.SUM <- dom_sim_summary(DOM2.GENES)
    write.csv(DOM2.SUM$deciles, file.path(CHECK.DIR, "DOM2_deciles.csv"), row.names = FALSE)
    write.csv(DOM2.SUM$lines, file.path(CHECK.DIR, "DOM2_lines.csv"), row.names = FALSE)
    check_save("DOM2", list(deciles = DOM2.SUM$deciles, lines = DOM2.SUM$lines, settings = DOM2.SET[c("scen", "G", "B", "chi", "margin", "omega", "class_share")]),
               "run", headline = dom_sim_headline(DOM2.SUM),
               mc_error = sprintf("SE over %d experiments per decile; %d genes per experiment, %d replicates per gene", DOM2.R, DOM2.G, DOM2.B), script = CHECK.SCRIPT)

    ## Figure (figures/extra/check_DOM2_dom_shift.pdf): one row per scenario; columns: Delta_dom of log2 phi before the scaling, after it (equivalent
    ## calibrators' line), after it (non-significant calibrators' line), and Delta_dom of log2 mu. Mean error by decile of log2 mu_H with +-2 SE bars, black
    ## for the genes without dominance and grey for the genes with dominance; zero dashed.
    QN <- c(disp_before = "log2 phi, before the shift", disp_after = "log2 phi, after (equivalent)", disp_after_nonsig = "log2 phi, after (non-significant)", mean = "log2 mu")
    SN <- unique(DOM2.SUM$deciles$scenario)
    fig_pdf("extra/check_DOM2_dom_shift.pdf", 2.8 * length(QN), 2.6 * length(SN) + 0.4)
    par(mfrow = c(length(SN), length(QN)), mar = c(3.6, 3.8, 2.2, 0.6), mgp = c(2.1, 0.6, 0), cex.axis = 0.8)
    for (sn in SN) for (q in names(QN)) {
      d <- DOM2.SUM$deciles[DOM2.SUM$deciles$scenario == sn & DOM2.SUM$deciles$quantity == q & DOM2.SUM$deciles$genes_set != "all", ]
      yl <- range(c(0, d$bias - 2 * d$bias_se, d$bias + 2 * d$bias_se), na.rm = TRUE)
      plot(NA, xlim = c(0.5, 10.5), ylim = yl, xlab = "decile of log2 mu_H", ylab = "mean error of Delta_dom", main = sprintf("%s: %s", sn, QN[[q]]), cex.main = 0.8, las = 1)
      abline(h = 0, lty = 2, col = COLOR.GREY[["mid"]])
      for (st in c("dominance", "no_dominance")) { s <- d[d$genes_set == st & is.finite(d$bias), ]; cl <- if (st == "no_dominance") COLOR.ACCENT else COLOR.GREY[["mid"]]
        x <- s$decile + if (st == "no_dominance") -0.12 else 0.12
        segments(x, s$bias - 2 * s$bias_se, x, s$bias + 2 * s$bias_se, col = cl); points(x, s$bias, pch = 16, col = cl, cex = 0.8) }
    }
    dev.off()
  }
}

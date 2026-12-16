###############################################################
### sim_functions_check.R
### Unit checks of the simulation functions added for P1 (the mean and leak cells), DOM2 and MD1 in R/functions_checks.R, on small synthetic inputs:
###   check_design_pools() from the Section 1 count matrices against library_offsets(); check_study_values() without checkpoints; depth_order_design();
###   sign_boot_stats() (the log2 mean statistics) and sign_boot_cell() (a grid without the new columns runs as gamma with no mean effect, and a mean effect
###   sets the true mean contrasts); dom_sim_task() (blocks of one experiment rebuild the same experiment, true Delta_dom of a gene without dominance is the
###   planted shift alone); dom_sim_summary() (a planted line on calibrators is recovered and leaves no bias after the shift); mean_disp_cor_stats() (the
###   contrasts are the differences of the group values, the arms match MD1.ARMS).
### Sources only R/functions.R and R/functions_checks.R and stops at the first failed check.
###############################################################
library(here); source(here("R", "functions.R")); source(here("R", "functions_checks.R"))

## ---- check_design_pools() from the Section 1 matrices, and check_study_values() without checkpoints ----
local({
  set.seed(1)
  e <- new.env()
  e$MIX.SC <- matrix(rpois(40 * 30, 3), 40); e$MIX.SE <- matrix(rpois(40 * 25, 2), 40); e$HYB.SC <- matrix(rpois(40 * 50, 2), 40); e$HYB.SE <- matrix(rpois(40 * 50, 2), 40)
  p <- check_design_pools(env = e)
  o <- library_offsets(colSums(e$MIX.SC), colSums(e$MIX.SE), colSums(e$HYB.SC), colSums(e$HYB.SE))
  stopifnot(p$source == "observed (Section 1)", isTRUE(all.equal(p$O_Pc, unname(o$expos$Pc))), isTRUE(all.equal(p$S, unname(o$H))),
            isTRUE(all.equal(p$O_H, unname(o$expos$Hc))), isTRUE(all.equal(p$L, unname(colSums(e$HYB.SC) + colSums(e$HYB.SE)))), p$var_s >= 0)
  sv <- check_study_values(ckpt1 = tempfile(), ckpt2 = tempfile(), table = tempfile())
  stopifnot(sv$pools$source == "stand-in", is.null(sv$genes), is.null(sv$chi), is.null(sv$omega), is.null(sv$shift), is.null(sv$margin))
})
cat("check_design_pools(), check_study_values(): ok\n")

## ---- depth_order_design() ----
local({
  set.seed(2)
  ds <- depth_order_design(sim_design(check_design_pools(new.env(), n_stand = c(Pc = 50, Pe = 50, H = 80))))
  stopifnot(!is.unsorted(rev(ds$L)), isTRUE(all.equal(ds$O_Hc, ds$S * ds$shat)), isTRUE(all.equal(ds$eta$Hc, split_eta(ds$shat, ds$L)$Hc)))
})
cat("depth_order_design(): ok\n")

## ---- sign_boot_stats() and sign_boot_cell() ----
local({
  f <- cbind(mu = c(Pc = 4, Pe = 1, Hcc = 2, Hec = 1, Hct = 2, Het = 2), phi = c(Pc = 0.2, Pe = 0.2, Hcc = 0.1, Hec = 0.4, Hct = 0, Het = 0.1))
  s <- sign_boot_stats(f)
  stopifnot(length(s) == 27, identical(names(s), SIGN.BOOT.STATS), s[["total.mean.log2"]] == 2, s[["cis.mean.log2"]] == 1, s[["trans.mean.log2"]] == 2,
            s[["cis.phi.log2"]] == -2, s[["trans.phi.log2"]] == Inf, is.na(s[["trans.alpha.log2"]]) || is.infinite(s[["trans.alpha.log2"]]))
  pools <- list(O_Pc = exp(seq(-0.5, 0.5, length.out = 200)), O_Pe = exp(seq(-0.4, 0.6, length.out = 200)), O_H = exp(seq(-1, 0, length.out = 200)))
  g0 <- data.frame(N = 60, mean = 2, phi = 0.2, ratio = 1, target = "none", R = 10, task = 1)
  g1 <- transform(g0, family = "gamma", mean_ratio = 1, mean_target = "none", stringsAsFactors = FALSE)
  st <- check_streams(1, 5)
  a <- sign_boot_cell(1, g0, pools, 20, streams = st); b <- sign_boot_cell(1, g1, pools, 20, streams = st)
  stopifnot(isTRUE(all.equal(a, b)), nrow(a) == 27, all(a$truth == 0))
  g2 <- transform(g1, mean_ratio = 2, mean_target = "cis")
  c2 <- sign_boot_cell(1, g2, pools, 20, streams = st)
  tr <- setNames(c2$truth, paste(c2$contrast, c2$quantity, c2$scale, sep = "."))
  stopifnot(isTRUE(all.equal(unname(tr[c("cis.mean.log2", "trans.mean.log2", "total.mean.log2", "cis.phi.log2", "trans.phi.raw", "cis.beta.log2")]), c(1, -1, 0, 0, 0, 1))))
})
cat("sign_boot_stats(), sign_boot_cell(): ok\n")

## ---- dom_sim_task() ----
local({
  set.seed(3)
  scen <- data.frame(scenario = "s", family = "gamma", xi_a = 1, xi_b = -0.2, stringsAsFactors = FALSE)
  set <- list(scen = scen, pools = check_design_pools(new.env(), n_stand = c(Pc = 150, Pe = 150, H = 200)), genes = NULL, G = 20, B = 20,
              chi = c(mean = 0.5, disp = 0.4), margin = log2(1.15), omega = 0.5, class_share = c(conserved = 0.4, none = 0.3, dominance = 0.3), exp_streams = check_streams(1, 7))
  tasks <- data.frame(scenario = "s", exp_id = 1, gene_from = c(1, 11, 1), gene_to = c(10, 20, 20))
  st <- check_streams(3, 8)
  a <- rbind(dom_sim_task(1, tasks, set, st), dom_sim_task(2, tasks, set, st)); b <- dom_sim_task(3, tasks, set, st)
  stopifnot(identical(a$gene, b$gene), isTRUE(all.equal(a$lmuH_true, b$lmuH_true)), isTRUE(all.equal(a$ddisp_true, b$ddisp_true)), isTRUE(all.equal(a$lxi_true, 1 - 0.2 * a$lmuH_true)))
  nd <- a$dominance == 0
  stopifnot(any(nd), isTRUE(all.equal(a$ddisp_true[nd], a$lxi_true[nd])), all(abs(a$dmean_true[nd]) < 1e-12),
            all(is.na(a$pe_trans) | (a$pe_trans > 0 & a$pe_trans <= 1)), all(is.na(a$ddisp_hat) == is.na(a$trans_hat)))
})
cat("dom_sim_task(): ok\n")

## ---- dom_sim_summary(): a planted line on calibrators is recovered ----
local({
  set.seed(4)
  n <- 400; x <- runif(n, -2, 6); lxi <- 1.2 - 0.25 * x; dom <- rep(0:1, each = n / 2); dd <- dom * rnorm(n, 0, 0.5)
  tab <- data.frame(scenario = "s", task = 1, experiment = rep(1:2, n / 2), gene = seq_len(n), dominance = dom, lmuH_true = x, dmean_true = 0, ddisp_true = lxi + dd,
                    lxi_true = lxi, lmuH_hat = x, dmean_hat = 0, ddisp_hat = lxi + dd + rnorm(n, 0, 0.02), total_hat = 0, trans_hat = 0,
                    p_total = 1, p_trans = 1, pe_total = ifelse(dom == 0, 1e-4, 0.9), pe_trans = ifelse(dom == 0, 1e-4, 0.9))
  sm <- dom_sim_summary(tab, n_dec = 5)
  stopifnot(nrow(sm$lines) == 2, all(sm$lines$calibrators == n / 4), all(sm$lines$calibrators_dominance == 0), all(abs(sm$lines$intercept - 1.2) < 0.02),
            all(abs(sm$lines$slope + 0.25) < 0.01), all(abs(sm$genes$err_disp_after) < 0.1))
  d <- sm$deciles[sm$deciles$quantity == "disp_after" & sm$deciles$genes_set == "all", ]
  stopifnot(nrow(d) == 5, all(abs(d$bias) < 0.01), all(d$experiments == 2), all(d$se_source == "genes"))
  stopifnot(length(dom_sim_headline(sm)) == 5)
})
cat("dom_sim_summary(), dom_sim_headline(): ok\n")

## ---- mean_disp_cor_stats(): contrasts are differences of the group values; the arms match MD1.ARMS ----
local({
  set.seed(5)
  ds <- depth_order_design(sim_design(check_design_pools(new.env(), n_stand = c(Pc = 120, Pe = 120, H = 160))))
  x <- sim_hybrid_dataset(ds, mu = c(Pc = 3, Pe = 3, Hc = 3, He = 3), phi = c(Pc = 0.3, Pe = 0.3, Hc = 0.3, He = 0.3))
  nH <- length(ds$S); m <- split_indices_by_depth(nH, 0.5); n <- split_indices_by_depth(nH, 0.4); hA <- seq_len(nH) %% 2 == 0
  cells <- list(Pc = 1:120, Pe = 1:120, PcA = 1:60, PcB = 61:120, PeA = 1:60, PeB = 61:120, mc = m$c, mt = m$t, nc = n$c, nt = n$t, kc = n$c, kt = n$t, zc = m$c, zt = m$t,
                ncA = n$c[hA[n$c]], ncB = n$c[!hA[n$c]], ntA = n$t[hA[n$t]], ntB = n$t[!hA[n$t]])
  s <- mean_disp_cor_stats(x, cells)
  stopifnot(setequal(unique(sub("\\.(mean|disp)$", "", names(s))), unlist(Map(function(a, l) paste(a, l, sep = "."), names(MD1.ARMS), MD1.ARMS))))
  lm2 <- function(k, ix) log2(sum(x$y[[k]][ix]) / sum(x$O[[k]][ix]))
  ld2 <- function(k, ix) log2(fit_dispersion(x$y[[k]][ix], x$O[[k]][ix], if (k %in% c("Hc", "He")) x$eta[[k]][ix] else 0)[["disp"]])
  stopifnot(isTRUE(all.equal(s[["partitions.cis.mean"]], lm2("Hc", m$c) - lm2("He", m$c))), isTRUE(all.equal(s[["partitions.cis.disp"]], ld2("Hc", n$c) - ld2("He", n$c))),
            isTRUE(all.equal(s[["kbal.Hc.disp"]], ld2("Hc", n$c))), isTRUE(all.equal(s[["same.total.mean"]], lm2("Pc", 1:120) - lm2("Pe", 1:120))),
            isTRUE(all.equal(s[["disjoint.trans.disp"]], (ld2("Pc", 61:120) - ld2("Pe", 61:120)) - (ld2("Hc", cells$ntB) - ld2("He", cells$ntB)))))
})
cat("mean_disp_cor_stats(): ok\nAll simulation-function checks passed.\n")

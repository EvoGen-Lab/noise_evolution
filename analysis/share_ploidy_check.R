###############################################################
### share_ploidy_check.R
### Local simulation check of ploidy_components() against the model of Methods Appendix D on the allele libraries of Hybrid allele offsets.
### Hybrid cells have a latent transcriptome share s_i, a hybrid library L_H (small, so the allele offsets vary widely) and an observed Sc library
### L_Hc ~ Binomial(L_H, s_i); each allele is offset by its own library over D, and its counts follow that observed library (given its allele library a count
### is binomial within it). Each gene has per-genome rates, a shared extrinsic deviation v (variance sigma2_v) and private intrinsic deviations q_c, q_e
### (variance sigma2_q), all shifted exponentials with mean zero; counts are Poisson. The estimators recover sigma2_v, sigma2_q, c_share and the ploidy shifts
### Lambda and Lambda_raw with no split correction.
### Needs   : R/functions.R. Writes nothing; stops with an error when a check fails.
###############################################################
suppressWarnings(suppressMessages(source("R/functions.R")))
set.seed(7)
N <- 400000; D <- 300
sbar <- 0.5024; var_s <- 4e-4
k <- sbar * (1 - sbar) / var_s - 1; si <- rbeta(N, sbar * k, (1 - sbar) * k)
L <- pmax(rpois(N, 300 * rlnorm(N, 0, 0.3)), 20)                      # small hybrid libraries, so the binomial split moves the allele offsets widely
Lc <- pmin(pmax(rbinom(N, L, si), 1), L - 1)
oc <- Lc / D; oe <- (L - Lc) / D                                       # allele offsets L_Hc / D and L_He / D
shexp <- function(v) sqrt(v) * (rexp(N) - 1)                           # shifted exponential, mean 0, variance v
genes <- data.frame(mu_c = c(3, 6, 12), mu_e = c(3, 2, 20), sv = c(0.10, 0.3, 0.05), sq = c(0.30, 0.1, 0.4))
Yc <- Ye <- matrix(0, nrow(genes), N); truth <- list()
for (g in seq_len(nrow(genes))) {
  v <- shexp(genes$sv[g]); ac <- 1 + v + shexp(genes$sq[g]); ae <- 1 + v + shexp(genes$sq[g])
  Yc[g, ] <- rpois(N, oc * genes$mu_c[g] * ac); Ye[g, ] <- rpois(N, oe * genes$mu_e[g] * ae)
  c_share <- sum(oc) * genes$mu_c[g] / (sum(oc) * genes$mu_c[g] + sum(oe) * genes$mu_e[g]); wsq <- c_share^2 + (1 - c_share)^2
  truth[[g]] <- c(c_share = c_share, Lambda = log2((genes$sv[g] + genes$sq[g]) / (genes$sv[g] + wsq * genes$sq[g])), Lambda_raw = (1 - wsq) * genes$sq[g])
}
tr <- do.call(rbind, truth)
pc <- ploidy_components(Yc, Ye, oc, oe)
stopifnot(all(abs(pc$sigma2_v - genes$sv) < 0.01), all(abs(pc$sigma2_q - genes$sq) < 0.01), all(abs(pc$c_share - tr[, "c_share"]) < 0.002),
          all(abs(pc$Lambda - tr[, "Lambda"]) < 0.02), all(abs(pc$Lambda_raw - tr[, "Lambda_raw"]) < 0.01), all(pc$good))
## within_between_decomp(): with no true between-cluster variance the between-cluster term is unbiased (mean within 4 SE of zero), because each cluster
## mean's sampling noise is subtracted only in the share (1 - w_c) that does not cancel against the grand mean
local({
  G <- 1500; cl <- rep(1:2, each = 60); ex <- rgamma(120, 5, 5)
  y <- matrix(rpois(G * 120, 5 * rgamma(G * 120, 1 / 0.3, 1 / 0.3) * rep(ex, each = G)), G, dimnames = list(paste0("g", 1:G), NULL))
  vb <- within_between_decomp(y, ex, cl)$table$var_between
  stopifnot(abs(mean(vb)) < 4 * sd(vb) / sqrt(G))
})
cat("ploidy checks passed\n")

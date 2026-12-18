# Statistical Methods

This file is the repository copy of the Statistical Methods doc (https://claude.ai/artifact/76UUgMeP9KaXjjcBGwMQa7), exported on December 17, 2026, without its Notes for revision tab. Edit the doc, not this file, and export again.

Nov 5, 2026 · @Brian Patrick Ha Metzger

## Notation

The experiment contained two samples. The first pooled cells of the two parental species, *S. cerevisiae* (Pc) and *S. eubayanus* (Pe). The second contained cells of their F1 hybrid, with reads assigned to the *S. cerevisiae* allele (Hc) or the *S. eubayanus* allele (He) of each gene. H refers to the hybrid as a whole. These four groups, Pc, Pe, Hc, and He, are indexed by r, and cells within a group by i. Each gene was fitted separately, so the gene index g is omitted unless needed.

Lowercase letters denote latent variables and observed values. The matching uppercase letters denote the corresponding random variables, fixed quantities calculated from the data, and expectations built from parameters. A hat marks an estimate of a latent variable or parameter, a tilde an intermediate or comparison estimator, and a star an estimate before correction.

## Cell and gene filtering

Before fitting negative binomial models, we excluded putative multiplets, dying cells, cells with insufficient sequencing depth, and hybrid cells with atypical allelic composition. We also excluded genes with insufficient counts for dispersion estimation. We did not impose an upper limit on library size alone.

**Species assignment in the parental sample.** The two parental species were pooled before droplet capture. To distinguish putative cross-species multiplets from singlets containing ambient RNA, we excluded barcodes for which more than 0.5% of reads mapped to the minority species. We assigned each remaining barcode to the majority species and discarded reads mapping to the other species.

**Allelic composition of hybrid cells.** We excluded hybrid barcodes with reads mapping exclusively to one parental genome. Among the remaining barcodes, we identified outliers in the fraction of reads assigned to *S. cerevisiae*, accounting for the greater sampling variance of this fraction at lower sequencing depths. Let L\_Hi be the total library size of hybrid cell i, ŝ\_i = L\_Hci/L\_Hi its *S. cerevisiae* read fraction, and s₀ the population median of ŝ\_i. We approximated the binomial sampling variance v\_i of the logit-transformed fraction by:

```latex
v_i = \frac{1}{L_{\mathrm{H}i}\,s_0(1-s_0)}
```

We estimated σ²\_ex, the variance in excess of binomial sampling, by subtracting the median of v\_i from the squared median absolute deviation (MAD, scaled by 1.4826 to estimate a standard deviation) of the logit-transformed fractions, and set it to zero when this difference was negative:

```latex
\sigma^2_{\mathrm{ex}} = \operatorname{MAD}\left[\operatorname{logit}(\hat{s}_i)\right]^2 - \operatorname{median}_i(v_i)
```

We excluded cells for which:

```latex
\left|\operatorname{logit}(\hat{s}_i) - \operatorname{logit}(s_0)\right| > 5\sqrt{v_i + \sigma^2_{\mathrm{ex}}}
```

**Mitochondrial content and sequencing depth.** Loss of cytoplasmic RNA in dying cells can increase the mitochondrial read fraction while reducing total library size. To distinguish this pattern from elevated mitochondrial expression in respiring cells, we classified a cell as dying if its logit-transformed mitochondrial read fraction exceeded the median by more than 5 MAD and its library size was below the median.

We excluded these cells, along with cells whose log₁₀-transformed library size fell more than 3 MAD below the median or whose library contained fewer than 500 reads. For hybrid cells, we applied a single filtering decision to both parental alleles. We excluded mitochondrial reads from all subsequent analyses.&#32;

**Multiplet detection.** Multiplets comprising cells of the same species can escape detection by species composition. We therefore combined two measures of library complexity with an expression-based estimate of doublet probability. We flagged library size and the number of detected genes separately when their respective log₁₀-transformed values exceeded the median by more than 4 MAD.

To estimate doublet probabilities, we simulated doublets by summing the gene counts of randomly paired cells from the same sample (Wolock et al. 2019). We projected observed and simulated cells jointly onto the first 15 principal components computed from the 1,000 most variable genes. For each observed cell, we calculated the fraction of simulated doublets among its nearest neighbours and compared this fraction with that expected under random mixing to obtain a doublet likelihood ratio.

We estimated the prior doublet probability, π, from the frequency of cross-species barcodes in the pooled parental sample. Under random pairing, the probability that a doublet contains one cell of each species is 2f\_c(1 − f\_c), where f\_c is the proportion of *S. cerevisiae* cells in the parental sample. Thus, if f\_cross is the fraction of all parental barcodes classified as cross-species multiplets, the estimated doublet rate is:

```latex
\pi = \frac{f_{\mathrm{cross}}}{2f_c(1-f_c)}
```

We constrained π to the interval \[0.01, 0.40\] to remain within the supported range of the scoring procedure. Assuming comparable droplet loading across samples, we used the same prior for the hybrid sample. We combined this prior with each cell’s likelihood ratio to obtain its posterior doublet probability.

We excluded cells that met either of the following criteria:

- Both library size and the number of detected genes exceeded their respective thresholds.
- At least one of these measures exceeded its threshold and the posterior doublet probability was at least 0.5.

This rule retained cells with large libraries but otherwise typical gene counts and low doublet probabilities, including potentially large G2 cells. To evaluate the sensitivity of the count-based criteria, we report, across a range of thresholds, the fraction of cross-species barcodes exceeding both thresholds and the corresponding fraction of cells excluded.

**Gene filtering.** We defined gene informativeness separately for each of the four groups (Pc, Pe, Hc, and He). To account for differences in sequencing depth and cell number, we derived common expression and detection thresholds from the group with the fewest reads per cell, counted over all non-mitochondrial genes, and the group with the fewest cells, respectively. We considered a gene informative in a given group if it met both criteria:

- Expression: the gene’s share of all reads in the group was at least 0.10 divided by the smallest group mean number of reads per cell. This corresponds to a mean of 0.10 reads per cell in the shallowest group and a proportionally higher mean in more deeply sequenced groups.
- Detection: the gene was detected in at least 10% as many cells as the smallest group contains, rounded up.

We retained genes informative in at least one of the four groups.  We then calculated library sizes, L, by summing counts over the retained non-mitochondrial genes.

## Negative binomial model of single-cell counts

**Sequencing depth offsets.** Variation in sequencing depth and capture efficiency affects both the mean and variance of observed transcript counts. Systematic differences in depth among groups can confound comparisons of mean expression, while variation in depth among cells within a group can inflate estimates of dispersion. To account for both effects, we included a cell-specific library size offset in the model.

We defined the library size L\_i of cell i as the sum of its counts over all retained genes and the reference depth D as the median library size across all cells. The offset O\_i expresses each cell’s library size relative to this reference:

```latex
L_i = \sum_g y_{gi}, \qquad D = \operatorname{median}_i(L_i), \qquad O_i = \frac{L_i}{D}
```

We calculated the offsets once and held them fixed throughout model fitting. Because O\_i multiplies the expected count, log O\_i is the offset in a log-link model. Each hybrid allele uses the library of its own genome in place of L\_i (Hybrid allele offsets).

**Negative binomial model.** We modeled the counts of each gene separately in each group using a negative binomial (NB) distribution. This distribution has a mechanistic basis in the two-state model of transcription. In the limit of short transcriptionally active periods relative to the mRNA lifetime, transcription occurs in bursts and the steady-state transcript count follows a negative binomial distribution.

For cell i in group r, we specified:

```latex
Y_{ri} \sim \operatorname{NB}(O_i\mu_r,\varphi_r)
```

with conditional mean and variance:

```latex
\begin{aligned}
\operatorname{E}[Y_{ri}\mid O_i] &= O_i\mu_r \equiv M_i,\\
\operatorname{Var}[Y_{ri}\mid O_i] &= M_i+\varphi_r M_i^2.
\end{aligned}
```

Here, μ\_r is the expected count at the reference depth, and M\_i is the expected count at the observed depth of cell i. We suppress the group index on O\_i and M\_i because each group is fitted separately.

The dispersion parameter φ\_r determines the magnitude of the variance in excess of the Poisson expectation. Under this parameterization, the excess variance scales quadratically with the expected count. The model reduces to a Poisson distribution when φ\_r = 0.

**Squared coefficient of variation and Fano factor.** For comparison with published measures of expression variability, we derived the squared coefficient of variation (CV²) and the Fano factor (F) from the fitted model. At the observed depth of cell i:

```latex
\begin{aligned}
\mathrm{CV}_i^2
&= \frac{\operatorname{Var}[Y_{ri}\mid O_i]}
{\operatorname{E}[Y_{ri}\mid O_i]^2}
= \frac{1}{O_i\mu_r}+\varphi_r,\\[6pt]
F_i
&= \frac{\operatorname{Var}[Y_{ri}\mid O_i]}
{\operatorname{E}[Y_{ri}\mid O_i]}
= 1+\varphi_r O_i\mu_r.
\end{aligned}
```

The squared coefficient of variation has two terms. The Poisson term decreases as sequencing depth and mean expression increase. The second term, φ\_r, is the excess relative variance and does not depend on depth under the model. By contrast, the excess of the Fano factor above unity increases linearly with the expected count.

To place all groups on a common scale, we evaluated these quantities at the reference depth (O\_i = 1). The resulting group-level measures of variability are:

```latex
\mathrm{CV}_r^2 = \frac{1}{\mu_r}+\varphi_r, \qquad F_r = 1+\varphi_r\mu_r
```

We reported CV²\_r and F\_r for each gene and group. All subsequent inference was based on the model parameters μ\_r and φ\_r.

## Estimating μ and φ

**Mean estimator.** For each gene and group, we estimated mean expression at the reference sequencing depth as the ratio of the total observed count to the sum of the cell-specific offsets:

```latex
\hat{\mu}_r =
\frac{\sum_i y_{ri}}{\sum_i O_i}.
```

This estimator is unbiased under the negative binomial model:

```latex
\operatorname{E}[\hat{\mu}_r]
=
\frac{\sum_i \operatorname{E}[Y_{ri}]}{\sum_i O_i}
=
\frac{\sum_i O_i\mu_r}{\sum_i O_i}
=
\mu_r.
```

The estimator depends only on the assumed mean structure and requires no estimate of dispersion. It coincides with the maximum likelihood estimator under a Poisson model with a log link and offset log O\_i, and with the corresponding quasi-Poisson estimator (Wedderburn 1974, McCullagh and Nelder 1989).

**Relationship to the negative binomial maximum likelihood estimator.** Under the negative binomial model, the score equation for the mean is (Lawless 1987, Appendix A):

```latex
\frac{\partial \ell_r}{\partial \mu}
=
\frac{1}{\mu}
\sum_i
\frac{y_{ri}-O_i\mu}
{1+\varphi O_i\mu}
=0.
```

Rearranging the score equation shows that both estimators can be expressed as ratios of weighted counts to weighted offsets:

```latex
\begin{aligned}
\hat{\mu}_r
&=
\frac{\sum_i u_i y_{ri}}{\sum_i u_i O_i},
&\qquad u_i &= 1,\\[8pt]
\tilde{\mu}_r
&=
\frac{\sum_i u_i y_{ri}}{\sum_i u_i O_i},
&\qquad u_i &=
\frac{1}{1+\varphi O_i\tilde{\mu}_r}.
\end{aligned}
```

The estimators differ only in the weights assigned to each cell. For μ̂\_r, all cells receive unit weight. For μ̃\_r, the weight decreases with both dispersion and expected count, reducing the relative contribution of deeply sequenced cells. Because these weights depend on μ̃\_r itself, the negative binomial maximum likelihood estimate generally requires an iterative solution.

The two estimators coincide when dispersion is zero, in which case all weights equal one, or when all cells have the same offset, in which case the weights are constant and cancel from the ratio.

We used μ̂\_r for three reasons. First, estimating the mean independently of dispersion prevents sampling error in the dispersion estimate from propagating into estimates of mean expression and their contrasts. Although the mean and dispersion are orthogonal under the negative binomial model (Appendix A), this orthogonality ensures only first-order asymptotic independence of their maximum likelihood estimators. Second, unit weights ensure that the relative contribution of each cell is consistent across genes. Under negative binomial maximum likelihood, these contributions vary among genes according to their estimated means and dispersions. Third, the closed-form estimator allows us to calculate the fitted cell means, M̂\_i = O\_iμ̂\_r, once and hold them fixed throughout dispersion estimation. This reduces the computational cost of fitting each gene in the observed data, bootstrap replicates, and power simulations.

**Relative efficiency of the mean estimator.** The use of unit weights can reduce the precision of the mean estimate. We quantified this loss by comparing the sampling variance of μ̂\_r with the asymptotic variance of the negative binomial maximum likelihood estimator.

Assuming independence among cells and treating offsets as fixed, the sampling variance of μ̂\_r is:

```latex
\begin{aligned}
\operatorname{Var}[\hat{\mu}_r]
&=
\frac{\sum_i\operatorname{Var}[Y_{ri}]}
{\left(\sum_i O_i\right)^2}\\[4pt]
&=
\mu_r^2
\frac{\sum_i M_i(1+\varphi_r M_i)}
{\left(\sum_i M_i\right)^2}.
\end{aligned}
```

The Fisher information for μ\_r is:

```latex
\begin{aligned}
\mathcal I_{\mu\mu}
&=
\operatorname{Var}\left[
\frac{\partial\ell_r}{\partial\mu}
\right]\\[4pt]
&=
\frac{1}{\mu_r^2}
\sum_i
\frac{\operatorname{Var}[Y_{ri}]}
{(1+\varphi_r M_i)^2}\\[4pt]
&=
\frac{1}{\mu_r^2}
\sum_i\frac{M_i}{1+\varphi_r M_i}.
\end{aligned}
```

Because the mean and dispersion are orthogonal, the asymptotic variance of μ̃\_r is the inverse of this information:

```latex
\operatorname{AVar}[\tilde{\mu}_r]
=
\frac{\mu_r^2}
{\displaystyle\sum_i\frac{M_i}{1+\varphi_r M_i}}.
```

The variance inflation associated with the use of unit weights is:

```latex
Q_r
\equiv
\frac{\operatorname{Var}[\hat{\mu}_r]}
{\operatorname{AVar}[\tilde{\mu}_r]}
=
\frac{
\displaystyle
\left[\sum_i M_i(1+\varphi_r M_i)\right]
\left[\sum_i\frac{M_i}{1+\varphi_r M_i}\right]
}{
\left(\sum_i M_i\right)^2
}.
```

By the Cauchy–Schwarz inequality, Q\_r ≥ 1. Thus, under the negative binomial model, the maximum likelihood estimator is at least as efficient asymptotically as the unit-weight estimator.

**Upper bound on the loss of efficiency.** The maximum variance inflation depends only on the distribution of sequencing depths within a group. Both M\_i(1 + φ\_r M\_i) and M\_i/(1 + φ\_r M\_i) increase monotonically with M\_i. Chebyshev’s sum inequality therefore gives:

```latex
\begin{aligned}
Q_r
&\leq
\frac{N_r\sum_i M_i^2}
{\left(\sum_i M_i\right)^2}\\[4pt]
&=
\frac{N_r\sum_i O_i^2}
{\left(\sum_i O_i\right)^2}\\[4pt]
&=
\frac{N_r}{N_{\mathrm{eff},r}},
\end{aligned}
```

where N\_r is the number of cells in group r and

```latex
N_{\mathrm{eff},r}
\equiv
\frac{\left(\sum_i O_i\right)^2}
{\sum_i O_i^2}
```

is the effective sample size associated with weighting depth-normalized counts in proportion to their offsets.

The variance inflation is therefore bounded by:

```latex
\boxed{
1\leq Q_r\leq \frac{N_r}{N_{\mathrm{eff},r}}
}
```

for every gene with positive mean expression. The lower bound is attained when dispersion is zero or all offsets are equal. The upper bound is approached when φ\_r M\_i is large across all cells, so that the quadratic component of the negative binomial variance dominates the Poisson component. In this limit, the maximum likelihood weights become approximately inversely proportional to the offsets, giving each depth-normalized count equal influence on the estimated mean. Under μ̂\_r, the influence of each depth-normalized count remains proportional to its offset.

For genes with low expression or small dispersion, φ\_r M\_i is small, the maximum likelihood weights approach unity, and the two estimators have similar precision.

We also estimated the variance inflation for each gene by substituting M̂\_i and φ̂\_r into the expression for Q\_r. We report the quartiles and maximum of the estimated variance inflation across genes with positive estimated mean expression and a fitted dispersion.

**Cox–Reid adjusted likelihood.** For each gene and group, we estimated dispersion by maximizing the negative binomial log-likelihood with the expected count of each cell fixed at M̂\_i = O\_iμ̂\_r. Estimating the mean from the same counts used to estimate dispersion introduces a downward bias in the dispersion estimate. To account for the information used in estimating the mean, we applied the Cox–Reid adjustment to the log-likelihood (Cox and Reid 1987, McCarthy et al. 2012):

```latex
\begin{aligned}
\ell_r(\varphi) &\equiv \ell_r(\hat{\mu}_r,\varphi),\\[6pt]
\ell_r^{\mathrm{CR}}(\varphi) &\equiv \ell_r(\varphi) - \frac{1}{2}\log\left(\sum_i\frac{\hat M_i}{1+\varphi\hat M_i}\right).
\end{aligned}
```

The adjustment subtracts half the logarithm of the Fisher information for the log mean. Its magnitude depends on both the expected counts and the dispersion.

The Cox–Reid adjustment was derived for a mean estimated by maximum likelihood at each candidate value of dispersion. Our use of the ratio estimator μ̂\_r leaves a residual bias that depends on the distribution of the offsets (Appendix B). To first order, this residual vanishes when all offsets are equal or as dispersion approaches zero. In simulations with offsets as variable as those of the parental samples, the residual bias was less than 0.3% of the true dispersion and less than 0.01 standard deviations of the dispersion estimate (Appendix B).

**Numerical estimation.** We estimated dispersion by maximizing the adjusted log-likelihood over non-negative values of φ:

```latex
\hat{\varphi}_r = \underset{\varphi\geq 0}{\arg\max}\; \ell_r^{\mathrm{CR}}(\varphi).
```

Because the maximum has no closed-form solution, we optimized the adjusted log-likelihood numerically over log φ ∈ \[−15, 4\], corresponding to dispersions between approximately 3 × 10⁻⁷ and 55. We flagged estimates within 10⁻³ of either endpoint on the log scale.

The logarithmic search excludes φ = 0, where the negative binomial distribution reduces to the Poisson distribution. We therefore evaluated the adjusted log-likelihood separately at zero. We retained the positive dispersion estimate only if its adjusted log-likelihood exceeded the value at zero by more than a numerical tolerance:

```latex
10^{-8}\max\left(1,\left|\ell_r^{\mathrm{CR}}(0)\right|\right).
```

Otherwise, we set φ̂\_r = 0.

If the initial optimization failed to identify a finite maximum, we repeated the search using starting values of log φ = −6, −2, and 1, together with the moment estimate (Appendix C). We recorded the fit as failed if none of these attempts identified a finite maximum.

We used the same estimation procedure for the observed data, bootstrap replicates, and power simulations.

**Sensitivity to the negative binomial assumption.** The negative binomial likelihood specifies the full distribution of transcript counts. To assess the sensitivity of our dispersion estimates to this distributional assumption, we also estimated dispersion using a weighted method of moments (Appendix C). This estimator relies only on the first two moments of the counts:

```latex
\operatorname{E}[Y_{ri}]=M_i, \qquad \operatorname{Var}[Y_{ri}]=M_i+\varphi_r M_i^2.
```

Under this mean–variance relationship, the estimating equation evaluated at the true means has expectation zero regardless of the shape of the count distribution. The moment estimator therefore provides a complementary estimate of dispersion when the counts depart from the negative binomial distribution, at the cost of reduced precision under the assumed model.

For each successful Cox–Reid fit, we calculated each dispersion contrast using both estimators and flagged contrasts for which the moment contrast fell outside the 95% percentile bootstrap interval of the Cox–Reid contrast. We used the interval from the final bootstrap stage for each gene (see Bootstrap tests of significance).

## Burst kinetics

**Burst frequency and size.** In the bursty limit of the two-state model of transcription, mean expression is the product of burst frequency α\_r, the expected number of bursts per mRNA lifetime, and burst size β\_r, the expected number of transcripts produced per burst (Raj et al. 2006). Under the negative binomial parameterization:

```latex
\mu_r=\alpha_r\beta_r,
\qquad
\alpha_r=\frac{1}{\varphi_r},
\qquad
\beta_r=\mu_r\varphi_r.
```

We estimated burst frequency and size by substituting the fitted mean and dispersion into these expressions. On the log₂ scale:

```latex
\begin{aligned}
\log_2\hat{\alpha}_r
&=-\log_2\hat{\varphi}_r,\\[4pt]
\log_2\hat{\beta}_r
&=\log_2\hat{\mu}_r+\log_2\hat{\varphi}_r.
\end{aligned}
```

Because φ\_r also includes extrinsic and cell-state variance (Appendix D), α\_r and β\_r are effective burst parameters, which equal the promoter’s kinetic parameters only when that variance is small. Because μ\_r is an expected count at the reference depth, β\_r is measured in counts per burst at that depth. The depth offsets cancel the capture efficiency, and binomial capture leaves φ\_r unchanged, so α\_r is an absolute rate in bursts per mRNA lifetime, whereas β\_r and κ\_r scale with the reference depth relative to the number of transcripts per cell, and their log₂ contrasts are free of this factor when the groups compared have equal numbers of transcripts per cell (per genome for the hybrid alleles).

**Statistical coupling of burst frequency and size.** Sampling error in the estimated dispersion enters the log₂ estimates of burst frequency and size with equal magnitude and opposite signs. Consequently, an overestimate of dispersion simultaneously lowers the estimated burst frequency and raises the estimated burst size.

The sampling covariance of the two estimates is:

```latex
\begin{aligned}
&\operatorname{Cov}\left[
\log_2\hat{\alpha}_r,\log_2\hat{\beta}_r
\right]\\[4pt]
&\quad =
\operatorname{Cov}\left[
\log_2\hat{\alpha}_r,\log_2\hat{\mu}_r
\right]
-
\operatorname{Var}\left[\log_2\hat{\alpha}_r\right]\\[4pt]
&\quad \approx
-\operatorname{Var}\left[\log_2\hat{\alpha}_r\right],
\end{aligned}
```

where the approximation assumes negligible sampling covariance between the estimated log mean and log dispersion, which holds to first order when the counts follow the NB but not in general for the hybrid alleles (Appendix F). The bootstrap standard errors include this covariance in every case.

The less precisely dispersion is estimated, the stronger the negative sampling covariance between estimated burst frequency and size. For an individual gene, this dependence can produce an apparent trade-off between changes in burst frequency and size. Across genes, it can induce a negative correlation between their estimates even when the underlying kinetic parameters are uncorrelated.

**Kinetic balance.** To reduce this statistical coupling, we also characterized transcription using mean expression and the ratio of burst frequency to burst size, which we term kinetic balance:

```latex
\kappa_r
\equiv
\frac{\alpha_r}{\beta_r}
=
\frac{1}{\mu_r\varphi_r^2}.
```

At a given mean expression, a higher kinetic balance corresponds to more frequent, smaller bursts, whereas a lower kinetic balance corresponds to less frequent, larger bursts.

Mean expression and kinetic balance together contain the same information as burst frequency and size. Kinetic balance is a reparameterization of the fitted mean and dispersion, so its contrasts add no evidence beyond theirs. On the log₂ scale, they represent the sum and difference of the two kinetic parameters:

```latex
\begin{aligned}
\log_2\mu_r
&=\log_2\alpha_r+\log_2\beta_r,\\[4pt]
\log_2\kappa_r
&=\log_2\alpha_r-\log_2\beta_r.
\end{aligned}
```

Because log₂ κ̂\_r = 2 log₂ α̂\_r − log₂ μ̂\_r, the sampling covariance between estimated kinetic balance and mean expression is:

```latex
\begin{aligned}
&\operatorname{Cov}\left[
\log_2\hat{\kappa}_r,\log_2\hat{\mu}_r
\right]\\[4pt]
&\quad =
2\operatorname{Cov}\left[
\log_2\hat{\alpha}_r,\log_2\hat{\mu}_r
\right]
-
\operatorname{Var}\left[\log_2\hat{\mu}_r\right]\\[4pt]
&\quad \approx
-\operatorname{Var}\left[\log_2\hat{\mu}_r\right].
\end{aligned}
```

Thus, the sampling covariance between estimated burst frequency and size is governed by the uncertainty in dispersion, whereas that between estimated kinetic balance and mean expression is governed by the uncertainty in the mean.

**Comparison of parameterizations.** To compare the strength of statistical coupling on a common scale, we expressed the sampling covariances as correlations. Let

```latex
V_{\mu,r}
\equiv
\operatorname{Var}\left[\log_2\hat{\mu}_r\right],
\qquad
V_{\alpha,r}
\equiv
\operatorname{Var}\left[\log_2\hat{\alpha}_r\right]
=
\operatorname{Var}\left[\log_2\hat{\varphi}_r\right].
```

Under the approximation above, the sampling correlations are:

```latex
\begin{aligned}
\operatorname{Corr}\left[
\log_2\hat{\alpha}_r,\log_2\hat{\beta}_r
\right]
&\approx
-\sqrt{\frac{V_{\alpha,r}}
{V_{\alpha,r}+V_{\mu,r}}},\\[8pt]
\operatorname{Corr}\left[
\log_2\hat{\kappa}_r,\log_2\hat{\mu}_r
\right]
&\approx
-\sqrt{\frac{V_{\mu,r}}
{4V_{\alpha,r}+V_{\mu,r}}}.
\end{aligned}
```

When mean expression is estimated much more precisely than dispersion (V\_μ,r ≪ V\_α,r), the sampling correlation between estimated burst frequency and size approaches −1, while that between estimated kinetic balance and mean expression approaches zero.

The reduction in statistical coupling comes at a cost in precision. The sampling variance of estimated log kinetic balance is:

```latex
\begin{aligned}
\operatorname{Var}\left[\log_2\hat{\kappa}_r\right]
&=
4V_{\alpha,r}+V_{\mu,r}
-4\operatorname{Cov}\left[
\log_2\hat{\alpha}_r,\log_2\hat{\mu}_r
\right]\\[4pt]
&\approx 4V_{\alpha,r}+V_{\mu,r}.
\end{aligned}
```

When V\_μ,r ≪ V\_α,r, the standard error of log kinetic balance is therefore approximately twice that of log burst frequency. The mean–balance parameterization reduces the statistical dependence between estimates of expression level and burst kinetics at the expense of precision in the latter.

## Hybrid allele offsets

A hybrid cell carries two genomes that share one library. Each allele uses its own offset, the size of its allele library divided by D, O\_Hci = L\_Hci/D and O\_Hei = L\_Hei/D. How the UMIs of a cell divide between its two genomes is random, so L\_Hci varies from cell to cell around its expectation. Because the model of each count conditions on the library in which the count was drawn, this variation needs no correction. We write ŝ\_i = L\_Hci/L\_Hi for the share of the UMIs of cell i that come from the *S. cerevisiae* genome.

**Expression factor.** To follow a count from the molecules of a cell to its library, we rewrite the NB distribution as a Poisson count whose mean is scaled by a gamma-distributed expression factor with mean one and variance φ:

```latex

Y_{ri} \mid z_{ri} \sim \mathrm{Poisson}\left(O_i\,\mu_r\,z_{ri}\right), \qquad z_{ri} \sim \mathrm{Gamma}\left(\text{shape} = 1/\varphi_r,\ \text{rate} = 1/\varphi_r\right) \\
\mathrm{E}[z_{ri}] = 1, \qquad \mathrm{Var}[z_{ri}] = \varphi_r

```

Mixing the Poisson over the gamma factor, with α = 1/φ, gives the NB with mean M\_i and dispersion φ (Greenwood and Yule 1920):

```latex
\Pr(y) = \frac{\Gamma(y+\alpha)}{y!\,\Gamma(\alpha)}\left(\frac{\alpha}{M_i+\alpha}\right)^{\alpha}\left(\frac{M_i}{M_i+\alpha}\right)^{y}
```

An NB fit of the dispersion therefore estimates the variance of the mean-one factor that scales the Poisson mean.

**Conditioning on the observed library.** Sequencing samples UMIs from the molecules captured in a cell, so given the library of the cell, L\_i, its UMIs are a multinomial sample of those molecules. A gene with expression factor z\_ri takes the share μ\_r z\_ri/D of the UMIs of cell i in expectation, so given L\_i and z\_ri its count is binomial with mean M\_i z\_ri:

```latex
Y_{ri} \mid L_i, z_{ri} \sim \mathrm{Binomial}\left(L_i,\ \frac{\mu_r z_{ri}}{D}\right), \qquad \mathrm{E}\left[Y_{ri} \mid L_i, z_{ri}\right] = \frac{L_i}{D}\,\mu_r z_{ri} = M_i z_{ri}
```

As L\_i grows with M\_i z\_ri fixed, the binomial count tends to the Poisson count above. The same holds within each genome of a hybrid cell. Given L\_Hci, the *S. cerevisiae* UMIs of the cell are a multinomial sample of its *S. cerevisiae* molecules, and the count of the Hc allele is binomial within L\_Hci. The allele offset therefore enters the model as the offset of a parent does, as the library on which the count is conditioned. This conditioning absorbs how the library of the cell divides between the genomes, so the ratio mean and the Cox–Reid fit use the allele offsets unchanged. The allele offsets make the fitted means per-genome expected counts at the reference depth, comparable to the parental means, and remove any difference in the capture efficiency of the genomes. However, they also remove any differences in genome-wide mRNA output that may exist.

**Finite-library bias.** A binomial count varies less than a Poisson count with the same mean, because the gene and the rest of the molecules of the cell share a fixed number of UMIs. Averaging the binomial variance over the expression factor, with E\[z\_ri\] = 1 and E\[z\_ri²\] = 1 + φ\_r, gives the variance of a count given its library:

```latex
\mathrm{Var}\left[Y_{ri} \mid L_i\right] = \mathrm{E}\left[M_i z_{ri}\left(1 - \frac{M_i z_{ri}}{L_i}\right)\right] + \mathrm{Var}\left[M_i z_{ri}\right] = M_i + \varphi_r M_i^2 - \frac{(1 + \varphi_r)\,M_i^2}{L_i}
```

The NB variance, M\_i + φ\_r M\_i², is the limit of an infinite library. A library of L\_i UMIs lowers the coefficient of M\_i² in cell i from φ\_r to φ\_r − (1 + φ\_r)/L\_i, so a fit recovers a dispersion below φ\_r. For the moment estimator with known means and fixed weights w\_i (Appendix C), taking the expectation of its estimating equation gives the shortfall exactly. We call it the finite-library floor and write L\_eff,r for the harmonic mean of the libraries weighted by w\_i M\_i²:

```latex
\mathrm{E}\left[\tilde{\varphi}_r\right] = \frac{\sum_i w_i\left[\varphi_r M_i^2 - (1 + \varphi_r)M_i^2/L_i\right]}{\sum_i w_i M_i^2} = \varphi_r - \frac{1 + \varphi_r}{L_{\mathrm{eff},r}}, \qquad \frac{1}{L_{\mathrm{eff},r}} \equiv \frac{\sum_i w_i M_i^2/L_i}{\sum_i w_i M_i^2}, \qquad w_i = \frac{1}{\left(1 + \varphi_r M_i\right)^2}
```

The weights w\_i = 1/(1 + φ\_r M\_i)² approximate how the NB likelihood weighs the cells, so the floor approximates the bias of the Cox–Reid fit. We left the floor in the moment estimator as well, so that its comparison with the Cox–Reid fit (Appendix C) is not shifted by a correction that only one of them carries. The variance components of Appendix D are corrected exactly. In simulations of 1,000 cells per group (36 settings of mean count, dispersion and expression factor, 400 datasets each), the floor matched that bias at mean counts of 1 or less. At a mean count of 5 the bias was 1.2 to 3.8 times the floor, because of a second term. The count of a gene is part of its own library, so a cell in which the gene bursts has a larger library, and its offset absorbs part of the burst. This term grows with the mean count of the gene.

**Contrasts that carry the bias.** Every group carries the floor, parents included. A hybrid allele is fitted within the library of one genome, which is smaller than the library of its cell. The reciprocal of the allele library splits into the reciprocal of the cell library and a part from the division of the UMIs between the genomes:

```latex
\frac{1}{L_{\mathrm{Hc}i}} = \frac{1}{\hat{s}_i\,L_{\mathrm{H}i}} = \frac{1}{L_{\mathrm{H}i}} + \frac{1 - \hat{s}_i}{\hat{s}_i\,L_{\mathrm{H}i}}
```

The second term raises the floor of an allele above that of a cell with the whole library, so the division of the library lowers the fitted allele dispersion. The *cis* contrast compares the two alleles of the same cells and carries only the difference between their floors, which follows the share. The *trans*, dominance, hybrid-to-parent and allelic inheritance contrasts compare alleles with parents and carry the difference between the allele and parental floors. Where the allele libraries are smaller than the parental libraries, the bias lowers the allele dispersions more than the parental ones. It therefore lowers Δ\_dom(log₂ φ) and makes the observed excess of hybrid noise conservative. In the simulations at a median library of 2,000 UMIs, the bias of an allele dispersion reached 4.3% of φ and the log₂ difference between the allele and parental fits reached −0.033. At 6,000 UMIs these were 1.6% and −0.011. Both are small beside the equivalence margin, log₂(1.15) = 0.20, so we report the bias and do not correct it.

**Sizing in the data.** We report the mean share s̄ with a 95% percentile interval from 2,000 resamples of the hybrid cells and the standard deviation of ŝ\_i across cells. For each group we computed the floor from its observed offset libraries for 1,000 randomly chosen genes with an informative mean in every group and for the 50 genes with the highest mean counts, which carry the largest second term. For each hybrid allele and its parent we report the log₂ shift that the floors put between their fitted dispersions, log₂(1 − ρ\_A) − log₂(1 − ρ\_P), where ρ = floor/(φ̂ + floor) is the share of the dispersion of a group that the floor removes. A 5% quantile of this shift beyond a quarter of the margin in magnitude raised a warning. For the 50 genes with the highest mean counts, check FL1 simulated the counts of each group within its observed libraries, with the count of the gene inside its library, and fitted them on the simulated and on the true libraries, so the difference of the two fits gives the whole bias, second term included. If the shift of these genes approached the margin, they would take an empirical correction fitted to the FL1 simulations or, in principle, a beta-binomial model of each count within its library. We also report log₂\[s̄/(1 − s̄)\] for the cells of each partition, which enters no contrast.

## Contrasts and significance

A contrast compares two groups through the difference of their estimates of one quantity. For two groups, indexed 1 and 2, we used a log₂ scale for the mean:&#32;

```latex
\Delta(\log_2\mu) = \log_2\mu_1 - \log_2\mu_2
```

For dispersion we used a log₂ scale for relative differences and a raw scale for absolute differences:&#32;

```latex
\Delta(\log_2\varphi) = \log_2\varphi_1 - \log_2\varphi_2, \qquad \Delta(\varphi) = \varphi_1 - \varphi_2
```

On the log₂ scale, a doubling of φ counts the same whether the gene starts quiet or noisy. Regulatory mechanisms act multiplicatively, scaling φ by a factor whatever its starting value. The log₂ scale therefore suits questions about the mechanism behind a difference between groups.&#32;

On the raw scale, a contrast is the difference of two dispersions. A raw difference in φ is the difference in cell-to-cell variability beyond Poisson sampling, so it measures the absolute amount of extra noise in one group. Organisms respond to the actual amount of noise, so the raw scale suits questions about the size of noise and its likely consequences for a phenotype. In addition, the raw scale can be used for genes in which the estimated dispersion is zero.

We used both the log₂ and raw scales for contrasts of burst size, burst frequency, and kinetic balance:

```latex
\begin{aligned}
\Delta(\log_2\beta) &= \log_2\beta_1 - \log_2\beta_2, &\qquad \Delta(\beta) &= \beta_1 - \beta_2 \\
\Delta(\log_2\alpha) &= \log_2\alpha_1 - \log_2\alpha_2, &\qquad \Delta(\alpha) &= \alpha_1 - \alpha_2 \\
\Delta(\log_2\kappa) &= \log_2\kappa_1 - \log_2\kappa_2, &\qquad \Delta(\kappa) &= \kappa_1 - \kappa_2
\end{aligned}
```

We report the log₂ contrasts in the main text, where they compare directly with the log₂ mean contrasts, and the raw contrasts in the supplement.

**Informative estimates.** A dispersion fit can fail, particularly for lowly expressed genes near the Poisson limit. In such cases, the contrast receives no estimate, interval, or p-value on either scale. The dispersion fit can also return an estimate of zero (the Poisson limit). Every log₂ contrast of the dispersion, burst frequency, burst size, and kinetic balance is then infinite. Similarly, the burst frequency and the kinetic balance are infinite on the raw scale when φ is zero. In such cases, the contrast, interval, and p-value are not calculated.&#32;&#32;

A mean was informative in a dataset when the gene’s mean count per cell reached the abundance floor of the gene filter (Cells and genes) scaled to that dataset’s mean library, and the gene was detected in at least as many cells as that filter requires. A contrast was defined only when every dataset it reads was informative, with φ̂ > 0 or φ̂ ≥ 0 as its scale requires. The bootstrap ran on every gene with at least one defined contrast. The genes with every contrast defined, an informative mean and φ̂ > 0 in every dataset that a contrast reads, form the matched set, which the main-text comparisons and the co-expression analysis use. Each supplementary table uses the genes for which its own contrast is defined. Near the Poisson boundary, requiring φ̂ > 0 keeps the datasets whose estimates erred upward, and groups with smaller libraries or fewer cells reach zero more often, so a log₂ contrast can have a nonzero mean at equal true dispersions. To size this, we simulated genes with one rate and one dispersion in all four groups on the observed design, fitted them as the analysis does, and report for each contrast the share defined and its mean log₂ value where defined, against zero (check SEL1).

For every contrast and scale we report the number of genes for which it is defined and the number excluded by reason: no fit, a zero estimate or an uninformative mean. A status table records, for every gene, quantity and contrast, whether it was eligible, bootstrapped, estimated, given an interval, tested and called significant. For every dataset we report the numbers of observed fits and of final-stage bootstrap refits that were fitted (φ̂ > 0), on the boundary (φ̂ = 0) or failed, and the fits whose maximum reached an end of the search range.

**Contrasts between groups.** For each quantity, a gene has four values, two from the parents and two from the hybrid alleles. It therefore has at most three independent contrasts. We used the *cis* contrast, which compares the two hybrid alleles, the *trans* contrast, which is the part of the parental difference that the *cis* contrast leaves unexplained, and the dominance contrast, which compares the average of the two hybrid alleles with the average of the two parents (the midparent). For the mean, we have:

```latex
\begin{aligned}
\Delta_{\mathrm{cis}}(\log_2 \mu) &= \log_2\mu_{\mathrm{Hc}} - \log_2\mu_{\mathrm{He}} \\
\Delta_{\mathrm{trans}}(\log_2 \mu) &= \left(\log_2\mu_{\mathrm{Pc}} - \log_2\mu_{\mathrm{Pe}}\right) - \left(\log_2\mu_{\mathrm{Hc}} - \log_2\mu_{\mathrm{He}}\right) \\
\Delta_{\mathrm{dom}}(\log_2 \mu) &= \tfrac12\left(\log_2\mu_{\mathrm{Hc}} + \log_2\mu_{\mathrm{He}}\right) - \tfrac12\left(\log_2\mu_{\mathrm{Pc}} + \log_2\mu_{\mathrm{Pe}}\right)
\end{aligned}
```

The dispersion contrasts take the same form. For the log₂ contrasts:

```latex
\begin{aligned}
\Delta_{\mathrm{cis}}(\log_2 \varphi) &= \log_2\varphi_{\mathrm{Hc}} - \log_2\varphi_{\mathrm{He}} \\
\Delta_{\mathrm{trans}}(\log_2 \varphi) &= \left(\log_2\varphi_{\mathrm{Pc}} - \log_2\varphi_{\mathrm{Pe}}\right) - \left(\log_2\varphi_{\mathrm{Hc}} - \log_2\varphi_{\mathrm{He}}\right) \\
\Delta_{\mathrm{dom}}(\log_2 \varphi) &= \tfrac12\left(\log_2\varphi_{\mathrm{Hc}} + \log_2\varphi_{\mathrm{He}}\right) - \tfrac12\left(\log_2\varphi_{\mathrm{Pc}} + \log_2\varphi_{\mathrm{Pe}}\right)
\end{aligned}
```

&#32;The raw contrasts are:

```latex
\begin{aligned}
\Delta_{\mathrm{cis}}(\varphi) &= \varphi_{\mathrm{Hc}} - \varphi_{\mathrm{He}} \\
\Delta_{\mathrm{trans}}(\varphi) &= \left(\varphi_{\mathrm{Pc}} - \varphi_{\mathrm{Pe}}\right) - \left(\varphi_{\mathrm{Hc}} - \varphi_{\mathrm{He}}\right) \\
\Delta_{\mathrm{dom}}(\varphi) &= \tfrac12\left(\varphi_{\mathrm{Hc}} + \varphi_{\mathrm{He}}\right) - \tfrac12\left(\varphi_{\mathrm{Pc}} + \varphi_{\mathrm{Pe}}\right)
\end{aligned}
```

We computed α, β, and κ for each group. On the log₂ scale, each is a linear combination of log₂ μ and log₂ φ:

```latex
\begin{aligned}
\log_2 \alpha &= \log_2\left(1/\varphi\right) = -\log_2 \varphi \\
\log_2 \beta &= \log_2\left(\mu\varphi\right) = \log_2 \mu + \log_2 \varphi \\
\log_2 \kappa &= \log_2\left(\alpha/\beta\right) = \log_2 \alpha - \log_2 \beta = -\log_2 \varphi - \left(\log_2 \mu + \log_2 \varphi\right) = -\log_2 \mu - 2\log_2 \varphi
\end{aligned}
```

Their contrasts can be written as combinations of the mean and dispersion contrasts:

```latex
\begin{aligned}
\Delta(\log_2 \alpha) &= -\Delta(\log_2 \varphi) \\
\Delta(\log_2 \beta)  &= \Delta(\log_2 \mu) - \Delta(\log_2 \alpha) \\
\Delta(\log_2 \kappa) &= -\Delta(\log_2 \mu) + 2\,\Delta(\log_2 \alpha)
\end{aligned}
```

This does not apply to the raw contrasts, and we calculated them from the estimated burst kinetics parameters:

```latex
\begin{aligned}
\Delta_{\mathrm{cis}}(\alpha) &= \alpha_{\mathrm{Hc}} - \alpha_{\mathrm{He}} \\
\Delta_{\mathrm{trans}}(\alpha) &= \left(\alpha_{\mathrm{Pc}} - \alpha_{\mathrm{Pe}}\right) - \left(\alpha_{\mathrm{Hc}} - \alpha_{\mathrm{He}}\right) \\
\Delta_{\mathrm{dom}}(\alpha) &= \tfrac12\left(\alpha_{\mathrm{Hc}} + \alpha_{\mathrm{He}}\right) - \tfrac12\left(\alpha_{\mathrm{Pc}} + \alpha_{\mathrm{Pe}}\right) \\
\Delta_{\mathrm{cis}}(\beta) &= \beta_{\mathrm{Hc}} - \beta_{\mathrm{He}} \\
\Delta_{\mathrm{trans}}(\beta) &= \left(\beta_{\mathrm{Pc}} - \beta_{\mathrm{Pe}}\right) - \left(\beta_{\mathrm{Hc}} - \beta_{\mathrm{He}}\right) \\
\Delta_{\mathrm{dom}}(\beta) &= \tfrac12\left(\beta_{\mathrm{Hc}} + \beta_{\mathrm{He}}\right) - \tfrac12\left(\beta_{\mathrm{Pc}} + \beta_{\mathrm{Pe}}\right) \\
\Delta_{\mathrm{cis}}(\kappa) &= \kappa_{\mathrm{Hc}} - \kappa_{\mathrm{He}} \\
\Delta_{\mathrm{trans}}(\kappa) &= \left(\kappa_{\mathrm{Pc}} - \kappa_{\mathrm{Pe}}\right) - \left(\kappa_{\mathrm{Hc}} - \kappa_{\mathrm{He}}\right) \\
\Delta_{\mathrm{dom}}(\kappa) &= \tfrac12\left(\kappa_{\mathrm{Hc}} + \kappa_{\mathrm{He}}\right) - \tfrac12\left(\kappa_{\mathrm{Pc}} + \kappa_{\mathrm{Pe}}\right)
\end{aligned}
```

**Derived contrasts.** All other contrasts are combinations of these three. For example, the total contrast is the sum of the *cis* and *trans* contrasts. The estimates use different hybrid cells, so the estimated total differs from the sum of the estimated cis and trans contrasts by the difference between two estimates of the allelic contrast, one from the cis cells and one from the trans cells. We also define the hybrid-to-parent contrasts, the per-genome hybrid against each parent, and the allelic inheritance contrasts, each hybrid allele against its own parent. For a quantity x (μ, φ, α, β, or κ on their respective scales) the derived contrasts are:

```latex
\begin{aligned}
\Delta_{\mathrm{total}}(x) &= x_{\mathrm{Pc}} - x_{\mathrm{Pe}} = \Delta_{\mathrm{cis}}(x) + \Delta_{\mathrm{trans}}(x) \\
\Delta_{\mathrm{H,Pc}}(x) &= x_{\mathrm{H}} - x_{\mathrm{Pc}} = \Delta_{\mathrm{dom}}(x) - \tfrac12\,\Delta_{\mathrm{total}}(x), \qquad \Delta_{\mathrm{H,Pe}}(x) = x_{\mathrm{H}} - x_{\mathrm{Pe}} = \Delta_{\mathrm{dom}}(x) + \tfrac12\,\Delta_{\mathrm{total}}(x) \\
\Delta_{\mathrm{inh,c}}(x) &= x_{\mathrm{Hc}} - x_{\mathrm{Pc}} = \Delta_{\mathrm{dom}}(x) - \tfrac12\,\Delta_{\mathrm{trans}}(x), \qquad \Delta_{\mathrm{inh,e}}(x) = x_{\mathrm{He}} - x_{\mathrm{Pe}} = \Delta_{\mathrm{dom}}(x) + \tfrac12\,\Delta_{\mathrm{trans}}(x)
\end{aligned}
```

**Share and ratio descriptors.** Each classification scheme rests on two primary contrasts, X and Y (Classification), and we describe where a gene lies within its class by two quantities computed from their estimates. The share is the part of |X| + |Y| carried by X, and the ratio divides the other diagonal by the total. In cis/trans the total is X + Y, and in the inheritance schemes it is X − Y, so the two ratios have the same form with the roles of the diagonals exchanged:

```latex
\begin{aligned}
\%\,\mathrm{cis} &= 100\,\frac{|\Delta_{\mathrm{cis}}|}{|\Delta_{\mathrm{cis}}| + |\Delta_{\mathrm{trans}}|}, & k_{\mathrm{cis}} &= \frac{\Delta_{\mathrm{cis}} - \Delta_{\mathrm{trans}}}{\Delta_{\mathrm{cis}} + \Delta_{\mathrm{trans}}} \\
\%\,\mathrm{Sc} &= 100\,\frac{|\Delta_{\mathrm{H,Pe}}|}{|\Delta_{\mathrm{H,Pe}}| + |\Delta_{\mathrm{H,Pc}}|}, & k_{\mathrm{dom}} &= \frac{\Delta_{\mathrm{H,Pe}} + \Delta_{\mathrm{H,Pc}}}{\Delta_{\mathrm{H,Pe}} - \Delta_{\mathrm{H,Pc}}} = \frac{2\,\Delta_{\mathrm{dom}}}{\Delta_{\mathrm{total}}} \\
\%\,\mathrm{Sc}_{\mathrm{trans}} &= 100\,\frac{|\Delta_{\mathrm{inh,e}}|}{|\Delta_{\mathrm{inh,e}}| + |\Delta_{\mathrm{inh,c}}|}, & k_{\mathrm{dom,trans}} &= \frac{\Delta_{\mathrm{inh,e}} + \Delta_{\mathrm{inh,c}}}{\Delta_{\mathrm{inh,e}} - \Delta_{\mathrm{inh,c}}} = \frac{2\,\Delta_{\mathrm{dom}}}{\Delta_{\mathrm{trans}}}
\end{aligned}
```

The simplified forms follow from the definitions: Δ\_H,Pe + Δ\_H,Pc = 2x\_H − x\_Pc − x\_Pe = 2Δ\_dom and Δ\_H,Pe − Δ\_H,Pc = x\_Pc − x\_Pe = Δ\_total, and in the same way Δ\_inh,e + Δ\_inh,c = 2Δ\_dom and Δ\_inh,e − Δ\_inh,c = Δ\_trans.

The degree of dominance k\_dom is the ratio d/a of quantitative genetics. The dominance effect is the departure of the hybrid from the midparent, and the additive effect is half the difference between the parents:

```latex
d = x_{\mathrm{H}} - \frac{x_{\mathrm{Pc}} + x_{\mathrm{Pe}}}{2} = \Delta_{\mathrm{dom}}, \qquad a = \frac{x_{\mathrm{Pc}} - x_{\mathrm{Pe}}}{2} = \frac{\Delta_{\mathrm{total}}}{2}, \qquad k_{\mathrm{dom}} = \frac{d}{a}
```

k\_dom is therefore 1 when the hybrid equals Pc, −1 when it equals Pe and 0 at the midparent; |k\_dom| < 1 places the hybrid between the parents and |k\_dom| > 1 beyond them. Because a keeps the sign of x\_Pc − x\_Pe, k\_dom is oriented by species rather than by the higher parent: k\_dom > 1 places the hybrid beyond Pc, above both parents when Pc is the higher and below both otherwise, and the class names which. Exchanging the species labels exchanges X and Y and reverses the sign of k\_dom, as it exchanges Sc-like and Se-like among the classes; it reverses the signs of both Δ\_cis and Δ\_trans and leaves k\_cis unchanged, as it leaves the cis/trans classes. k\_dom,trans is the same ratio for the hybrid trans environment, with d the dominance contrast of the trans cells and a = Δ\_trans/2, half the difference between the parental trans environments. k\_cis has the same form, the other diagonal over the total, and is defined here by analogy: it is 1 when the divergence is all cis, −1 when it is all trans and 0 when cis and trans are equal. The shares read on a common scale of 0 to 100: the share of cis is 100 when the divergence is all cis, and the share of Sc places the hybrid at 0 for Pe, 100 for Pc, and 50 at the midparent. Both descriptors depend only on the direction of (X, Y), and within the quadrant that the class fixes each determines the other: the share equals 50(1 + k) where the two parts add to the total (Cis + trans, Between parents) and 50(1 + k)/k where they oppose (Opposing, over- and underdominance). Written in X and Y, k\_cis = (X − Y)/(X + Y) and k\_dom = (X + Y)/(X − Y), so each ratio is the reciprocal form of the other, and k\_dom(X, Y) = k\_cis(X, −Y). Each lies within ±1 in the quadrants where the parts of its scheme add to the total and beyond ±1, unstable as the total approaches zero, where they oppose. We therefore report the bounded ratio ρ, the smaller diagonal over the larger, which is one function of (X, Y) in every scheme:

```latex
\rho = \begin{cases} \dfrac{X - Y}{X + Y}, & XY \ge 0 \\[1.5ex] \dfrac{X + Y}{X - Y}, & XY < 0 \end{cases} \qquad \rho_{\mathrm{cis/trans}} = \begin{cases} k_{\mathrm{cis}}, & \text{cis and trans add} \\ 1/k_{\mathrm{cis}}, & \text{cis and trans oppose} \end{cases} \qquad \rho_{\mathrm{inh}} = \begin{cases} d/a = k_{\mathrm{dom}}, & \text{hybrid between the parents} \\ a/d = 1/k_{\mathrm{dom}}, & \text{hybrid beyond both parents} \end{cases}
```

ρ lies between −1 and 1 for every gene and is continuous where it changes form, since both forms equal 1 on the axis Y = 0 and −1 on the axis X = 0. Between the parents ρ is the degree of dominance d/a, and beyond both parents it is a/d, which is 0 when the parents are alike. Where cis and trans oppose, 1/k\_cis = (Δ\_cis + Δ\_trans)/(Δ\_cis − Δ\_trans) is the net divergence over the gross regulatory change, 0 when the compensation is complete. The share stays between 0 and 100 in every quadrant.

For k\_dom and k\_dom,trans we also report their bootstrap distribution, computed in each replicate from the scaled Δ\_dom. A finite Δ\_dom over an infinite reference contrast gives k = 0, an infinite Δ\_dom over a finite reference gives an infinite k, and two infinities, a zero reference or an undefined contrast give an undefined replicate, which counts as −∞ for the lower percentile and +∞ for the upper. We report the 95% percentile interval of k and the share of replicates at or below, and below, each of −1, 0 and 1, the values of Pe, the midparent and Pc. These distributions describe where the hybrid lies and enter no test. For pairs of genes we report the same shares without the interval.

**Kinetic balance.** The kinetic balance and mean contrasts separate two biological questions. Δ(log₂ μ) asks how much expression differs. Δ(log₂ κ) then asks how that difference divides between differences in burst frequency and burst size. Rewriting the relationship between μ, α, and β, we have:

```latex
\Delta(\log_2 \mu) = \Delta(\log_2 \alpha) + \Delta(\log_2 \beta)
```

Setting either Δ(log₂ α) or Δ(log₂ β) to zero, or setting the two equal, and substituting produces:

```latex
\begin{aligned}
\text{frequency only, } \Delta(\log_2 \beta) = 0 &: \quad \Delta(\log_2 \alpha) = \Delta(\log_2 \mu) \ \Rightarrow\ \Delta(\log_2 \kappa) = 2\,\Delta(\log_2 \mu) - \Delta(\log_2 \mu) = \Delta(\log_2 \mu) \\
\text{size only, } \Delta(\log_2 \alpha) = 0 &: \quad \Delta(\log_2 \kappa) = 0 - \Delta(\log_2 \mu) = -\Delta(\log_2 \mu) \\
\text{equal, } \Delta(\log_2 \alpha) = \Delta(\log_2 \beta) &: \quad \Delta(\log_2 \alpha) = \tfrac{1}{2}\Delta(\log_2 \mu) \ \Rightarrow\ \Delta(\log_2 \kappa) = \Delta(\log_2 \mu) - \Delta(\log_2 \mu) = 0
\end{aligned}
```

A difference carried entirely by burst frequency therefore gives Δ(log₂ κ) = Δ(log₂ μ), one carried entirely by burst size gives Δ(log₂ κ) = −Δ(log₂ μ), and equal log₂ differences in both give Δ(log₂ κ) = 0.

**Coupling of the mean and dispersion contrasts.** Across genes, the mean and dispersion contrasts can correlate through biology or through their sampling errors, which covary when both are estimated on the same cells. For each gene and contrast we recorded the correlation of the mean and dispersion contrasts over its bootstrap replicates. For the total, cis and trans contrasts we estimated the correlation of the true contrasts across genes by subtracting the mean squared bootstrap standard error from each variance and the mean of the replicate correlation times the two standard errors from the covariance, over the genes with finite standard errors, with a 95% interval from 2,000 resamples of genes. Because log₂ β = log₂ μ + log₂ φ and log₂ κ = −log₂ μ − 2 log₂ φ, the correlation of the β contrast with the φ contrast, and of the κ contrast with the μ contrast, has a part fixed by these definitions. We split each into that part and an excess that comes from the covariance of the mean and dispersion contrasts, and an interval of the excess from 2,000 resamples of genes that excludes zero rejects a zero covariance.

**Bootstrap tests of significance.** We tested each contrast against the null hypothesis of no difference with a percentile bootstrap test. For each replicate, we resampled the cells of each parent with replacement and the undivided hybrid cells with replacement once for both alleles. Each resampled hybrid cell kept its partition membership (Statistical power), so the cis and trans cells of a replicate were drawn from the cis and trans cells of the data. The numbers of cis and trans cells therefore vary among replicates around the observed partition sizes, so the bootstrap does not condition on the partition sizes. We refitted every group on each resample with the same estimators as the observed data and recomputed the contrast. For an estimated contrast above zero, the replicates on the null side are those at or below zero. For an estimated contrast below zero, the replicates on the null side are those at or above zero. With n₀ the number of the B replicates on the null side, the two-sided p-value is (Efron and Tibshirani 1993, Davison and Hinkley 1997):

```latex
p = \min\left\{1,\ \frac{2\left(1 + n_0\right)}{1 + B}\right\}
```

For the total and *cis* contrasts, the log₂ and raw tests give the same p-value. On the log₂ scale, burst frequency needs no separate test, because Δ(log₂ α) = −Δ(log₂ φ). The raw burst frequency, burst size, and kinetic balance contrasts were tested from their own replicates.

**Failed and zero refits.** A bootstrap replicate for dispersion can fail to fit. We counted these fit failures as zero, which assumes that fits fail only when counts are low and noise is near the Poisson limit (Model assumptions). On the log₂ scale, a replicate in which one side is zero has a contrast of ±∞. However, it is still clear in such contrasts which group is noisier and we retain these replicates in the bootstrap distribution by determining the side of zero from products of the fitted values rather than from their logarithms. Each log₂ dispersion contrast is positive exactly when:

```latex
\begin{aligned}
&\Delta_{\mathrm{total}} && \varphi_{\mathrm{Pc}} > \varphi_{\mathrm{Pe}} \\
&\Delta_{\mathrm{cis}} && \varphi_{\mathrm{Hc}} > \varphi_{\mathrm{He}} \\
&\Delta_{\mathrm{trans}} && \varphi_{\mathrm{Pc}}\,\varphi_{\mathrm{He}} > \varphi_{\mathrm{Pe}}\,\varphi_{\mathrm{Hc}} \\
&\Delta_{\mathrm{dom}} && \varphi_{\mathrm{Hc}}\,\varphi_{\mathrm{He}} > \varphi_{\mathrm{Pc}}\,\varphi_{\mathrm{Pe}} \\
&\Delta_{\mathrm{H,Pc}} && \varphi_{\mathrm{Hc}}\,\varphi_{\mathrm{He}} > \varphi_{\mathrm{Pc}}^2 \\
&\Delta_{\mathrm{H,Pe}} && \varphi_{\mathrm{Hc}}\,\varphi_{\mathrm{He}} > \varphi_{\mathrm{Pe}}^2 \\
&\Delta_{\mathrm{inh,c}} && \varphi_{\mathrm{Hc}} > \varphi_{\mathrm{Pc}} \\
&\Delta_{\mathrm{inh,e}} && \varphi_{\mathrm{He}} > \varphi_{\mathrm{Pe}}
\end{aligned}
```

When both sides of a contrast are zero, the contrast is undefined and we count it on the null side. We also count all ties on the null side. Counting these on the null side makes the tests conservative. A failed refit counts as a zero dispersion, which puts a log₂ contrast at ±∞ on the side of the group that failed, so it need not be conservative. We therefore fixed acceptable failure rates before reading the results: at most 1% of the refits of a dataset, and for each gene at most 5% in any of its datasets. We flag the genes above the second rate and report how many significant dispersion-family calls they carry. For intervals, we take an end as having an infinite bound when at least 2.5% of its replicates are infinite on that side. An undefined replicate counts as −∞ for the lower end and +∞ for the upper, so it widens the interval on both sides. We did not studentize the contrast, so the test is accurate to first order where the estimator is regular. Near φ = 0 the dispersion estimates have a point mass at zero, so we measured the type I error and interval coverage there by simulation.&#32;

The standard error of a contrast came from its replicates. For the log₂ quantities and for raw α and κ, whose replicates can be infinite, it is the distance between the 2.5th and 97.5th percentiles divided by 3.92, the width of a 95% normal interval in standard deviations, and it is infinite when an end of the interval is. For raw φ and β it is the standard deviation of the finite replicates. These standard errors enter no test. They feed the precision summaries of the classes, the empirical Bayes comparison of quantities (Classification) and the coupling of the mean and dispersion contrasts.

In calculating p-values, we drew replicates in stages. First, each gene received 1,000 replicates. A gene received more replicates only where they could change a call. After each stage, we bounded the p-value that unlimited replicates would give by the Clopper–Pearson interval (Clopper and Pearson 1934) of its null-side share n₀/B at level 0.999, doubled for the sign test. With R discoveries among the m tests of its Benjamini–Hochberg family, the cutoff of a test lies between 0.05R/m and 0.05(R + 1)/m (Multiple testing). A test whose bound reached that band was unsettled, because more replicates could move it across the cutoff. A gene with an unsettled test received 10,000 fresh replicates, and 100,000 if a test was still unsettled after them (Besag and Clifford 1991; Gandy and Hahn 2014). The p-value and interval of each contrast were then calculated from the final stage for each gene. We calculated intervals and p-values for the mean contrasts and for those that need a dispersion fit (φ, α, β, and κ) separately so that a mean contrast that needed more replicates did not force more dispersion refits. The tests that decided whether a gene continued were its sign tests, each against the cutoff of its genome-wide family, and the equivalence and split tests of its current branch in each classification scheme, each against the cutoff of its branch (Classification). We report the genes with a test still unsettled after 100,000 replicates. The band of a test moves with the p-values of the other tests of its family, so for each family we also report the discoveries obtained with every p-value at the lower end and at the upper end of its Clopper–Pearson bound, which bracket the discoveries that unlimited replicates would give.

The first stage was run twice, from two seeds, and the second run served only to check that 1,000 replicates suffice. For the total, cis and trans contrasts of log₂ μ and log₂ φ we report the Spearman correlation of the per-gene standard errors between the two runs and the median and interquartile range of their ratio.

**Multiple testing.** We used the Benjamini–Hochberg procedure to control the false discovery rate across genes (Benjamini and Hochberg 1995). Each combination of contrast and quantity formed its own testing family. The tested contrasts were the total (Δ\_total), *cis* (Δ\_cis), *trans* (Δ\_trans), dominance (Δ\_dom), hybrid-to-parent (Δ\_H,Pc, Δ\_H,Pe), and allelic inheritance (Δ\_inh,c, Δ\_inh,e) contrasts. Each contrast that uses a hybrid allele dispersion, other than the log₂ cis and trans contrasts in which the scaling cancels, was tested twice, after the dispersion scaling (Hybrid dispersion scaling) in the main analysis and before it as a supplement, each version its own family. The equivalence tests and the split tests of the classification were adjusted within the branches of each scheme instead (Classification). The quantities included the log₂ mean, the raw burst frequency, and the log₂ and raw dispersion, burst size, and kinetic balance. A contrast whose observed fit failed, or a log₂, raw burst frequency, or raw kinetic balance contrast whose observed estimate was zero, has no p-value, and was not included. Each family was independently adjusted over the genes that it tested. We called a contrast significant when its adjusted p-value was below 0.05. The false discovery rate holds within each family, not across the collection of families. The gene-level contrasts and classes are the primary analyses; the co-expression, promoter and intrinsic-fraction tests are secondary; and the enrichment tests, called at an adjusted p-value below 0.2 (Enrichment), are exploratory.&#32;

**Hybrid dispersion scaling.** The hybrid alleles display a broad increase in the estimates of dispersion compared to the parents. This excess dispersion could be due to differences in culture conditions between the parents and the hybrid, ploidy, or a genome-wide property of the hybrid. The current design cannot disentangle these possibilities, so we classified genes after scaling the hybrid allele dispersions to account for this excess.&#32;

To estimate this excess, we compared the geometric means of the hybrid allele dispersions to the parental dispersions on the log₂ scale as a function of the observed per-genome hybrid mean expression. We fitted this log₂ ratio, log₂ Ξ, as a straight line in log₂ μ\_H by bisquare robust regression (Beaton and Tukey 1974) on a set of calibrator genes, and extended the same line beyond their range of log₂ μ\_H. The excess grows as expression falls, so a value held at the end of the range would under-correct genes expressed below it, and extending the line extrapolates instead. The bisquare weights give calibrators far from the line, such as genes with real dominance, little influence on it. These calibrator genes had finite log₂ dispersion estimates and log₂ total and *trans* dispersion contrasts that were both equivalent to zero (Classification), with the equivalence p-values of the first 1,000 bootstrap replicates adjusted across all genes by the Benjamini–Hochberg procedure as for the primary tests. The rule resembles that of the class No difference: conserved, with the total contrast in place of the *cis* contrast, but it does not require both sign tests to be non-significant, and it adjusts across all genes rather than within a branch. Because both contrasts are equivalent to zero, these genes have little *trans*-regulatory divergence. Equivalence needs precise estimates, so the calibrators lean toward highly expressed genes. For these genes, the two parental *trans* environments thus act similarly and any departure of the hybrid from the midparent reflects the dispersion scaling. Fitting on these genes also keeps any link between noise dominance and expression in the adjusted contrasts.

The depth offset is a known factor that fixes how the expected count of a cell scales with its library, and it is held fixed in every fit. We used Ξ in an analogous way to scale each hybrid allele's dispersion:

```latex
Y_{ri} \sim \mathrm{NB}\left(O_{ri}\,\mu_r,\ \Xi(\log_2 \hat{\mu}_{\mathrm{H}})\,\varphi_r\right), \qquad r = \mathrm{Hc}, \mathrm{He}
```

With Ξ evaluated at the gene's log₂ μ\_H and held fixed, the Cox–Reid fit of this model is the allele dispersion estimate φ̂\_r divided by Ξ:

```latex
\arg\max_{\varphi \ge 0}\ \ell^{\mathrm{CR}}_r\left(\Xi\varphi\right) = \frac{1}{\Xi}\,\arg\max_{\varphi \ge 0}\ \ell^{\mathrm{CR}}_r(\varphi) = \frac{\hat{\varphi}_r}{\Xi}
```

Every contrast that uses a hybrid allele dispersion carries this scaling, because it is formed from the scaled dispersion estimator. Within the hybrid, both alleles are scaled by the same factor, so the scaling cancels in the log₂ *cis* contrast and every log₂ ratio of the two alleles. On the raw scale it also scales the difference between the alleles, so the raw *trans* contrast compares the parental difference with a hybrid difference on the same footing. The F and CV² reported for the per-genome hybrid do not carry it: they took the arithmetic means of the two allele values of μ̂ and φ̂, as the raw contrasts do, with φ̂ before scaling.

**Scaling diagnostics.** The line needs at least 20 calibrators. For comparison, we fitted the same line to the genes whose first-stage total and trans contrasts were merely not significant, with adjusted p-values of 0.05 or more, and held it at its end values beyond their range. This comparison line enters no contrast. By equal-count deciles of log₂ μ\_H we report the median log₂ Ξ, the number of calibrators under each rule, the median Δ\_dom(log₂ φ) of the calibrators before and after the scaling, and the median of the comparison line. For each contrast of the hybrid with the parents we report the median log₂ φ contrast and the number of significant calls before and after the scaling. For the genes whose log₂ μ\_H lies outside the calibrators’ range, where the line is extended, we report their number and how far the extended line departs from the same line held at its end values, against a quarter of the margin.

**Mean-adjusted dispersion.** Across genes, log₂ φ falls as log₂ μ rises, so a gene whose mean changes also moves its expected dispersion. As a supplement we removed this dependence. For each group (Pc, Pe, Hc, He) we fitted a trend f\_r of log₂ φ in log₂ μ across the genes with φ̂ > 0, by robust local quadratic regression with span 0.5 on the observed fits of all cells of the group, held it at its end values beyond the genes' range, and held it fixed. The mean-adjusted dispersion of a gene in group r is the residual log₂ φ̂\_r − f\_r(log₂ μ̂\_r), evaluated at the group's own mean in the observed data and in every bootstrap replicate, so its contrasts carry the sampling error of μ̂ and φ̂ and treat the trends as known. Each group has its own trend, so a rise in noise shared by both hybrid alleles is absorbed by the trends, and the dispersion scaling was not applied. The contrasts of the mean-adjusted dispersion were tested, adjusted and classified as those of φ, with the same margin, but their tests did not decide how many replicates a gene received.

## Classification

**Approach.** In a hybrid, two alleles share one nucleus and one set of *trans*-acting factors. Differences in expression between the alleles are therefore a measure of *cis*-regulatory divergence alone (Wittkopp et al. 2004). A comparison of the hybrid difference to the difference between the parents then reveals *trans*-regulatory divergence, and a comparison of the hybrid with each parent reveals how expression is inherited. We classified each gene in three schemes, *cis*/*trans*, inheritance, and *trans* inheritance, each from two contrasts tested against zero. A test that fails to reject does not show that a difference is absent, so equivalence tests split the outcome of the two tests. A gene was called conserved, or assigned to one contrast alone, only when the data showed the other contrasts to be small.

**Primary contrasts.** Each scheme rests on two primary contrasts, X and Y, each tested against zero by the bootstrap sign test (Bootstrap tests of significance) and adjusted across genes (Multiple testing). Their difference X − Y and their sum X + Y split the genes in which both differ:

|  | Cis/trans | Inheritance | Trans inheritance |
| --- | --- | --- | --- |
| X | Δ\_cis | Δ\_H,Pe = x\_H − x\_Pe | Δ\_inh,e = x\_He − x\_Pe |
| Y | Δ\_trans | Δ\_H,Pc = x\_H − x\_Pc | Δ\_inh,c = x\_Hc − x\_Pc |
| X − Y | Δ\_cis − Δ\_trans | Δ\_total | Δ\_trans |
| X + Y | Δ\_total | 2Δ\_dom | 2Δ\_dom |

We classified μ, φ, β, and κ. In the inheritance schemes, X − Y and X + Y equal the listed contrasts exactly. In cis/trans, Δ\_cis and Δ\_trans come from separate hybrid cells (Statistical power), so Δ\_cis + Δ\_trans equals Δ\_total only in expectation, and Δ\_cis − Δ\_trans was computed from the two estimates in each replicate. The dispersion scaling divides both hybrid allele dispersions by the same factor Ξ (Hybrid dispersion scaling), so on the log₂ scale it cancels in the cis and trans contrasts, which compare the two alleles. In the two inheritance schemes, X and Y each compare a hybrid dispersion with a parental dispersion and carry the scaling, and only X − Y is free of it. The cause of the scaling is not known, so we classified φ, β, and κ in the two inheritance schemes twice, with the scaled hybrid dispersions in the main analysis and with the unscaled hybrid dispersions as a supplement.

**Equivalence.** A contrast Δ is equivalent to zero when the data show |Δ| < Δ₀, by two one-sided tests (Schuirmann 1987). Each is the bootstrap sign test with zero replaced by one margin, and the larger count on the null side sets the p-value:

```latex
p_E = \min\left(1,\ \frac{1 + \max\left(n_{+},\ n_{-}\right)}{1 + B}\right), \qquad n_{+} = \#\{b : \Delta^{(b)} \ge \Delta_0\}, \quad n_{-} = \#\{b : \Delta^{(b)} \le -\Delta_0\}
```

A replicate at ±∞ lies beyond the margin on its side, and an undefined replicate counts in both n₊ and n₋. The margin is fixed per quantity and applies to each primary contrast and to each split contrast, X − Y and X + Y. In the inheritance schemes X + Y = 2Δ\_dom, so Δ\_dom was tested against Δ₀/2, and compensation in cis/trans and additivity in inheritance were judged against the same margin. In terms of d and a, the hybrid is additive when |d| < Δ₀/2 and the parents are alike when |a| < Δ₀/2. For φ and β, Δ₀ = log₂(1.15), the difference the power analysis was designed to detect. For μ, Δ₀ = log₂(1.15) s\_μ/s\_φ, where s\_μ and s\_φ are the median standard errors of the total contrasts of log₂ μ and log₂ φ in the bootstrap that set the partition fractions, over the same genes (Estimating partition fractions). An equivalent mean contrast then lies within the same multiple of its standard error as an equivalent dispersion contrast, and the margins were fixed before the bootstrap tests. κ = 1/(μφ²) carries φ squared, so its margin is 2 log₂(1.15). These margins are the change in log₂ β and log₂ κ that a change of log₂(1.15) in φ alone produces. Both also carry the mean contrast (log₂ β = log₂ μ + log₂ φ, log₂ κ = −log₂ μ − 2 log₂ φ), but the mean margin is the fraction s\_μ/s\_φ of the dispersion margin, and s\_μ < s\_φ because μ is estimated more precisely, which we checked. A change in μ alone at its margin therefore moves log₂ β and log₂ κ less than a change in φ alone at its margin, and the margins of β and κ rest on their φ part. Changes in both at their margins at once could move log₂ κ by up to 2 log₂(1.15) plus the mean margin, which the counts at 1.5 times each margin cover. To show how the classes depend on this choice, we repeated every equivalence test at 0.75 and 1.5 times each margin, about log₂(1.11) and log₂(1.23) for φ, and report the class counts at all three margins; only the main margin decided how many replicates a gene received. A contrast can be shown equivalent only when its standard error is below about Δ₀/1.645, so the less precise primary contrast makes the other contrast's "only" or "dominant" class harder to reach. Beside the class counts we therefore report the median standard errors of X and Y and the share of genes below that bound, overall and by decile of expression.

**Comparing quantities.** Class counts do not compare the mean with the noise quantities fairly. log₂ μ is estimated more precisely than log₂ φ, so at the same true effect a mean contrast is called more often. We therefore estimated, for each quantity and for the total, *cis*, *trans* and Δ\_dom contrasts, the distribution of true effects across genes by empirical Bayes deconvolution (Stephens 2016). Each estimate was taken as its true effect plus a normal error with its bootstrap standard error. The true effects were modelled as a mixture of a point mass at zero and zero-centred normal distributions, with 20 standard deviations spaced evenly on the log scale from a tenth of the smallest standard error to twice the largest value of √(estimate² − SE²). The mixture weights were estimated by EM with a pseudocount of 9 on the null weight, as in Stephens (2016). Every gene with a finite standard error enters at its own precision, so imprecise genes inform the distribution less. A gene with an unbounded bootstrap interval has an infinite standard error, so its likelihood is the same for every set of mixture weights and it carries no information about the distribution of true effects. We left such genes out and report the number of genes used for each quantity and contrast. From the fitted distribution we report the null weight, the share of genes whose true effect exceeds the quantity's own margin Δ₀ (Δ₀/2 for Δ\_dom) and the common margin log₂(1.15), and the standard deviation of the true effects, each with a 95% percentile interval from 100 resamples of genes. Hybrid contrasts were taken after the shared shift. These shares, not the class counts, compare how much the mean and the noise quantities diverge.

**Classes.** Class names use Sc for the *S. cerevisiae* parent, Pc, and Se for the *S. eubayanus* parent, Pe. The two primary tests place each gene in one of five branches, and equivalence or sign tests split each branch into classes:

| Primary tests | Split | Cis/trans | Inheritance | Trans inheritance |
| --- | --- | --- | --- | --- |
| Neither differs | X and Y equivalent | No difference: conserved | No difference: conserved | No difference: conserved |
|  | Otherwise | No difference | No difference | No difference |
| X only | Y equivalent | Cis: only | Sc-like: dominant | Sc-like: dominant |
|  | Otherwise | Cis | Sc-like | Sc-like |
| Y only | X equivalent | Trans: only | Se-like: dominant | Se-like: dominant |
|  | Otherwise | Trans | Se-like | Se-like |
| Both, same sign | X − Y equivalent | Cis + trans: equal | Over- or underdominant: parents alike | Over- or underdominant: parents alike |
|  | X − Y differs | Cis + trans: cis larger, or trans larger | Over- or underdominant: nearer Sc, or nearer Se | Over- or underdominant: nearer Sc, or nearer Se |
|  | Otherwise | Cis + trans | Overdominant, or Underdominant | Overdominant, or Underdominant |
| Both, opposite signs | X + Y equivalent | Opposing: compensatory | Between parents: additive | Between parents: additive |
|  | X + Y differs | Opposing: cis larger, or trans larger | Between parents: partial Sc, or partial Se | Between parents: partial Sc, or partial Se |
|  | Otherwise | Opposing | Between parents | Between parents |

The group of a class is what the two primary tests establish. A split that resolves adds a sub-label, and a split that stays open leaves the bare group name. Every split has an equivalence outcome, a “differs” outcome for each direction that the primary tests leave open, and the open outcome, so a group has two classes when at most one primary contrast differs and four when both differ. When X and Y share a sign the split is X − Y, and when they oppose it is X + Y. In cis/trans both splits ask which part is larger: cis larger when the split contrast has the sign of X, |Δ\_cis| > |Δ\_trans|, and equal or compensatory when the parts balance. In inheritance the split names the parent the hybrid lies nearer. Between the parents, X + Y with the sign of X is partial dominance toward Sc, and a hybrid at the midparent is additive. Beyond both parents, X − Y = x\_Pc − x\_Pe with the sign of X places the hybrid nearer Sc, and equivalent parents are alike. The sign of X sets overdominance (X > 0, above both parents) or underdominance (below both). Reversing the signs of X and Y swaps which species is higher in cis/trans and leaves the class unchanged, but in inheritance it moves the hybrid from above both parents to below both, so over- and underdominance are separate groups. Sc-like means the hybrid differs from Se but not from Sc, and Sc-like: dominant adds that it is shown equivalent to Sc. A split contrast that is both equivalent to zero and different from zero differs by less than the margin, and the gene took the equivalent class. For trans inheritance, Sc and Se refer to the parental trans environments: Sc-like means that the hybrid trans environment acts as that of Pc, and over- or underdominance places the hybrid trans environment above or below both.

**Adjusting the split tests.** The primary tests fix the branch of a gene before any split test is read, so each split test was adjusted by the Benjamini–Hochberg procedure (Benjamini and Hochberg 1995) across the genes of its branch, separately for each test, quantity, and scheme. A gene was classified for a quantity only when both of its primary contrasts had a p-value. A gene in which both primary contrasts differed but the product of their estimates had no sign, as when an estimate is exactly zero, was classed as Ambiguous. We report the number of genes classified for each quantity and scheme.

**Descriptors.** With each class we report the share and ratio of its scheme (% cis and k\_cis, % Sc and k\_dom, % Sc\_trans and k\_dom,trans; Share and ratio descriptors), from the point estimates. They set no class, and given the class each determines the other.

**Agreement between quantities.** We compared the classes of two quantities gene by gene at the two levels at which the classes are built, the groups set by the primary tests and, within each group, its classes. For μ against each of φ, β and κ, in the cis/trans and the inheritance schemes, each cell of the table of the two classifications was tested against the hypergeometric distribution of its count given its row and column totals. The two-sided p-values were adjusted across the cells of each table by the Benjamini–Hochberg procedure at 0.01, and each cell was shaded by log₂\[(observed + 0.5)/(expected + 0.5)\]. For the cis/trans groups of μ and φ, μ and β, φ and β, and μ and κ, Cohen’s kappa (Cohen 1960) measured overall agreement, with a p-value from 2,000 permutations of one quantity’s labels, which keep both sets of class sizes. The Jaccard overlap of each group measured agreement class by class. Within each group of more than one class, kappa was computed on the genes in that group for both quantities, so agreement on the sub-labels is read apart from agreement on the groups. Ambiguous and unclassified genes were left out. β and κ contain both μ and φ, so part of their agreement with μ and φ follows from their definitions (Coupling of the mean and dispersion contrasts).

**Gene sets of the classes.** For enrichment tests, each cis/trans group and each resolved class within it formed a gene set for each quantity. Each set was split by the species whose allele or trans environment was higher, read from the sign of Δ\_cis in Cis, Cis + trans and Opposing and from the sign of Δ\_trans in Trans. No difference formed one set without a direction.

## Statistical power of *cis* and *trans* estimates

Since the parental ratio in the *trans* contrast comes from two independent sets of cells, its variance adds to that of the hybrid difference. Thus, if the same hybrid samples were used for both the *cis* and *trans* contrasts, *trans* would always be the less precise estimate, with lower power than *cis* to detect differences. In addition, the estimation error for *trans* would correlate negatively with that of *cis* (Fraser 2019). We resolved both problems by using a portion of the hybrid cells to estimate *cis* and the remaining hybrid cells to estimate *trans*:

```latex
N_{\mathrm{cis}} = \chi\,N_{\mathrm{H}}, \qquad N_{\mathrm{trans}} = (1-\chi)\,N_{\mathrm{H}}
```

where N\_H is the number of hybrid cells and χ the fraction assigned to *cis*.

Since the two subsets share no hybrid cells, the *cis* and *trans* estimates are independent and estimation errors in one do not affect the other. We also chose the partition such that the two contrasts have equal sampling variance, and therefore comparable power to detect an effect of a given size. The dominance, hybrid-to-parent, and allelic inheritance contrasts were estimated on the trans cells as well, so every contrast that draws on the hybrid alleles, apart from the cis contrast, is independent of the cis estimate.

**Variance of the *cis* contrast.** Both hybrid alleles are fit on the same *cis* cells, so the variance of the difference of their log₂ estimates includes their covariance. In large samples each variance and the covariance are inversely proportional to the number of cells used. The whole sum is therefore a constant divided by χN\_H. We call this constant σ²\_Δ,H, the per-cell variance of the hybrid allele ratio:

```latex
\begin{aligned}
\mathrm{Var}\left[\log_2 \hat{x}_{\mathrm{Hc}} - \log_2 \hat{x}_{\mathrm{He}}\right] &= \mathrm{Var}\left[\log_2 \hat{x}_{\mathrm{Hc}}\right] + \mathrm{Var}\left[\log_2 \hat{x}_{\mathrm{He}}\right] - 2\,\mathrm{Cov}\left[\log_2 \hat{x}_{\mathrm{Hc}},\ \log_2 \hat{x}_{\mathrm{He}}\right] \\
&= \frac{\sigma^2_{\Delta,\mathrm{H}}}{\chi\,N_{\mathrm{H}}}
\end{aligned}
```

The covariance comes from noise that the two alleles share. Allele expression varies through an extrinsic part, shared by both alleles of a cell and arising from cell size, cell-cycle state, and the levels of *trans*-acting factors, and an intrinsic part private to each allele, such as the bursting of its own promoter (Elowitz et al. 2002). The shared extrinsic part enters both allele estimates alike, so it lowers the variance of the *cis* contrast, and resampling each hybrid cell whole in the bootstrap keeps it.

**Variance of the *trans* contrast.** The *trans* contrast subtracts the hybrid allele ratio, measured on the remaining hybrid cells, from the parental ratio. The two parents are measured in different cells, so their estimates have no covariance, and the variance of the parental ratio is the sum of two terms:

```latex
\sigma^2_{\Delta,\mathrm{P}} = \mathrm{Var}\left[\log_2 \hat{x}_{\mathrm{Pc}}\right] + \mathrm{Var}\left[\log_2 \hat{x}_{\mathrm{Pe}}\right]
```

The parental cells and the *trans* hybrid cells are also disjoint, so the two parts of the *trans* contrast are independent and their variances add with no covariance. The fitted difference for the *trans* contrast is the parental log ratio minus the hybrid allele log ratio, with the two hybrid alleles fit only on the cells of the *trans* subset. Substituting these gives:

```latex
\mathrm{Var}\left\{\left[\log_2 \hat{x}_{\mathrm{Pc}} - \log_2 \hat{x}_{\mathrm{Pe}}\right] - \left[\log_2 \hat{x}_{\mathrm{Hc}} - \log_2 \hat{x}_{\mathrm{He}}\right]\right\} = \sigma^2_{\Delta,\mathrm{P}} + \frac{\sigma^2_{\Delta,\mathrm{H}}}{(1-\chi)\,N_{\mathrm{H}}}
```

**Balancing statistical power.** To balance statistical power between *cis* and *trans* estimates, we set the *cis* variance equal to the *trans* variance and solved for χ. Multiplying both sides by the number of hybrid cells and dividing by the per-cell variance gives:

```latex
\begin{aligned}
\frac{\sigma^2_{\Delta,\mathrm{H}}}{\chi\,N_{\mathrm{H}}} &= \sigma^2_{\Delta,\mathrm{P}} + \frac{\sigma^2_{\Delta,\mathrm{H}}}{(1-\chi)\,N_{\mathrm{H}}} \\
\frac{1}{\chi} &= \frac{N_{\mathrm{H}}\,\sigma^2_{\Delta,\mathrm{P}}}{\sigma^2_{\Delta,\mathrm{H}}} + \frac{1}{1-\chi}
\end{aligned}
```

The partition now depends on the data through a single ratio, γ. It divides the parental variance by the variance a hybrid allele ratio would have if all hybrid cells were used, so it measures the fixed parental variance in units of the best precision the hybrid can achieve:

```latex
\gamma = \frac{N_{\mathrm{H}}\,\sigma^2_{\Delta,\mathrm{P}}}{\sigma^2_{\Delta,\mathrm{H}}} \quad\Longrightarrow\quad \frac{1}{\chi} = \gamma + \frac{1}{1-\chi}
```

Multiplying through by both denominators and collecting terms gives a quadratic in the *cis* fraction with two roots:

```latex
\begin{aligned}
1 - \chi &= \gamma\,\chi\,(1-\chi) + \chi \quad\Longrightarrow\quad \gamma\,\chi^2 - (2 + \gamma)\,\chi + 1 = 0 \\
\Longrightarrow\quad \chi &= \frac{(2 + \gamma) \pm \sqrt{(2 + \gamma)^2 - 4\gamma}}{2\gamma} = \frac{(2 + \gamma) \pm \sqrt{\gamma^2 + 4}}{2\gamma}
\end{aligned}
```

The root with the minus sign is the balanced partition (the root with the plus sign exceeds one).

When the parental variance is negligible compared to the hybrid variance (γ → 0), the optimum is an even partition. When the parental variance is much larger than the hybrid variance, the partition falls as the inverse of the ratio. Power is therefore equalized by moving hybrid cells from estimating *cis* to estimating *trans* as the parental variance grows:

```latex
\begin{aligned}
\gamma \to 0&: \quad \sqrt{\gamma^2 + 4} \approx 2 + \frac{\gamma^2}{4} \;\Longrightarrow\; \chi \approx \frac12 - \frac{\gamma}{8} \\
\gamma \to \infty&: \quad \chi \approx \frac{1}{\gamma}
\end{aligned}
```

**Separate partitions for each quantity.** The variance-balanced partition depends on the parental variance relative to the hybrid variance, which differs among quantities. Estimates of φ carry larger and more skewed sampling error than estimates of μ, and kinetic balance and burst size carry additional sampling error beyond this. We therefore estimated γ separately for each. We set each partition from the log₂ variances, using the same partitions for the raw contrasts. Since genes already differ in their ratio of parental to hybrid variance, the partition pooled across genes makes the power of the *cis* and *trans* contrasts comparable rather than identical, on either scale.

For the kinetic balance and burst size partitions, the fits of the mean and the dispersion need to be on the same cells. When the counts follow the NB, the estimation errors of the fitted mean and dispersion are uncorrelated. However, when the counts do not follow the NB, the covariance between these errors depends on the third central moment of the expression factor. This covariance shrinks as 1/N, as do both variances, so the correlation does not fall as the sample grows (Appendix F). The bootstrap standard errors of the kinetic balance and burst size contrasts include this covariance.

**Estimating partition fractions.** To estimate χ for each quantity, we first estimated σ²\_Δ,H and σ²\_Δ,P. We bootstrapped cells from the undivided hybrid and from both parents, refitting the hybrid alleles on the same resampled cells in each replicate to preserve their covariance. Because per-gene ratios of squared bootstrap standard errors are noisy and right-skewed, we pooled the variance components across genes by their medians. The pooled γ is the ratio of their medians across genes. For the dispersion, burst size, and kinetic balance the medians ran over genes with no zero or failed bootstrap replicates in the groups compared:&#32;

```latex
\begin{aligned}
\hat{\sigma}^2_{\Delta,\mathrm{H},g} &= N_{\mathrm{H}}\,\widehat{\mathrm{Var}}\left[\log_2 \hat{x}_{\mathrm{Hc},g} - \log_2 \hat{x}_{\mathrm{He},g}\right], \qquad \hat{\sigma}^2_{\Delta,\mathrm{P},g} = \widehat{\mathrm{Var}}\left[\log_2 \hat{x}_{\mathrm{Pc},g} - \log_2 \hat{x}_{\mathrm{Pe},g}\right] \\
\hat{\gamma} &= \frac{N_{\mathrm{H}}\,\mathrm{median}_g\,\hat{\sigma}^2_{\Delta,\mathrm{P},g}}{\mathrm{median}_g\,\hat{\sigma}^2_{\Delta,\mathrm{H},g}} = \frac{\mathrm{median}_g\,\widehat{\mathrm{Var}}\left[\log_2 \hat{x}_{\mathrm{Pc},g} - \log_2 \hat{x}_{\mathrm{Pe},g}\right]}{\mathrm{median}_g\,\widehat{\mathrm{Var}}\left[\log_2 \hat{x}_{\mathrm{Hc},g} - \log_2 \hat{x}_{\mathrm{He},g}\right]}
\end{aligned}
```

Since these estimates do not use *cis* or *trans* point estimates (only variance), they have negligible effect on the type I error of the *cis* and *trans* tests (Wittes and Brittain 1990). We ordered the hybrid cells by library size and assigned evenly spaced positions along that order to cis and the rest to trans, so the hybrid cells used for *cis* and *trans* span the full range of sequencing depth.

**Pilot genes and replicates.** The pilot used the genes detected in at least 10% as many cells as the smallest group holds in all four groups, with an abundance floor of 0.001 reads per cell at the shallowest group in place of the 0.10 of the gene filter, because it reads only variances. Each gene received 1,000 replicates drawn from a seed set by its name, so its draws do not depend on how the genes are divided among jobs. For each group we also report the median standard errors of log₂ φ and log₂ μ over the genes with no zero or failed replicates and the median of their ratio, which measures how much less precisely the dispersion is estimated than the mean.

A table of partition sizes gives, for each quantity, γ̂, χ, the number of genes pooled, and the numbers of cis and trans cells. It flags any partition with fewer than 800 cis or trans cells, because the derivations drop terms of order 1/N (Model assumptions).

## Power of the tests by simulation

We measured the power of the dispersion tests by simulation, with the estimators and the test of the analysis: the ratio mean and the Cox–Reid dispersion of each group, and the bootstrap sign test (Bootstrap tests of significance) with Benjamini–Hochberg adjustment. As in the analysis, a failed bootstrap refit counted as a zero dispersion, and a dataset whose observed fit was zero or failed in a group had no log₂ contrast and no p-value. The effect in every simulation was a ratio of burst frequencies α between groups, so the true log₂ dispersion contrast had the size of the log₂ ratio. A ratio of 1 gave the type I error. A ratio of 1.15, a 15% change of φ, is the equivalence margin Δ₀ = log₂ 1.15 of the dispersion classes (Classification), so its power is the power at the difference on which the equivalence calls turn.

**Total contrast.** The first simulation drew two independent groups of N cells each, as in the total contrast between the parents. Counts in the reference group were NB with mean count μ and size α, and counts in the second group had the same mean count and size α divided by the ratio. Cell offsets were lognormal with mean 1 and coefficient of variation 0.8. The grid crossed ten values of μ doubling from 0.25 to 128 counts per cell, ten values of α doubling from 0.5 to 256, N of 400, 800, 1,600 and 2,400 cells, and ratios of 1, 1.1, 1.15, 1.25, 1.5, 1.75, 2, 3, 4, 6, 8 and 12. Each grid point held 1,000 datasets, each tested with 1,000 bootstrap replicates, the number used in the first stage of the analysis.

We measured power at the false discovery rate of the analysis. The share of genes called is the share of true effects times the power, so it falls short of the share of true effects where power is low. The share of truly different datasets was therefore set to the share of nonzero true effects behind the parental log₂ dispersion contrast, one minus the null weight of the empirical Bayes deconvolution (Classification), bounded between 0.02 and 0.5. The share of genes called (q < 0.05) served as a second scenario for the simulated classes. For each ratio above 1, we pooled the null datasets with a random subset of the alternative datasets in that proportion, adjusted the p-values of the datasets that had one by Benjamini–Hochberg, and took power as the share of the sampled alternatives called at q < 0.05, an untested alternative counting as not called. Power was averaged over 50 random subsets. At a ratio of 1 we report the share of tested datasets with p < 0.05. From the power curves we report the minimum detectable ratio, the smallest ratio of the grid with power of at least 0.8, and the power at the margin ratio 1.15 at every grid point.

**Cis and trans contrasts.** The second simulation reproduced the hybrid design, in which the *cis* contrast compares the two alleles in the same hybrid cells and the *trans* contrast subtracts the hybrid allele ratio, measured on the remaining hybrid cells, from the parental ratio. Two alleles of a cell share extrinsic variation, which lowers the variance of the *cis* contrast (Variance of the cis contrast), so the simulated alleles had to be correlated within a cell while each kept an exact NB distribution, as the parents do.

We built each pair of alleles from shared gamma variables. Each allele’s expression factor was the sum of a gamma variable shared by the two alleles and a gamma variable private to the allele, divided by the allele’s size α\_r. The shared variable had a shape equal to a fraction, between 0 and 1, of the smaller allele size, and each private variable had shape α\_r minus that shared shape. A sum of independent gamma variables of one rate is gamma, so each factor is exactly gamma with mean 1 and variance 1/α\_r = φ\_r, and Poisson counts with this factor are exactly NB with size α\_r. The correlation of the two factors is the fraction times √(α\_min/α\_max), which equals the fraction when the allele sizes are equal and falls below it as their ratio grows. We call the fraction the allele correlation. Every allele was therefore exactly NB, and the *cis* and *trans* contrasts carried the same true effect by construction.

In each dataset the *cis* cells carried a *cis* effect, and the parents with the *trans* cells carried a *trans* effect, so each contrast was tested at its own effect. In the *cis* cells the *S. cerevisiae* allele had size α and the *S. eubayanus* allele size α divided by the ratio. The parents differed by the same ratio, and both alleles of the *trans* cells had size α, so the *trans* contrast had the same true size as the *cis* contrast. Before the simulation we checked the generator on 100,000 cells at every combination of mean, size and allele correlation of the grid, for equal sizes and for the largest ratio: a Kolmogorov–Smirnov test of the gamma law, the correlation of the two factors, each allele’s Cox–Reid φ, the log₂ *cis* effect and the covariance of the counts, each required to lie within 4.5 standard errors of its target.

The design was the real one. The simulation used the numbers of hybrid and parental cells of the data, set the hybrid allele mean from the parental mean by the observed ratio of hybrid allele to parental offsets, averaged over the two genomes, and divided the hybrid cells into *cis* and *trans* cells at χ of 0.1, 0.2, 0.3, 0.4 and 0.5 and at the fractions the analysis chose for the mean and the dispersion. The allele correlations were 0, a control at which *cis* and *trans* should follow the total contrast, and the 10th, 50th and 90th percentiles, capped at 0.95, of the correlation of the two alleles’ Pearson residuals across genes, divided by the attenuation √(R\_Hc R\_He) (Intrinsic and extrinsic noise), for genes whose attenuation exceeded 0.2. This disattenuated correlation approximates the latent allele correlation and is not a fitted parameter. The grid crossed mean counts of 4 and 16 per cell, α of 2 and 8, these allele correlations, and ratios of 1, 1.15, 1.25, 1.5, 2, 3, 4, 6 and 8, with 200 datasets per grid point.

Each dataset was tested with 2,000 bootstrap replicates that resampled the parental cells and the undivided hybrid cells, each copy keeping its *cis* or *trans* membership, as in the analysis. We tested the log₂ dispersion contrast, which carried the effect, and the log₂ mean contrast, which carried none and served as a second check of the type I error. We also tested both contrasts on both axes for equivalence to zero (Classification), against log₂ 1.15 for the dispersion and the margin of the mean for the mean. Power at the false discovery rate was computed as for the total contrast, from the 2,000 replicates of each dataset without staging. With 2,000 replicates the smallest p-value is 2/2,001, so when the number of alternatives that would have to reach this floor for any call exceeded a tenth of the alternatives, every table reported the share of datasets with p < 0.05 instead.

From this simulation we report, for each contrast, the power curves, the type I error at a ratio of 1 with its binomial standard error √(0.05 × 0.95/200), the share of datasets with a p-value, the power at the margin ratio 1.15, and the minimum detectable log₂ ratio at 80% power, interpolated linearly in the log₂ ratio, with its ratio of *trans* to *cis*. At a ratio of 2 we report the fraction χ at which *cis* and *trans* reach equal power, interpolated between neighbouring fractions. Under the null we report the standard deviation of each observed contrast across datasets. At χ = 0.5, where *cis* and *trans* use equal numbers of hybrid cells, the excess variance of *trans* over *cis* multiplied by N\_p, the harmonic mean of the two parental cell numbers, estimates the constant of the approximation that the *trans* variance exceeds the *cis* variance by 4/N\_p, which for unequal parents reads 2/N\_Pc + 2/N\_Pe. We report this constant on the log₂ and the natural-log scales for each allele correlation. On the dispersion axis we also report the share of datasets whose *cis* or *trans* contrast was shown equivalent to zero at p < 0.05, at a ratio of 1 and at the margin ratio, where this share is the false-positive rate of the equivalence test.

**Direction of the asymmetry.** The *trans* contrast adds the variance of the parental ratio to that of a hybrid allele ratio, so with equal numbers of hybrid cells it is always the less precise contrast and has the lower power to detect an effect of a given size. The partition (Balancing statistical power) equalizes the two variances only at the pooled ratio γ. For a gene whose parental variance is larger relative to its hybrid variance than γ implies, and at any χ above the fraction of equal power, *trans* remains the less powerful contrast. An effect is then more often missed in *trans* than in *cis*, so genes with both effects fall more often into the Cis group than into Cis + trans or Opposing. The less precise *trans* contrast is also harder to show equivalent to zero, so the same asymmetry makes Cis: only harder to reach, and such genes stay in the bare Cis class. The ratio of the minimum detectable effects of *trans* and *cis*, and the fraction of equal power set against the χ the analysis used, measure the size of this asymmetry.

**Classes of simulated genes.** To measure how the asymmetry moves genes between the regulatory classes, we classified simulated genes by the two-test scheme of the analysis (Classification). In the rows of the *cis* and *trans* simulation at the partition fraction the analysis chose for the dispersion, each dataset was also built into four worlds on the dispersion axis, with *cis* and *trans* formed on the same cells as in the analysis:

- null: every group had size α;
- *cis* only: the *S. eubayanus* parent and the *S. eubayanus* allele of every hybrid cell had size α divided by the ratio, so the *cis* and total contrasts had the size of the log₂ ratio and *trans* was zero;
- *trans* only: the *S. eubayanus* parent alone had size α divided by the ratio, so *trans* had the size of the total contrast and *cis* was zero;
- equal: the *S. eubayanus* allele of every hybrid cell had size α divided by the ratio and the *S. eubayanus* parent size α divided by the squared ratio, so *cis* and *trans* each had the size of the log₂ ratio.

For every world we computed the estimate, the sign-test p-value and the equivalence p-value against log₂ 1.15 of the *cis*, *trans*, *cis* − *trans* and total log₂ dispersion contrasts. In the analysis each primary contrast is adjusted across all genes, which mix genes with and without effects. Each Benjamini–Hochberg family of the simulation therefore pooled the null datasets with a random subset of the datasets of one world at one ratio, in the proportion used for power, and 50 such families were formed. Within each family the *cis* and *trans* p-values were adjusted over the datasets that had one, the split tests were adjusted within each branch, and every dataset was classified as a gene is in the analysis, or left unclassified when it had no q-value for *cis* or *trans*. The family of the null world held the null datasets alone. These classes rest on the 2,000 replicates of each dataset, without staging.

For each world and ratio we report the share of its datasets in each class and the share of the null datasets of the same families in each class, averaged over the families. For each world with an effect we also report the share in the group that its effect defines (Cis, Trans or Cis + trans), the share that also carries the sub-label it defines (Cis: only, Trans: only or Cis + trans: equal), the share in No difference and the share in any other group.

## Cell state

The two parents were grown together in one culture and the hybrid in another, so every contrast between parental and hybrid cells, including the *trans* and dominance contrasts, also carries any difference between the two cultures. One such difference is visible in the cells. A program of glucose derepression and induced stress response varies among cells, and its stress-response score exceeds 2.5 in 4.0% of *S. cerevisiae* and 5.9% of *S. eubayanus* parental cells but in only 0.25% of hybrid cells. *Appendix E* scores each cell for this program from twenty marker genes and refits every contrast with the score in the mean. A significant contrast is flagged when its conditioned interval contains zero while the interval of its change between the unconditioned and conditioned fits excludes zero. The unconditioned estimates and tests remain the main analysis.

## Co-expression

**Residual correlations.** To ask whether the connections among genes diverged, we correlated the noise of pairs of genes across cells. For gene g in cell i of group r we took the Pearson residual of the offset NB fit. The residual removes the mean and the library depth and puts every gene on a common variance scale, so the correlation of two residuals measures how the genes fluctuate together. A residual with a fitted mean of zero was set to zero:

```latex
\rho_{gg',r} = \mathrm{cor}_i\left(\frac{y_{gri} - \hat{M}_{gri}}{\sqrt{\hat{M}_{gri} + \hat{\varphi}_{gr}\hat{M}_{gri}^2}},\ \frac{y_{g'ri} - \hat{M}_{g'ri}}{\sqrt{\hat{M}_{g'ri} + \hat{\varphi}_{g'r}\hat{M}_{g'ri}^2}}\right), \qquad \hat{M}_{gri} = O_{ri}\,\hat{\mu}_{gr}
```

**Genes.** A correlation between two genes whose counts are dominated by Poisson noise mostly measures that noise. In a cell with expected count M\_i, the share of a gene's count variance that is biological is φM\_i/(1 + φM\_i), and we averaged this share over the cells of each group, since each cell’s residual is standardized by its own variance. Among the genes in which every contrast was defined (Informative estimates), we kept the 300 most highly expressed genes of each of the four groups, Pc, Pe, Hc, and He, and every other gene whose biological share exceeded 0.3 in every group, since a pair is compared in every group. Every selected gene was analyzed in all four groups.

**Shrinkage.** With many genes and fewer cells, sample correlation matrices are noisy, so for the axes of divergence we shrank each correlation matrix toward the identity (Schäfer and Strimmer 2005). Every correlation off the diagonal was multiplied by one minus the analytic shrinkage intensity, the summed estimated variance of the pairwise correlations divided by their summed squares, clipped to lie between zero and one. Noisier matrices therefore contract more. Because the intensity is estimated separately for each matrix, groups that differ in cell number or noise contract by different amounts, which would make a shrunk contrast nonzero even when the true correlations are equal. Contrasts and tests for single pairs therefore used unshrunk correlations.

**Decomposition.** We decomposed the divergence of each pair's correlation into the contrasts used for single genes (*Contrasts and significance*). The *cis* contrast compares the correlations of the pair within each genome in the same hybrid cells. The *trans* contrast is the part of the parental difference that the *cis* contrast leaves unexplained. The dominance contrast compares the average of the two within-genome correlations in the hybrid with the average of the two parental correlations, so the hybrid is compared with its haploid parents genome by genome. Correlations were compared on their own scale:

```latex
\begin{aligned}
\Delta_{\mathrm{cis}}(\rho_{gg'}) &= \rho_{gg',\mathrm{Hc}} - \rho_{gg',\mathrm{He}} \\
\Delta_{\mathrm{trans}}(\rho_{gg'}) &= \left(\rho_{gg',\mathrm{Pc}} - \rho_{gg',\mathrm{Pe}}\right) - \left(\rho_{gg',\mathrm{Hc}} - \rho_{gg',\mathrm{He}}\right) \\
\Delta_{\mathrm{dom}}(\rho_{gg'}) &= \tfrac12\left(\rho_{gg',\mathrm{Hc}} + \rho_{gg',\mathrm{He}}\right) - \tfrac12\left(\rho_{gg',\mathrm{Pc}} + \rho_{gg',\mathrm{Pe}}\right)
\end{aligned}
```

The total contrast, the allelic inheritance contrasts, k\_dom, and k\_dom,trans follow from these three as for single genes (*Derived contrasts*). The allelic inheritance contrasts of a pair compare its correlation within one genome in the hybrid with its correlation in that genome's parent, so they show whether the connection between two genes moves when its genome enters the hybrid *trans* environment. Because the hybrid is noisier, its within-genome correlations can differ from the parental correlations by a shift shared by most pairs. We grouped pairs into deciles of the average observed log₂ μ\_H of their two genes and subtracted from Δ\_dom(ρ\_gg′) the median of the observed Δ\_dom(ρ\_gg′) over the pairs of its decile. The decile medians were computed once from the observed data and subtracted unchanged in every bootstrap replicate, as for single genes. A shift shared by both genomes of the hybrid cancels in the cis and trans contrasts.

**Partition.** Pairs used the partition of the hybrid cells that single genes use for the dispersion (Statistical power). The *cis* contrast used its *cis* cells, and the *trans* and dominance contrasts used the remaining hybrid cells, as for single genes. That partition balances the power of the *cis* and *trans* dispersion contrasts of single genes, so for pairs the two contrasts have comparable but not balanced power.

**Inference for pairs.** Each bootstrap replicate resampled the cells of each parent and resampled the hybrid cells once for both alleles, so the two alleles of a cell stayed paired and each copy kept its partition membership. The residuals were held at the observed fits, and each replicate recomputed the unshrunk correlations and every contrast from the resampled residuals, with the fixed decile shift subtracted from Δ\_dom(ρ\_gg′). Each contrast was tested with the bootstrap sign test (Bootstrap tests of significance), and its standard error is the standard deviation of its replicates. With m pairs, BH can call a contrast at the p-value floor 2/(B + 1) only once about m(2/(B + 1))/0.05 pairs reach that floor, thousands of pairs at 5,000 replicates. Pairs therefore received replicates in stages, as genes do (Bootstrap tests of significance): every pair received 5,000, and a pair received 20,000 fresh replicates, then 100,000, while a test that decides its call was unsettled. A later stage recomputed only the correlations of the unsettled pairs, each as the mean product of the standardized residuals of its two genes over the resampled cells, which equals the Pearson correlation of the full replicate. For each contrast we report the p-value floor at each stage, the pairs BH needs at that floor, the pairs at their final floor, the pairs still unsettled after the last stage, and the range of discoveries within the Monte Carlo bounds of the p-values. We adjusted the p-values across all pairs within each contrast (Multiple testing) and called a contrast significant when its adjusted p-value was below 0.05. Pairs were classified as single genes are (Classification), with the same schemes, labels and tests: in each scheme the primary contrasts were tested by the sign test and adjusted across pairs, and equivalence and split tests, adjusted within each branch, split the outcome. The pair margin was set as the mean margin of single genes: the dispersion margin times the ratio of the median standard error of the parental correlation difference, (1 − r²)/√(n − 1) from the observed parental correlations, to the median standard error of the parental log₂ φ contrast, so an equivalent pair contrast lies within the same multiple of its standard error as an equivalent dispersion contrast. Δ\_dom(ρ\_gg′) was tested against half the margin, as for genes, and k\_dom and k\_dom,trans are reported as descriptors.

**Bootstrap checks for pairs.** The pair bootstrap was run twice from two seeds, and for every contrast we report the Spearman correlation of the pair standard errors between the runs and the median and interquartile range of their ratio. To check the reliability floor of the gene set, we compared each pair’s bootstrap standard error with the square root of the product of its two genes’ biological shares, the attenuation that counting noise predicts, by their Spearman correlation and by the median standard error of the pairs kept at each candidate floor.

**Attenuation and composition.** A residual correlation is the biological correlation attenuated by about √(R\_g R\_g′), the biological shares of the two genes in that group, and the groups differ in depth, cell number and dispersion, so two groups that share a biological correlation can differ in observed correlation. As a sensitivity analysis, we divided each group’s correlations by its own √(R\_g R\_g′) and report, per contrast, the Spearman correlation of the disattenuated and observed contrasts over pairs, the share of significant pairs whose disattenuated contrast keeps its sign, and the distribution of the attenuation difference between the groups compared. Given a cell’s library, the counts of two genes are multinomial, with covariance −Lq\_g q\_h, which gives two residuals a negative correlation of at most √(q\_g q\_h/\[(1 − q\_g)(1 − q\_h)\]) in size, q the gene’s share of the library. For each group we report the median and largest size of this term over the pairs beside the median observed total contrast. The tests and classes use the observed correlations.

**Axes of divergence.** We summarized each contrast matrix by its eigenvectors, ordered by the magnitude of their eigenvalues. These matrices were built from the shrunk correlations, with the hybrid alleles on the undivided hybrid cells rather than the *cis* and *trans* partitions. The partition balances power for the tests of single pairs, whereas the axes decompose divergence, and on common cells the total contrast is exactly the sum of the *cis* and *trans* contrasts for every pair. The eigenvalue of any total axis u therefore divides exactly into uᵀΔ\_cis(ρ)u and uᵀΔ\_trans(ρ)u. We tested the squared eigenvalue at each of the fifteen leading ranks against the squared eigenvalue at the same rank in permutation null draws. Residuals are standardized within each group, so pooling them mixes neither means nor dispersions. The total null pools the parental cells and reassigns them to two groups of the original sizes, the *cis* null swaps the residuals of the two alleles in a random subset of hybrid cells, and the *trans* null is the total null draw minus the *cis* null draw. The dominance null works within each genome. It pools the cells of the *S. cerevisiae* parent with the *S. cerevisiae* residuals of the hybrid cells, and the cells of the *S. eubayanus* parent with the *S. eubayanus* residuals, reassigns each pool to parental and hybrid groups of the original sizes, and recomputes Δ\_dom(ρ). Pooling hybrid with parental residuals removes the hybrid shift from the null draws, so each draw is centered by its own decile medians rather than by the observed shift.

**Axes: checks and interpretation.** For each contrast matrix we report the squared correlation between its off-diagonal entries and their reconstruction from the leading axis, which shows whether one shared factor describes it. Among the 40 axes of largest |eigenvalue| we interpreted those that carry at least 1% of the summed squared eigenvalues and whose loadings spread over at least 10 genes, by the participation ratio 1/Σ\_g v\_g⁴ of the unit loading vector v. For each such axis, a two-component Gaussian mixture of the loadings, started from their 25th and 75th percentiles, assigned each gene to a low or a high pole by a posterior probability above one half, and each pole of at least 5 genes was tested for enrichment of GO biological-process terms against the co-expression genes. Each null comprised 10,000 draws. The p-value of the axis at rank k was (1 + n\_k)/(1 + 10,000), with n\_k the number of draws whose k-th largest squared eigenvalue reached the observed one. The p-values were adjusted across the fifteen ranks of each matrix by the Benjamini–Hochberg procedure, and axes with an adjusted p-value below 0.05 were retained.

## Intrinsic and extrinsic noise

**Intrinsic fraction.** For each gene we measured the share of the hybrid’s allele noise that the two alleles do not share, the intrinsic fraction ω = σ²\_q/(σ²\_v + σ²\_q) of Appendix D. The extrinsic variance σ²\_v is the covariance of the expression factors of the two alleles, and the intrinsic variance σ²\_q is the variance private to each allele. Operationally they are the variance the alleles share and the variance specific to each allele. Reading them as extrinsic and intrinsic noise assumes that the offsets remove the technical variation the alleles share and that both alleles respond alike to shared factors. We estimated both from the scaled allele counts of all hybrid cells with the estimators of Appendix D and truncated each at zero, so ω runs from 0, when the alleles share all of their variation, to 1, when they share none. Truncation lifts a variance near zero and gathers ω at 0 and 1, so we report the share of genes truncated and the shares of ω at each end. A gene without a positive mean for both alleles, or with both variances at zero, has no ω. The same estimate of ω enters the ploidy shift of Appendix D.

**Reliability floor.** The intrinsic fraction is read from the biological variance left after Poisson counting noise, so it is imprecise for a gene whose biological variance is small against that noise. The estimators average the scaled counts of all cells with equal weight, and the scaled count of cell i has variance φ + 1/M\_i, so the reliability of an allele is R = φ/(φ + mean(1/M\_i)), the biological share of that variance averaged over cells, with M\_i = O\_iμ and μ and φ from the allele’s fit on all hybrid cells. We took the attenuation √(R\_Hc R\_He) as the measure of how well a gene’s ω is determined, and reported ω for the genes in which every contrast was defined (Informative estimates) and whose attenuation was at least 0.10.

We checked the precision of ω against the attenuation by bootstrap, on a sample of genes stratified by attenuation: up to 40 genes from each of 10 equal-count bins, so the sparse low-reliability end was represented. Each of 300 replicates resampled the hybrid cells with replacement, each cell keeping its two allele counts and offsets, and recomputed ω. For floors from 0.05 to 0.60 in steps of 0.05, we reported the number of sampled genes at or above the floor and their median bootstrap standard error of ω. A plot of ω against the attenuation, with bin medians, shows whether ω drifts with reliability.

**Sequencing depth.** The two alleles of a gene share a cell and its depth, so depth-dependent variation that the offsets leave in the counts would enter σ²\_v as shared noise and lower ω. We tested this on the same sample of genes in two ways. First, each allele’s offset-scaled counts, y/O, were correlated with the depth of the hybrid cell, L\_H/D. Second, the hybrid cells were divided into depth quintiles, σ²\_v and σ²\_q were estimated within each quintile with that quintile’s allele means, each variance was pooled over quintiles weighted by cell number, and ω was formed from the pooled variances. Allele covariance that runs across depth drops out of this estimate, so it matches the all-cell ω when shared biological noise drives the covariance and moves toward 1 when depth drives it.

**Classes.** For every regulatory and inheritance class of the mean, the dispersion, burst size, kinetic balance and the mean-adjusted dispersion, we reported the number of genes with an ω and the mean and variance of ω among them, with Ambiguous genes as a class of their own. A one-way ANOVA for each classification tested whether the class means of ω differ, with the between-class share of the total sum of squares as the effect size. Tukey’s honest significant difference test compared the classes pairwise only when the ANOVA gave p < 0.05.

**Relation to burst kinetics.** To ask whether genes whose noise diverged more between the species divide their noise differently between intrinsic and extrinsic parts, we computed the Spearman correlation of ω with the absolute total contrast of log₂ φ, of log₂ β and of log₂ κ across the genes with an ω.

## Promoter architecture

**Promoters.** Neither species has an annotated promoter set, so we defined promoters from each genome assembly, *S. cerevisiae* YPS1000 and *S. eubayanus* CBS12357ᵀ (version 3.2 of each), and its gene annotation. Each gene was placed by the coding features of the annotation, so its promoter is measured from the start codon. The promoter was the sequence upstream of the start codon, up to 300 bp or up to the nearest gene on the same chromosome, whichever was shorter. A promoter shorter than 50 bp was extended into the neighbouring coding sequence until it reached 50 bp and was flagged. Mitochondrial genes were excluded. Minus-strand promoters were reverse-complemented, so every promoter reads 5′ to 3′ toward its start codon.

**Sequence features.** We scored three features in one window, 50 to 200 bp upstream of the start codon, the window Basehoar et al. (2004) used to locate yeast TATA boxes. The TATA score was the highest log₂ odds, against a uniform base composition, of any 8-mer lying wholly in the window under the eight-position TATA box weight matrix of Bucher (1990), with a floor of 0.001 on the matrix’s zero entries. The Bucher matrix was derived from 502 eukaryotic RNA polymerase II promoters rather than from yeast promoters alone. The poly(dA:dT) length was the longest run of A, or of T, in the window, counting only the bases inside it. The predicted nucleosome occupancy was the mean occupancy over the window predicted by NuPoP (version 2.16.0; Xi et al. 2010), which models nucleosome positioning with a duration hidden Markov model. NuPoP ran its fourth-order model with its *S. cerevisiae* profile on both genomes, so both species were scored against one reference, and the *S. eubayanus* scores extrapolate that profile. Each chromosome was predicted in 250 kb windows with 7 kb of flanking sequence on each side, and positions NuPoP did not score, at assembly gaps and in stretches shorter than one nucleosome, were left out of the mean.

**Association with dispersion.** To test whether each feature tracks noise within a species, we regressed the logarithm of φ across genes on the feature, with the logarithm of μ as a covariate, separately for the allele of each species fitted in the *cis* cells of the dispersion partition of the hybrid. Genes with φ = 0 were left out. We report the coefficient of the feature, its p-value, and the R² that the feature adds to the model with log μ alone. Burst size was not tested separately, because log β = log μ + log φ makes its test identical to the dispersion test once log μ is a covariate.

**Divergence between species.** For every gene scored in both species we took the difference, *S. eubayanus* minus *S. cerevisiae*, of each feature, and of the position of the best TATA match and of the longest tract upstream of the start codon. A change in score at an unchanged position points to a substitution, and a change in position to an indel or a different site. We oriented each difference so that a positive value marks the *S. eubayanus* promoter as the one whose feature value published experiments tie to higher noise at a given mean: a higher TATA score, which raises burst size (Hornung et al. 2012), a shorter poly(dA:dT) tract, since nucleosome-disfavoring sequences lower noise through more frequent bursts (Dadiani et al. 2013; Sharon et al. 2014), or a higher occupancy, since promoters lacking a nucleosome-free region have larger bursts (Hornung et al. 2012). This reverses the sign of the poly(dA:dT) difference.

**Directional concordance.** We tested whether the allele whose promoter carries the feature value tied to higher noise is the noisier one, a direction fixed before the test from the published experiments above. The test used the genes whose regulatory class of the dispersion includes a significant *cis* contrast (the Cis, Cis + trans and Opposing groups), with a nonzero feature difference and a nonzero *cis* estimate. The *cis* contrast is log₂ φ\_Hc − log₂ φ\_He, so a gene was concordant when its feature difference and its *cis* contrast had opposite signs. Without any link between promoter and noise, concordance is not one half when the feature differences or the cis estimates lean toward one species. With a of n genes having a positive feature difference and b a cis estimate of the predicted sign, the expected concordant share is \[ab + (n − a)(n − b)\]/n². We therefore tested concordance against the permutation of the feature differences across the genes, which keeps both sign frequencies. Under this permutation the number concordant is 2X + n − a − b, with X hypergeometric, so the one-sided p-value is exact. We also report the expected share and a binomial test against one half. Dispersion was the primary test. Burst size was tested the same way, with its own classes and *cis* contrast, as a secondary test that is not independent of the first, because log₂ β = log₂ μ + log₂ φ. Kinetic balance has no predicted direction and was not tested.

To see whether concordance concentrates among the largest promoter differences, we divided the same genes into 10 equal-count bins of the absolute feature difference, reported the concordant share of each bin with a normal-approximation 95% interval, and fitted a logistic regression of concordance on the logarithm of the absolute difference.

**Candidate genes.** For each feature, and for the dispersion and burst size, we listed the genes in a class with a significant *cis* contrast whose absolute feature difference was at or above the 90th percentile over all genes, ranked by the absolute *cis* estimate. A score difference between two single genomes has no null distribution, so these lists rank genes for inspection and test nothing.

## Cell-level structure

**Datasets.** We clustered the cells of seven datasets: each parent, each hybrid allele, the two parents together, the hybrid with both alleles, and all four merged. A hybrid cell has a count vector for each genome, so it entered the two hybrid allele datasets as an *S. cerevisiae* view and an *S. eubayanus* view of the same cell. It entered the combined hybrid dataset and the merged dataset twice, once as each view, and the two views were clustered as separate columns. Every cell count and every test counted each hybrid cell once, through its barcode, and the comparisons of the two views paired them by cell.

**Normalization and dimension reduction.** Each dataset was processed in Seurat (version 5.5.1; Hao et al. 2024). Counts were log-normalized to 10,000 counts per cell. The number of variable genes came from the ranked standardized variances of Seurat’s variance-stabilizing selection: among genes with a standardized variance of at least 1, it was one more than the rank of the last drop between neighbouring genes larger than 0.1% of the range of that curve. All genes were scaled, and principal components were computed on the variable genes. We retained one more component than the last whose share of the summed component standard deviations exceeded the next component’s share by more than 0.05 percentage points.

**Clustering.** Cells were clustered by the Louvain algorithm (Blondel et al. 2008) on a nearest-neighbour graph of the retained components with Manhattan distance. We swept the resolution from 0.05 to 1 in steps of 0.05, set aside resolutions that gave one cluster or any cluster of fewer than 50 cells, and scored the others by mean silhouette width (Rousseeuw 1987) on the same distance. We chose the coarsest resolution whose silhouette was within 0.02 of the maximum, so that resolution rose only with a gain in separation.

A partition drawn through continuous variation can score well and still fail to reproduce, so we tested the stability of each dataset’s clustering by bootstrap. All 500 resamples of a dataset’s cells were drawn with replacement before any clustering. In the combined hybrid and merged datasets, a drawn hybrid cell brought both of its views. Each replicate reran normalization, variable-gene selection, scaling, principal components and clustering at the original settings and compared its partition with the original labels of the resampled cells by the adjusted Rand index (Hubert and Arabie 1985). Two resolutions were compared on the same resamples, the chosen one and the coarsest resolution on the run of equal cluster number that holds the highest silhouette, and the final clustering was the one with the higher mean adjusted Rand index. To check the choice of distance, the *S. cerevisiae* parent was also clustered with Euclidean distance at its final resolution, and the two partitions were compared by adjusted Rand index.

**Cluster identity and markers.** To compare clusters between groups we used the final clustering of the merged dataset, so every cell carries labels from one partition, and kept the clusters holding at least 50 cells of a group. For each genome we correlated the summed counts of each hybrid allele cluster with those of each cluster of its parent, and we correlated each *S. cerevisiae* parent cluster with the whole *S. eubayanus* parent. Parents and hybrid grew in different cultures, so the parent-to-hybrid correlations measure the culture as well as the genotype (Appendix E). In the hybrid, an *S. cerevisiae* view cluster and an *S. eubayanus* view cluster formed a pair when each was the other’s most frequent partner among the same cells.

To describe what distinguishes each cluster, we compared it with the other cells of its own dataset, at that dataset’s final clustering, for each parent and each hybrid allele, with Seurat’s default marker test. Markers with a fold change above 1.25 in either direction and an adjusted p-value below 10⁻²⁰ were split by direction and tested for over-representation of GO terms and KEGG pathways against the genes tested for that cluster (Enrichment and comparison with published data).

**Noise within and between clusters.** To ask how much of a gene’s noise follows the states the clusters capture, we divided each gene’s variance in each parent into within- and between-cluster parts at the parent’s final clustering. Counts were divided by the cell’s offset and then by their mean over cells, which puts the variances on the scale of the squared coefficient of variation. The within-cluster part was the cell-weighted mean of the cluster variances after subtracting each cell’s Poisson counting variance. The between-cluster part was the cell-weighted variance of the cluster means about the overall mean, less the part of each cluster mean’s sampling variance that does not cancel against the overall mean. These corrections make each part unbiased on average but do not make the two sum exactly to the total, and either can fall below zero. We report the ratio of the within- to the between-cluster part, with a negative within part set to zero and the ratio undefined when the between part is not positive.

We related this ratio to log₂ μ, log₂ φ and log₂ β of each parent’s fit by Spearman correlation and compared it between the two parents gene by gene. A one-way ANOVA of its log₁₀ tested whether it differs among the regulatory and inheritance classes of the mean, the dispersion and burst size, without Ambiguous genes, followed by Tukey comparisons when the ANOVA gave p < 0.05. To ask whether the clusters split the parental cells along the program of Appendix E, we correlated each gene’s between-cluster share, between/(within + between), with the absolute slope |τ| of its mean on the program score.

**Cluster means in the dispersion fit.** To bound the part of φ carried by the states the clusters capture, we refitted each gene of the matched set in each parent and each hybrid allele, on all cells of the group, with one mean per cluster of the dataset’s final clustering and one dispersion φ\_clust shared by the clusters. Each cluster mean was the ratio estimate over the cluster’s cells, and φ\_clust maximized the Cox–Reid adjusted log-likelihood, with the adjustment taken over all the cluster means and with the search range, the rule for φ = 0 and the restarts of φ̂\_r (Estimating μ and φ). A hybrid allele was fitted on its allele offsets (Hybrid allele offsets). A cluster without counts carries no information on φ and was left out of the fit.

If the expression factor is a cluster level c times a within-cluster factor with variance φ\_clust, then φ = (1 + Var c)(1 + φ\_clust) − 1, and we report the share 1 − φ\_clust/φ̂\_r, the part of φ carried by the cluster means. Clusters found on the same counts also absorb part of the noise of those counts, so the share is an upper bound on the part of φ due to the discrete states the clusters resolve. State variation within a cluster stays in φ\_clust. Each hybrid allele was also fitted with the clusters of the other allele view of the same cells, which are found without the allele’s own counts. Under the model of Appendix D these clusters follow the allele only through its extrinsic deviation, so the part of φ they carry is at most σ²\_v. For each group and clustering we report the quartiles of the share, the numbers of genes with φ\_clust = 0 and with a negative share, and the quartiles within each regulatory and inheritance group of the dispersion (Classification).

**Cell-state scores.** We scored every cell for the four transcriptional waves of the cell cycle, G1/S, the S-phase histone genes, G2/M and M/G1 (Spellman et al. 1998), for three metabolic modules, glycolysis (GO:0006096), oxidative phosphorylation (GO:0006119) and ribosome biogenesis (GO:0042254), each with its descendant terms, and for the derepression and stress program of Appendix E. Each wave used up to the first 10 genes present in the data from an ordered list of markers, and every wave had at least 5. A module’s score in a cell was the log₂ of its summed count plus 0.5, divided by the cell’s offset. Counting noise makes this score less precise in shallow cells, with a variance of about 1/(ln 2)² divided by the module count expected at the cell’s depth for the group’s median score, plus 0.5. Each score was standardized by its distance from the group’s median, divided by the square root of the counting variance plus a biological variance chosen so that the median absolute standardized score equals that of a standard normal variable, which puts groups sequenced to different depths on one scale. A hybrid cell was scored on its summed allele counts, so both allele views of a cell carry the cell’s scores. Each cell’s phase was the wave with the highest score, and a cell counted as in the program when its program score exceeded 2.5.

We compared the share of program cells between the groups by Fisher’s exact test and correlated each dataset’s first five principal components with every module score by Spearman correlation, to see which states the main axes of variation follow. For each cluster we tabulated the phase composition of its cells, its share of program cells and its mean module scores.

**Covariate-noise diagnostic.** To ask whether cell state left out of the model contributes to the measured noise, we related each gene’s Pearson residuals (Co-expression), from its fit to all cells of a parent or of a hybrid allele, to three cell-level covariates. Cell-cycle position was the first principal component of the standardized G1/S and G2/M scores. Metabolic state was a k-means clustering of the standardized glycolysis, oxidative phosphorylation, ribosome biogenesis and program scores, with 10 random starts for each of 2, 3 and 4 clusters and the number of clusters chosen by mean silhouette width. The third covariate was the program score. For each gene we computed the Spearman correlation of its residuals with cell-cycle position and with the program score, and the share of residual variance explained by metabolic state, from a one-way ANOVA, with a Kruskal–Wallis p-value. The p-values of each covariate were adjusted across genes by the Benjamini–Hochberg procedure. The fits were not refitted with these covariates.

**Composition sensitivity.** A weak association of residual noise with a covariate rules out a cell-state confound only if the groups compared also differ little along that covariate. We compared the two parents, and each parent with its genome’s view in the hybrid, along cell-cycle position, recomputed on a principal component shared by the two groups, and along each metabolic and program score. Each difference was measured by Cohen’s d with the pooled standard deviation, with a Wilcoxon rank-sum test reported as descriptive. The product of |d| and the larger of the two groups’ median per-gene effect sizes gives the shift in residual noise, in residual standard deviations, that a composition difference of that size could produce under a linear approximation. It is a sensitivity diagnostic rather than a bound, because a median effect size does not bound the effects of individual genes. The effect size was the absolute Spearman correlation for cell-cycle position and, for the metabolic and program scores, the square root of the share of residual variance explained by metabolic state. Each group’s scores were centred at its own median, so these comparisons measure differences in spread and in the tails, such as a rare program state, rather than in the typical level. The two hybrid alleles share their cells and therefore their scores, so the *cis* contrast compares alleles in identical cell states.

## Enrichment and comparison with published data

**Annotation.** Genes carry their *S. cerevisiae* systematic names, and every enrichment test used the *S. cerevisiae* Gene Ontology annotation (Ashburner et al. 2000) of the org.Sc.sgd.db package (version 3.21.0) and one download of the *S. cerevisiae* KEGG pathway map (Kanehisa and Goto 2000), made at the start of the run and used offline in every KEGG test, so all tests share one pathway release. Tests ran in clusterProfiler (version 4.16.0; Wu et al. 2021) in R 4.5.2.

**Over-representation.** Each gene set was tested for over-representation of Gene Ontology biological process, cellular component and molecular function terms and of KEGG pathways against the genes eligible for that set (Gene sets), with clusterProfiler’s default limits of 10 to 500 genes per term. GO results were reduced to non-redundant terms with clusterProfiler’s simplify function. Within each test the p-values were adjusted across terms by the Benjamini–Hochberg procedure (Benjamini and Hochberg 1995), and a term was called enriched at an adjusted p-value below 0.2. A set with fewer than two genes in the universe was not tested.

**Gene sets.** Each set was tested against the genes eligible for the contrast or classification it came from: the genes with a tested contrast for a total, cis or trans set, and the genes the scheme classified for a class set. Eligibility depends on expression and dispersion, so a common background of every gene with a defined contrast would let that dependence pass for enrichment. For the mean, the dispersion and burst size, the genes with a significant total contrast (q < 0.05) formed two sets, one for each species with the higher value. For the mean, the dispersion, burst size and kinetic balance, the regulatory classes were tested at the two levels at which they are built (Classification), one set for each group and one for each resolved sub-label, with Ambiguous genes in no set. Each set was split by direction, the species whose allele or *trans* environment gives the higher value, read from the sign of the *cis* contrast in the groups with a significant *cis* contrast and from the sign of the *trans* contrast in the Trans group. No difference has no direction and formed a single set. For each of these four quantities we also pooled every gene with a significant *cis* contrast, and separately every gene with a significant *trans* contrast, each split by the sign of that contrast. The direction of a dispersion set is that of φ, opposite to that of burst frequency α = 1/φ.

**Rank-based enrichment.** For the mean, the dispersion and burst size, we ranked the genes with a defined total contrast by its estimate and ran gene set enrichment analysis (Subramanian et al. 2005) of biological process, molecular function and cellular component terms in clusterProfiler, with the number of simple permutations set to 100,000 and a fixed seed for each test. This analysis uses every ranked gene and needs no significance cutoff on the genes.

**Intrinsic fraction.** The genes with an intrinsic fraction ω (Intrinsic and extrinsic noise) were split at the quartiles of ω into a low set, at or below the first quartile, an average set and a high set, at or above the third quartile. Each set was tested against all genes with an ω as the universe.

**Published noise measurements.** To check that the NB fits recover known gene-specific noise, we compared the fit of the *S. cerevisiae* parent, over the genes in which every contrast was defined, with three protein-level studies and four single-cell RNA-seq studies. From our fit we took μ, φ, the squared coefficient of variation implied by the NB, CV² = 1/μ + φ, and the burst size β = μφ.

The protein-level studies measured fluorescent reporters by flow cytometry. From Newman et al. (2006), GFP fusions in YEPD, we took the mean, the squared coefficient of variation CV², from the reported coefficient of variation in percent divided by 100, and the mean-corrected noise DM. From Keren et al. (2015), a YFP promoter library, we took the mean and CV² in glucose with amino acids, the condition closest to growth in rich medium. From Stewart-Ornstein et al. (2012), YFP fusions, we took the mean and the square of the total coefficient of variation. Fluorescence is in instrument units, so no dispersion was derived for these sources, and their implied Fano factor, the mean times CV², was compared by its ranks only.

The single-cell RNA-seq studies were read as count matrices. From Gasch et al. (2017) we took the unstressed cells, whose spike-in normalized values we rounded to integers after removing the spike-in rows. From Nadal-Ribelles et al. (2019) we summed the rows of each gene’s transcript start sites. From Jackson et al. (2020) we took the cells grown in YPD, which pool several genotypes, so differences between genotypes add to the cell-to-cell variation and their noise is an upper bound. From Jariani et al. (2020) we took the 12 h glucose sample. Identifiers were mapped to systematic names. We removed cells with libraries below 10,000, 500, 200 and 500 counts, and genes detected in fewer than 5, 5, 20 and 10 cells, in the order the studies are listed, and fitted every gene with the NB model of this study, with each cell’s library over the mean library of its study as the offset. The means of each study are then on the scale of its own depth, which leaves rank correlations unchanged.

We compared each study with our fit, and every pair of studies, by Spearman correlation of the mean, CV², φ and β over the genes both report, and correlated Newman’s DM with our φ. Rank correlations suit these statistics, which are heavy-tailed, and the protein-level values, which are in arbitrary units.

**Mean-adjusted noise.** For the NB, CV² = 1/μ + φ depends on the mean, so agreement in CV² partly repeats agreement in expression level. Following the idea of Newman’s DM, we expressed each gene’s noise relative to genes of similar abundance in the same dataset, as the residual of log CV² from a loess fit (span 0.3) of log CV² on log mean, fitted within each study and within our fit. We report the Spearman correlation of the mean with CV² within each dataset, and the Spearman correlation of each study’s mean-adjusted noise with ours. This adjustment serves only the comparison with published data and is distinct from the mean-adjusted dispersion of Contrasts and significance.

## Model assumptions

| Assumption | Statement | Used in |
| --- | --- | --- |
| Independent cells | Counts of different cells are independent given their offsets | Negative binomial model, Statistical power, Contrasts and significance |
| Bursty limit | The NB arises from bursty transcription, so α = 1/φ is the burst frequency in bursts per mRNA lifetime and β = μφ the burst size. A difference in mRNA decay rate between groups therefore appears as a difference in α and μ but not in β | Negative binomial model, Burst kinetics |
| Fixed offsets | Offsets are library sizes divided by D and are held fixed, although a gene's own counts enter its library size. Each hybrid allele takes the library of its own genome | Sequencing depth offset, Hybrid allele offsets |
| Fitted dispersion | The NB fit converges to the variance of the expression factor when that factor is gamma, a sufficient but not necessary condition | Negative binomial model, Hybrid allele offsets |
| Large samples | Every fit uses at least as many cells as the smaller parental group or the smallest cis partition, χ\_min N\_H, whichever is smaller, so terms of order 1/N are small and are dropped, except the plug-in bias of φ̂, which the Cox–Reid adjustment removes to first order. Partition sizes are reported in Statistical power | Estimating μ and φ, Contrasts and significance |
| Capture efficiency | UMI capture thins counts binomially, which leaves φ and α unchanged but scales μ and β. The depth offsets absorb a capture difference shared by every gene of a cell. A gene-specific capture difference between parental cells, or between parental and hybrid cells, enters the total, trans, and dominance contrasts in μ and β. A genome-wide capture difference between the hybrid alleles is removed by the allele offsets | Burst kinetics, Contrasts and significance |
| Hybrid allele counts | An allele count is drawn within the library of its own genome as a parental count is drawn within its library, so the observed allele library is its offset | Hybrid allele offsets, Appendix D |
| Multinomial UMI sampling | The UMIs of a cell, and of each genome of a hybrid cell, are a multinomial sample of its captured molecules, so the count of a gene is binomial given its library | Hybrid allele offsets, Appendix D |
| Finite libraries | The finite-library bias of each dispersion fit, about (1 + φ)/L\_eff plus a term from the count of the gene inside its own library, is small beside the equivalence margin, and it is reported and not corrected | Hybrid allele offsets, Appendix D |
| Zero estimates | A zero dispersion estimate is a valid boundary value and is kept, and a failed fit counts as zero in the bootstrap, because fits fail only when counts are low and noise is near the Poisson limit. A failed observed fit gives no contrast, and a zero observed estimate gives no log₂, raw burst frequency, or raw kinetic balance contrast | Contrasts and significance |
| Ploidy effects | Ploidy effects act equally on both alleles, so they cancel in the cis ratio and within each ratio of the trans contrast. A species-specific ploidy effect would remain in the trans divergence, and separating it requires diploid parental strains. A rise in noise shared by both hybrid alleles does not cancel in Δ\_dom and is removed by the dispersion scaling | Contrasts and significance |
| Relative measurement | Expected counts are measured relative to library size, so each group and each hybrid allele is known up to a scale factor of its library. The estimates therefore describe variability in relative transcript abundance, not in transcripts per cell. Averages of log₂ values turn these factors into a shift shared by every gene | Contrasts and significance |
| Cis effects independent of background | A cis sequence has the same effect in its parent and in the hybrid. A cis effect that changes with genetic background appears in the trans contrast, and Δ\_dom measures trans inheritance only to the extent that this holds | Contrasts and significance, Classification |
| Cross-allele covariance | In the cis kinetic contrasts, the covariance between the mean estimate of one allele and the dispersion estimate of the other is negligible | Contrasts and significance, Kinetic balance |
| Common partition ratio | One ratio γ of parental to hybrid variance, pooled by medians across genes, sets the partition for every gene of a quantity | Statistical power |
| Bootstrap test | Every contrast is tested by the side of zero on which its bootstrap replicates fall. Resampling hybrid cells whole keeps the extrinsic noise that the two alleles share | Contrasts and significance |
| Extrinsic and intrinsic parts | Allele expression factors divide into a shared extrinsic part and equal private intrinsic parts | Contrasts and significance, Appendix D |
| Working weights | The weighted moment estimator uses second moments alone and needs no gamma assumption. Its estimating equation is unbiased only with true means and fixed weights | Appendix C |
| Expression factors and offset | Expression factors are independent of the offset | Appendix D |
| Separate cultures | Parental and hybrid cells come from different cultures, so the *trans* and dominance contrasts carry any culture difference. Conditioning on the program score removes only the measured part | Appendix E |
| Log-linear state effect | A gene's mean count changes with the program score as 2^(τ\_r S\_gi), with the dispersion constant around that mean | Appendix E |

**Model checks.** We tested the assumptions that the data can check. The summed hybrid counts are offset by the whole library, so their fitted mean should equal the library-weighted average of the two allele means, and we required the largest log₂ difference to be below 10⁻⁸. The ploidy shift of Appendix D assumes that the two alleles share a dispersion. Under that assumption, log₂(φ̂\_Hc/φ̂\_He) divided by its pilot bootstrap standard error, which includes the covariance of the alleles, exceeds 1.96 in magnitude in about 5% of genes and centres on zero, and we report both. The per-genome hybrid dispersion, the geometric mean of the allele dispersions, should agree with the route through the summed counts, log₂ φ̂\_sum + Λ̂ (Appendix D), and we report their Spearman correlation and the median and spread of their difference. We report the Spearman correlation of φ̂ with μ̂ in each dataset. Finally, for 500 randomly chosen genes of the matched set, we fitted each parent and allele by maximum likelihood with and without a probability of an excess zero and compared the fits by AIC. We report the share of genes in which the zero-inflated fit lowers the AIC by more than 2 and by more than 10, and the median probability of an excess zero.

## Summary of estimators

The table gives where each estimator is defined and where it is used, and the display gives each estimator as it is computed. A variance estimate below zero is set to zero.

| Quantity | Defined in | Used in |
| --- | --- | --- |
| Depth offset | Sequencing depth offset | Every fit |
| Mean count | Mean estimator | Every mean contrast, fitted means M̂\_i |
| Dispersion | Estimating μ and φ | Parental and hybrid allele dispersions |
| Allele mean | Hybrid allele offsets | Cis, trans, and dominance mean contrasts |
| Allele dispersion | Hybrid allele offsets | Cis and trans dispersion contrasts, per-genome hybrid dispersion, burst quantities |
| Scaled allele dispersion | Hybrid dispersion scaling | Dispersion and burst contrasts that use a hybrid allele, except the mean-adjusted dispersion |
| Per-genome hybrid mean | Contrasts between groups | Dominance mean contrasts and burst quantities |
| Per-genome hybrid dispersion | Contrasts between groups | Dominance dispersion contrasts and burst quantities |
| Partition fraction | Statistical power | Cis and trans partitions of the hybrid cells |
| Burst quantities | Negative binomial model, Burst kinetics | Burst frequency, burst size, and kinetic balance contrasts |
| Ploidy shift | Appendix D | Reported only |

```latex
\begin{aligned}
&\text{Depth offset} && O_i = L_i/D, \qquad L_{\mathrm{Hc}i} \ \text{and} \ L_{\mathrm{He}i} \ \text{for the hybrid alleles} \\
&\text{Mean count} && \hat{\mu}_r = \frac{\sum_i y_{ri}}{\sum_i O_i}, \qquad \hat{M}_i = O_i\,\hat{\mu}_r \\
&\text{Dispersion} && \hat{\varphi}_r = \arg\max_{\varphi \ge 0} \ell^{\mathrm{CR}}_r(\varphi), \qquad \text{on the allele offsets for } r = \mathrm{Hc}, \mathrm{He} \\
&\text{Contrast p-value} && p = \min\left\{1,\ 2\left(1 + n_0\right)/\left(1 + B\right)\right\}, \qquad n_0 = \text{replicates on the null side of zero, ties and undefined replicates included} \\
&\text{Equivalence p-value} && p_E = \min\left\{1,\ \left(1 + \max(n_{+}, n_{-})\right)/\left(1 + B\right)\right\}, \qquad n_{\pm} = \text{replicates at or beyond } \pm\Delta_0, \ \text{undefined replicates in both} \\
&\text{Finite-library floor (reported)} && \left(1 + \hat{\varphi}_r\right)/L_{\mathrm{eff},r}, \qquad \frac{1}{L_{\mathrm{eff},r}} = \frac{\sum_i w_i \hat{M}_i^2/L_i}{\sum_i w_i \hat{M}_i^2}, \qquad w_i = \frac{1}{\left(1 + \hat{\varphi}_r\hat{M}_i\right)^2} \\
&\text{Scaled allele dispersion} && \hat{\varphi}_r/\Xi\left(\log_2\hat{\mu}_{\mathrm{H}}\right) \ \text{in the contrasts that carry the dispersion scaling} \\
&\text{Allele mean} && \hat{\mu}_{\mathrm{Hc}}, \ \hat{\mu}_{\mathrm{He}} \ \text{from the mean count, with no rescaling} \\
&\text{Per-genome hybrid mean} && \log_2\hat{\mu}_{\mathrm{H}} = \tfrac12\left(\log_2\hat{\mu}_{\mathrm{Hc}} + \log_2\hat{\mu}_{\mathrm{He}}\right) \\
&\text{Per-genome hybrid dispersion} && \log_2\hat{\varphi}_{\mathrm{H}} = \tfrac12\left(\log_2\hat{\varphi}_{\mathrm{Hc}} + \log_2\hat{\varphi}_{\mathrm{He}}\right) \\
&\text{Partition fraction} && \chi = \frac{(2 + \hat{\gamma}) - \sqrt{\hat{\gamma}^2 + 4}}{2\hat{\gamma}}, \ \ \text{one each for } \mu, \varphi, \kappa, \beta \\
&\text{Burst quantities} && \hat{\alpha} = 1/\hat{\varphi}, \qquad \hat{\beta} = \hat{\mu}\,\hat{\varphi}, \qquad \hat{\kappa} = \hat{\alpha}/\hat{\beta} \\
&\text{Ploidy shift (reported)} && \hat{\Lambda} = -\log_2\left[1 - 2\hat{c}(1-\hat{c})\,\hat{\omega}\right], \qquad \hat{\Lambda}_{\mathrm{raw}} = 2\hat{c}(1-\hat{c})\,\hat{\sigma}^2_q \ \ \text{(Appendix D)}
\end{aligned}
```

## Symbols

Greek letters mark model parameters and the quantities derived from them. Uppercase expectations, such as M and F, are the expected values of observable counts. Functions, such as ℓ, Ψ, and the per-cell slope ℓ′\_i, take their conventional symbols, and the degree of dominance k\_dom follows the convention of quantitative genetics. A bar marks the mean of a variable over cells, and parameters of the summed allele counts of a hybrid cell carry the subscript sum. The tables group the symbols by the section that introduces them.

**Cell and gene filtering**

| Symbol | Definition |
| --- | --- |
| ŝ\_i, s₀ | Observed *S. cerevisiae* read fraction of a hybrid cell, L\_Hci/L\_Hi, and its median over hybrid cells |
| v | Binomial sampling variance of the logit read fraction of a hybrid cell |
| σ²\_ex | Variance of the logit read fractions in excess of binomial sampling |
| f\_cross, f\_c | Fraction of parental barcodes classified as cross-species multiplets, and proportion of *S. cerevisiae* cells in the parental sample |
| π | Prior probability that a droplet holds two cells |

**Counts and model**

| Symbol | Definition |
| --- | --- |
| y, Y | UMI count of one gene in one cell |
| L | Library size of a cell |
| D | Reference library depth |
| O | Offset of a cell |
| N, N\_eff | Number of cells in a group, and the effective number set by the spread of its offsets |
| μ | Mean count |
| M | Expected count of a cell at its library depth |
| u | Weight of a cell in the ratio form of a mean estimator: 1 for μ̂, and 1/(1 + φM\_i) for the NB maximum likelihood mean μ̃ |
| Q | Variance inflation of μ̂: its variance over the asymptotic variance of μ̃, between 1 and N/N\_eff |
| φ | Dispersion, the variability in counts beyond Poisson counting |
| F | Fano factor |
| ℓ | Log-likelihood of a group |
| Ψ | Gamma term of the log probability of one cell |
| ℓ′\_i | Slope in φ of the log probability of one cell |
| α | Burst frequency |
| β | Burst size |
| κ | Kinetic balance |

**Hybrid allele offsets**

| Symbol | Definition |
| --- | --- |
| ŝ | Observed share of the UMIs of a hybrid cell that come from the *S. cerevisiae* genome |
| L\_eff | Effective library of a dispersion fit, the harmonic mean of the offset libraries weighted by w\_i M\_i² |

**Contrasts**

| Symbol | Definition |
| --- | --- |
| x, x\_H | Generic quantity on the scale of a contrast, such as log₂ μ, log₂ φ, or φ, with x\_H the per-genome hybrid value, the mean of the two allele values |
| Δ | Contrast between groups |
| X, Y | The two primary contrasts of a classification scheme, each tested against zero |
| X − Y, X + Y | Split contrasts, which place the genes in which both primary contrasts differ |
| %cis, %Sc, %Sc\_trans, k\_cis, k\_dom, k\_dom,trans, a, d | Shares and ratios of the cis/trans, inheritance, and trans inheritance schemes, reported with each class as descriptors, with k\_dom = d/a the degree of dominance and a and d the additive and dominance effects of quantitative genetics |
| Δ₀, p\_E | Margin of the equivalence tests, and the p-value of an equivalence test |
| Ξ | Dispersion scaling |
| B, n₀ | Number of bootstrap replicates, and the number of them on the null side of zero |

**Statistical power**

| Symbol | Definition |
| --- | --- |
| γ | Ratio of the parental to the hybrid contrast variance |
| χ | Fraction of hybrid cells assigned to the cis estimate |
| σ² | Variance of the contrast in its subscript. σ²\_Δ,P is the variance of the parental log ratio, and σ²\_Δ,H is a per-cell variance, the variance of the hybrid allele log ratio multiplied by the number of cells used |

**Co-expression**

| Symbol | Definition |
| --- | --- |
| ρ | Correlation of Pearson residuals |

**Ploidy shift (Appendix D)**

| Symbol | Definition |
| --- | --- |
| z | Expression factor |
| ζ | Second moment of the expression factors |
| v | Extrinsic deviation |
| q | Intrinsic deviation |
| ω | Intrinsic fraction of the dispersion |
| c | Count share of Hc in the summed allele counts |
| Λ | Ploidy shift |

**State conditioning (Appendix E)**

| Symbol | Definition |
| --- | --- |
| 𝒢 | Set of the marker genes of the cell-state program |
| S\_gi | Program score of cell i for gene g, the log₂ marker count per unit offset with gene g's own count left out, centered at its culture's median |
| τ | Log₂ change in a gene's mean per log₂ unit of the program score |
| ℐ | Weighted sums of the zeroth, first, and second powers of the program score, ℐ\_0, ℐ\_1, and ℐ\_2, the entries of the information matrix in the conditioned Cox–Reid adjustment |

## Appendix A. Negative binomial likelihood, parameter orthogonality, and derivatives

**Likelihood.** Under the mean–dispersion parameterization of the negative binomial distribution, the probability of observing y\_ri counts in cell i of group r is:

```latex
\begin{aligned}
\Pr(Y_{ri}=y_{ri}\mid O_i,\mu,\varphi)
&=
\frac{\Gamma(y_{ri}+\varphi^{-1})}
{\Gamma(\varphi^{-1})\,y_{ri}!}\\
&\quad\times
\left(\frac{1}{1+\varphi O_i\mu}\right)^{\varphi^{-1}}
\left(\frac{\varphi O_i\mu}
{1+\varphi O_i\mu}\right)^{y_{ri}}.
\end{aligned}
```

Assuming independence among cells, the group log-likelihood is:

```latex
\begin{aligned}
\ell_r(\mu,\varphi)
=\sum_i\bigg[
&\Psi_{ri}(\varphi)
+y_{ri}\log(O_i\mu)
-\log(y_{ri}!)\\
&-(\varphi^{-1}+y_{ri})
\log(1+\varphi O_i\mu)
\bigg],
\end{aligned}
```

where:

```latex
\begin{aligned}
\Psi_{ri}(\varphi)
&\equiv
\log\frac{\Gamma(y_{ri}+\varphi^{-1})}
{\Gamma(\varphi^{-1})}
+y_{ri}\log\varphi\\[4pt]
&=
\sum_{j=0}^{y_{ri}-1}\log(1+j\varphi).
\end{aligned}
```

The second equality follows from the recurrence relation of the gamma function. For y\_ri = 0, the sum is empty and equals zero.

**Score equation for the mean.** Because Ψ\_ri(φ) is independent of μ, differentiation of the log-likelihood with respect to the mean gives:

```latex
\begin{aligned}
\frac{\partial\ell_r}{\partial\mu}
&=
\sum_i\left[
\frac{y_{ri}}{\mu}
-
\frac{(1+\varphi y_{ri})O_i}
{1+\varphi O_i\mu}
\right]\\[4pt]
&=
\frac{1}{\mu}
\sum_i
\frac{y_{ri}-O_i\mu}
{1+\varphi O_i\mu}.
\end{aligned}
```

Setting the score equal to zero and rearranging gives:

```latex
\tilde{\mu}_r
=
\frac{\sum_i u_i y_{ri}}
{\sum_i u_i O_i},
\qquad
u_i =
\frac{1}{1+\varphi O_i\tilde{\mu}_r}.
```

Replacing the negative binomial weights with unit weights recovers the estimator μ̂\_r used in the main text.

**Orthogonality of the mean and dispersion.** Differentiating the mean score with respect to dispersion gives:

```latex
\frac{\partial^2\ell_r}
{\partial\varphi\,\partial\mu}
=
-\frac{1}{\mu}
\sum_i
\frac{O_i\mu\,(y_{ri}-O_i\mu)}
{(1+\varphi O_i\mu)^2}.
```

The corresponding cross-information, evaluated at the true parameter values, is:

```latex
\begin{aligned}
\mathcal I_{\mu\varphi}
&=
-\operatorname{E}\left[
\frac{\partial^2\ell_r}
{\partial\varphi\,\partial\mu}
\right]\\[4pt]
&=
\frac{1}{\mu_r}
\sum_i
\frac{M_i\left(\operatorname{E}[Y_{ri}]-M_i\right)}
{(1+\varphi_r M_i)^2}\\[4pt]
&=0.
\end{aligned}
```

The mean and dispersion are therefore orthogonal. Under the usual regularity conditions, estimating dispersion jointly with the mean leaves the first-order asymptotic variance of the maximum likelihood estimator of the mean unchanged from that obtained with known dispersion.

**Derivatives for one cell.** The derivatives and expectations below are used in the main text and in the other appendices. For one cell with count y, expected count M, dispersion φ, and Fano factor F = 1 + φM, the log probability is written with the gamma term Ψ defined above, and its derivatives in the mean are:

```latex
\begin{aligned}
\log\Pr(y \mid M, \varphi) &= \Psi(\varphi) + y\log M - \log y! - \left(\varphi^{-1} + y\right)\log F, \qquad \Psi(\varphi) = \sum_{j=0}^{y-1}\log\left(1 + j\varphi\right) \\
\frac{\partial}{\partial M}\log\Pr(y \mid M, \varphi) &= \frac{y - M}{M F}, \qquad \frac{\partial}{\partial \mu}\log\Pr(y \mid O\mu, \varphi) = \frac{y - M}{\mu F}
\end{aligned}
```

Ψ does not depend on the mean, so it does not enter these derivatives. Primes mark derivatives in φ at fixed M. Only Ψ carries a sum over the count, and the other terms have closed forms:

```latex
\begin{aligned}
\Psi'(\varphi) &= \sum_{j=0}^{y-1}\frac{j}{1 + j\varphi}, \qquad \Psi''(\varphi) = -\sum_{j=0}^{y-1}\frac{j^2}{(1 + j\varphi)^2} \\
\ell'(\varphi) &= \Psi'(\varphi) + \frac{\log F}{\varphi^2} - \frac{\left(\varphi^{-1} + y\right)M}{F} \\
\ell''(\varphi) &= \Psi''(\varphi) - \frac{2\log F}{\varphi^3} + \frac{2M}{\varphi^2 F} + \frac{\left(\varphi^{-1} + y\right)M^2}{F^2}
\end{aligned}
```

Here ℓ′ and ℓ″ are the terms of one cell, and the derivatives for a group sum them over its cells. Appendix B replaces M by a fitted value and expands in its error. Only the terms of ℓ′ and ℓ″ that contain M change, and their first and second derivatives in M are:

```latex
\begin{aligned}
\frac{\partial \ell'}{\partial M} &= \frac{M - y}{F^2}, \qquad \frac{\partial^2 \ell'}{\partial M^2} = \frac{1}{F^2} - \frac{2\varphi\left(M - y\right)}{F^3} \\
\frac{\partial\left(-\ell''\right)}{\partial M} &= \frac{2M\left(M - y\right)}{F^3}, \qquad \frac{\partial^2\left(-\ell''\right)}{\partial M^2} = \frac{2\left(2M - y\right)}{F^3} - \frac{6\varphi M\left(M - y\right)}{F^4}
\end{aligned}
```

The count Y is NB with mean M. Its moments, and the expectations of ℓ′ and −ℓ″ at the true mean, are:

```latex
\begin{aligned}
\mathrm{E}[Y] &= M, \qquad \mathrm{Var}[Y] = M F, \qquad \mathrm{E}\left[(Y - M)^3\right] = M F\left(1 + 2\varphi M\right) \\
\mathrm{E}\left[\ell'(\varphi)\right] &= 0, \qquad -\mathrm{E}\left[\ell''(\varphi)\right] = -\mathrm{E}\left[\Psi''(\varphi)\right] + \frac{2\log F - F + F^{-1}}{\varphi^3} \\
-\mathrm{E}\left[\Psi''(\varphi)\right] &= \mathrm{E}\left[\sum_{j=0}^{\infty}\frac{j^2}{(1 + j\varphi)^2}\,\mathbf{1}\left[Y > j\right]\right] = \sum_{j=0}^{\infty}\frac{j^2\Pr\left(Y > j\right)}{(1 + j\varphi)^2}
\end{aligned}
```

The closed-form part of −E\[ℓ″\] uses E\[Y\] = M and φM = F − 1. In −E\[Ψ″\], the sum up to Y − 1 equals a sum over every j of the same term times an indicator that j lies below the count, and the expectation of that indicator is Pr(Y > j). As φ → 0, −E\[Ψ″\] tends to M²/2 + M³/3 and the closed-form part to −M³/3, so −E\[ℓ″\] for one cell tends to M²/2.

## Appendix B. The Cox–Reid adjustment with the ratio mean

The Cox–Reid adjustment removes the first-order bias of φ̂\_r when μ is refit by maximum likelihood at each φ. We derive the bias that remains when μ is instead the ratio estimator μ̂\_r. To first order, the bias of φ̂\_r is the expected slope of the adjusted log-likelihood at the true φ divided by the expected information, where A′\_r is the slope of the Cox–Reid term:

```latex
\mathrm{E}\left[\hat{\varphi}_r\right] - \varphi \approx \frac{\mathrm{E}\left[\ell'_r\left(\varphi; \hat{\mu}_r\right)\right] + A'_r(\varphi)}{-\mathrm{E}\left[\ell''_r(\varphi)\right]}, \qquad A'_r(\varphi) = \frac{\partial}{\partial\varphi}\left(-\tfrac12\log\sum_i \frac{M_i}{F_i}\right) = \frac{\tfrac12\sum_i M_i^2/F_i^2}{\sum_i M_i/F_i}
```

The ratio estimator multiplies every fitted mean by the same relative error, ξ̄. Because ξ̄ is built from the counts of every cell, it has mean zero, its variance follows from the independence of cells, and it covaries with each count through that count's own variance, M\_i F\_i:

```latex
\hat{M}_i = M_i\left(1 + \bar{\xi}\right), \qquad \bar{\xi} = \frac{\sum_j \left(Y_j - M_j\right)}{M_{\mathrm{tot}}}, \qquad \mathrm{E}\left[\bar{\xi}\right] = 0, \qquad \mathrm{E}\left[\bar{\xi}^2\right] = \frac{\sum_j M_j F_j}{M_{\mathrm{tot}}^2}, \qquad \mathrm{Cov}\left[\bar{\xi}, Y_i\right] = \frac{M_i F_i}{M_{\mathrm{tot}}}
```

Only the terms of ℓ′\_r that contain the fitted mean change, and their expectation at the true means is zero. Their first and second derivatives in M̂\_i are given in Appendix A. We expand to second order in ξ̄ and distribute the expectation. ξ̄ is built from the counts, so the linear term keeps its covariance with Y\_i. The term E\[ξ̄²(Y\_i − M\_i)\] is a third moment of order 1/N² per cell, and we drop it:

```latex
\begin{aligned}
\mathrm{E}\left[\ell'_r\left(\varphi; \hat{\mu}_r\right)\right] &\approx \sum_i \mathrm{E}\left[\frac{M_i\,\bar{\xi}\left(M_i - Y_i\right)}{F_i^2} + \tfrac12 M_i^2\,\bar{\xi}^2\left(\frac{1}{F_i^2} - \frac{2\varphi\left(M_i - Y_i\right)}{F_i^3}\right)\right] \\
&= \sum_i\left[-\frac{M_i\,\mathrm{Cov}\left[\bar{\xi}, Y_i\right]}{F_i^2} + \frac{M_i^2\,\mathrm{E}\left[\bar{\xi}^2\right]}{2F_i^2}\right] \\
&= -\frac{1}{M_{\mathrm{tot}}}\sum_i \frac{M_i^2}{F_i} + \frac{\sum_j M_j F_j}{2M_{\mathrm{tot}}^2}\sum_i \frac{M_i^2}{F_i^2}
\end{aligned}
```

Adding the Cox–Reid slope gives R\_r, the expected slope that the adjustment leaves, and the residual bias of φ̂\_r:

```latex
R_r = -\frac{1}{M_{\mathrm{tot}}}\sum_i \frac{M_i^2}{F_i} + \frac{\sum_j M_j F_j}{2M_{\mathrm{tot}}^2}\sum_i \frac{M_i^2}{F_i^2} + \frac{\sum_i M_i^2/F_i^2}{2\sum_i M_i/F_i}, \qquad \mathrm{E}\left[\hat{\varphi}_r\right] - \varphi \approx \frac{R_r}{-\mathrm{E}\left[\ell''_r(\varphi)\right]}
```

R\_r vanishes in two limits. With equal offsets every M\_i equals M, and the three terms are −M/F, M/(2F), and M/(2F), which sum to zero, as expected because μ̂\_r is then the maximum likelihood mean. As φ → 0, every F\_i → 1 and the three terms are −ΣM\_i²/M\_tot, ΣM\_i²/(2M\_tot), and ΣM\_i²/(2M\_tot), which also sum to zero. When φM\_i is large in every cell, F\_i ≈ φM\_i, and the residual grows with the spread of the offsets:

```latex
R_r \approx \frac{1}{2\varphi}\left(\frac{N_r\sum_i M_i^2}{M_{\mathrm{tot}}^2} - 1\right) = \frac{1}{2\varphi}\left(\frac{N_r}{N_{\mathrm{eff}}} - 1\right)
```

A Monte Carlo check with 2 × 10⁵ replicates of 40 to 80 cells, offset CVs of 0 to 1, mean counts of 0.5 to 5 and φ of 0.3 to 1 matched R\_r within 1.5 standard errors in every setting. At 800 cells with lognormal offsets of CV 0.72 and 0.87, as stand-ins for the parental offsets, mean counts of 0.2 to 5 and φ of 0.1 to 1, the residual bias was below 0.3% of φ and below 0.01 standard deviations of φ̂\_r. The bias that the adjustment removes in the same settings ranged from 0.2% to 7% of φ. The adjustment therefore removes almost all of the first-order bias with our offsets, and what remains is negligible next to the sampling error of φ̂\_r.

## Appendix C. Weighted method of moments for the dispersion

The Cox–Reid adjusted NB likelihood estimate is the primary estimator of φ. To flag contrasts where a departure from the gamma assumption may bias the Cox–Reid fit, we also estimated φ from the first two moments of the counts, without requiring them to follow an NB distribution. For the count Y\_i of cell i, the mean is M\_i = O\_i μ. The variance can exceed the Poisson variance M\_i by a term proportional to M\_i²:

```latex
\mathrm{E}[Y_i] = O_i\,\mu = M_i, \qquad \mathrm{Var}[Y_i] = \mathrm{E}\left[(Y_i - M_i)^2\right] = M_i + \varphi\,M_i^2
```

Subtracting the Poisson variance M\_i from the squared deviation leaves a random variable whose expectation is this excess variance:

```latex
\mathrm{E}\left[(Y_i - M_i)^2 - M_i\right] = \mathrm{E}\left[(Y_i - M_i)^2\right] - M_i = \left(M_i + \varphi\,M_i^2\right) - M_i = \varphi\,M_i^2
```

If the means were known, we could produce a method of moments estimate of φ by replacing the expectation with the observed values. Each cell provides one such moment, and we averaged them with non-negative weights w\_i so that more precise cells count more:

```latex
\mathrm{E}\left[\sum_i w_i\left((Y_i - M_i)^2 - M_i\right)\right] = \varphi\sum_i w_i\,M_i^2 \\
\sum_i w_i\left[(y_i - M_i)^2 - M_i\right] = \tilde{\varphi}\sum_i w_i\,M_i^2 \\
\tilde{\varphi} = \frac{\sum_i w_i\left[(y_i - M_i)^2 - M_i\right]}{\sum_i w_i\,M_i^2}

```

The means are not known, so we replaced M\_i by its fitted value M̂\_i in φ̃ to give a naive estimator φ̃(M̂):

```latex
\tilde{\varphi}(\hat{M}) = \frac{\sum_i w_i\left[(y_i - \hat{M}_i)^2 - \hat{M}_i\right]}{\sum_i w_i\,\hat{M}_i^2}
```

The offsets are fixed, so the expectation of the fitted mean is the offset times the sum of the expected counts over the sum of the offsets, which equals M\_i. The residual therefore has expectation zero, and the expectation of its square is its variance:

```latex
\begin{aligned}
\mathrm{E}[\hat{M}_i] &= O_i\,\mathrm{E}[\hat{\mu}] = O_i\,\frac{\sum_j \mathrm{E}[Y_j]}{\sum_j O_j} = O_i\,\frac{\sum_j O_j\,\mu}{\sum_j O_j} = O_i\,\mu = M_i \\
\mathrm{E}[Y_i - \hat{M}_i] &= \mathrm{E}[Y_i] - \mathrm{E}[\hat{M}_i] = M_i - M_i = 0 \\
\mathrm{E}\left[(Y_i - \hat{M}_i)^2\right] &= \left(\mathrm{E}[Y_i - \hat{M}_i]\right)^2 + \mathrm{Var}[Y_i - \hat{M}_i] = \mathrm{Var}[Y_i - \hat{M}_i]
\end{aligned}
```

To find this variance, we write O\_tot for the total offset, the sum of the offsets over cells, so that cell i carries the fraction O\_i/O\_tot of it:

```latex
\hat{M}_i = O_i\,\hat{\mu} = O_i\,\frac{\sum_j y_j}{\sum_j O_j} = \frac{O_i}{O_{\mathrm{tot}}}\sum_j y_j, \qquad O_{\mathrm{tot}} \equiv \sum_j O_j
```

Pulling out the part that depends on Y\_i from the residual produces:

```latex
\begin{aligned}
Y_i - \hat{M}_i &= Y_i - \frac{O_i}{O_{\mathrm{tot}}}\sum_j Y_j = Y_i - \frac{O_i}{O_{\mathrm{tot}}}\,Y_i - \frac{O_i}{O_{\mathrm{tot}}}\sum_{j\neq i} Y_j = \left(1 - \frac{O_i}{O_{\mathrm{tot}}}\right)Y_i - \frac{O_i}{O_{\mathrm{tot}}}\sum_{j\neq i} Y_j \\
\mathrm{Var}[Y_i - \hat{M}_i] &= \left(1 - \frac{O_i}{O_{\mathrm{tot}}}\right)^2\mathrm{Var}[Y_i] + \frac{O_i^2}{O_{\mathrm{tot}}^2}\sum_{j\neq i}\mathrm{Var}[Y_j] = \left(1 - \frac{2O_i}{O_{\mathrm{tot}}}\right)\mathrm{Var}[Y_i] + \frac{O_i^2}{O_{\mathrm{tot}}^2}\sum_j \mathrm{Var}[Y_j]
\end{aligned}
```

Substituting in the variance and using Σ\_j M\_j = M\_i O\_tot/O\_i separates a Poisson part from a part proportional to φ:

```latex
\begin{aligned}
\mathrm{E}\left[(Y_i - \hat{M}_i)^2\right] &= \left(1 - \frac{2O_i}{O_{\mathrm{tot}}}\right)\left(M_i + \varphi M_i^2\right) + \frac{O_i^2}{O_{\mathrm{tot}}^2}\left(\sum_j M_j + \varphi\sum_j M_j^2\right) \\
&= \left(1 - \frac{2O_i}{O_{\mathrm{tot}}}\right)\left(M_i + \varphi M_i^2\right) + \frac{O_i^2}{O_{\mathrm{tot}}^2}\left(\frac{M_i\,O_{\mathrm{tot}}}{O_i} + \varphi\sum_j M_j^2\right) \\
&= \left(1 - \frac{2O_i}{O_{\mathrm{tot}}}\right)M_i + \left(1 - \frac{2O_i}{O_{\mathrm{tot}}}\right)\varphi M_i^2 + \frac{O_i}{O_{\mathrm{tot}}}\,M_i + \varphi\,\frac{O_i^2}{O_{\mathrm{tot}}^2}\sum_j M_j^2 \\
&= M_i\left(1 - \frac{O_i}{O_{\mathrm{tot}}}\right) + \varphi\left[M_i^2\left(1 - \frac{2O_i}{O_{\mathrm{tot}}}\right) + \frac{O_i^2}{O_{\mathrm{tot}}^2}\sum_j M_j^2\right] = A_i + \varphi\,C_i \\
A_i &\equiv M_i\left(1 - \frac{O_i}{O_{\mathrm{tot}}}\right), \qquad C_i \equiv M_i^2\left(1 - \frac{2O_i}{O_{\mathrm{tot}}}\right) + \frac{O_i^2}{O_{\mathrm{tot}}^2}\sum_j M_j^2
\end{aligned}
```

For the numerator of the naive estimator we then have:

```latex
\begin{aligned}
\mathrm{E}\left[(Y_i - \hat{M}_i)^2 - \hat{M}_i\right] &= \mathrm{E}\left[(Y_i - \hat{M}_i)^2\right] - \mathrm{E}[\hat{M}_i] = A_i + \varphi\,C_i - M_i \\
&= M_i\left(1 - \frac{O_i}{O_{\mathrm{tot}}}\right) + \varphi\,C_i - M_i = \varphi\,C_i - \frac{O_i}{O_{\mathrm{tot}}}\,M_i
\end{aligned}
```

With known means the numerator would have expectation φM\_i². With fitted means it does not, so this estimator is biased. The bias term (O\_i/O\_tot)M\_i does not scale with φ. We therefore defined a corrected numerator that adds its estimate, (O\_i/O\_tot)M̂\_i, whose expectation is (O\_i/O\_tot)M\_i because the fitted mean has expectation M\_i. The expectation of the corrected numerator is then:

```latex
\mathrm{E}\left[(Y_i - \hat{M}_i)^2 - \hat{M}_i + \frac{O_i}{O_{\mathrm{tot}}}\,\hat{M}_i\right] = \left(\varphi\,C_i - \frac{O_i}{O_{\mathrm{tot}}}\,M_i\right) + \frac{O_i}{O_{\mathrm{tot}}}\,M_i = \varphi\,C_i
```

The weighted sum of these terms minus φ Σ w\_i C\_i therefore has expectation zero at the true φ. Solving this for φ gives an unbiased estimator (φ̌) if C\_i is known:

```latex
\mathrm{E}\left[\sum_i w_i\left((Y_i - \hat{M}_i)^2 - \hat{M}_i + \frac{O_i}{O_{\mathrm{tot}}}\,\hat{M}_i\right) - \varphi\sum_i w_i\,C_i\right] = 0 \\
\check{\varphi} \equiv \frac{\sum_i w_i\left(\left[(y_i - \hat{M}_i)^2 - \hat{M}_i\right] + \frac{O_i}{O_{\mathrm{tot}}}\,\hat{M}_i\right)}{\sum_i w_i\,\hat{C}_i} = \frac{\sum_i w_i\left((y_i - \hat{M}_i)^2 - \hat{A}_i\right)}{\sum_i w_i\,\hat{C}_i}, \\ \hat{A}_i \equiv \hat{M}_i\left(1 - \frac{O_i}{O_{\mathrm{tot}}}\right), \quad \hat{C}_i \equiv \hat{M}_i^2\left(1 - \frac{2O_i}{O_{\mathrm{tot}}}\right) + \frac{O_i^2}{O_{\mathrm{tot}}^2}\sum_j \hat{M}_j^2
```

A check marks this second intermediate estimate. It uses the fitted means and the plug-in Ĉ\_i, which keeps it distinct from φ̃, written with the true means, and from the final estimate φ̂\_MM, which also corrects the bias of Ĉ\_i.

In practice we evaluated A\_i, C\_i, and the weights at M̂\_i. Â\_i is linear in the means when the offsets are known and is therefore unbiased for A\_i. However, Ĉ\_i is quadratic in the means, so it has to be corrected:

```latex
\begin{aligned}
\mathrm{E}\left[\hat{C}_i\right] &= \mathrm{E}\left[\left(1 - \frac{2O_i}{O_{\mathrm{tot}}}\right)\hat{M}_i^2 + \frac{O_i^2}{O_{\mathrm{tot}}^2}\sum_j \hat{M}_j^2\right] = \left(1 - \frac{2O_i}{O_{\mathrm{tot}}}\right)\mathrm{E}\left[\hat{M}_i^2\right] + \frac{O_i^2}{O_{\mathrm{tot}}^2}\sum_j \mathrm{E}\left[\hat{M}_j^2\right] \\
&= \left(1 - \frac{2O_i}{O_{\mathrm{tot}}}\right)\left(M_i^2 + \mathrm{Var}[\hat{M}_i]\right) + \frac{O_i^2}{O_{\mathrm{tot}}^2}\sum_j\left(M_j^2 + \mathrm{Var}[\hat{M}_j]\right) \\
&= \left(1 - \frac{2O_i}{O_{\mathrm{tot}}}\right)M_i^2 + \frac{O_i^2}{O_{\mathrm{tot}}^2}\sum_j M_j^2 + \left(1 - \frac{2O_i}{O_{\mathrm{tot}}}\right)\mathrm{Var}[\hat{M}_i] + \frac{O_i^2}{O_{\mathrm{tot}}^2}\sum_j \mathrm{Var}[\hat{M}_j] \\
&= C_i + \left(1 - \frac{2O_i}{O_{\mathrm{tot}}}\right)\mathrm{Var}[\hat{M}_i] + \frac{O_i^2}{O_{\mathrm{tot}}^2}\sum_j \mathrm{Var}[\hat{M}_j]
\end{aligned}
```

The variances of the fitted means remain. Since M̂\_j = O\_j μ̂, its variance is O\_j² Var\[μ̂\]. Substituting it collects the terms into a multiple of C\_i:

```latex
\begin{aligned}
\mathrm{Var}[\hat{M}_j] &= \mathrm{Var}[O_j\,\hat{\mu}] = O_j^2\,\mathrm{Var}[\hat{\mu}] = \frac{M_j^2}{\mu^2}\,\mathrm{Var}[\hat{\mu}] = M_j^2\,\mathrm{CV}^2[\hat{\mu}], \qquad \mathrm{CV}^2[\hat{\mu}] \equiv \frac{\mathrm{Var}[\hat{\mu}]}{\mu^2} \\
\mathrm{E}\left[\hat{C}_i\right] &= C_i + \mathrm{CV}^2[\hat{\mu}]\left[\left(1 - \frac{2O_i}{O_{\mathrm{tot}}}\right)M_i^2 + \frac{O_i^2}{O_{\mathrm{tot}}^2}\sum_j M_j^2\right] = \left(1 + \mathrm{CV}^2[\hat{\mu}]\right)C_i
\end{aligned}
```

Because μ̂ is the total count divided by the total offset, and the counts are independent across cells, its variance follows from the variance relationship for each count:

```latex
\begin{aligned}
\mathrm{CV}^2[\hat{\mu}] &= \frac{\mathrm{Var}[\hat{\mu}]}{\mu^2} = \frac{\mathrm{Var}\left[\sum_j Y_j\right]}{\mu^2\left(\sum_j O_j\right)^2} = \frac{\sum_j\left(M_j + \varphi\,M_j^2\right)}{M_{\mathrm{tot}}^2} = \frac{1}{M_{\mathrm{tot}}} + \varphi\,h \\ 
M_{\mathrm{tot}} &\equiv \sum_j M_j = \mu\sum_j O_j, 
\qquad h \equiv \sum_j \frac{O_j^2}{O_{\mathrm{tot}}^2} = \frac{\sum_j M_j^2}{M_{\mathrm{tot}}^2} \\
\mathrm{E}\left[\hat{C}_i\right] &= \left(1 + \mathrm{CV}^2[\hat{\mu}]\right)C_i = \left(1 + \frac{1}{M_{\mathrm{tot}}} + \varphi\,h\right) C_i
\end{aligned}
```

Dividing Ĉ\_i by the coefficient out front then gives an unbiased estimate of C\_i, if the coefficient is known:

```latex
\tilde{C}_i \equiv \frac{\hat{C}_i}{1 + 1/\sum_j y_j + \hat{\varphi}_{\mathrm{MM}}\,h}
```

Plugging C̃\_i into the denominator of φ̌ gives the moment estimator φ̂\_MM:

```latex
\begin{aligned}
\hat{\varphi}_{\mathrm{MM}} &= \frac{\sum_i w_i\left[(y_i - \hat{M}_i)^2 - \hat{A}_i\right]}{\sum_i w_i\,\tilde{C}_i} = \left(1 + \frac{1}{\sum_j y_j} + \hat{\varphi}_{\mathrm{MM}}\,h\right)\frac{\sum_i w_i\left[(y_i - \hat{M}_i)^2 - \hat{A}_i\right]}{\sum_i w_i\,\hat{C}_i} \\
&= \left(1 + \frac{1}{\sum_j y_j} + \hat{\varphi}_{\mathrm{MM}}\,h\right)\check{\varphi} \\
&= \left(1 + \frac{1}{\sum_j y_j}\right)\check{\varphi} + h\,\check{\varphi}\,\hat{\varphi}_{\mathrm{MM}}
\end{aligned}
```

Collecting the terms in φ̂\_MM and solving gives the corrected estimator:

```latex
\begin{aligned}
\hat{\varphi}_{\mathrm{MM}} - h\,\check{\varphi}\,\hat{\varphi}_{\mathrm{MM}} &= \left(1 + \frac{1}{\sum_j y_j}\right)\check{\varphi} \\
\hat{\varphi}_{\mathrm{MM}}\left(1 - h\,\check{\varphi}\right) &= \left(1 + \frac{1}{\sum_j y_j}\right)\check{\varphi} \\
\hat{\varphi}_{\mathrm{MM}} &= \frac{\left(1 + 1/\sum_j y_j\right)\check{\varphi}}{1 - h\,\check{\varphi}}
\end{aligned}
```

Finally, we chose the weights w\_i. φ̂\_MM is approximately unbiased for fixed weights, so the weights mainly affect the precision of φ̂\_MM and only slightly its remaining bias. We minimized the variance of φ̃ instead, because with M\_i and w\_i known it can be written exactly:

```latex
\begin{aligned}
\mathrm{Var}[\tilde{\varphi}] &= \mathrm{Var}\left[\frac{\sum_i w_i\left[(Y_i - M_i)^2 - M_i\right]}{\sum_i w_i\,M_i^2}\right] = \frac{\mathrm{Var}\left[\sum_i w_i\left[(Y_i - M_i)^2 - M_i\right]\right]}{\left(\sum_i w_i\,M_i^2\right)^2} \\
&= \frac{\sum_i \mathrm{Var}\left[w_i\left[(Y_i - M_i)^2 - M_i\right]\right]}{\left(\sum_i w_i\,M_i^2\right)^2} = \frac{\sum_i \mathrm{Var}\left[w_i\,(Y_i - M_i)^2 - w_i\,M_i\right]}{\left(\sum_i w_i\,M_i^2\right)^2} \\
&= \frac{\sum_i \mathrm{Var}\left[w_i\,(Y_i - M_i)^2\right]}{\left(\sum_i w_i\,M_i^2\right)^2} = \frac{\sum_i w_i^2\,\mathrm{Var}\left[(Y_i - M_i)^2\right]}{\left(\sum_i w_i\,M_i^2\right)^2}
\end{aligned}
```

What remains unknown is V\_i, the variance of the squared deviation of cell i. The variance of any random variable is the mean of its square minus the square of its mean. The deviation has expectation zero and we write E\[(Y\_i − M\_i)⁴\] as Kurt\[Y\_i\] Var\[Y\_i\]², where Kurt\[Y\_i\] is the kurtosis of the counts of cell i. We assumed that Kurt\[Y\_i\] is the same for every cell:

```latex
\begin{aligned}
V_i\equiv\mathrm{Var}\left[(Y_i - M_i)^2\right] &= \mathrm{E}\left[\left((Y_i - M_i)^2\right)^2\right] - \left(\mathrm{E}\left[(Y_i - M_i)^2\right]\right)^2 \\
&= \mathrm{E}\left[(Y_i - M_i)^4\right] - \mathrm{Var}[Y_i]^2 = \mathrm{Kurt}[Y_i]\,\mathrm{Var}[Y_i]^2 - \mathrm{Var}[Y_i]^2 \\
&= \left(\mathrm{Kurt}[Y_i] - 1\right)\mathrm{Var}[Y_i]^2 = \left(\mathrm{Kurt}[Y_i] - 1\right)M_i^2(1 + \varphi M_i)^2 \\
\mathrm{Kurt}[Y_i] &\equiv \frac{\mathrm{E}\left[(Y_i - M_i)^4\right]}{\mathrm{Var}[Y_i]^2}
\end{aligned}
```

To minimize the variance, we set the derivative with respect to the weights to zero and solved:

```latex
\begin{aligned}
\frac{\partial}{\partial w_i}\,\frac{\sum_j w_j^2\,V_j}{\left(\sum_j w_j\,M_j^2\right)^2} &= \frac{2\,w_i\,V_i}{\left(\sum_j w_j\,M_j^2\right)^2} - \frac{2\,M_i^2\sum_j w_j^2\,V_j}{\left(\sum_j w_j\,M_j^2\right)^3} = 0 \\
\Longrightarrow\quad w_i &= \frac{\sum_j w_j^2\,V_j}{\sum_j w_j\,M_j^2}\cdot\frac{M_i^2}{V_i}
\end{aligned}
```

The first factor in the solution is a sum over all cells, so it is the same for every cell and only scales the weights. Similarly, Kurt\[Y\_i\] − 1 is the same for every cell, so we dropped both factors:

```latex
\begin{aligned}
w_i &= \frac{\sum_j w_j^2\,V_j}{\sum_j w_j\,M_j^2}\cdot\frac{M_i^2}{V_i} \propto \frac{M_i^2}{V_i} = \frac{M_i^2}{\left(\mathrm{Kurt}[Y_i] - 1\right)M_i^2\,(1 + \varphi M_i)^2} \\
&= \frac{1}{\left(\mathrm{Kurt}[Y_i] - 1\right)(1 + \varphi M_i)^2} \propto \frac{1}{(1 + \varphi M_i)^2}
\end{aligned}
```

These weights are the optimum for φ̃ when the kurtosis is the same for every cell. We used them for φ̂\_MM, evaluated at M̂\_i, which departs from the derivation in three ways. First, the fitted means lower the variance, because they remove the part of the numerator that moves with the total count. Second, the kurtosis does not have to be the same for every cell, for example for NB counts, where it falls as the mean rises. Third, evaluating the weights at fitted values makes them random, which adds bias.

These assumptions have little consequence at the cell numbers in this study. We tested this by simulation at N = 800 and N = 1600, with M of 0.5, 2, or 5, φ of 0.3 or 1, offset CV of 0.5 or 1, and either NB or Poisson-lognormal counts. We compared the weights from this derivation with more complete weights that use the true fourth moment of each cell and include the effect of the fitted means. Both used the true M, φ, and count distribution. The weights from this derivation were nearly as precise. The median standard deviation of φ̂\_MM was 0.5% higher at N = 800 and 0.3% higher at N = 1600. Evaluating them at the fitted M̂\_i and an iterated φ̂\_MM added at most 0.3% more at the median. The loss was concentrated when the true counts were NB with high mean and dispersion. Almost all of this loss comes from leaving out the effect of the fitted means. The bias differed from that of the more complete weights by at most 0.006, and for every choice the bias was at most 0.06 standard deviations of φ̂\_MM.

The weights depend on φ, so we started from φ = 0, calculated the weights at M̂\_i, updated φ̂\_MM with the estimating equation, restricted it to values from 0 to e⁴ ≈ 55, the largest dispersion the Cox–Reid search allows, and repeated until convergence or a maximum number of iterations. We recorded the convergence status, whether the estimate sat at the boundary, and the untruncated estimate.

## Appendix D. The ploidy shift

Summing the two alleles of a hybrid cell averages their private noise, so the summed counts are less dispersed than a single genome. We derive this ploidy shift, Λ, and its estimator. We reported Λ as a description of how much noise summing the two alleles hides.

**Summed counts.** We derive the size of this effect from the decomposition of dispersion into intrinsic and extrinsic parts (Elowitz et al. 2002). Setting aside variation in the transcriptome share, the Hc count is Poisson around its library size over D times s̄, the mean transcriptome share weighted by library size, its expression per genome, and its expression factor z. The two allele counts of a cell are independent given these expression factors, and the sum of two independent Poisson counts is Poisson with the summed mean. The summed mean is therefore L\_Hi/D, the sum of the two allele offsets, times the sum of the two allele terms:

```latex
Y_{\mathrm{H}i} \mid z_{\mathrm{Hc}i}, z_{\mathrm{He}i} \sim \mathrm{Poisson}\left(\frac{L_{\mathrm{H}i}}{D}\left[\bar{s}\,\mu_{\mathrm{Hc}}\,z_{\mathrm{Hc}i} + (1-\bar{s})\,\mu_{\mathrm{He}}\,z_{\mathrm{He}i}\right]\right)
```

We write μ\_sum = s̄μ\_Hc + (1 − s̄)μ\_He for the mean count of the summed hybrid and define c as the fraction of it contributed by the Hc allele. Rearranging gives a weighted sum for the expression factor of the summed hybrid, z\_Hi. Each expression factor has mean one and the weights sum to one, so z\_Hi has mean one:

```latex
\begin{aligned}
Y_{\mathrm{H}i} \mid z_{\mathrm{Hc}i}, z_{\mathrm{He}i} &\sim \mathrm{Poisson}\left(\frac{L_{\mathrm{H}i}}{D}\,\mu_{\mathrm{sum}}\left[c\,z_{\mathrm{Hc}i} + (1-c)\,z_{\mathrm{He}i}\right]\right), \qquad \mu_{\mathrm{sum}} \equiv \bar{s}\,\mu_{\mathrm{Hc}} + (1-\bar{s})\,\mu_{\mathrm{He}}, \qquad c = \frac{\bar{s}\,\mu_{\mathrm{Hc}}}{\mu_{\mathrm{sum}}} \\
&= \mathrm{Poisson}\left(\frac{L_{\mathrm{H}i}}{D}\,\mu_{\mathrm{sum}}\,z_{\mathrm{H}i}\right), \qquad z_{\mathrm{H}i} \equiv c\,z_{\mathrm{Hc}i} + (1-c)\,z_{\mathrm{He}i} \\
\mathrm{E}[z_{\mathrm{H}i}] &= c\,\mathrm{E}[z_{\mathrm{Hc}i}] + (1-c)\,\mathrm{E}[z_{\mathrm{He}i}] = c + (1-c) = 1
\end{aligned}
```

An NB fit of the summed counts would treat z\_Hi as its expression factor, and we call the variance of that factor φ\_sum.

**Intrinsic and extrinsic noise.** In the hybrid, each allele has an intrinsic deviation (q) that arises from its own stochastic bursting, and the two alleles share an extrinsic deviation (v) due to shared cell size, cell-cycle state, and pool of transcription factors. The deviations are mutually independent and both deviations have a mean of zero. Since the dispersion is the variance of the expression factor, we have, assuming the two alleles have the same intrinsic variance:

```latex
z_{\mathrm{Hc}i} = 1 + v_i + q_{\mathrm{Hc}i}, \qquad z_{\mathrm{He}i} = 1 + v_i + q_{\mathrm{He}i} \\
\mathrm{Var}[v_i] = \sigma^2_v, \qquad \mathrm{Var}[q_{\mathrm{Hc}i}] = \mathrm{Var}[q_{\mathrm{He}i}] = \sigma^2_q \\
\varphi_{\mathrm{Hc}} = \mathrm{Var}[z_{\mathrm{Hc}i}] = \mathrm{Var}[v_i] + \mathrm{Var}[q_{\mathrm{Hc}i}] = \sigma^2_v + \sigma^2_q = \varphi_{\mathrm{He}}
```

The summed expression factor is a weighted average of the two allele expression factors. The weights sum to one, so the extrinsic deviation keeps a coefficient of one, and the independence of the deviations lets the variances add. This gives the dispersion of the summed hybrid:

```latex
\begin{aligned}
\varphi_{\mathrm{sum}} &= \mathrm{Var}\left[c\,z_{\mathrm{Hc}i} + (1-c)\,z_{\mathrm{He}i}\right] = \mathrm{Var}\left[1 + v_i + c\,q_{\mathrm{Hc}i} + (1-c)\,q_{\mathrm{He}i}\right] \\
&= \sigma^2_v + c^2\sigma^2_q + (1-c)^2\sigma^2_q = \sigma^2_v + \left[c^2 + (1-c)^2\right]\sigma^2_q
\end{aligned}
```

The extrinsic variance passes through in full, whereas the intrinsic variance enters with weight c² + (1 − c)². Expanding the square and completing it around c = 1/2 gives:

```latex

c^2 + (1-c)^2 = 1 - 2c + 2c^2 = \tfrac12 + 2\left(c - \tfrac12\right)^2 \\
\tfrac12 \le c^2 + (1-c)^2 < 1 \qquad \text{for } 0 < c < 1

```

Whenever both alleles contribute counts, the weight on the intrinsic variance is between one half and one. It equals one half at equal counts and approaches one as a single allele dominates. The summed hybrid therefore carries less intrinsic variance than a single allele, and this averaging can be estimated for each gene.

**Ploidy shift.** A parent carries one genome, so its expression factor has the same form as that of one allele, with the same extrinsic and intrinsic variances. We write φ\_H for the dispersion of a single genome. The difference between φ\_H and the dispersion of the summed hybrid is the averaging component. Dividing this difference by φ\_H gives the fraction of dispersion lost in the summed hybrid. This fraction depends only on a single factor ω, the intrinsic variance share of φ\_H:

```latex
\begin{aligned}
\varphi_{\mathrm{H}} &= \mathrm{Var}\left[1 + v_i + q_{\mathrm{Hc}i}\right] = \sigma^2_v + \sigma^2_q \\
\varphi_{\mathrm{H}} - \varphi_{\mathrm{sum}} &= \left(\sigma^2_v + \sigma^2_q\right) - \left(\sigma^2_v + \left[c^2 + (1-c)^2\right]\sigma^2_q\right) = \left[1 - c^2 - (1-c)^2\right]\sigma^2_q \\
\frac{\varphi_{\mathrm{sum}}}{\varphi_{\mathrm{H}}} &= 1 - \frac{\varphi_{\mathrm{H}} - \varphi_{\mathrm{sum}}}{\varphi_{\mathrm{H}}} = 1 - \left[1 - c^2 - (1-c)^2\right]\omega, \qquad \omega \equiv \frac{\sigma^2_q}{\sigma^2_v + \sigma^2_q}
\end{aligned}
```

The log₂ of the inverse of this ratio is the expected fall in log₂ dispersion from summing:

```latex
\Lambda \equiv \log_2\frac{\varphi_{\mathrm{H}}}{\varphi_{\mathrm{sum}}} = -\log_2\frac{\varphi_{\mathrm{sum}}}{\varphi_{\mathrm{H}}} = -\log_2\left(1 - \left[1 - c^2 - (1-c)^2\right]\omega\right)
```

The weight 1 − c² − (1 − c)² equals 2c(1 − c) and lies between zero and one half, and ω lies between zero and one, so the argument of the logarithm lies between one half and one and Λ lies between 0 and 1. The shift equals 1 for two equally expressed alleles with purely intrinsic noise, the case in which averaging halves the noise. It falls to 0 when noise is entirely extrinsic, or when one allele dominates expression and leaves nothing to average.

On the raw scale, the same averaging lowers the dispersion of the summed hybrid below that of a single genome by the difference of the two dispersions. It is additive and proportional to the intrinsic variance, so it is larger in absolute terms for genes with more intrinsic noise:

```latex
\Lambda_{\mathrm{raw}} \equiv \varphi_{\mathrm{H}} - \varphi_{\mathrm{sum}} = \left[1 - c^2 - (1-c)^2\right]\sigma^2_q
```

**Estimating the ploidy shift.** We estimated the ploidy shift from estimators of c, σ²\_v, and σ²\_q. For the weight c, we used the count share of Hc in the summed allele counts, whose expectation is c because the summed counts carry the library-weighted mean share:

```latex
\hat{c} = \frac{\sum_i y_{\mathrm{Hc}i}}{\sum_i \left(y_{\mathrm{Hc}i} + y_{\mathrm{He}i}\right)}
```

This estimator is a ratio of sums, so it is consistent but biased. The bias comes from the joint fluctuation of the two sums around their means. Each sum runs over N\_H cells, so the bias is 𝒪(1/N\_H), and we dropped it.

The extrinsic variance is also the covariance of the two alleles' expression factors, because the extrinsic deviation is the only part that they share. Each expression factor has mean one, so expanding the covariance gives:

```latex
\begin{aligned}
\sigma^2_v &= \mathrm{Var}[v_i] = \mathrm{Cov}[z_{\mathrm{Hc}i}, z_{\mathrm{He}i}] = \mathrm{E}[z_{\mathrm{Hc}i}\,z_{\mathrm{He}i}] - \mathrm{E}[z_{\mathrm{Hc}i}]\,\mathrm{E}[z_{\mathrm{He}i}] = \mathrm{E}[z_{\mathrm{Hc}i}\,z_{\mathrm{He}i}] - 1
\end{aligned}
```

The intrinsic variance is the same for both alleles and the deviations have mean zero, so expanding the variances gives:

```latex
\begin{aligned}
\sigma^2_q &= \mathrm{Var}[q_{\mathrm{Hc}i}] = \tfrac12\left[\mathrm{Var}[q_{\mathrm{Hc}i}] + \mathrm{Var}[q_{\mathrm{He}i}]\right] \\
&= \tfrac12\left(\mathrm{E}[q_{\mathrm{Hc}i}^2] - \mathrm{E}[q_{\mathrm{Hc}i}]^2 + \mathrm{E}[q_{\mathrm{He}i}^2] - \mathrm{E}[q_{\mathrm{He}i}]^2\right) 
= \tfrac12\left(\mathrm{E}[q_{\mathrm{Hc}i}^2] + \mathrm{E}[q_{\mathrm{He}i}^2]\right) 
\end{aligned}
```

The two intrinsic deviations are independent, so E\[q\_Hc q\_He\] is zero, and subtracting twice this cross moment completes the square. Within the square, we add and subtract one plus the extrinsic deviation, and then substitute with the allele expression factors. Expanding and simplifying gives:

```latex
\begin{aligned}
\sigma^2_q &= \tfrac12\left(\mathrm{E}[q_{\mathrm{Hc}i}^2] + \mathrm{E}[q_{\mathrm{He}i}^2] - 2\,\mathrm{E}[q_{\mathrm{Hc}i}\,q_{\mathrm{He}i}]\right) = \tfrac12\,\mathrm{E}\left[\left(q_{\mathrm{Hc}i} - q_{\mathrm{He}i}\right)^2\right]\\
&= \tfrac12\,\mathrm{E}\left[\left((1 + v_i + q_{\mathrm{Hc}i}) - (1 + v_i + q_{\mathrm{He}i})\right)^2\right] = \tfrac12\,\mathrm{E}\left[\left(z_{\mathrm{Hc}i} - z_{\mathrm{He}i}\right)^2\right] \\
&= \tfrac12\,\mathrm{E}\left[z_{\mathrm{Hc}i}^2 - 2\,z_{\mathrm{Hc}i}\,z_{\mathrm{He}i} + z_{\mathrm{He}i}^2\right] = \tfrac12\left(\mathrm{E}[z_{\mathrm{Hc}i}^2] + \mathrm{E}[z_{\mathrm{He}i}^2]\right) - \mathrm{E}[z_{\mathrm{Hc}i}\,z_{\mathrm{He}i}]
\end{aligned}
```

This leaves the intrinsic and extrinsic variances written as moments of the expression factors. To simplify, we multiply and divide each expression factor by its allele offset and per-genome mean, and replace each product with the conditional expected count. Because the two counts are independent given their expression factors, the product of the conditional expectations is the conditional expectation of the product. The law of total expectation then removes the conditioning:

```latex
\begin{aligned}
\mathrm{E}[z_{\mathrm{Hc}i}\,z_{\mathrm{He}i}] &= \mathrm{E}\left[\frac{O_{\mathrm{Hc}i}\,\mu_{\mathrm{Hc}}\,z_{\mathrm{Hc}i}}{O_{\mathrm{Hc}i}\,\mu_{\mathrm{Hc}}} \cdot \frac{O_{\mathrm{He}i}\,\mu_{\mathrm{He}}\,z_{\mathrm{He}i}}{O_{\mathrm{He}i}\,\mu_{\mathrm{He}}}\right] = \mathrm{E}\left[\frac{\mathrm{E}[Y_{\mathrm{Hc}i} \mid z_{\mathrm{Hc}i}]}{O_{\mathrm{Hc}i}\,\mu_{\mathrm{Hc}}} \cdot \frac{\mathrm{E}[Y_{\mathrm{He}i} \mid z_{\mathrm{He}i}]}{O_{\mathrm{He}i}\,\mu_{\mathrm{He}}}\right] \\
&= \mathrm{E}\left[\frac{\mathrm{E}[Y_{\mathrm{Hc}i}\,Y_{\mathrm{He}i} \mid z_{\mathrm{Hc}i}, z_{\mathrm{He}i}]}{O_{\mathrm{Hc}i}\,O_{\mathrm{He}i}\,\mu_{\mathrm{Hc}}\,\mu_{\mathrm{He}}}\right] = \mathrm{E}\left[\mathrm{E}\left[\frac{Y_{\mathrm{Hc}i}\,Y_{\mathrm{He}i}}{O_{\mathrm{Hc}i}\,O_{\mathrm{He}i}\,\mu_{\mathrm{Hc}}\,\mu_{\mathrm{He}}}\,\middle|\, z_{\mathrm{Hc}i}, z_{\mathrm{He}i}\right]\right] = \mathrm{E}\left[\frac{Y_{\mathrm{Hc}i}\,Y_{\mathrm{He}i}}{O_{\mathrm{Hc}i}\,O_{\mathrm{He}i}\,\mu_{\mathrm{Hc}}\,\mu_{\mathrm{He}}}\right]
\end{aligned}
```

For the square moment, we write z\_Hc in terms of the conditional Poisson mean of its count. A Poisson count has variance equal to its mean, so its conditional mean square is the mean plus the squared mean. Subtracting the conditional mean leaves the squared mean. The denominator is fixed, and the law of total expectation removes the conditioning, giving:

```latex
\begin{aligned}
\mathrm{E}[z_{\mathrm{Hc}i}^2] &= \mathrm{E}\left[\frac{\left(O_{\mathrm{Hc}i}\,\mu_{\mathrm{Hc}}\,z_{\mathrm{Hc}i}\right)^2}{O_{\mathrm{Hc}i}^2\,\mu_{\mathrm{Hc}}^2}\right] = \mathrm{E}\left[\frac{\left(O_{\mathrm{Hc}i}\,\mu_{\mathrm{Hc}}\,z_{\mathrm{Hc}i} + \left(O_{\mathrm{Hc}i}\,\mu_{\mathrm{Hc}}\,z_{\mathrm{Hc}i}\right)^2\right) - O_{\mathrm{Hc}i}\,\mu_{\mathrm{Hc}}\,z_{\mathrm{Hc}i}}{O_{\mathrm{Hc}i}^2\,\mu_{\mathrm{Hc}}^2}\right] = \mathrm{E}\left[\frac{\mathrm{E}[Y_{\mathrm{Hc}i}(Y_{\mathrm{Hc}i} - 1) \mid z_{\mathrm{Hc}i}]}{O_{\mathrm{Hc}i}^2\,\mu_{\mathrm{Hc}}^2}\right] \\
&= \mathrm{E}\left[\mathrm{E}\left[\frac{Y_{\mathrm{Hc}i}(Y_{\mathrm{Hc}i} - 1)}{O_{\mathrm{Hc}i}^2\,\mu_{\mathrm{Hc}}^2}\,\middle|\, z_{\mathrm{Hc}i}\right]\right] = \mathrm{E}\left[\frac{Y_{\mathrm{Hc}i}(Y_{\mathrm{Hc}i} - 1)}{O_{\mathrm{Hc}i}^2\,\mu_{\mathrm{Hc}}^2}\right], \qquad \mathrm{E}[z_{\mathrm{He}i}^2] = \mathrm{E}\left[\frac{Y_{\mathrm{He}i}(Y_{\mathrm{He}i} - 1)}{O_{\mathrm{He}i}^2\,\mu_{\mathrm{He}}^2}\right]
\end{aligned}
```

Substituting these moments into the definitions gives σ²\_v and σ²\_q in terms of the counts, the allele offsets, and the per-genome means. We then replaced each expectation by the mean over cells and each expected count by its estimate. Each allele count is conditioned on the library of its own genome (Hybrid allele offsets), so the estimators use the allele offsets as they stand:

```latex
\begin{aligned}
\sigma^2_v &= \mathrm{E}\left[\frac{Y_{\mathrm{Hc}i}\,Y_{\mathrm{He}i}}{O_{\mathrm{Hc}i}\,O_{\mathrm{He}i}\,\mu_{\mathrm{Hc}}\,\mu_{\mathrm{He}}}\right] - 1 \quad\Rightarrow\quad \hat{\sigma}^2_v = \frac{1}{N_{\mathrm{H}}}\sum_i \frac{y_{\mathrm{Hc}i}\,y_{\mathrm{He}i}}{O_{\mathrm{Hc}i}\,O_{\mathrm{He}i}\,\hat{\mu}_{\mathrm{Hc}}\,\hat{\mu}_{\mathrm{He}}} - 1 \\
\sigma^2_q &= \tfrac12\left(\mathrm{E}\left[\frac{Y_{\mathrm{Hc}i}(Y_{\mathrm{Hc}i} - 1)}{O_{\mathrm{Hc}i}^2\,\mu_{\mathrm{Hc}}^2}\right] + \mathrm{E}\left[\frac{Y_{\mathrm{He}i}(Y_{\mathrm{He}i} - 1)}{O_{\mathrm{He}i}^2\,\mu_{\mathrm{He}}^2}\right]\right) - \mathrm{E}\left[\frac{Y_{\mathrm{Hc}i}\,Y_{\mathrm{He}i}}{O_{\mathrm{Hc}i}\,O_{\mathrm{He}i}\,\mu_{\mathrm{Hc}}\,\mu_{\mathrm{He}}}\right] \\
\hat{\sigma}^2_q &= \frac{1}{2N_{\mathrm{H}}}\sum_i \left[\frac{y_{\mathrm{Hc}i}(y_{\mathrm{Hc}i} - 1)}{O_{\mathrm{Hc}i}^2\,\hat{\mu}_{\mathrm{Hc}}^2} + \frac{y_{\mathrm{He}i}(y_{\mathrm{He}i} - 1)}{O_{\mathrm{He}i}^2\,\hat{\mu}_{\mathrm{He}}^2}\right] - \frac{1}{N_{\mathrm{H}}}\sum_i \frac{y_{\mathrm{Hc}i}\,y_{\mathrm{He}i}}{O_{\mathrm{Hc}i}\,O_{\mathrm{He}i}\,\hat{\mu}_{\mathrm{Hc}}\,\hat{\mu}_{\mathrm{He}}}
\end{aligned}
```

Expanding the factorial moments and completing the square in the scaled allele counts rewrites the estimator of the intrinsic variance:

```latex
\begin{aligned}
\hat{\sigma}^2_q 
&= \frac{1}{2N_{\mathrm{H}}}\sum_i \left[\frac{y_{\mathrm{Hc}i}^2}{O_{\mathrm{Hc}i}^2\,\hat{\mu}_{\mathrm{Hc}}^2} - \frac{y_{\mathrm{Hc}i}}{O_{\mathrm{Hc}i}^2\,\hat{\mu}_{\mathrm{Hc}}^2} + \frac{y_{\mathrm{He}i}^2}{O_{\mathrm{He}i}^2\,\hat{\mu}_{\mathrm{He}}^2} - \frac{y_{\mathrm{He}i}}{O_{\mathrm{He}i}^2\,\hat{\mu}_{\mathrm{He}}^2} - \frac{2\,y_{\mathrm{Hc}i}\,y_{\mathrm{He}i}}{O_{\mathrm{Hc}i}\,O_{\mathrm{He}i}\,\hat{\mu}_{\mathrm{Hc}}\,\hat{\mu}_{\mathrm{He}}}\right] \\
&= \frac{1}{2N_{\mathrm{H}}}\sum_i \left[\frac{y_{\mathrm{Hc}i}^2}{O_{\mathrm{Hc}i}^2\,\hat{\mu}_{\mathrm{Hc}}^2} - \frac{2\,y_{\mathrm{Hc}i}\,y_{\mathrm{He}i}}{O_{\mathrm{Hc}i}\,O_{\mathrm{He}i}\,\hat{\mu}_{\mathrm{Hc}}\,\hat{\mu}_{\mathrm{He}}} + \frac{y_{\mathrm{He}i}^2}{O_{\mathrm{He}i}^2\,\hat{\mu}_{\mathrm{He}}^2}\right] - \frac{1}{2N_{\mathrm{H}}}\sum_i \left(\frac{y_{\mathrm{Hc}i}}{O_{\mathrm{Hc}i}^2\,\hat{\mu}_{\mathrm{Hc}}^2} + \frac{y_{\mathrm{He}i}}{O_{\mathrm{He}i}^2\,\hat{\mu}_{\mathrm{He}}^2}\right) \\
&= \frac{1}{2N_{\mathrm{H}}}\sum_i \left(\frac{y_{\mathrm{Hc}i}}{O_{\mathrm{Hc}i}\,\hat{\mu}_{\mathrm{Hc}}} - \frac{y_{\mathrm{He}i}}{O_{\mathrm{He}i}\,\hat{\mu}_{\mathrm{He}}}\right)^2 - \frac{1}{2N_{\mathrm{H}}}\sum_i \left(\frac{y_{\mathrm{Hc}i}}{O_{\mathrm{Hc}i}^2\,\hat{\mu}_{\mathrm{Hc}}^2} + \frac{y_{\mathrm{He}i}}{O_{\mathrm{He}i}^2\,\hat{\mu}_{\mathrm{He}}^2}\right)
\end{aligned}
```

The estimator of the intrinsic variance is therefore half the mean squared difference of the scaled allele counts minus their average Poisson noise. The estimator of the extrinsic variance is the mean product of the scaled allele counts minus one. Each scaled count has expectation one, so this estimates their covariance, and it needs no Poisson correction because the two counts are independent given their expression factors.

With the true means and an infinite library, every term is an unbiased estimate of the corresponding moment of the expression factors. A finite library changes only the factorial terms. Given its library L and expression factor z, an allele count is binomial within L (Hybrid allele offsets), so E\[Y(Y − 1) | L, z\] = (Mz)²(1 − 1/L). We therefore divided each factorial term by 1 − 1/L of its allele library. The product term needs no factor, because the two allele counts of a cell are binomial within separate libraries. As for c, the fitted means are ratios of sums, and replacing each mean by its fitted value changes each term with a bias of order 1/N\_H, which we dropped:

```latex
\begin{aligned}
\hat{\sigma}^2_q &= \frac{1}{2N_{\mathrm{H}}}\sum_i \left[\frac{y_{\mathrm{Hc}i}(y_{\mathrm{Hc}i} - 1)}{O_{\mathrm{Hc}i}^2\,\hat{\mu}_{\mathrm{Hc}}^2\left(1 - 1/L_{\mathrm{Hc}i}\right)} + \frac{y_{\mathrm{He}i}(y_{\mathrm{He}i} - 1)}{O_{\mathrm{He}i}^2\,\hat{\mu}_{\mathrm{He}}^2\left(1 - 1/L_{\mathrm{He}i}\right)}\right] - \frac{1}{N_{\mathrm{H}}}\sum_i \frac{y_{\mathrm{Hc}i}\,y_{\mathrm{He}i}}{O_{\mathrm{Hc}i}\,O_{\mathrm{He}i}\,\hat{\mu}_{\mathrm{Hc}}\,\hat{\mu}_{\mathrm{He}}} \\
\mathrm{E}\left[\hat{\sigma}^2_v\right] - \sigma^2_v &= \mathcal{O}\left(\frac{1}{N_{\mathrm{H}}}\right), \qquad \mathrm{E}\left[\hat{\sigma}^2_q\right] - \sigma^2_q = \mathcal{O}\left(\frac{1}{N_{\mathrm{H}}}\right)
\end{aligned}
```

The factor is exact given the share of the gene in its library. The count of the gene inside its own library leaves the compositional term of Hybrid allele offsets, which grows with the mean count. We truncated both variance estimates at zero and report, beside their medians, the share of genes truncated and the shares of ω at 0 and at 1. The fitted allele and summed dispersions keep their finite-library floors, so the route check of Λ̂ carries the difference of those floors.

Plugging these estimates into the definition of Λ̂ gives the log₂ ratio of the estimated dispersion of a single genome to the estimated dispersion of the summed hybrid:

```latex
\begin{aligned}
\hat{\Lambda} &\equiv \log_2\frac{\hat{\sigma}^2_v + \hat{\sigma}^2_q}{\hat{\sigma}^2_v + \left[\hat{c}^2 + (1-\hat{c})^2\right]\hat{\sigma}^2_q}
\end{aligned}
```

Both truncated variances are nonnegative, so Λ̂ lies between 0 and 1. A zero estimate of the intrinsic variance gives Λ̂ = 0. When both variance estimates are zero the ratio is undefined, and we set Λ̂ to zero. Truncation therefore affects Λ̂ only for genes with a variance estimate near zero.

The estimated raw shift Λ̂\_raw is the difference between the estimated dispersion of a single genome and that of the summed hybrid:

```latex
\begin{aligned}
\hat{\Lambda}_{\mathrm{raw}} &\equiv \left(\hat{\sigma}^2_v + \hat{\sigma}^2_q\right) - \left(\hat{\sigma}^2_v + \left[\hat{c}^2 + (1-\hat{c})^2\right]\hat{\sigma}^2_q\right) \\
&= \hat{\sigma}^2_v - \hat{\sigma}^2_v + \hat{\sigma}^2_q - \left[\hat{c}^2 + (1-\hat{c})^2\right]\hat{\sigma}^2_q = \left[1 - \hat{c}^2 - (1-\hat{c})^2\right]\hat{\sigma}^2_q
\end{aligned}
```

## Appendix E. State-conditioned estimates

We estimated every contrast conditioned on one cell state and flagged the significant contrasts that the state, rather than the genotype, carries.

**Why the culture matters.** We grew the two parents together in one culture and the hybrid in a second culture. Every contrast between parental and hybrid cells, which includes the *trans* and dominance contrasts, therefore also carries any difference between the two cultures, and the design cannot separate that difference from the genotype. The total contrast compares the two parents within one culture, and the *cis* contrast compares two alleles within the same cells, so neither carries the culture difference. One culture difference is visible in the cells. A program of glucose derepression and of the induced stress response (Gasch et al. 2000) varies among cells. Its stress-response score, standardized with depth taken into account, exceeds 2.5 in 4.0% of *S. cerevisiae* parental cells and 5.9% of *S. eubayanus* parental cells, but in only 0.25% of hybrid cells. Its derepression score exceeds 4 in 3 of 834 and 6 of 1240 parental cells and in none of 2791 hybrid cells (check ST1, analysis/checks/state\_groups.R). In simulations of a state present in 0.1% to 0.3% of cells with a 50-fold expression change, the type I error of the dispersion test at the 5% level averaged 0.12 for total and 0.08 to 0.10 for *trans*, and reached 0.155, because a group that samples no state cells cannot show them in its bootstrap. The *cis* test averaged at most 0.06 across all settings and reached 0.09, because both alleles of a cell share its state (check M3, 200 datasets per setting). We therefore kept the unconditioned estimates and tests as the main analysis, refitted every contrast with the program in the mean, and flagged the calls that the program carries.

**Program score.** Twenty marker genes, the set 𝒢, define the program. Ten mark glucose derepression (ICL1, MLS1, CIT2, MDH2, ACS1, FOX2, ADH2, IDP2, JEN1, ALD4) and ten the induced stress response (HSP12, HSP26, HSP42, HSP104, CTT1, TPS1, TPS2, GSY2, GRE2, SSA4). We chose them before any noise estimate, as the first members of ordered candidate lists with a one-to-one ortholog in both species. For gene g in cell i, the score S\_gi is the log₂ of the summed marker counts per unit offset, with gene g's own count left out so that no gene enters its own covariate. In a hybrid cell the sum runs over both alleles, so both alleles of a cell share one score. We centered the score at its median within each culture, separately for the two parents, because the marker genes differ in expression between the species:

```latex
S_{gi} = \log_2\frac{\tfrac12 + \sum_{g' \in \mathcal{G},\, g' \neq g} y_{g'i}}{O_i} - \mathrm{median}_{i'}\left(\log_2\frac{\tfrac12 + \sum_{g' \in \mathcal{G},\, g' \neq g} y_{g'i'}}{O_{i'}}\right)
```

The median runs over the cells i′ of the same parent, or over all hybrid cells. The pseudocount ½ keeps the score finite in a cell without marker counts. The offset of a hybrid cell's score is that of the whole cell, L\_Hi/D, and any constant factor in the offset cancels in the centering. A score of zero marks the typical cell of its culture, and each unit of S\_gi doubles the program's expression. We computed S\_gi once from the observed counts and held it fixed.

**Conditioned mean.** The mean count of a cell now depends on its score through a log-linear term with slope τ\_r, the log₂ change in the gene's mean for each log₂ unit of the program:

```latex
\mathrm{E}\left[Y_{ri} \mid S_{gi}\right] = M_i = O_i\,\mu_r\,2^{\tau_r S_{gi}}, \qquad \mathrm{Var}\left[Y_{ri} \mid S_{gi}\right] = M_i + \varphi_r\,M_i^2
```

Here μ\_r is the expected count at the reference depth of a cell at S\_gi = 0, the typical state of its culture, and φ\_r is the dispersion around the conditioned mean. We estimated μ\_r and τ\_r from the two Poisson score equations, which extend the estimating equation of μ̂\_r in *Mean estimator* by one equation for τ\_r:

```latex
\begin{aligned}
\sum_i \left(y_{ri} - \hat{M}_i\right) &= 0, \qquad \sum_i S_{gi}\left(y_{ri} - \hat{M}_i\right) = 0, \qquad \hat{M}_i = O_i\,\hat{\mu}_r\,2^{\hat{\tau}_r S_{gi}} \\
\hat{\tau}_r = 0 \quad &\Rightarrow\quad \sum_i \left(y_{ri} - O_i\,\hat{\mu}_r\right) = 0 \quad\Rightarrow\quad \hat{\mu}_r = \frac{\sum_i y_{ri}}{\sum_i O_i}
\end{aligned}
```

These equations assume only the form of the mean, so they are the quasi-Poisson estimating equations (Wedderburn 1974, McCullagh and Nelder 1989), and their solution contains no φ. Without the covariate they give the ratio estimate of the main text. We solved them by Newton steps from the ratio estimate and τ\_r = 0, halving each step that lowered the Poisson log-likelihood. The allele means and the per-genome hybrid mean then follow from μ̂\_r as in the main text. In 300 simulated groups of 500 cells with τ\_r = 0.8 and φ = 0.5, τ̂\_r averaged 0.798 (SD 0.080).

**Conditioned dispersion.** The mean now uses two parameters, so the Cox–Reid adjustment uses the information matrix of both (Cox and Reid 1987, McCarthy et al. 2012). We write ℐ\_0, ℐ\_1, and ℐ\_2 for the weighted sums of the zeroth, first, and second powers of the score. Up to constant factors of ln 2 that do not move the maximum, they are the entries of the information matrix of log μ\_r and τ\_r, and its determinant is ℐ\_0ℐ\_2 − ℐ\_1²:

```latex
\begin{aligned}
\ell^{\mathrm{CR}}_r(\varphi) &\equiv \ell_r(\varphi) - \tfrac12\log\left[\mathcal{I}_0(\varphi)\,\mathcal{I}_2(\varphi) - \mathcal{I}_1(\varphi)^2\right], \qquad \mathcal{I}_0(\varphi) = \sum_i \frac{\hat{M}_i}{1 + \varphi\hat{M}_i}, \quad \mathcal{I}_1(\varphi) = \sum_i \frac{S_{gi}\hat{M}_i}{1 + \varphi\hat{M}_i}, \quad \mathcal{I}_2(\varphi) = \sum_i \frac{S_{gi}^2\hat{M}_i}{1 + \varphi\hat{M}_i} \\
\hat{\tau}_r = 0 \ \text{fixed} \quad &\Rightarrow\quad \ell^{\mathrm{CR}}_r(\varphi) = \ell_r(\varphi) - \tfrac12\log\mathcal{I}_0(\varphi) = \ell_r(\varphi) - \tfrac12\log\sum_i \frac{\hat{M}_i}{1 + \varphi\,\hat{M}_i}
\end{aligned}
```

Here ℓ\_r(φ) is the NB log-likelihood with every cell's mean fixed at M̂\_i. With the slope fixed at zero, the adjustment returns the one-parameter form of *Estimating μ and φ*. A score with no variance among the cells of a group carries no information, so we fitted that group without it.

As in Estimating μ and φ, the estimator is the maximizer of the adjusted log-likelihood over φ ≥ 0, where φ = 0 gives the Poisson limit:

```latex
\hat{\varphi}_r = \arg\max_{\varphi \ge 0}\ \ell^{\mathrm{CR}}_r(\varphi)
```

In simulations with a gamma expression factor and a log-linear score effect (600 cells, φ = 0.3, 200 replicates), the conditioned estimate averaged 0.300, while the unconditioned estimate averaged 0.82 because it absorbed the program's variance. With Poisson counts and a score effect (300 replicates), 48% of conditioned estimates fell on the boundary, close to the 50% expected for a parameter on the boundary.

**Contrasts, bootstrap, and flags.** We built every contrast of every quantity from the conditioned fits as in *Contrasts and significance*, so the log₂ and raw dispersion, burst frequency, burst size, and kinetic balance contrasts follow from μ̂\_r and φ̂\_r exactly as before. Each of the 1,000 replicates of the first bootstrap stage refitted every group twice, with and without the score. A resampled cell kept its score. This gave each contrast a conditioned estimate Δ^S with a 95% percentile interval, and the paired change Δ − Δ^S between the unconditioned and conditioned contrasts on the same cells, with its own percentile interval. These intervals rest on the 1,000 first-stage replicates even where the reported unconditioned interval rests on more. We built no null for the conditioned contrasts, so they carry intervals but no p-values. We flagged a contrast with a significant unconditioned test (adjusted p-value below 0.05, Multiple testing) when its conditioned interval contains zero and the interval of its change excludes zero. For the *trans* and dominance contrasts a flag marks an effect confounded with the culture. For the total and *cis* contrasts, whose groups share a culture, it marks an effect of the program itself. The figures draw flagged genes as open triangles.

The contrasts of the hybrid with the parents that carry the dispersion scaling were conditioned with the same fixed Ξ, and their flags were read from these conditioned fits. The program needs at least 10 of its 20 marker genes among the retained genes. For each parent and for the hybrid we report the mean marker count per cell and the 90th and 99th percentiles and the maximum of the centred score.

**What conditioning removes.** Conditioning removes the program's contribution to each group's dispersion, and it evaluates each group's mean at the typical state of its culture, so the share of cells in the program no longer moves the mean contrasts. It does not remove a difference between the cultures in their typical program level, which the centering assigns to each culture's own median. It also leaves every culture difference that the score does not measure. The score is measured with counting noise, so the conditioning is partial and the conditioned dispersion stays above the dispersion given the true state. The marker genes keep their tests, and their conditioned dispersion measures the noise beyond what the other markers explain.

## Appendix F. Correlation of mean and dispersion errors on shared cells

When the mean and dispersion of a group are fitted on the same cells, as in the kinetic balance and burst size partitions, their errors can be correlated, so we asked when. Within one group, let the mean be fitted on a set of cells K and the dispersion on a set U, which may share cells. The error of the fitted mean is a sum of count deviations over K. The fitted dispersion sets the slope of the log-likelihood in φ to zero (*Estimating μ and φ*), so to first order its error is proportional to the sum over U of the per-cell slopes ℓ′\_i, evaluated at the true mean and at the dispersion that the fit converges to, which is φ when the counts follow the NB. The Cox–Reid adjustment and the substitution of M̂\_i for M\_i change this error only at second order: the slope of the adjustment does not grow with the number of cells, and the derivative of ℓ′\_i in M\_i has expectation zero by the orthogonality of Appendix A, so its product with the error of the mean is of second order. Writing out the covariance of the two errors with these definitions, the expected counts M\_i are constants, a count and a slope from different cells are independent, and only cells in both sets remain:

```latex
\begin{aligned}
\hat{\mu}_K - \mu &= \frac{\sum_{i \in K}\left(Y_i - M_i\right)}{\sum_{i \in K} O_i}, \qquad \hat{\varphi}_U - \varphi \propto \sum_{j \in U} \ell'_j \\
\mathrm{Cov}\left[\hat{\mu}_K - \mu,\ \hat{\varphi}_U - \varphi\right] &\propto \mathrm{Cov}\left[\sum_{i \in K}\left(Y_i - M_i\right),\ \sum_{j \in U} \ell'_j\right] = \sum_{i \in K}\sum_{j \in U}\mathrm{Cov}\left[Y_i, \ell'_j\right] \\
&= \sum_{i \in K \cap U}\mathrm{Cov}\left[Y_i, \ell'_i\right], \qquad \text{since } \mathrm{Cov}\left[Y_i, \ell'_j\right] = 0 \text{ for } i \ne j
\end{aligned}
```

Each remaining term is zero when the counts follow the NB. A slope has mean zero, so the covariance is the mean of the count times its slope. Differentiating the sum of y times its probability turns this mean into the derivative of the expected count with respect to φ, and the expected count does not depend on φ. The step sums over the NB probability, so it holds when the counts follow the NB:

```latex
\mathrm{Cov}\left[Y_i, \ell'_i\right] = \mathrm{E}\left[Y_i\,\ell'_i\right] = \sum_y y\,\frac{\partial \Pr(y \mid M_i, \varphi)}{\partial \varphi} = \frac{\partial}{\partial \varphi}\sum_y y\,\Pr(y \mid M_i, \varphi) = \frac{\partial M_i}{\partial \varphi} = 0
```

The mean and dispersion errors of one group are therefore uncorrelated when the two sets share no cells, whatever the distribution of the counts. When the sets share cells, the errors are uncorrelated if the counts follow the NB, and more generally, for the moment estimator below, if the third central moment of the expression factor equals 2φ². The factor of a hybrid allele is not gamma in general, because it has a shared and a private part, so shared cells can correlate the two errors.

To size this covariance, we used the moment estimator of Appendix C, whose first-order error is explicit, with equal offsets scaled to one so that every cell has the same weight and M\_i = μ. Let z\_i be the expression factor of cell i, with mean one and variance φ, so that given z\_i the count Y\_i is Poisson with mean μ z\_i. The estimator averages \[(Y\_j − μ̂\_U)² − μ̂\_U\]/μ̂\_U² over U. As a function of the fitted mean μ̂\_U, the expected value of this bracket is \[μ + μ²φ + (μ − μ̂\_U)² − μ̂\_U\]/μ̂\_U², and its derivative with respect to μ̂\_U at μ̂\_U = μ is −(1/μ² + 2φ/μ). Expanding the estimator around the true mean gives its error. A count in K and a term in U covary only through the cells in both sets, and the fitted mean of U covaries with the mean of K through the variance of one count over those cells. We write N\_K, N\_U, and N\_{K∩U} for the numbers of cells in K, in U, and in both. Because E\[Y\_i − μ\] = 0, the covariance of a count with the bracket is its third central moment divided by μ², and the variance of a count is μ(1 + μφ) for any mean-one factor with variance φ:

```latex
\begin{aligned}
\hat{\varphi}_U - \varphi &\approx \frac{1}{N_U}\sum_{j \in U}\left[\frac{(Y_j - \mu)^2 - \mu}{\mu^2} - \varphi\right] - \left(\frac{1}{\mu^2} + \frac{2\varphi}{\mu}\right)\left(\hat{\mu}_U - \mu\right) \\
\mathrm{Cov}\left[\hat{\mu}_K - \mu,\ \hat{\varphi}_U - \varphi\right] &\approx \frac{N_{K \cap U}}{N_K N_U}\left\{\frac{\mathrm{E}\left[(Y_i - \mu)^3\right]}{\mu^2} - \left(\frac{1}{\mu^2} + \frac{2\varphi}{\mu}\right)\mu\left(1 + \mu\varphi\right)\right\}
\end{aligned}
```

The third central moment follows from writing Y\_i − μ as the Poisson deviation Y\_i − μ z\_i plus the factor deviation μ(z\_i − 1). Given z\_i, the Poisson deviation has mean zero and its second and third moments equal μ z\_i. Expanding the cube leaves three terms, because the term with one Poisson deviation and the square of the factor deviation has conditional mean zero, and E\[z\_i²\] = 1 + φ gives E\[z\_i(z\_i − 1)\] = φ:

```latex
\begin{aligned}
\mathrm{E}\left[(Y_i - \mu)^3\right] &= \mathrm{E}\left[(Y_i - \mu z_i)^3\right] + 3\,\mathrm{E}\left[(Y_i - \mu z_i)^2\,\mu(z_i - 1)\right] + \mu^3\,\mathrm{E}\left[(z_i - 1)^3\right] \\
&= \mu + 3\mu^2\,\mathrm{E}\left[z_i(z_i - 1)\right] + \mu^3\,\mathrm{E}\left[(z_i - 1)^3\right] \\
&= \mu + 3\mu^2\varphi + \mu^3\,\mathrm{E}\left[(z_i - 1)^3\right]
\end{aligned}
```

Substituting this moment and expanding the product in the second term leaves a covariance that depends on the third central moment of the expression factor alone:

```latex
\begin{aligned}
\mathrm{Cov}\left[\hat{\mu}_K - \mu,\ \hat{\varphi}_U - \varphi\right] &\approx \frac{N_{K \cap U}}{N_K N_U}\left\{\frac{1}{\mu} + 3\varphi + \mu\,\mathrm{E}\left[(z_i - 1)^3\right] - \left(\frac{1}{\mu} + 3\varphi + 2\mu\varphi^2\right)\right\} \\
&= \frac{N_{K \cap U}}{N_K N_U}\,\mu\left(\mathrm{E}\left[(z_i - 1)^3\right] - 2\varphi^2\right)
\end{aligned}
```

A gamma factor with mean one and variance φ has third central moment 2φ², so the covariance vanishes, as the slope argument above showed. A factor whose third central moment differs from 2φ² leaves a covariance that shrinks as 1/N like the variances of the two estimates, so the correlation depends on the overlap N\_{K∩U}/√(N\_K N\_U) and does not fall as the sample grows. Kinetic balance and burst size contrasts fit the mean and dispersion on the same cells and carry this correlation. It adds a covariance term to the standard errors derived in *Burst kinetics*, and the bootstrap standard errors of both contrasts include it. We derived the covariance for the moment estimator with equal offsets. The NB maximum likelihood fit depends on the third moment in the same way, through the covariance of a count with its slope, which no longer equals ∂M\_i/∂φ, but we did not derive its coefficient.

We measured this correlation in the data over the 1,000 replicates of the first bootstrap stage. For each gene, the correlation of log₂ μ̂ and log₂ φ̂ across replicates was computed in each parent on all of its cells and in each hybrid allele on the *cis* cells and on the *trans* cells of each partition: those of the mean, the dispersion, the kinetic balance and the burst size. The same correlation was computed between the log₂ mean contrast and the log₂ dispersion contrast, for the total contrast and for the *cis* and *trans* contrasts of each partition, each pair fitted on the same cells. Replicates with a zero or failed dispersion fit were left out, and we report the quartiles of each correlation across genes.

## References

Ashburner M, Ball CA, Blake JA, Botstein D, Butler H, Cherry JM, Davis AP, Dolinski K, Dwight SS, Eppig JT, Harris MA, Hill DP, Issel-Tarver L, Kasarskis A, Lewis S, Matese JC, Richardson JE, Ringwald M, Rubin GM, Sherlock G (2000) Gene Ontology: tool for the unification of biology. Nature Genetics 25:25–29. https://doi.org/10.1038/75556

Basehoar AD, Zanton SJ, Pugh BF (2004) Identification and distinct regulation of yeast TATA box-containing genes. Cell 116:699–709. https://doi.org/10.1016/S0092-8674(04)00205-3

Beaton AE, Tukey JW (1974) The fitting of power series, meaning polynomials, illustrated on band-spectroscopic data. Technometrics 16:147–185. https://doi.org/10.1080/00401706.1974.10489171

Benjamini Y, Hochberg Y (1995) Controlling the false discovery rate: a practical and powerful approach to multiple testing. Journal of the Royal Statistical Society, Series B 57:289–300. https://doi.org/10.1111/j.2517-6161.1995.tb02031.x

Besag J, Clifford P (1991) Sequential Monte Carlo p-values. Biometrika 78:301–304. https://doi.org/10.1093/biomet/78.2.301

Blondel VD, Guillaume JL, Lambiotte R, Lefebvre E (2008) Fast unfolding of communities in large networks. Journal of Statistical Mechanics: Theory and Experiment 2008:P10008. https://doi.org/10.1088/1742-5468/2008/10/P10008

Bucher P (1990) Weight matrix descriptions of four eukaryotic RNA polymerase II promoter elements derived from 502 unrelated promoter sequences. Journal of Molecular Biology 212:563–578. https://doi.org/10.1016/0022-2836(90)90223-9

Clopper CJ, Pearson ES (1934) The use of confidence or fiducial limits illustrated in the case of the binomial. Biometrika 26:404–413. https://doi.org/10.1093/biomet/26.4.404

Cohen J (1960) A coefficient of agreement for nominal scales. Educational and Psychological Measurement 20:37–46. https://doi.org/10.1177/001316446002000104

Cox DR, Reid N (1987) Parameter orthogonality and approximate conditional inference. Journal of the Royal Statistical Society, Series B 49:1–39. https://doi.org/10.1111/j.2517-6161.1987.tb01422.x

Dadiani M, van Dijk D, Segal B, Field Y, Ben-Artzi G, Raveh-Sadka T, Levo M, Kaplow I, Weinberger A, Segal E (2013) Two DNA-encoded strategies for increasing expression with opposing effects on promoter dynamics and transcriptional noise. Genome Research 23:966–976. https://doi.org/10.1101/gr.149096.112

Davison AC, Hinkley DV (1997) Bootstrap Methods and their Application. Cambridge University Press, Cambridge. ISBN 0-521-57391-2. https://doi.org/10.1017/CBO9780511802843

Efron B, Tibshirani RJ (1993) An Introduction to the Bootstrap. Chapman and Hall, New York. ISBN 0-412-04231-2. https://doi.org/10.1007/978-1-4899-4541-9

Elowitz MB, Levine AJ, Siggia ED, Swain PS (2002) Stochastic gene expression in a single cell. Science 297:1183–1186. https://doi.org/10.1126/science.1070919

Fraser HB (2019) Improving estimates of compensatory *cis*-*trans* regulatory divergence. Trends in Genetics 35:3–5. https://doi.org/10.1016/j.tig.2018.09.003

Gandy A, Hahn G (2014) MMCTest—a safe algorithm for implementing multiple Monte Carlo tests. Scandinavian Journal of Statistics 41:1083–1101. https://doi.org/10.1111/sjos.12085

Gasch AP, Spellman PT, Kao CM, Carmel-Harel O, Eisen MB, Storz G, Botstein D, Brown PO (2000) Genomic expression programs in the response of yeast cells to environmental changes. Molecular Biology of the Cell 11:4241–4257. https://doi.org/10.1091/mbc.11.12.4241

Gasch AP, Yu FB, Hose J, Escalante LE, Place M, Bacher R, Kanbar J, Ciobanu D, Sandor L, Grigoriev IV, Kendziorski C, Quake SR, McClean MN (2017) Single-cell RNA sequencing reveals intrinsic and extrinsic regulatory heterogeneity in yeast responding to stress. PLOS Biology 15:e2004050. https://doi.org/10.1371/journal.pbio.2004050

Greenwood M, Yule GU (1920) An inquiry into the nature of frequency distributions representative of multiple happenings with particular reference to the occurrence of multiple attacks of disease or of repeated accidents. Journal of the Royal Statistical Society 83:255–279. https://doi.org/10.2307/2341080

Hao Y, Stuart T, Kowalski MH, Choudhary S, Hoffman P, Hartman A, Srivastava A, Molla G, Madad S, Fernandez-Granda C, Satija R (2024) Dictionary learning for integrative, multimodal and scalable single-cell analysis. Nature Biotechnology 42:293–304. https://doi.org/10.1038/s41587-023-01767-y

Hornung G, Bar-Ziv R, Rosin D, Tokuriki N, Tawfik DS, Oren M, Barkai N (2012) Noise–mean relationship in mutated promoters. Genome Research 22:2409–2417. https://doi.org/10.1101/gr.139378.112

Hubert L, Arabie P (1985) Comparing partitions. Journal of Classification 2:193–218. https://doi.org/10.1007/BF01908075

Jackson CA, Castro DM, Saldi GA, Bonneau R, Gresham D (2020) Gene regulatory network reconstruction using single-cell RNA sequencing of barcoded genotypes in diverse environments. eLife 9:e51254. https://doi.org/10.7554/eLife.51254

Jariani A, Vermeersch L, Cerulus B, Perez-Samper G, Voordeckers K, Van Brussel T, Thienpont B, Lambrechts D, Verstrepen KJ (2020) A new protocol for single-cell RNA-seq reveals stochastic gene expression during lag phase in budding yeast. eLife 9:e55320. https://doi.org/10.7554/eLife.55320

Kanehisa M, Goto S (2000) KEGG: Kyoto Encyclopedia of Genes and Genomes. Nucleic Acids Research 28:27–30. https://doi.org/10.1093/nar/28.1.27

Keren L, van Dijk D, Weingarten-Gabbay S, Davidi D, Jona G, Weinberger A, Milo R, Segal E (2015) Noise in gene expression is coupled to growth rate. Genome Research 25:1893–1902. https://doi.org/10.1101/gr.191635.115

Lawless JF (1987) Negative binomial and mixed Poisson regression. Canadian Journal of Statistics 15:209–225. https://doi.org/10.2307/3314912

McCarthy DJ, Chen Y, Smyth GK (2012) Differential expression analysis of multifactor RNA-Seq experiments with respect to biological variation. Nucleic Acids Research 40:4288–4297. https://doi.org/10.1093/nar/gks042

McCullagh P, Nelder JA (1989) Generalized Linear Models, 2nd edn. Chapman and Hall, London. ISBN 0-412-31760-5. https://doi.org/10.1007/978-1-4899-3242-6

Nadal-Ribelles M, Islam S, Wei W, Latorre P, Nguyen M, de Nadal E, Posas F, Steinmetz LM (2019) Sensitive high-throughput single-cell RNA-seq reveals within-clonal transcript correlations in yeast populations. Nature Microbiology 4:683–692. https://doi.org/10.1038/s41564-018-0346-9

Newman JRS, Ghaemmaghami S, Ihmels J, Breslow DK, Noble M, DeRisi JL, Weissman JS (2006) Single-cell proteomic analysis of *S. cerevisiae* reveals the architecture of biological noise. Nature 441:840–846. https://doi.org/10.1038/nature04785

Raj A, Peskin CS, Tranchina D, Vargas DY, Tyagi S (2006) Stochastic mRNA synthesis in mammalian cells. PLoS Biology 4:e309. https://doi.org/10.1371/journal.pbio.0040309

Rousseeuw PJ (1987) Silhouettes: a graphical aid to the interpretation and validation of cluster analysis. Journal of Computational and Applied Mathematics 20:53–65. https://doi.org/10.1016/0377-0427(87)90125-7

Schäfer J, Strimmer K (2005) A shrinkage approach to large-scale covariance matrix estimation and implications for functional genomics. Statistical Applications in Genetics and Molecular Biology 4:32. https://doi.org/10.2202/1544-6115.1175

Schuirmann DJ (1987) A comparison of the two one-sided tests procedure and the power approach for assessing the equivalence of average bioavailability. Journal of Pharmacokinetics and Biopharmaceutics 15:657–680. https://doi.org/10.1007/BF01068419

Sharon E, van Dijk D, Kalma Y, Keren L, Manor O, Yakhini Z, Segal E (2014) Probing the effect of promoters on noise in gene expression using thousands of designed sequences. Genome Research 24:1698–1706. https://doi.org/10.1101/gr.168773.113

Spellman PT, Sherlock G, Zhang MQ, Iyer VR, Anders K, Eisen MB, Brown PO, Botstein D, Futcher B (1998) Comprehensive identification of cell cycle-regulated genes of the yeast *Saccharomyces cerevisiae* by microarray hybridization. Molecular Biology of the Cell 9:3273–3297. https://doi.org/10.1091/mbc.9.12.3273

Stephens M (2016) False discovery rates: a new deal. Biostatistics kxw041. https://doi.org/10.1093/biostatistics/kxw041

Stewart-Ornstein J, Weissman JS, El-Samad H (2012) Cellular noise regulons underlie fluctuations in *Saccharomyces cerevisiae*. Molecular Cell 45:483–493. https://doi.org/10.1016/j.molcel.2011.11.035

Subramanian A, Tamayo P, Mootha VK, Mukherjee S, Ebert BL, Gillette MA, Paulovich A, Pomeroy SL, Golub TR, Lander ES, Mesirov JP (2005) Gene set enrichment analysis: a knowledge-based approach for interpreting genome-wide expression profiles. Proceedings of the National Academy of Sciences of the USA 102:15545–15550. https://doi.org/10.1073/pnas.0506580102

Wedderburn RWM (1974) Quasi-likelihood functions, generalized linear models, and the Gauss-Newton method. Biometrika 61:439–447. https://doi.org/10.1093/biomet/61.3.439

Wittes J, Brittain E (1990) The role of internal pilot studies in increasing the efficiency of clinical trials. Statistics in Medicine 9:65–72. https://doi.org/10.1002/sim.4780090113

Wittkopp PJ, Haerum BK, Clark AG (2004) Evolutionary changes in *cis* and *trans* gene regulation. Nature 430:85–88. https://doi.org/10.1038/nature02698

Wolock SL, Lopez R, Klein AM (2019) Scrublet: computational identification of cell doublets in single-cell transcriptomic data. Cell Systems 8:281–291.e9. https://doi.org/10.1016/j.cels.2018.11.005

Wu T, Hu E, Xu S, Chen M, Guo P, Dai Z, Feng T, Zhou L, Tang W, Zhan L, Fu X, Liu S, Bo X, Yu G (2021) clusterProfiler 4.0: a universal enrichment tool for interpreting omics data. The Innovation 2:100141. https://doi.org/10.1016/j.xinn.2021.100141

Xi L, Fondufe-Mittendorf Y, Xia L, Flatow J, Widom J, Wang JP (2010) Predicting nucleosome positioning using a duration Hidden Markov Model. BMC Bioinformatics 11:346. https://doi.org/10.1186/1471-2105-11-346

# Validation checks of the methods document

Covers `docs/methods.md`. The check scripts are in `analysis/checks/`, and `analysis/doc_checks.R` runs them and maps each statement of the Methods to the checks that support it (`results/checks/DOC_CHECKS.csv`). Their functions are in `R/functions_checks.R` and `R/functions_artefacts.R`. Two checks run as cluster arrays: P1 in `cluster/scripts/sign_boot_grid.R` (`cluster/submit/sign_boot.sub`) and T0, T8 and T12 in `cluster/scripts/artefact_null_grid.R` (`cluster/submit/artefact_null.sub`). Results are written to `results/checks/` (one `<ID>.rds` per check, `summary.csv` and `REPORT.md`), which git ignores. This file keeps the check index, the retired checks, the code and document mismatches, the rerun note and the numbers of each run, by date.

Every script that starts from the Section 1 checkpoint rebuilds the offsets of Section 2 with `library_offsets()`: D is the median library over all cells (both parents and the whole hybrid cells, `DEPTH.REF` in Section 2), a parent's offset is its library over D and each hybrid allele's the library of its own genome over D. D sets only the units of mu, so every dispersion and every log2 contrast is the same at any D. Fitted means, log2 mu_H and the mu grids of M1 to M4 are on the pipeline's scale from Dec 16 on; the numbers of earlier runs below used the median parental library.

## Check index

| ID | Script | What it checks | Needs |
|---|---|---|---|
| A1 | `checks_sim.R` | Bias, SD and RMSE of the Cox–Reid estimate, the unadjusted profile ML and the Appendix C moment estimator (`fit_dispersion(method = "weighted")`) against φ, and the relative bias × N M̄ φ | none |
| A2 | `checks_sim.R` | The closed-form adjusted slope at φ = 0 against a finite difference of the stable and lgamma forms of the likelihood; the fitted φ against a 2000-point grid maximum | none |
| A3 | `checks_data.R` | Fits at either end of the search range, and φ = 0 by the slope rule | Section 2 |
| A4_sim, C7_sim | `checks_sim.R` | Correlation of mean and dispersion errors of one allele on the same, half-overlapping and disjoint cells, of the cis contrast, and across the two alleles (C7) | none |
| A4_theory | `checks_sim.R` | The first-order covariance μ(E[(a − 1)³] − 2φ²)/N of mean and moment dispersion on shared cells against simulation (gamma, lognormal, bimodal, shared × private gamma factors) | none |
| A4_data, A6, C7_data, D8 | `checks_data.R` | Local bootstrap of 300 genes (`data_boot_gene()`, `boot_gene_stats()`): cor(μ̂, φ̂) within each dataset and of the contrasts (A4); the burst couplings and SE ratios of the parents and of the allele fits on all hybrid cells (A6); the cross-allele correlations (C7); the SE of the dispersion contrasts with the split correction recomputed per replicate against none (D8) | Sections 1 and 2 |
| A5 | `checks_data.R` | Variance ratio of the ratio mean to the NB ML mean against the cap 1 + CV²(O) | Section 2 |
| A7_sim, A7_data | `checks_sim.R`, `checks_data.R` | Bias of φ from a gene's own counts in its library (simulation); φ by depth tercile with depth and constant offsets, and the largest library share of a gene (data) | none; Sections 1 and 2 |
| A8 | `checks_data.R` | Binomial thinning of the parents at p = 0.5: μ̂ halves, φ̂ stays | Sections 1 and 2 |
| A9 | `checks_sim.R` | Whether truncation at zero explains the sparse-cell bias: profile ML, Cox–Reid, and the Appendix C estimator untruncated and truncated | none |
| A10 | `checks_sim.R` | N Cov(μ̂_A, φ̂_B) on overlapping cell sets against the formula, for four estimators, equal and observed offsets | none |
| A11 | `checks_data.R` | Third moment of the expression factor against the gamma (factorial moments; each gene against NB data simulated at its own fit) | Sections 1 and 2 |
| B1, B2_data | `checks_data.R` | The binomial split: bin variance of ŝ against 1/L, Spearman(ŝ, L); a split-half estimate of σ²_s against the law of total variance | Section 2 |
| B3 | `checks_sim.R` | Closed loop of the library split correction: bias of the corrected allele φ, the share truncated by the correction, the allele mean bias | none |
| B4, B4_addendum | `checks_sim.R` | Cox–Reid and the Appendix C estimator when the factor t·a is not gamma; the addendum at 20,000 cells with equal offsets and at the observed hybrid depths | none |
| B6 | `checks_data.R` | Fits truncated at zero by the split correction | Section 2 |
| C1, C2, C3, C6 | `checks_data.R` | Partition fractions and sizes; the cis variance against subsample size (slope −1); var_cis / var_trans from the bootstrap SEs; depth balance of the partitions and call stability over 50 random partitions (Wald approximation) | Section 2 (C3 reads the bootstrap outputs merged into it) |
| C4 | `checks_sim.R` | Size of the cis and trans sign tests of the mean under the null, with chi estimated from the same cells or fixed, the cis and trans cells alternating along the depth order | none |
| D9 | `checks_data.R` | Genes at the sign test's p-value floor 2/(B + 1), B the replicates of each gene's final bootstrap stage, and the reach of BH | Section 2 (bootstrap outputs merged into it) |
| E3_sim | `checks_sim.R` | Coverage of the 95% percentile intervals of the log2 dispersion, burst size and κ contrasts with zero refits at −∞, and the share of replicates at ±∞ or undefined | none |
| E4 | `checks_data.R` | Gene sets and exclusions per contrast and scale (tables) | Section 2 |
| F1_sim, F1_data | `checks_sim.R`, `checks_data.R` | Bias, convergence and boundary rate of the Appendix C estimator; on the data, its convergence, boundary share and agreement with Cox–Reid | none; Section 2 |
| F2, F3, F4 | `checks_sim.R` | Large-N limits of the Appendix D estimators (`ploidy_components()`) with binomial library splits; Appendix D at the observed N; unequal intrinsic variances | none |
| F5, F5_routes | `checks_data.R` | Observed log₂(φ_H/φ_sum) against the predicted Λ; the bootstrap SD of the summed route over route A (local bootstrap), with `ROUTE.CHECK` | Sections 1 and 2 |
| G1, G2, G3 | `checks_data.R`, `checks_text.R` | Every number the text quotes, regenerated; every DOI through Crossref; the variance cap, the partition quadratic and its limits | Section 2; network; none |
| L1 to L8 | `estimator_leak.R` | Cox–Reid against the Appendix C estimator by mean count and φ (L1), the leak of mean differences into dispersion contrasts in same-cell and disjoint arms (L2, L5 on raw Δφ), trimming (L3), the factor's third moment (L4), a variance term linear in the mean (L6), cells carrying extreme counts (L7), depth scaling per gene (L8) | Section 1 |
| T0 to T12 | `artefact_tests.R` | Why the data depart from the NB (T5 blocked: no empty droplets); the NB null (T0) and the scenario datasets (T8, T12) run in the artefact array, or locally on a gene subset with `ART.LOCAL` | Section 1; artefact array |
| M1, M2, M3 | `estimator_mse.R` | Bias, variance and MSE of both estimators per group (M1) and per log2 contrast (M2) at the observed depths; the type I error of the sign test under a rare cell state in every group (M3, rejection at p ≤ α) | Section 1 |
| M4, DOM1 | `analysis/doc_checks.R` | Whether the state-conditioned layer flags the false calls of a rare state (`rare_cond_cell()`); the bias of the dominance and full-cell contrasts when the hybrid departs from its parents (`dominance_bias_cell()`) | Section 1 (M4); none (DOM1) |
| SC1 to SC3 | `state_conditioned.R` | Each gene's Cox–Reid dispersion with and without GO-module state scores in the mean (`state_cr_glm()`), and the cis and trans contrasts and own slopes under both | Section 1 |
| ST1 | `state_groups.R` | Cell numbers in 24 candidate states per group, and a PCA per group without the marker genes | Section 1 |
| P1, P1_local | `sign_boot_test.R` | Type I error and power of the bootstrap sign test for every dispersion-family contrast at the observed depths, and the cost of counting ties and undefined replicates on the null side | sign_boot array (P1); Section 1 (P1_local) |
| MID1 | `mid_shift_check.R` | The median midparent contrast d of the log2 mean and dispersion over non-significant calibrators, with gene- and cell-bootstrap intervals | Section 2 |
| MID1_ckpt1, MID2 to MID6 | `mid_shift_ckpt1.R`, `mid_excess_ckpt1.R`, `mid_thin_ckpt1.R`, `mid_subsample_ckpt1.R`, `dom_shift_bins_ckpt1.R`, `dom_shift_fit_ckpt1.R` | MID1 point estimates with calibrators by \|total\| and \|trans\| below τ; the linear excess (MID2); parents thinned to allele depth (MID3), with matched cell numbers (MID4); decile medians of the shift (MID5); ten candidate curves for the shift with split-half cross-validation (MID6) | Section 1 |

`analysis/checks/gene_mu_phi_table.R` writes the per-gene μ and φ of the four groups from the Section 1 checkpoint (`results/tables/gene_mu_phi_checkpoint1.csv`); it is a table, not a check.

## Retired checks

D1 to D7, D10, E1, E2, E3 (data arm) and H5 tested the permutation, simulated and shifted bootstrap nulls, the resolution gate and the likelihood bounds, which the bootstrap sign test replaced on Nov 20 (P1 checks its size). B2 (simulation arm) and B5 tested the transcriptome share correction and the per-genome mean from summed rescaled counts, which the library split correction replaced. A1, B4 and F1 also compared a reference implementation of the Appendix C estimator with `fit_dispersion(method = "weighted")`; the two were identical (largest difference 1.1e-15 on 500 genes, no convergence difference), so those checks now report the one estimator. Numbers of retired checks in the dated sections below describe the old tests and are kept for the record.

## Code and document mismatches

1. **CV in the variance cap.** N Σ O²/(Σ O)² = 1 + CV²(O) holds exactly only with the population CV (divisor N). The document does not state the divisor. G3 shows the identity at rounding error with the population CV and not with the sample CV. The difference is of order 1/N, so it is negligible at the observed group sizes.
2. **Gene set for the quoted median dispersions.** The text quotes median φ of Hc 0.150 and He 0.152 without naming the genes. G1 reports the median over genes with an informative mean and φ > 0 and the median of all fits.
3. **Allele weight π in B4.** The allele weight π is read as the allele's mean share, so t = s/π with variance σ²_s/π². This reading is confirmed.
4. **Numerical precision of `.cr_loglik()` (not a document mismatch).** The lgamma form takes the difference of two terms of size log Γ(1/φ). At φ = 1e-8 its finite-difference slope is dominated by rounding (A2). The fit searches φ ≥ 3.06e-7, and A2(b) checks the fitted maxima against a grid.
5. **Uncorrelated mean and dispersion errors** (Methods: Separate partitions for each quantity). The derivation holds only for gamma expression factors; see the next section. The bootstrap SEs, intervals and sign tests read the replicates, which carry the data's covariance.
6. **C6 call stability** uses a Wald approximation, |estimate / bootstrap SE| > 1.96, instead of rerunning the bootstrap sign tests for each of the 50 random partitions.
7. **Midpoints of the mean** (Nov 20). The Methods' mean formulas in Contrasts between groups give arithmetic midpoints; the code takes geometric midpoints on the log2 scale.
8. **Shared shift** (Dec 15). The Methods describe a loess (span 0.3) refitted in every replicate; the code fits Ξ once, a bisquare robust line in log₂ μ_H over equivalent calibrators, and holds it fixed in every replicate.
9. **Moment estimator flag.** The `w*` columns and their flag against the Cox–Reid 95% interval come from the first bootstrap stage (1,000 replicates), not from each gene's final stage.
10. **P1 tests log2 contrasts at an observed zero**, which the pipeline does not (see the P1 results).

## Overlapping cell sets: the derivation in "Separate partitions for each quantity"

**Claim in the document.** Within a group, fit the mean on cells A and the dispersion on cells B. To first order the covariance of the two errors is a sum over the shared cells of Cov[Y_i, s_i]. That covariance is zero because Σ_y y ∂Pr(y)/∂φ = ∂M_i/∂φ = 0. The conclusion is that overlapping or identical cell sets do not correlate the mean and dispersion errors.

**Where it fails.** The identity Cov[Y_i, s_i] = ∂M_i/∂φ holds only when Pr(y) is the true distribution of the count. Here s_i is the slope of the NB log-likelihood, and Y_i follows the NB only when the expression factor is gamma. The document's own model gives a non-gamma factor to every hybrid allele: the library split error times a (Library split correction), and the shared and private parts of Appendix D. The Notes for revision raise the same point for the fits ("ML fit of non-gamma expression factors"). For any other factor the covariance is not zero. For the moment estimator the first-order term is exact and has a closed form. With equal offsets, φ̂ = (S² − Ȳ)/Ȳ² linearizes to δφ ≈ (δS² − δȲ)/μ² − 2(σ² − μ)δȲ/μ³. For a Poisson mixture with factor a (mean 1, variance φ), the third central moment of the count is κ₃ = μ + 3φμ² + μ³E[(a − 1)³]. Then

Cov[μ̂_A, φ̂_B] = |A ∩ B| / (N_A N_B) · [κ₃ − σ² − 2φμσ²] / μ² = |A ∩ B| / (N_A N_B) · μ (E[(a − 1)³] − 2φ²),

because σ² + 2φμσ² = μ + 3φμ² + 2φ²μ³ is the third central moment of the NB. The covariance is zero for disjoint sets, as the document says. For overlapping sets it is zero only when the factor has the gamma's third central moment 2φ². The correlation it implies does not shrink with N, because the covariance and the product of the SDs are both of order |A ∩ B|/(N_A N_B).

**Numerical confirmation** (check A4_theory in `checks_sim.R`; 16 cells of family × μ {1, 5} × φ {0.3, 1}, N = 2000, equal offsets, 4000 replicates per cell). The formula matches the simulated covariance to within about 2 MC SE in every cell. The table shows μ = 5, φ = 1:

| Factor | E[(a − 1)³] (gamma: 2) | Cov(μ̂, φ̂_mom), formula | simulated (MC SE) | cor, moment | cor, Cox–Reid |
|---|---|---|---|---|---|
| gamma | 1.98 | −4.0e-5 | 1.1e-4 (1.0e-4) | 0.017 | 0.015 |
| lognormal | 3.91 | 4.8e-3 | 5.1e-3 (2.8e-4) | 0.327 | 0.377 |
| bimodal | 0.94 | −2.7e-3 | −2.7e-3 (0.9e-4) | −0.541 | −0.362 |
| product of shared and private gamma (Var d = φ/4) | 2.63 | 1.6e-3 | 1.5e-3 (1.4e-4) | 0.177 | 0.172 |

The correlation grows with μ and φ: at μ = 1, φ = 0.3 every family lies within ±0.05. The product factor is the one the generator (`sim_hybrid_dataset()`) uses. This explains the A4 simulation numbers (up to 0.13 within a group and 0.23 for the cis contrast on the same cells). The cross-allele term C7 stays near zero: cor(μ̂_Hc, φ̂_He) was 0.008 and 0.007 at shared variances of 0.25 and 0.75. The Cox–Reid estimator follows the same sign and size as the moment formula, but has no closed form here.

**What this affects.**
- **Bootstrap SEs and intervals:** not affected. They resample the observed cells, so they carry the data's covariance, including the shared cells of the mean, noise and kinetic partitions.
- **The sign tests:** not affected. They read the bootstrap replicates of each contrast, which carry the covariance of burst size (Δμ + Δφ) and κ (−Δμ − 2Δφ) from the same resampled cells.
- **The document's statement** on uncorrelated errors is not supported for non-gamma factors (mismatch 5). The data arms A4 and C7 (`checks_data.R`) measure the correlation in the data.

## Handoff section 9 (Nov 3 corrections): status

H1, H2, H5 and the K2 addendum concerned the share correction, the calibration array and the LRT classes, all retired.

| ID | Status |
|---|---|
| H3 | Done: route A, geometric mean of the corrected allele dispersions on the log₂ scale and arithmetic mean on the raw scale; Λ and Λ_raw are reported only (`APPENDIX.D`). |
| H4 | Done: contrasts are named mid and par. |
| H6 | Not done. The Oct 23 scripts are not in the repository. Checks A4_theory, A10, F2 and F3 cover the same ground with new code. |
| H7 | Done in code: the structural coupling of the mean with kinetic balance and burst size, `STRUCT.COUPLING` in Section 3.7. It needs the data. |
| H8 | Not done. It needs a modeling choice (the dropout model) and the data. `DROPOUT.AIC` (Section 2.7) compares the NB with a zero-inflated NB. |
| H9 | Not done. It needs a modeling choice (clusters from Section 7.3, a shared φ across clusters) and the data. |
| H10 | Done: `PHI.MU.COR` in Section 2.6. |
| K9 | Done. The burst size and κ bootstrap draws are sums of the mean and dispersion draws on the same resampled cells, so their SEs, intervals and sign tests carry the covariance. |
| A4, A10 | Code: A4_theory and A10 (overlaps 0, 0.5, 1; equal and observed offsets; moment, Appendix C, unadjusted ML, Cox–Reid). |
| A5 | Code: A5 in `checks_data.R` gives each gene's realized ratio against its group's cap. Replacing the CV of 0.53 in the text waits for the numbers. |
| A9, A11 | Code: A9 is the Cox–Reid revisit with the untruncated moment estimator; A11 the factor third-moment data check. |
| B4 addendum | Code: 20,000 cells with equal offsets, and the observed hybrid depths. |
| F2, F3 | Redone with new code (F2 replicated). |
| F5 | Code: F5_routes adds the bootstrap SD ratio of the two routes with Cox–Reid fits, next to `ROUTE.CHECK`'s Spearman correlation. |

## Numbers from the section 9 simulation checks (local, stand-in depths)

- **A9, Cox–Reid revisit** (96 cells; N 800 to 3200; mean count 0.05 to 0.5; φ 0.05 to 0.5; equal and observed offsets; 500 genes per cell). The untruncated Appendix C estimator is unbiased where the truncated estimators are not: \|bias\| > 2 MC SE in 7% of cells, against 61 to 64% for Cox–Reid, the unadjusted ML and the truncated moment estimator. At N 800, equal offsets and mean count 0.05, the Cox–Reid bias is 0.34 to 0.46, the unadjusted ML 0.31 to 0.42, and the untruncated moment −0.02 to 0.10 (MC SE about 0.05). P(φ̂ = 0) is 0.36 to 0.54 there. Truncation at zero explains the sparse-cell bias, and the Cox–Reid term adds slightly to it.
- **A10, covariance on shared cells** (N = 400 per set, mean 2, φ 0.5, 20,000 replicates):
  - **Moment estimator, equal offsets:** it matches the formula. N·Cov is 0.709 (MC SE 0.034) against 0.745 for lognormal at overlap 1, and 0.331 against 0.370 at overlap 0.5. For bimodal it is −0.443 against −0.430 at overlap 1 and −0.235 against −0.215 at overlap 0.5. It is within 1 MC SE of zero for gamma and for no overlap. At half overlap the covariance and the correlation are about half those at full overlap.
  - **Unadjusted ML and Cox–Reid, equal offsets:** about 55% of the moment covariance for lognormal (0.41 at overlap 1) and 78% for bimodal (−0.34).
  - **Observed offset spread:** the ML and Cox–Reid covariances stay near zero for gamma and become 0.64 (lognormal) and −0.38 (bimodal) at overlap 1. The Appendix C estimator gives −0.47 (cor −0.11) for gamma at overlap 1, and −0.27 at overlap 0.5. With unequal offsets its error is correlated with the mean even for NB counts, a case the formula does not cover.
- **B4 addendum** (relative bias, mean count and φ of (1, 0.3), (1, 1), (5, 0.3), (5, 1)). At 20,000 cells with equal offsets, Cox–Reid gives −3.7%, −16.7%, −8.9% and −27.7% for lognormal factors and +3.6%, +19.6%, +4.1% and +40.3% for bimodal. This reproduces the Nov 3 values (−4.5, −16.1, −8.9, −28.1; +3.1, +19.8, +4.2, +40.3) within about 1 point. Appendix C stays within 1.3%, and gamma within 0.3% for both. At the observed hybrid depths: Cox–Reid −2.7% to −27.9% (lognormal) and +3.6% to +38.3% (bimodal); Appendix C within 1.4%.

## Estimator comparison and leak test (`analysis/checks/estimator_leak.R`)

This runs from the Section 1 checkpoint alone and recomputes the Section 2 offsets and split corrections.
- **L1** reports log₂(φ̂ Cox–Reid / φ̂ moment) per group in bins of the mean count per cell and of φ̂.
- **L2** regresses [Δlog₂φ̂ (Cox–Reid) − Δlog₂φ̂ (moment)] on Δlog₂μ̂ across genes, for cis and for trans. Each estimator's own slope is reported beside it.
- **Two arms.** In "same", the mean and the dispersions come from all cells. In "disjoint", each group's cells are split at random into halves: the mean comes from one half and both dispersions from the other. Mean and dispersion errors on shared cells covary unless the counts are NB (A10), so only a slope in the disjoint arm reads as leakage.

**Synthetic test.** 1500 genes; 1000 cells per parent, 2000 hybrid; random cis and trans mean effects; one φ per gene in every group.

| Factor | Arm | cis slope (95% gene bootstrap) | trans slope (95% gene bootstrap) |
|---|---|---|---|
| gamma | same | −0.005 (−0.011 to 0.0004) | −0.001 (−0.013 to 0.010) |
| gamma | disjoint | −0.006 (−0.014 to 0.003) | −0.011 (−0.025 to 0.002) |
| lognormal | same | −0.041 (−0.049 to −0.033) | −0.028 (−0.041 to −0.014) |
| lognormal | disjoint | −0.044 (−0.055 to −0.033) | −0.032 (−0.048 to −0.016) |

For gamma factors, L1's median log₂ ratio is within ±0.03 in every bin with mean count ≥ 0.1. For lognormal factors it falls with the mean count and φ, reaching −0.51 at mean count ≥ 10 and φ 0.5 to 1. This is the B4 bias, appearing here as a dependence on the mean.

Each estimator's own slope is not zero even for gamma factors (cis −0.03 to −0.06). Both estimators move together with the mean contrast, through the truncation at zero and the sparse-cell bias of A9. The difference cancels that common part, which is why the test reads the difference.

**Diagnostics L3 to L6** (added Nov 4).
- **L3:** the top 0.5% of cells by scaled count are left out of every fit.
- **L4:** each group's factor third moment is tested against the gamma.
- **L5:** the leak test on raw Δφ.
- **L6:** a variance term linear in the mean, Var = (1 + a)M + φM², estimated per gene from the spread of the offsets. An NB gene has a = 0, and a > 0 makes the NB φ̂ ≈ φ + a/M fall with the mean.

**Synthetic test of L6** (200 genes per cell, N 1000). For NB counts, a ≈ 0 (median −0.03 to 0.01) with 0.5 to 1.5% of genes beyond +2 SE. When half the molecules are counted twice (true a = 0.67), the estimate is 0.60 to 0.67.

**Full-script synthetic comparison** (counts duplicated in the parents only, gamma factors, φ independent of μ):
- **L6:** a = 0.70 in Pc and Pe, and 0.0 in the hybrid alleles.
- **Coupling:** the own trans slopes of Δlog₂φ̂ on Δlog₂μ̂ became −0.46 (Cox–Reid) and −0.39 (moment), with no change in any expression factor. The baseline gave about −0.01.
- **Estimator gap:** duplication made Cox–Reid larger than the moment estimate in the parents (L1 +0.04 to +0.34) and gave a negative trans leak slope (−0.064). The data have the opposite sign on both.

**Diagnostics L7 and L8** (added Nov 4). They were tested on synthetic data in two settings, the NB baseline and a set with both artefacts planted:
- **L7, the cells that carry the extreme counts.** For each cell, it counts the genes for which the cell is among the top 0.5%, ranked by the upper-tail probability of its count under the gene's NB fit. The tally is read against the same tally on NB data simulated from the fits. Flagged cells are described, removed, and L1, L2 and L6 are refitted.
  - On baseline NB data it flags 0 cells in every group.
  - With 0.5% of cells per group carrying four-fold expression on half the genes, it flags 5 (Pc), 11 (Pe) and 10 (hybrid) against 5, 5 and 10 planted.
  - Ranking by scaled count y/O instead missed the planted cells, because low-depth cells dominate that ranking under the NB itself (Spearman with library −0.8). L3 still trims by y/O, so read L3 against its NB baseline.
- **L8, depth scaling.** It fits the slope β of log E[y] on log O per gene; the library-size offset assumes β = 1. L6 and the own Δφ/Δμ slopes are then refitted with O^β.
  - **Detection:** with planted β ~ N(1, 0.15), 43 to 51% of genes are off 1 by 2 SE, against 6 to 14% on baseline data. Fitting with O^β removes the linear term (a > 2 SE in 0.1 to 0.2% of genes).
  - **Signature:** depth mis-scaling gives L6 a two-sided linear term (12% of genes above +2 SE, 15 to 20% below −2 SE). That separates it from a one-sided positive a.

## Real-data results of L7 and L8 (Section 1 console run, Nov 5)

- **L7, cells far above the NB tally:** 90 of 834 Pc, 91 of 1240 Pe and 252 of 2804 hybrid cells (union of the alleles, 162 Hc and 221 He).
  - In Pc the top 1% of cells hold 0.179 of the trims, against 0.017 under the NB.
  - These cells have below-median libraries (median library quantile 0.22 to 0.34) and fewer detected genes (0.37 to 0.49). The tally falls with library size (Spearman −0.17 to −0.45), while under the NB it rises (+0.27 to +0.56).
  - Their share of the library in the 50 most expressed genes is slightly lower than in other cells (0.26 to 0.33 against 0.30 to 0.34).
- **After removing them:**
  - The parental Cox–Reid/moment gap at φ̂ > 1 shrinks from −0.91 to −0.28 (Pc) and from −0.96 to −0.40 (Pe), and the hybrid gap is near 0.
  - The cis leak slope becomes 0.005 (−0.005 to 0.016), and the trans leak slope falls from 0.119 to 0.040 (0.023 to 0.058).
  - a falls from 0.27, 0.24 and 0.13 to 0.15, 0.16 and 0.06, but stays above 2 SE in 19 to 36% of genes.
  - The own slopes stay at about −0.50 (cis) and −0.52 (trans).
- **L8, depth scaling:**
  - β has median 0.98 (Pc) and 0.97 to 0.98 in the other groups.
  - It falls below 1 by 2 SE in 24 to 30% of genes and lies above 1 in 9 to 17%. In the hybrid alleles 58% of genes with mean count ≥ 10 lie above 1.
  - With O^β, a is 0.20, 0.18 and 0.10, the trends are −0.13 to −0.45, and the own slopes are −0.51 (cis) and −0.60 (trans).

## Real-data results of the artefact tests T0 to T12 (local reduced run, Nov 6)

`analysis/checks/artefact_tests.R` with `ART.LOCAL = TRUE` (300 genes, 50 NB replicates per gene). Results marked "reduced" rest on that subset; T6, T7b, T9 and T10 use every gene. T5 is blocked (no empty-droplet barcodes in the inputs).

- **Outlier cells (H1, H6).**
  - T1: the number of cells with burden z > 3 matches the NB (Pc 16 against 15.5, Pe 17 against 22.3, Hc 70 against 66.2, He 69 against 67.6). Excess burden rises with library (Spearman 0.42 to 0.49) and with the doublet scores (0.27 to 0.46). L7 (NB tail probabilities, every gene) found the opposite sign with library; the two statistics differ and the full array should settle it.
  - T0: trimmed φ falls below the gene's NB 5th percentile in 0.33 (Pc) and 0.17 (Pe) of 30 genes, against 0.03 to 0.07 in the hybrid alleles (nominal 0.05).
  - T2 removes 3 Pc, 2 Pe and 4 hybrid cells. The trans leak slope falls from 0.114 to 0.038 (same cells) and from 0.122 to 0.052 (disjoint); cis stays at 0.002 to 0.010. The parental Cox–Reid/moment gap at φ̂ ≥ 1 falls from −1.04 to −0.54 (Pc) and from −1.18 to −0.96 (Pe). Own slopes change little (−0.46 to −0.59).
    - The local T2 rule is not calibrated: with 50 replicates the 0.99 quantile of the maximum z is the largest null z, 6.93, which is the z of a cell trimmed once when the null trims it in 1 of 50 replicates. The removed cells have burdens of 2 to 6 of 300 genes, against null means of 0.04 to 0.28. They are mid-library cells (library quantile 0.15 to 0.82), with mitochondrial shares of 0.1 to 0.6%. The full array (200 replicates, every gene) is needed for a calibrated rule; T2 now marks a run with fewer than 1 / T2.FWER replicates as not calibrated.
    - 11 of the 13 removed group-cells are L7 outliers (all 5 parental cells, 3 of the 4 hybrid cells). Doublet-score quantiles within the group are 0.19 to 0.83 (no doublet signature). Leaving out one parental cell at a time moves the same-cells trans leak from 0.114 to 0.099 to 0.105 (Pc) and 0.114 (Pe); the three Pc effects sum to about 0.038, half of the joint drop to 0.038. Removing the 5 parental cells together gives 0.038 (0.007 to 0.069), the whole T2 drop; removing the 4 hybrid cells, together or one at a time, leaves 0.114. The joint parental effect is twice the sum of the single-cell effects. The moment own slope moves most (−0.629 to −0.502; Cox–Reid −0.515 to −0.464), so the trans leak is mainly the moment estimator's response to these cells. The 20 genes whose trans leak term changes most with their removal (change +2.9 to +5.1) are high in at least two of the three Pc cells (18 of them in all three), mostly at 5 to 300 times the NB expected count (for example YAL054C 21, 119 and 448 against 4.0, 1.1 and 1.5). One shared expression program across the three cells explains why removing any one of them moves the leak little. The two Pe cells are high in a subset (YOR348C, YKR076W, YKL065W-A, YPL171C).
    - Graded program test. The program score (a cell's counts over the 20 genes divided by its NB expectation) exceeds 5 in 6 Pc, 12 Pe, 14 Hc and 11 He cells, against 0, 0.005, 0.22 and 0.04 under NB data simulated at the all-cells fits; the 99th percentile is 2.9 to 4.6 against 2.1 to 2.9. With every cell above 5 removed, the 20 genes' Pearson residuals still co-vary beyond 500 random 20-gene sets from the same mean-count bins: mean pairwise Spearman 0.050 against 0.033 (Pc, p = 0.046), 0.165 against 0.078 (Pe), 0.477 against 0.381 (Hc) and 0.471 against 0.373 (He), p = 0.002 for the last three. The random baseline is high in the hybrid alleles because zero counts rank by depth; only the excess over it is read. 4 hybrid cells exceed 5 on both alleles, against 0.06 expected from independent alleles; the allele scores correlate at Spearman 0.21, against 0.125 for 500 mean-matched random sets (95th percentile 0.212, p = 0.056), so the correlation is mostly the shared baseline; the overlap of 4 cells has no random-set baseline yet. Pe, Hc and He took no part in choosing the genes. The co-expression extends beyond the extreme cells, at a milder level, in every group. The 20 genes (org.Sc.sgd.db) are ACS1, CIT2, FAA2, YAT2, MDH2, FOX2, PUT4, ICL2, ATO3, DPC7, ECI1, GDH3, ICL1, YHR033W, CRF1, GUT2, GUT1, ECM4, OYE3 and ATG39: glyoxylate cycle, acetyl-CoA synthesis, fatty-acid beta-oxidation, carnitine shuttle and glycerol use, the genes of non-fermentative carbon metabolism that glucose represses.
  - T11: in parental genes with mean count ≥ 3 the top 5 cells carry more of φ than under the NB (Pc 0.154 against 0.100 at mean 3 to 10, 0.091 against 0.057 at ≥ 10; Pe 0.160 against 0.107 at 3 to 10). Hybrid bins with a null do not exceed it.
- **Depth dependence (H2, H3).**
  - T3: φ in the lowest depth tercile exceeds φ on all cells by log2 0.82 (Pc), 1.28 (Pe), 0.43 (Hc) and 0.45 (He); the highest tercile lies below by 0.27 to 0.55. The NB null gives −0.08 to 0.01.
  - T4: β median 0.97 to 0.98 and ρ = λ/μ median 0.024 (Pc), 0.027 (Pe), 0.008 to 0.009 (hybrids); LR > 3.84 in 21 to 40% of genes against 0 to 8% under the NB. Neither model changes φ by more than 0.023 in log2, so non-proportional mean scaling does not absorb the depth gradient of T3.
  - T6: scran size factors (Spearman 0.96 to 0.99 with library) lower φ by log2 0.23 (parents) and 0.08 (hybrids), lower the median a by 41 to 56% and flatten the parental trend of log2 φ on log2 μ (Pc −0.23 to −0.11, Pe −0.38 to −0.24). Dropping the 50 most expressed genes from the library changes φ by −0.03 to −0.08.
  - T7a: binomial thinning to p = 0.5 leaves an NB φ unchanged (null within ±0.05 except one bin). The data raise φ at mean count < 1 (+0.003 to +0.25) and lower it at ≥ 3 (−0.03 to −0.18).
- **Coordinated cells (H4).** T10: the cells trimmed in nucleosome genes overlap far beyond mean-matched random gene sets in every group (Jaccard 0.23 against 0.027 in Pc, 0.17 against 0.018 in Pe, 0.04 against 0.007 in the hybrid alleles; p = 0.001). Ribosomal and ribosome-biogenesis sets overlap beyond random in the hybrid alleles (p = 0.001), as do heat-response genes (p 0.002 and 0.010) and the ribosomal set in Pe (p = 0.001). The cell-cycle axis was not found in the Section 7 checkpoint.
- **Coupling (H5).**
  - T7b: thinning the parents to the hybrid allele depth leaves the own slopes at −0.61 (cis) and −0.63 to −0.70 (trans).
  - T9: on genes with every lower likelihood bound above zero (`bound_pos`) and mean count ≥ 3 in every group the own slopes are −0.37 (cis) and −0.70 (trans). By mean tercile the cis slope stays at −0.47 to −0.68, the trans slope is −0.27 to −0.31 in the low tercile and −0.68 to −0.73 above it.
  - T8 and T12: the local scenario datasets keep 16 to 23 genes with every `bound_pos`, and their intervals span about −0.8 to +1. They cannot separate the scenarios; this needs `artefact_null.sub`.

## Status of the hypotheses (Nov 6)

Findings to explain: (F1) Cox–Reid below the moment estimate in the parents' high-φ̂ bins; (F2) a variance term linear in the mean (a > 0) that grows with the mean; (F3) a trans leak slope of 0.12 in the disjoint arm; (F4) the negative own slopes of Δlog₂φ̂ on Δlog₂μ̂ (−0.5 to −0.6); and, new in T3, (F5) a higher φ̂ in low-depth cells.

| Hypothesis | Tests | Status |
|---|---|---|
| E1. The NB shape carries mean differences into the dispersion | L2 (disjoint arm), L5 | cis: no (0.005, interval spans 0). trans: yes, 0.12 (disjoint), and 0.29 on raw Δφ (L5). Explained in part by H6. |
| E2. Correlated mean and dispersion errors on shared cells (A10) | L2 same against disjoint arm | Not the source: same and disjoint slopes agree (trans 0.114 and 0.122). |
| E3. A non-gamma expression factor biases Cox–Reid (B4) | L4 (A11) | Third moment below the gamma in every group (mean z −0.12 Pc, −0.71 Pe, −0.43 Hc). That is the bimodal-like direction in simulation, not lognormal. Contributes to F1 at an unknown size. |
| H1. A few low-quality cells carry counts beyond the NB | L7, T0, T1, T2 | Partly. L7 finds 90 Pc, 91 Pe and 252 hybrid cells above the NB tally, with lower libraries. T1 finds no excess of cells with z > 3 on 300 genes. The flagged cells have low mitochondrial share and median doublet scores. Calibrated T0 to T2 need the array. |
| H2. An additive component outside the offset (ambient RNA) | T4 (ρ), T3, T5, T12 (S1, S5) | Not supported as a source of φ̂: ρ is 0.008 to 0.027 and changes log₂φ̂ by at most 0.016. T5 is blocked (no empty droplets). T12 needs the array. F5 fits this hypothesis but does not single it out. |
| H3. Counts scale non-proportionally with depth | L8, T4 (β), T6, T7a | Mean scaling: no; β is 0.97 to 0.98 and changes log₂φ̂ by at most 0.023. Offsets: open. scran lowers parental φ̂ by 0.23 log₂, a by 41 to 56%, and flattens the parental trend (Pc −0.23 to −0.11, Pe −0.38 to −0.24). T7a departs from NB thinning in both directions. |
| H4. The high-count cells are real expression states | T10, T1 cell state, graded program test | Supported: the program of the trans-leak genes co-varies beyond random gene sets in cells well below the extremes, in groups not used to choose the genes; the genes are those of non-fermentative carbon metabolism. Allele concordance in the hybrids is not beyond its baseline (p = 0.056). Supported for nucleosome genes in every group (Jaccard 6 to 9 times random), and ribosome, ribosome biogenesis and heat response in the hybrids. The cell-cycle covariate was not read from the Section 7 checkpoint. |
| H5. The negative Δφ/Δμ coupling is biology | T7b, T9, T8 | Not explained by any artefact tested. It survives depth matching (trans −0.63 to −0.70) and is strongest in genes with every lower bound above zero and mean ≥ 3 (trans −0.70). T8 cannot yet compare it with artefact scenarios (16 to 23 genes locally). |
| H6. Outlier cells cause the estimator differences | L3, L7, T2, T11, leave-one-out | Supported for the parents: removing the L7 cells cuts F1 by 58 to 69% and F3 to 0.040, and removing 5 parental cells together cuts F3 to 0.038 (no single one moves it by more than 0.015; the hybrid cells do not move it). The moment estimator responds more than Cox–Reid. |

## Cell states without clustering (Nov 7)

Clustering cells on expression and then measuring expression variance within the clusters removes variance by construction, most for the genes that define the clusters, and it costs cells. Two additions handle cell state without it.

- **Section 7 (`analysis/analysis.R`).** A fourth metabolic module, NonFerm (glyoxylate cycle GO:0006097 and fatty-acid beta-oxidation GO:0006635), joins glycolysis, OXPHOS and RiBi in the module scores, `MET.STATE`, the 7.7 covariate diagnostic and the 7.8 composition bound. 7.8 also compares each genome between its parent and its hybrid allele (`COMP.BOUND.TRANS`), the composition difference that enters the trans contrast; cis compares two alleles in the same cells and shares their state. Checkpoint 7 now also saves `MET.SCORE`, `CC.SHARED.GENOME` and `COMP.BOUND.TRANS`.
- **`analysis/checks/state_conditioned.R` (SC1 to SC3).** Every gene is fitted twice by the same Cox–Reid NB fit (`state_cr_glm()`), with a constant mean (φ₀) and with continuous state scores in the mean (φ_Z). The scores are log₂ module counts per cell over the offset for glycolysis, OXPHOS, RiBi, NonFerm and S phase (nucleosome GO:0000786), standardized within the group. The gene is left out of its own module, and in the hybrid cells the score sums both alleles, so the state is the cell's. No cells are removed. φ_Z is a sensitivity estimate beside the total, not a replacement.
  - Synthetic test (400 genes; one module of 30 genes loaded on a planted state, factor exp(0.6 s) in Pc): the module's genes fall by median log₂ −1.48, their coefficient is 0.54 (planted 0.6, attenuated by the noisy score), and every other gene and group moves by at most 0.02 in median.
  - Single-gene test: with intrinsic φ 0.2 and the state planted, φ₀ is 0.58 and φ_Z 0.22. With no state effect, the median log₂(φ_Z / φ₀) is 0.001. The intercept-only fit agrees with the pipeline fit to a median of 0.0002 in log₂.

## Partitions and draws (Nov 10)

The resolution gate, the likelihood bounds and the shifted bootstrap nulls added on Nov 10 were retired on Nov 20 (Retired checks). Two changes of that revision stand:

- **Burst size partition.** A fourth partition at `chi_bsize` (HYC.Z / HYT.Z; 21 datasets) fits the burst size mean and dispersion on the same cells. Its gamma is pooled over the pilot genes with no zero or failed replicate (`PILOT.RESOLVED`), as is kinetic balance's.
- **Draws.** `make_draws()` resamples the undivided hybrid cells once, and each copy keeps its partition memberships.

## Dispersion estimator choice: M1 and M2 on the observed depths (Nov 12)

`analysis/checks/estimator_mse.R`, real Section 1 depths. mu 0.45 to 39.4 (5% to 95% of the genes' rates), phi 0.017 to 0.75 (10% to 90% of the fitted phi). M1 used 500 datasets per cell and M2 used 300. Wins count cells whose MSE difference exceeds 2 SE.

- **M1, phi of one group.**
  - At phi <= 0.1 the two estimators tie.
  - With a gamma factor Cox-Reid has the lower MSE at phi >= 0.3 (25 of 30 cells at 0.75).
  - With lognormal or bimodal factors the moment estimator wins at phi 0.75 (22 and 26 of 30 cells). Cox-Reid's bias there is -22% to -26% (lognormal) or +15% to +19% (bimodal) and grows with mu; the moment estimator stays within 0.5%.
- **M2, log2 contrasts** (effect 1 log2; allele pairs sharing an extrinsic factor of 0.5 times the smaller allele phi; hybrid cells split 50:50).
  - Of 225 cells per contrast, Cox-Reid wins 43 total, 28 cis and 36 trans cells. The moment estimator wins 10 total, 1 cis and 0 trans cells.
  - The median MSE ratio Cox-Reid / moment (mu > 1) is 1.0 at phi <= 0.04 and falls to 0.72 to 0.76 at phi 0.75.
  - A bias shared by the groups cancels: under the null design both estimators have the same bias (largest at low mu, from truncation).
  - With a true effect Cox-Reid shrinks the contrast under lognormal factors (phi 0.75, mu 14.6: cis -0.17, trans -0.26 log2 on a true 1) and inflates the total under bimodal factors (+0.10). Its lower variance keeps its MSE at or below the moment estimator's for cis and trans; the moment estimator wins only on the total contrast with an effect, a non-gamma factor and phi >= 0.3.
  - At the lowest mu (0.45) a contrast exists (every phi > 0) in 9% to 88% of datasets (trans at phi 0.017 to 0.75).

## Rare states, cell-state groups and the state-conditioned layer (Nov 13)

- **M3 (`estimator_mse.R`).** A rare state at the same frequency in every group (NB, 200 datasets per setting) leaves the baseline calibrated (type I 0.015 to 0.055 at p = 0). At frequencies of 0.1% to 0.3% with a 50-fold change, mean type I at the 5% level is 0.116 to 0.121 for total and 0.080 to 0.102 for trans, up to 0.155 and 0.13; cis averages at most 0.061 and reaches 0.09. When the parents' rare counts differ by 2 or more, type I reaches 0.43 (total) and 0.35 (trans). The effect fades at 1% with a 50-fold change.
- **ST1 (`analysis/checks/state_groups.R`, depth-aware z).** Cells: Pc 834, Pe 1240, hybrid 2791. At z > 2.5: stressed 33, 73 and 7 cells (4.0%, 5.9%, 0.25%); derepressed 12, 10 and 15; respiratory 0, 6 and 14. At z > 4: derepressed 3, 6 and 0. 95.8% (Pc), 93.8% (Pe) and 98.8% (hybrid) of cells are in the four fermentative unstressed states. Derepression and stress scores correlate 0.56. Pc PC1 (13.6% of variance, markers excluded) is the stress and derepression gradient (Spearman 0.83 with the stress score); PC1 of Pe and the hybrid follows detected genes (0.67). Cell-cycle phase explains up to R² 0.52 (Pe PC3) and 0.58 (hybrid PC2).
- **State-conditioned layer (analysis.R Section 2.5, `gene_cond.R`).** Implemented, not yet run on the data. `fit_dispersion(z = )` reduces to the unconditioned fit for a constant covariate and leaves the unconditioned path unchanged (identical outputs on a fixed simulated design); with a log-linear score effect it recovers phi (0.300 for a true 0.3, unconditioned 0.82) and beta (0.798 for 0.8). `analysis/state_cond_check.R` covers the fit, the gate, leave-gene-out scores, and a program in one parent only, which inflates total and trans by 2 to 3.4 log2 and returns conditioned intervals that contain zero. Methods draft: `docs/methods_appendix_E_state_conditioning.md`; Section 7 revision: `docs/section7_revision_note.md`.

## Midpoints on the scale of each contrast, and the midparent shift check MID1 (Nov 20)

- **Log2 mean midpoints are now geometric.** The mid and par mean contrasts compared arithmetic means (mu_H = (mu_Hc + mu_He) / 2 against mu_MP = (mu_Pc + mu_Pe) / 2), as the Methods write them. Every midpoint is now taken on the scale of its contrast: on the log2 scale log2 mu_H = (log2 mu_Hc + log2 mu_He) / 2 and log2 mu_MP = (log2 mu_Pc + log2 mu_Pe) / 2, as for the dispersion; on the raw scale (phi, alpha, beta, kappa) arithmetic means. `.contrast_value()` now uses the weighted sum of log2 values for every mode. **Mismatch with the document:** the Methods' mean formulas (Contrasts between groups) still give the arithmetic forms and need the geometric ones.
- **MID1** (`analysis/checks/mid_shift_check.R`, needs only the Section 2 checkpoint): the median midparent contrast d over calibrator genes (matched set, BH q >= 0.05 for both the trans and the total contrast of the quantity), for the log2 mean and the log2 dispersion, with a gene-bootstrap interval (2000 resamples of the calibrators) and a cell-bootstrap interval (200 replicates of the parental and undivided hybrid cells, the four groups refitted with the split correction on the resampled cells, median over a subsample of 200 calibrators), against the genome-wide median d, the median |d| of the significant genes, the IQR of d and its median SE, and by tercile of mean expression. A smoke test on a mock design with Pe 1.1 times Pc recovered the planted mean shift (expected -0.069, found -0.063). d is recomputed from the checkpoint's fits (`CONTRAST.FITS`) with geometric midpoints, so an older checkpoint gives the right d; its q-values and SEs are the checkpoint's own.
- **MID1 point estimates from checkpoint 1** (`analysis/checks/mid_shift_ckpt1.R`): the same d on all hybrid cells (no partition), with calibrators chosen by |total| and |trans| below tau (0.1, 0.25, 0.5 log2), since checkpoint 1 has no tests. The per-gene contrasts match `.mode_contrasts()` to 4e-16 on a mock design. With library-size offsets, a shift shared by every gene in the log2 mean is absorbed by the libraries (a mock with every hybrid rate 1.2 times the parents gave a median d of 0.02, not 0.26), so the mean calibrator median measures only what the libraries do not remove; the dispersion has no such normalization.
- **MID1 on the data (checkpoint 1).** Log2 mean: calibrator median d -0.033, 0.007, 0.053 at tau 0.1, 0.25, 0.5 (138, 673, 1882 genes) against a median |d| of 0.34; it falls from +0.14 to -0.10 across the expression terciles. Log2 dispersion: calibrator median d 1.68, 1.34, 1.40 (22, 132, 475 genes), the same as all genes (median 1.38, median |d| 1.41, d > 0 in 86% of 3958 genes); by decile of mean count about 1.65 in the lower half, falling to 0.41 in the top decile. Pure ploidy summation cannot explain it: parents are haploid and each hybrid allele is one copy, the midparent contrast never sums alleles, and summing independent copies would lower phi.
- **MID2** (`analysis/checks/mid_excess_ckpt1.R`): fits Var = (1 + a) M + phi M^2 per gene and group and recomputes d from phi_lin. Mock tests: a counting excess (hybrid counts 2 x Poisson(M/2), a = 1, true phi equal) gave a about 1 in Hc and He, about 0 in the parents, Cox-Reid d 1.15 falling from 3.7 to 0.33 with expression, and d from phi_lin 0.05; a true rise (hybrid phi 0.5 against 0.2, expected d 1.32) gave a about 0 everywhere and both d at 1.32. On the data: median a 0.26 (Pc), 0.24 (Pe), 0.14 (Hc, He), so no counting excess in the hybrid; the quadratic part phi_lin is negative in about half the genes of Pe, Hc and He, so the split is not identified at the hybrid's depth (median 0.58 counts per cell per allele against 5.3 in Pc and 2.6 in Pe), and its log2 d rests on 819 selected high-count genes.
- **MID3** (`analysis/checks/mid_thin_ckpt1.R`): thins each parent's UMIs to its allele's depth (p = median allele library / median parental library), refits and recomputes the dispersion d, with per-group shares of phi = 0 and the median log2 phi of the positive fits. Mock tests: equal true phi with alleles at 1/8 depth gave no shift at phi 0.2 (d about 0 full and thinned); at phi 0.03 the hybrid's positive-fit median log2 phi was 0.33 above the full parents' (-4.75 against -5.08) and the thinned parents matched it (-4.75), while the gene-level d stayed near 0. On the data (3 draws; thinning Pc 0.118, Pe 0.297): the median log2 d of the dispersion fell from 1.38 to 1.17 to 1.21 (on the genes defined both ways, 1.24 to 1.28 against 1.17 to 1.22); in the lowest two deciles of mean count from about 1.65 to 0.8 to 1.1; in the middle deciles it hardly moved; in the top decile it rose from 0.47 to 0.77 to 0.81. On the 2899 genes with every phi positive, median log2 phi: Hc -2.38, He -2.40; Pc -3.44 full, -3.16 thinned; Pe -3.98 full, -4.00 thinned. At matched depth the thinned parents have phi = 0 in 18 to 20% of genes and the hybrid alleles in 6 to 8%. Depth accounts for about 0.2 of the 1.38 log2 shift overall (about half at the lowest counts); about 1.2 log2 (2.3 times) remains, so the hybrid alleles are truly noisier than the parents at equal depth. The rise in the top decile after thinning is not explained by these checks. The zero-fit gap (18 to 20% against 6 to 8%) compares groups of different cell numbers (hybrid about 2,800, parents about 800 to 1,200), and more cells make a zero fit rarer.
- **MID4** (`analysis/checks/mid_subsample_ckpt1.R`): as MID3, with the hybrid cells also subsampled without replacement to each parent's cell count (Hc to the Pc count, He to the Pe count), so depth and cell number are both matched; reports the zero-fit shares, the median log2 phi of the positive fits and the median log2 ratio of allele to parent phi on the genes positive in both, subsampled and at all hybrid cells, and the d. Mock test at equal true phi 0.03 (hybrid 2,800 cells at 1/8 depth, parents 1,000 and 800 cells thinned): with all hybrid cells phi = 0 in 0.18 of genes against 0.22 to 0.32 in the parents, a gap from cell number alone; subsampled 0.23 to 0.28; log2 ratio on genes positive in both -0.04 to 0.06 subsampled; d 0.06. On the data (3 draws; Pc 834 cells, Pe 1,240, hybrid 2,791): with depth and cell number matched, phi = 0 in 0.19 to 0.20 of genes for thinned Pc against 0.10 to 0.11 for Hc at 834 cells, and 0.17 to 0.18 for thinned Pe against 0.10 for He at 1,240 cells (0.06 and 0.08 with all hybrid cells); the gap narrows but holds. Thinned Pe stays deeper than He (median count per cell 0.76 against 0.59), which favours fewer zero fits in Pe, so that pair's gap is conservative; Pc and Hc are matched (0.62 against 0.58). Median log2 ratio of allele to parent phi on genes positive in both: Hc/Pc 0.79 to 0.82, He/Pe 1.37 to 1.42 (subsampled; 0.73 to 0.78 and 1.35 to 1.38 with all cells). Median positive log2 phi: Hc -2.44 to -2.51, He -2.47 to -2.53, thinned Pc -3.31 to -3.33, thinned Pe -4.01 to -4.08. Log2 d 1.21 to 1.23 (2,782 to 2,815 genes), against 1.17 to 1.21 in MID3; raw d 0.072. Conclusion: at equal depth and cell number the hybrid alleles are noisier than their parents, by about 0.8 log2 for the Sc allele and 1.4 log2 for the Se allele, and the two alleles reach the same phi although the parents differ by about 0.7 log2. Discussion text: `docs/discussion_notes.md`.
- **MID5** (`analysis/checks/dom_shift_bins_ckpt1.R`; log₂ μ_H on the parental-median reference depth of that run): the dominance contrasts of log2 phi (mid, par_sc, par_se) against log2 mu_H with the medians of equal-count deciles, the medians of each decile's two halves (flag at more than 2 SE apart) and a loess fit, to decide whether one median per decile can carry an adjustment. Mock test (shift flat at 1.5, falling to 0.3 across the top decile): decile medians 1.46 to 1.62 in deciles 1 to 9 and 1.00 in decile 10, whose halves (1.24, 0.60) differ by 11.6 SE and are flagged; one chance flag in decile 2 (2.5 SE). On the data (about 396 genes per decile): the shift falls steadily across the whole range of log2 mu_H rather than staying flat with a tail. mid: decile medians 2.19, 1.95, 1.80, 1.76, 1.60, 1.52, 1.28, 0.95, 0.56, 0.12, with deciles 8 to 10 sloped within the bin (half differences -0.26, -0.30, -0.38 at 2.2 to 3.2 SE); loess 2.48, 1.91, 1.57, 1.20, 0.74, 0.49, 0.32, 0.19, 0.02 at log2 mu_H -1, 0, ..., 6, 8. par_sc: 2.05 falling to 0.06 (decile 9) and -0.29 (decile 10), loess crossing zero near log2 mu_H 4 and about -0.3 above 6. par_se: 2.17 falling to 0.71, loess 0.39 at log2 mu_H 8. Sloped deciles: mid 8, 9, 10; par_sc 8; par_se 1, 8, 10. The top decile spans log2 mu_H 4.5 to 10.4. Decile step against loess, per gene: median |difference| 0.08 to 0.13, 90th percentile 0.20 to 0.25, maximum 0.45 to 0.64 log2, against a within-decile MAD of d of 0.7 to 1.6 and a median SE of 0.05 to 0.10. Group medians of log2 phi by decile of log2 mu_H (2,899 genes positive in every fit; MID3 fits, thinning draw 1), lowest to highest decile: Hc -0.92 to -4.75, He -0.95 to -4.80; Pc -2.74 to -4.93 full, -2.04 to -5.31 thinned; Pe -3.37 to -5.58 full, -2.93 to -5.93 thinned. cis (Hc - He) between -0.12 and 0.16 in every decile. Against the thinned parents the Se allele's rise is 1.98, 1.72, 1.71, 1.62, 1.46, 1.28, 1.31, 1.44, 1.42, 1.13 and the Sc allele's 1.12, 1.41, 0.94, 0.95, 0.86, 0.61, 0.75, 0.31, 0.14, 0.56; Pc - Pe is 0.75 to 0.81 in the top three deciles.
- **Dominance dispersion adjustment (Section 2.3; superseded on Dec 15 by the robust line fitted once, below).** One curve of the shared rise, a robust loess (span 0.3) of the mid log2 dispersion contrast on log2 mu_H over calibrator genes (trans and total log2 dispersion q >= 0.05), subtracted from mid, par_sc and par_se and refitted in every bootstrap replicate: `adisp_<mode>_*` with sign-test p-values and one BH family per adjusted contrast, beside the unadjusted `disp_*`. One curve rather than three: with the two alleles at one level, par_sc - par_se is minus the total contrast, a parental difference that calibrators (Pc close to Pe) exclude and that the parental contrasts keep. Unit checks: the kept replicates reproduce the reported p-values; a planted rise is recovered within 0.25 and extended flat beyond the calibrators' range; subtracting the one curve leaves par_sc - par_se unchanged. Not in the Methods: the document has no adjustment of the dominance contrasts.

## P1 results: the sign test near zero (cluster run, Nov 20)

P1 (`analysis/checks/sign_boot_test.R`, array `sign_boot_grid.R`) asked how the bootstrap sign test behaves when both dispersions in a contrast are near zero, and what counting zero and failed replicates on the null side costs. Design: observed depths; N = 1000 or 2000 cells per group (hybrid split 50/50 by depth); mean count 0.2, 1 or 5 per parental cell; phi 0, 0.01, 0.03 or 0.1; B = 499 replicates; 500 datasets per null cell (24 cells x 24 statistics = 576 rows) and 200 per effect cell (ratio 1.5 or 2 on Pc, or on the Sc allele). For comparison only, P1 also computes a variant that drops undefined replicates and counts ties as one half; it is not part of the pipeline.

- **Type I error is controlled.** With the rules (ties and undefined replicates on the null side, a failed refit counted as zero), the largest rejection rate at 0.05 is 0.066 and at 0.01 is 0.020; no row is above 0.05 + 2 SE. Where phi is well estimated (mean 5, phi 0.1) the rates are near nominal: total 0.032 to 0.044, cis 0.044 to 0.062, trans 0.032 to 0.048. Near zero (phi = 0 or mean 0.2) the mean rate is 0.008: conservative, as the Methods expect for genes that are Poisson in every group. Without the rules (the comparison variant) type I error reaches 0.46, and 299 of the 576 null rows exceed 0.05 + 2 SE.
- **The power the rules give up was mostly not there.** In near-zero cells the comparison variant rejects at the same rate with or without an effect (cis log2 phi, mean 0.2, phi 0.1, N 1000: 0.46 under the null, 0.445 at a 2x effect), so its extra rejections are false positives. Where a near-zero cell has real signal, both versions gain the same over their own null (total log2 phi, same cell: 0.034 to 0.075 with the rules, 0.072 to 0.115 without). Where phi is well estimated, zero and failed replicates are rare and the two versions give the same power (mean 5, phi 0.1, ratio 2: cis 0.195 and 0.195, total 1.00 and 1.00).
- **Scales.** For total and cis, log2 and raw phi and alpha give identical rejection rates in every cell, as the Methods state. Raw phi and raw beta have ties (both groups at zero) but no undefined replicates; counting ties on the null side costs them 0.005 to 0.03 in power.
- **Coverage** of the 95% percentile intervals is about 0.88 to 0.97 at mean 1 or above, and 0.31 to 0.67 for log2 cis and trans at mean 0.2, where the log2 intervals carry little information.
- **Absolute cis and trans power in P1 reflects its fixed design**, not the pipeline: P1 splits the hybrid 50/50 with as many hybrid as parental cells. The pipeline chooses chi to equalize the cis and trans standard errors (chi = [(2 + gamma) - sqrt(gamma^2 + 4)] / (2 gamma), gamma = B N_H / A), which moves toward 0.5 when the parents add little variance beyond the hybrid.
- **Limitation.** P1 tests a log2 contrast even when the observed log2 value is undefined, reading the sign from the raw contrast. The pipeline gives no log2 p-value when an observed phi is zero. P1's log2 rates are therefore over all datasets, not only those the pipeline tests (the share with a defined log2 estimate is the `log2_estimate` column, 3% to 100% by cell). No rerun is planned.

## Bootstrap sign test replaces every null (Nov 20)

The Statistical Methods document (claude.ai artifact 76UUgMeP9KaXjjcBGwMQa7, Methods tab: Tests of contrasts, Multiple testing) is now the specification. Every per-gene contrast is tested by one bootstrap sign test, `sign_boot_p()` in `R/functions.R`, computed in `boot_contrasts_one()` on the reported bootstrap replicates (`gene_boot.R`).

- **Removed.** The permutation nulls, the simulated midparent null, the shifted bootstrap nulls and their projections, the resolution gate with its zero-share columns, and the likelihood-bound comparison. `dispersion_bound_stats()` and `BOUND.CRIT` remain in `R/functions_artefacts.R` for the artefact tests' `bound_pos` only.
- **Changed checks.** C4, M3 (`mse_rare_cell()`) and M4 (`rare_cond_cell()`) use the sign test, with a failed refit counted as zero and no test where an observed fit is zero; D9 reads the floor 2 / (B + 1) at each gene's final bootstrap stage; A11 and G1 select genes with an informative mean and phi > 0. Their earlier numbers are superseded.
- **Pilot.** `PILOT.RESOLVED` keeps the genes with no zero or failed pilot replicate in any of the four datasets (Methods: Estimating partition fractions), and the dispersion partition now pools gamma over them too, as the Methods say for the dispersion, burst size and kinetic balance.
- **Matched set.** The Methods define no matched set. `in_matched_set` is now an informative mean and phi > 0 in every contrast dataset (every contrast defined); it was "resolved in every dataset".

## Library split correction replaces the share correction (Nov 20)
The transcriptome share correction and the abundance factors are gone: each hybrid allele is offset by its own library and
each allele dispersion carries the per-cell split bias (Methods: Library split correction). B2 (simulation arm) and B5 are retired. B3 is now the closed loop of the split correction and F2 the large-N limits of ploidy_components() under
binomial splits. Every other check uses the allele offsets and the per-cell eta, subset with its cells. No numbers below were recomputed with the new correction.

## Two-test classification with equivalence splits (Dec 16)

Replaces the classification by direction (Nov 24) and the k-interval classes of genes, both removed. Decisions taken with the user: the two-test scheme with equivalence tests that split its classes; a fixed margin per quantity (phi, alpha and beta log2(1.15), kappa twice that); the mean margin scaled by the ratio of median SEs so mean and noise are tested alike; BH within each branch; k and the share of cis as descriptors; the shift centres the hybrid contrasts and is reported.

- **Schemes.** Regulation (cis, trans), inheritance (H - Pe, H - Pc, after the shift) and trans inheritance (He - Pe, Hc - Pc, after the shift). Neither differs: No difference: conserved when both are equivalent, No difference otherwise. One differs: its group with the sub-label "only" (Cis: only) when the other is equivalent, the bare group otherwise. Both with one sign: split by X - Y (cis - trans, the total, the trans contrast). Both opposite: split by X + Y (the total, Delta_dom). An equivalent split wins over a different one.
- **New bootstrap columns.** `<q>_cmt_*` (cis minus trans, sign from the product form over its six groups) and `_pe` (equivalence p-value, `equiv_boot_p()`) for total, cis, trans, cmt and the shifted hybrid contrasts of mean, disp, bsize and kbal. Staging continues a family while a call-deciding test is unsettled (see open point 1).
- **Margins.** `CLASS.MARGIN` comes from the pilot (Section 2.1) before any bootstrap job. The mean margin is delta_phi times median SE(parental log2 mu) / median SE(parental log2 phi), the dispersion median over `PILOT.RESOLVED`. This reading of "use the median so that mean and noise are tested analogously" is an interpretation to confirm.

Checks (local, synthetic designs): `analysis/contrast_functions_check.R` passes, with new checks of `equiv_boot_p()` (bounds, infinite and undefined replicates), cmt = cis - trans in estimate and replicates, the product-form sign of cmt against finite values, which contrasts get `_pe` with and without the shift, the staging rule on `_pe`, every branch and split of all three schemes, BH within a branch, and `two_test_class()` columns and k. `analysis/boot_stage_check.R` and `analysis/state_cond_check.R` pass. No numbers on the data: every gene_boot stage must rerun.

Open points:

1. **Staging (revised Dec 16).** The n0 thresholds would have sent every clearly equivalent and clearly significant gene to 100,000 replicates. Staging now continues a gene only while a call-deciding test is unsettled: the 0.999 Clopper-Pearson bound on its p-value meets the band where its BH cutoff lies (`stage_unsettled()`). Checked on synthetic families in `boot_stage_check.R` (100 sign tests: 50 genes at n0 = 0 settled at B = 1,000; one such gene unsettled at 1,000 and settled at 100,000; an equivalence test near its cutoff unsettled) and `contrast_functions_check.R` (a 60-gene table: only a gene whose cis equivalence test in the neither branch sits near its cutoff continues, in the dispersion family alone). Cutoffs are recomputed from the p-values in hand after each stage, so the rule is approximate where many tests sit near a cutoff; genes still unsettled after stage 4 are counted (`BOOT.STAGE.COUNTS$unsettled_after_last`). Stage counts on the data are unknown until stage 2 has run.
2. **Co-expression pairs** take the same two-test classes (`coexpr_two_test_class()`, Section 4), with equivalence tests against `COEXPR.MARGIN`.
3. **Figures** use the full classes (Dec 16, second change): `REG.VEC`, `DOM.VEC` and `TDOM.VEC` hold every split, ordered so an unresolved class sits beside its resolved class and its mirror, coloured as tints of the resolved class (`R/setup.R`). Tables: `gene_classes.csv`, `class_counts.csv`; all schemes and quantities in `figures/extended/S_class_counts.pdf`.
4. **Methods text** (Statistical Methods doc, Dec 16): suggestions laid for the Classification section (two-test scheme, equivalence test, margins, class table, BH within branches, descriptors), the robust-line shift, the bootstrap keeping each cell's partition, the tested contrasts of Multiple testing, the removal of the inheritance partition, and the co-expression pair inference (5,000 replicates). The staging paragraph still says the stopping rule for the equivalence tests is to be set: the bootstrap levels are being reconsidered.

## The shared shift is a robust line on calibrators (MID6, Dec 15)

MID6 (`analysis/checks/dom_shift_fit_ckpt1.R`) fitted candidate curves for the shift to the genes themselves, from the Section 1 checkpoint (3,958 genes with phi > 0 in every group), with decile residuals and split-half cross-validation (20 splits).

- **All genes.** Every least-squares curve left a pattern in the decile median residuals (positive near log2 mu_H 0.5 to 2; 3 to 5 deciles beyond 2 SE). The robust loess at spans 0.3 and 0.75 left none (largest 0.09). The pattern is the gap between the mean and the median of a skewed cloud.
- **Calibrators by point estimates** (|total| and |trans| below tau). At tau 0.25 (135 genes) the decile SEs were too wide to tell curves apart, a REML spline chose 2 degrees of freedom, and the span-0.3 loess overfitted (held-out excess 0.18 to 0.21). At tau 0.5 (472 genes) the spline again chose 2 degrees of freedom, the robust quadratic's curvature was 0.0009, the line had the lowest held-out error of the least-squares fits (0.522) and the robust quadratic of the robust ones (0.505), and every loess did worse held out.
- **All genes against calibrators** (robust quadratics, tau 0.5): 2.45 against 2.06 at log2 mu_H -1, 0.59 against 0.91 at 4, -0.04 against -0.18 at 9. The gap exceeds the 0.20 margin at low and middle expression and did not close with 3.5 times more calibrators, so divergent genes carry expression-dependent dominance in noise beyond the shared shift.

Decision: the shift log2 Xi is a straight line fitted by bisquare robust regression on the calibrators (`dom_shift_curve()`; it was a robust loess, span 0.3). On the tau-0.5 calibrators the robust fit was 1.83 - 0.23 log2 mu_H (intercept on the parental-median reference depth of that run; the slope does not depend on D). The pipeline chooses calibrators by non-significant stage-1 tests, so its line will differ somewhat. The Methods text ("loess with a span of 0.3") needs updating to the line.

## Dispersion boundary, zero-tolerant signs and the staged bootstrap (Nov 23)

Implements the handoff "Claude Code handoff: dispersion centering and zero-tolerant inference" (claude.ai artifact JtBYPQhKdrRZorZXQeeAKo) against the Statistical Methods document (artifact 76UUgMeP9KaXjjcBGwMQa7, Methods tab revision 8110; `docs/methods.md` is the earlier snapshot, revision 5638).

- **Boundary and failures (Task 1).** `fit_dispersion()` keeps the zero rule and adds the interior check: when the adjusted slope at zero is not positive, the adjusted likelihood is also maximized over log phi, and phi = 0 is kept only when no interior value exceeds `.cr_loglik(0)` by more than `CR.INTERIOR.TOL` (relative). A search with no finite maximum is restarted by bounded quasi-Newton steps from `CR.RESTART.LOGPHI` (log phi -6, -2, 1) and the Appendix C moment estimate, and is failed only when every restart fails. Each bootstrap output counts fitted, boundary and failed refits per dataset (`fs_*`), and Section 2.3 writes `FIT.STATUS.COUNTS` (observed and bootstrap).
- **Shared shift (Task 2; the curve was replaced by the robust line on Dec 15).** One stored log2 Xi per gene, end values held beyond the calibrator range, decile medians; the calibrator rule requires a finite observed log2 Delta_dom.
- **Centering (Task 3).** Already as specified: the log2 amounts (0 for total, cis, trans; log2 Xi, -log2 Xi, log2 Xi, -2 log2 Xi for phi, alpha, beta, kappa in Delta_dom, Delta_H,P and Delta_inh) and the raw per-quantity factors in every raw contrast that uses the hybrid, cis and trans included, applied when the contrast is formed.
- **Signs (Task 4).** The sign test now reads each replicate's side of zero from products of the fitted values (`.prod_sign()`, `.all_signs()`); intervals still use the log2 and raw replicate values. This is the same decision as the previous rule (+-Inf by the sign of the weight, NaN when both signs meet) for every replicate, so no p-value changes from this alone (checked on 20,000 random designs with zero groups, 1.28 million replicate-contrasts, no difference); the change makes the rule explicit.
- **Staged bootstrap (spec, Bootstrap tests of significance).** 1,000, then 10,000 and 100,000 fresh replicates, the mean and dispersion families separately (`gene_boot.R` stages 3 and 4, `gene_boot_stage.sub`); draws come from draw plans seeded per replicate inside the job. The n0 thresholds of this revision were replaced on Dec 16 by the settled-test rule (`stage_unsettled()`).

Checks (local, R 4.3.3): `analysis/boot_stage_check.R` passes (120 simulated Poisson and NB genes against a 3,000-point grid maximum of the adjusted likelihood, plus a forced restart; product-form against centered log2 signs on 200 random positive designs, all modes, shifted and unshifted, and the zero cases; the identities to 1e-12; Xi fixed in every replicate; raw factors; fit-status sums; draw plans; staging helpers). `contrast_functions_check.R`, `fit_dispersion_check.R`, `cox_reid_check.R`, `state_cond_check.R` and `share_ploidy_check.R` pass.

Open points that remain (the partial-dominance rule, the n0 stopping rule, the loess family and stage 5 went with the k-interval classes, the Dec 16 staging rule and the robust line):

1. **Moment estimator flag.** The `w*` columns and their flag against the Cox-Reid 95% interval come from the first stage (1,000 replicates), not from each gene's final stage.
2. **Interior check without a maximum.** When the slope at zero is not positive and neither the search nor any restart returns a finite maximum, phi = 0 is kept (the zero rule), not recorded as failed.

## Rerun note

The check scripts change no code in `R/functions.R`, `analysis/analysis.R` or the pipeline's cluster scripts, so no pipeline section or pipeline cluster job needs a rerun for them. The checks run as follows:

- `checks_sim.R` runs locally from the generator (`CHECK.SIZE` scales the replicates). It uses the observed design when the Section 2 checkpoint exists and stand-in offsets otherwise.
- `checks_data.R` needs the Section 1 and 2 checkpoints. C3 and D9 read `BOOT.CONTRASTS`, `BURST.CONTRASTS` and `PR` from the Section 2 checkpoint, after the `gene_boot` stages are merged there. A4, A6, C7, D8 and F5_routes run a local bootstrap on a gene subsample.
- `checks_text.R` G2 needs network access to api.crossref.org.
- P1 needs the `sign_boot.sub` array (inputs from `sign_boot_test.R` block INPUTS, merged by block MERGE); T0, T8 and T12 need the `artefact_null.sub` array (inputs written by `artefact_tests.R`).
- Every other check script needs only the Section 1 checkpoint (`mid_shift_check.R`: Section 2).

## Open items

- **F2 statement for Appendix D (for the document).** The earlier "within 0.0005" could not be resolved with one run of 8e6 cells, because its MC SE was 0.0006 to 0.0013. The redone check gives a statement that holds. With inflated σ²_c (0.005 and 0.01), 20 replicates of 8e6 cells reproduce both star limits and recover σ²_d and σ²_q with no error beyond 1.1 MC SE (errors ≤ 1.8e-4, MC SE ≤ 2e-4). At the observed σ²_c the share terms (8.7e-5 and 1.8e-4) are below the Monte Carlo resolution and about 400 times smaller than the sampling SD of the estimators at the observed number of hybrid cells. So they cannot change any reported quantity.
- **A11, the third moment of the expression factor (data check).** Factorial moments give each gene's E[(a − 1)³] − 2φ², which sets both the mean–dispersion covariance on shared cells and the NB bias under non-gamma factors (B4). Each tested gene is compared with NB data simulated at its own fitted mean and variance on the same offsets, so the null carries the estimator's finite-sample bias. The group statistic is the mean standardized deviation z over genes.
  - In simulation with 100 genes and 2000 cells, mean z is −0.07 to −0.02 for gamma factors (SE 0.10). It is 0.18 to 1.10 for lognormal, −0.10 to −0.85 for bimodal, and −0.07 to 0.34 for the shared-times-private gamma product.
  - One gene's test has little power: 13% of lognormal genes at φ 0.5 reach p < 0.05.
  - On the synthetic NB checkpoint, p < 0.05 in 0 to 6.8% of 44 genes per group, and mean z ranges from −0.19 to 0.03 (SE 0.15).
- **Cox–Reid conclusions (A1, B4):** revisit when the Section 2 checkpoint is available, by rerunning `checks_sim.R` on the observed design and `checks_data.R`. The current conclusions rest on stand-in offsets.

## Not testable with these data

These cannot be tested: species-specific ploidy effects (they need diploid parental strains), capture differences between parental and hybrid cells, and the bursty-limit reading of θ and β.

## Latest numbers (local run, Nov 3)

These come from the simulation checks at full size (`CHECK.SIZE = 1`). The Section 2 checkpoint is not in the repository, so they ran on stand-in offsets with the reported offset CVs (Pc 0.72, Pe 0.87, hybrid 0.44), 1000 cells per parent, 2000 hybrid cells, c̄ = 0.5024 and σ²_c = 1.9e-5. Rerun `checks_sim.R` once the checkpoint exists to use the observed design. `checks_data.R` and `checks_text.R` were tested on synthetic checkpoints only. They have not run on the data, and G2 could not reach Crossref from this container.

Rows marked **outside** have numbers outside the handoff's stated criterion. The rows of retired checks (D1, D5, D6, E1, B2 sim) are removed; A1, B4 and F1 then also reported a reference implementation of Appendix C, identical to the code's.

| ID | Headline numbers | Monte Carlo error |
|---|---|---|
| A2 | (a) Closed-form slope at φ = 0 against the finite difference of the stable likelihood: 0 sign disagreements in 9873 datasets (median relative error 4.6e-7). (b) The grid finds no better interior maximum. In 19 datasets it finds a gain of at most 4.7e-5 at the upper end φ = 54.6, where the fit stopped at 54.59. The lgamma form `.cr_loglik()` differenced at φ = 1e-8 disagrees in sign in 4910 datasets (rounding; see mismatch 6). | exact counts |
| A1 | **outside**: the bias is not well below the SD in sparse cells. Largest Cox–Reid \|bias\|/SD is 0.61 (N 800, M̄ 0.2, φ 0.01), and \|bias\| exceeds 2 MC SE in 21 of 60 cells (unadjusted profile ML: 19 of 60). In the sparsest cells the Cox–Reid bias is no smaller than the unadjusted one, for example N 800, M̄ 0.05, φ 0.01: 0.383 against 0.357 (SD 0.64). Relative bias × N M̄ φ (cells with M̄φ ≥ 0.05) has median 3.07 for Cox–Reid and 1.43 for unadjusted, so the 1/(N M̄ φ) pattern is not removed. | per cell; 500 genes |
| A7 sim | Including the gene's own counts in the library biases φ by −0.13% at a library share of 1e-4, −2.1% at 0.01 and −9.5% at 0.05 (φ = 0.1); −0.05% to −8.1% at φ = 0.5. Read against the observed shares from `checks_data.R`. | below 2e-4 |
| B3 | Median \|bias\|/SD 0.033, max 0.61 (φ⁰ 0.005, M̄ 0.1). The correction truncates up to 7% of fits. Relative bias of the corrected means is at most 1.2%. | per row |
| B4 | **outside** for Cox–Reid with non-gamma factors. Lognormal: median relative bias −6.3% (range −32% to +22%), median bias/SD −0.60. Bimodal: +4.2% (up to +37%), bias/SD 0.35. Gamma: −0.1%. The Appendix C estimator has median relative bias near 0 for all three families, max +29% at M̄ 0.5, φ 0.05. | per row |
| F1 sim | Appendix C: max \|bias\| 0.022 (relative 2.6%); \|bias\| > 2 MC SE in 4 of 48 cells; converged in every fit. | per row |
| A4 theory | The first-order covariance μ(E[(a − 1)³] − 2φ²)/N matches simulation within about 2 MC SE in 16 cells. The correlation of μ̂ and Cox–Reid φ̂ on the same cells ranges from −0.36 (bimodal) to 0.38 (lognormal) at μ 5, φ 1, and is −0.02 to 0.03 for gamma. | Fisher SE 0.016 |
| F2 | Redone with 20 replicates of 8e6 cells per setting, reading each error against its Monte Carlo SE. The star limits and the corrected estimators are confirmed: \|z\| < 1.1 in all 15 comparisons, errors at most 1.8e-4 with MC SE 1e-4 to 3e-4. At the inflated σ²_c (0.005, 0.01) the share terms the corrections remove (−0.022 to 0.098) are 100 to 900 MC SE. At the observed σ²_c (1.9e-5) they are 8.7e-5 (σ²*_d) and 1.8e-4 (σ²*_q), below the MC SE of 3e-4 and about 400 times below the sampling SD of the estimators at N_H = 2000 (0.07 to 0.08). The summed-factor variance matches its formula to within 1 MC SE (3e-5 to 5e-5). | 20 × 8e6 cells per setting |
| F3 | δ̂ bias/SD up to 0.58; \|bias\| > 2 MC SE in 9 of 30 cells. Up to 47% of σ̂²_q are truncated at zero (ω 0.1, φ 0.1, M̄ 0.5). | 300 genes per cell |
| F4 | δ̂ error up to 0.014 (MC SE 0.005) at an intrinsic variance ratio of 4 (ω 0.75). The other ratios are within 2 MC SE. | per row |
| C4 | chi estimated from the same cells: cis size 0.0505 (SE 0.0035), trans 0.043 (0.0032). chi fixed at 0.4: cis 0.050 (0.0034), trans 0.041 (0.0031, KS p 0.003). | binomial SE |
| A4 sim | **outside**. Within a group on the same cells, cor(μ̂, φ̂) reaches 0.129 (M̄ 5, φ 1, ω 0.75) and \|z\| > 2 in 6 of 18 cells. cor(Δμ, Δφ) of the cis contrast on the same cells reaches 0.233 (M̄ 5, φ 1, ω 0.25), \|z\| > 2 in 7 of 18. The disjoint and half-overlapping cell sets are near zero (\|z\| > 2 in 0 and 1 of 18). The departures grow with φ and M̄, which bears on the derivation in Methods: Separate partitions. | Fisher SE 0.032 |
| C7 sim | cor(μ̂ of one allele, φ̂ of the other): \|cor\| ≤ 0.065, \|z\| > 2 in 1 of 36 cells. | Fisher SE 0.032 |
| E3 sim | Coverage of the 95% percentile intervals: log₂ φ 0.915 to 0.965, burst size 0.905 to 0.965, κ 0.910 to 0.965. | binomial SE 0.015 |
| G3 | The ratio lies outside [1, cap] in 0 of 10000 cases. The cap identity holds with the population CV (error 1.4e-14) and not with the sample CV. The quadratic residual is 4.5e-12, and `chi_from_gamma()` equals the formula. The γ → 0 remainder is γ³/128, so the document's χ ≈ ½ − γ/8 is correct to that order. The large-γ form is γχ − 1 ≈ −1/γ. | exact |

Not run here, needing the data or the cluster: A3, A4 data, A5, A6, A7 data, A8, A11, B1, B2 data, B6, C1 to C3, C5 (`power_grid`), C6, C7 data, D8, D9, E4, F1 (b, c), F5, F5_routes, G1, G2.

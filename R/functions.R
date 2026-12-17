###############################################################
### functions.R
### Function library for the cis/trans mean and noise analysis, sourced by R/setup.R (analysis.R, power_analysis.R, external_validation.R), the unit
### checks in analysis/ and analysis/checks/, and the cluster scripts (gene_pilot.R, gene_boot.R, gene_cond.R, coexpr_boot.R, coexpr_perm.R,
### nupop_occupancy.R, cluster_stability.R, go_enrich.R, power_grid.R, power_modes_grid.R, sign_boot_grid.R, artefact_null_grid.R).
###
### Two analyses keep their functions in their own files: the power analysis (functions_power.R, used by power_analysis.R, power_grid.R and
### power_modes_grid.R) and the comparison with published data (functions_external.R, used by external_validation.R). Both rely on the helpers here
### (.fit_one, sign_boot_p, fit_counts_offset, fig_pdf, ckpt_path, console_start, check_cluster_key, par_chunks). The validation checks keep theirs in
### functions_checks.R and functions_artefacts.R, sourced after this file.
###
### A function lives here when its code runs more than once: it is called from two or more places, or it is applied across many items. Code that runs
### once is written inline where it runs. analysis.R and the cluster scripts define no functions. The file defines only functions and constants, grouped
### by the pipeline step they serve, in pipeline order.
###
### Outline (function name - purpose), in file order:
###
###   1. SESSION HELPERS: checkpoints, console transcripts, seeds, package versions, figure files
###     ckpt_path() - Path of a section's checkpoint file (section{N}_checkpoint.rda).
###     console_start() - Copies what a section prints into section{N}_console.txt.
###     console_stop() - Closes every open console transcript.
###     with_local_seed() - Evaluates an expression on its own seeded random stream and restores the caller's random state.
###     pkg_versions() - The installed versions of R and the pipeline packages, read without loading them.
###     write_pkg_versions() - Writes pkg_versions() of a cluster job to pkg_versions_<tag>.csv.
###     check_pkg_versions() - Compares the cluster jobs' package versions with renv.lock.
###     fig_pdf() - Opens a PDF under FIGURE.DIR with the pipeline's figure settings.
###   2. CELL AND GENE QUALITY CONTROL (Section 1.1)
###     lib_by_cell() - Column sums of a count matrix aligned to a set of barcodes, 0 where a barcode is absent.
###     minority_frac_valley() - The density minimum of log10 minority-read fractions between the ambient and the cross-species modes.
###     qc_cell_cutoff() - Library-size cell filter of one dataset (log10 median - k MAD, with a floor).
###     qc_upper_outliers() - Upper-tail library and detected-gene outliers of one dataset, the count-based multiplet signals.
###     qc_mito_flag() - Soft dying-cell flag of one dataset: high logit mitochondrial fraction with a below-median library.
###     doublet_score_knn() - Simulated-doublet nearest-neighbour posterior of every cell of one dataset (Scrublet-style, base R).
###     qc_gene_keep() - Cross-dataset gene QC: a relative abundance floor anchored to the shallowest dataset and a detection floor.
###   3. FINITE LIBRARIES AND THE CELL INFORMATION ABOUT PHI (Section 1.2; Section 10)
###     finite_library_floor() - The closed-form finite-library bias of one dispersion fit, (1 + phi) / L_eff.
###     finite_library_gene() - One gene's dispersion fit and finite-library floor in every group (Section 1.2 sizing, check FL1).
###     .nb_info_exact() - The information about phi of one cell, I = -E[l''], by direct summation.
###     nb_cell_info() - The per-cell information about phi, interpolated on a grid (exact above it), which sets the SE of a dispersion fit.
###   4. NEGATIVE-BINOMIAL DISPERSION FIT (Section 2)
###     .cr_loglik() - The Cox-Reid adjusted profile log-likelihood of phi for one gene in one group.
###     .pois_loglinear() - The state-conditioned mean: Poisson score equations for a log mean linear in cell-state covariates.
###     fit_dispersion() - The pipeline's dispersion estimator (Cox-Reid NB or weighted moments); optional state covariate or cluster means.
###     .fit_one() - fit_dispersion(method = "NB") reduced to c(mu, disp, alpha), the form of every bootstrap refit.
###     fit_counts_offset() - fit_dispersion() on every gene of a matrix (one core or a PSOCK cluster): DISP, MU and derived columns.
###     gene_fit_status() - The fit status of every gene of one dataset (positive, zero_boundary, failed, no_information, missing).
###     var_ratio_gene() - The variance of the ratio mean over that of the NB maximum likelihood mean for one gene, between 1 and the offset cap.
###   5. CLUSTER ROUND TRIPS (every cluster job)
###     load_cluster_output() - Loads a cluster output, naming the script to run when the file is missing.
###     check_cluster_key() - Confirms that a cluster output was built from the inputs packaged in this session.
###     load_replicates() - Loads the outputs of a job array over seed replicates and checks the size of each.
###     par_chunks() - Applies a function across items on a cluster in chunks, with a progress line per chunk (optionally folded).
###   6. INTERNAL PILOT AND THE CIS/TRANS PARTITIONS (Section 2.1, gene_pilot.R)
###     zero_fail_frac() - The fraction of one group's pilot refits at a zero or failed dispersion.
###     pilot_split_se_one() - One gene's pilot bootstrap SEs, allele covariances and zero fractions in the four undivided datasets.
###     chi_from_gamma() - The partition fraction chi = [(2 + gamma) - sqrt(gamma^2 + 4)] / (2 gamma) that equalises the cis and trans variances.
###     split_indices_by_depth() - Depth-matched split of depth-ordered hybrid cells into cis and trans cells at a partition fraction chi.
###   7. CONTRASTS: MODES, GROUPS, VALUES AND SIGNS (Section 2.3)
###     dom_col() - The column stem of a quantity and mode after the shared shift (a<q>_<md> where the shift moves it).
###     .contrast_value() - The log2 contrast of one mode: the weighted sum of the log2 group values.
###     .contrast_raw() - The raw (difference) contrast of phi for one mode.
###     .disp_contrasts() - The log2 and the raw contrast of phi for one mode, defined for phi >= 0 in every group.
###     .mode_contrasts() - The mean, log2 dispersion and raw dispersion contrasts of the given modes from per-group fits.
###     .burst_q() - The raw burst frequency, burst size or kinetic balance of one group.
###     .contrast_burst_raw() - The raw contrast of alpha, beta or kappa for one reporting mode, from its own partition.
###     .all_contrasts() - Every quantity of .NB.QUANTITIES in every reporting mode: the one definition of every contrast.
###     .prod_sign() - The side of zero of one log2 contrast from products of the group values, defined at a zero fit.
###     .group_values() - f(mu, phi) of every group of one mode, the values the product-form signs read.
###     .all_signs() - The side of zero of every contrast of .all_contrasts().
###     .cmt_signs() - The side of zero of cis minus trans of each classified quantity.
###   8. BOOTSTRAP DRAWS, SUMMARIES AND TESTS (Section 2.3)
###     make_draw_plan() - A bootstrap draw plan: the cell counts, partitions, B and the seed from which draw b is drawn when used.
###     plan_draw() - Draw b of a plan: parents resampled whole, hybrid cells once with their partition memberships.
###     make_draws() - Every draw of a plan as a list (gene_cond.R, the checks).
###     .boot_summary() - The bootstrap SE and 95% percentile interval of a contrast's replicates (infinite and undefined replicates kept).
###     .boot_p() - The bootstrap p-value min(1, scale (1 + n0) / (1 + B)) from a null-side count.
###     sign_boot_p() - The bootstrap sign test of one contrast.
###     equiv_boot_p() - The bootstrap equivalence test (two one-sided tests) of one contrast against a margin.
###     apply_gate() - Sets every output of a contrast that the observed fits do not define to NA (.QUANTITY.GATE).
###     .ratio_k() - The degree of dominance k = 2 Delta_dom / Delta_ref of each replicate, with its infinity rules.
###     .ratio_cdf() - k with its percentile interval and its bootstrap distribution at -1, 0 and 1.
###     .ratio_counts() - The counts of a bootstrap distribution of k at -1, 0 and 1 (genes and pairs alike).
###   9. MEAN-ADJUSTED DISPERSION (Section 2.3, supplement)
###     .trend_group() - The group (Pc, Pe, Hc, He) of a contrast dataset for the mean-adjusted dispersion.
###     .trend_adjust() - The dispersions of one replicate divided by 2^trend(log2 mu) of their group.
###     mdisp_trend_fit() - The trend of log2 phi in log2 mu of one group (robust loess), on a grid.
###   10. PER-GENE BOOTSTRAP OF CONTRASTS (Section 2.3, gene_boot.R)
###     .scale_hyb() - The shared shift applied to per-group dispersions: every hybrid-allele value divided by Xi.
###     .ratio_mean() - The ratio estimate of a group's mean rate, the refit of the mean family.
###     fit_group_values() - Gene g's fitted mu and phi in every group of a list of fits.
###     boot_contrasts_one() - One gene's bootstrap: estimates, SEs, intervals, sign and equivalence tests of every contrast (gene_boot.R).
###   11. SHARED SHIFT (Section 2.3; Methods: Hybrid noise shift)
###     dom_shift_curve() - The shared shift log2 Xi: one robust line of the mid log2 dispersion contrast on log2 mu_H over calibrators.
###   12. STAGED BOOTSTRAP AND THE REACH OF EVERY CONTRAST (Section 2.3)
###     boot_family_cols() - The bootstrap columns of one family (mean or dispersion) of the staged bootstrap.
###     .mc_unsettled() - Which tests of one BH family could still change their decision with more replicates.
###     .mc_bounds() - Clopper-Pearson bounds on the p-values that unlimited bootstrap replicates would give.
###     bh_mc_range() - The range of BH discoveries of one family within the Monte Carlo bounds of its p-values.
###     bh_mc_family() - bh_mc_range() for every genome-wide sign test of one bootstrap family.
###     .two_test_split_tests() - The split tests that decide a call in one classification scheme.
###     stage_unsettled() - The genes whose family continues to the next bootstrap stage.
###     merge_boot_stage() - Replaces one family's bootstrap columns with those of a later stage.
###     load_stage_blocks() - The block outputs of one later bootstrap stage, bound over the blocks.
###     analysis_status_rows() - Eligibility, run, estimate, interval, test and significance flags of every gene for one quantity and mode.
###     exclusion_row() - The reach of one contrast and scale: genes eligible, and excluded by reason.
###   13. MEAN-DISPERSION COUPLING (Sections 2.3 and 3.7)
###     eiv_components() - Errors-in-variables variances, covariance and correlation of the mean and dispersion contrasts for one mode.
###     eiv_mode_ci_row() - The errors-in-variables correlation of one mode with a gene-resampling interval.
###     struct_coupling_row() - Dispersion-burst size and mean-kinetic balance couplings beyond what the definitions force, with intervals.
###   14. SEED ADEQUACY OF THE BOOTSTRAPS (Sections 2.4 and 4.4)
###     seed_compare_core() - Scatter, correlation and ratio of two seeds' bootstrap SEs.
###     gene_seed_compare() - Two-seed adequacy of the per-gene bootstrap SEs for one quantity and mode.
###     coexpr_seed_check() - Two-seed adequacy of the co-expression bootstrap SEs for one contrast.
###     seed_check_rows() - Summary rows (correlation, SE ratio median and IQR, count) of a two-seed comparison.
###   15. STATE-CONDITIONED ESTIMATES (Section 2.5, gene_cond.R; Methods Appendix E)
###     .state_tube() - The culture (parental tube Pc, Pe or hybrid tube H) a dataset's cells come from.
###     state_scores() - Gene g's program score for every cell of every contrast dataset, the gene left out of its own module.
###     cond_contrasts_one() - One gene's state-conditioned contrasts and their paired change, on the bootstrap draws (gene_cond.R).
###   16. PLOIDY SHIFT AND DROPOUT CHECKS (Sections 2.6 and 2.7; Methods Appendix D)
###     ploidy_components() - Extrinsic and intrinsic variances of the two hybrid alleles, the intrinsic share and the ploidy shifts Lambda.
###     nb_dropout_aic() - One gene's NB and zero-inflated NB fits compared by AIC.
###   17. TWO-TEST CLASSIFICATION (Section 3.1; Methods: Classification)
###     .two_test_branch() - The branch of every gene from the two primary tests (neither, x, y, same, opposite, ambiguous).
###     .two_test_cols() - The column stems of the primary and split contrasts of a quantity in one scheme.
###     classify_two_test() - The two-test classes of one scheme: primary tests, equivalence splits and split tests adjusted within each branch.
###     .two_test_descriptors() - The share and the bounded ratio rho of a scheme from the estimates of X and Y.
###     two_test_class() - classify_two_test() for one quantity and scheme aligned to BURST.CONTRASTS, with its descriptors.
###     reg_class_vec() - The regulatory class of every gene for one quantity.
###     dom_class_vec() - The inheritance or trans-inheritance class of every gene for one quantity.
###     clean_reg() - Sets Ambiguous to NA in a class vector.
###     class_precision() - The median SEs of the two primaries of a scheme and the share of genes precise enough to be shown equivalent.
###   18. COMPARING QUANTITIES BY THEIR TRUE EFFECTS (Section 3.1)
###     eb_effect_share() - Empirical Bayes deconvolution of one contrast's true effects: null weight, shares beyond margins, SD, with intervals.
###     effect_share_row() - One row of EFFECT.SIZES: eb_effect_share() for a quantity and mode at its own and the common margin.
###   19. CLASS FIGURES AND GENE-LEVEL SCATTERS (Section 3)
###     .class_axis() - The grouped class axis (sub-labels under group headings) of the class plots.
###     class_count_barplot() - The number of genes (or pairs) in each class, coloured by class.
###     class_descriptor_plot() - The share or the bounded ratio of every gene within its class.
###     .any_flag() - TRUE where any of the given flag columns of a table is TRUE.
###     state_flag_vec() - The genes whose calls the state program carries, for the given quantities and modes.
###     moment_flag_vec() - The genes whose moment estimate lies outside the Cox-Reid interval, for the given quantities and modes.
###     .se_scatter() - Square scatter with SE bars, the shared body of the gene-level and pair scatters.
###     plot_contrast_scatter() - Gene-level scatter with SE bars: cis against trans, mean against dispersion, or the rotated burst kinetics.
###     se_alpha_col() - Bar colours whose transparency follows the precision of each point.
###     plot_cis_trans_class() - Cis against trans for one quantity, coloured by regulatory class.
###     sig_hist_panel() - Histogram of one contrast with the significant genes shaded by direction.
###     plot_dom_class() - Dominance scatter in the parent frame or the additive-dominance frame, coloured by inheritance class.
###     class_slope_lines() - One least-squares line per class level across a panel.
###     plot_mean_disp_class() - Mean against a burst-parameter contrast with regulatory and dominance class slopes.
###     .overlap_lor() - log2((observed + 0.5) / (expected + 0.5)) of a class contingency table.
###     shared_overlap_rng() - One common colour half-range for a set of overlap heatmaps.
###     class_overlap_heatmap() - Observed over expected heatmap between two class vectors with BH-adjusted hypergeometric stars.
###     class_overlap_triptych() - Three overlap heatmaps of the mean class against the dispersion, burst size and kinetic balance classes.
###     class_heatmap_grid() - A grid of overlap heatmaps for a table of class-vector pairs.
###   20. CLASS OVERLAP BETWEEN QUANTITIES (Section 3.7)
###     class_identity_overlap() - Cohen's kappa (with a label-permutation p) and per-class Jaccard overlap of two classifications.
###     class_overlap_within() - The agreement of two classifications within each group, kappa on the sub-labels.
###     summarize_class_overlap() - One printable summary row per class-overlap comparison.
###   21. CO-EXPRESSION (Section 4, coexpr_boot.R, coexpr_perm.R)
###     gene_reliability() - The reliability R = phi mu / (1 + phi mu) of every gene, the minimum over datasets.
###     nb_residuals() - Pearson residuals of the offset NB fit, genes x cells.
###     shrink_cor() - Correlation matrix shrunk toward the identity (Schaefer-Strimmer).
###     .coexpr_split_parts() - Adds cmt, par_sc and par_se to a co-expression decomposition.
###     coexpr_decompose() - The total, cis, trans, dom and inheritance contrasts of every pair's residual correlation, with the shared shift.
###     make_coexpr_draws() - The cell-resampling draws of the co-expression bootstrap.
###     coexpr_bootstrap_one() - One co-expression bootstrap replicate: every pair contrast on the resampled cells (coexpr_boot.R).
###     coexpr_acc_new() - A new streaming accumulator of the co-expression bootstrap.
###     coexpr_acc_fold() - Folds a chunk of co-expression replicates into the accumulator.
###     coexpr_part_rows() - Estimate, SE, sign-test p and equivalence p of a set of pairs for one contrast, from the accumulator.
###     coexpr_part_table() - coexpr_part_rows() for every pair, with the estimates read from the point matrices.
###     coexpr_plan_draw() - Draw b of a co-expression stage plan, drawn inside the job from its seed.
###     coexpr_pairs_one() - One co-expression replicate for a set of pairs only (the later stages of the pair bootstrap).
###     coexpr_stage_unsettled() - The pairs whose call-deciding tests may still change with more replicates.
###     coexpr_k_table() - The degree of dominance k or k_trans of every pair with its bootstrap distribution.
###     se_floor_row() - The number of items and their median bootstrap SE above an attenuation floor.
###     coexpr_two_test_class() - The two-test classes of every gene pair in one scheme, as for genes.
###     plot_coexpr_scatter() - The two primary pair contrasts of one scheme, coloured by pair class.
###     coexpr_perm_draw() - One draw of the total, cis and trans nulls: the pooled parental order and one set of allele swaps.
###     coexpr_dom_draw() - One draw of the dominance null: the pooled cells of each genome reassigned to parent and hybrid.
###     top_sq_eigen() - The largest squared eigenvalues of a symmetric matrix by magnitude.
###     coexpr_perm_one() - One draw of the four null spectra (total, cis, trans, dom) for the axis tests (coexpr_perm.R).
###     coexpr_rank_check() - Rank-k eigendecomposition of a divergence matrix with oriented eigenvectors and its reconstruction R^2.
###     axis_mixture_summary() - Variance explained, effective genes and the mixture poles of one candidate axis.
###     axis_pole_enrichment() - GO or KEGG enrichment of one pole of a co-expression axis.
###     coexpr_axis_cis_trans() - The cis and trans parts of one axis's eigenvalue.
###     pole_trans_fractions() - The share of one gene group in classes with a significant trans contrast.
###   22. GO AND KEGG ENRICHMENT OF ONE GENE SET (Sections 4.8, 7.4 and 8)
###     kegg_local() - Downloads the KEGG pathway map once, for offline enrichment with one pathway release.
###     run_enrichment() - GO (BP, CC, MF, simplified) and KEGG enrichment of one gene set against a universe.
###     .enrich_one() - The enrichment of one gene set in one ontology; NULL on failure.
###     n_sig_terms() - The number of terms at BH q below a threshold in one enrichment result.
###     print_enrich_brief() - Console view of the top terms of one enrichment result.
###   23. INTRINSIC AND EXTRINSIC NOISE (Section 5)
###     row_cor() - Row-wise Pearson correlation of two matrices.
###     class_mean_var() - Count, mean and variance of a score within each class.
###     class_anova() - One-way ANOVA of a score across classes, with Tukey comparisons when significant.
###     class_stats() - Applies a per-class summary to every class vector, named by kind and quantity.
###   24. PROMOTER ARCHITECTURE (Section 6, nupop_occupancy.R)
###     read_genome_fasta() - Reads a genome FASTA into a named DNAStringSet.
###     read_gff_genes() - Reads a GFF3 annotation into one coordinate row per gene.
###     extract_promoters() - Each gene's promoter sequence, bounded by the nearest upstream gene.
###     score_promoters() - TATA PWM score and longest poly(dA:dT) tract of every promoter, both in the Basehoar window.
###     .promoter_coords() - The coordinates of the nonempty promoters, the key of the NuPoP round trip.
###     nupop_cluster_inputs() - Packages one species' chromosomes and promoter coordinates for the NuPoP job.
###     nupop_occupancy_cluster() - Predicted nucleosome occupancy of every chromosome, cut into each gene's promoter track (nupop_occupancy.R).
###     report_regions() - Prints the regions scored with fallback flanks or left unscored.
###     score_promoters_nupop() - Mean predicted occupancy of every promoter over the Basehoar window, after checking the coordinates.
###     architecture_noise_check() - Tests a promoter feature against a species' own dispersion at fixed mean.
###     .concordance_eligible() - The genes eligible for the promoter concordance tests.
###     .concordant() - TRUE where a promoter shift has the predicted sign relative to the cis estimate.
###     promoter_direction_test() - Binomial sign test of the predicted direction of each promoter feature's shift.
###     concordance_by_magnitude() - Concordance by equal-count bins of |delta|, with a logistic trend.
###     plot_concordance_by_magnitude() - Bar plot of concordance_by_magnitude().
###     promoter_noise_candidates() - Genes with a cis noise component and a large promoter-feature shift, for inspection.
###   25. SEURAT CLUSTERING, STABILITY AND MARKERS (Sections 7.1 to 7.4, cluster_stability.R)
###     to_seurat_counts() - A count matrix in Seurat form (sparse, dash-delimited feature names).
###     prepare_dataset() - Normalization, elbow-selected variable features, scaling and PCA of one Seurat dataset.
###     hvg_elbow() - Data-driven number of variable features from the elbow of the standardized-variance curve.
###     plot_hvg_elbow() - Diagnostic plot of hvg_elbow().
###     elbow_pcs() - The number of PCs to retain from the elbow of the PC standard-deviation shares.
###     cluster_cell_counts() - Whole cells per cluster, the two allele views of a hybrid cell counted once.
###     cluster_dataset() - Resolution sweep, plot and log line for one dataset.
###     sweep_cluster_resolution() - Coarsest resolution with near-maximal silhouette, under a minimum cluster size.
###     plot_resolution_sweep() - Diagnostic plot of sweep_cluster_resolution().
###     stability_task_rows() - The candidate resolutions of one dataset for the stability bootstrap.
###     stability_dataset_inputs() - The counts, the columns of each cell and the fit settings the stability job reuses for one dataset.
###     boot_resample_matrix() - Every bootstrap resample of one dataset's cells, drawn up front.
###     diet_for_markers() - A Seurat object reduced to the counts and data layers FindMarkers needs.
###     bootstrap_ari_job() - One stability replicate: reclustering of resampled cells and its ARI (cluster_stability.R).
###     assemble_cluster_stability() - The ARI summary per candidate resolution, the final resolution and the relabelled object.
###     umap_plot() - UMAP with the shared cluster palette and on-plot labels.
###     umap_dataset() - UMAP on the retained PCs of one clustered dataset, drawn on the open device.
###     metric_clusters() - Clusters at one resolution under one annoy distance metric.
###     dataset_marker_enrichment() - Marker genes of every cluster against the rest of its dataset, with their enrichment (cluster_stability.R).
###     consistent_pair_row() - Keeps an Sc-hybrid cluster as a pair only when its best Se-hybrid partner picks it back.
###     plot_cluster_marker_enrichment() - One pdf of the up and down marker enrichment of every cluster.
###   26. WITHIN- AND BETWEEN-CLUSTER NOISE (Section 7.5)
###     within_between_decomp() - Within- and between-cluster variance per gene, shot noise removed.
###     cluster_phi_table() - Every gene's dispersion in one group without and with cluster means (one shared phi_clust), and the share the clusters explain.
###     plot_within_between_hist() - Distribution of the within/between ratio of one dataset.
###     plot_within_between_vs_quantity() - The within/between ratio against one burst quantity, with Spearman rho.
###     report_within_between_by_class() - The within/between ratio by class for two datasets, with ANOVA and Tukey tests.
###   27. CELL-STATE SCORES, COVARIATE DIAGNOSTIC AND COMPOSITION BOUND (Sections 7.6 to 7.8)
###     go_gene_set() - Every gene annotated to a GO term or its descendants.
###     marker_orfs() - The first n candidate symbols whose ORF is in the data.
###     module_z() - Depth-aware z of one module's summed counts per cell.
###     module_z_matrix() - module_z() for every module of a list of gene sets, cells x modules.
###     add_state_scores() - Adds the module z-scores and the cell-cycle phase to a Seurat object, with a violin plot.
###     state_cluster_table() - Cell-cycle phases, program share and mean module z of every cluster of one dataset.
###     cell_cycle_continuum() - One continuous cell-cycle position per cell (PC1 of the G1/S and G2/M scores).
###     cell_cycle_continuum_shared() - The cell-cycle axis of two objects on one pooled PCA.
###     metabolic_state_cluster() - Discrete metabolic state per cell by k-means on the module z-scores, k by silhouette.
###     covariate_noise_diagnostic() - Per-gene tests of residual noise against cell cycle, metabolic state and the program.
###     plot_covariate_noise_diagnostic() - Histograms of the effect sizes of covariate_noise_diagnostic().
###     species_composition_bound() - Composition shift of one axis between two views and the noise shift it can produce.
###     species_composition_report() - species_composition_bound() on the cell-cycle axis and every metabolic score.
###   28. GO ENRICHMENT SETS AND JOBS (Section 8, go_enrich.R)
###     build_reg_go_sets() - GO gene sets of the regulatory classes of one quantity, by group and resolved sub-label and direction.
###     build_component_go_sets() - Any-cis or any-trans gene sets by direction.
###     frac_group_sets() - Low, average and high gene groups by a continuous score.
###     ora_jobs() - One over-representation job per gene set.
###     gse_job_set() - The rank-based enrichment jobs (BP, MF, CC) of one rank list.
###     go_enrich_job() - One enrichment job of go_enrich.R.
###############################################################

## ============================================================
## 1. SESSION HELPERS: checkpoints, console transcripts, seeds, package versions, figure files
## ============================================================
## Paths and transcripts shared by every section, a local random stream for steps that need their own seed, and the R and package versions of the cluster
## jobs compared with renv.lock.

## ckpt_path(n, dir): full path of the section n checkpoint. The default dir
## is read when the function is called, so every section names its checkpoint
## with the same section{N}_checkpoint.rda convention.
ckpt_path <- function(n, dir = CHECKPOINT.DIR) {
  file.path(dir, sprintf("section%d_checkpoint.rda", n))
}

## console_start(n, dir, append): copies printed (stdout) output from this point on
## into section{n}_console.txt; split = TRUE keeps the text visible in the R console
## as well. Starting the next section closes the previous file, so each section gets
## its own record. append = TRUE adds to an existing file, which suits re-running a
## single subsection. Any graphics device a failed block left open is closed here, so a
## section starts with none.
console_start <- function(n, dir = CONSOLE.DIR, append = FALSE) {
  console_stop()
  graphics.off()
  sink(file.path(dir, sprintf("section%d_console.txt", n)), append = append, split = TRUE)
}

## console_stop(): closes any open console file.
console_stop <- function() {
  while (sink.number() > 0) sink()
  invisible(NULL)
}

## with_local_seed(seed, expr): evaluates expr after set.seed(seed) and gives the caller's random number state
## back afterwards (or removes the state when none existed). A function that needs a reproducible stream
## draws it through here, so it neither depends on nor moves any other random draw. The values drawn
## are those of set.seed(seed) followed by expr.
with_local_seed <- function(seed, expr) {
  stopifnot(is.numeric(seed), length(seed) == 1, is.finite(seed))
  had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = globalenv())
  on.exit(if (had_seed) assign(".Random.seed", old_seed, envir = globalenv())
          else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv()),
          add = TRUE)
  set.seed(seed)
  expr
}

## PIPELINE.PACKAGES: every package the pipeline loads, for pkg_versions().
PIPELINE.PACKAGES <- c("MASS", "parallel", "future", "ggplot2", "Seurat", "Matrix", "clusterProfiler", "org.Sc.sgd.db",
                       "enrichplot", "BiocParallel", "mixtools", "Biostrings", "rtracklayer", "cluster", "mclust",
                       "readxl", "data.table", "codetools", "NuPoP", "here", "renv")

## pkg_versions(pkgs): the installed version of R and of each package in pkgs (NA when a package is not
## installed), read from the package descriptions without loading the packages. Returns a data.frame
## (package, version). Each cluster script records one, so check_pkg_versions() can compare it with renv.lock.
pkg_versions <- function(pkgs = PIPELINE.PACKAGES) {
  stopifnot(is.character(pkgs), length(pkgs) >= 1)
  v <- vapply(pkgs, function(p) suppressWarnings(as.character(utils::packageDescription(p, fields = "Version"))), character(1))
  data.frame(package = c("R", pkgs), version = c(paste(R.version$major, R.version$minor, sep = "."), unname(v)),
             stringsAsFactors = FALSE)
}

## write_pkg_versions(tag, dir): writes pkg_versions() to dir/pkg_versions_<tag>.csv. The cluster scripts
## call it with their own name, so the file travels back with the job's output.
write_pkg_versions <- function(tag, dir = ".") {
  stopifnot(is.character(tag), length(tag) == 1, nzchar(tag), dir.exists(dir))
  out <- file.path(dir, sprintf("pkg_versions_%s.csv", tag))
  utils::write.csv(pkg_versions(), out, row.names = FALSE)
  invisible(out)
}

## check_pkg_versions(lockfile, cluster_dir, strict): compares the versions renv.lock pins (R and each
## package) with every pkg_versions_*.csv in cluster_dir (one per cluster script, written by
## write_pkg_versions()). The local library already matches renv.lock (renv::status() checks it), so the
## lock file stands for the local run and the cluster records are the only versions to verify. lockfile is a
## path to renv.lock or the list renv::lockfile_read() returns. A package whose version differs is listed with
## the file it came from; a difference in the major or minor number ("major_minor") is a likely change of
## results, a patch difference a minor one. A package the lock pins but the cluster lacks counts as
## major_minor; a package absent from the lock (base packages) is not compared. Warns about any difference
## (a missing record is a message), and with strict = TRUE stops on a major or minor difference. Returns the
## table of differences invisibly.
check_pkg_versions <- function(lockfile, cluster_dir, strict = FALSE) {
  stopifnot(is.list(lockfile) || (is.character(lockfile) && length(lockfile) == 1 && file.exists(lockfile)),
            is.logical(strict), length(strict) == 1)
  remote_files <- list.files(cluster_dir, pattern = "^pkg_versions_.*\\.csv$", full.names = TRUE)
  if (length(remote_files) == 0) {
    message("check_pkg_versions(): no cluster pkg_versions_*.csv in ", cluster_dir, "; nothing to compare yet")
    return(invisible(NULL))
  }
  if (is.character(lockfile)) lockfile <- renv::lockfile_read(lockfile)
  pinned <- c(R = lockfile$R$Version, vapply(lockfile$Packages, function(p) as.character(p$Version), character(1)))
  minor_key <- function(v) vapply(strsplit(v, "[.-]"), function(p) paste(head(p, 2), collapse = "."), character(1))
  diffs <- do.call(rbind, lapply(remote_files, function(fl) {
    remote <- utils::read.csv(fl, stringsAsFactors = FALSE)
    remote <- remote[remote$package %in% names(pinned), , drop = FALSE]
    m <- data.frame(package = remote$package, version_lock = unname(pinned[remote$package]), version_cluster = remote$version,
                    stringsAsFactors = FALSE)
    m <- m[is.na(m$version_cluster) | m$version_cluster != m$version_lock, , drop = FALSE]
    if (nrow(m) == 0) return(NULL)
    m$level <- ifelse(is.na(m$version_cluster) | minor_key(m$version_cluster) != minor_key(m$version_lock), "major_minor", "patch")
    m$file <- basename(fl)
    m
  }))
  if (is.null(diffs)) { message("check_pkg_versions(): cluster package versions agree with renv.lock"); return(invisible(NULL)) }
  warning("cluster package versions differ from renv.lock:\n", paste(utils::capture.output(print(diffs, row.names = FALSE)), collapse = "\n"), call. = FALSE)
  if (strict && any(diffs$level == "major_minor")) stop("check_pkg_versions(): major or minor version differences between renv.lock and the cluster", call. = FALSE)
  invisible(diffs)
}

## fig_pdf: opens a PDF at path (relative to FIGURE.DIR) with the pipeline's figure settings.
fig_pdf <- function(path, width, height, useDingbats = FALSE) {
  pdf(file.path(FIGURE.DIR, path), width = width, height = height, useDingbats = useDingbats)
}

## ============================================================
## 2. CELL AND GENE QUALITY CONTROL (Section 1.1)
## ============================================================
## Cutoffs are defined in relative units, so datasets of different depth and cell number lose the same kind of cell or gene and the retained data stay
## comparable.

## lib_by_cell: the column sums of m (genes x cells, or one row of it for a single gene's reads) aligned to the barcodes cells, 0 for a barcode absent from
## m (no reads from that genome), so the reads of two genomes or two species add cell by cell.
lib_by_cell <- function(m, cells) {
  stopifnot(is.character(cells), all(colnames(m) %in% cells))
  out <- setNames(numeric(length(cells)), cells)
  out[colnames(m)] <- colSums(m)
  out
}

## minority_frac_valley: where the minority-read fraction of the mixed parent sample separates ambient contamination from cross-species cells. The
## density of log10(fraction) has an ambient mode at small fractions and a doublet mode near the cells' own share of the other species; the cutoff is
## the density minimum between the two highest modes, returned on the fraction scale, NA with fewer than min_n positive fractions or without two modes.
## Section 1 reports it beside MINORITY.FRAC.THRESHOLD, and check MA1 uses it to keep the singlet cells before any cell is removed.
minority_frac_valley <- function(frac, adjust = 1.5, min_n = 50) {
  stopifnot(is.numeric(frac), is.numeric(adjust), adjust > 0)
  x <- log10(frac[is.finite(frac) & frac > 0])
  if (length(x) < min_n) return(NA_real_)
  d <- density(x, adjust = adjust)
  pk <- which(diff(sign(diff(d$y))) == -2) + 1
  if (length(pk) < 2) return(NA_real_)
  top2 <- sort(pk[order(d$y[pk], decreasing = TRUE)[1:2]])
  10^d$x[top2[1] + which.min(d$y[top2[1]:top2[2]]) - 1]
}

## qc_cell_cutoff: library-size cell filter for one dataset s (a list with lib, the per-cell library
## sizes). Cells below the larger of min_reads and the log10-scale median - k*MAD cutoff are dropped.
## Working in logs makes the rule scale-free, so one setting adapts to any sequencing depth.
qc_cell_cutoff <- function(s, k, min_reads = 500) {
  stopifnot(is.list(s), is.numeric(s$lib), any(s$lib > 0), is.numeric(k), length(k) == 1, k >= 0,
            is.numeric(min_reads), length(min_reads) == 1, min_reads >= 0)
  lib <- s$lib
  lx <- log10(lib[lib > 0])
  lib_cut <- max(min_reads, 10^(median(lx) - k * mad(lx)))
  list(keep = lib >= lib_cut, lib_cut = lib_cut)
}

## qc_upper_outliers: the count-based multiplet signals of one dataset s (a list with lib, the per-cell library sizes, and det, the number of
## detected genes per cell). A cell is a library outlier above median + k MAD of log10 lib and a gene-count outlier above the same rule on log10 det.
## Working in logs keeps the rule scale-free. Two cells in one droplet raise both counts, while a large G2 cell raises the library more than
## the number of detected genes, so the caller treats a cell as a multiplet on count evidence only when it is high on both.
## Returns list(lib_hi, det_hi, lib_cut, det_cut).
qc_upper_outliers <- function(s, k) {
  stopifnot(is.list(s), is.numeric(s$lib), is.numeric(s$det), length(s$lib) == length(s$det), is.numeric(k), length(k) == 1, k > 0)
  lx <- log10(s$lib[s$lib > 0]); dx <- log10(s$det[s$det > 0])
  lib_cut <- 10^(median(lx) + k * mad(lx)); det_cut <- 10^(median(dx) + k * mad(dx))
  list(lib_hi = s$lib > lib_cut, det_hi = s$det > det_cut, lib_cut = lib_cut, det_cut = det_cut)
}

## qc_mito_flag: the dying-cell signal of one dataset s (a list with mito, the mitochondrial reads per cell, and lib, the library size including them,
## both named by cell). A cell that has lost its cytoplasm keeps its mitochondrial transcripts, so its mitochondrial fraction rises while its library
## falls. A cell is flagged when its logit mitochondrial fraction lies above median + k MAD and its library is below the median: both signals are
## needed, because yeast cells in a respiring state have a high mitochondrial fraction and a normal or large library, and those are kept. The rule is a
## soft one, with no fixed fraction cutoff. Returns list(flag, frac, cut), cut being the fraction at the MAD limit.
qc_mito_flag <- function(s, k) {
  stopifnot(is.list(s), is.numeric(s$mito), is.numeric(s$lib), length(s$mito) == length(s$lib), is.numeric(k), length(k) == 1, k > 0)
  ok <- s$lib > 0
  frac <- ifelse(ok, s$mito / s$lib, NA_real_)
  lg <- qlogis(pmin(pmax(frac, 1e-4), 1 - 1e-4))
  m <- median(lg[ok]); sc <- mad(lg[ok])
  cut <- m + k * sc
  flag <- ok & lg > cut & s$lib < median(s$lib[ok]) & sc > 0
  list(flag = setNames(flag, names(s$lib)), frac = frac, cut = plogis(cut))
}

## doublet_score_knn: the posterior probability that each cell of one dataset is a doublet (Scrublet's idea in base R). mat is a genes x cells count
## matrix and rho the expected doublet fraction (the prior). Doublets are simulated by adding the counts of random cell pairs (n_sim of them),
## and observed and simulated cells are embedded together: counts are scaled to the median depth and log1p transformed, the n_hvg most variable
## genes of the observed cells are kept, and every cell is projected on the first n_pc principal components of the observed cells. For a cell, q is the
## share of simulated doublets among its n_nn nearest neighbours (itself excluded). Where nothing distinguishes simulated from observed cells q / (1 - q)
## equals n_sim / n, so q / (1 - q) divided by n_sim / n is the likelihood ratio for a doublet-like neighbourhood; with the prior odds rho / (1 - rho)
## it gives the posterior odds, and the score is the posterior probability. Expression-based scores see doublets of cells in different states and are
## weak for two cells in the same state, so the caller flags a cell only when this score agrees with a count signal. The RNG is seeded locally, so the
## result does not move other random streams. Returns list(score, frac, sim_score, n_pc, n_nn, rho); sim_score is the same posterior for a
## sample of the simulated doublets.
doublet_score_knn <- function(mat, rho = 0.05, n_sim = NULL, n_hvg = 1000, n_pc = 15, n_nn = NULL, seed = 1) {
  stopifnot(is.matrix(mat), ncol(mat) >= 50, nrow(mat) >= n_pc + 5, all(mat >= 0), is.numeric(rho), length(rho) == 1, rho > 0, rho < 0.5, is.numeric(n_hvg), is.numeric(n_pc), n_pc >= 2)
  n <- ncol(mat)
  if (is.null(n_sim)) n_sim <- 2 * n
  if (is.null(n_nn)) n_nn <- max(10L, round(0.5 * sqrt(n + n_sim)))
  with_local_seed(seed, {
    pa <- sample.int(n, n_sim, replace = TRUE); pb <- sample.int(n, n_sim, replace = TRUE)
    clash <- pa == pb; pb[clash] <- (pb[clash] %% n) + 1L                       # a doublet joins two different cells
    sim <- mat[, pa, drop = FALSE] + mat[, pb, drop = FALSE]
    depth <- median(colSums(mat))
    lognorm <- function(m) { cs <- colSums(m); cs[cs == 0] <- 1; log1p(sweep(m, 2, cs, "/") * depth) }
    xo <- lognorm(mat); xs <- lognorm(sim)
    keep <- order(apply(xo, 1, var), decreasing = TRUE)[seq_len(min(n_hvg, nrow(mat)))]
    pc <- prcomp(t(xo[keep, , drop = FALSE]), center = TRUE, scale. = FALSE, rank. = n_pc)
    emb_s <- scale(t(xs[keep, , drop = FALSE]), center = pc$center, scale = FALSE) %*% pc$rotation
    emb <- rbind(pc$x, emb_s); is_sim <- c(rep(FALSE, n), rep(TRUE, n_sim))
    ## neighbours of the observed cells and of a sample of the simulated ones (enough to read their score distribution)
    qi <- c(seq_len(n), n + sample.int(n_sim, min(n_sim, 2000)))
    sq <- rowSums(emb^2)
    chunks <- split(qi, ceiling(seq_along(qi) / 500))
    frac <- unlist(lapply(chunks, function(idx) {
      d <- outer(sq[idx], sq, "+") - 2 * tcrossprod(emb[idx, , drop = FALSE], emb)
      d[cbind(seq_along(idx), idx)] <- Inf                                       # a point is not its own neighbour
      apply(d, 1, function(r) sum(is_sim[order(r)[seq_len(n_nn)]]))
    }), use.names = FALSE)
    q <- (frac + 0.5) / (n_nn + 1)                                             # the share of simulated doublets among the neighbours, continuity-corrected
    post <- function(q) { o <- rho / (1 - rho) * (q / (1 - q)) / (n_sim / n); o / (1 + o) }
    list(score = setNames(post(q[seq_len(n)]), colnames(mat)), frac = setNames(q[seq_len(n)], colnames(mat)), sim_score = post(q[-seq_len(n)]),
         n_pc = n_pc, n_nn = n_nn, rho = rho)
  })
}

## Gene QC across all datasets at once. Abundance is a fraction of each
## dataset's total reads, so every dataset is judged on the same relative
## scale. lambda0 is the mean count per cell required at the shallowest
## dataset; deeper datasets face a proportionally higher mean-count floor.
## The detection floor is an absolute number of cells because the precision
## of a dispersion fit depends on informative cells, not on their fraction. A gene is informative in a dataset when it meets both floors there, that
## is, when the dataset holds enough data to estimate its mean and noise. rule "any" keeps a gene informative in at least one dataset, so a gene that
## is low in one dataset stays and each comparison that needs that dataset drops it case by case; rule "all" keeps only genes informative in every
## dataset. Returns the kept genes, the floors, and pass, a genes x datasets logical matrix of the per-dataset decisions.
qc_gene_keep <- function(mats, lambda0 = 0.20, cell_frac = 0.10, rule = c("any", "all")) {
  rule <- match.arg(rule)
  stopifnot(is.list(mats), length(mats) >= 1, is.numeric(lambda0), length(lambda0) == 1, lambda0 > 0,
            is.numeric(cell_frac), length(cell_frac) == 1, cell_frac > 0, cell_frac <= 1)
  genes <- Reduce(intersect, lapply(mats, rownames))
  mats  <- lapply(mats, `[`, genes, , drop = FALSE)
  depth <- vapply(mats, sum, numeric(1)) / vapply(mats, ncol, integer(1))
  p_min <- lambda0 / min(depth)
  n_min <- ceiling(cell_frac * min(vapply(mats, ncol, integer(1))))
  pass  <- lapply(mats, function(m) rowSums(m) / sum(m) >= p_min & rowSums(m > 0) >= n_min)
  list(genes = sort(genes[Reduce(if (rule == "any") `|` else `&`, pass)]), p_min = p_min, n_min = n_min,
       depth = depth, exp_mean = p_min * depth, pass = do.call(cbind, pass))
}

## ============================================================
## 3. FINITE LIBRARIES AND THE CELL INFORMATION ABOUT PHI (Section 1.2; Section 10)
## ============================================================
## Every offset is a cell's observed library over D: L / D for a parent, and the library of its own genome, L_Hc / D or L_He / D, for a hybrid allele
## (Methods: Hybrid allele offsets). The UMIs of a cell are a multinomial sample of its molecules, so given its observed library a gene's count is binomial
## within that library, with mean L q = O mu. The observed library is therefore the conditioning offset of a parent and of a hybrid allele alike: the binomial
## split of a hybrid cell's library between the genomes sits inside L_Hc and L_He and needs no correction. What remains in every group is the finite library.

## finite_library_floor(M, phi, lib): the closed-form finite-library bias of one dispersion fit (Methods: Hybrid allele offsets). A count drawn within a finite
## library is slightly sub-Poisson: with a mean-one expression factor of variance phi, Var(y | L) = M + phi M^2 - (1 + phi) M^2 / L. The moment target of a fit
## with weights w is then phi - (1 + phi) sum(w M^2 / L) / sum(w M^2), and the floor uses the NB likelihood weights w = 1 / (1 + phi M)^2, so it is
## (1 + phi) / L_eff with L_eff the harmonic mean of the libraries weighted by M^2 / (1 + phi M)^2. It is exact for the moment estimator with fixed weights and
## approximate for the Cox-Reid fit, best near the Poisson limit. It leaves out the gene's own share of its library, which adds a compositional term that grows
## with the mean count (check FL1 sizes the whole bias by simulation). M are the cells' expected counts, phi the fitted dispersion (0 or more) and lib each
## cell's offset library (L for a parent, L_Hc or L_He for an allele). Returns the floor, the amount by which the fit falls below phi; NA for a failed fit.
finite_library_floor <- function(M, phi, lib) {
  stopifnot(is.numeric(M), is.numeric(lib), length(M) == length(lib), length(phi) == 1)
  if (!is.finite(phi) || phi < 0) return(NA_real_)
  ok <- is.finite(M) & M > 0 & is.finite(lib) & lib > 0
  if (!any(ok)) return(NA_real_)
  w <- M[ok]^2 / (1 + phi * M[ok])^2
  (1 + phi) * sum(w / lib[ok]) / sum(w)
}

## finite_library_gene(g, mats, libs, depth): gene g's Cox-Reid fit in every group of mats on the offsets libs / depth, with the finite-library floor of each
## fit (finite_library_floor() at the fitted means and phi, against the group's libraries). mats and libs are lists named by group, libs each cell's offset
## library (L for a parent, L_Hc or L_He for an allele) and depth the reference depth D. Returns a named vector <group>.mbar (mean count per cell),
## <group>.phi and <group>.floor.
finite_library_gene <- function(g, mats, libs, depth) {
  stopifnot(is.character(g), length(g) == 1, setequal(names(mats), names(libs)), is.numeric(depth), length(depth) == 1, depth > 0)
  out <- c()
  for (k in names(mats)) {
    o <- libs[[k]] / depth; f <- fit_dispersion(as.numeric(mats[[k]][g, ]), o, "NB")
    out[paste(k, c("mbar", "phi", "floor"), sep = ".")] <- c(f[["mu"]] * mean(o), f[["disp"]], finite_library_floor(f[["mu"]] * o, f[["disp"]], libs[[k]]))
  }
  out
}

## nb_cell_info(M, phi): the information about phi of one cell with expected count M at dispersion phi, I = -E[l''] = -E[Psi''] + (2 log F - F + 1 / F) / phi^3
## with F = 1 + phi M and -E[Psi''] = sum_j j^2 Pr(Y > j) / (1 + j phi)^2 (Appendix A), whose sum over cells sets the SE of a dispersion fit (the power
## analysis, Section 10). It depends on a cell only
## through M and phi, so it is computed once on a grid of log M (1e-3 to 1e3) and log phi (1e-6 to 50) and interpolated bilinearly on log(I / M^2), the
## scale on which it is smooth (I tends to M^2 / 2 as phi falls to zero). M below the grid takes its edge (I / M^2 is constant there), M above it is computed
## exactly, and phi beyond the grid takes its edge. The grid is built on first use and kept in
## .NB.INFO (about 4 s); interpolation is within 1% of the exact sum over the grid.
.NB.INFO <- new.env()
.nb_info_exact <- function(M, phi) {
  x <- phi * M; Fv <- 1 + x
  closed <- if (x > 1e-3) (2 * log(Fv) - Fv + 1 / Fv) / phi^3 else M^3 * (-1 / 3 + x / 2 - 3 * x^2 / 5 + 2 * x^3 / 3)   # series for small phi M
  j <- 0:(qnbinom(1 - 1e-12, size = 1 / phi, mu = M) + 10)
  sum(j^2 * pnbinom(j, size = 1 / phi, mu = M, lower.tail = FALSE) / (1 + j * phi)^2) + closed
}
nb_cell_info <- function(M, phi) {
  if (is.null(.NB.INFO$h)) {
    lm <- seq(log(1e-3), log(1e3), length.out = 61); lp <- seq(log(1e-6), log(50), length.out = 61)
    g <- outer(lm, lp, Vectorize(function(a, b) .nb_info_exact(exp(a), exp(b))))
    assign("lm", lm, envir = .NB.INFO); assign("lp", lp, envir = .NB.INFO); assign("h", log(g / exp(2 * lm)), envir = .NB.INFO)
  }
  lm <- .NB.INFO$lm; lp <- .NB.INFO$lp; h <- .NB.INFO$h
  a <- pmin(pmax((log(M) - lm[1]) / (lm[2] - lm[1]) + 1, 1), length(lm)); b <- pmin(pmax((log(phi) - lp[1]) / (lp[2] - lp[1]) + 1, 1), length(lp))
  i <- pmin(floor(a), length(lm) - 1); k <- pmin(floor(b), length(lp) - 1); fa <- a - i; fb <- b - k
  v <- (1 - fa) * (1 - fb) * h[cbind(i, k)] + fa * (1 - fb) * h[cbind(i + 1, k)] + (1 - fa) * fb * h[cbind(i, k + 1)] + fa * fb * h[cbind(i + 1, k + 1)]
  out <- exp(v) * M^2
  far <- which(M > exp(lm[length(lm)]))                         # I saturates in M at fixed phi, so cells above the grid are computed exactly
  if (length(far)) out[far] <- mapply(.nb_info_exact, M[far], rep_len(phi, length(M))[far])
  out
}

## ============================================================
## 4. NEGATIVE-BINOMIAL DISPERSION FIT (Section 2)
## ============================================================
## One estimator for every fit of the pipeline: the ratio mean and the Cox-Reid adjusted profile likelihood of phi (or the weighted method of moments of
## Appendix C), truncated at zero.

# Bounds of the dispersion search. The Cox-Reid fit maximizes over log(phi)
# in LOG.PHI.RANGE, phi from about 3e-7 to 55; a maximum within 1e-3 of either end is recorded (hit_range).
LOG.PHI.RANGE     <- c(-15, 4)
CR.RESTART.LOGPHI <- c(-6, -2, 1)   # log(phi) starting values of the restarts of a Cox-Reid search that returned no finite maximum (phi about 0.0025, 0.14, 2.7)
CR.INTERIOR.TOL   <- 1e-8          # relative margin by which an interior maximum must exceed the adjusted likelihood at phi = 0 to replace the boundary
WEIGHTED.MAXIT    <- 100     # iteration limit and tolerance (a change below WEIGHTED.TOL (1 + phi)) of the Appendix C moment estimator (fit_dispersion(method = "weighted"))
WEIGHTED.TOL      <- 1e-8

# .cr_loglik: the Cox-Reid adjusted profile log-likelihood of the dispersion for one gene in one group, as a function of phi. The mean is fixed at the ratio
# estimate, so m_i = O_i mu-hat enters as data: ell(phi) = sum_i log NB(y_i; m_i, phi) - 0.5 log sum_i m_i / (1 + phi m_i). The second term is half the log
# Fisher information for the mean and removes the first-order bias that the degree of freedom spent on the mean puts into phi. phi = 0 is the Poisson limit.
# With a design matrix X (the state-conditioned fit, an intercept and the state covariate), the mean has one parameter per column and the adjustment is half
# the log determinant of its information, 0.5 log det(X' W X) with W = diag(m_i / (1 + phi m_i)); the intercept-only X gives the term above.
.cr_loglik <- function(y, m, X = NULL) {
  sm <- sum(m); lfy <- lgamma(y + 1)
  if (!is.null(X)) {
    logdet <- function(w) as.numeric(determinant(crossprod(X, w * X), logarithm = TRUE)$modulus)
    return(function(phi) {
      if (phi == 0) return(sum(y * log(m) - m - lfy) - 0.5 * logdet(m))
      k <- 1 / phi
      sum(lgamma(y + k) - lgamma(k) - lfy + k * log(k / (k + m)) + y * log(m / (k + m))) - 0.5 * logdet(m / (1 + phi * m))
    })
  }
  function(phi) {
    if (phi == 0) return(sum(y * log(m) - m - lfy) - 0.5 * log(sm))
    k <- 1 / phi
    sum(lgamma(y + k) - lgamma(k) - lfy + k * log(k / (k + m)) + y * log(m / (k + m))) - 0.5 * log(sum(m / (1 + phi * m)))
  }
}

# .pois_loglinear: the state-conditioned mean of one gene in one group. The log mean is linear in the cell-state covariates, log m_i = log O_i + a + z_i' beta,
# and (a, beta) solve the Poisson score equations sum_i x_i (y_i - m_i) = 0 with x_i = (1, z_i). These are the quasi-likelihood equations of any count model
# whose mean has this form, so the estimate is free of phi, as the ratio estimate is; with no covariate they give exactly the ratio estimate mu = sum(y) / sum(O).
# Solved by Newton steps from (log of the ratio estimate, 0), halved while they lower the Poisson log-likelihood. A covariate with no variance carries no
# information and gets beta = 0. Returns mu0 = exp(a), the rate at z = 0 (the reference state), the fitted m_i, the design X, beta and converged (1 when the
# last step is below tol).
.pois_loglinear <- function(y, e, z, maxit = 50, tol = 1e-8) {
  z <- as.matrix(z)
  stopifnot(nrow(z) == length(y), length(e) == length(y), all(is.finite(z)))
  info <- apply(z, 2, function(v) length(v) > 1 && var(v) > 0)
  X <- cbind(1, z[, info, drop = FALSE])
  off <- log(e)
  b <- c(log(sum(y) / sum(e)), rep(0, ncol(X) - 1))
  ll <- function(b) { eta <- off + drop(X %*% b); sum(y * eta - exp(eta)) }
  cur <- ll(b); conv <- 0
  for (it in seq_len(maxit)) {
    m <- exp(off + drop(X %*% b))
    step <- tryCatch(drop(solve(crossprod(X, m * X), crossprod(X, y - m))), error = function(e) NULL)
    if (is.null(step) || !all(is.finite(step))) break
    s <- 1; nb <- b + step; nl <- ll(nb)
    while (!(is.finite(nl) && nl >= cur - 1e-10) && s > 1e-6) { s <- s / 2; nb <- b + s * step; nl <- ll(nb) }
    if (!(is.finite(nl) && nl >= cur - 1e-10)) break
    b <- nb; cur <- nl
    if (max(abs(s * step)) < tol) { conv <- 1; break }
  }
  beta <- rep(0, ncol(z)); beta[info] <- b[-1]
  list(mu0 = exp(b[[1]]), m = exp(off + drop(X %*% b)), X = X, beta = beta, converged = conv)
}

# fit_dispersion: the pipeline's dispersion estimator for one gene in one group, shared by the observed fits and every bootstrap and power-grid refit, so an
# observed value and the distribution it is compared against are measured identically. Counts follow y_i ~ NB(M_i, phi) with M_i = O_i mu: mu is a rate per
# unit offset, phi the dispersion of Var(y_i) = M_i + phi M_i^2 (the noise; larger is noisier) and alpha = 1 / phi the NB size, which behaves as burst
# frequency. Both methods take the ratio estimate mu = sum(y) / sum(O), free of phi.
#   "NB": phi maximizes the Cox-Reid adjusted profile likelihood (.cr_loglik()) over log(phi) on the search range, and phi = 0 (alpha = Inf) when that
#     maximum does not exceed the adjusted likelihood at zero by CR.INTERIOR.TOL, so the estimate is the maximum over phi >= 0; a search that returns no
#     finite maximum is restarted, and recorded as failed when every restart fails (Methods: Estimating mu and phi).
#   "weighted": the weighted method of moments of Methods Appendix C, which uses only the first two moments of the counts. With p_i = O_i / sum(O),
#     r_i = y_i - M_i, A_i = M_i (1 - p_i), B_i = M_i^2 (1 - 2 p_i) + p_i^2 sum(M^2) and h = sum(p^2), E[r_i^2] = A_i + phi B_i when mu is estimated from
#     the same counts. The intermediate estimate phi-check = sum(w_i (r_i^2 - A_i)) / sum(w_i B_i) uses the plug-in B_i, whose expectation is
#     (1 + 1 / sum(M) + phi h) B_i, so the estimate divides by that factor and solves for phi: phi-hat = (1 + 1 / sum(y)) phi-check / (1 - h phi-check).
#     The weights w_i = 1 / (1 + phi M_i)^2 minimize the variance of the moment estimate when the kurtosis is the same in every cell. Starting from
#     phi = 0, the weights are evaluated at the current estimate, phi-hat is updated and restricted to [0, exp(LOG.PHI.RANGE[2])], and the step is
#     repeated until the change is below WEIGHTED.TOL (1 + phi) or WEIGHTED.MAXIT steps. converged records which, iter the steps used, and disp_raw
#     keeps the last unrestricted value (signed; the upper end of the range when 1 - h phi-check is not positive).
# Every offset is the cell's observed library over D, a hybrid allele's the library of its own genome (Methods: Hybrid allele offsets). Given that library a
# count is binomial within it, so the allele offsets need no correction for the split of a cell's library between the genomes; the small finite-library bias
# that every group shares is reported (finite_library_floor()), not corrected.
# Base R only and RNG-free, so fork-safe.
# Returns a named numeric vector:
#   mu, disp (phi, 0 at the boundary), alpha = 1 / disp (Inf at 0),
#   disp_raw (the estimate before the truncation at zero: signed for "weighted", equal to disp for "NB", whose search runs over phi >= 0),
#   boundary (1 when disp = 0, a valid Poisson-limit estimate), converged (NB: 1 unless the fit failed; weighted: 1 when the iteration met WEIGHTED.TOL), iter (weighted only),
#   hit_range (1 when the NB maximum lies within 1e-3 of either end of the search range, NB only), interior (NB: 1 when the interior maximum exceeds the
#   adjusted likelihood at zero, 0 when phi = 0 is the global maximum) and restarted (NB: 1 when the search was restarted).
# The fit status of a group is failed (NA disp with counts present, or no counts), boundary (disp = 0, a zero from the rule or, for "weighted", from the
# truncation at zero) or fitted (disp > 0).
# NA mu and disp mean too few cells; mu = 0 and NA disp mean no counts; mu with NA disp is a failed fit.
#
# z (NB only) conditions the fit on cell state: one value per cell, or a cells x covariates matrix (Methods Appendix E: State-conditioned estimates). The mean is
# then log-linear in z (.pois_loglinear()), mu is the rate at z = 0, phi maximizes the Cox-Reid likelihood adjusted for every mean parameter (.cr_loglik() with
# the design matrix), and the estimate at zero is decided by the same comparison with the adjusted likelihood at zero. The output then also holds beta1,
# beta2, ... (the log mean per unit of each covariate) and mean_converged.
#
# cluster (NB only) gives the mean one level per cell cluster (Section 7.5: Cell-state clusters): one label per cell, and one dispersion phi_clust shared by
# the clusters. The mean of cluster k is its ratio estimate sum_k(y) / sum_k(O), the solution of the Poisson score equations of an indicator design, so it is free
# of phi as the ratio mean is; phi maximizes the Cox-Reid likelihood adjusted for all K cluster means (.cr_loglik() with the indicator design X, whose
# information X' W X is diagonal with entries sum_k m_i / (1 + phi m_i)); the comparison with phi = 0 and the restarts are those above. The cells of a cluster with no counts are left out: the cluster's mean is zero, its likelihood is one at
# every phi, and it carries no information on phi. One cluster is the intercept-only design, so the fit is the plain fit. mu is still the ratio mean of all
# cells, and the output adds n_clusters, the clusters with counts that entered the fit.
fit_dispersion <- function(counts, expo, method = c("NB", "weighted"), z = NULL, cluster = NULL) {
  method <- match.arg(method)
  if (!is.null(z)) {
    if (method != "NB") stop("a state covariate is supported by the NB estimator only")
    z <- as.matrix(z)
    stopifnot(is.numeric(z), nrow(z) == length(counts), all(is.finite(z)))
  }
  if (!is.null(cluster)) {
    if (method != "NB" || !is.null(z)) stop("cluster means are supported by the NB estimator alone, without a state covariate")
    stopifnot(length(cluster) == length(counts), !anyNA(cluster))
  }
  out <- c(mu = NA_real_, disp = NA_real_, alpha = NA_real_, disp_raw = NA_real_,
           boundary = NA_real_, converged = NA_real_, iter = NA_real_, hit_range = NA_real_, interior = NA_real_, restarted = NA_real_)
  if (!is.null(z)) out <- c(out, setNames(rep(NA_real_, ncol(z)), paste0("beta", seq_len(ncol(z)))), mean_converged = NA_real_)
  if (!is.null(cluster)) out <- c(out, n_clusters = NA_real_)
  keep <- is.finite(counts) & is.finite(expo) & expo > 0
  y <- counts[keep]; e <- expo[keep]
  if (length(y) < 2) return(out)

  mu_hat <- sum(y) / sum(e)
  out[["mu"]] <- mu_hat
  if (sum(y) == 0) { out[["mu"]] <- 0; return(out) }

  mu_i <- mu_hat * e
  X <- NULL
  if (!is.null(cluster)) {
    cl <- as.character(cluster[keep]); tot <- tapply(y, cl, sum)
    on <- cl %in% names(tot)[tot > 0]                                  # cells of the clusters with counts
    y <- y[on]; e <- e[on]; cl <- factor(cl[on])
    out[["n_clusters"]] <- nlevels(cl)
    if (length(y) < 2) return(out)
    mu_i <- as.vector(tapply(y, cl, sum) / tapply(e, cl, sum))[as.integer(cl)] * e
    if (nlevels(cl) > 1) X <- outer(as.integer(cl), seq_len(nlevels(cl)), "==") * 1   # the indicator design; one cluster keeps the intercept-only form
  }
  if (!is.null(z)) {
    pl <- .pois_loglinear(y, e, z[keep, , drop = FALSE])
    mu_i <- pl$m; X <- pl$X; out[["mu"]] <- pl$mu0
    out[paste0("beta", seq_len(ncol(z)))] <- pl$beta; out[["mean_converged"]] <- pl$converged
  }
  if (method == "NB") {
    ## The adjusted likelihood is maximized over log(phi) on the search range. When the search returns no finite maximum, it is restarted by bounded
    ## quasi-Newton steps from CR.RESTART.LOGPHI and from the moment estimate of Appendix C, and the best finite maximum is kept; a fit is failed only when
    ## every restart fails too. The estimate is then the larger of that maximum and the adjusted likelihood at zero (the Poisson log-likelihood minus
    ## 0.5 log sum M, .cr_loglik(0)): phi = 0 stands unless the interior maximum exceeds it by CR.INTERIOR.TOL, so a zero estimate is the global maximum
    ## over phi >= 0. A positive adjusted slope at zero always leaves an interior value above .cr_loglik(0), so this comparison alone sets the boundary.
    lrange <- LOG.PHI.RANGE
    ll <- .cr_loglik(y, mu_i, X)
    f_lp <- function(lp) ll(exp(lp))
    opt <- tryCatch(optimize(f_lp, lrange, maximum = TRUE), error = function(e) NULL)
    if (!is.null(opt) && is.finite(opt$objective)) opt <- list(par = opt$maximum, value = opt$objective)
    else {
      out[["restarted"]] <- 1
      mom <- tryCatch(fit_dispersion(y, e, "weighted")[["disp"]], error = function(e) NA_real_)
      starts <- unique(c(CR.RESTART.LOGPHI, if (is.finite(mom) && mom > 0) min(max(log(mom), lrange[1]), lrange[2])))
      fits <- lapply(starts, function(s) tryCatch(optim(s, f_lp, method = "L-BFGS-B", lower = lrange[1], upper = lrange[2], control = list(fnscale = -1)),
                                                  error = function(e) NULL))
      fits <- Filter(function(o) !is.null(o) && o$convergence == 0 && is.finite(o$value), fits)
      opt <- if (length(fits)) fits[[which.max(vapply(fits, `[[`, numeric(1), "value"))]] else NULL
    }
    if (is.null(opt)) { out[["converged"]] <- 0; return(out) }                   # no finite maximum after every restart: a failed fit
    l0 <- ll(0)
    interior <- opt$value > l0 + CR.INTERIOR.TOL * max(1, abs(l0))
    out[["interior"]] <- as.numeric(interior)
    out[["converged"]] <- 1
    if (interior) {
      est <- exp(opt$par)
      out[["hit_range"]] <- as.numeric(any(abs(opt$par - lrange) < 1e-3))
    } else {
      est <- 0; out[["hit_range"]] <- 0                                       # the global maximum sits on the boundary
    }
  } else {
    p  <- e / sum(e)
    A  <- mu_i * (1 - p)
    B  <- mu_i^2 * (1 - 2 * p) + p^2 * sum(mu_i^2)
    h  <- sum(p^2)
    r2 <- (y - mu_i)^2
    upper <- exp(LOG.PHI.RANGE[[2]])             # the largest phi the NB search allows
    phi <- 0; raw <- NA_real_; conv <- 0
    for (it in seq_len(WEIGHTED.MAXIT)) {
      w <- 1 / (1 + phi * mu_i)^2
      chk <- sum(w * (r2 - A)) / sum(w * B)
      raw <- if (is.finite(chk) && h * chk < 1) (1 + 1 / sum(y)) * chk / (1 - h * chk) else upper
      new <- min(max(raw, 0), upper)
      if (abs(new - phi) <= WEIGHTED.TOL * (1 + phi)) { phi <- new; conv <- 1; break }
      phi <- new
    }
    if (!is.finite(raw)) { out[["converged"]] <- 0; return(out) }
    out[c("converged", "iter")] <- c(conv, it)
    est <- min(raw, upper)
  }
  out[["disp_raw"]] <- est
  if (est <= 0) out[c("disp", "alpha", "boundary")] <- c(0, Inf, 1)
  else out[c("disp", "alpha", "boundary")] <- c(est, 1 / est, 0)
  out
}

# .fit_one: fit_dispersion(method = "NB") reduced to c(mu, disp, alpha), the form every bootstrap and power-grid refit uses (gene_boot.R, gene_cond.R,
# gene_pilot.R, power_grid.R); a top-level name that PSOCK workers export.
.fit_one <- function(counts, expo) fit_dispersion(counts, expo, "NB")[c("mu", "disp", "alpha")]

## fit_counts_offset: fit_dispersion() on every gene (row) of a genes x cells matrix against one shared exposure vector, as a per-gene table: DISP (phi),
## MU, MEAN_CT, N_EXPR, FANO and CV of a cell with offset 1 (the median library), BSIZE = MU * DISP (mean count per burst), and the fit's HIT_RANGE,
## BOUNDARY and CONVERGED. alpha = 1 / DISP behaves as burst frequency, so a log2 DISP contrast is the negative of the log2 alpha contrast. method is the
## estimator ("NB" or "weighted").
## cl is optional: NULL fits on one core; a PSOCK cluster from parallel::makeCluster() splits the genes into one chunk per worker, each chunk carrying all
## cells for its genes. A PSOCK worker starts with an empty workspace, so the functions the fit needs are sent to it here: fit_counts_offset() and
## everything it reaches are found from the code itself (codetools::findGlobals), so a new dependency of the fit reaches the workers without editing a
## list. Genes are fit independently, so chunks need no communication.
fit_counts_offset <- function(mat, exposure, cl = NULL, method = c("NB", "weighted")) {
  method <- match.arg(method)
  stopifnot(ncol(mat) == length(exposure))
  if (is.null(cl)) {
    f <- vapply(seq_len(nrow(mat)), function(i) {
      y <- mat[i, ]
      c(fit_dispersion(y, exposure, method)[c("mu", "disp", "hit_range", "boundary", "converged")], mean_ct = sum(y) / length(y), n_expr = sum(y > 0))
    }, numeric(7))
    mu <- f["mu", ]; disp <- f["disp", ]
    return(data.frame(DISP = disp, MU = mu, MEAN_CT = f["mean_ct", ], N_EXPR = f["n_expr", ], FANO = 1 + mu * disp, CV = sqrt(disp + 1 / mu),
                      BSIZE = mu * disp, HIT_RANGE = f["hit_range", ], BOUNDARY = f["boundary", ], CONVERGED = f["converged", ],
                      row.names = rownames(mat)))
  }
  needed <- character(); todo <- "fit_counts_offset"
  while (length(todo)) {
    f <- todo[1]; todo <- todo[-1]
    if (f %in% needed) next
    needed <- c(needed, f)
    obj <- get(f, envir = globalenv())
    if (is.function(obj)) todo <- c(todo, intersect(codetools::findGlobals(obj, merge = TRUE), ls(globalenv(), all.names = TRUE)))   # data objects (.NB.INFO) are exported as they are
  }
  chunk_id   <- cut(seq_len(nrow(mat)), length(cl), labels = FALSE)
  mat_chunks <- split.data.frame(mat, chunk_id)
  parallel::clusterExport(cl, needed, envir = globalenv())
  fit_chunks <- parallel::clusterMap(cl, fit_counts_offset, mat = mat_chunks, MoreArgs = list(exposure = exposure, method = method), SIMPLIFY = FALSE, USE.NAMES = FALSE)
  ## unname() before rbind() keeps the gene row names unprefixed by the chunk labels.
  do.call(rbind, unname(fit_chunks))
}

## gene_fit_status: the outcome of the dispersion fit for every gene of dataset g, one label per row of fits[[g]]. positive: a
## finite phi > 0. zero_boundary: phi = 0, a valid estimate at the Poisson limit. no_information: the gene has no counts in
## the dataset, so no dispersion exists. failed: counts exist but the fit returned no value. missing: no fit row or no count
## summary. The labels describe the fit alone; whether a mean is informative is decided by the information floors (mean count and detected cells).
gene_fit_status <- function(g, fits) {
  fit <- fits[[g]]
  out <- rep("positive", nrow(fit))
  out[is.finite(fit$DISP) & fit$DISP == 0] <- "zero_boundary"
  out[!is.finite(fit$DISP)] <- "failed"
  out[is.finite(fit$MEAN_CT) & fit$MEAN_CT == 0] <- "no_information"
  out[is.na(fit$MEAN_CT)] <- "missing"
  out
}

## var_ratio_gene: the cost of the ratio mean for gene g in one group (Methods: Estimating mu and phi). The ratio estimate mu-hat = sum(y) / sum(O) has variance
## sum M (1 + phi M) / (sum O)^2, and the NB maximum likelihood mean mu-tilde about mu^2 / sum(M / (1 + phi M)), so at the fitted M_i = O_i mu and phi
##   Var(mu-hat) / Var(mu-tilde) = sum M (1 + phi M) sum M / (1 + phi M) / (sum M)^2,
## at least one (Cauchy-Schwarz) and at most the cap N sum O^2 / (sum O)^2 = 1 + CV^2(O), the population CV of the group's offsets (the two sums run in the
## same direction in M). expo holds the group's offsets and fit its per-gene table (MU, DISP; for a hybrid allele its fit on the allele offsets). NA when the gene
## has no positive mean or no fitted phi; 1 at phi = 0.
var_ratio_gene <- function(g, expo, fit) {
  stopifnot(is.numeric(expo), all(is.finite(expo) & expo > 0), all(c("MU", "DISP") %in% names(fit)), length(g) == 1)
  M <- fit[g, "MU"] * expo; phi <- fit[g, "DISP"]
  if (!is.finite(phi) || !is.finite(fit[g, "MU"]) || fit[g, "MU"] <= 0) return(NA_real_)
  sum(M * (1 + phi * M)) * sum(M / (1 + phi * M)) / sum(M)^2
}

## ============================================================
## 5. CLUSTER ROUND TRIPS (every cluster job)
## ============================================================
## The main analysis packages a job's inputs in an .rda, the cluster script computes, and the main analysis loads the output and checks its key. The cluster
## scripts distribute their per-item work in chunks so the master can report progress.

## load_cluster_output: loads a cluster result into the caller's
## environment, with a message naming the script to run when the file
## is not there yet.
load_cluster_output <- function(path, script, envir = parent.frame()) {
  if (!file.exists(path))
    stop(sprintf("%s not found. Copy the new inputs to the cluster, run %s, copy the output back, then rerun this subsection.",
                 basename(path), script), call. = FALSE)
  invisible(load(path, envir = envir))
}

## check_cluster_key: confirms a cluster output was built from the inputs
## packaged in this session, the same safeguard score_promoters_nupop()
## applies to NuPoP coordinates.
check_cluster_key <- function(out_key, in_key, what, script) {
  if (!identical(out_key, in_key))
    stop(sprintf("%s was built from different inputs than those just packaged. Rerun %s with the new inputs.", what, script), call. = FALSE)
  invisible(TRUE)
}

## load_replicates: loads the outputs of a job array over seed replicates, one file <stem>_output_<k>of<K>.rda per array
## task k (seed replicate k, with its own draws), and returns the object `object` from each as a list in replicate
## order. Every replicate must have size(x) == expected, so a stale or mismatched output stops here, before it
## reaches downstream sections. Replicate 1 is the reported result; the others check seed adequacy.
load_replicates <- function(stem, object, n_rep, expected, size = nrow, script = paste0(stem, ".R"), dir = OUTPUT.DIR) {
  if (!is.numeric(n_rep) || length(n_rep) != 1 || n_rep < 1) stop("n_rep must be a positive integer")
  reps <- vector("list", n_rep)
  for (k in seq_len(n_rep)) {
    file <- sprintf("%s_output_%dof%d.rda", stem, k, n_rep)
    env <- new.env()
    load_cluster_output(file.path(dir, file), script, envir = env)
    reps[[k]] <- env[[object]]
    if (size(reps[[k]]) != expected)
      stop(sprintf("%s has size %d but %d is expected; rerun %s with the current inputs", file, size(reps[[k]]), expected, script), call. = FALSE)
  }
  reps
}

## par_chunks: fun applied to every element of items on the cluster cl, in chunks, so the master prints a progress line after each chunk to the job log
## while the workers are forked: about n_updates lines, each chunk holding at least one element per worker. Further arguments go to fun as in parLapply().
## Without fold the results come back as one list in the order of items; with fold, each chunk's results are folded into acc (acc <- fold(acc, results)) and
## dropped, so memory holds one chunk at a time, and the final acc is returned. unit names the elements in the progress lines.
par_chunks <- function(cl, items, fun, ..., unit = "items", n_updates = 40, fold = NULL, acc = NULL) {
  stopifnot(is.numeric(n_updates), length(n_updates) == 1, n_updates >= 1, is.null(fold) || is.function(fold))
  n <- length(items)
  chunks <- split(seq_len(n), ceiling(seq_len(n) / max(length(cl), ceiling(n / n_updates))))
  out <- vector("list", n); t0 <- Sys.time(); done <- 0
  for (ix in chunks) {
    r <- parallel::parLapply(cl, items[ix], fun, ...)
    if (is.null(fold)) out[ix] <- r else acc <- fold(acc, r)
    rm(r); invisible(gc(FALSE))
    done <- done + length(ix)
    el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    cat(sprintf("[%s] %d / %d %s (%.1f%%)  elapsed %.1f min  remaining %.1f min\n", format(Sys.time(), "%H:%M:%S"), done, n, unit, 100 * done / n, el,
                if (el > 0) (n - done) * el / done else NA_real_))
    flush.console()
  }
  if (is.null(fold)) out else acc
}

## ============================================================
## 6. INTERNAL PILOT AND THE CIS/TRANS PARTITIONS (Section 2.1, gene_pilot.R)
## ============================================================
## The hybrid cells are divided into cis and trans cells at the partition fraction chi set by the internal pilot (pilot_split_se_one(), gene_pilot.R): cis uses
## chi N_h hybrid cells; trans uses the other (1 - chi) N_h together with the parents, whose fixed variance term B the split cannot reduce. The pilot reads only
## variance components (A, B), never a cis or trans estimate, so chi is a design choice from nuisance parameters, the internal-pilot design of sample-size
## re-estimation.

# zero_fail_frac: the fraction of one group's resampled refits whose dispersion is zero or that failed (a non-finite estimate: no counts in the resample or a
# fit that did not converge), a failed refit counting as zero. The pilot uses it to keep the genes with no zero or failed replicate in any group
# (Methods: Statistical power). NA when there are no replicates.
zero_fail_frac <- function(x) if (length(x)) mean(!is.finite(x) | x == 0) else NA_real_

## pilot_split_se_one: one gene's bootstrap SEs of log mu, log phi, log kinetic balance and log burst size in the parents and the two hybrid alleles on all
## hybrid cells, from which analysis.R (Section 2.1) forms the hybrid term A and the parental term B of each partition fraction; the bootstrap covariance
## between the two hybrid alleles; and the fraction of replicates at a zero dispersion or failed in each dataset (zero_<dataset>, zero_fail_frac()), from
## which analysis.R decides which genes are resolved in every group for the pooled gamma of the dispersion, kinetic balance and burst size. HYB.SC and HYB.SE
## are refit on the SAME resampled cell indices in each replicate because the two alleles are measured in the same cells, each on its own genome's library
## offsets, as every allele fit and the bootstrap replicates of boot_contrasts_one() are. The RNG is seeded from a hash of
## the gene's own name, so each gene's draws depend only on its name and results are identical for any gene chunking or core count. The hash is a rolling
## polynomial over the character codes (h <- (131 * h + code) mod 2^31 - 1, a prime), so the order of the characters matters and the values spread over the
## 31-bit seed space; it runs in double precision, where every intermediate stays below 2^53 and is exact.
pilot_split_se_one <- function(g, B, expos, mats, seed) {
  stopifnot(is.character(g), length(g) == 1, nzchar(g), is.numeric(seed), length(seed) == 1, is.finite(seed),
            all(c("MIX.SC", "MIX.SE", "HYB.SC", "HYB.SE") %in% names(expos)), all(c("MIX.SC", "MIX.SE", "HYB.SC", "HYB.SE") %in% names(mats)))
  h <- 0
  for (code in utf8ToInt(g)) h <- (131 * h + code) %% 2147483647
  seed_g <- (seed + h) %% 2147483647
  grp <- c("MIX.SC", "MIX.SE", "HYB.SC", "HYB.SE")
  n.p.sc <- length(expos$MIX.SC); n.p.se <- length(expos$MIX.SE); n.h <- length(expos$HYB.SC)
  logmu <- matrix(NA_real_, B, length(grp), dimnames = list(NULL, grp))
  logphi <- logmu; phis <- logmu
  with_local_seed(seed_g, for (b in seq_len(B)) {
    ix <- list(MIX.SC = sample.int(n.p.sc, n.p.sc, replace = TRUE), MIX.SE = sample.int(n.p.se, n.p.se, replace = TRUE))
    ix$HYB.SC <- ix$HYB.SE <- sample.int(n.h, n.h, replace = TRUE)                # the two alleles share their resampled cells
    f  <- lapply(setNames(grp, grp), function(k) .fit_one(mats[[k]][g, ix[[k]]], expos[[k]][ix[[k]]]))   # each cell keeps its own offset
    mu <- vapply(f, `[[`, numeric(1), "mu"); ph <- vapply(f, `[[`, numeric(1), "disp")
    logmu[b, ]  <- ifelse(is.finite(mu) & mu > 0, log(mu), NA_real_)
    logphi[b, ] <- ifelse(is.finite(ph) & ph > 0, log(ph), NA_real_)
    phis[b, ]   <- ph                                                     # refitted phi; zero_fail_frac() below counts zeros and failures
  })
  ## log kinetic balance, log kappa = -log mu - 2 log phi (kappa = 1 / (mu phi^2)), and log burst size, log beta = log mu + log phi; NA when a refit has phi = 0
  L <- list(logmu = logmu, logdisp = logphi, logkbal = -logmu - 2 * logphi, logbsize = logmu + logphi)
  allele_cov <- function(m) {
    ok <- is.finite(m[, "HYB.SC"]) & is.finite(m[, "HYB.SE"])
    if (sum(ok) > 2) cov(m[ok, "HYB.SC"], m[ok, "HYB.SE"]) else NA_real_
  }
  se <- unlist(lapply(names(L), function(q) setNames(apply(L[[q]], 2, sd, na.rm = TRUE), paste0(grp, "_", q, "_se"))))
  cv <- setNames(vapply(L, allele_cov, numeric(1)), paste0("HYB_", names(L), "_cov"))
  zf <- setNames(apply(phis, 2, zero_fail_frac), paste0("zero_", grp))
  data.frame(gene = g, t(se), t(cv), t(zf), row.names = NULL, check.names = FALSE)
}

## chi_from_gamma: closed-form partition fraction chi = [(2 + gamma) - sqrt(gamma^2 + 4)] / (2 gamma) for the partition ratio gamma = B N_h / A.
## gamma -> 0 (parent term negligible) recovers the even split chi = 0.5, since there is then no asymmetry to correct for.
chi_from_gamma <- function(gamma) {
  out <- rep(0.5, length(gamma))
  ok <- is.finite(gamma) & abs(gamma) > 1e-8
  out[ok] <- ((2 + gamma[ok]) - sqrt(gamma[ok]^2 + 4)) / (2 * gamma[ok])
  out
}

## split_indices_by_depth: depth-matched split of depth-ordered hybrid cells at partition fraction chi (0 < chi <= 0.5).
## The c group takes round(chi * n) evenly spaced positions along the depth order and
## the t group takes the rest, so both groups span the full depth range (chi = 0.5 is
## strict every-other-cell alternation). Contiguous blocks of a depth-sorted order
## would confound the split with depth. Returns list(c, t) of cell positions.
split_indices_by_depth <- function(n, chi) {
  stopifnot(is.numeric(n), length(n) == 1, n >= 2, is.numeric(chi), length(chi) == 1, chi > 0, chi <= 0.5)
  n_c <- max(1, round(chi * n))
  c_pos <- unique(round(seq(1, n, length.out = n_c)))
  list(c = c_pos, t = setdiff(seq_len(n), c_pos))
}

## ============================================================
## 7. CONTRASTS: MODES, GROUPS, VALUES AND SIGNS (Section 2.3)
## ============================================================
## Every contrast is a weighted sum over its groups (.MODE.WEIGHTS) of the parents (MIX.SC, MIX.SE) and the hybrid alleles in the cis and trans cells of each
## partition. These definitions serve the observed fits, every bootstrap replicate, the moment estimator, the shifted values and the conditioned fits alike.

## Contrast definitions (Methods: Contrasts, Contrasts between groups, Derived comparisons). Every contrast is a weighted sum over the groups it uses, with
## weights lambda_r of +-1 or +-1/2 (.MODE.WEIGHTS). Each midpoint is taken on the scale of its contrast: on the log2 scale (means and dispersions) the per-genome
## hybrid and the midparent are geometric means, log2 x_H = (log2 x_Hc + log2 x_He) / 2, and on the raw scale (phi, alpha, beta, kappa) arithmetic means.
##   total    Pc +1, Pe -1                  the two parents (Delta_total = Delta_cis + Delta_trans)
##   cis      Hc +1, He -1                  the two hybrid alleles of the cis cells, which share one trans environment
##   trans    Pc +1, Pe -1, Hc -1, He +1    the parental ratio minus the hybrid allele ratio of the trans cells
##   mid      Hc +1/2, He +1/2, Pc -1/2, Pe -1/2   Delta_dom, the per-genome hybrid against the midparent
##   par_sc, par_se   Hc +1/2, He +1/2, P -1      Delta_H,Pc and Delta_H,Pe, the per-genome hybrid against one parent (= Delta_dom -+ Delta_total / 2)
##   inh_c, inh_e     Hc +1, Pc -1 / He +1, Pe -1  Delta_inh,c and Delta_inh,e, each hybrid allele against its own parent (= Delta_dom -+ Delta_trans / 2)
## Every contrast built on the hybrid alleles other than cis (trans, mid, par, inh) uses the trans cells of the partition of its quantity, so none shares cells
## with cis and the cis and trans errors stay uncorrelated by design (Methods: Notes, hybrid cells for Delta_dom).
##
## THE HYBRID ALLELES
## Every offset is a direct library-size factor (analysis.R Section 2): a parent's offset is its library over D, the median library of all cells, and each hybrid
## allele's offset is the library of its own genome over D, L_Hc / D and L_He / D (Methods: Hybrid allele offsets). A fitted allele mean is then a per-genome
## rate on the parents' scale with no rescaling; given its allele library a count is binomial within it, so no split correction enters. No fit of the summed counts enters
## a contrast; HYB.COMB and the allele fits of all hybrid cells (HYB.SC, HYB.SE) are fitted for reporting and for the expression covariate log2 mu_H only.
##
## The suffixed modes are internal: they are the reported modes computed from the partitions chosen to balance the power of each quantity (Methods: Separate
## partitions for each quantity): _n the dispersion partition (HYC.N / HYT.N, chi_disp, read through .DISP_SOURCE), _k the kinetic balance partition
## (HYC.K / HYT.K, chi_kbal, .KBAL_SOURCE) and _z the burst size partition (HYC.Z / HYT.Z, chi_bsize, .BSIZE_SOURCE); the unsuffixed modes use the mean partition
## (HYC / HYT, chi_mean). Kinetic balance and burst size take the mean and the dispersion from the same cells of their own partition.
.MODE.TEMPLATE <- list(
  cis    = list(g = c("HYC.SC", "HYC.SE"), w = c(1, -1)),
  trans  = list(g = c("MIX.SC", "MIX.SE", "HYT.SC", "HYT.SE"), w = c(1, -1, -1, 1)),
  mid    = list(g = c("HYT.SC", "HYT.SE", "MIX.SC", "MIX.SE"), w = c(0.5, 0.5, -0.5, -0.5)),
  par_sc = list(g = c("HYT.SC", "HYT.SE", "MIX.SC"), w = c(0.5, 0.5, -1)),
  par_se = list(g = c("HYT.SC", "HYT.SE", "MIX.SE"), w = c(0.5, 0.5, -1)),
  inh_c  = list(g = c("HYT.SC", "MIX.SC"), w = c(1, -1)),
  inh_e  = list(g = c("HYT.SE", "MIX.SE"), w = c(1, -1)),
  cmt    = list(g = c("HYC.SC", "HYC.SE", "MIX.SC", "MIX.SE", "HYT.SC", "HYT.SE"), w = c(1, -1, -1, 1, 1, -1)))

## cmt (cis minus trans) is the split contrast of the regulatory classification (classify_two_test()): genes with cis and trans of one sign are divided by
## whether cis and trans are equal, which compares cis (cis cells) with trans (parents and trans cells). It is not a reported mode (.OUT_MODES); its sign in a
## replicate comes from the product form over its six groups (.cmt_signs()).
## .MODE.WEIGHTS: the weights lambda_r of every mode, named by the groups they weigh: total, then every template mode in each partition, with the mode suffix
## of the partition (mean "", dispersion _n, kinetic balance _k, burst size _z) and the matching dataset suffix of its hybrid groups. .MODES: the groups of
## every mode.
.MODE.WEIGHTS <- local({
  part <- c("", "_n", "_k", "_z"); data_sfx <- c("", ".N", ".K", ".Z")
  w <- list(total = c(MIX.SC = 1, MIX.SE = -1))
  for (i in seq_along(part)) for (m in names(.MODE.TEMPLATE)) {
    g <- .MODE.TEMPLATE[[m]]$g
    w[[paste0(m, part[i])]] <- setNames(.MODE.TEMPLATE[[m]]$w, ifelse(startsWith(g, "HY"), paste0(g, data_sfx[i]), g))
  }
  w
})
.MODES <- lapply(.MODE.WEIGHTS, names)

## The reported modes, the columns of BURST.CONTRASTS; the suffixed modes are sources only.
.OUT_MODES <- c("total", "cis", "trans", "mid", "par_sc", "par_se", "inh_c", "inh_e")

## The modes that compare the hybrid with the parents (Methods: Dominance, Hybrid noise shift), whose dispersion contrasts the shared shift moves.
.DOM.MODES <- c("mid", "par_sc", "par_se", "inh_c", "inh_e")

## Which mode supplies the dispersion (noise axis) value of each reported mode: the dispersion partition for every mode on the hybrid alleles. mean_* uses the
## mode's own name (the mean partition, chi_mean).
.DISP_SOURCE <- setNames(c("total", paste0(.OUT_MODES[-1], "_n")), .OUT_MODES)

## Which mode supplies the mean and the dispersion of a kinetic balance contrast, from the same cells of the kinetic balance partition.
.KBAL_SOURCE <- setNames(c("total", paste0(.OUT_MODES[-1], "_k")), .OUT_MODES)

## Which mode supplies the mean and the dispersion of a burst size contrast, from the same cells of the burst size partition.
.BSIZE_SOURCE <- setNames(c("total", paste0(.OUT_MODES[-1], "_z")), .OUT_MODES)

## Maps each dataset to the draws-list element (see make_draws()) that resamples it. The eight hybrid
## keys (HYC, HYT, HYC.N, HYT.N, HYC.K, HYT.K, HYC.Z, HYT.Z) and HYB are built from the same resampled hybrid cell IDs, so every
## mode shares its resampled cells with every other mode that uses the same cells. HYB.COMB, the summed counts, is fitted for reporting only.
.DRAW.KEY <- c(MIX.SC = "MIX.SC", MIX.SE = "MIX.SE",
               HYC.SC = "HYC", HYC.SE = "HYC", HYT.SC = "HYT", HYT.SE = "HYT",
               HYC.SC.N = "HYC.N", HYC.SE.N = "HYC.N", HYT.SC.N = "HYT.N", HYT.SE.N = "HYT.N",
               HYC.SC.K = "HYC.K", HYC.SE.K = "HYC.K", HYT.SC.K = "HYT.K", HYT.SE.K = "HYT.K",
               HYC.SC.Z = "HYC.Z", HYC.SE.Z = "HYC.Z", HYT.SC.Z = "HYT.Z", HYT.SE.Z = "HYT.Z",
               HYB.COMB = "HYB", HYB.SC = "HYB", HYB.SE = "HYB")

## The datasets whose fits enter a contrast: every partition dataset of the parents and of the hybrid alleles. HYB.COMB (summed counts) and the allele fits of
## all hybrid cells (HYB.SC, HYB.SE) are fitted for reporting only.
.CONTRAST.GROUPS <- setdiff(names(.DRAW.KEY), c("HYB.COMB", "HYB.SC", "HYB.SE"))

## .NB.QUANTITIES: the tested NB quantities and whether their bootstrap replicates can be infinite (log2 quantities and raw alpha and kappa, at a zero mean or
## dispersion). .SHIFT.QUANTITIES: the quantities the shared shift moves (every dispersion-family quantity; the mean carries no shift), and the modes in which it
## moves each one: on the log2 scale the shift is the same in both alleles, so it cancels in cis and trans and moves only the contrasts of the hybrid with the
## parents (.DOM.MODES); on the raw scale it scales the allele values and moves every contrast that uses the hybrid.
.NB.QUANTITIES <- c(mean = TRUE, disp = TRUE, rdisp = FALSE, ralpha = TRUE, bsize = TRUE, rbsize = FALSE, kbal = TRUE, rkbal = TRUE)
.SHIFT.QUANTITIES <- list(disp = .DOM.MODES, rdisp = setdiff(.OUT_MODES, "total"), ralpha = setdiff(.OUT_MODES, "total"), bsize = .DOM.MODES,
                          rbsize = setdiff(.OUT_MODES, "total"), kbal = .DOM.MODES, rkbal = setdiff(.OUT_MODES, "total"))

## dom_col: the BURST.CONTRASTS column stem of quantity q in mode md after the shared shift: a<q>_<md> where the shift moves the contrast
## (.SHIFT.QUANTITIES), <q>_<md> otherwise.
dom_col <- function(q, md) if (md %in% .SHIFT.QUANTITIES[[q]]) paste0("a", q, "_", md) else paste0(q, "_", md)

## .contrast_value: the log2 contrast of one mode from a named list gv of per-group values (mean rates or dispersions): the weighted sum of the log2 group
## values (.MODE.WEIGHTS), so the per-genome hybrid and the midparent of the mid and par contrasts are geometric means on this scale, for the mean as for the
## dispersion. A zero value is -Inf on the log2 scale, which a bootstrap replicate keeps; the result is NaN where +Inf and -Inf meet.
.contrast_value <- function(mode, gv) sum(.MODE.WEIGHTS[[mode]] * log2(vapply(.MODES[[mode]], function(k) gv[[k]], numeric(1))))

## .contrast_raw: the raw (difference) contrast of the dispersion phi for one mode, the weighted sum of the group dispersions (arithmetic means for the per-genome
## hybrid and the midparent). A fitted phi = 0 is a valid input and gives a defined contrast; the caller supplies NA for a failed fit.
.contrast_raw <- function(mode, gv) {
  sum(.MODE.WEIGHTS[[mode]] * vapply(.MODES[[mode]], function(k) gv[[k]], numeric(1)))
}

## .disp_contrasts: the log2 and the raw contrast of phi for one mode from a named list gv of per-group phi, as c(log, raw). Both need a finite phi >= 0 in
## every group of the mode (.MODES), a zero phi being -Inf on the log2 scale (NA where +Inf and -Inf meet), and both are NA otherwise. Both come from the same
## phi values, which is how a bootstrap replicate or a point fit yields the two scales together.
.disp_contrasts <- function(mode, gv) {
  bf <- unlist(gv[.MODES[[mode]]])
  if (!all(is.finite(bf) & bf >= 0)) return(c(log = NA_real_, raw = NA_real_))
  lg <- .contrast_value(mode, gv)
  c(log = if (is.nan(lg)) NA_real_ else lg, raw = .contrast_raw(mode, gv))
}

## .mode_contrasts: every contrast of the given modes from named lists of fitted mean rates (gv_mu) and dispersions (gv_phi), as a matrix
## with the columns mean (log2), disp (log2, a fitted phi = 0 mapped to -Inf) and raw (the raw difference of phi). An entry is NA when a group it needs is not
## finite. The one definition of the contrasts for the observed fits and every bootstrap replicate (through .all_contrasts()).
.mode_contrasts <- function(gv_mu, gv_phi, modes = names(.MODES)) {
  out <- matrix(NA_real_, length(modes), 3, dimnames = list(modes, c("mean", "disp", "raw")))
  for (k in modes) {
    if (!all(.MODES[[k]] %in% names(gv_mu))) next
    v <- .contrast_value(k, gv_mu); if (!is.na(v)) out[k, "mean"] <- v      # a zero mean gives +-Inf; +Inf and -Inf together give NaN, left NA
    out[k, c("disp", "raw")] <- .disp_contrasts(k, gv_phi)
  }
  out
}

## .burst_q: the raw kinetic quantity of one group from its rate mu and dispersion phi, for finite mu >= 0 and phi >= 0 (NA otherwise). kind "alpha" is
## the burst frequency alpha = 1 / phi; "bsize" the burst size beta = mu phi (counts per burst), 0 at phi = 0; "kbal" the kinetic balance
## kappa = alpha / beta = 1 / (mu phi^2). alpha and kappa are infinite at phi = 0, which a bootstrap replicate keeps and the sign test reads.
.burst_q <- function(mu, phi, kind) {
  if (!is.finite(mu) || !is.finite(phi) || mu < 0 || phi < 0) return(NA_real_)
  switch(kind, alpha = 1 / phi, bsize = mu * phi, kbal = 1 / (mu * phi^2))
}

## .contrast_burst_raw: the raw (difference) contrast of burst frequency alpha, burst size or kinetic balance (kind "alpha", "bsize", "kbal") for reporting mode
## md (one of .OUT_MODES) from named lists of fitted mean rates (gv_mu) and dispersions (gv_phi). Each group's
## quantity uses its per-genome rate and its dispersion from the same cells: those of the noise partition for alpha (.DISP_SOURCE), the burst size partition
## (.BSIZE_SOURCE) or the kinetic balance partition (.KBAL_SOURCE) for cis and trans. The contrast is sum_r lambda_r x_r with the weights of the source mode
## (.MODE.WEIGHTS), so the per-genome hybrid value is the average of the allele values, alpha_H = (alpha_Hc + alpha_He) / 2, beta_H = (mu_Hc phi_Hc +
## mu_He phi_He) / 2, kappa_H = (kappa_Hc + kappa_He) / 2, and the midparent the average of the parents. An infinite group value (alpha or kappa at phi = 0)
## gives +-Inf by the sign of its weight, NaN when both signs meet.
.contrast_burst_raw <- function(md, gv_mu, gv_phi, kind) {
  smd <- switch(kind, alpha = .DISP_SOURCE[[md]], bsize = .BSIZE_SOURCE[[md]], kbal = .KBAL_SOURCE[[md]])
  q <- vapply(.MODES[[smd]], function(k) .burst_q(gv_mu[[k]], gv_phi[[k]], kind), numeric(1))
  sum(.MODE.WEIGHTS[[smd]] * q)
}

## .all_contrasts: every quantity of .NB.QUANTITIES in every reporting mode from named lists of per-group mean rates (gv_mu) and dispersions (gv_phi), as one
## named vector with entries <quantity>_<mode>. The mean comes from the mode's own (mean) partition, the dispersion and raw alpha from the noise partition
## (.DISP_SOURCE), burst size from the burst size partition (.BSIZE_SOURCE) and kinetic balance from the kinetic balance partition (.KBAL_SOURCE). On the log2
## scale log2 beta = log2 mu + log2 phi and log2 kappa = -log2 mu - 2 log2 phi, so their contrasts are sums of the mean and dispersion contrasts of their own
## partition. The one definition of every contrast for the observed fits, each bootstrap replicate, the moment estimator, the shifted values and the conditioned fits.
.all_contrasts <- function(gv_mu, gv_phi) {
  mc <- .mode_contrasts(gv_mu, gv_phi)
  out <- numeric(0)
  for (md in .OUT_MODES) {
    smd <- .DISP_SOURCE[[md]]; kmd <- .KBAL_SOURCE[[md]]; zmd <- .BSIZE_SOURCE[[md]]
    out[paste0(names(.NB.QUANTITIES), "_", md)] <- c(
      mc[md, "mean"], mc[smd, "disp"], mc[smd, "raw"], .contrast_burst_raw(md, gv_mu, gv_phi, "alpha"),
      mc[zmd, "mean"] + mc[zmd, "disp"], .contrast_burst_raw(md, gv_mu, gv_phi, "bsize"),
      -mc[kmd, "mean"] - 2 * mc[kmd, "disp"], .contrast_burst_raw(md, gv_mu, gv_phi, "kbal"))
  }
  out
}

## .ALL.CONTRAST.NAMES: the entries of .all_contrasts(), in order.
.ALL.CONTRAST.NAMES <- as.vector(t(outer(.OUT_MODES, names(.NB.QUANTITIES), function(md, q) paste0(q, "_", md))))

## .prod_sign: the side of zero of one log2 contrast, read from products of the fitted group values (Methods: Failed and zero refits). A log2 contrast is a
## weighted sum sum_r lambda_r log2 x_r with weights of +-1 or +-1/2; doubling the weights clears the halves, so the contrast is positive exactly when
## prod_{lambda_r > 0} x_r^(2 lambda_r) > prod_{lambda_r < 0} x_r^(-2 lambda_r). The comparison stays defined when a group is zero: a zero factor makes its side
## zero, and the contrast takes the sign of the other side; when both sides are zero the replicate is undefined (NA). Each side is formed as the sum of the
## logarithms of its factors (-Inf for a zero factor), the same comparison of products without underflow. The shared shift enters through the group values
## (the hybrid allele values are divided by 2 raised to the shift of their quantity before the call), so the shifted comparison is the product form with
## Xi^2 on the parental side (Delta_dom of phi: phi_Hc phi_He > Xi^2 phi_Pc phi_Pe). x holds the group values in the order of .MODES[[mode]]; a value
## that is missing or negative leaves the sign undefined.
.prod_sign <- function(mode, x) {
  w <- .MODE.WEIGHTS[[mode]]
  if (anyNA(x) || any(x < 0)) return(NA_real_)
  lx <- ifelse(x == 0, -Inf, log(x))
  lp <- sum(2 * w[w > 0] * lx[w > 0]); ln <- sum(-2 * w[w < 0] * lx[w < 0])
  if (lp == -Inf && ln == -Inf) NA_real_ else sign(lp - ln)
}

## .group_values: f(mu, phi) of every group of one mode, in the order of .MODES[[mode]], from named lists of per-group means and dispersions; the group values
## the product-form signs read (.all_signs(), .cmt_signs()).
.group_values <- function(mode, gv_mu, gv_phi, f) vapply(.MODES[[mode]], function(k) f(gv_mu[[k]], gv_phi[[k]]), numeric(1))

## .all_signs: the side of zero of every contrast of .all_contrasts() (vals), as -1, 0, 1 or NA (undefined), from the same group values. The log2 quantities
## take the product form (.prod_sign()) on the group values of their source partition: the mean on mu, the dispersion on phi, the burst size on beta = mu phi,
## and the kinetic balance on u = mu phi^2 with the sign reversed, since kappa = 1 / u (u stays finite where kappa is infinite). Log2 alpha is the dispersion
## with its sign reversed and is not tested separately. The raw quantities are differences of the group values, whose sign is read directly (+-Inf for alpha
## and kappa at phi = 0, NaN undefined).
.all_signs <- function(gv_mu, gv_phi, vals) {
  sg <- setNames(sign(vals), names(vals)); sg[is.nan(vals) | is.na(vals)] <- NA_real_
  for (md in .OUT_MODES) {
    smd <- .DISP_SOURCE[[md]]; kmd <- .KBAL_SOURCE[[md]]; zmd <- .BSIZE_SOURCE[[md]]
    sg[[paste0("mean_", md)]]  <- .prod_sign(md, .group_values(md, gv_mu, gv_phi, function(m, p) m))
    sg[[paste0("disp_", md)]]  <- .prod_sign(smd, .group_values(smd, gv_mu, gv_phi, function(m, p) p))
    sg[[paste0("bsize_", md)]] <- .prod_sign(zmd, .group_values(zmd, gv_mu, gv_phi, function(m, p) m * p))
    sg[[paste0("kbal_", md)]]  <- -.prod_sign(kmd, .group_values(kmd, gv_mu, gv_phi, function(m, p) m * p^2))
  }
  sg
}

## .CLASS.QUANTITIES: the log2 quantities that are classified (Section 3) and get equivalence p-values (_pe) against the margin of each (CLASS.MARGIN). .CMT.SOURCE:
## the source mode of the cis minus trans contrast of each NB quantity, from the partition of the quantity (cis and trans of disp, bsize and kbal come from
## their own partitions, .DISP_SOURCE, .BSIZE_SOURCE, .KBAL_SOURCE).
.CLASS.QUANTITIES <- c("mean", "disp", "bsize", "kbal", "mdisp")
.CMT.SOURCE <- c(mean = "cmt", disp = "cmt_n", bsize = "cmt_z", kbal = "cmt_k")

## .cmt_signs: the side of zero of the cis minus trans contrast of each classified NB quantity in one replicate, from the product form over its six groups
## of its source mode (.CMT.SOURCE; .prod_sign(), as .all_signs() does for the reported modes): the mean on mu, the dispersion on phi, the burst size on
## mu phi and the kinetic balance on mu phi^2 with the sign reversed.
.cmt_signs <- function(gv_mu, gv_phi) {
  src <- .CMT.SOURCE
  c(mean  = .prod_sign(src[["mean"]],  .group_values(src[["mean"]],  gv_mu, gv_phi, function(m, p) m)),
    disp  = .prod_sign(src[["disp"]],  .group_values(src[["disp"]],  gv_mu, gv_phi, function(m, p) p)),
    bsize = .prod_sign(src[["bsize"]], .group_values(src[["bsize"]], gv_mu, gv_phi, function(m, p) m * p)),
    kbal  = -.prod_sign(src[["kbal"]], .group_values(src[["kbal"]],  gv_mu, gv_phi, function(m, p) m * p^2)))
}

## ============================================================
## 8. BOOTSTRAP DRAWS, SUMMARIES AND TESTS (Section 2.3)
## ============================================================
## The draws that every bootstrap shares, the percentile summary of a contrast's replicates, the sign and equivalence tests, the definition gates of the
## observed fits and the degree of dominance.

## Bootstrap draws. Every replicate is one draw: it resamples the cells of each parent with replacement (MIX.SC, MIX.SE) and the undivided hybrid cells once
## (HYB), and each resampled hybrid cell keeps the cis and trans membership of the cell it copied in every partition (Methods: Tests of contrasts). Every hybrid
## dataset of a draw is therefore built from the same resampled cell IDs: the cis side of a partition holds the copies of its cis cells, the trans side the
## copies of the rest. The SC and SE alleles of a cell stay paired (one index vector serves both), the overlaps between the partitions are kept, and the size of
## each side varies from draw to draw as it would in a new sample of hybrid cells.
##
## A draw plan (make_draw_plan()) holds the cell counts, the partition memberships, a base seed and the number of draws B. Draw b of a plan (plan_draw()) is
## drawn from its own seed, base * DRAW.SEED.STRIDE + b, so it depends only on (base, b): the same draw serves every gene and every job that reads the plan,
## a job draws its indices itself before it fits anything, and a staged bootstrap of 100,000 replicates needs no pre-drawn index file. Each seed opens its own
## stream through with_local_seed(), so draws are independent of any RNG use inside the fitting code. Plans with different base seeds give fresh replicates:
## for B below DRAW.SEED.STRIDE no two (base, b) pairs share a seed.
##
## splits is a named list of the hybrid-cell positions (columns of HYB.SC) of the cis side of each partition: HYC (mean, chi_mean), HYC.N (dispersion, chi_disp),
## HYC.K (kinetic balance, chi_kbal) and HYC.Z (burst size, chi_bsize). Each returned hybrid index vector gives positions within its own dataset's columns (the
## cis cells in increasing position, as split_indices_by_depth() returns them, and the trans cells likewise), the layout boot_contrasts_one() expects; HYB
## indexes the full hybrid column order.
DRAW.SEED.STRIDE <- 100003     # larger than any B, and base * stride + B stays below 2^31 for base seeds up to about 21,000
make_draw_plan <- function(ncells, B, seed, splits) {
  n_h <- ncells[["HYB.COMB"]]
  stopifnot(is.numeric(B), length(B) == 1, B >= 1, B < DRAW.SEED.STRIDE, is.numeric(seed), length(seed) == 1, seed >= 0,
            (seed + 1) * DRAW.SEED.STRIDE < 2^31 - 1, is.list(splits), length(splits) >= 1, all(startsWith(names(splits), "HYC")),
            all(vapply(splits, function(x) is.numeric(x) && !anyDuplicated(x) && all(x %in% seq_len(n_h)) && length(x) < n_h, logical(1))))
  ## Group membership in the dataset's own column order (the order the splits were cut in)
  members <- list()
  for (k in names(splits)) { members[[k]] <- sort(splits[[k]]); members[[sub("^HYC", "HYT", k)]] <- setdiff(seq_len(n_h), splits[[k]]) }
  structure(list(ncells = ncells[c("MIX.SC", "MIX.SE", "HYB.COMB")], members = members, seed = seed, B = as.integer(B)), class = "draw_plan")
}

## plan_draw: draw b of a draw plan (see above), a list of index vectors named by draw key (.DRAW.KEY).
plan_draw <- function(plan, b) {
  stopifnot(inherits(plan, "draw_plan"), length(b) == 1, b >= 1, b <= plan$B)
  n_h <- plan$ncells[["HYB.COMB"]]
  with_local_seed(plan$seed * DRAW.SEED.STRIDE + b, {
    hi <- sample.int(n_h, n_h, replace = TRUE)
    d <- list(MIX.SC = sample.int(plan$ncells[["MIX.SC"]], plan$ncells[["MIX.SC"]], replace = TRUE),
              MIX.SE = sample.int(plan$ncells[["MIX.SE"]], plan$ncells[["MIX.SE"]], replace = TRUE))
    for (k in names(plan$members)) { m <- match(hi, plan$members[[k]]); d[[k]] <- m[!is.na(m)] }
    d$HYB <- hi
    d
  })
}

## make_draws: every draw of a plan as a list, for the jobs that read pre-drawn indices (gene_cond.R, the checks). The draws equal those of plan_draw() on the
## same plan, so gene_cond.R conditions on exactly the replicates of the first bootstrap stage.
make_draws <- function(ncells, B, seed = 1, splits) {
  plan <- make_draw_plan(ncells, B, seed, splits)
  lapply(seq_len(B), plan_draw, plan = plan)
}

## .boot_summary: the standard error and the 95% percentile interval of a vector of bootstrap draws (Methods: Tests of contrasts). With inf = TRUE (the
## log2 quantities and raw alpha and kappa) a draw at a zero mean or dispersion arrives as -Inf or +Inf and is kept, and an undefined draw (NaN or NA: +Inf and
## -Inf in one contrast) counts as -Inf for the lower percentile and +Inf for the upper, so an interval has no finite bound when its undefined draws outnumber
## either of its tails. The bounds are the 2.5% and 97.5% percentiles (type 1, which does not interpolate across an infinite value) and may be one-sided or
## unbounded; the SE is the interquantile range divided by 3.92 (twice the 97.5% normal quantile), infinite when a bound is. With inf = FALSE the draws are
## finite but for undefined ones, which take the same tail rule, and the SE is the SD of the finite draws. Returns c(se, lo, hi), NA with fewer than three draws.
.boot_summary <- function(x, inf = TRUE) {
  out <- c(se = NA_real_, lo = NA_real_, hi = NA_real_)
  if (length(x) < 3) return(out)
  u <- is.na(x)
  out[["lo"]] <- quantile(replace(x, u, -Inf), 0.025, type = 1, names = FALSE)
  out[["hi"]] <- quantile(replace(x, u, Inf), 0.975, type = 1, names = FALSE)
  fin <- x[is.finite(x)]
  out[["se"]] <- if (inf) { if (is.finite(out[["lo"]]) && is.finite(out[["hi"]])) (out[["hi"]] - out[["lo"]]) / 3.92 else Inf } else if (length(fin) > 2) sd(fin) else NA_real_
  out
}

## .boot_p: the bootstrap p-value from the null-side count n0 of B replicates, min(1, scale (1 + n0) / (1 + B)): scale 2 for the sign test (two-sided), 1 for
## the equivalence test (two one-sided tests at one level). .mc_unsettled() reads n0 back from p by its inverse.
.boot_p <- function(n0, B, scale) pmin(1, scale * (1 + n0) / (1 + B))

## sign_boot_p: the p-value of the bootstrap sign test (Methods: Tests of contrasts) from the B bootstrap replicates x of one contrast and the sign s of its
## observed value. n0 counts the replicates on the null side of zero: at or below zero for a positive observed contrast, at or above for a negative one.
## A replicate exactly at zero and an undefined replicate (NaN or NA: +Inf and -Inf in one contrast, or 0/0) count on the null side, and
## p = min(1, 2 (1 + n0) / (1 + B)) with B every replicate. ties = "split" is the comparison variant of the P1 check only: undefined replicates are
## dropped and a tie counts one half. An observed sign of zero or NA gives p = 1.
sign_boot_p <- function(x, s, ties = c("null", "split")) {
  ties <- match.arg(ties)
  if (!is.finite(s) || s == 0) return(1)
  if (ties == "null") return(.boot_p(sum(is.na(x) | x * s <= 0), length(x), 2))
  x <- x[!is.na(x)]
  if (!length(x)) return(1)
  .boot_p(sum(x * s < 0) + 0.5 * sum(x == 0), length(x), 2)
}

## equiv_boot_p: the p-value of the bootstrap equivalence test of one contrast against the margin delta from its B replicates x: two one-sided tests
## (Schuirmann 1987, https://doi.org/10.1007/BF01068419), each the sign test moved from zero to a bound. n0 counts the replicates on the null side of the
## binding bound, at or above delta or at or below -delta, whichever count is larger; an infinite replicate lies beyond the bound of its side and an undefined
## replicate (NA) counts on the null side of both. p = min(1, (1 + n0) / (1 + B)): the contrast is equivalent to zero when both one-sided tests reject at the
## level, so no factor 2 enters. Classes use it to split the outcomes of the sign test (classify_two_test()).
equiv_boot_p <- function(x, delta) {
  stopifnot(is.numeric(delta), length(delta) == 1, is.finite(delta), delta > 0)
  if (!length(x)) return(NA_real_)
  u <- is.na(x)
  .boot_p(max(sum(u | x >= delta), sum(u | x <= -delta)), length(x), 1)
}

## .QUANTITY.GATE: the definition flags (scale_mode, see apply_gate()) that every quantity needs from the observed fits (Methods: Tests of contrasts).
## mean needs informative means; the log2 dispersion quantities and raw alpha a fitted phi > 0 in every group of the noise source; raw phi a fitted
## phi >= 0; burst size and kinetic balance informative means and phi > 0 in every group of their own source mode (raw burst size phi >= 0, since
## beta = mu phi is defined at zero; raw kappa phi > 0, since it is infinite at zero). A failed observed fit fails every flag of the groups it enters. The moment
## estimates (w<quantity>) and the shifted contrasts (a<quantity>) need the flags of their quantity, and mdisp the flag of the log2 dispersion.
.QUANTITY.GATE <- local({
  base <- list(mean = "mean", disp = "log", rdisp = "raw", ralpha = "log", bsize = "bsize", rbsize = "rbsize", kbal = "kbal", rkbal = "kbal")
  c(base, setNames(base[-1], paste0("w", names(base)[-1])), setNames(base[-1], paste0("a", names(base)[-1])), list(mdisp = "log"))
})

## apply_gate: sets to NA every output of a gene whose contrast is not defined. out is the list of one gene's columns (boot_contrasts_one() or
## cond_contrasts_one()) and gate a named logical vector with one entry per scale_mode (scale one of mean, raw, log, bsize, rbsize, kbal, mode one of
## .OUT_MODES): TRUE when the fits of every group the contrast uses define it (analysis.R Section 2.3). A column belongs to a quantity and a mode by its prefix
## <quantity>_<mode>_, so the estimate, SE, interval and p-value of an undefined contrast all go. NULL gate leaves the outputs alone.
## map gives the flag of each quantity prefix: .QUANTITY.GATE for the main outputs, .COND.GATE for the state-conditioned layer.
apply_gate <- function(out, gate, map = .QUANTITY.GATE) {
  if (is.null(gate)) return(out)
  nm <- names(out)
  for (q in names(map)) for (md in .OUT_MODES) {
    if (!isTRUE(gate[paste0(map[[q]], "_", md)])) {                     # a missing flag or NA gates the contrast too
      hit <- startsWith(nm, paste0(q, "_", md, "_"))
      for (k in nm[hit]) out[[k]] <- NA_real_
    }
  }
  out
}

## .MARGIN.SENS: the multiples of the margin at which every equivalence test is also stored (_pe_lo, _pe_hi), so the classes can be rebuilt locally at a
## smaller and a larger margin (Section 3, CLASS.COUNTS.MARGIN): for phi about log2(1.11) and log2(1.23) beside log2(1.15). Only the main margin decides
## staging, so the sensitivity classes may rest on fewer replicates where a split is close to its cutoff.
.MARGIN.SENS <- c(lo = 0.75, hi = 1.5)

## .ratio_k: the degree of dominance of each replicate, k = 2 Delta_dom / Delta_ref (Methods: Dominance). A finite Delta_dom over an infinite Delta_ref gives 0,
## an infinite Delta_dom over a finite Delta_ref an infinite k with the sign of the quotient, and two infinities, a zero denominator or an undefined contrast an
## undefined replicate (NA).
.ratio_k <- function(xd, xr) {
  k <- ifelse(is.finite(xd) & is.infinite(xr), 0, 2 * xd / xr)
  k[is.na(xd) | is.na(xr) | xr == 0 | (is.infinite(xd) & is.infinite(xr))] <- NA_real_
  k
}

## .ratio_cdf: the degree of dominance k = 2 Delta_dom / Delta_ref, with Delta_ref the total contrast (k) or the trans contrast (k_trans), from the observed
## estimates (dom, ref) and their bootstrap replicates (xd, xr) under the rules of .ratio_k(). An undefined replicate counts as -Inf for the lower percentile and
## +Inf for the upper, as in .boot_summary(). Returns the estimate, the 95% percentile interval, the number of replicates n, the number undefined n_undef, and
## at the three reference values c = -1 (Pe), 0 (midparent) and 1 (Pc) F(c) = Pr(k <= c) with undefined replicates counted (the lower tail) and
## G(c) = Pr(k < c) without them (the upper tail). The percentile interval at any level 1 - a then contains c when F(c) >= a / 2 and G(c) < 1 - a / 2, lies
## above c when F(c) < a / 2 and below c when G(c) >= 1 - a / 2. k is a descriptor, for genes and for co-expression pairs alike.
.ratio_cdf <- function(dom, ref, xd, xr) {
  out <- c(est = NA_real_, lo = NA_real_, hi = NA_real_, n = 0, n_undef = 0, Fm1 = NA_real_, F0 = NA_real_, F1 = NA_real_, Gm1 = NA_real_, G0 = NA_real_, G1 = NA_real_)
  k0 <- .ratio_k(dom, ref)
  if (!is.finite(k0)) return(out)
  k <- .ratio_k(xd, xr); cnt <- .ratio_counts(k)[1, ]
  out[["est"]] <- k0; out[["n"]] <- length(k); out[["n_undef"]] <- cnt[["n_undef"]]
  if (length(k) < 3) return(out)
  s <- .boot_summary(k, TRUE); out[c("lo", "hi")] <- s[c("lo", "hi")]
  cc <- c("Fm1", "F0", "F1", "Gm1", "G0", "G1"); out[cc] <- cnt[cc] / length(k)
  out
}

## .ratio_counts: the counts of the bootstrap distribution of k (replicates in rows, one column per gene or pair) at the reference values -1 (Pe),
## 0 (midparent) and 1 (Pc): n, n_undef, and Fm1, F0, F1 (at or below c, undefined replicates counted: the lower tail) and Gm1, G0, G1 (below c, undefined
## not counted: the upper tail). Shared by .ratio_cdf() (genes) and coexpr_acc_fold() (pairs, folded over chunks of replicates).
.ratio_counts <- function(k) {
  k <- as.matrix(k); u <- is.na(k)
  cbind(n = nrow(k), n_undef = colSums(u), Fm1 = colSums(u | k <= -1), F0 = colSums(u | k <= 0), F1 = colSums(u | k <= 1),
        Gm1 = colSums(!u & k < -1), G0 = colSums(!u & k < 0), G1 = colSums(!u & k < 1))
}

## ============================================================
## 9. MEAN-ADJUSTED DISPERSION (Section 2.3, supplement)
## ============================================================
## mdisp: log2 phi minus a trend of log2 phi in log2 mu fitted once for each group (Methods: Mean-adjusted dispersion).

## .SUPP.QUANTITIES: classified quantities reported as a supplement. Their tests do not decide how many replicates a gene receives (stage_unsettled()).
## mdisp is the mean-adjusted dispersion, log2 phi minus a trend of log2 phi in log2 mu fitted once for each group (mdisp_trend_fit(), .trend_adjust()).
.SUPP.QUANTITIES <- "mdisp"

## .trend_group: the group of a contrast dataset for the mean-adjusted dispersion: Pc and Pe the parents, Hc and He every dataset of that hybrid allele.
.trend_group <- function(grp) if (grp == "MIX.SC") "Pc" else if (grp == "MIX.SE") "Pe" else if (grepl(".SC", grp, fixed = TRUE)) "Hc" else "He"

## .trend_adjust: the dispersions of one replicate divided by 2^trend, the group's fitted log2 phi at the group's own log2 mu (linear interpolation on the
## trend's grid, held at its ends), so that log2 of the result is the residual of log2 phi from its group's trend. A zero dispersion stays zero; a zero mean
## takes the trend's lower end. Used for the observed fits and every replicate (boot_contrasts_one(trend = )).
.trend_adjust <- function(gv_mu, gv_phi, trend) {
  setNames(lapply(names(gv_phi), function(k) {
    tr <- trend[[.trend_group(k)]]; x <- suppressWarnings(log2(gv_mu[[k]]))
    if (!is.finite(x)) x <- if (is.na(x)) NA_real_ else min(tr$x)
    gv_phi[[k]] / 2^approx(tr$x, tr$y, xout = x, rule = 2)$y }), names(gv_phi))
}

## mdisp_trend_fit: the trend of log2 phi in log2 mu across genes in one group (fit: a CONTRAST.FITS table with MU and DISP), from the genes with phi > 0, by
## robust local quadratic regression (loess, family "symmetric", span), returned as its values on an evenly spaced grid of n_grid points over the genes' range
## of log2 mu (list(x, y)), which .trend_adjust() interpolates and holds at its ends. Fitted once on the observed fits of each group and held fixed in every
## replicate, so the residual of a contrast is the contrast of the residuals and the intervals treat the trend as known. Each group has its own trend, so any
## rise of the trend shared by the hybrid alleles is removed with it (Methods: Mean-adjusted dispersion).
mdisp_trend_fit <- function(fit, span = 0.5, n_grid = 200) {
  stopifnot(all(c("MU", "DISP") %in% names(fit)), is.numeric(span), span > 0, span <= 1, n_grid >= 10)
  ok <- is.finite(fit$MU) & fit$MU > 0 & is.finite(fit$DISP) & fit$DISP > 0
  stopifnot("too few genes with phi > 0 for the trend" = sum(ok) >= 50)
  x <- log2(fit$MU[ok]); y <- log2(fit$DISP[ok])
  lo <- stats::loess(y ~ x, span = span, degree = 2, family = "symmetric")
  gx <- seq(min(x), max(x), length.out = n_grid)
  list(x = gx, y = as.vector(predict(lo, data.frame(x = gx))))
}

## ============================================================
## 10. PER-GENE BOOTSTRAP OF CONTRASTS (Section 2.3, gene_boot.R)
## ============================================================

## .MDCOR.MODES: the contrasts whose mean and dispersion errors boot_contrasts_one() correlates on shared cells (mdcor_<mode>): cis and trans in the mean
## (chi_mu), dispersion (chi_phi, _n), kinetic balance (chi_kappa, _k) and burst size (chi_beta, _z) partitions, each mode's mean and dispersion fitted on the
## same cells. The parental contrast (total) uses the parents alone in every partition, and its correlation is cor_total.
.MDCOR.MODES <- c("cis", "trans", "cis_n", "trans_n", "cis_k", "trans_k", "cis_z", "trans_z")

## .scale_hyb: the shared shift applied to a named list of per-group dispersions: every hybrid-allele value divided by 2^log2_xi, the parents unchanged.
.scale_hyb <- function(gv, log2_xi) {
  h <- startsWith(names(gv), "HY")
  gv[h] <- lapply(gv[h], function(v) v * 2^(-log2_xi))
  gv
}

## .ratio_mean: the ratio estimate of a group's mean rate, sum(y) / sum(O) over the cells with a positive offset, as fit_dispersion() computes it (NA with fewer
## than two cells, 0 when every count is zero). The mean family of the staged bootstrap refits means alone with it, since the mean needs no dispersion fit.
.ratio_mean <- function(y, e) { k <- is.finite(y) & is.finite(e) & e > 0; if (sum(k) < 2) NA_real_ else sum(y[k]) / sum(e[k]) }

## fit_group_values: gene g's fitted values in every group of fits (a list of per-group data frames with MU and DISP columns): lists named by group holding
## mu and disp (phi).
fit_group_values <- function(fits, g) list(mu = lapply(fits, function(f) f[g, "MU"]), disp = lapply(fits, function(f) f[g, "DISP"]))

## boot_contrasts_one: one gene's bootstrap contrasts and sign-test p-values across all modes (the unit of work a cluster worker does). draws is a draw plan
## (make_draw_plan(): draw b is drawn from its own seed when it is used) or a list of pre-drawn index sets (make_draws()); either way the indices of a replicate
## are fixed before any fit, so replicates are independent: each replicate resamples each parent's cells and the undivided hybrid cells once, every hybrid cell
## keeping its cis, trans and partition memberships and its own offset in each dataset. Every replicate refits every group with the observed estimators and
## rebuilds every contrast from them (.all_contrasts()). A failed refit counts as a zero dispersion, because fits fail mainly where counts are low and the
## noise is near the Poisson limit. A zero mean or dispersion is -Inf on the log2 scale in its group, so a log2 replicate is +-Inf with the side set by the
## group's weight lambda_r, and NaN (undefined) when both signs meet; raw alpha = 1 / phi and kappa = 1 / (mu phi^2) are infinite at phi = 0. Every replicate
## stays in the draws: the intervals are percentile intervals of the log2 or raw replicate values, one-sided or unbounded where infinite replicates reach a tail
## (.boot_summary()). The p-value is the bootstrap sign test (sign_boot_p()) on the side of zero of each replicate, read from products of the fitted values
## (.all_signs()), which stays defined at a zero fit; an undefined replicate and an exact tie count on the null side. Quantities: mean (log2), disp (log2
## phi), rdisp (raw phi), ralpha (raw alpha), bsize and rbsize (burst size beta = mu phi), kbal and rkbal (kinetic balance kappa); log2 alpha = -log2 phi, so
## its estimate, interval and p-value follow from disp. methods "NB" is the pipeline estimator; adding "weighted" refits every resample with the moment
## estimator (Methods Appendix C) on the same cells and adds the w* columns, estimates and intervals only; analysis.R (Section 2.3) flags a moment estimate
## outside the Cox-Reid interval of the gene's final stage (w<quantity>_<mode>_flag). The mean axis stays with NB. gates is the genes x
## contrasts logical matrix of the contrasts the observed fits define (apply_gate()): a failed observed fit leaves no estimate, interval or p-value on any
## scale, and a zero observed estimate none on log2 and none for raw alpha or kappa.
## fs_<dataset>_fit, _bnd and _fail count the replicates whose dispersion refit of that dataset was fitted (phi > 0), on the boundary (phi = 0, from the zero
## rule) or failed (no finite phi; counted as zero in the contrasts).
## shift is a vector of the shared shift log2 Xi at each gene's log2 mu_H, named by gene, from the curve fitted once on the observed data and held at that value in
## every replicate (Methods: Hybrid noise shift). The adjustment acts on contrasts: each hybrid-allele dispersion is multiplied by Xi^-1 when the shifted
## contrasts are formed (.scale_hyb()), and the stored group estimates are unchanged. This moves the log2 contrasts of the hybrid with the parents by -log2 Xi for
## phi and beta, +log2 Xi for alpha and +2 log2 Xi for kappa, and divides each hybrid allele value by its quantity's factor on the raw scale (Xi for phi and beta,
## Xi^-1 for alpha, Xi^-2 for kappa), in every raw contrast that uses the hybrid. The shifted contrasts are a<quantity>_<mode>_est, _se, _lo, _hi, _p, _pe,
## _pe_lo and _pe_hi for the modes the shift moves (.SHIFT.QUANTITIES). With shift, the degrees of dominance k = 2 Delta_dom / Delta_total (k_<quantity>_*,
## k_dom of the classes) and k_trans = 2 Delta_dom / Delta_trans (kt_<quantity>_*, k_dom_trans) of every quantity, from the shifted Delta_dom in each replicate
## (and the shifted raw trans contrast), are added with their bootstrap distribution (.ratio_cdf()); Delta_total is the parental contrast. They describe where
## the hybrid lies and enter no test. A gene absent from shift (no finite log2 mu_H) has every shifted column NA.
## trend (MDISP.TREND, mdisp_trend_fit()) adds mdisp_<mode>_* and mdisp_cmt_*: the dispersion contrasts on phi / 2^trend(log2 mu) of each group, with sign
## and equivalence tests (margin delta_phi) and no shift.
## The classified quantities (.CLASS.QUANTITIES) add the cis minus trans contrast <quantity>_cmt_* (estimate, SE, interval, sign-test p-value), defined when cis
## and trans both are, and margin (named by .CLASS.QUANTITIES, log2 units, CLASS.MARGIN of analysis.R) adds the equivalence p-value _pe (equiv_boot_p()) of every
## contrast the classes use: total, cis, trans and cmt, and the contrasts of the hybrid with the parents (mid, par_sc, par_se, inh_c, inh_e) before and after
## the shared shift. Delta_dom (mid) is tested against half the margin, so that X + Y = 2 Delta_dom gets the margin, as X - Y and every other split do.
## family (the staged bootstrap) picks the columns returned: "all" every column, "mean" the mean contrasts alone (refitting the means only, with the ratio
## estimate), "disp" the dispersion family (boot_family_cols()); n_boot records the number of replicates.
## mdcor_* (family "all" only, so they come from the first stage, as cor_<mode> do) are the correlations over the replicates of the mean and dispersion
## errors fitted on the same cells (Methods Appendix F: zero for disjoint cells or a gamma expression factor, not otherwise): mdcor_<dataset> of log2 mu
## and log2 phi of each contrast group, and mdcor_<mode> of the log2 mean and log2 dispersion contrasts of the cis and trans modes of each partition
## (.MDCOR.MODES: the mean partition, then _n, _k and _z). The parental contrast is cor_total. Replicates with a zero or failed phi are left out.
boot_contrasts_one <- function(g, expos, fits, mats, draws, gates = NULL, methods = "NB", shift = NULL, family = c("all", "mean", "disp"), margin = NULL,
                               trend = NULL) {
  family <- match.arg(family)
  stopifnot(all(methods %in% c("NB", "weighted")), "NB" %in% methods, all(.CONTRAST.GROUPS %in% names(expos)),
            is.null(shift) || (is.numeric(shift) && !is.null(names(shift))),
            is.null(margin) || (is.numeric(margin) && all(.CLASS.QUANTITIES %in% names(margin)) && all(is.finite(margin) & margin > 0)),
            inherits(draws, "draw_plan") || is.list(draws), !("weighted" %in% methods && family != "all"),
            is.null(trend) || (is.list(trend) && all(c("Pc", "Pe", "Hc", "He") %in% names(trend))))
  do_w <- "weighted" %in% methods; fit_disp <- family != "mean"
  ## the mean-adjusted dispersion (mdisp) with the group trends: the dispersion contrasts of every mode on phi / 2^trend(log2 mu), so on the log2 scale
  ## log2 phi minus each group's trend at its own mean, with the same product-form signs; it carries no shared shift, since each group has its own trend
  do_m <- !is.null(trend) && fit_disp; mcols <- paste0("disp_", .OUT_MODES); mnames <- paste0("mdisp_", .OUT_MODES)
  B <- if (inherits(draws, "draw_plan")) draws$B else length(draws)
  grp_all <- .CONTRAST.GROUPS; cn <- .ALL.CONTRAST.NAMES; mean_cn <- paste0("mean_", .OUT_MODES)
  log2_xi <- if (is.null(shift)) NULL else if (g %in% names(shift)) unname(shift[[g]]) else NA_real_
  ## Replicate matrices (rows replicates, columns .ALL.CONTRAST.NAMES): D the contrast values and SG their sides of zero; DA, SA the same after the shared
  ## shift; DW the moment estimator; MD, MS the mean-adjusted dispersion; CS the sides of zero of cis minus trans of each classified quantity.
  D <- matrix(NA_real_, B, length(cn), dimnames = list(NULL, cn)); SG <- D; DW <- if (do_w) D; DA <- if (!is.null(log2_xi) && fit_disp) D; SA <- DA
  CS <- matrix(NA_real_, B, length(.CLASS.QUANTITIES), dimnames = list(NULL, .CLASS.QUANTITIES))
  MD <- matrix(NA_real_, B, length(mnames), dimnames = list(NULL, mnames)); MS <- MD
  ## GM, GP: log2 mu and log2 phi of every contrast group; CM, CP: the log2 mean and dispersion contrasts of .MDCOR.MODES, each pair from one partition's cells
  do_c <- family == "all"
  GM <- if (do_c) matrix(NA_real_, B, length(grp_all), dimnames = list(NULL, grp_all)); GP <- GM
  CM <- if (do_c) matrix(NA_real_, B, length(.MDCOR.MODES), dimnames = list(NULL, .MDCOR.MODES)); CP <- CM
  fs <- matrix(0L, length(grp_all), 3, dimnames = list(grp_all, c("fit", "bnd", "fail")))
  nas <- setNames(as.list(rep(NA_real_, length(grp_all))), grp_all)
  for (b in seq_len(B)) {
    d <- if (inherits(draws, "draw_plan")) plan_draw(draws, b) else draws[[b]]
    ## Every dataset refit on the resample of its draw key (.DRAW.KEY) with its own offsets, so the two alleles of a resampled cell stay paired.
    if (fit_disp) {
      f <- lapply(setNames(grp_all, grp_all), function(grp) { ix <- d[[.DRAW.KEY[[grp]]]]; .fit_one(mats[[grp]][g, ix], expos[[grp]][ix]) })
      gv.mu <- lapply(f, function(x) unname(x[["mu"]]))
      ph <- vapply(f, function(x) unname(x[["disp"]]), numeric(1))
      fs[, "fit"] <- fs[, "fit"] + (ph > 0 & is.finite(ph)); fs[, "bnd"] <- fs[, "bnd"] + (ph == 0 & is.finite(ph)); fs[, "fail"] <- fs[, "fail"] + !is.finite(ph)
      gv.bf <- as.list(ifelse(is.finite(ph), ph, 0))                    # a failed refit counts as a zero dispersion
      if (do_c) {
        GM[b, ] <- log2(unlist(gv.mu)[grp_all]); GP[b, ] <- log2(unlist(gv.bf)[grp_all])
        mc <- .mode_contrasts(gv.mu, gv.bf, .MDCOR.MODES); CM[b, ] <- mc[, "mean"]; CP[b, ] <- mc[, "disp"]
      }
    } else {
      gv.mu <- lapply(setNames(grp_all, grp_all), function(grp) { ix <- d[[.DRAW.KEY[[grp]]]]; .ratio_mean(mats[[grp]][g, ix], expos[[grp]][ix]) })
      gv.bf <- nas
    }
    if (fit_disp) {
      D[b, ] <- .all_contrasts(gv.mu, gv.bf); SG[b, ] <- .all_signs(gv.mu, gv.bf, D[b, ])
    } else {                                                            # the mean family: the mean contrasts alone, every other contrast stays NA
      D[b, mean_cn] <- vapply(.OUT_MODES, function(md) { v <- .contrast_value(md, gv.mu); if (is.nan(v)) NA_real_ else v }, numeric(1))
      SG[b, mean_cn] <- vapply(.OUT_MODES, function(md) .prod_sign(md, unlist(gv.mu[.MODES[[md]]], use.names = FALSE)), numeric(1))
    }
    cs <- .cmt_signs(gv.mu, gv.bf); CS[b, names(cs)] <- cs
    if (do_m) { pa <- .trend_adjust(gv.mu, gv.bf, trend); am <- .all_contrasts(gv.mu, pa)
      MD[b, ] <- am[mcols]; MS[b, ] <- .all_signs(gv.mu, pa, am)[mcols]; CS[b, "mdisp"] <- .cmt_signs(gv.mu, pa)[["disp"]] }
    if (!is.null(DA)) { sb <- .scale_hyb(gv.bf, log2_xi); DA[b, ] <- .all_contrasts(gv.mu, sb); SA[b, ] <- .all_signs(gv.mu, sb, DA[b, ]) }
    if (do_w) {
      gv.w <- lapply(setNames(grp_all, grp_all), function(grp) { ix <- d[[.DRAW.KEY[[grp]]]]
        v <- unname(fit_dispersion(mats[[grp]][g, ix], expos[[grp]][ix], "weighted")[["disp"]]); if (is.finite(v)) v else 0 })
      DW[b, ] <- .all_contrasts(gv.mu, gv.w)
    }
  }
  ## The observed contrasts, from the fits of the full data. An infinite observed log2 contrast (a zero group) is not an estimate; the gates remove it with the
  ## rest of the contrast's columns.
  fv <- fit_group_values(fits[grp_all], g)
  o <- .all_contrasts(fv$mu, fv$disp)
  om <- if (do_m) setNames(.all_contrasts(fv$mu, .trend_adjust(fv$mu, fv$disp, trend))[mcols], mnames) else NULL
  if (!is.null(log2_xi)) oa <- .all_contrasts(fv$mu, .scale_hyb(fv$disp, log2_xi))
  if (do_w) {
    fw <- lapply(setNames(grp_all, grp_all), function(grp) unname(fit_dispersion(mats[[grp]][g, ], expos[[grp]], "weighted")[["disp"]]))
    ow <- .all_contrasts(fv$mu, fw)
  }
  out <- list(gene = g, n_boot = B)
  ## put: one estimate with its bootstrap SE and 95% percentile interval of the replicate values x, with the sign-test p-value from the sign of the estimate
  ## and the replicates' sides of zero sx (when given), and the equivalence p-value against the margin delta (when given), also at the multiples .MARGIN.SENS
  ## of it (_pe_lo, _pe_hi). An undefined estimate has no interval or test either.
  put <- function(nm, est, x, inf = FALSE, sx = NULL, delta = NULL) {
    if (!is.finite(est)) est <- NA_real_
    s <- if (is.na(est)) c(se = NA_real_, lo = NA_real_, hi = NA_real_) else .boot_summary(x, inf)
    out[[paste0(nm, "_est")]] <<- est; out[[paste0(nm, "_se")]] <<- unname(s[["se"]])
    out[[paste0(nm, "_lo")]] <<- unname(s[["lo"]]); out[[paste0(nm, "_hi")]] <<- unname(s[["hi"]])
    if (!is.null(sx)) out[[paste0(nm, "_p")]] <<- if (is.na(est)) NA_real_ else sign_boot_p(sx, sign(est))
    if (!is.null(delta)) for (m in c("", names(.MARGIN.SENS)))
      out[[paste0(nm, "_pe", if (nzchar(m)) paste0("_", m))]] <<- if (is.na(est)) NA_real_ else equiv_boot_p(x, delta * (if (nzchar(m)) .MARGIN.SENS[[m]] else 1))
  }
  ## The margin of a contrast that the classes test for equivalence: total, cis and trans, and the hybrid against the parents, before and after the shared
  ## shift (the unshifted classes are a supplement). Every split contrast X +- Y of every scheme gets the margin of its quantity; Delta_dom is (X + Y) / 2 in
  ## both inheritance schemes, so it is tested against half the margin.
  dlt <- function(q, md) if (is.null(margin) || !q %in% names(margin) || !md %in% c("total", "cis", "trans", .DOM.MODES)) NULL else
    unname(margin[[q]]) * (if (md == "mid") 0.5 else 1)
  cor_fin <- function(x, y) { ok <- is.finite(x) & is.finite(y); if (sum(ok) > 2 && sd(x[ok]) > 0 && sd(y[ok]) > 0) cor(x[ok], y[ok]) else NA_real_ }
  for (md in .OUT_MODES) {
    for (q in names(.NB.QUANTITIES)) {
      nm <- paste0(q, "_", md); inf <- .NB.QUANTITIES[[q]]
      put(nm, o[[nm]], D[, nm], inf, SG[, nm], dlt(q, md))
      if (!is.null(log2_xi) && md %in% .SHIFT.QUANTITIES[[q]]) put(paste0("a", nm), oa[[nm]], DA[, nm], inf, SA[, nm], dlt(q, md))
      if (do_w && q != "mean") put(paste0("w", nm), ow[[nm]], DW[, nm], inf)
    }
    if (do_m) put(paste0("mdisp_", md), om[[paste0("mdisp_", md)]], MD[, paste0("mdisp_", md)], TRUE, MS[, paste0("mdisp_", md)], dlt("mdisp", md))
    ## cor_<md>: correlation of the mean and disp bootstrap draws. Every hybrid dataset of a replicate is built from the same resampled cell IDs
    ## (make_draw_plan(), plan_draw()), and the parents are shared, so the mean contrast of a mode and the disp contrast of its source mode share cells
    ## (Methods Appendix F). NA only when fewer than three draws give finite values for both.
    out[[paste0("cor_", md)]] <- cor_fin(D[, paste0("mean_", md)], D[, paste0("disp_", md)])
    if (do_w) out[[paste0("wcor_", md)]] <- cor_fin(D[, paste0("mean_", md)], DW[, paste0("disp_", md)])
  }
  out$cor_par_mean <- cor_fin(D[, "mean_par_sc"], D[, "mean_par_se"])
  out$cor_par_disp <- cor_fin(D[, "disp_par_sc"], D[, "disp_par_se"])
  if (do_c) {
    for (grp in grp_all) out[[paste0("mdcor_", grp)]] <- cor_fin(GM[, grp], GP[, grp])
    for (md in .MDCOR.MODES) out[[paste0("mdcor_", md)]] <- cor_fin(CM[, md], CP[, md])
  }
  if (fit_disp) for (grp in grp_all) for (s in colnames(fs)) out[[paste0("fs_", grp, "_", s)]] <- fs[grp, s]
  out <- apply_gate(out, if (is.null(gates)) NULL else gates[g, ])
  ## cis minus trans of the classified quantities, from the gated cis and trans: defined when both are. Its replicate values are the differences of the cis and
  ## trans replicates and its sides of zero come from the product form (.cmt_signs()); it carries no shift, which cancels between cis and trans.
  oo <- c(o, om); DD <- cbind(D, MD)
  for (q in .CLASS.QUANTITIES) {
    if (!paste0(q, "_cis_est") %in% names(out)) next                    # a quantity this call does not compute (mdisp without a trend)
    nm <- paste0(q, "_cmt"); ok <- !is.na(out[[paste0(q, "_cis_est")]]) && !is.na(out[[paste0(q, "_trans_est")]])
    put(nm, if (ok) oo[[paste0(q, "_cis")]] - oo[[paste0(q, "_trans")]] else NA_real_, DD[, paste0(q, "_cis")] - DD[, paste0(q, "_trans")], TRUE, CS[, q],
        if (is.null(margin)) NULL else unname(margin[[q]]))
  }
  ## The degrees of dominance from the gated estimates: a quantity whose dominance or reference contrast is undefined has no k.
  if (!is.null(log2_xi) && fit_disp) for (q in names(.NB.QUANTITIES)) {
    pick <- function(md) { a <- md %in% .SHIFT.QUANTITIES[[q]]; nm <- paste0(q, "_", md)
      list(est = out[[paste0(if (a) "a" else "", nm, "_est")]], x = if (a) DA[, nm] else D[, nm]) }
    dm <- pick("mid")
    for (pre in c("k", "kt")) {
      r <- pick(if (pre == "k") "total" else "trans"); kc <- .ratio_cdf(dm$est, r$est, dm$x, r$x)
      for (s in names(kc)) out[[paste0(pre, "_", q, "_", s)]] <- kc[[s]]
    }
  }
  qpat <- paste0("^a?(", paste(.BOOT.FAMILIES[[if (family == "all") "mean" else family]], collapse = "|"), ")_", if (family == "disp") "|^kt?_|^fs_")
  keep <- if (family == "all") names(out) else c("gene", "n_boot", grep(qpat, names(out), value = TRUE))
  data.frame(out[keep], row.names = NULL, check.names = FALSE)
}

## ============================================================
## 11. SHARED SHIFT (Section 2.3; Methods: Hybrid noise shift)
## ============================================================
## Both hybrid alleles are noisier than the parents by an amount that falls with expression (checks MID1 to MID6). The shift log2 Xi(log2 mu_H) is one straight
## line: a robust (bisquare) regression of Delta_dom(log2 phi) (the mid contrast) on log2 mu_H (the geometric per-genome hybrid mean of the allele fits on all
## hybrid cells) over calibrator genes, whose trans and total log2 dispersion contrasts are shown equivalent to zero at the first bootstrap stage (BH across
## genes) and whose observed Delta_dom is finite, so their Delta_dom should sit near zero but for the shared shift. The calibrator set and the curve are fixed
## from the observed data (analysis.R Section 2.3), each gene's log2 Xi is stored, and every later stage (boot_contrasts_one(shift = )) divides every hybrid-allele
## dispersion by Xi when it forms the shifted contrasts, in the observed data and in every replicate. This moves the log2 contrasts of the hybrid with the
## parents by -log2 Xi for phi and beta, +log2 Xi for alpha and +2 log2 Xi for kappa, and scales the hybrid allele values of every raw contrast that uses the hybrid. Nothing
## refits log2 Xi or reselects calibrators inside the bootstrap.

## dom_shift_curve: the shared rise at every gene's log2 mu_H (x), from a straight line of d on x fitted to the calibrator genes (cal) with finite d and x by
## bisquare M-estimation (MASS::rlm), which gives genes far from the shared rise, such as genes with real dominance among the calibrators, little weight. A line
## carries the shift with two numbers: on the calibrators of the Section 1 checkpoint, a penalized spline chose two degrees of freedom and cross-validation
## favoured no more flexible curve (check MID6). With extend = TRUE the line is evaluated at every gene's x, beyond the calibrators' range too: calibrators
## shown equivalent lean toward high expression, and the shift rises as expression falls, so holding the end value would under-correct the genes below them.
## With extend = FALSE genes outside the range take the value at the nearest end. Returns one value per gene (NA where x is NA), with the intercept, slope,
## range and calibrator count as attribute "coef". Applied once, to the observed mid contrasts (analysis.R Section 2.3).
dom_shift_curve <- function(d, x, cal, extend = TRUE) {
  stopifnot(length(d) == length(x), length(cal) == length(x), is.logical(cal), is.logical(extend), length(extend) == 1, !is.na(extend))
  ok <- cal & is.finite(d) & is.finite(x)
  stopifnot("too few calibrator genes with finite values for the line" = sum(ok) >= 20)
  xo <- x[ok]
  fit <- MASS::rlm(d[ok] ~ xo, psi = MASS::psi.bisquare, maxit = 100)
  b <- coef(fit)
  out <- unname(b[[1]] + b[[2]] * (if (extend) x else pmin(pmax(x, min(xo)), max(xo))))
  attr(out, "coef") <- c(intercept = unname(b[[1]]), slope = unname(b[[2]]), x_min = min(xo), x_max = max(xo), calibrators = sum(ok))
  out
}

## ============================================================
## 12. STAGED BOOTSTRAP AND THE REACH OF EVERY CONTRAST (Section 2.3)
## ============================================================

## .BOOT.FAMILIES: the column families of the staged bootstrap (Methods: Bootstrap tests of significance). The mean contrasts and the contrasts that need a
## dispersion fit (phi, alpha, beta and kappa, before and after the shared shift, with the degrees of dominance) are staged separately, so a mean contrast that
## needs more replicates forces no dispersion refits. boot_family_cols() picks a family's bootstrap columns (SE, interval, sign-test and equivalence p-values,
## and for the dispersion family the degrees of dominance and the fit-status counts) from a table of boot_contrasts_one() output, the cis minus trans contrast
## (cmt) included; the estimates are the observed contrasts and stay as they are.
.BOOT.FAMILIES <- list(mean = "mean", disp = c(setdiff(names(.NB.QUANTITIES), "mean"), "mdisp"))
boot_family_cols <- function(nm, family = names(.BOOT.FAMILIES)) {
  family <- match.arg(family)
  q <- .BOOT.FAMILIES[[family]]
  pat <- sprintf("^a?(%s)_(%s)_(se|lo|hi|p|pe|pe_lo|pe_hi)$", paste(q, collapse = "|"), paste(c(.OUT_MODES, "cmt"), collapse = "|"))
  keep <- grepl(pat, nm)
  if (family == "disp") keep <- keep | grepl("^kt?_", nm) | grepl("^fs_", nm)
  nm[keep]
}

## .mc_unsettled: which tests of one BH family may still change their decision with more replicates (Methods: Bootstrap tests of significance). p holds the
## bootstrap p-values of the family's genes, B each gene's replicates and scale the factor between the null-side share and p (2 for the sign test,
## p = 2 (1 + n0) / (1 + B); 1 for the equivalence test, p = (1 + n0) / (1 + B)); sel picks the genes of the family (a branch, for a split test). n0 is read
## back from p, and its Clopper-Pearson interval at level 1 - eps bounds the p-value that unlimited replicates would give, scale times the null-side share.
## The family has R discoveries at BH level sig, so its cutoff lies between sig R / m and sig (R + 1) / m (m the genes with a p-value): a test whose bound
## reaches into that band could fall on either side of the cutoff, and is unsettled. A test whose whole bound lies below the band or above it is settled.
## Returns a logical vector over all genes, FALSE outside sel.
.mc_unsettled <- function(p, B, scale, sel, eps, sig) {
  out <- rep(FALSE, length(p)); ok <- sel & !is.na(p) & !is.na(B)
  m <- sum(ok); if (!m) return(out)
  R <- sum(p.adjust(p[ok], "BH") < sig)
  bd <- .mc_bounds(p[ok], B[ok], scale, eps)
  out[ok] <- bd$lo <= sig * (R + 1) / m & bd$hi >= sig * R / m
  out
}

## .mc_bounds: the Clopper-Pearson bounds at level 1 - eps on the p-values that unlimited replicates would give, scale times the null-side share, with the
## null-side count n0 read back from each bootstrap p-value p and its replicate count B (p = scale (1 + n0) / (1 + B)). Returns list(lo, hi).
.mc_bounds <- function(p, B, scale, eps) {
  n0 <- pmin(pmax(round(p * (1 + B) / scale - 1), 0), B)
  list(lo = scale * ifelse(n0 == 0, 0, qbeta(eps / 2, n0, B - n0 + 1)), hi = pmin(1, scale * ifelse(n0 >= B, 1, qbeta(1 - eps / 2, n0 + 1, B - n0))))
}

## bh_mc_range: how far Monte Carlo error could move the discoveries of one BH family (Methods: Bootstrap tests of significance). The staging rule judges
## each test against the band where the family's cutoff lies, a band that itself moves with the other tests' p-values. Setting every test at the lower end of
## its Clopper-Pearson bound (.mc_bounds()) gives the most discoveries the bounds allow (BH rejects more as p-values fall) and the upper end the fewest, so
## [R_min, R_max] brackets the discoveries that unlimited replicates would give, at the per-test level eps. Returns the tests (m), the discoveries R and
## R_min, R_max.
bh_mc_range <- function(p, B, scale, eps, sig = 0.05) {
  ok <- !is.na(p) & !is.na(B); m <- sum(ok)
  if (!m) return(c(m = 0, R = 0, R_min = 0, R_max = 0))
  bd <- .mc_bounds(p[ok], B[ok], scale, eps); rj <- function(x) sum(p.adjust(x, "BH") < sig)
  c(m = m, R = rj(p[ok]), R_min = rj(bd$hi), R_max = rj(bd$lo))
}

## bh_mc_family: bh_mc_range() for every genome-wide sign test of one bootstrap family (boot_family_cols(); cis minus trans is a split test, left out), with
## the family's replicate counts n_boot_<family> of the merged table bc. One row per test.
bh_mc_family <- function(family, bc, eps, sig = 0.05) {
  nb <- bc[[paste0("n_boot_", family)]]
  pc <- grep("_p$", boot_family_cols(names(bc), family), value = TRUE); pc <- pc[!grepl("_cmt_p$", pc)]
  do.call(rbind, lapply(pc, function(k) data.frame(family = family, test = k, t(bh_mc_range(bc[[k]], nb, 2, eps, sig)), row.names = NULL)))
}

## .two_test_split_tests: the split tests that decide a call in one classification scheme, as (branch, contrast, test) triples: the equivalence tests of X
## and Y in the neither branch, that of Y (X only) or X (Y only), and the sign and equivalence tests of X - Y (one sign) or X + Y (opposite signs). A branch
## whose classes do not depend on its split (over- and underdominance) has no split test that decides a call, so its tests are dropped. lab: the scheme's
## labels (.TWO.TEST.LABELS). Shared by the staging of genes (stage_unsettled()) and of pairs (coexpr_stage_unsettled()).
.two_test_split_tests <- function(lab) {
  split <- list(c("neither", "x", "pe"), c("neither", "y", "pe"), c("x", "y", "pe"), c("y", "x", "pe"),
                c("same", "s", "p"), c("same", "s", "pe"), c("opposite", "o", "p"), c("opposite", "o", "pe"))
  Filter(function(t) length(unique(lab[paste0(t[1], c("_eq", "_u", if (t[1] %in% c("same", "opposite")) c("_x", "_y")))])) > 1, split)
}

## stage_unsettled: the genes of table bc (boot_contrasts_one() rows) whose family continues to the next stage of the bootstrap, because some test of the
## family that decides a call could still change its decision with more replicates (.mc_unsettled(); the sequential Monte Carlo test of Besag and Clifford
## 1991, https://doi.org/10.1093/biomet/78.2.301, judged against the BH cutoff as in Gandy and Hahn 2014, https://doi.org/10.1111/sjos.12085). The tests
## that decide calls are every sign test of the family in its genome-wide BH family (_p, as PR adjusts them; cis minus trans enters only as a split test), and
## for each classified quantity of the family and each scheme the split tests of the gene's current branch (.two_test_branch() from the current q-values),
## each within its branch as classify_two_test() adjusts it: the equivalence tests of X and Y in the neither branch, that of Y (X only) or X (Y only), and
## the sign and equivalence tests of X - Y (one sign) or X + Y (opposite signs). A clearly significant, clearly equivalent or clearly null test stops at the
## stage it reached. The supplementary quantities (.SUPP.QUANTITIES) decide nothing. eps is the Monte Carlo error level of the bound (STAGE.EPS). B_only (optional) restricts the result to the genes whose family ran B_only
## replicates, so a stage continues only the genes that reached the stage before it.
stage_unsettled <- function(bc, family, eps, sig = 0.05, B_only = NULL) {
  nb <- bc[[paste0("n_boot_", family)]]
  stopifnot(!is.null(nb), is.numeric(eps), length(eps) == 1, eps > 0, eps < 1)
  all_g <- rep(TRUE, nrow(bc)); hit <- rep(FALSE, nrow(bc))
  pc <- grep("_p$", boot_family_cols(names(bc), family), value = TRUE)
  for (k in pc[!grepl("_cmt_p$", pc) & !startsWith(pc, paste0(.SUPP.QUANTITIES, "_"))]) hit <- hit | .mc_unsettled(bc[[k]], nb, 2, all_g, eps, sig)
  for (q in setdiff(intersect(.CLASS.QUANTITIES, .BOOT.FAMILIES[[family]]), .SUPP.QUANTITIES)) for (sc in names(.TWO.TEST.LABELS)) {
    cl <- .two_test_cols(q, sc); lab <- .TWO.TEST.LABELS[[sc]]
    need <- c(paste0(cl, "_est"), paste0(cl[c("x", "y")], "_p"), paste0(cl[c("s", "o")], "_p"), paste0(cl, "_pe"))
    stopifnot("the split tests need the equivalence columns and the shifted contrasts (gene_boot.R stage 2 with CLASS.MARGIN)" = all(need %in% names(bc)))
    br <- .two_test_branch(p.adjust(bc[[paste0(cl[["x"]], "_p")]], "BH"), p.adjust(bc[[paste0(cl[["y"]], "_p")]], "BH"), bc[[paste0(cl[["x"]], "_est")]],
                           bc[[paste0(cl[["y"]], "_est")]], sig)
    for (t in .two_test_split_tests(lab)) hit <- hit | .mc_unsettled(bc[[paste0(cl[[t[2]]], "_", t[3])]], nb, if (t[3] == "p") 2 else 1, br %in% t[1], eps, sig)
  }
  if (!is.null(B_only)) hit <- hit & nb == B_only
  bc$gene[hit]
}

## merge_boot_stage: replaces the bootstrap columns of one family (boot_family_cols(): SE, interval, p-value, and for the dispersion family the degrees of
## dominance and the fit-status counts) in base with those of a later stage (later, rows for the genes that reached it) and records the family's replicate count
## in n_boot_<family>. The estimates come from the observed fits and are the same at every stage, which is checked.
merge_boot_stage <- function(base, later, family) {
  if (is.null(later) || !nrow(later)) return(base)
  cols <- boot_family_cols(names(later), family)
  stopifnot(all(cols %in% names(base)), !anyDuplicated(later$gene), all(later$gene %in% base$gene))
  i <- match(later$gene, base$gene)
  est <- intersect(grep("_est$", names(later), value = TRUE), names(base))
  if (!isTRUE(all.equal(unlist(base[i, est, drop = FALSE]), unlist(later[est]), check.attributes = FALSE)))
    stop(sprintf("the %s estimates of a later bootstrap stage differ from the first stage; rerun the stage with the current inputs", family), call. = FALSE)
  base[i, cols] <- later[cols]
  base[[paste0("n_boot_", family)]][i] <- later$n_boot
  base
}

## load_stage_blocks: the outputs of one later stage of gene_boot.R, one file gene_boot_stage<s>_output_<k>of<K>.rda per gene block, with each object of objects
## bound over the blocks. Every block must carry the STAGE.KEY of the inputs just packaged (check_cluster_key()), so a stale output stops here.
load_stage_blocks <- function(stage, n_array, key, objects, dir = OUTPUT.DIR) {
  out <- setNames(vector("list", length(objects)), objects)
  for (k in seq_len(n_array)) {
    file <- sprintf("gene_boot_stage%d_output_%dof%d.rda", stage, k, n_array); env <- new.env()
    load_cluster_output(file.path(dir, file), sprintf("gene_boot.R (stage %d)", stage), envir = env)
    check_cluster_key(env$STAGE.KEY, key, file, sprintf("gene_boot.R (stage %d)", stage))
    for (o in objects) out[[o]] <- rbind(out[[o]], env[[o]])
  }
  out
}

## analysis_status_rows: the status of every gene for one quantity q (any name of .QUANTITY.GATE) in mode md, as a long-table block. tab is GENE.TABLE (all
## genes, with the eligibility flags), burst the BURST.CONTRASTS table and pr the PR table, both of which hold only the genes the cluster jobs ran. Flags,
## each FALSE where it does not apply: eligible (the fits of every group the quantity uses define it and its means are informative: .QUANTITY.GATE names the
## flags it needs), run (the gene went through the jobs), est_ok (a finite estimate), ci_ok (a finite bootstrap SE, so an interval exists), test_ok (a sign-test
## p-value exists, which every defined NB contrast has), sig (BH q < alpha). A non-significant result is not a failure; the flags keep fit, interval and
## test validity apart.
analysis_status_rows <- function(q, md, tab, burst, pr, alpha = 0.05) {
  if (!paste0(q, "_", md, "_est") %in% names(burst)) return(NULL)      # a quantity that does not exist in this mode (a shifted quantity the shift leaves unchanged)
  need <- paste0(.QUANTITY.GATE[[q]], "_", md, "_valid")
  elig <- rowSums(tab[, need, drop = FALSE]) == length(need)
  bi <- match(tab$gene, burst$gene); pi_ <- match(tab$gene, pr$gene)
  est <- burst[[paste0(q, "_", md, "_est")]][bi]; se <- burst[[paste0(q, "_", md, "_se")]][bi]
  p   <- pr[[paste0(q, "_", md, "_p")]][pi_];     qv <- pr[[paste0(q, "_", md, "_q")]][pi_]
  data.frame(gene = tab$gene, mode = md, quantity = q, eligible = elig, run = !is.na(bi),
             est_ok = is.finite(est), ci_ok = is.finite(se), test_ok = is.finite(p), q = qv, sig = !is.na(qv) & qv < alpha,
             stringsAsFactors = FALSE)
}

## exclusion_row: the reach of one contrast and scale, as one row. tab is GENE.TABLE, md a reporting mode and scale one of mean, raw, log, bsize, rbsize or kbal
## (the dispersion groups are those of the noise source for raw and log, of .BSIZE_SOURCE for bsize and rbsize, of .KBAL_SOURCE for kbal). eligible counts the
## genes whose observed fits define the contrast (the <scale>_<md>_valid flag), each of which gets an estimate, an interval and a sign-test p-value; an excluded
## gene is counted once, in the first reason that applies: no_fit (a group's fit failed, had no counts or no row), zero_estimate (a group's fitted dispersion is
## zero, which the log2, burst size and kinetic balance scales cannot use), low_mean (the means fail the information floors).
exclusion_row <- function(md, scale, tab) {
  src <- switch(scale, mean = NULL, raw = , log = .DISP_SOURCE, bsize = , rbsize = .BSIZE_SOURCE, kbal = .KBAL_SOURCE)
  grp <- if (is.null(src)) .MODES[[md]] else .MODES[[src[[md]]]]
  stat <- vapply(grp, function(k) tab[[paste0(k, ".status")]], character(nrow(tab)))
  if (!is.matrix(stat)) stat <- matrix(stat, nrow(tab))
  ok <- tab[[paste0(scale, "_", md, "_valid")]]
  nofit <- rowSums(matrix(stat %in% c("failed", "no_information", "missing"), nrow(stat))) > 0
  zero <- !nofit & rowSums(stat == "zero_boundary") > 0
  if (scale %in% c("mean", "raw", "rbsize")) zero[] <- FALSE
  if (scale == "mean") nofit[] <- FALSE
  data.frame(contrast = md, scale = scale, genes = nrow(tab), eligible = sum(ok), excluded_no_fit = sum(!ok & nofit), excluded_zero_estimate = sum(!ok & zero),
             excluded_low_mean = sum(!ok & !nofit & !zero), row.names = NULL)
}

## ============================================================
## 13. MEAN-DISPERSION COUPLING (Sections 2.3 and 3.7)
## ============================================================
## The coupling of the mean and dispersion contrasts across genes, corrected for measurement error. On the log2 scale burst size is mean + dispersion and
## kinetic balance is -mean - 2 dispersion, so their couplings with the mean follow from this one (struct_coupling_row()).

## Errors-in-variables summary of mean vs disp divergence across genes for one mode. Subtracting the
## mean squared bootstrap SE from the raw variances and covariance removes the measurement-noise
## attenuation, so rho_mean_disp estimates the correlation of the underlying contrasts.
eiv_components <- function(contrasts, mode = .OUT_MODES) {
  mode <- match.arg(mode)
  X  <- contrasts[[paste0("mean_",mode,"_est")]]; sx <- contrasts[[paste0("mean_",mode,"_se")]]
  Y  <- contrasts[[paste0("disp_",mode,"_est")]]; sy <- contrasts[[paste0("disp_",mode,"_se")]]
  r  <- contrasts[[paste0("cor_",mode)]]
  ## cor_<mode> is the correlation of the mean and dispersion contrasts over the gene's bootstrap draws, so the measurement covariance r sx sy carries
  ## the covariance that shared cells give the two errors. A gene enters only with a measured correlation (at least three finite draws for both);
  ## n_no_cor counts the genes left out for want of one.
  no_cor <- is.finite(X) & is.finite(Y) & is.finite(sx) & is.finite(sy) & !is.finite(r)
  ok <- is.finite(X) & is.finite(Y) & is.finite(sx) & is.finite(sy) & is.finite(r)
  X <- X[ok]; Y <- Y[ok]; sx <- sx[ok]; sy <- sy[ok]; r <- r[ok]
  Vm  <- var(X)    - mean(sx^2)
  Vd  <- var(Y)    - mean(sy^2)
  Cmd <- cov(X, Y) - mean(r * sx * sy)
  ## Vm or Vd below zero (measurement noise exceeds signal) makes sqrt(Vm * Vd) NaN. The NaN is the
  ## result for that mode (attenuation correction not identifiable), so the warning is suppressed.
  rho_md <- suppressWarnings(Cmd / sqrt(Vm * Vd))
  c(n = length(X), Vm = Vm, Vd = Vd, Cmd = Cmd, rho_mean_disp = rho_md, rho_raw_mean_disp = cor(X, Y), n_no_cor = sum(no_cor))
}

## eiv_mode_ci_row: errors-in-variables correlation for one mode m with a gene-resampling bootstrap CI
## (B resamples of the rows of contrasts, seeded at 1, the caller's stream restored). Draws with negative Vm or Vd give NaN; when more than half of
## the draws are non-finite the survivors are a biased subset that can fall outside [-1, 1], so the CI is
## reported as NA.
eiv_mode_ci_row <- function(m, contrasts, B) {
  e <- eiv_components(contrasts, m)
  n <- nrow(contrasts)
  draws <- with_local_seed(1, replicate(B, eiv_components(contrasts[sample.int(n, n, TRUE), , drop = FALSE], m)["rho_mean_disp"]))
  na_frac <- mean(!is.finite(draws))
  ci <- quantile(draws, probs = c(0.025, 0.975), na.rm = TRUE)
  if (na_frac > 0.5) ci[] <- NA_real_
  data.frame(mode = m, n = e["n"],
    rho_raw = round(e["rho_raw_mean_disp"], 3),
    rho_mean_disp = round(e["rho_mean_disp"], 3),
    rho_lo = round(ci[1], 3), rho_hi = round(ci[2], 3),
    rho_na_frac = round(na_frac, 3), row.names = NULL)
}

## struct_coupling_row: the observed correlations of the dispersion with burst size and of the mean with kinetic balance across genes for one mode,
## attenuation corrected (eiv_components()). Each splits into a part fixed by the definition (bsize = mean + disp gives Var(disp) / sqrt(Var(disp) Var(bsize));
## kbal = -mean - 2 disp gives -Var(mean) / sqrt(Var(mean) Var(kbal))), reported as the null, and a part from the covariance of the mean and dispersion
## contrasts (Cov(mean, disp) / sqrt(Var(disp) Var(bsize)), and -2 Cov(mean, disp) / sqrt(Var(mean) Var(kbal))), the excess. The excess gets a
## gene-resampling 95% interval from B draws (seeded, the caller's stream restored), so an interval that excludes zero tests Cov(mean, disp) = 0.
struct_coupling_row <- function(mode, contrasts, B = 2000, seed = 1) {
  stopifnot(is.numeric(B), length(B) == 1, B >= 10)
  stats <- function(bc) {
    e <- eiv_components(bc, mode); Vm <- unname(e["Vm"]); Vd <- unname(e["Vd"]); Cmd <- unname(e["Cmd"])
    Vb <- Vm + Vd + 2 * Cmd; Vk <- Vm + 4 * Vd + 4 * Cmd
    suppressWarnings(c(n = unname(e["n"]), disp_bsize_obs = (Cmd + Vd) / sqrt(Vd * Vb), disp_bsize_null = Vd / sqrt(Vd * Vb),
                       mean_kbal_obs = (-Vm - 2 * Cmd) / sqrt(Vm * Vk), mean_kbal_null = -Vm / sqrt(Vm * Vk)))
  }
  obs <- stats(contrasts); n <- nrow(contrasts)
  draws <- with_local_seed(seed, t(replicate(B, { s <- stats(contrasts[sample.int(n, n, TRUE), , drop = FALSE])
                                                  c(s[["disp_bsize_obs"]] - s[["disp_bsize_null"]], s[["mean_kbal_obs"]] - s[["mean_kbal_null"]]) })))
  ci <- function(x) if (mean(!is.finite(x)) > 0.5) c(NA_real_, NA_real_) else unname(quantile(x, c(0.025, 0.975), na.rm = TRUE))
  c1 <- ci(draws[, 1]); c2 <- ci(draws[, 2])
  data.frame(mode = mode, n = obs[["n"]], disp_bsize_obs = obs[["disp_bsize_obs"]], disp_bsize_null = obs[["disp_bsize_null"]],
             disp_bsize_excess = obs[["disp_bsize_obs"]] - obs[["disp_bsize_null"]], disp_bsize_lo = c1[1], disp_bsize_hi = c1[2],
             mean_kbal_obs = obs[["mean_kbal_obs"]], mean_kbal_null = obs[["mean_kbal_null"]], mean_kbal_excess = obs[["mean_kbal_obs"]] - obs[["mean_kbal_null"]],
             mean_kbal_lo = c2[1], mean_kbal_hi = c2[2], row.names = NULL)
}

## ============================================================
## 14. SEED ADEQUACY OF THE BOOTSTRAPS (Sections 2.4 and 4.4)
## ============================================================

## Shared core for the two-seed bootstrap SE adequacy checks below.
## Given two aligned SE vectors from independent bootstrap seeds,
## reports whether the SE has converged: a scatter against the y = x
## line, the seed-to-seed Spearman correlation, and the median and IQR
## of the SE ratio. Used by both gene_seed_compare() (per-gene) and
## coexpr_seed_check() (per-pair), which differ only in how they
## extract and align se1/se2 before calling this.
seed_compare_core <- function(se1, se2, main, count_label) {
  ok  <- is.finite(se1) & is.finite(se2)
  se1 <- se1[ok]; se2 <- se2[ok]
  ratio <- se1 / se2

  plot(se1, se2, pch = 16, cex = 0.4, col = adjustcolor(COLOR.GREY[["dark"]], 0.3), xlab = "SE, seed 1", ylab = "SE, seed 2", main = main)
  abline(0, 1, col = COLOR.ACCENT, lty = 2)

  out <- list(cor = cor(se1, se2, method = "spearman"),
              ratio_median = median(ratio), ratio_iqr = IQR(ratio))
  out[[count_label]] <- length(se1)
  out
}

## Two-seed adequacy check for the per-gene bootstrap (BURST.CONTRASTS), the per-gene counterpart of
## coexpr_seed_check(). If N.BOOT has not converged, a gene's SE changes between bootstrap runs,
## seen as a low seed-to-seed correlation or a wide SE-ratio spread. bc1, bc2: two seed replicates
## of bootstrap stage 1 (BOOT.CONTRASTS.REPS), which differ only in their draw plan, at the same
## gene set. Genes are matched by name, so row order need not agree.
gene_seed_compare <- function(bc1, bc2, quantity = c("mean", "disp", "bsize", "kbal"), mode = .OUT_MODES) {
  quantity <- match.arg(quantity); mode <- match.arg(mode)
  col <- paste0(quantity, "_", mode, "_se")
  m   <- match(bc1$gene, bc2$gene)
  seed_compare_core(bc1[[col]], bc2[[col]][m], main = sprintf("%s %s: bootstrap SE, two seeds", quantity, mode), count_label = "n_genes")
}

## coexpr_seed_check: two-seed adequacy check for the co-expression bootstrap. If SE has not converged at
## this B, SEs underestimated by chance in one run can make many pairs look spuriously significant. cb1,
## cb2: two CB objects at the same B and gene set that differ only in seed, with rows in the same
## gene_i/gene_j order. mode: the contrast whose SE is compared.
coexpr_seed_check <- function(mode, cb1, cb2) {
  mode <- match.arg(mode, .COEXPR.PARTS)
  seed_compare_core(cb1[[mode]]$se, cb2[[mode]]$se, main = sprintf("%s: bootstrap SE, two seeds", mode), count_label = "n_pairs")
}

## seed_check_rows: summary rows of the two-seed bootstrap SE comparison for mode m, read from checks[[m]]:
## correlation, SE ratio median and IQR, and the count (count_label: n_pairs for the co-expression check,
## n_genes for the gene-level check). The co-expression check stores one comparison per mode; the gene-level
## check stores one per quantity within a mode, giving one row per quantity.
seed_check_rows <- function(m, checks, count_label) {
  x <- checks[[m]]
  one <- function(r, ...) {
    out <- data.frame(mode = m, ..., cor = round(r$cor, 3), ratio_median = round(r$ratio_median, 3), ratio_iqr = round(r$ratio_iqr, 3))
    out[[count_label]] <- r[[count_label]]
    out
  }
  if ("cor" %in% names(x)) one(x) else do.call(rbind, unname(Map(one, x, quantity = names(x))))
}

## ============================================================
## 15. STATE-CONDITIONED ESTIMATES (Section 2.5, gene_cond.R; Methods Appendix E)
## ============================================================
## The parents were cultured in one tube and the hybrid in another, so every contrast between them (trans, mid, par) carries any difference between the
## cultures. One such difference is measured: a program of glucose derepression and stress response that a few percent of parental cells and almost no hybrid
## cells enter. The conditioned layer refits every group with that program's cell-level score in the NB mean, so phi is the dispersion around the
## state-conditioned mean and mu the rate at the group's typical state, and reports every contrast on the same bootstrap draws with and without the covariate.
## The unconditioned estimates stay the main analysis; the conditioned ones flag the calls that the program carries.

## .COND.QUANTITIES: the NB quantities of the state-conditioned layer (cond_contrasts_one()), with the definition flag each needs, as in .QUANTITY.GATE.
## .COND.GATE maps their output prefixes, c<quantity> (the conditioned estimate) and d<quantity> (unconditioned minus conditioned), to those flags.
.COND.QUANTITIES <- unlist(.QUANTITY.GATE[c("mean", "disp", "rdisp", "ralpha", "bsize", "kbal", "rbsize", "rkbal")])
.COND.GATE <- local({
  q <- c(.COND.QUANTITIES, setNames(.COND.QUANTITIES[names(.SHIFT.QUANTITIES)], paste0("a", names(.SHIFT.QUANTITIES))))
  as.list(c(setNames(q, paste0("c", names(q))), setNames(q, paste0("d", names(q)))))
})

## .state_tube: the culture a dataset's cells come from: "Pc" and "Pe" (the parental tube, one score centre per species) and "H" (the hybrid tube).
.state_tube <- function(grp) if (grp == "MIX.SC") "Pc" else if (grp == "MIX.SE") "Pe" else "H"

## state_scores: gene g's program score for every cell of every contrast dataset, as a named list of vectors in the column order of mats. state$cells holds,
## per tube, each cell's summed program-module count (total) and library size (lib), named by cell barcode; state$members the module's genes; state$pseudo
## the pseudocount. The score is log2((total - own + pseudo) / lib), where own is gene g's own count in the cell (both alleles in a hybrid cell) when g is a
## module gene, so a gene never enters its own covariate. It is centred at its median within the tube (each parent separately), so z = 0 is the group's
## typical cell and the conditioned mean is the rate at that state. Every hybrid dataset reads the hybrid tube's score of its cells, so the alleles of a cell
## and every partition share the cell's state.
state_scores <- function(g, mats, state) {
  stopifnot(is.list(state$cells), all(c("Pc", "Pe", "H") %in% names(state$cells)), is.numeric(state$pseudo), state$pseudo > 0)
  member <- g %in% state$members
  own <- list(Pc = if (member) mats$MIX.SC[g, ] else NULL, Pe = if (member) mats$MIX.SE[g, ] else NULL,
              H = if (member) mats$HYB.SC[g, ] + mats$HYB.SE[g, ] else NULL)
  zt <- list()
  for (tb in c("Pc", "Pe", "H")) {
    tot <- state$cells[[tb]]$total
    if (member) tot <- tot - own[[tb]][names(tot)]
    L <- log2(pmax(tot, 0) + state$pseudo) - log2(state$cells[[tb]]$lib[names(tot)])
    zt[[tb]] <- L - median(L)
  }
  out <- lapply(setNames(.CONTRAST.GROUPS, .CONTRAST.GROUPS), function(grp) unname(zt[[.state_tube(grp)]][colnames(mats[[grp]])]))
  if (any(vapply(out, anyNA, logical(1)))) stop("state_scores(): a dataset holds cells without a program score; check the barcodes of state$cells")
  out
}

## cond_contrasts_one: one gene's state-conditioned contrasts with their bootstrap, the unit of work of gene_cond.R. Every replicate of draws (the same
## resamples as the reported bootstrap, make_draws()) refits every group twice with the NB estimator on the offsets of its resampled cells (as in
## boot_contrasts_one()), without and with the gene's program score in the mean (state_scores(), fit_dispersion(z = )), and builds every contrast from each set of
## fits (.all_contrasts()). Resampled cells keep their scores. For every quantity of .COND.QUANTITIES and every reporting mode the output holds the conditioned
## estimate with its SE and 95% percentile interval (c<quantity>_<mode>_est, _se, _lo, _hi) and the paired change, unconditioned minus conditioned, with its
## interval from the same draws (d<quantity>_<mode>_est, _lo, _hi). shift (the observed shared shift log2 Xi named by gene, as in boot_contrasts_one()) adds the same
## for the shifted contrasts (ca<quantity>_<mode>_*, da<quantity>_<mode>_*, the modes of .SHIFT.QUANTITIES): both fits divide every hybrid-allele dispersion by
## Xi, so the flags of the shifted calls read the conditioned shifted contrasts. A failed refit counts as a zero dispersion, and zeros enter the log2 draws as
## +-Inf, as in the reported bootstrap. Per group: cslope_<dataset>, the observed log2 change of the gene's mean per log2 unit of program score (tau, Methods
## Appendix E). gates sets the contrasts the fits do not define to NA (apply_gate() with .COND.GATE). The conditioned contrasts are estimated, not tested.
cond_contrasts_one <- function(g, expos, mats, draws, state, gates = NULL, shift = NULL) {
  is_plan <- inherits(draws, "draw_plan")
  B <- if (is_plan) draws$B else length(draws)
  stopifnot(all(.CONTRAST.GROUPS %in% names(expos)), is_plan || is.list(draws), B >= 3, is.null(shift) || (is.numeric(shift) && !is.null(names(shift))))
  grp_all <- .CONTRAST.GROUPS; cn <- .ALL.CONTRAST.NAMES
  log2_xi <- if (is.null(shift)) NULL else if (g %in% names(shift)) unname(shift[[g]]) else NA_real_
  zs <- state_scores(g, mats, state)
  empty <- matrix(NA_real_, B, length(cn), dimnames = list(NULL, cn))
  D <- list(u = empty, c = empty, ua = empty, ca = empty)
  zero_fail <- function(f) lapply(f, function(x) { v <- unname(x[["disp"]]); if (is.finite(v)) v else 0 })      # a failed refit counts as a zero dispersion
  for (b in seq_len(B)) {
    d <- if (is_plan) plan_draw(draws, b) else draws[[b]]
    fu <- fc <- vector("list", length(grp_all)); names(fu) <- names(fc) <- grp_all
    for (grp in grp_all) {
      ix <- d[[.DRAW.KEY[[grp]]]]; y <- mats[[grp]][g, ix]; e <- expos[[grp]][ix]
      fu[[grp]] <- .fit_one(y, e)
      fc[[grp]] <- fit_dispersion(y, e, "NB", z = zs[[grp]][ix])
    }
    mu_u <- lapply(fu, function(x) unname(x[["mu"]])); mu_c <- lapply(fc, function(x) unname(x[["mu"]]))
    D$u[b, ] <- .all_contrasts(mu_u, zero_fail(fu)); D$c[b, ] <- .all_contrasts(mu_c, zero_fail(fc))
    if (!is.null(log2_xi)) { D$ua[b, ] <- .all_contrasts(mu_u, .scale_hyb(zero_fail(fu), log2_xi)); D$ca[b, ] <- .all_contrasts(mu_c, .scale_hyb(zero_fail(fc), log2_xi)) }
  }
  ## The observed fits of the full data, without and with the covariate
  ou <- lapply(setNames(grp_all, grp_all), function(grp) .fit_one(mats[[grp]][g, ], expos[[grp]]))
  oc <- lapply(setNames(grp_all, grp_all), function(grp) fit_dispersion(mats[[grp]][g, ], expos[[grp]], "NB", z = zs[[grp]]))
  obs_of <- function(f, a) { ph <- lapply(f, function(x) unname(x[["disp"]])); .all_contrasts(lapply(f, function(x) unname(x[["mu"]])), if (a) .scale_hyb(ph, log2_xi) else ph) }
  obs <- list(u = obs_of(ou, FALSE), c = obs_of(oc, FALSE))
  if (!is.null(log2_xi)) { obs$ua <- obs_of(ou, TRUE); obs$ca <- obs_of(oc, TRUE) }
  out <- list(gene = g)
  for (grp in grp_all) out[[paste0("cslope_", grp)]] <- unname(oc[[grp]][["beta1"]]) / log(2)
  ## put: the conditioned estimate with its bootstrap summary, and the paired change (unconditioned minus conditioned) with its interval
  put <- function(lab, nm, eu, ec, xu, xc, inf) {
    if (!is.finite(eu)) eu <- NA_real_
    if (!is.finite(ec)) ec <- NA_real_
    s <- .boot_summary(xc, inf); dd <- .boot_summary(xu - xc, inf)
    out[[paste0("c", lab, "_est")]] <<- ec; out[[paste0("c", lab, "_se")]] <<- unname(s[["se"]])
    out[[paste0("c", lab, "_lo")]] <<- unname(s[["lo"]]); out[[paste0("c", lab, "_hi")]] <<- unname(s[["hi"]])
    out[[paste0("d", lab, "_est")]] <<- eu - ec
    out[[paste0("d", lab, "_lo")]] <<- unname(dd[["lo"]]); out[[paste0("d", lab, "_hi")]] <<- unname(dd[["hi"]])
  }
  for (md in .OUT_MODES) for (q in names(.COND.QUANTITIES)) {
    nm <- paste0(q, "_", md); inf <- .NB.QUANTITIES[[q]]
    put(nm, nm, obs$u[[nm]], obs$c[[nm]], D$u[, nm], D$c[, nm], inf)
    if (!is.null(log2_xi) && md %in% .SHIFT.QUANTITIES[[q]]) put(paste0("a", nm), nm, obs$ua[[nm]], obs$ca[[nm]], D$ua[, nm], D$ca[, nm], inf)
  }
  data.frame(apply_gate(out, if (is.null(gates)) NULL else gates[g, ], map = .COND.GATE), row.names = NULL, check.names = FALSE)
}

## ============================================================
## 16. PLOIDY SHIFT AND DROPOUT CHECKS (Sections 2.6 and 2.7; Methods Appendix D)
## ============================================================

## ploidy_components(yc, ye, oc, oe, lc, le): the two-allele decomposition of the hybrid's noise and the ploidy shift (Methods Appendix D). yc and ye are
## genes x cells counts of the Hc and He alleles in the same cells, oc and oe their allele offsets L_Hc / D and L_He / D, and lc and le the allele libraries
## L_Hc and L_He themselves (Inf for counts that are Poisson given their offset, as in a simulation without libraries). Each allele's mean rate is the ratio
## of sums mu-hat = sum(y) / sum(O), and its scaled count y / (O mu-hat) has mean one. Given its library L and expression factor z, an allele count is
## binomial within L, so its factorial moment is E[y (y - 1) | L, z] = (O mu z)^2 (1 - 1 / L) exactly; dividing by (1 - 1 / L) makes the squared moment
## unbiased for E[z^2] given the share, and the two counts, binomial within separate libraries, need no factor in their product. The cell averages
##   zeta_Hc = mean(y_c (y_c - 1) / ((O_c mu_c)^2 (1 - 1 / L_c))),   zeta_He likewise,   zeta_x = mean(y_c y_e / (O_c O_e mu_c mu_e))
## estimate the second moments of the expression factors, E[z_Hc^2] = E[z_He^2] = 1 + phi_H and E[z_Hc z_He] = 1 + sigma2_v. Then
##   sigma2_v = zeta_x - 1 (extrinsic: the allele covariance),   sigma2_q = (zeta_Hc + zeta_He) / 2 - zeta_x (intrinsic),
## each truncated at zero; the untruncated values are returned as sigma2_v_raw and sigma2_q_raw, so the share truncated can be reported. With c_share = sum(y_c) / sum(y_c + y_e), the Hc share of the summed counts (the document's c), and
## omega = sigma2_q / (sigma2_v + sigma2_q):
##   Lambda     = -log2(1 - 2 c_share (1 - c_share) omega)   the fall in log2 phi when the two alleles are summed (0 when both variances are 0),
##   Lambda_raw = 2 c_share (1 - c_share) sigma2_q           the same fall on the raw scale.
## Returns a data frame, one row per gene, of c_share, sigma2_v and sigma2_q (the extrinsic and intrinsic variances), omega, Lambda, Lambda_raw,
## sigma2_v_raw and sigma2_q_raw (before truncation) and good (both allele means positive); genes that are not good have NA components. Genes are processed
## in blocks so the scaled-count matrices stay small.
ploidy_components <- function(yc, ye, oc, oe, lc, le, block = 500) {
  stopifnot(identical(dim(yc), dim(ye)), ncol(yc) == length(oc), length(oc) == length(oe), all(oc > 0), all(oe > 0), is.numeric(block), block >= 1,
            "lc and le are the allele libraries, one per cell, each above 1 (Inf for Poisson counts)" =
              is.numeric(lc) && is.numeric(le) && length(lc) == length(oc) && length(le) == length(oe) && all(lc > 1) && all(le > 1))
  n_g <- nrow(yc)
  fc <- oc^2 * (1 - 1 / lc); fe <- oe^2 * (1 - 1 / le)            # E[y (y - 1)] = (O mu z)^2 (1 - 1 / L) within a library of L
  nm <- c("c_share", "sigma2_v", "sigma2_q", "omega", "Lambda", "Lambda_raw", "sigma2_v_raw", "sigma2_q_raw")
  out <- matrix(NA_real_, n_g, length(nm), dimnames = list(rownames(yc), nm))
  for (rows in split(seq_len(n_g), ceiling(seq_len(n_g) / block))) {
    a <- yc[rows, , drop = FALSE]; b <- ye[rows, , drop = FALSE]
    mc <- rowSums(a) / sum(oc); me <- rowSums(b) / sum(oe)
    ok <- mc > 0 & me > 0
    mc[!ok] <- 1; me[!ok] <- 1                                    # placeholders; these rows are set to NA below
    sa <- sweep(a, 2, oc, "/") / mc; sb <- sweep(b, 2, oe, "/") / me          # scaled counts y / (O mu), mean one
    zeta_c <- rowMeans(sweep(a * (a - 1), 2, fc, "/")) / mc^2
    zeta_e <- rowMeans(sweep(b * (b - 1), 2, fe, "/")) / me^2
    zeta_x <- rowMeans(sa * sb)
    sv_raw <- zeta_x - 1; sq_raw <- 0.5 * (zeta_c + zeta_e) - zeta_x
    sv <- pmax(sv_raw, 0); sq <- pmax(sq_raw, 0)
    c_share <- rowSums(a) / (rowSums(a) + rowSums(b)); wt <- 2 * c_share * (1 - c_share)
    om <- ifelse(sv + sq > 0, sq / (sv + sq), NA_real_)
    res <- cbind(c_share, sv, sq, om, ifelse(is.finite(om), -log2(1 - wt * om), 0), wt * sq, sv_raw, sq_raw)
    res[!ok, ] <- NA_real_
    out[rows, ] <- res
  }
  data.frame(out, good = is.finite(out[, "c_share"]), row.names = rownames(yc))
}

## nb_dropout_aic: one gene's NB fit with and without a dropout (zero-inflation) term, compared by AIC. Both are maximum likelihood fits with the cell's
## offset: the NB has a mean rate and a dispersion; the zero-inflated NB adds pi, the probability that a cell's count is a structural zero, so
## Pr(0) = pi + (1 - pi) NB(0) and Pr(y > 0) = (1 - pi) NB(y). Each fit maximizes over (log mu, log phi[, logit pi]) from the ratio mean and the
## Cox-Reid dispersion, with log phi bounded to the pipeline's search range. dAIC = AIC_NB - AIC_ZINB, positive when the dropout term earns its parameter.
## Returns c(ll_nb, ll_zinb, pi, dAIC), NA for a gene with no counts.
nb_dropout_aic <- function(y, expo) {
  stopifnot(is.numeric(y), is.numeric(expo), length(y) == length(expo), all(expo > 0))
  out <- c(ll_nb = NA_real_, ll_zinb = NA_real_, pi = NA_real_, dAIC = NA_real_)
  if (sum(y) == 0 || length(y) < 3) return(out)
  f0 <- fit_dispersion(y, expo, "NB")
  lphi0 <- log(max(f0[["disp"]], exp(LOG.PHI.RANGE[[1]])))
  lo <- c(-Inf, LOG.PHI.RANGE[[1]]); hi <- c(Inf, LOG.PHI.RANGE[[2]])
  z0 <- y == 0
  ll_nb <- function(p) sum(dnbinom(y, size = exp(-p[2]), mu = exp(p[1]) * expo, log = TRUE))
  ll_zi <- function(p) { w <- plogis(p[3]); l0 <- dnbinom(0, size = exp(-p[2]), mu = exp(p[1]) * expo, log = TRUE)
                         sum(ifelse(z0, log(w + (1 - w) * exp(l0)), log1p(-w) + dnbinom(y, size = exp(-p[2]), mu = exp(p[1]) * expo, log = TRUE))) }
  a <- optim(c(log(f0[["mu"]]), lphi0), function(p) -ll_nb(p), method = "L-BFGS-B", lower = lo, upper = hi)
  b <- optim(c(a$par, qlogis(0.01)), function(p) -ll_zi(p), method = "L-BFGS-B", lower = c(lo, -20), upper = c(hi, 10))
  c(ll_nb = -a$value, ll_zinb = -b$value, pi = plogis(b$par[3]), dAIC = (2 * 2 + 2 * a$value) - (2 * 3 + 2 * b$value))
}

## ============================================================
## 17. TWO-TEST CLASSIFICATION (Section 3.1; Methods: Classification)
## ============================================================
## Per-gene calls take significance from the genome-wide BH q-values of the bootstrap sign tests in PR and direction from the estimates in BURST.CONTRASTS.
## Classifiers return the class as a plain character vector; the call site orders it with factor(x, levels = REG.CLASS / DOM.CLASS).
## Every scheme classifies a gene from two primary contrasts, X and Y, each tested for a difference from zero by the sign test with BH over the genome (PR), and
## splits the outcome with equivalence tests against the margin of the quantity (CLASS.MARGIN, equiv_boot_p()) and, when both primaries differ, with a third
## contrast. When X and Y share a sign the split contrast is X - Y; when they oppose it is X + Y:
##   scheme        X                  Y                  X - Y                 X + Y
##   regulation    cis                trans              cis - trans (cmt)     total (cis + trans)
##   inheritance   H - Pe (par_se)    H - Pc (par_sc)    total (Pc - Pe)       2 Delta_dom (mid)
##   trans_inh     He - Pe (inh_e)    Hc - Pc (inh_c)    trans                 2 Delta_dom (mid)
## The contrasts of the hybrid with the parents are those after the shared shift (dom_col()), which cancels in X - Y. The margin applies to each contrast as it is
## written: Delta_dom, not 2 Delta_dom. Outcomes:
##   neither differs     No difference: conserved when X and Y are both equivalent to zero, No difference otherwise
##   X only              the X group with the sub-label only (dominant in inheritance) when Y is equivalent to zero, the bare X group otherwise (Y may still
##                       differ by more than the margin)
##   Y only              the mirror
##   both, one sign      split by X - Y: equivalent, different (toward X when X - Y has the sign of X), or unresolved
##   both, opposite      split by X + Y: equivalent, different (toward X when X + Y has the sign of X), or unresolved
## A split contrast that is both equivalent and different has a real difference inside the margin and is read as equivalent. Each split test is adjusted by BH
## over the genes of its branch (the branch is fixed by the primary tests), so the false discovery rate of the splits holds within every branch. A gene whose
## X or Y has no q-value is not classified (NA); one whose X and Y both differ but whose signs are undefined is Ambiguous.

## .TWO.TEST.LABELS: the class of every outcome (<branch>_<split>: eq equivalent, u unresolved, x and y toward X and Y), by scheme. The group is what the
## primary tests establish and the text before any colon; a resolved split adds a sub-label, and an unresolved split leaves the bare group name. Every split
## has an equivalence outcome, a "differs" outcome for each direction the primary tests leave open, and the open outcome: two outcomes when one primary
## differs (the other cannot differ), four when both differ (equivalent, toward X, toward Y, open). Each branch is split by the contrast that answers its
## question: in regulation X - Y for one sign (which of cis and trans is larger) and X + Y for opposite signs (compensatory, or the larger part); in
## inheritance X + Y for opposite signs (additive, or partial toward a parent) and X - Y = Sc - Se for one sign, where the hybrid lies beyond both parents
## ("%OU": Overdominant when X > 0, above both, else Underdominant) and the split names the parent it lies nearer (nearer Sc when X - Y has the sign of X)
## or finds the parents alike. Flipping the signs of X and Y swaps which species is higher in regulation and leaves the class, but moves the hybrid from
## above both parents to below both in inheritance, which is why over- and underdominance are separate groups. Inheritance and trans inheritance share
## their labels. Sc is the Pc parent and Se the Pe parent; in trans inheritance the classes describe the hybrid trans environment
## (Sc-like: it acts as that of Pc).
.TWO.TEST.LABELS <- local({
  inh <- c(neither_eq = "No difference: conserved", neither_u = "No difference", x_eq = "Sc-like: dominant", x_u = "Sc-like",
           y_eq = "Se-like: dominant", y_u = "Se-like", same_eq = "%OU: parents alike", same_x = "%OU: nearer Sc", same_y = "%OU: nearer Se", same_u = "%OU",
           opposite_eq = "Between parents: additive", opposite_x = "Between parents: partial Sc", opposite_y = "Between parents: partial Se",
           opposite_u = "Between parents")
  list(regulation = c(neither_eq = "No difference: conserved", neither_u = "No difference", x_eq = "Cis: only", x_u = "Cis",
                      y_eq = "Trans: only", y_u = "Trans", same_eq = "Cis + trans: equal", same_x = "Cis + trans: cis larger",
                      same_y = "Cis + trans: trans larger", same_u = "Cis + trans", opposite_eq = "Opposing: compensatory",
                      opposite_x = "Opposing: cis larger", opposite_y = "Opposing: trans larger", opposite_u = "Opposing"),
       inheritance = inh, trans_inh = inh)
})

## .CIS_CLASSES: the regulatory classes with a significant cis contrast (branches x, same and opposite: the Cis, Cis + trans and Opposing groups);
## .TRANS_CLASSES: those with a significant trans contrast (branches y, same and opposite: the Trans, Cis + trans and Opposing groups).
.CIS_CLASSES   <- unname(.TWO.TEST.LABELS$regulation[grepl("^(x|same|opposite)_", names(.TWO.TEST.LABELS$regulation))])
.TRANS_CLASSES <- unname(.TWO.TEST.LABELS$regulation[grepl("^(y|same|opposite)_", names(.TWO.TEST.LABELS$regulation))])

## .two_test_branch: the branch of every gene from the q-values (qx, qy) and estimates (ex, ey) of the two primary contrasts: neither, x (X only), y (Y only),
## same (both, one sign), opposite (both, opposite signs), ambiguous (both, a sign undefined) or NA (a q-value missing). classify_two_test() splits the
## branches; stage_unsettled() reads which split tests decide a gene's class.
.two_test_branch <- function(qx, qy, ex, ey, sig = 0.05) {
  tested <- !is.na(qx) & !is.na(qy)
  sx <- tested & qx < sig; sy <- tested & qy < sig; sg <- sign(ex * ey)
  br <- rep(NA_character_, length(qx))
  br[tested & !sx & !sy] <- "neither"; br[sx & !sy] <- "x"; br[!sx & sy] <- "y"
  br[sx & sy] <- ifelse(sg[sx & sy] %in% 1, "same", ifelse(sg[sx & sy] %in% -1, "opposite", "ambiguous"))
  br
}

## .two_test_cols: the BURST.CONTRASTS column stems of the primary contrasts (x, y) and the split contrasts (s = X - Y, o = X + Y) of quantity q in one scheme,
## the contrasts of the hybrid with the parents after the shared shift (dom_col()), or before it with shifted = FALSE (the supplementary unshifted classes).
.two_test_cols <- function(q, scheme, shifted = TRUE) {
  h <- if (shifted) dom_col else function(q, md) paste0(q, "_", md)
  switch(scheme,
    regulation  = c(x = paste0(q, "_cis"), y = paste0(q, "_trans"), s = paste0(q, "_cmt"), o = paste0(q, "_total")),
    inheritance = c(x = h(q, "par_se"), y = h(q, "par_sc"), s = paste0(q, "_total"), o = h(q, "mid")),
    trans_inh   = c(x = h(q, "inh_e"), y = h(q, "inh_c"), s = paste0(q, "_trans"), o = h(q, "mid")))
}

## classify_two_test: the classes of one scheme for every gene from the genome-wide q-values of X and Y (qx, qy), the estimates of X, Y and the two split
## contrasts (ex, ey, es for X - Y, eo for X + Y), the equivalence p-values of X, Y and the split contrasts (pex, pey, pes, peo) and the sign-test p-values of
## the split contrasts (ps, po), with labels from .TWO.TEST.LABELS. Returns a data frame with the group (the text of the class before its colon), the class
## (every split), the branch of the primary tests (neither, x, y, same, opposite, ambiguous) and the split (equivalent, unresolved, toward_x, toward_y).
classify_two_test <- function(qx, qy, ex, ey, pex, pey, ps, pes, es, po, peo, eo, labels, sig = 0.05) {
  n <- length(qx)
  stopifnot(all(lengths(list(qy, ex, ey, pex, pey, ps, pes, es, po, peo, eo)) == n), is.character(labels),
            all(c(outer(c("neither", "x", "y"), c("eq", "u"), paste, sep = "_"), outer(c("same", "opposite"), c("eq", "x", "y", "u"), paste, sep = "_")) %in% names(labels)))
  bh_in <- function(p, sel) { q <- rep(NA_real_, n); k <- sel & !is.na(p); q[k] <- p.adjust(p[k], "BH"); !is.na(q) & q < sig }
  br <- .two_test_branch(qx, qy, ex, ey, sig)
  split <- rep(NA_character_, n)
  b <- br %in% "neither"; split[b] <- ifelse((bh_in(pex, b) & bh_in(pey, b))[b], "equivalent", "unresolved")
  b <- br %in% "x"; split[b] <- ifelse(bh_in(pey, b)[b], "equivalent", "unresolved")
  b <- br %in% "y"; split[b] <- ifelse(bh_in(pex, b)[b], "equivalent", "unresolved")
  for (s in list(list(b = "same", p = ps, pe = pes, e = es), list(b = "opposite", p = po, pe = peo, e = eo))) {
    b <- br %in% s$b; eq <- bh_in(s$pe, b); df <- bh_in(s$p, b); tw <- sign(s$e) * sign(ex)
    split[b] <- ifelse(eq[b], "equivalent", ifelse(df[b] & tw[b] %in% 1, "toward_x", ifelse(df[b] & tw[b] %in% -1, "toward_y", "unresolved")))
  }
  key <- ifelse(br %in% c("neither", "x", "y", "same", "opposite"), paste0(br, "_", c(equivalent = "eq", unresolved = "u", toward_x = "x", toward_y = "y")[split]), NA_character_)
  cls <- unname(labels[key])
  ou <- grepl("%OU", cls, fixed = TRUE)                       # Overdominant or Underdominant by the sign of X: the hybrid above or below both parents
  cls[ou] <- paste0(ifelse(ex[ou] > 0, "Overdominant", "Underdominant"), sub("%OU", "", cls[ou], fixed = TRUE))
  cls[br %in% "ambiguous"] <- "Ambiguous"
  grp <- ifelse(is.na(cls), NA_character_, sub(": .*$", "", cls))
  data.frame(group = grp, class = cls, branch = br, split = split, stringsAsFactors = FALSE)
}

## .two_test_descriptors: the two descriptors of a scheme from the estimates of X and Y, for genes and pairs alike: the share 100 |X| / (|X| + |Y|) and the
## bounded ratio rho, the smaller diagonal over the larger, one function of (X, Y) in every scheme: (X - Y) / (X + Y) where X and Y share a sign and
## (X + Y) / (X - Y) where they oppose, so k_cis or 1/k_cis in regulation and d/a or a/d in the inheritance schemes, always within +-1.
.two_test_descriptors <- function(X, Y) list(share = 100 * abs(X) / (abs(X) + abs(Y)), rho = ifelse(X * Y >= 0, (X - Y) / (X + Y), (X + Y) / (X - Y)))

## two_test_class: classify_two_test() for one quantity and scheme, aligned to the rows of contrasts (BURST.CONTRASTS): the q-values of X and Y from pr
## (PR, matched by gene), every other input from contrasts. Adds the two descriptors of the scheme from the estimates of X and Y, never tested (Methods: Descriptors): the share,
## 100 |X| / (|X| + |Y|), and the ratio of the other diagonal to the total, both functions of the direction of (X, Y) alone. Regulation: pct_cis (% cis) and
## k_cis = (cis - trans) / (cis + trans) (1 all cis, -1 all trans, 0 equal). Inheritance: pct_sc (% Sc, the position of the hybrid from Se, 0, to Sc, 100)
## and k_dom = (X + Y) / (X - Y) = 2 Delta_dom / total, the degree of dominance (1 at Sc, -1 at Se, 0 at the midparent). Trans inheritance: pct_sc_trans and
## k_dom_trans = 2 Delta_dom / trans. Given the quadrant the class fixes, each descriptor determines the other: share = (1 + ratio) / 2 where the parts add
## to the total and (1 + ratio) / (2 ratio) where they oppose. shifted = FALSE classifies the inheritance schemes on the contrasts before the shared shift (a
## supplement; regulation is the same either way). margin = "lo" or "hi" reads the equivalence tests at the multiples .MARGIN.SENS of the margin (the
## margin sensitivity of Section 3). A missing column stops with a message naming it.
two_test_class <- function(contrasts, pr, quantity = .CLASS.QUANTITIES, scheme = names(.TWO.TEST.LABELS), sig = 0.05, shifted = TRUE,
                           margin = c("main", names(.MARGIN.SENS))) {
  quantity <- match.arg(quantity); scheme <- match.arg(scheme); margin <- match.arg(margin)
  stopifnot(is.logical(shifted), length(shifted) == 1, !is.na(shifted))
  cols <- .two_test_cols(quantity, scheme, shifted)
  pe <- if (margin == "main") "pe" else paste0("pe_", margin)
  miss <- c(setdiff(paste0(cols[c("x", "y")], "_q"), names(pr)),
            setdiff(c(paste0(cols, "_est"), paste0(cols, "_", pe), paste0(cols[c("s", "o")], "_p")), names(contrasts)))
  if (length(miss)) stop(sprintf("two_test_class(): missing %s. Run gene_boot.R with CLASS.MARGIN (and stage 2 for the shifted contrasts).", paste(miss, collapse = ", ")))
  i <- match(contrasts$gene, pr$gene)
  v <- function(k, s) contrasts[[paste0(cols[[k]], "_", s)]]
  r <- classify_two_test(qx = pr[[paste0(cols[["x"]], "_q")]][i], qy = pr[[paste0(cols[["y"]], "_q")]][i], ex = v("x", "est"), ey = v("y", "est"),
                         pex = v("x", pe), pey = v("y", pe), ps = v("s", "p"), pes = v("s", pe), es = v("s", "est"),
                         po = v("o", "p"), peo = v("o", pe), eo = v("o", "est"), labels = .TWO.TEST.LABELS[[scheme]], sig = sig)
  ## Every scheme returns all six descriptor columns, NA where they do not apply, so the tables of all schemes bind into one.
  X <- v("x", "est"); Y <- v("y", "est"); na <- rep(NA_real_, nrow(contrasts)); ds <- .two_test_descriptors(X, Y)
  ratio <- if (scheme == "regulation") (X - Y) / (X + Y) else (X + Y) / (X - Y)
  nm <- switch(scheme, regulation = c("pct_cis", "k_cis"), inheritance = c("pct_sc", "k_dom"), trans_inh = c("pct_sc_trans", "k_dom_trans"))
  d <- setNames(rep(list(na), 6), c("pct_cis", "k_cis", "pct_sc", "k_dom", "pct_sc_trans", "k_dom_trans")); d[[nm[1]]] <- ds$share; d[[nm[2]]] <- ratio
  d$rho <- ds$rho
  data.frame(gene = contrasts$gene, quantity = quantity, scheme = scheme, r, d, stringsAsFactors = FALSE, check.names = FALSE)
}

## reg_class_vec: the regulatory class (REG.CLASS, every equivalence split) of every gene for one quantity, from two_test_class(scheme = "regulation"); NA where
## cis or trans has no q-value.
reg_class_vec <- function(contrasts, pr, quantity = .CLASS.QUANTITIES, sig = 0.05) {
  two_test_class(contrasts, pr, match.arg(quantity), "regulation", sig)$class
}

## dom_class_vec: the inheritance class of every gene for one quantity: ref "total" the inheritance scheme (the hybrid against each parent, DOM.CLASS), ref
## "trans" trans inheritance (each hybrid allele against its parent, TDOM.CLASS), from two_test_class().
dom_class_vec <- function(contrasts, pr, quantity = .CLASS.QUANTITIES, ref = c("total", "trans"), sig = 0.05) {
  ref <- match.arg(ref)
  two_test_class(contrasts, pr, match.arg(quantity), if (ref == "total") "inheritance" else "trans_inh", sig)$class
}

## clean_reg: sets "Ambiguous" to NA, so overlap statistics and tables see only the REG.CLASS levels.
clean_reg <- function(v) {
  v[v == "Ambiguous"] <- NA
  v
}

## class_precision: how precisely the two primary contrasts of one scheme and quantity are measured, which sets which classes can be reached. An "only" or
## "dominant" class needs the other primary to be shown equivalent to zero, which needs its SE below about delta / 1.645 (the one-sided 5% point), so the
## less precise primary makes the other side's "only" class harder to reach. For the genes with both primary estimates (all genes, and by decile of the
## expression level expr when given), returns the median SE of X and of Y, their ratio, and the share of genes whose SE of X (and of Y) lies below
## delta / 1.645. Reported beside the class counts (Section 3, CLASS.PRECISION).
class_precision <- function(contrasts, quantity = .CLASS.QUANTITIES, scheme = names(.TWO.TEST.LABELS), delta, expr = NULL, n_bins = 10) {
  quantity <- match.arg(quantity); scheme <- match.arg(scheme)
  stopifnot(is.numeric(delta), length(delta) == 1, is.finite(delta), delta > 0, is.null(expr) || length(expr) == nrow(contrasts))
  cols <- .two_test_cols(quantity, scheme)
  sx <- contrasts[[paste0(cols[["x"]], "_se")]]; sy <- contrasts[[paste0(cols[["y"]], "_se")]]
  ok <- is.finite(sx) & is.finite(sy) & is.finite(contrasts[[paste0(cols[["x"]], "_est")]]) & is.finite(contrasts[[paste0(cols[["y"]], "_est")]])
  bin <- rep("all", length(sx))
  if (!is.null(expr)) { ok <- ok & is.finite(expr); bin[ok] <- as.character(cut(rank(expr[ok]), n_bins, labels = FALSE)) }
  lim <- delta / qnorm(0.95)
  one <- function(k, lab) data.frame(scheme = scheme, quantity = quantity, decile = lab, genes = sum(k),
                                median_se_x = median(sx[k]), median_se_y = median(sy[k]), se_ratio_x_y = median(sx[k]) / median(sy[k]),
                                frac_x_resolvable = mean(sx[k] < lim), frac_y_resolvable = mean(sy[k] < lim))
  rows <- c(list(one(ok, "all")), if (!is.null(expr)) lapply(as.character(seq_len(n_bins)), function(b) one(ok & bin == b, b)))
  do.call(rbind, rows)
}

## ============================================================
## 18. COMPARING QUANTITIES BY THEIR TRUE EFFECTS (Section 3.1)
## ============================================================

## eb_effect_share: the distribution of true effects behind one contrast across genes, from the estimates and their bootstrap SEs, so quantities measured with
## different precision can be compared without discarding genes or precision. Each estimate is taken as its true effect plus a normal error with its own SE,
## and the true effects as a mixture of a point mass at zero and zero-centred normals on a fixed grid of SDs (from min(se) / 10 to 2 sqrt(max(est^2 - se^2)),
## at least 2 min(se)),
## whose weights are estimated by EM with a pseudocount of 9 on the null weight, the adaptive shrinkage prior of Stephens 2016
## (https://doi.org/10.1093/biostatistics/kxw041), written out here rather than taken from the ashr package. Returns, for the genes with a finite estimate and
## SE, the estimated null weight, the share of genes whose true effect exceeds each margin in delta (|effect| > delta), the SD of the true effects, and 95%
## percentile intervals of the shares and the SD from B gene resamples (with_local_seed(seed)).
eb_effect_share <- function(est, se, delta, B = 200, seed = 1, n_grid = 20, max_iter = 5000, tol = 1e-9) {
  stopifnot(length(est) == length(se), is.numeric(delta), length(delta) >= 1, all(delta > 0), B >= 0)
  ok <- is.finite(est) & is.finite(se) & se > 0; x <- est[ok]; s <- se[ok]
  if (length(x) < 20) return(NULL)
  hi <- 2 * sqrt(max(x^2 - s^2, min(s)^2)); sk <- c(0, exp(seq(log(min(s) / 10), log(hi), length.out = n_grid)))
  ## EM on the mixture weights, stopped when the penalized log-likelihood gains less than tol per gene; the resamples start from the observed weights
  fit <- function(x, s, w = rep(1 / length(sk), length(sk))) {
    L <- vapply(sk, function(v) dnorm(x, 0, sqrt(v^2 + s^2)), numeric(length(x))); pc <- c(9, rep(0, length(sk) - 1)); ll0 <- -Inf
    for (it in seq_len(max_iter)) {
      mx <- drop(L %*% w); ll <- sum(log(mx)) + sum(pc * log(pmax(w, 1e-300)))
      if (ll - ll0 < tol * length(x)) break; ll0 <- ll
      w <- (w * drop(crossprod(L, 1 / mx)) + pc) / (nrow(L) + sum(pc))         # EM step: each component's posterior weight summed over genes
    }
    structure(c(pi0 = w[1], setNames(vapply(delta, function(d) sum(w[-1] * 2 * pnorm(-d / sk[-1])), numeric(1)), paste0("share_", seq_along(delta))),
                sd = sqrt(sum(w * sk^2))), w = w)
  }
  pt <- fit(x, s); w0 <- attr(pt, "w"); attr(pt, "w") <- NULL
  bs <- if (B > 0) with_local_seed(seed, vapply(seq_len(B), function(b) { i <- sample.int(length(x), replace = TRUE); as.vector(fit(x[i], s[i], w0)) },
                                                numeric(length(pt))))
  if (B > 0) rownames(bs) <- names(pt)
  ci <- if (B > 0) apply(bs, 1, quantile, c(0.025, 0.975), na.rm = TRUE) else matrix(NA_real_, 2, length(pt), dimnames = list(NULL, names(pt)))
  c(n = length(x), pt, setNames(ci[1, ], paste0(names(pt), "_lo")), setNames(ci[2, ], paste0(names(pt), "_hi")))
}

## effect_share_row: one row of the comparison of quantities by their true effects (Section 3, EFFECT.SIZES): eb_effect_share() on contrast md of quantity q
## (after the shared shift where it applies, dom_col()) over the genes of bc, at the quantity's own margin (half of it for Delta_dom, as the tests use) and at
## the common margin log2(1.15) for every quantity, so the mean and the noise quantities are compared on one scale.
effect_share_row <- function(q, md, bc, margin, common = log2(1.15), B = 100, seed = 1) {
  stopifnot(q %in% names(margin), is.numeric(common), common > 0)
  k <- dom_col(q, md); own <- unname(margin[[q]]) * (if (md == "mid") 0.5 else 1)
  r <- eb_effect_share(bc[[paste0(k, "_est")]], bc[[paste0(k, "_se")]], c(own, common), B = B, seed = seed)
  if (is.null(r)) return(NULL)
  data.frame(quantity = q, mode = md, margin_own = own, margin_common = common, n = r[["n"]], pi0 = r[["pi0"]],
             share_own = r[["share_1"]], share_own_lo = r[["share_1_lo"]], share_own_hi = r[["share_1_hi"]],
             share_common = r[["share_2"]], share_common_lo = r[["share_2_lo"]], share_common_hi = r[["share_2_hi"]],
             sd_true = r[["sd"]], sd_true_lo = r[["sd_lo"]], sd_true_hi = r[["sd_hi"]], row.names = NULL)
}

## ============================================================
## 19. CLASS FIGURES AND GENE-LEVEL SCATTERS (Section 3)
## ============================================================

## Labels of the burst quantities, shared by the figure functions below.
QUANTITY.LABEL <- c(mean = "mean", disp = "dispersion", bsize = "burst size", kbal = "frequency-size balance", mdisp = "mean-adjusted dispersion")

## .class_axis: the x axis of a class plot with one position per level (at). With levels written "<group>: <sub-label>" (the two-test classes), each
## position is labelled by its sub-label and each run of positions of one group by the group name beneath them, over a rule that spans the run (broken onto
## one word per line when it is wider than the run); a bare group name (an unresolved split, or a group of one class such as Overdominant) labels its own
## position, and a group of one position takes no heading. Shared by class_count_barplot() and class_descriptor_plot(), so both read the same.
.class_axis <- function(at, levels) {
  sub_ok <- grepl(": ", levels, fixed = TRUE); grp <- sub(": .*$", "", levels); lab <- ifelse(sub_ok, sub("^[^:]*: ", "", levels), levels)
  axis(1, at = at, labels = lab, las = 2, tick = FALSE)
  line <- max(strwidth(lab, units = "inches", cex = par("cex.axis"))) / par("csi") + 1.3
  r <- rle(grp); end <- cumsum(r$lengths); start <- end - r$lengths + 1
  for (k in seq_along(r$values)) {
    if (start[k] == end[k]) next
    axis(1, at = c(at[start[k]] - 0.4, at[end[k]] + 0.4), labels = FALSE, line = line, tck = 0)
    g <- r$values[k]; if (strwidth(g, units = "user", cex = 0.75) > at[end[k]] - at[start[k]] + 0.8) g <- gsub(" ", "\n", g, fixed = TRUE)
    mtext(g, side = 1, line = line + 0.3, at = mean(at[start[k]:end[k]]), cex = 0.75, padj = 1)
  }
}

## class_count_barplot: the number of genes in each class, in the order and colours of levels and cols; the two-test classes take the grouped axis of
## .class_axis(), and levels with no "<group>: " at all (co-expression pairs) are labelled as they are.
class_count_barplot <- function(cls, levels, cols, main, ylab = "# of genes") {
  tab <- table(factor(cls, levels = levels))
  if (!any(grepl(": ", levels, fixed = TRUE))) return(invisible(barplot(tab, col = cols, las = 2, ylab = ylab, border = NA, main = main)))
  bp <- barplot(tab, col = cols, ylab = ylab, border = NA, main = main, axisnames = FALSE)
  .class_axis(bp, levels)
  invisible(bp)
}

## class_descriptor_plot: one descriptor of one scheme and quantity (CLASS.TABLE rows, two_test_class()) within each class: what "share" plots the share
## (pct_cis, pct_sc or pct_sc_trans, 0 to 100, guides at 0, 50 and 100), what "ratio" the bounded ratio of the two diagonals, the smaller over the larger:
## the ratio of the scheme (k_cis or k_dom = d/a, k_dom_trans) where it lies within +-1, and its inverse where it lies beyond (column rho, guides at -1, 0, 1).
## Within +-1 the ratio is k_cis where cis and trans add (Cis + trans; 1 all cis, -1 all trans) and d/a where the hybrid lies between the parents; beyond, its
## inverse is 1/k_cis = (cis + trans) / (cis - trans) where they oppose (the net change over the gross, 0 when fully compensated) and a/d where the hybrid
## lies beyond both parents. In both schemes the bounded ratio is (X - Y) / (X + Y) where X and Y share a sign and (X + Y) / (X - Y) where they oppose, one
## function of (X, Y), continuous at +-1. Each gene is a point in its class's colour, jittered across the class, with the class median as a black bar; the
## groups whose parts oppose (Opposing, Overdominant, Underdominant), where the ratio is inverted, are shaded and labelled 1/k or a/d. Returns the genes
## plotted per class.
class_descriptor_plot <- function(tab, scheme, quantity, what = c("share", "ratio"), levels, cols, main = NULL) {
  what <- match.arg(what)
  stopifnot(scheme %in% names(.TWO.TEST.LABELS), length(cols) == length(levels))
  nm <- if (what == "share") c(regulation = "pct_cis", inheritance = "pct_sc", trans_inh = "pct_sc_trans")[[scheme]] else
    c(regulation = "k_cis", inheritance = "k_dom", trans_inh = "k_dom_trans")[[scheme]]
  rows <- tab[tab$scheme == scheme & tab$quantity == quantity & tab$class %in% levels, ]
  y <- if (what == "ratio") rows$rho else rows[[nm]]; x <- match(rows$class, levels)
  ok <- is.finite(y)
  ylim <- if (what == "share") c(0, 100) else c(-1, 1.06)
  yl <- c(pct_cis = "% cis", pct_sc = "% Sc (hybrid from Se, 0, to Sc, 100)", pct_sc_trans = "% Sc, trans environment",
          k_cis = "k_cis, or 1/k_cis where the parts oppose", k_dom = "d/a, or a/d beyond both parents", k_dom_trans = "d/a (trans), or a/d beyond both")[[nm]]
  plot(NA, xlim = c(0.5, length(levels) + 0.5), ylim = ylim, xaxt = "n", xlab = "", ylab = yl, main = if (is.null(main)) paste(quantity, scheme) else main)
  ## the groups whose quadrant puts the parts against each other, where the ratio is drawn inverted (1/k_cis, a/d), shaded and labelled at the top
  if (what == "ratio") {
    j <- which(sub(": .*$", "", levels) %in% c("Opposing", "Overdominant", "Underdominant"))
    if (length(j)) { rect(j - 0.5, -1.1, j + 0.5, 1.1, col = adjustcolor(COLOR.GREY[["mid"]], 0.12), border = NA)
                     text(j, 1.04, if (scheme == "regulation") "1/k" else "a/d", cex = 0.6, font = 3) }
  }
  abline(h = if (what == "share") c(0, 50, 100) else c(-1, 0, 1), col = COLOR.GREY[["mid"]], lty = 3)
  points(x[ok] + runif(sum(ok), -0.3, 0.3), y[ok], pch = 16, cex = 0.35, col = adjustcolor(cols[x[ok]], 0.7))
  med <- tapply(y[ok], factor(x[ok], levels = seq_along(levels)), median)
  i <- which(is.finite(med)); segments(i - 0.38, med[i], i + 0.38, lwd = 2.2)
  .class_axis(seq_along(levels), levels)
  invisible(table(factor(rows$class[ok], levels = levels)))
}

## STATE.PCH: the plotting symbols of the gene-level scatters: unflagged genes as filled circles; genes whose call the state program carries (state_flag_vec())
## as open triangles, genes whose moment estimate lies outside the Cox-Reid interval (moment_flag_vec()) as open squares and genes with both flags as open
## diamonds, in the same colour and drawn on top.
STATE.PCH <- c(unflagged = 16, flagged = 2, moment = 0, both = 5)

## .any_flag: TRUE for each row of bc where any of the flag columns cols that bc holds is TRUE; absent columns and NA count as unflagged.
.any_flag <- function(bc, cols) {
  cols <- intersect(cols, names(bc))
  if (!length(cols)) return(rep(FALSE, nrow(bc)))
  m <- as.matrix(bc[cols])
  rowSums(matrix(m %in% TRUE, nrow(m))) > 0
}

## state_flag_vec: for each gene (row of BURST.CONTRASTS), TRUE when any of the given quantity and mode combinations carries a state flag
## (stateflag_<quantity>_<mode>, or stateflag_a<quantity>_<mode> where the shared shift moves the contrast; set in analysis.R Section 2.5: a significant call whose conditioned interval contains zero and whose change under conditioning
## excludes zero). Absent columns count as unflagged, so the figures draw without flags when the conditioned layer has not been added.
state_flag_vec <- function(bc, quantities, modes) {
  cols <- paste0("stateflag_", unlist(lapply(quantities, function(q) vapply(modes, function(m) if (q %in% names(.SHIFT.QUANTITIES)) dom_col(q, m) else paste0(q, "_", m), ""))))
  .any_flag(bc, cols)          # the shifted contrast where the shared shift moves it, as the scatters draw it
}

## moment_flag_vec: for each gene (row of BURST.CONTRASTS), TRUE when any of the given quantity and mode combinations carries the moment flag
## (w<quantity>_<mode>_flag, set in analysis.R Section 2.3: the weighted moment estimate lies outside the 95% percentile interval of the Cox-Reid estimate from
## the gene's final bootstrap stage). The mean has no
## moment estimate; absent columns count as unflagged.
moment_flag_vec <- function(bc, quantities, modes) .any_flag(bc, as.vector(outer(quantities, modes, function(q, m) paste0("w", q, "_", m, "_flag"))))

## .se_scatter(): square scatter of y against x, the shared body of plot_contrast_scatter(), plot_cis_trans_class(),
## plot_dom_class() and plot_coexpr_scatter(). sx, sy are SEs drawn as bars behind the points (NULL draws none).
## bar_col is one colour or list(x, y) with one colour per bar on each axis (already restricted to the plotted points); pt_col is one colour or one per point. legend_labels with legend_cols adds a top-left legend. With diagonals = TRUE both axes
## share one symmetric range (unless lim is given) and the dotted +/-45 degree lines are drawn, so
## same-direction and opposite-direction changes are readable. With diagonals = FALSE each axis gets its
## own symmetric range. Only points with a finite x, y and (when given) SEs are drawn. flag marks the genes whose call the state program carries
## (state_flag_vec()) and mflag the genes whose moment estimate lies outside the Cox-Reid interval (moment_flag_vec()): flagged genes are drawn after the
## others, in their point colour, with a larger open symbol: triangle (state), square (moment) or diamond (both) (STATE.PCH); the legend adds the symbols in grey.
.se_scatter <- function(x, sx = NULL, y, sy = NULL, xlab, ylab, main, lim = NULL, diagonals = TRUE, bar_col = NULL, pt_col,
                        pt_cex = 0.5, legend_labels = NULL, legend_cols = NULL, flag = NULL, mflag = NULL) {
  ok <- is.finite(x) & is.finite(y)
  if (!is.null(sx)) ok <- ok & is.finite(sx) & is.finite(sy)
  if (is.null(flag)) flag <- rep(FALSE, length(ok))
  if (is.null(mflag)) mflag <- rep(FALSE, length(ok))
  stopifnot(length(flag) == length(ok), length(mflag) == length(ok))
  x <- x[ok]; y <- y[ok]; flag <- flag[ok] %in% TRUE; mflag <- mflag[ok] %in% TRUE
  if (length(pt_col) == length(ok)) pt_col <- pt_col[ok]
  bars <- !is.null(sx)
  if (bars) { sx <- sx[ok]; sy <- sy[ok] } else sx <- sy <- numeric(length(x))
  if (diagonals) {
    if (is.null(lim)) { m <- max(abs(c(x + sx, x - sx, y + sy, y - sy)), na.rm = TRUE); lim <- c(-m, m) }
    xlim <- ylim <- lim
  } else {
    xlim <- c(-1, 1) * max(abs(c(x + sx, x - sx)), na.rm = TRUE)   # symmetric about zero, covering value +/- error
    ylim <- c(-1, 1) * max(abs(c(y + sy, y - sy)), na.rm = TRUE)
  }
  op <- par(pty = "s"); on.exit(par(op))
  plot(NA, xlim = xlim, ylim = ylim, xlab = xlab, ylab = ylab, main = main)
  if (diagonals) { abline(0, 1, lty = 3, col = COLOR.GREY[["mid"]]); abline(0, -1, lty = 3, col = COLOR.GREY[["mid"]]) }
  abline(h = 0, v = 0, col = COLOR.GREY[["dark"]])
  if (bars) {
    segments(x - sx, y, x + sx, y, col = if (is.list(bar_col)) bar_col$x else bar_col)
    segments(x, y - sy, x, y + sy, col = if (is.list(bar_col)) bar_col$y else bar_col)
  }
  pt_col <- rep_len(pt_col, length(x))
  kind <- c("unflagged", "flagged", "moment", "both")[1 + flag + 2 * mflag]
  plain <- kind == "unflagged"
  points(x[plain], y[plain], pch = STATE.PCH[["unflagged"]], cex = pt_cex, col = pt_col[plain])
  points(x[!plain], y[!plain], pch = STATE.PCH[kind[!plain]], cex = pt_cex * 1.6, col = pt_col[!plain])
  n_leg <- length(legend_labels); extra <- intersect(c("flagged", "moment", "both"), kind)
  legend_labels <- c(legend_labels, c(flagged = "carried by state program", moment = "moment estimate outside CR interval", both = "both")[extra])
  legend_cols <- c(legend_cols, rep(COLOR.GREY[["dark"]], length(extra)))
  if (length(legend_labels)) legend("topleft", legend = legend_labels, col = legend_cols, bty = "n", cex = 0.8,
                                    pch = c(rep(STATE.PCH[["unflagged"]], n_leg), STATE.PCH[extra]))
}

## plot_contrast_scatter: one gene-level contrast scatter with SE bars, drawn by .se_scatter(). type picks
## the pairing and what its argument:
##   "cis_trans"      what is a quantity ("mean", "disp", "bsize", "kbal"): cis (x) vs trans (y) on one
##                    symmetric range, so the dotted +/-45 degree lines (same direction, compensatory) are
##                    meaningful. lim overrides that range (the mode types take their own range).
##   "mean_disp"      what is a mode: mean (x) vs dispersion (NB phi, y) contrast on one symmetric
##                    range. The tilt of the cloud is not the true slope; the attenuation-corrected coupling is
##                    given by eiv_components() (analysis.R Sections 2.3 and 3.7).
##   "burst_kinetics" what is a mode: rotated coordinates that separate net mean change from the
##                    frequency/size balance: x = net mean change (the mean contrast, mean partition),
##                    y = kinetic balance (-mean - 2 disp, both from the kinetic balance partition; above zero
##                    frequency-led, below size-led). Each axis gets its own symmetric range. Both columns
##                    carry SEs from the bootstrap replicates (boot_contrasts_one()).
plot_contrast_scatter <- function(contrasts, type = c("cis_trans", "mean_disp", "burst_kinetics"), what, main = NULL, lim = NULL,
                                  bar_col = adjustcolor(COLOR.GREY[["dark"]], 0.33), pt_col = "black") {
  type <- match.arg(type)
  diagonals <- type != "burst_kinetics"
  if (type == "cis_trans") {
    quantity <- match.arg(what, c("mean", "disp", "bsize", "kbal"))
    lab <- QUANTITY.LABEL[[quantity]]
    if (is.null(main)) main <- lab
    cols <- paste0(quantity, c("_cis_est", "_cis_se", "_trans_est", "_trans_se"))
    xlab <- paste(lab, "cis (log2)"); ylab <- paste(lab, "trans (log2)")
    flag <- state_flag_vec(contrasts, quantity, c("cis", "trans")); mflag <- moment_flag_vec(contrasts, quantity, c("cis", "trans"))
  } else {
    mode <- match.arg(what, .OUT_MODES)
    lim <- NULL
    if (type == "mean_disp") {
      if (is.null(main)) main <- paste0("mean vs noise: ", mode)
      cols <- paste0(c("mean_", "mean_", "disp_", "disp_"), mode, c("_est", "_se", "_est", "_se"))
      xlab <- "mean (log2)"; ylab <- "dispersion (log2)"
      flag <- state_flag_vec(contrasts, c("mean", "disp"), mode); mflag <- moment_flag_vec(contrasts, "disp", mode)
    } else {
      if (is.null(main)) main <- paste0("burst kinetics: ", mode)
      cols <- paste0(c("mean_", "mean_", "kbal_", "kbal_"), mode, c("_est", "_se", "_est", "_se"))
      xlab <- "net mean change (log2)"; ylab <- "kinetic balance, log2 (burst frequency / burst size)"
      flag <- state_flag_vec(contrasts, c("mean", "kbal"), mode); mflag <- moment_flag_vec(contrasts, "kbal", mode)
    }
  }
  v <- contrasts[cols]
  .se_scatter(v[[1]], v[[2]], v[[3]], v[[4]], xlab = xlab, ylab = ylab, main = main, lim = lim, diagonals = diagonals,
              bar_col = bar_col, pt_col = pt_col, flag = flag, mflag = mflag)
}

## se_alpha_col: maps a vector of SEs to per-point bar colors. Precise (small-SE) estimates get
## a more opaque bar and imprecise (large-SE) ones fade toward the background. lo/hi are the
## SE quantiles anchoring the high- and low-opacity ends of the ramp.
se_alpha_col <- function(se, base_col = COLOR.GREY[["dark"]], lo = 0.05, hi = 0.9, alpha_range = c(0.08, 0.4)) {
  stopifnot(is.numeric(lo), is.numeric(hi), lo >= 0, hi <= 1, lo < hi,
            is.numeric(alpha_range), length(alpha_range) == 2, all(alpha_range >= 0 & alpha_range <= 1))
  rng <- if (any(is.finite(se))) quantile(se[is.finite(se)], c(lo, hi)) else c(0, 0)
  width <- rng[2] - rng[1]
  ## SEs with no spread (all equal) are all equally precise; a missing SE gets the faintest bar
  w   <- if (width > 0) 1 - pmin(pmax((se - rng[1]) / width, 0), 1) else rep(1, length(se))   # w = 1 for precise, 0 for noisy
  w[!is.finite(w)] <- 0
  a   <- alpha_range[1] + diff(alpha_range) * w
  # col2rgb()/rgb() are vectorized, so building the RGBA color directly gives every point
  # its own opacity (adjustcolor() accepts a single alpha value).
  rgb_base <- grDevices::col2rgb(base_col) / 255
  grDevices::rgb(rgb_base[1], rgb_base[2], rgb_base[3], alpha = a)
}

## plot_cis_trans_class: cis (x) vs trans (y) divergence for one quantity, points colored by
## regulatory class. All SE bars are drawn before the points so bars sit behind them; bar
## opacity follows se_alpha_col() so imprecise bars recede. Points are solid, matching the
## Figure 5 dominance panels.
plot_cis_trans_class <- function(contrasts, pr, quantity = c("mean", "disp", "bsize", "kbal"), sig = 0.05, main = NULL, lim = NULL, bar_col = COLOR.GREY[["dark"]], colors = setNames(COLOR.LIST.1[seq_along(REG.CLASS)], REG.CLASS)) {
  quantity <- match.arg(quantity)
  lab <- QUANTITY.LABEL[[quantity]]
  cx <- contrasts[[paste0(quantity,"_cis_est")]];  sx <- contrasts[[paste0(quantity,"_cis_se")]]
  cy <- contrasts[[paste0(quantity,"_trans_est")]]; sy <- contrasts[[paste0(quantity,"_trans_se")]]
  cls <- reg_class_vec(contrasts, pr, quantity, sig)
  ok  <- is.finite(cx)&is.finite(cy)&is.finite(sx)&is.finite(sy)&cls %in% REG.CLASS
  if (is.null(main)) main <- paste0(lab,": cis vs trans")
  .se_scatter(cx[ok], sx[ok], cy[ok], sy[ok], xlab = "log2(Sc/Se) in hybrid", ylab = "parents - hybrid (log2)", main = main, lim = lim,
              bar_col = list(x = se_alpha_col(sx[ok], bar_col), y = se_alpha_col(sy[ok], bar_col)), pt_col = colors[match(cls[ok], REG.CLASS)],
              legend_labels = REG.CLASS, legend_cols = colors, flag = state_flag_vec(contrasts, quantity, c("cis", "trans"))[ok],
              mflag = moment_flag_vec(contrasts, quantity, c("cis", "trans"))[ok])
  invisible(cls[ok])
}

## sig_hist_panel: histogram of one contrast (quantity, mode) with the genes significant at q < sig shaded by
## direction (Sc-higher up, Se-higher dn). Breaks span the full range of the estimate, rounded outward to a
## multiple of brk, so every gene is counted and bin edges stay on one grid; the x window is only the visible
## range. Dispersion spans a narrower range and uses finer bins. ymax is the top of the y axis.
sig_hist_panel <- function(contrasts, pr, mode, quantity, ymax, sig = 0.05, up = SPECIES.COLOR[["Sc"]], dn = SPECIES.COLOR[["Se"]]) {
  x <- contrasts[[paste0(quantity, "_", mode, "_est")]]
  q <- pr[[paste0(quantity, "_", mode, "_q")]]
  fine <- quantity == "disp"
  brk  <- if (fine) 0.05 else 0.1
  xlim <- if (fine) c(-2.5, 2.5) else c(-5, 5)
  ylim <- c(0, ymax)
  xlab <- paste0(c(total = "parents", cis = "cis", trans = "trans")[[mode]], " log2(Sc/Se) ", QUANTITY.LABEL[[quantity]])
  stopifnot(any(is.finite(x)))
  rng <- range(x[is.finite(x)])    # an Inf contrast must not set the bin range
  lo  <- floor((rng[1] - 1e-9) / brk) * brk
  hi  <- ceiling((rng[2] + 1e-9) / brk) * brk
  b   <- seq(lo, hi, by = brk)
  hist(x, breaks = b, xlim = xlim, ylim = ylim, xlab = xlab, ylab = "# of Genes", main = "", col = COLOR.GREY[["light"]], border = "white")
  hist(x[q < sig & x > 0], breaks = b, xlim = xlim, ylim = ylim, col = up, border = "white", add = TRUE)
  hist(x[q < sig & x < 0], breaks = b, xlim = xlim, ylim = ylim, col = dn, border = "white", add = TRUE)
}

## plot_dom_class(): dominance scatter of the hybrid against each parent (frame = "parent": x = X = Delta_H,Pe, y = Y = Delta_H,Pc, the primary contrasts of the
## inheritance classes in the order of cis and trans, both after the shared shift where it applies, dom_col()) or in the additive and dominance frame (frame = "AD": x = (Sc - Se) / 2 = (Delta_H,Pe - Delta_H,Pc) / 2, half the total contrast, and
## y = (Delta_H,Pc + Delta_H,Pe) / 2 = Delta_dom, an exact rotation of the two parental contrasts, since every midpoint is taken on the scale of its contrast). In the
## AD frame SE bars use cor_par_<quantity> when present (exact for the rotation) and independence otherwise. Points take the colour of their inheritance class
## (dom_class_vec(ref = "total")). Returns the class vector invisibly (finite genes only).
plot_dom_class <- function(contrasts, pr, quantity = .CLASS.QUANTITIES, frame = c("parent","AD"), sig = 0.05, main = NULL, lim = NULL, bar_col = adjustcolor(COLOR.GREY[["dark"]], 0.25)) {
  quantity <- match.arg(quantity); frame <- match.arg(frame)
  dsc <- contrasts[[paste0(dom_col(quantity, "par_sc"), "_est")]]; ssc <- contrasts[[paste0(dom_col(quantity, "par_sc"), "_se")]]
  dse <- contrasts[[paste0(dom_col(quantity, "par_se"), "_est")]]; sse <- contrasts[[paste0(dom_col(quantity, "par_se"), "_se")]]
  rdp_col <- paste0("cor_par_", quantity)
  rdp_all <- if (rdp_col %in% names(contrasts)) contrasts[[rdp_col]] else NULL
  cls <- dom_class_vec(contrasts, pr, quantity, "total", sig)
  ok  <- is.finite(dsc) & is.finite(dse) & is.finite(ssc) & is.finite(sse) & !is.na(cls)
  flag <- state_flag_vec(contrasts, quantity, c("mid", "par_sc", "par_se"))[ok]
  mflag <- moment_flag_vec(contrasts, quantity, c("mid", "par_sc", "par_se"))[ok]
  dsc <- dsc[ok]; dse <- dse[ok]; ssc <- ssc[ok]; sse <- sse[ok]; cls <- cls[ok]
  rdp <- if (is.null(rdp_all)) rep(0, sum(ok)) else ifelse(is.finite(rdp_all[ok]), rdp_all[ok], 0)   # independence where the correlation is missing
  if (frame == "parent") {
    x <- dse; sx <- sse; y <- dsc; sy <- ssc     # X = H - Se on x and Y = H - Sc on y, as cis (X) and trans (Y) in plot_cis_trans_class()
    xl <- "X: hybrid - Se parent (log2)"; yl <- "Y: hybrid - Sc parent (log2)"
  } else {
    x  <- (dse - dsc) / 2
    y  <- (dsc + dse) / 2
    sx <- sqrt(pmax(0, ssc^2 + sse^2 - 2 * rdp * ssc * sse)) / 2
    sy <- sqrt(pmax(0, ssc^2 + sse^2 + 2 * rdp * ssc * sse)) / 2
    xl <- "additive  (Sc - Se)/2  (log2)"; yl <- "dominance  hybrid - midparent  (log2)"
  }
  if (is.null(main)) main <- paste0("dominance (", quantity, ", ", frame, ")")
  .se_scatter(x, sx, y, sy, xlab = xl, ylab = yl, main = main, lim = lim, bar_col = bar_col, pt_col = COLOR.LIST.2[match(cls, DOM.CLASS)],
              legend_labels = DOM.CLASS, legend_cols = COLOR.LIST.2, flag = flag, mflag = mflag)
  invisible(cls)
}

## class_slope_lines: one least-squares line of y on x per class level (levels with more than two genes), drawn
## across the whole panel in that level's colour.
class_slope_lines <- function(x, y, cls, levels, cols, lty) {
  for (k in levels) {
    sel <- !is.na(cls) & cls == k
    if (sum(sel) > 2) abline(lm(y[sel] ~ x[sel]), col = cols[match(k, levels)], lwd = 2, lty = lty)
  }
}

## plot_mean_disp_class: mean divergence (x) vs a burst-parameter divergence (y) at one mode,
## with per-class regression lines. Points are neutral grey; regulatory slopes are solid and
## dominance slopes dashed. Lines span the full panel (abline).
plot_mean_disp_class <- function(contrasts, pr, mode = "total", reg_class = NULL, dom_class = NULL, y_quantity = c("disp", "bsize", "kbal"), class_quantity = c("mean", "disp", "bsize", "kbal"), sig = 0.05, main = NULL, reg_colors = setNames(COLOR.LIST.1[seq_along(REG.CLASS)], REG.CLASS), dom_colors = setNames(COLOR.LIST.2[seq_along(DOM.CLASS)], DOM.CLASS)) {
  y_quantity     <- match.arg(y_quantity)
  class_quantity <- match.arg(class_quantity)
  y_lab <- c(disp = "dispersion", bsize = "burst size", kbal = "frequency-size balance")[y_quantity]
  x <- contrasts[[paste0("mean_",mode,"_est")]]
  y <- contrasts[[paste0(dom_col(y_quantity, mode), "_est")]]      # after the shared shift where it applies
  if (is.null(reg_class)) reg_class <- reg_class_vec(contrasts, pr, class_quantity, sig)
  if (is.null(dom_class)) dom_class <- dom_class_vec(contrasts, pr, class_quantity, "total", sig)
  ok <- is.finite(x) & is.finite(y)
  fl <- state_flag_vec(contrasts, c("mean", y_quantity), mode)[ok]
  x  <- x[ok]
  y  <- y[ok]
  rc <- reg_class[ok]
  dc <- dom_class[ok]
  if (is.null(main)) main <- paste0("mean vs ", y_lab, ": ", mode)
  px <- diff(range(x)) * 0.04; py <- diff(range(y)) * 0.04
  plot(x[!fl], y[!fl], pch = STATE.PCH[["unflagged"]], cex = 0.4, col = COLOR.GREY[["light"]], xlim = range(x) + c(-px, px), ylim = range(y) + c(-py, py),
       xlab = "mean divergence (log2)", ylab = paste0(y_lab, " divergence (log2)"), main = main)
  points(x[fl], y[fl], pch = STATE.PCH[["flagged"]], cex = 0.6, col = COLOR.GREY[["dark"]])   # calls the state program carries (state_flag_vec())
  abline(h = 0, v = 0, col = COLOR.GREY[["mid"]])
  class_slope_lines(x, y, rc, REG.CLASS, reg_colors, lty = 1)
  class_slope_lines(x, y, dc, DOM.CLASS, dom_colors, lty = 2)
  legend("topleft", legend = c(paste0("Reg - ", REG.CLASS), paste0("Dom - ", DOM.CLASS)), col = c(reg_colors, dom_colors),
         lty = c(rep(1, length(REG.CLASS)), rep(2, length(DOM.CLASS))), lwd = 2, bty = "n", cex = 0.65)
}

## .overlap_lor(tab): log2((observed + 0.5) / (expected + 0.5)) for a class-by-class contingency
## table, expected from the marginals under independence. The 0.5 pseudocount keeps empty cells finite.
## One definition for the heatmap colours and for shared_overlap_rng().
.overlap_lor <- function(tab) {
  expd <- outer(rowSums(tab), colSums(tab)) / sum(tab)
  log2((tab + 0.5) / (expd + 0.5))
}

## shared_overlap_rng(pairs, levels_common): common log2(obs/exp) half-range
## across a list of (class_a, class_b) pairs built on the same levels, using
## the same 0.5 pseudocount as class_overlap_heatmap(). Passing it as rng to
## a set of related panels gives them one colour scale.
shared_overlap_rng <- function(pairs, levels_common) {
  lors <- lapply(pairs, function(p) {
    .overlap_lor(table(factor(p[[1]], levels = levels_common), factor(p[[2]], levels = levels_common)))
  })
  max(abs(unlist(lors)), 1e-6)
}

## Class-overlap heatmaps (Figures 2 and 6 and the Section 3.6 / 4.12 diagnostics): a categorical contingency table between two
## classifications, tested cell by cell against the hypergeometric null and colored by
## log2((observed + 0.5) / (expected + 0.5)). The star in each cell marks BH-corrected
## significance at fdr; the color always encodes the fold enrichment itself.
## levels_a/levels_b: if NULL, table levels are the categories actually observed (the diagnostic
## heatmaps, where the two classifications do not always share a level set). If supplied, every level
## appears even when empty, which fixes the axis order across panels (Figures 2 and 6, where each
## panel in a row shares axes). cex_cell, fmt and star_frac default to values suited to each case
## when left NULL. Cell text shows obs/exp as fold enrichment (2^lor) with a trailing "*" where the
## BH-adjusted two-sided hypergeometric p < fdr.
## rng, when supplied, fixes the color scale's half-range in log2(obs/exp) units. Passing the
## same rng to related panels (e.g. the three regulatory overlap panels of Figure 2) makes a
## given color mean the same fold enrichment in all of them.
class_overlap_heatmap <- function(class_a, class_b, levels_a = NULL, levels_b = NULL, brk = length(cols), fdr = 0.01, cols = COLOR.LIST.3, cex_axis = 0.75, cex_cell = NULL, fmt = NULL, star_frac = NULL, xlab = NULL, ylab = NULL, rng = NULL) {
  stopifnot(is.numeric(fdr), length(fdr) == 1, fdr > 0, fdr < 1, is.numeric(brk), length(brk) == 1, brk >= 1,
            is.null(rng) || (is.numeric(rng) && length(rng) == 1 && rng > 0))
  explicit_levels <- !is.null(levels_a) || !is.null(levels_b)
  if (is.null(cex_cell))  cex_cell  <- if (explicit_levels) 0.7   else 0.65
  if (is.null(fmt))       fmt       <- if (explicit_levels) "%.1f" else "%.2g"
  if (is.null(star_frac)) star_frac <- if (explicit_levels) 0.6   else 0.55

  if (brk %% 2 == 0) brk <- brk + 1   # odd brk puts a true white sample at the center
  keep <- !is.na(class_a) & !is.na(class_b)
  a <- if (is.null(levels_a)) factor(class_a[keep]) else factor(class_a[keep], levels = levels_a)
  b <- if (is.null(levels_b)) factor(class_b[keep]) else factor(class_b[keep], levels = levels_b)
  tab <- table(a, b); n <- sum(tab)
  if (n == 0 || nrow(tab) < 2 || ncol(tab) < 2)
    stop(sprintf("class_overlap_heatmap(): needs genes classified in both vectors and at least 2 levels on each axis (got %d genes, %d x %d levels)", n, nrow(tab), ncol(tab)))
  lor <- .overlap_lor(tab)
  ## two-sided hypergeometric p of every cell: twice the smaller tail, at most 1
  m <- rowSums(tab)[row(tab)]; k <- colSums(tab)[col(tab)]
  pv <- matrix(2 * pmin(phyper(tab - 1, m, n - m, k, lower.tail = FALSE), phyper(tab, m, n - m, k), 0.5), nrow(tab))
  padj <- matrix(p.adjust(pv, "BH"), nrow(tab))
  ## Color encodes log2(obs/exp) for every cell, not just significant ones; the * in the
  ## cell text is the only significance indicator. Without a supplied rng the scale spans
  ## this panel's own largest |log2(obs/exp)|.
  rng  <- if (is.null(rng)) max(abs(lor), 1e-6) else rng
  breaks <- seq(-rng, rng, length.out = brk + 1)
  pal  <- colorRampPalette(cols)(brk)

  lab_x <- colnames(tab); lab_y <- rev(rownames(tab))
  bottom_in <- max(strwidth(lab_x, units = "inches", cex = cex_axis)) + 0.5
  left_in   <- max(strwidth(lab_y, units = "inches", cex = cex_axis)) + 0.5
  op <- par(mai = c(bottom_in, left_in, 0.3, 1.0)); on.exit(par(op))

  image(t(lor[nrow(lor):1, , drop = FALSE]), col = pal, breaks = breaks, axes = FALSE)
  xs <- seq(0, 1, length.out = ncol(tab)); ys <- seq(0, 1, length.out = nrow(tab))
  axis(1, at = xs, labels = lab_x, las = 2, cex.axis = cex_axis)
  axis(2, at = ys, labels = lab_y, las = 2, cex.axis = cex_axis)
  box()

  for (i in seq_len(nrow(tab))) for (j in seq_len(ncol(tab))) {
    star <- if (padj[i, j] < fdr) "*" else ""
    lbl  <- paste0(sprintf(fmt, 2^lor[i, j]), star)
    txt_col <- if (abs(lor[i, j]) > rng * star_frac) "white" else "black"
    text(xs[j], ys[nrow(tab) - i + 1], lbl, col = txt_col, cex = cex_cell)
  }

  if (!is.null(xlab)) mtext(xlab, side = 1, line = bottom_in/par("csi") - 1)
  if (!is.null(ylab)) mtext(ylab, side = 2, line = left_in/par("csi") - 1)
  ## Colour legend: a vertical strip just right of the plot region, drawn while par("usr") still holds the heatmap's 0-1 coordinates.
  local({
    usr <- par("usr")
    lx <- usr[2] + diff(usr[1:2]) * 0.12
    rx <- usr[2] + diff(usr[1:2]) * 0.24
    ys <- seq(usr[3], usr[4], length.out = brk + 1)
    rect(lx, ys[-length(ys)], rx, ys[-1], col = pal, border = NA, xpd = NA)
    rect(lx, usr[3], rx, usr[4], border = COLOR.GREY[["dark"]], xpd = NA)
    text(rx, usr[4],         sprintf("%.2gx", 2^rng),  pos = 4, cex = 0.55, xpd = NA)
    text(rx, mean(usr[3:4]), "1x",                      pos = 4, cex = 0.55, xpd = NA)
    text(rx, usr[3],         sprintf("%.2gx", 2^-rng),  pos = 4, cex = 0.55, xpd = NA)
    text(rx + diff(usr[1:2])*0.16, mean(usr[3:4]), "fold enrichment (obs/exp)", srt = 270, cex = 0.55, xpd = NA)
  })
  invisible(list(table = tab, log2_obs_exp = lor, padj = padj))
}

## class_overlap_triptych: figure of three class-overlap heatmaps, mean class (rows) against dispersion,
## burst size and frequency-size balance class (columns). classes is a list of class vectors named by quantity
## (REG.VEC, DOM.VEC, or the group vectors REG.GVEC, DOM.GVEC), levels the class levels. The three heatmaps share one color range
## (shared_overlap_rng), so enrichment strength reads the same across panels. Cell text is the fold
## enrichment (obs/exp), * marks BH q < fdr (OVERLAP.FDR), and color is log2(obs/exp), diverging through white.
class_overlap_triptych <- function(path, classes, levels, width, height, mar, fdr) {
  stopifnot(is.numeric(fdr), length(fdr) == 1, fdr > 0, fdr <= 1)
  others <- c("disp", "bsize", "kbal")
  pairs <- vector("list", length(others))
  for (i in seq_along(others)) pairs[[i]] <- list(classes$mean, classes[[others[i]]])
  rng <- shared_overlap_rng(pairs, levels)
  fig_pdf(path, width, height)
  on.exit(dev.off(), add = TRUE)
  par(mfrow = c(1, 3), mar = mar)
  for (o in others)
    class_overlap_heatmap(classes$mean, classes[[o]], levels_a = levels, levels_b = levels,
                          fdr = fdr, xlab = paste(QUANTITY.LABEL[[o]], "class"), ylab = "mean class", rng = rng)
}

## class_heatmap_grid: figure of class-overlap heatmaps for the pairs of class vectors listed in panels
## (columns y_kind, y_q, x_kind, x_q: kind is the name in classes, e.g. REG or DOM, and q the quantity). Regulatory
## vectors pass through clean_reg(), so Ambiguous drops. Axis labels read
## "<quantity> <kind word> class<suffix>"; a kind word of "" leaves it out.
class_heatmap_grid <- function(path, panels, classes, fdr, width, height, mfrow,
                               kind_words = c(REG = "regulatory", DOM = "dominance"), suffix = "") {
  fig_pdf(path, width, height)
  on.exit(dev.off(), add = TRUE)
  par(mfrow = mfrow)
  lv <- list(REG = REG.CLASS, DOM = DOM.CLASS)
  for (i in seq_len(nrow(panels))) {
    pn <- panels[i, ]
    ## Class vector and axis label of the y and x side of this panel.
    side <- list(y = list(), x = list())
    for (a in names(side)) {
      kind <- pn[[paste0(a, "_kind")]]; q <- pn[[paste0(a, "_q")]]
      v <- classes[[kind]][[q]]
      side[[a]]$vec <- if (kind == "REG") clean_reg(v) else v
      side[[a]]$lab <- paste0(QUANTITY.LABEL[[q]], if (nzchar(kind_words[[kind]])) paste0(" ", kind_words[[kind]]), " class", suffix)
    }
    class_overlap_heatmap(side$y$vec, side$x$vec, levels_a = lv[[pn$y_kind]], levels_b = lv[[pn$x_kind]], fdr = fdr, ylab = side$y$lab, xlab = side$x$lab)
  }
}

## ============================================================
## 20. CLASS OVERLAP BETWEEN QUANTITIES (Section 3.7)
## ============================================================

## class_identity_overlap: Cohen's kappa plus per-class Jaccard overlap between two
## classifications of the same genes. Per-class Jaccard is computed on gene membership
## (|A_k intersect B_k| / |A_k union B_k|), so a high overall kappa driven by one large class
## (typically No difference: conserved) is not read as overlap of the classes of biological interest
## (Cis, Trans, ...); each level gets its own number. The null reshuffles which gene carries
## which class_b label. A label permutation holds both class-size distributions fixed, so the
## chance concordance pe is identical in every replicate and is computed once. Integer
## coding plus tabulate() keeps the nperm-fold loop cheap. Concordance po is the diagonal fraction of the
## class table, chance concordance pe = sum(rowSums(tab) * colSums(tab)) / n^2 comes from the two
## marginal class-size distributions, and kappa = (po - pe) / (1 - pe) is 0 at chance agreement and 1
## for identical labelling. kappa is undefined (NA, with no permutation) when both classifications put every gene in one class.
class_identity_overlap <- function(class_a, class_b, levels = REG.CLASS, nperm = 2000, seed = 1) {
  stopifnot(length(class_a) == length(class_b), is.numeric(nperm), length(nperm) == 1, nperm >= 1)
  keep <- !is.na(class_a) & !is.na(class_b)
  a <- factor(class_a[keep], levels = levels)
  b <- factor(class_b[keep], levels = levels)
  ## factor() maps any value outside `levels` (e.g. "Ambiguous", a data-quality flag rather
  ## than a class) to NA after the is.na() filter above; filtering again here leaves only
  ## genes with a real level in both classifications.
  ok <- !is.na(a) & !is.na(b)
  a <- a[ok]; b <- b[ok]
  n <- length(a); K <- length(levels)
  tab <- table(a, b)

  jacc <- setNames(numeric(K), levels)
  for (k in levels) {
    inA <- a == k; inB <- b == k
    uni <- sum(inA | inB)
    jacc[k] <- if (uni > 0) sum(inA & inB) / uni else NA_real_
  }

  po <- sum(diag(tab)) / n
  pe <- sum(rowSums(tab) * colSums(tab)) / n^2
  if (pe >= 1) return(list(table = tab, n_genes = n, concordance = po, expected_concordance = pe, kappa = NA_real_, kappa_null = numeric(0),
                           kappa_p = NA_real_, jaccard = jacc))
  kappa_obs <- (po - pe) / (1 - pe)

  ai <- as.integer(a); bi <- as.integer(b)
  kappa_null <- numeric(nperm)
  with_local_seed(seed, for (i in seq_len(nperm)) {
    bp   <- bi[sample.int(n, n)]
    tabp <- matrix(tabulate((bp - 1L) * K + ai, K * K), K, K)
    po_p <- sum(diag(tabp)) / n
    kappa_null[i] <- (po_p - pe) / (1 - pe)
  })
  ## One-sided test: does observed agreement exceed what reshuffled labels produce? A small
  ## p means the two classifications share gene identity beyond what their class sizes
  ## alone predict. The add-one correction keeps p > 0.
  p_kappa <- (1 + sum(kappa_null >= kappa_obs)) / (1 + nperm)

  list(table = tab, n_genes = n,
       concordance = po, expected_concordance = pe,
       kappa = kappa_obs, kappa_null = kappa_null, kappa_p = p_kappa,
       jaccard = jacc)
}

## class_overlap_within: the agreement of two classifications within each group, the second level at which the classes are built. For every group of more
## than one class (the group is the text before the colon), the genes in that group in both vectors are compared on their classes (class_identity_overlap():
## kappa against a label permutation), so the sub-labels are tested apart from the group agreement that class_identity_overlap() on the groups measures.
## Ambiguous and unclassified genes drop out. Returns one row per group with at least two genes: n, concordance, chance concordance, kappa and its p-value.
class_overlap_within <- function(class_a, class_b, levels, nperm = 2000, seed = 1) {
  stopifnot(length(class_a) == length(class_b), is.character(levels))
  grp <- function(v) sub(": .*$", "", v)
  lg <- grp(levels)
  rows <- lapply(unique(lg[duplicated(lg)]), function(gp) {
    sel <- grp(class_a) %in% gp & grp(class_b) %in% gp
    if (sum(sel) < 2) return(NULL)
    ov <- class_identity_overlap(class_a[sel], class_b[sel], levels = levels[lg == gp], nperm = nperm, seed = seed)
    data.frame(group = gp, n_genes = ov$n_genes, concordance = ov$concordance, expected = ov$expected_concordance, kappa = ov$kappa, kappa_p = ov$kappa_p)
  })
  do.call(rbind, rows)
}

## summarize_class_overlap: one printable row per classification-pair comparison (n,
## concordance, chance concordance, kappa, permutation p, and one Jaccard column per class
## level). Bind rows from several class_identity_overlap() results into one table.
summarize_class_overlap <- function(ov, label = NULL) {
  data.frame(comparison = label, n_genes = ov$n_genes,
            concordance = ov$concordance, expected = ov$expected_concordance,
            kappa = ov$kappa, kappa_p = ov$kappa_p,
            as.list(ov$jaccard), check.names = FALSE, stringsAsFactors = FALSE)
}

## ============================================================
## 21. CO-EXPRESSION (Section 4, coexpr_boot.R, coexpr_perm.R)
## ============================================================
## Network-level extension of the noise analysis. Each gene's offset-NB Pearson residuals are correlated across cells, so the signal is correlated noise rather
## than shared mean or depth. The divergence of that correlation structure is decomposed as for single genes: the parents give total, the two hybrid alleles
## give cis, and trans is the remainder. The pair contrasts and their tests use plain Pearson correlations; the axes of divergence use correlations shrunk
## toward the identity (Schaefer-Strimmer) on the undivided hybrid cells. Uncertainty comes from the same cell resampling as for single genes.

## gene_reliability: the fraction of a gene's total NB variance (M + phi M^2) that is biological rather than Poisson sampling noise, the reliability
## R = phi M / (1 + phi M), from the MU/DISP already fitted for every gene. A pairwise correlation is attenuated by about sqrt(R_i * R_j), so R predicts how
## noisy a correlation is and is a natural basis for an inclusion floor. Cells differ in depth, and R is nonlinear in the expected count M_i = O_i mu, so the
## attenuation a statistic suffers depends on how it combines the cells. Without expos, R is read at the reference depth (M = mu). With expos (the offsets of
## each dataset, a list named as fits), kind sets the statistic:
##   "residual": the mean over cells of phi M_i / (1 + phi M_i), the biological share of the Pearson residuals that the co-expression correlations use, each
##               cell standardized by its own variance;
##   "scaled":   phi / (phi + mean(1 / M_i)) = phi mu / (phi mu + mean(1 / O_i)), the biological share of the variance of the scaled counts y / (O mu) averaged
##               over cells with equal weight, which the Appendix D estimators of sigma2_v and sigma2_q average (Var = phi + 1 / M_i in cell i).
## fits: named list of per-dataset fit data.frames (MU, DISP columns, rownames = gene). Reliability is the minimum across datasets, since a gene used in every
## dataset is only as reliable as its worst context. Returns a named vector over genes.
gene_reliability <- function(fits, genes, expos = NULL, kind = c("residual", "scaled")) {
  kind <- match.arg(kind)
  stopifnot(is.list(fits), length(fits) >= 1, is.character(genes), length(genes) >= 1,
            all(vapply(fits, function(fr) all(c("MU", "DISP") %in% names(fr)), logical(1))),
            is.null(expos) || (is.list(expos) && identical(names(expos), names(fits)) && all(vapply(expos, function(o) all(o > 0), logical(1)))))
  ## One column per dataset (a matrix also for a single gene). A gene absent from a fit gets NA there. DISP = 0 (Poisson limit) gives R = 0.
  rho_mat <- do.call(cbind, lapply(names(fits), function(k) {
    mu <- fits[[k]][genes, "MU"]; phi <- fits[[k]][genes, "DISP"]
    if (is.null(expos)) return(phi * mu / (1 + phi * mu))
    o <- expos[[k]]
    if (kind == "scaled") phi * mu / (phi * mu + mean(1 / o))
    else vapply(seq_along(mu), function(g) mean(phi[g] * mu[g] * o / (1 + phi[g] * mu[g] * o)), numeric(1))
  }))
  ## A gene with no value in any dataset is NA rather than Inf from min() of nothing
  setNames(apply(rho_mat, 1, function(r) if (all(is.na(r))) NA_real_ else min(r, na.rm = TRUE)), genes)
}

## Pearson residuals (y - mu*e) / sqrt(mu*e + phi*(mu*e)^2) from the offset NB fit, genes x cells.
## The exposure offset removes depth and the NB SD puts genes on a common variance scale, so
## correlations between residuals reflect co-fluctuation. Non-finite entries (zero fitted mean) are set to 0. The variance
## uses the fitted DISP; a missing DISP (failed fit) is treated as 0, the Poisson variance.
nb_residuals <- function(mat, exposure, fit) {
  fitted <- outer(fit$MU, exposure)
  v <- fitted + fitted^2 * ifelse(is.finite(fit$DISP), fit$DISP, 0)
  r <- (mat - fitted) / sqrt(v)
  r[!is.finite(r)] <- 0
  r
}

## Analytic shrinkage of a correlation matrix toward the identity. Z is cells x genes.
## Off-diagonals are scaled by (1 - lambda), where lambda = sum Var(r_ij) / sum r_ij^2 is the
## Schaefer-Strimmer optimal intensity clipped to [0, 1]: noisier correlations contract more.
## The diagonal stays 1 and lambda is returned as attr(, "lambda").
shrink_cor <- function(Z) {
  stopifnot(is.matrix(Z), is.numeric(Z))
  Z <- Z[stats::complete.cases(Z), , drop = FALSE]
  n <- nrow(Z); p <- ncol(Z)
  if (p < 2 || n < 3) stop(sprintf("shrink_cor(): needs at least 2 genes and 3 complete cells, got %d genes and %d cells", p, n))
  Zs <- scale(Z); Zs[!is.finite(Zs)] <- 0
  R  <- crossprod(Zs) / (n - 1)
  ## Var(r_ij) summed over the pairs i < j, in closed form. For w = z_i * z_j over the n cells,
  ## sum(w^2) is crossprod(Zs^2)[i, j] and mean(w) = R_ij * (n - 1) / n, so
  ## sum((w - mean(w))^2) = crossprod(Zs^2)[i, j] - (n - 1)^2 / n * R_ij^2, with no loop over pairs.
  up  <- upper.tri(R)
  num <- sum(n / (n - 1)^3 * (crossprod(Zs^2)[up] - (n - 1)^2 / n * R[up]^2))
  den <- sum(R[up]^2)
  lam <- if (den > 0) max(0, min(1, num / den)) else 1
  Rs <- R * (1 - lam); diag(Rs) <- 1
  attr(Rs, "lambda") <- lam
  Rs
}

## .COEXPR.PARTS: the contrasts of a pair's correlation (Methods: Co-expression), in the order coexpr_decompose() and the bootstrap return them.
.COEXPR.PARTS <- c("total", "cis", "trans", "dom", "inh_c", "inh_e")

## .COEXPR.TEST.PARTS: every pair contrast the classes test, the parts with the split and primary contrasts that the two-test classes need beside them: cis
## minus trans (cmt) and the hybrid against each parent (par_sc = dom - total / 2, par_se = dom + total / 2), as for single genes (.coexpr_split_parts()).
.COEXPR.TEST.PARTS <- c(.COEXPR.PARTS, "cmt", "par_sc", "par_se")

## .coexpr_split_parts: adds cmt, par_sc and par_se to a coexpr_decompose() result (matrices or vectors alike), for the point estimate and every replicate.
.coexpr_split_parts <- function(d) {
  d$cmt <- d$cis - d$trans; d$par_sc <- d$dom - d$total / 2; d$par_se <- d$dom + d$total / 2
  d
}

## .COEXPR.TWO.TEST: the pair contrasts of each classification scheme, as .two_test_cols() names them for single genes: primaries x and y, split contrasts
## s = X - Y and o = X + Y (2 dom in the inheritance schemes, so dom is tested against half the margin, as for genes).
.COEXPR.TWO.TEST <- list(regulation = c(x = "cis", y = "trans", s = "cmt", o = "total"), inheritance = c(x = "par_se", y = "par_sc", s = "total", o = "dom"),
                         trans_inh = c(x = "inh_e", y = "inh_c", s = "trans", o = "dom"))

## coexpr_decompose: the divergence of every pair's residual correlation, as the contrasts used for single genes on the correlation scale (Methods:
## Co-expression). resid: residual matrices (genes x cells, one gene order) of the parents (MIX.SC, MIX.SE) and of the two alleles in the cis cells (HYC.SC,
## HYC.SE) and in the trans cells (HYT.SC, HYT.SE) of the hybrid partition. With the correlations r of each group (shrink = FALSE, the pair contrasts and
## their tests: plain Pearson correlations, since the shrinkage intensity is estimated for each group and groups that contract by different amounts would give
## a nonzero contrast at equal true correlations; shrink = TRUE, the axes of divergence: shrink_cor(), on the undivided hybrid cells passed as both HYC and HYT,
## so that total = cis + trans exactly),
##   total = r_Pc - r_Pe,   cis = r_Hc - r_He (cis cells),   trans = total - (r_Hc - r_He) (trans cells),
##   dom   = (r_Hc + r_He) / 2 - (r_Pc + r_Pe) / 2  (trans cells: the average within-genome correlation of the hybrid against the parental average),
##   inh_c = r_Hc - r_Pc,   inh_e = r_He - r_Pe     (trans cells; inh = dom -+ trans / 2),
## so, as for single genes, nothing built on the hybrid alleles shares cells with cis. bins (one decile of the pair's average log2 mu_H per upper-triangle
## position, attr(resid, "dom_bins")) and shift (the decile medians of the observed dom, attr(resid, "dom_shift")) set the shared shift: shift[bin] is
## subtracted from dom and from both inheritance contrasts, so the identities hold after it. The shift is computed once, from the observed dom (shift = NULL
## with bins: the decile medians of this call's dom are computed and subtracted, which is how the observed shift and each draw of the dominance null are
## adjusted), and held fixed in every bootstrap replicate. Without bins the contrasts are unshifted. The shift used is returned as $shift.
coexpr_decompose <- function(resid, bins = attr(resid, "dom_bins"), shift = attr(resid, "dom_shift"), shrink = FALSE) {
  stopifnot(is.logical(shrink), length(shrink) == 1, !is.na(shrink))
  cr <- if (shrink) shrink_cor else function(Z) suppressWarnings(stats::cor(Z))
  Rpc <- cr(t(resid$MIX.SC)); Rpe <- cr(t(resid$MIX.SE))
  Rcc <- cr(t(resid$HYC.SC)); Rce <- cr(t(resid$HYC.SE))
  Rtc <- cr(t(resid$HYT.SC)); Rte <- cr(t(resid$HYT.SE))
  total <- Rpc - Rpe
  dom <- 0.5 * (Rtc + Rte) - 0.5 * (Rpc + Rpe); inh_c <- Rtc - Rpc; inh_e <- Rte - Rpe
  if (!is.null(bins)) {
    up <- upper.tri(dom); stopifnot(length(bins) == sum(up))
    if (is.null(shift)) shift <- tapply(dom[up], bins, median)
    sm <- matrix(0, nrow(dom), ncol(dom)); sm[up] <- shift[as.character(bins)]; sm <- sm + t(sm)
    dom <- dom - sm; inh_c <- inh_c - sm; inh_e <- inh_e - sm
  } else shift <- NULL
  list(total = total, cis = Rcc - Rce, trans = total - (Rtc - Rte), dom = dom, inh_c = inh_c, inh_e = inh_e, shift = shift,
       lambda = c(Sc = attr(Rpc, "lambda"), Se = attr(Rpe, "lambda"), HYC.SC = attr(Rcc, "lambda"), HYC.SE = attr(Rce, "lambda"),
                  HYT.SC = attr(Rtc, "lambda"), HYT.SE = attr(Rte, "lambda")))
}

## make_coexpr_draws: cell-resampling draws for the co-expression bootstrap. All B index sets are drawn up front from one seed, so draws are independent of any later RNG use and a
## cluster job can parallelize over them. SC and SE resample the parental cells. The hybrid cells are resampled once (H, positions among all nH hybrid cells)
## and each copy keeps the cis or trans membership of the cell it copied (cis: the positions of the cis cells), as in make_draws(): HC indexes the cis-cell
## residual matrices and HT the trans-cell ones, and the two alleles of a cell share one index.
make_coexpr_draws <- function(nSC, nSE, nH, B, seed = 1, cis) {
  stopifnot(all(c(nSC, nSE, nH) >= 1), is.numeric(B), length(B) == 1, B >= 1, all(cis %in% seq_len(nH)), !anyDuplicated(cis))
  cs <- sort(cis); tr <- setdiff(seq_len(nH), cis)
  with_local_seed(seed, lapply(seq_len(B), function(b) {
    h <- sample.int(nH, nH, replace = TRUE)
    list(SC = sample.int(nSC, nSC, replace = TRUE), SE = sample.int(nSE, nSE, replace = TRUE),
         HC = { m <- match(h, cs); m[!is.na(m)] }, HT = { m <- match(h, tr); m[!is.na(m)] })
  }))
}

## coexpr_bootstrap_one: one bootstrap draw of the co-expression decomposition. draw (from make_coexpr_draws()) resamples the columns of each resid dataset;
## the two alleles of a hybrid cell take the same index. The shared shift is the observed one (attr(resid, "dom_shift")), held fixed. Returns every contrast of
## .COEXPR.TEST.PARTS at the upper-triangle pair positions.
coexpr_bootstrap_one <- function(draw, resid) {
  stopifnot(!is.null(attr(resid, "dom_shift")))
  d <- coexpr_decompose(list(MIX.SC = resid$MIX.SC[, draw$SC], MIX.SE = resid$MIX.SE[, draw$SE], HYC.SC = resid$HYC.SC[, draw$HC], HYC.SE = resid$HYC.SE[, draw$HC],
                             HYT.SC = resid$HYT.SC[, draw$HT], HYT.SE = resid$HYT.SE[, draw$HT]), bins = attr(resid, "dom_bins"), shift = attr(resid, "dom_shift"))
  d <- .coexpr_split_parts(d); up <- which(upper.tri(d$total))
  lapply(setNames(.COEXPR.TEST.PARTS, .COEXPR.TEST.PARTS), function(nm) d[[nm]][up])
}

## coexpr_acc_new / coexpr_acc_fold: the streaming accumulator of the co-expression bootstrap. Holding every draw costs O(B x pairs) memory, and pairs grow
## as p^2, so each chunk of draws is folded in and discarded. Per contrast of .COEXPR.TEST.PARTS: the running sum and sum of squares (the SD needs only
## these, over the defined replicates), and the counts the tests need: replicates at or below zero (le0) and at or above zero (ge0), which give the sign test
## (sign_boot_p()), and at or beyond +margin (eqhi) and -margin (eqlo), which give the equivalence test (equiv_boot_p()); an undefined replicate counts in all
## four, on the null side of both tests, as for genes. The SE is the SD of the defined replicates: a pair's correlation contrasts are bounded and have no
## infinite replicates, so the SD is defined where the genes' interquantile SE (.boot_summary()) is needed. margin (COEXPR.MARGIN) applies to every contrast and its half to dom (X + Y = 2 dom). For the degrees
## of dominance k = 2 dom / total and k_trans = 2 dom / trans (.ratio_k()), the descriptors: the number of replicates, the number undefined, and the counts at
## or below -1, 0 and 1 with undefined replicates included (lower tail) and below them without (upper tail).
coexpr_acc_new <- function(n_pairs) {
  z <- numeric(n_pairs)
  sums <- unlist(lapply(.COEXPR.TEST.PARTS, function(nm) setNames(rep(list(z), 7), paste0(c("sum_", "sumsq_", "ndef_", "le0_", "ge0_", "eqhi_", "eqlo_"), nm))),
                 recursive = FALSE)
  cnt <- unlist(lapply(c("k", "kt"), function(pre) setNames(rep(list(z), 8), paste0(pre, "_", c("n", "undef", "Fm1", "F0", "F1", "Gm1", "G0", "G1")))), recursive = FALSE)
  c(list(n = 0L), sums, cnt)
}
coexpr_acc_fold <- function(acc, draws, margin) {
  stopifnot(is.numeric(margin), length(margin) == 1, is.finite(margin), margin > 0)
  acc$n <- acc$n + length(draws)
  for (nm in .COEXPR.TEST.PARTS) {
    m <- do.call(rbind, lapply(draws, `[[`, nm)); u <- is.na(m); d <- margin * (if (nm == "dom") 0.5 else 1); m0 <- ifelse(u, 0, m)
    acc[[paste0("sum_", nm)]] <- acc[[paste0("sum_", nm)]] + colSums(m0); acc[[paste0("sumsq_", nm)]] <- acc[[paste0("sumsq_", nm)]] + colSums(m0^2)
    acc[[paste0("ndef_", nm)]] <- acc[[paste0("ndef_", nm)]] + colSums(!u)
    acc[[paste0("le0_", nm)]] <- acc[[paste0("le0_", nm)]] + colSums(u | m <= 0); acc[[paste0("ge0_", nm)]] <- acc[[paste0("ge0_", nm)]] + colSums(u | m >= 0)
    acc[[paste0("eqhi_", nm)]] <- acc[[paste0("eqhi_", nm)]] + colSums(u | m >= d); acc[[paste0("eqlo_", nm)]] <- acc[[paste0("eqlo_", nm)]] + colSums(u | m <= -d)
  }
  dm <- do.call(rbind, lapply(draws, `[[`, "dom"))
  for (pre in c("k", "kt")) {
    rf <- do.call(rbind, lapply(draws, `[[`, if (pre == "k") "total" else "trans"))
    cnt <- .ratio_counts(matrix(.ratio_k(dm, rf), nrow(dm)))
    for (cc in colnames(cnt)) { key <- paste0(pre, "_", if (cc == "n_undef") "undef" else cc); acc[[key]] <- acc[[key]] + unname(cnt[, cc]) }
  }
  acc
}

## coexpr_part_table: one row per gene pair for contrast nm: the point estimate, the bootstrap SE (the SD of the defined replicates, from the running sums),
## the sign-test p-value from the null-side count (at or below zero for a positive estimate, at or above for a negative one, p = min(1, 2 (1 + n0) / (1 + B)))
## and the equivalence p-value (1 + max(eqhi, eqlo)) / (1 + B) against the pair margin, as for genes.
## coexpr_part_rows takes the pairs' estimates est (one per accumulator position) and their identities base; coexpr_part_table reads the estimates of every
## pair from the point matrices at the upper-triangle positions.
coexpr_part_table <- function(nm, point, acc, base) coexpr_part_rows(nm, point[[nm]][which(upper.tri(point[[nm]]))], acc, base)
coexpr_part_rows <- function(nm, est, acc, base) {
  stopifnot(length(est) == nrow(base), length(acc[[paste0("sum_", nm)]]) == length(est))
  B <- acc$n
  s <- acc[[paste0("sum_", nm)]]; ss <- acc[[paste0("sumsq_", nm)]]; nd <- acc[[paste0("ndef_", nm)]]
  se <- ifelse(nd > 1, sqrt(pmax(0, (ss - s^2 / nd) / (nd - 1))), NA_real_)
  n0 <- ifelse(is.na(est), NA_real_, ifelse(est > 0, acc[[paste0("le0_", nm)]], ifelse(est < 0, acc[[paste0("ge0_", nm)]], B)))
  data.frame(base, est = est, se = se, p = .boot_p(n0, B, 2),
             pe = ifelse(is.na(est), NA_real_, .boot_p(pmax(acc[[paste0("eqhi_", nm)]], acc[[paste0("eqlo_", nm)]]), B, 1)))
}

## coexpr_k_table: the degree of dominance of every pair (pre "k": 2 dom / total; "kt": 2 dom / trans) from the point estimates, with the number of bootstrap
## replicates (n, undefined ones included), the number undefined and the empirical distribution at -1, 0 and 1 (Fm1, F0, F1 = Pr(k <= c), undefined counted;
## Gm1, G0, G1 = Pr(k < c), undefined not counted) from the accumulator. A pair keeps its distribution when its point k is undefined or infinite (a gene's
## .ratio_cdf() row is NA then).
coexpr_k_table <- function(pre, point, acc, base) {
  up <- which(upper.tri(point$dom)); ref <- point[[if (pre == "k") "total" else "trans"]][up]
  n <- acc[[paste0(pre, "_n")]]; fr <- function(x) ifelse(n > 0, x / n, NA_real_)
  data.frame(base, est = .ratio_k(point$dom[up], ref), n = n, n_undef = acc[[paste0(pre, "_undef")]],
             Fm1 = fr(acc[[paste0(pre, "_Fm1")]]), F0 = fr(acc[[paste0(pre, "_F0")]]), F1 = fr(acc[[paste0(pre, "_F1")]]),
             Gm1 = fr(acc[[paste0(pre, "_Gm1")]]), G0 = fr(acc[[paste0(pre, "_G0")]]), G1 = fr(acc[[paste0(pre, "_G1")]]))
}

## coexpr_plan_draw: draw b of a co-expression stage plan (plan: nSC, nSE and nH cells, the positions cis of the cis cells and tr of the trans cells among
## the nH hybrid cells, seed and B). Later stages run tens of thousands of replicates, so each draw is made inside the job from the seed
## plan$seed * DRAW.SEED.STRIDE + b, as plan_draw() makes the genes' draws, and no index file is shipped. The draw has the structure of make_coexpr_draws(): the
## hybrid cells are resampled once and each copy keeps its cis or trans membership (HC indexes the cis-cell residuals, HT the trans-cell ones, the two alleles of
## a cell sharing one index), and SC and SE resample the parents.
coexpr_plan_draw <- function(b, plan) {
  stopifnot(length(b) == 1, b >= 1, b <= plan$B, plan$B < DRAW.SEED.STRIDE, all(c("nSC", "nSE", "nH", "cis", "tr", "seed") %in% names(plan)))
  with_local_seed(plan$seed * DRAW.SEED.STRIDE + b, {
    h <- sample.int(plan$nH, plan$nH, replace = TRUE)
    list(SC = sample.int(plan$nSC, plan$nSC, replace = TRUE), SE = sample.int(plan$nSE, plan$nSE, replace = TRUE),
         HC = { m <- match(h, plan$cis); m[!is.na(m)] }, HT = { m <- match(h, plan$tr); m[!is.na(m)] })
  })
}

## coexpr_pairs_one: replicate b of a later stage of the pair bootstrap, for the pairs that are still unsettled. A full replicate builds a correlation matrix
## per group over every pair, so its cost grows with the square of the gene count; a later stage needs only a few pairs, and the Pearson correlation of rows
## i and j over the resampled cells is the sum of the products of the standardized rows over n - 1, so each group standardizes only the genes these pairs use
## and multiplies only the pairs asked for. The contrasts are those of coexpr_decompose() with shrink = FALSE (the pair tests): total = r_Pc - r_Pe, cis on the
## cis cells, trans = total minus the allele contrast on the trans cells, dom = (r_Hc + r_He) / 2 - (r_Pc + r_Pe) / 2 on the trans cells and inh_c, inh_e,
## with each pair's observed shared shift (pairs$shift, the decile median of its bin) subtracted from dom and from both inheritance contrasts, and cmt, par_sc
## and par_se added (.coexpr_split_parts()). pairs holds the row indices i and j of the two genes in the residual matrices and shift; plan is the stage plan
## (coexpr_plan_draw()). A gene with no variance among the resampled cells leaves the pair's correlation undefined (NA), as cor() does. Pairs are multiplied in
## chunks of chunk rows, which bounds memory. Returns every contrast of .COEXPR.TEST.PARTS, one value per pair.
coexpr_pairs_one <- function(b, plan, resid, pairs, chunk = 5000) {
  stopifnot(all(c("i", "j", "shift") %in% names(pairs)), nrow(pairs) >= 1)
  draw <- coexpr_plan_draw(b, plan)
  g <- sort(unique(c(pairs$i, pairs$j))); ii <- match(pairs$i, g); jj <- match(pairs$j, g)
  chunks <- split(seq_len(nrow(pairs)), ceiling(seq_len(nrow(pairs)) / chunk))
  r_pairs <- function(M, cols) {                                      # correlation of each pair over the columns cols of residual matrix M
    X <- M[g, cols, drop = FALSE]; n <- ncol(X); X <- X - rowMeans(X)
    Z <- X / sqrt(rowSums(X^2) / (n - 1))
    r <- unlist(lapply(chunks, function(k) rowSums(Z[ii[k], , drop = FALSE] * Z[jj[k], , drop = FALSE]))) / (n - 1)
    ifelse(is.finite(r), r, NA_real_)
  }
  rpc <- r_pairs(resid$MIX.SC, draw$SC); rpe <- r_pairs(resid$MIX.SE, draw$SE)
  rcc <- r_pairs(resid$HYC.SC, draw$HC); rce <- r_pairs(resid$HYC.SE, draw$HC)
  rtc <- r_pairs(resid$HYT.SC, draw$HT); rte <- r_pairs(resid$HYT.SE, draw$HT)
  total <- rpc - rpe
  d <- .coexpr_split_parts(list(total = total, cis = rcc - rce, trans = total - (rtc - rte), dom = 0.5 * (rtc + rte) - 0.5 * (rpc + rpe) - pairs$shift,
                                inh_c = rtc - rpc - pairs$shift, inh_e = rte - rpe - pairs$shift))
  d[.COEXPR.TEST.PARTS]
}

## coexpr_stage_unsettled: the pairs of the co-expression bootstrap cb (coexpr_part_table() tables per contrast, with cb$n_boot the replicates of each pair)
## whose calls could still change with more replicates, by the rule the genes follow (stage_unsettled(), .mc_unsettled()): every sign test of a contrast in
## its BH family across pairs (cis minus trans enters only as a split test), and in each classification scheme (.COEXPR.TWO.TEST) the split tests of the
## pair's current branch, each within its branch. eps is the Monte Carlo error level (STAGE.EPS). B_only restricts the result to the pairs that ran B_only
## replicates, so a stage continues only the pairs of the stage before it. Returns the row positions of the unsettled pairs.
coexpr_stage_unsettled <- function(cb, eps, sig = 0.05, B_only = NULL) {
  nb <- cb$n_boot
  stopifnot(length(nb) == nrow(cb$total), is.numeric(eps), length(eps) == 1, eps > 0, eps < 1)
  all_p <- rep(TRUE, length(nb)); hit <- rep(FALSE, length(nb))
  for (nm in setdiff(.COEXPR.TEST.PARTS, "cmt")) hit <- hit | .mc_unsettled(cb[[nm]]$p, nb, 2, all_p, eps, sig)
  for (sc in names(.COEXPR.TWO.TEST)) {
    cl <- .COEXPR.TWO.TEST[[sc]]
    br <- .two_test_branch(p.adjust(cb[[cl[["x"]]]]$p, "BH"), p.adjust(cb[[cl[["y"]]]]$p, "BH"), cb[[cl[["x"]]]]$est, cb[[cl[["y"]]]]$est, sig)
    for (t in .two_test_split_tests(.TWO.TEST.LABELS[[sc]])) hit <- hit | .mc_unsettled(cb[[cl[[t[2]]]]][[t[3]]], nb, if (t[3] == "p") 2 else 1, br %in% t[1], eps, sig)
  }
  if (!is.null(B_only)) hit <- hit & nb == B_only
  which(hit)
}

## se_floor_row: for attenuation floor f, the number of items (pairs or genes, named count_label) whose attenuation attn is at least f and the median
## bootstrap SE among them. se is a named list of SE vectors aligned with attn; each gives a median_<name> column.
se_floor_row <- function(f, attn, se, count_label = "n_pairs") {
  keep <- attn >= f
  out <- data.frame(floor = f, n = sum(keep))
  names(out)[2] <- count_label
  for (nm in names(se)) out[[paste0("median_", nm)]] <- if (any(keep)) median(se[[nm]][keep]) else NA_real_
  out
}

## coexpr_two_test_class: the two-test classes of every pair in one scheme, the analogue of two_test_class() for genes: the primaries X and Y tested by the
## sign test with BH across pairs, the equivalence tests against the pair margin (COEXPR.MARGIN; dom against half of it) and the split tests adjusted within
## each branch, all by classify_two_test() with the labels of the genes (.TWO.TEST.LABELS). cb is the co-expression bootstrap (coexpr_part_table() rows per
## contrast, each with est, p and pe). Returns one row per pair with the estimates of X and Y, the group, class, branch and split, and the descriptors of
## the scheme (the share of X and the bounded ratio rho, as for genes).
coexpr_two_test_class <- function(cb, scheme = names(.COEXPR.TWO.TEST), sig = 0.05) {
  scheme <- match.arg(scheme)
  cl <- .COEXPR.TWO.TEST[[scheme]]
  stopifnot(all(cl %in% names(cb)), all(vapply(cl, function(k) all(c("est", "p", "pe") %in% names(cb[[k]])), logical(1))))
  v <- function(k, col) cb[[cl[[k]]]][[col]]
  r <- classify_two_test(qx = p.adjust(v("x", "p"), "BH"), qy = p.adjust(v("y", "p"), "BH"), ex = v("x", "est"), ey = v("y", "est"),
                         pex = v("x", "pe"), pey = v("y", "pe"), ps = v("s", "p"), pes = v("s", "pe"), es = v("s", "est"),
                         po = v("o", "p"), peo = v("o", "pe"), eo = v("o", "est"), labels = .TWO.TEST.LABELS[[scheme]], sig = sig)
  X <- v("x", "est"); Y <- v("y", "est"); ds <- .two_test_descriptors(X, Y)
  data.frame(gene_i = cb[[cl[["x"]]]]$gene_i, gene_j = cb[[cl[["x"]]]]$gene_j, scheme = scheme, x_est = X, y_est = Y, r,
             share = ds$share, rho = ds$rho, stringsAsFactors = FALSE)
}

## plot_coexpr_scatter: the two primary contrasts of every gene pair in one classification scheme (coexpr_two_test_class() rows: x_est, y_est, class), coloured
## by class, the pairwise analogue of plot_cis_trans_class() (regulation: cis on x, trans on y) and plot_dom_class() (inheritance: X = H - Se on x, Y = H - Sc
## on y; trans inheritance: He - Pe on x, Hc - Pc on y). Both axes share one symmetric range (unless lim is given).
plot_coexpr_scatter <- function(ct, scheme = c("regulation", "inheritance", "trans_inh"), main = NULL, lim = NULL) {
  scheme <- match.arg(scheme)
  spec <- switch(scheme,
    regulation  = list(levels = REG.CLASS, cols = COLOR.LIST.1, xlab = "cis: hybrid Sc - Se change in correlation", ylab = "trans: parents - hybrid (change in correlation)",
                       main = "co-expression: cis vs trans"),
    inheritance = list(levels = DOM.CLASS, cols = COLOR.LIST.2, xlab = "X: hybrid - Se parent (correlation)", ylab = "Y: hybrid - Sc parent (correlation)",
                       main = "co-expression: inheritance"),
    trans_inh   = list(levels = TDOM.CLASS, cols = COLOR.LIST.2T, xlab = "X: He - Se parent (correlation)", ylab = "Y: Hc - Sc parent (correlation)",
                       main = "co-expression: trans inheritance"))
  x <- ct$x_est; y <- ct$y_est; cls <- ct$class
  ok <- is.finite(x) & is.finite(y) & cls %in% spec$levels
  if (is.null(main)) main <- spec$main
  .se_scatter(x[ok], y = y[ok], xlab = spec$xlab, ylab = spec$ylab, main = main, lim = lim, pt_col = unname(spec$cols[match(cls[ok], spec$levels)]),
              pt_cex = 0.4, legend_labels = spec$levels, legend_cols = unname(spec$cols))
}

## coexpr_perm_draw: one permutation draw for the co-expression nulls of total, cis and trans: the pooled-cell order (n_tot parental cells) and one set of
## per-cell allele swaps of the nH undivided hybrid cells, shared by the cis and the trans null, as the axes share their cells. b is the draw index and is not
## used.
coexpr_perm_draw <- function(b, nH, n_tot) list(
  idx  = sample(n_tot),
  swap = sample(c(TRUE, FALSE), nH, replace = TRUE))

## coexpr_dom_draw: one draw of the dominance null (coexpr_perm_one()): a random order of the pooled Sc cells (the Sc parent's cells, then the Sc residuals of
## the nH hybrid cells of the axis residuals, RESID.AXIS: every hybrid cell) and of the pooled Se cells, split back into parental and hybrid groups of the
## original sizes. b is the draw index and is not used.
coexpr_dom_draw <- function(b, nSC, nSE, nH) list(c = sample(nSC + nH), e = sample(nSE + nH))

## top_sq_eigen: the n_keep largest squared eigenvalues of symmetric matrix m by magnitude, descending
## (the rank-matched statistic of the axis tests in Section 4.9).
top_sq_eigen <- function(m, n_keep) {
  ev <- eigen(m, symmetric = TRUE, only.values = TRUE)$values
  (ev[order(abs(ev), decreasing = TRUE)][seq_len(n_keep)])^2
}

## coexpr_perm_one: one draw of the four null spectra, for rank-matched testing of every candidate axis (Methods: Co-expression, Axes of divergence). draw:
## list(perm = element of DRAWS.PERM.COEXPR, dom = element of DRAWS.DOM.COEXPR). resid: the axis residuals (RESID.AXIS: the undivided hybrid cells as both the
## cis and the trans cells), with the decile of every pair (attr "dom_bins"); the correlations are shrunk, as the axes are (coexpr_decompose(shrink = TRUE)). nSC:
## Sc-parent cell count. The total null reassigns the pooled parental cells to groups of the original sizes; the cis null swaps the two alleles' residuals in a
## random subset of the hybrid cells; the trans null is the total null minus the cis null, the same swaps on the same cells, so total = cis + trans holds in
## every draw as it does for the observed axes. The dominance null
## works within each genome: the Sc parent's cells are pooled with the Sc residuals of the trans cells and the Se parent's with the Se residuals, each pool is
## reassigned to parental and hybrid groups of the original sizes, and dom is recomputed with the shared-shift adjustment applied to the draw (the decile medians
## of the draw's own dom: under the null the hybrid and parental cells are exchangeable, so the observed shift is not subtracted). Returns the top n_keep squared
## eigenvalues by magnitude, descending, for each.
coexpr_perm_one <- function(draw, n_keep, nSC, resid) {
  stopifnot(identical(resid$HYC.SC, resid$HYT.SC), identical(resid$HYC.SE, resid$HYT.SE), length(draw$perm$swap) == ncol(resid$HYC.SC))
  pooled <- cbind(resid$MIX.SC, resid$MIX.SE)
  sw <- function(a, b, s) { a[, s] <- b[, s]; a }
  hsc <- sw(resid$HYC.SC, resid$HYC.SE, draw$perm$swap); hse <- sw(resid$HYC.SE, resid$HYC.SC, draw$perm$swap)
  d <- coexpr_decompose(list(MIX.SC = pooled[, draw$perm$idx[seq_len(nSC)]], MIX.SE = pooled[, draw$perm$idx[-seq_len(nSC)]],
                             HYC.SC = hsc, HYC.SE = hse, HYT.SC = hsc, HYT.SE = hse), bins = NULL, shrink = TRUE)
  pc <- cbind(resid$MIX.SC, resid$HYT.SC)[, draw$dom$c]; pe <- cbind(resid$MIX.SE, resid$HYT.SE)[, draw$dom$e]
  nSE <- ncol(resid$MIX.SE)
  dd <- coexpr_decompose(list(MIX.SC = pc[, seq_len(nSC)], HYT.SC = pc[, -seq_len(nSC)], MIX.SE = pe[, seq_len(nSE)], HYT.SE = pe[, -seq_len(nSE)],
                              HYC.SC = resid$HYC.SC, HYC.SE = resid$HYC.SE), bins = attr(resid, "dom_bins"), shift = NULL, shrink = TRUE)
  list(total = top_sq_eigen(d$total, n_keep), cis = top_sq_eigen(d$cis, n_keep), trans = top_sq_eigen(d$trans, n_keep), dom = top_sq_eigen(dd$dom, n_keep))
}

## Rank-k eigendecomposition of a symmetric gene-by-gene divergence matrix (M ~ sum_k lambda_k v_k
## v_k^T) and how well that low-rank reconstruction predicts the observed off-diagonal entries.
## total_mat: full p x p point-estimate matrix, e.g. COEXPR.POINT$total. k: number of leading
## components. A divergence matrix has eigenvalues of both signs, so the eigenpairs are sorted once here by
## |eigenvalue|, largest first, and every consumer (the rank-k reconstruction, the candidate axes, the
## axis tests, loading1 and vectors[, j]) reads the same ordering: axis j is the j-th largest in
## magnitude. An eigenvector's sign is arbitrary, so each is oriented with its largest loading in magnitude positive: the poles of an axis (its high and
## low loadings) then do not depend on the LAPACK build. Plots reconstruction vs observed on the open device. Returns the reconstruction R^2 (squared
## correlation), all eigenvalues and eigenvectors in that order, and loading1 (the first eigenvector, named by gene).
coexpr_rank_check <- function(total_mat, k = 1) {
  stopifnot(is.numeric(k), length(k) == 1, k >= 1, k <= nrow(total_mat))
  diag(total_mat) <- 0
  eig  <- eigen(total_mat, symmetric = TRUE)
  by_magnitude <- order(abs(eig$values), decreasing = TRUE)
  eig$values   <- eig$values[by_magnitude]
  eig$vectors  <- eig$vectors[, by_magnitude, drop = FALSE]
  eig$vectors  <- sweep(eig$vectors, 2, apply(eig$vectors, 2, function(v) if (v[which.max(abs(v))] < 0) -1 else 1), "*")

  V     <- eig$vectors[, seq_len(k), drop = FALSE]
  recon <- V %*% diag(eig$values[seq_len(k)], k, k) %*% t(V)

  ij   <- which(upper.tri(total_mat), arr.ind = TRUE)
  obs  <- total_mat[ij]
  pred <- recon[ij]
  r2   <- cor(obs, pred)^2

  plot(pred, obs, pch = 16, cex = 0.3, col = adjustcolor(COLOR.GREY[["dark"]], 0.3), xlab = sprintf("rank-%d reconstruction", k), ylab = "observed total_est", main = sprintf("rank-%d model R^2 = %.3f", k, r2))
  abline(0, 1, col = COLOR.ACCENT, lty = 2)

  list(r2 = r2, values = eig$values, vectors = eig$vectors, loading1 = setNames(eig$vectors[, 1], rownames(total_mat)))
}

## axis_mixture_summary: variance explained, effective genes, mixture means and sigmas, and pole sizes of
## one candidate axis a.
axis_mixture_summary <- function(a) c(
  var = a$var_explained, eff_genes = a$eff_genes,
  mu_lo = a$mu[1], mu_hi = a$mu[2],
  sigma_lo = a$sigma[1], sigma_hi = a$sigma[2],
  n_lo = length(a$genes_lo), n_hi = length(a$genes_hi))

## axis_pole_enrichment: GO (BP, MF or CC, simplified) or KEGG enrichment of one pole of a co-expression axis
## (genes) against the co-expressed universe, at a Benjamini-Hochberg cutoff fdr on p.adjust (the Storey q-value
## cutoff is left open), with KEGG from the offline map kegg_data (KEGG.DATA) as in every other enrichment of the run. A pole with fewer than min_genes genes
## returns NULL without testing, and so does a failed enrichment.
axis_pole_enrichment <- function(genes, universe, ont = c("BP", "MF", "CC", "KEGG"), min_genes = 0, fdr = 0.05, kegg_data = NULL) {
  ont <- match.arg(ont)
  stopifnot(is.numeric(fdr), length(fdr) == 1, fdr > 0, fdr <= 1)
  if (length(genes) < min_genes) return(NULL)
  .enrich_one(ont, genes, universe, fdr, kegg_data)
}

## coexpr_axis_cis_trans: cis/trans split of one axis's eigenvalue: v'(total)v, v'(cis)v and v'(trans)v on the same unit eigenvector v (e.g.
## RANK.CHECK$vectors[, k], axis k by |eigenvalue|). pt is the axis point estimate COEXPR.AXIS.POINT (the undivided hybrid cells as both cis and trans
## cells), where total = cis + trans exactly, so check_sum equals total. Returns the three quadratic forms, check_sum and frac_trans = trans / total.
coexpr_axis_cis_trans <- function(v, pt) {
  cis_part   <- as.numeric(t(v) %*% pt$cis   %*% v)
  trans_part <- as.numeric(t(v) %*% pt$trans %*% v)
  total_part <- as.numeric(t(v) %*% pt$total %*% v)
  c(cis = cis_part, trans = trans_part, total = total_part, check_sum = cis_part + trans_part, frac_trans = trans_part / total_part)
}

## pole_trans_fractions: for one gene group g, its size and the fraction in a class with a significant trans contrast (.TRANS_CLASSES) on each
## burst-kinetics axis.
pole_trans_fractions <- function(g, contrasts, disp_class, bsize_class, kbal_class) {
  i <- match(g, contrasts$gene)
  c(n              = length(g),
    pct_disp_trans = mean(disp_class[i] %in% .TRANS_CLASSES, na.rm = TRUE),
    pct_bsize_trans = mean(bsize_class[i] %in% .TRANS_CLASSES, na.rm = TRUE),
    pct_kbal_trans  = mean(kbal_class[i]  %in% .TRANS_CLASSES, na.rm = TRUE))
}

## ============================================================
## 22. GO AND KEGG ENRICHMENT OF ONE GENE SET (Sections 4.8, 7.4 and 8)
## ============================================================

## kegg_local: downloads the organism's KEGG pathway map once, locally,
## so cluster nodes run KEGG enrichment offline through enricher() with
## the same pathway release used everywhere in the run.
kegg_local <- function(org = "sce") {
  kg <- download_KEGG(org)
  if (!"to" %in% names(kg$KEGGPATHID2NAME))
    stop("kegg_local(): KEGGPATHID2NAME has no 'to' (pathway name) column; found: ", paste(names(kg$KEGGPATHID2NAME), collapse = ", "))
  kg$KEGGPATHID2NAME[["to"]] <- sub(" - Saccharomyces cerevisiae \\(budding yeast\\)$", "", kg$KEGGPATHID2NAME[["to"]])
  kg
}

## run_enrichment: GO (BP/CC/MF, simplified) and KEGG enrichment for one gene set against a
## fixed universe. Genes outside the universe are dropped; sets with fewer than 2 genes after
## intersection return all-NULL without calling enrichGO/enrichKEGG. kegg_data (from
## kegg_local()) runs KEGG offline through enricher() with enrichKEGG()'s defaults (BH,
## gene-set size 10 to 500). Every term is judged on its Benjamini-Hochberg adjusted p-value
## (p.adjust) alone: fdr is the BH cutoff (passed as pvalueCutoff, which clusterProfiler applies to
## p.adjust) and the Storey q-value cutoff is left open (qvalueCutoff = 1), so the qvalue column
## never filters terms and is not used. Results for small sets (roughly under 10-15 genes) are
## exploratory; the direction-split sub-label sets (e.g. Opposingcompensatory_Se) are the most likely to
## be that small, and n_genes in the summary table flags it.
run_enrichment <- function(genes, universe, orgdb = org.Sc.sgd.db, keytype = "ORF", kegg_org = "sce", fdr = 0.2, kegg_data = NULL) {
  stopifnot(is.numeric(fdr), length(fdr) == 1, fdr > 0, fdr <= 1)
  genes    <- unique(genes[!is.na(genes)])
  universe <- unique(universe[!is.na(universe)])
  genes    <- intersect(genes, universe)
  onts <- c(BP = "BP", CC = "CC", MF = "MF", KEGG = "KEGG")
  if (length(genes) < 2) return(lapply(onts, function(o) NULL))
  lapply(onts, .enrich_one, genes = genes, universe = universe, fdr = fdr, kegg_data = kegg_data, orgdb = orgdb, keytype = keytype, kegg_org = kegg_org)
}

## .enrich_one: the enrichment of one gene set in one ontology at BH cutoff fdr on p.adjust (q-value cutoff open): GO (BP, CC or MF) simplified to
## non-redundant terms, or KEGG from the offline pathway map kegg_data (kegg_local(), the same release everywhere in a run) or online when kegg_data is NULL.
## NULL when the enrichment fails (for example no gene of the set maps).
.enrich_one <- function(ont, genes, universe, fdr, kegg_data = NULL, orgdb = org.Sc.sgd.db, keytype = "ORF", kegg_org = "sce") tryCatch(
  if (ont != "KEGG") simplify(enrichGO(gene = genes, universe = universe, OrgDb = orgdb, keyType = keytype, ont = ont, pvalueCutoff = fdr, qvalueCutoff = 1))
  else if (is.null(kegg_data)) enrichKEGG(gene = genes, universe = universe, organism = kegg_org, keyType = "kegg", pvalueCutoff = fdr, qvalueCutoff = 1)
  else enricher(gene = genes, universe = universe, TERM2GENE = kegg_data$KEGGPATHID2EXTID, TERM2NAME = kegg_data$KEGGPATHID2NAME, pvalueCutoff = fdr, qvalueCutoff = 1),
  error = function(e) NULL)

## n_sig_terms: number of terms at BH q (p.adjust) < q in one enrichResult, 0 for a
## NULL or empty result (a set too small to test, or no hits)
n_sig_terms <- function(e, q = 0.2) {
  if (is.null(e) || is.null(e@result) || nrow(e@result) == 0) return(0L)
  sum(e@result$p.adjust < q, na.rm = TRUE)
}

## print_enrich_brief: console-friendly view of one enrichResult, since
## the default print() dumps every column (including the full comma-
## separated gene list per term) and R's console truncates that to
## fit width, hiding exactly the columns worth reading. Shows only
## Description, p.adjust, and Count, for the n_top most significant
## terms at BH q (p.adjust) < q. Prints one line and returns invisibly for a
## NULL result or one with nothing significant, rather than an empty
## table with no explanation.
print_enrich_brief <- function(e, q = 0.2, n_top = 10) {
  if (is.null(e) || is.null(e@result) || nrow(e@result) == 0) { cat("  (no terms tested)\n"); return(invisible(NULL)) }
  tab <- e@result[e@result$p.adjust < q, c("Description", "p.adjust", "Count"), drop = FALSE]
  if (nrow(tab) == 0) { cat(sprintf("  (0 terms at BH q < %g)\n", q)); return(invisible(NULL)) }
  tab <- tab[order(tab$p.adjust), ][seq_len(min(n_top, nrow(tab))), ]
  tab$p.adjust <- signif(tab$p.adjust, 3)
  print(tab, row.names = FALSE)
}

## ============================================================
## 23. INTRINSIC AND EXTRINSIC NOISE (Section 5)
## ============================================================
## The intrinsic fraction of Section 5 is omega of Methods Appendix D (ploidy_components(), Section 16), read for the genes above a reliability floor
## (gene_reliability()); the class summaries below apply to it. row_cor() serves the power analysis (Section 10).

## Row-wise Pearson correlation between two same-shape matrices (here genes x cells), vectorized
## across rows; rows with zero variance give NA.
row_cor <- function(A, B) {
  am <- rowMeans(A); bm <- rowMeans(B)
  Ac <- A - am; Bc <- B - bm
  den <- sqrt(rowSums(Ac^2) * rowSums(Bc^2))
  ifelse(den > 0, rowSums(Ac * Bc) / den, NA_real_)
}

## Count, mean and variance of a continuous score within each level of a classification vector
## (rows with NA class or score are dropped). Used for several gene subsets and classifications
## (regulatory, dominance, burst kinetics).
class_mean_var <- function(x, class) {
  ok  <- !is.na(class) & !is.na(x)
  by  <- list(class = class[ok])
  agg <- aggregate(x[ok], by = by, FUN = length)
  data.frame(class = agg$class, n = as.numeric(agg$x), mean = aggregate(x[ok], by = by, FUN = mean)$x,
             var = aggregate(x[ok], by = by, FUN = var)$x, row.names = NULL)
}

## One-way ANOVA testing whether a continuous score differs across levels
## of a classification vector, with Tukey's HSD pairwise comparisons run
## only when the omnibus F-test clears sig, so a non-significant overall
## difference isn't followed by pairwise comparisons that have nothing to
## explain. eta_sq is the between-class sum of squares as a fraction of
## total sum of squares, the size of the class effect independent of
## sample size, meant to sit alongside a significant F/p rather than
## stand in for the Tukey gaps themselves. tukey is NULL when the
## omnibus test doesn't clear sig.
class_anova <- function(x, class, sig = 0.05) {
  ok  <- !is.na(class) & !is.na(x)
  df  <- data.frame(x = x[ok], class = factor(class[ok]))
  ## One class, or no residual degrees of freedom (every class holds a single value): no test to run
  if (nlevels(df$class) < 2 || nrow(df) <= nlevels(df$class))
    return(list(f = NA_real_, df1 = max(nlevels(df$class) - 1L, 0L), df2 = max(nrow(df) - nlevels(df$class), 0L),
                p = NA_real_, eta_sq = NA_real_, tukey = NULL))
  fit <- aov(x ~ class, data = df)
  ov  <- summary(fit)[[1]]
  f_stat  <- ov["class", "F value"]; p_val <- ov["class", "Pr(>F)"]
  ss_between <- ov["class", "Sum Sq"]; ss_total <- ss_between + ov["Residuals", "Sum Sq"]
  eta_sq  <- ss_between / ss_total
  tukey   <- if (is.finite(p_val) && p_val < sig) TukeyHSD(fit)$class else NULL
  list(f = f_stat, df1 = ov["class", "Df"], df2 = ov["Residuals", "Df"], p = p_val, eta_sq = eta_sq, tukey = tukey)
}

## class_stats: applies fun(values, class vector) to every class vector in classes (a list by kind, e.g.
## list(REG = REG.VEC, DOM = DOM.VEC), each a list by quantity), restricted to the genes in idx (positions in the
## class vectors). The result is named "<KIND>.<QUANTITY>", e.g. REG.MEAN, DOM.KBAL.
class_stats <- function(fun, values, classes, idx) {
  out <- list()
  for (kind in names(classes))
    for (q in names(classes[[kind]]))
      out[[paste0(kind, ".", toupper(q))]] <- fun(values, classes[[kind]][[q]][idx])
  out
}

## ============================================================
## 24. PROMOTER ARCHITECTURE (Section 6, nupop_occupancy.R)
## ============================================================
## Three sequence features describe promoter architecture, each read in one window, 50 to 200 bp upstream of the ATG (PROM.WINDOW). A TATA box
## position-weight-matrix score (TATA.PWM) and the longest poly(dA:dT) tract are sequence heuristics scored by functions in this file. Predicted nucleosome
## occupancy comes from NuPoP (Xi et al. 2010, Bioinformatics; extending the duration hidden Markov approach of Wang et al. 2008), whose profile is trained on yeast nucleosome data. All three features depend on sequence alone, so the same functions
## score Sc and Se promoters and no experimental occupancy map for Se is needed. Promoters are defined from each species' genome FASTA and GFF gene annotation,
## because neither species has an annotated promoter set.
## NuPoP is a Bioconductor package. Its trained profile (species = 7) is fit on S. cerevisiae and is applied to both species, so Sc and Se are scored against
## one shared reference. The Se scores therefore carry a cross-species extrapolation, to be stated in the methods alongside the Bucher matrix's
## cross-eukaryote origin. Predicted occupancy runs on the Linux cluster: analysis.R Section 6.1 packages each species' chromosomes and promoter coordinates
## with nupop_cluster_inputs(), cluster/scripts/nupop_occupancy.R runs nupop_occupancy_cluster(), and Section 6.1 scores the returned tracks with
## score_promoters_nupop().

## Reads a genome FASTA into a named DNAStringSet, one sequence per
## chromosome or scaffold. Names are the header text before any whitespace,
## which is how a GFF's seqid column references chromosomes.
read_genome_fasta <- function(path) {
  genome <- Biostrings::readDNAStringSet(path)
  names(genome) <- sub("\\s.*$", "", names(genome))
  genome
}

## Reads a GFF3 annotation and returns one row per gene: gene, seqid,
## start, end (1-based, start < end regardless of strand) and strand, which
## is what extract_promoters() needs to locate each promoter.
##
## Genes are anchored on their exon (coding) features. The exon starts at
## the ATG, the reference point of Basehoar et al.'s location window, and
## excludes annotated UTRs, whose completeness varies between independent
## annotations and is unrelated to promoter divergence.
##
## This Geneious-exported GFF3 has no Parent attribute linking an exon to
## its gene. An exon's Name is the gene name plus a literal "_CDS" suffix
## (true for 6302 of 6306 exon rows), so id_field = "Name" and
## id_suffix = "_CDS" recover the bare gene identifier; sub() leaves names
## without the suffix unchanged. Fragments of a multi-exon gene share one
## identifier and collapse to a single min(start)/max(end) span that
## includes any introns. Use id_suffix = "" for annotations without this
## convention. If id_field is not an attribute column, the function stops
## and lists the available columns.
read_gff_genes <- function(path, feature_type = "exon", id_field = "Name", id_suffix = "_CDS") {
  gr  <- rtracklayer::import(path)
  gr  <- gr[gr$type == feature_type]
  available <- names(S4Vectors::mcols(gr))
  if (!id_field %in% available)
    stop(sprintf("id_field '%s' not found on '%s' features; available attribute columns are: %s", id_field, feature_type, paste(available, collapse = ", ")))
  ids <- S4Vectors::mcols(gr)[[id_field]]
  if (methods::is(ids, "List")) ids <- vapply(ids, `[`, character(1), 1)
  ids <- as.character(ids)
  if (nzchar(id_suffix)) ids <- sub(paste0(id_suffix, "$"), "", ids)
  df <- data.frame(gene   = ids,
                    seqid  = as.character(GenomeInfoDb::seqnames(gr)),
                    start  = BiocGenerics::start(gr),
                    end    = BiocGenerics::end(gr),
                    strand = as.character(BiocGenerics::strand(gr)),
                    stringsAsFactors = FALSE)
  ## One gene, one chromosome and strand: an identifier on two seqids or strands (a duplicated gene or a reused name) stops here with its names
  span <- unique(df[c("gene", "seqid", "strand")])$gene
  if (anyDuplicated(span))
    stop(sprintf("read_gff_genes(): %d identifier(s) sit on more than one seqid or strand, e.g. %s", length(unique(span[duplicated(span)])),
                 paste(head(unique(span[duplicated(span)]), 5), collapse = ", ")))
  starts <- tapply(df$start, df$gene, min)
  ends   <- tapply(df$end,   df$gene, max)
  first  <- df[!duplicated(df$gene), c("gene", "seqid", "strand")]
  data.frame(gene      = first$gene,
             seqid     = first$seqid,
             start     = starts[first$gene],
             end       = ends[first$gene],
             strand    = first$strand,
             row.names = NULL,
             stringsAsFactors = FALSE)
}

## Extracts the promoter of every gene in genes: the sequence immediately
## upstream of its start codon, up to max_bp long or up to the nearest
## neighboring gene on the same chromosome, whichever is shorter, so a
## promoter stops at the neighbor's boundary. The boundary on the + strand is
## the largest end among all genes that start before the gene (a running
## maximum over the genes sorted by start, so a long gene upstream still
## bounds the promoter when a shorter gene lies between them); on the - strand, the mirror
## image, it is the smallest start among all genes that end after the gene (a gene nested
## inside it does not bound it, while a host gene that contains it does). A gene that lies
## inside another gene or overlaps its neighbor has no region left, which the min_bp rule below
## handles. A divergent gene pair gets
## its full shared intergenic region and tightly spaced genes get short
## promoters, both genuine features of the genome.
##
## min_bp is the one exception to the neighbor boundary. A region shorter
## than min_bp is too short to score a TATA box, poly(dA:dT) tract or
## NuPoP window, so extraction continues into the neighboring gene's
## coding sequence until min_bp is reached (or the chromosome ends). Such
## genes are flagged in the "extended" attribute, so scores from extended
## regions stay identifiable downstream. Genes with no usable region keep
## "" and NA coordinates.
##
## Every returned sequence reads 5' to 3' on its own gene's strand, with
## the end of the string nearest the start codon; minus-strand promoters
## are reverse-complemented. Orientation matters for score_promoters() (the
## consensus is not a palindrome) but not for the poly(dA:dT) run length (an A/T run
## has the same length on either strand). The "coords" attribute holds
## each promoter's genomic seqid, start, end (start < end) and strand.
extract_promoters <- function(genome, genes, max_bp = 300, min_bp = 50) {
  out      <- setNames(vector("character", nrow(genes)), genes$gene)
  extended <- setNames(vector("logical",   nrow(genes)), genes$gene)
  coords   <- data.frame(gene = genes$gene, seqid = NA_character_,
                          start = NA_integer_, end = NA_integer_,
                          strand = NA_character_, stringsAsFactors = FALSE)
  rownames(coords) <- genes$gene
  for (sq in unique(genes$seqid)) {
    g <- genes[genes$seqid == sq, ]
    g <- g[order(g$start), ]
    chrom <- genome[[sq]]
    ## Neighbor boundaries over all genes, not only the adjacent one. prev_end[i] is the largest end among
    ## genes whose start is smaller than gene i's (0 when none; findInterval counts the genes that start
    ## strictly before), and next_start[i] the smallest start among genes whose end is larger than gene i's
    ## (Inf when none), a suffix minimum over the genes sorted by end. A value at or inside the gene
    ## leaves the promoter region empty.
    n_before   <- findInterval(g$start - 1, g$start)
    prev_end   <- c(0, cummax(g$end))[n_before + 1]
    by_end     <- order(g$end)
    n_le_end   <- findInterval(g$end, g$end[by_end])
    next_start <- c(rev(cummin(rev(g$start[by_end]))), Inf)[n_le_end + 1]
    for (i in seq_len(nrow(g))) {
      ext <- FALSE
      if (g$strand[i] == "+") {
        limit   <- prev_end[i] + 1
        p_end   <- g$start[i] - 1
        p_start <- max(limit, p_end - max_bp + 1, 1)
        if (p_end - p_start + 1 < min_bp) {
          p_start_ext <- max(p_end - min_bp + 1, 1)
          if (p_start_ext < p_start) { p_start <- p_start_ext; ext <- TRUE }
        }
        seq <- if (p_start > p_end) "" else
          as.character(Biostrings::subseq(chrom, p_start, p_end))
      } else {
        limit   <- if (is.finite(next_start[i])) next_start[i] - 1 else length(chrom)
        p_start <- g$end[i] + 1
        p_end   <- min(limit, p_start + max_bp - 1, length(chrom))
        if (p_end - p_start + 1 < min_bp) {
          p_end_ext <- min(p_start + min_bp - 1, length(chrom))
          if (p_end_ext > p_end) { p_end <- p_end_ext; ext <- TRUE }
        }
        seq <- if (p_start > p_end) "" else
          as.character(Biostrings::reverseComplement(Biostrings::subseq(chrom, p_start, p_end)))
      }
      out[g$gene[i]]      <- toupper(seq)
      extended[g$gene[i]] <- ext && nchar(seq) > 0
## Coordinates are recorded only for nonempty promoters; genes with "" keep
## NA coordinates, which is how downstream code skips them. start/end are
## the lower/higher genomic position regardless of strand; strand tells a
## reader whether to read the span forward or reverse-complement it.
      if (nchar(seq) > 0)
        coords[g$gene[i], c("seqid", "start", "end", "strand")] <-
          list(sq, p_start, p_end, g$strand[i])
    }
  }
  attr(out, "extended") <- extended
  attr(out, "coords")   <- coords
  out
}

## Position frequency matrix for the eukaryotic TATA box (Bucher 1990,
## J Mol Biol 212:563-578), the eight TATAWAWR positions Basehoar's
## consensus also uses, giving base percentages per position (divided by
## 100 here) for a continuous score. Bucher derived it from 502 eukaryotic
## RNA polymerase II promoters, so it is quantitative but not
## Saccharomyces-specific, a limitation to state in the methods.
TATA.PWM <- rbind(
  A = c(4.1, 90.5,  0.8, 91.0, 68.9, 92.5, 57.1, 39.8),
  T = c(79.5, 9.0, 96.1,  7.7, 31.1,  1.6, 31.1,  8.5),
  G = c(4.6,  0.5,  0.5,  1.3,  0.0,  5.1, 11.3, 40.4),
  C = c(11.8, 0.0,  2.6,  0.0,  0.0,  0.8,  0.5, 11.3)) / 100

## PROM.WINDOW: Basehoar et al.'s location window for functional TATA boxes, 50 to 200 bp upstream of the ATG. TATA.PWM says what a TATA box looks like; this
## window says where to look for one, and the poly(dA:dT) tract and the NuPoP occupancy score read the same window.
PROM.WINDOW <- c(50, 200)

## Scores the TATA box and the longest poly(dA)/poly(dT) run of every sequence in a
## named vector, both within the Basehoar window (window, PROM.WINDOW), and returns one row per gene, ready to merge across
## species. prom_len is the extracted promoter length, so short or empty
## promoters can be told apart from full-length ones that scored low.
## prom_extended carries extract_promoters()'s "extended" attribute
## (FALSE for all genes when absent), flagging promoters that reached the
## min_bp floor by crossing into a neighboring gene's coding sequence.
## tata_pos and polyat_pos give each best match's first base in bp
## upstream of the ATG (prom_len - string index + 1), a distance that is
## comparable between promoters of different lengths; NA propagates from
## the score. Comparing tata_pos or polyat_pos alongside tata_delta or
## polyat_delta separates an indel (same element at a shifted distance)
## from a substitution that changed which site scores best.
score_promoters <- function(seqs, window = PROM.WINDOW) {
  ## Scans the Basehoar location window of a promoter sequence and scores
  ## every 8-mer against TATA.PWM as a log2 odds ratio relative to a uniform
  ## 25% base composition, returning the best-scoring 8-mer as a continuous
  ## score. A pseudocount of 0.001 floors the matrix's zero cells, so one mismatch at an
  ## otherwise conserved position lowers the score without forcing -Inf.
  ## Each 8-mer lies entirely within the window. Directional: seq must be
  ## oriented 5' to 3' relative to its own gene, with the promoter-proximal
  ## end at the end of the string (see extract_promoters()). position is the
  ## string index of the best 8-mer's first base and motif is its sequence.
  ## Windows containing N or other non-ACGT bases score NA; ties go to the
  ## most upstream 8-mer.
  log_odds  <- log2(pmax(TATA.PWM, 0.001) / 0.25)
  motif_len <- ncol(TATA.PWM)
  tata     <- lapply(seqs, function(seq) {
    n <- nchar(seq)
    idx_lo <- max(1, n - window[2] + 1)
    idx_hi <- n - window[1] - motif_len + 2
    if (idx_hi < idx_lo) return(list(score = NA, position = NA, motif = NA))
    starts <- idx_lo:idx_hi
    base_row <- match(strsplit(seq, "")[[1]], rownames(log_odds))                 # NA for N and other non-ACGT codes, so their windows score NA
    scores <- vapply(starts, function(i) sum(log_odds[cbind(base_row[i + seq_len(motif_len) - 1], seq_len(motif_len))]), numeric(1))
    if (all(is.na(scores))) return(list(score = NA, position = NA, motif = NA))
    best <- which.max(scores)
    list(score = scores[best], position = starts[best], motif = substring(seq, starts[best], starts[best] + motif_len - 1))
  })
  ## Finds the longest poly(dA) or poly(dT) run in the same Basehoar window as the TATA score
  ## (window[1] to window[2] bp upstream of the ATG), so the three features read one stretch of
  ## promoter and promoters of different lengths are measured over the same span. A run is one
  ## repeated base, so A and T runs are measured separately and the longer wins, and a mixed
  ## stretch such as ATATAT does not count as a tract; a run that crosses a window edge counts
  ## only its bases inside the window. These homopolymer runs, the two strands of a
  ## poly(dA:dT) tract, are the feature behind poly(dA:dT)-mediated nucleosome exclusion. The
  ## search is strand-symmetric, so it runs on the promoter as extracted. An empty sequence, or
  ## one too short to reach the window, gives NA (no promoter to measure), so a missing promoter
  ## is not read as a measured length of 0 in polyat_delta. position is the string index (in the
  ## whole promoter) of the tract's first base and tract is its sequence (its first base says
  ## whether it is a dA or a dT run).
  polyat   <- lapply(seqs, function(seq) {
    n <- nchar(seq)
    idx_lo <- max(1, n - window[2] + 1)
    idx_hi <- n - window[1] + 1
    if (n == 0 || idx_hi < idx_lo) return(list(length = NA, position = NA, tract = NA))
    runs <- gregexpr("A+|T+", substring(seq, idx_lo, idx_hi))[[1]]
    lens <- attr(runs, "match.length")
    if (runs[1] == -1) return(list(length = 0, position = NA, tract = NA))
    best <- which.max(lens); start <- idx_lo + runs[best] - 1
    list(length = lens[best], position = start, tract = substring(seq, start, start + lens[best] - 1))
  })
  len      <- nchar(seqs)
  tata_idx   <- sapply(tata,   `[[`, "position")
  polyat_idx <- sapply(polyat, `[[`, "position")
  extended   <- attr(seqs, "extended")
  if (is.null(extended)) extended <- setNames(rep(FALSE, length(seqs)), names(seqs))
  data.frame(gene          = names(seqs),
             prom_len      = len,
             prom_extended = unname(extended[names(seqs)]),
             tata_score    = sapply(tata, `[[`, "score"),
             tata_pos      = len - tata_idx + 1,
             tata_motif    = sapply(tata, `[[`, "motif"),
             polyat_len    = sapply(polyat, `[[`, "length"),
             polyat_pos    = len - polyat_idx + 1,
             polyat_tract  = sapply(polyat, `[[`, "tract"),
             row.names  = NULL,
             stringsAsFactors = FALSE)
}

## .promoter_coords: the coordinates (gene, seqid, start, end, strand) of the nonempty promoters of extract_promoters()'s return value, the key the NuPoP
## inputs and the returned tracks share. caller names the function in the error when seqs lacks them.
.promoter_coords <- function(seqs, caller) {
  coords <- attr(seqs, "coords")
  if (is.null(coords))
    stop(sprintf("%s() reads coords from the 'coords' attribute of extract_promoters()'s return value. Pass PROM.SC or PROM.SE directly as returned in Section 6.1.", caller))
  coords[!is.na(coords$start), c("gene", "seqid", "start", "end", "strand")]
}

## Packages one species for the cluster job. genome is a DNAStringSet of
## full chromosomes (e.g. GENOME.SC) and seqs is extract_promoters()'s
## return value, which carries the "coords" attribute. Chromosomes become
## plain character strings, so the cluster job needs NuPoP but not
## Biostrings. NuPoP's parser reads A, C, G, T and N, so any other IUPAC
## code in a draft assembly is written as N, the symbol NuPoP uses for an
## unknown base.
nupop_cluster_inputs <- function(genome, seqs) {
  coords <- .promoter_coords(seqs, "nupop_cluster_inputs")
  chroms <- vapply(unique(coords$seqid), function(sq) {
    s <- toupper(as.character(genome[[sq]]))
    n_ambig <- nchar(gsub("[ACGTN]", "", s))
    if (n_ambig > 0) message(sprintf("  %s: %d IUPAC code(s) written as N", sq, n_ambig))
    gsub("[^ACGTN]", "N", s)
  }, character(1))
  list(chroms = chroms, coords = coords)
}

## nupop_occupancy_cluster: scores every chromosome in one species' inputs and returns each gene's
## promoter occupancy track. Rounds of windows run until every window is
## scored or reaches min_core_bp. Minus-strand slices are reversed so the
## promoter-proximal end sits at the end of every vector, matching
## the TATA and poly(dA:dT) scores in score_promoters() on the same gene's sequence. The
## coords the tracks came from travel with the result, so
## score_promoters_nupop() can confirm they match the current promoters.
##
## Each chromosome is scored as a series of core windows (window_bp,
## 250 kb by default), and each core is extended by `flank` bp of real
## genomic sequence on both sides before NuPoP sees it. Only the core is
## kept. NuPoP's own Fortran partitions long sequences the same way, with
## 7000 bp of overlap on each side of every partition, and a direct
## comparison on a 400 kb test sequence gave occupancy identical to the
## whole-sequence prediction at every position, to the three decimals
## NuPoP writes.
##
## Every window runs in its own forked process (mclapply with
## mc.preschedule = FALSE), so the job carries on when NuPoP cannot
## process a window. Such a window is split into two halves, each with
## its own flanks, and the halves run in the next round. The split
## repeats down to min_core_bp. A smallest window that still ends early
## runs once more with fallback_flank bp of context (2000 bp by default).
## On the same test sequence, 2000 bp flanks matched the whole-sequence
## prediction to within 0.001 at every position, while 1000 bp flanks
## differed by up to 0.034. The returned list carries two tables as
## attributes, "reduced_flank_regions" for windows scored with fallback
## flanks and "failed_regions" for windows left as NA.
##
## NuPoP keeps occupancy between 0 and 1 and writes -0.05 at every N
## position and at every non-N stretch shorter than one nucleosome
## (148 bp). Those positions are recorded as NA, so a promoter beside an
## assembly gap averages only real predictions.
##
## species = 7 selects NuPoP's S. cerevisiae profile, applied to both
## species so they share one reference. model = 4 selects the
## fourth-order Markov model.
nupop_occupancy_cluster <- function(inputs, species = 7, model = 4,
                                    window_bp = 250000, flank = 7000, fallback_flank = 2000,
                                    min_core_bp = 5000, cores = 1) {
  stopifnot(is.list(inputs), is.numeric(cores), length(cores) == 1, cores >= 1,
            is.numeric(window_bp), window_bp >= 1, is.numeric(flank), flank >= 0,
            is.numeric(fallback_flank), fallback_flank >= 0, is.numeric(min_core_bp), min_core_bp >= 1)
  ## Runs a table of core windows (seqid, start, end) with `flank` bp of
  ## context, one forked process per window, and returns one result per
  ## row. A window whose process ends early returns NULL or a try-error,
  ## which the caller reads as "split and rerun". NuPoP's compiled code can abort the
  ## process that hosts it, so every window runs in a forked child even with cores = 1
  ## (mclapply() with one core would run in this process): a crash then costs one window,
  ## not the whole job.
  nupop_run_windows <- function(chroms, tasks, flank, species, model, cores, work_root) {
    ## Predicts occupancy for one sequence in the current process and returns
    ## positions core_from to core_to. Each call works in its own temporary
    ## folder, because NuPoP writes its prediction file into the working
    ## directory. The folder name carries the process ID, which is unique
    ## among running processes, so forked workers that start from the same
    ## tempfile() state still receive separate folders. The folders sit under
    ## work_root, beside R's session temp directory, so each worker's files stay
    ## independent of every other worker.
    one_window <- function(i) {
      s  <- chroms[[tasks$seqid[i]]]
      ws <- max(1, tasks$start[i] - flank)
      we <- min(nchar(s), tasks$end[i] + flank)
      seg_seq <- substr(s, ws, we)
      core_from <- tasks$start[i] - ws + 1
      core_to <- tasks$end[i] - ws + 1
      n <- nchar(seg_seq)
      ## NuPoP scores sequences of at least 148 bp, one nucleosome plus one base
      if (n < 148) return(rep(NA_real_, core_to - core_from + 1))
      wd <- tempfile(pattern = sprintf("nupop_pid%d_", Sys.getpid()), tmpdir = work_root)
      dir.create(wd, recursive = TRUE)
      old_wd <- setwd(wd)
      on.exit({ setwd(old_wd); unlink(wd, recursive = TRUE) }, add = TRUE)

      st <- seq(1, n, by = 80)
      writeLines(c(">window", substring(seg_seq, st, pmin(st + 79, n))), "window.fa")
      invisible(utils::capture.output(NuPoP::predNuPoP("window.fa", species = species, model = model)))
      pred <- paste0("window.fa_Prediction", model, ".txt")
      if (!file.exists(pred)) return(NULL)

      ## Columns are Position, P.start, Occup, N/L, Affinity. NULL skips a column.
      tab  <- scan(pred, what = list(0L, NULL, 0, NULL, NULL), skip = 1, quiet = TRUE)
      occ  <- rep(NA_real_, n)
      keep <- tab[[1]] >= 1 & tab[[1]] <= n & tab[[3]] >= 0
      occ[tab[[1]][keep]] <- tab[[3]][keep]
      occ[core_from:core_to]
    }
    if (cores >= 2) {
      parallel::mclapply(seq_len(nrow(tasks)), one_window, mc.cores = cores, mc.preschedule = FALSE)
    } else {
      lapply(seq_len(nrow(tasks)), function(i) {
        res <- parallel::mccollect(parallel::mcparallel(one_window(i)))
        if (length(res) == 0) NULL else res[[1]]   # a child that died returns nothing
      })
    }
  }

  chroms <- inputs$chroms
  coords <- inputs$coords
  occ    <- vector("list", length(chroms)); names(occ) <- names(chroms)
  for (sq in names(chroms)) occ[[sq]] <- rep(NA_real_, nchar(chroms[[sq]]))

  ## Node-local scratch space for every window's files, removed at the end
  work_root <- file.path(dirname(tempdir()), sprintf("nupop_work_%d", Sys.getpid()))
  dir.create(work_root, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(work_root, recursive = TRUE), add = TRUE)

  tasks <- do.call(rbind, lapply(names(chroms), function(sq) {
    n <- nchar(chroms[[sq]])
    s <- seq(1, n, by = window_bp)
    data.frame(seqid = sq, start = s, end = pmin(s + window_bp - 1, n), stringsAsFactors = FALSE)
  }))

  reduced <- NULL
  failed  <- NULL
  round   <- 0
  while (nrow(tasks) > 0) {
    round <- round + 1
    t0    <- Sys.time()
    res   <- nupop_run_windows(chroms, tasks, flank, species, model, cores, work_root)
    ## A window is scored when its result is numeric and covers every base of the window.
    ok    <- vapply(res, is.numeric, logical(1)) & lengths(res) == tasks$end - tasks$start + 1
    for (i in which(ok)) occ[[tasks$seqid[i]]][tasks$start[i]:tasks$end[i]] <- res[[i]]

    bad   <- tasks[!ok, , drop = FALSE]
    small <- bad[bad$end - bad$start + 1 <= min_core_bp, , drop = FALSE]
    big   <- bad[bad$end - bad$start + 1 >  min_core_bp, , drop = FALSE]

    if (nrow(small) > 0) {
      res2 <- nupop_run_windows(chroms, small, fallback_flank, species, model, cores, work_root)
      ok2  <- vapply(res2, is.numeric, logical(1)) & lengths(res2) == small$end - small$start + 1
      for (i in which(ok2)) occ[[small$seqid[i]]][small$start[i]:small$end[i]] <- res2[[i]]
      if (any(ok2))  reduced <- rbind(reduced, cbind(small[ok2, , drop = FALSE], flank = fallback_flank))
      if (any(!ok2)) failed  <- rbind(failed, small[!ok2, , drop = FALSE])
    }

    mid   <- (big$start + big$end) %/% 2
    tasks <- rbind(data.frame(seqid = big$seqid, start = big$start, end = mid,     stringsAsFactors = FALSE),
                   data.frame(seqid = big$seqid, start = mid + 1,   end = big$end, stringsAsFactors = FALSE))
    cat(sprintf("[%s] round %d: %d windows scored, %d split for the next round, %.1f min\n",
                format(Sys.time(), "%H:%M:%S"), round, sum(ok), nrow(big),
                as.numeric(difftime(Sys.time(), t0, units = "mins"))))
    flush.console()
  }

  out <- setNames(vector("list", nrow(coords)), coords$gene)
  for (i in seq_len(nrow(coords))) {
    s <- occ[[coords$seqid[i]]][coords$start[i]:coords$end[i]]
    out[[coords$gene[i]]] <- if (coords$strand[i] == "-") rev(s) else s
  }
  attr(out, "coords")                <- coords
  attr(out, "reduced_flank_regions") <- reduced
  attr(out, "failed_regions")        <- failed
  out
}

## report_regions: prints the regions that needed fallback flanks or stayed unscored, so the job log records them next to the progress lines.
report_regions <- function(occ, label) {
  red <- attr(occ, "reduced_flank_regions")
  bad <- attr(occ, "failed_regions")
  cat(sprintf("%s: %d promoters, %d region(s) scored with fallback flanks, %d region(s) unscored (%d bp)\n",
              label, length(occ), if (is.null(red)) 0L else nrow(red),
              if (is.null(bad)) 0L else nrow(bad),
              if (is.null(bad)) 0L else sum(bad$end - bad$start + 1)))
  if (!is.null(bad)) print(bad, row.names = FALSE)
}

## Returns one row per gene (gene, occ_score) from the occupancy tracks
## the cluster job produced (NUPOP.OCC.SC or NUPOP.OCC.SE, loaded from
## nupop_output.rda); merge it onto score_promoters()'s table by gene.
## seqs must be extract_promoters()'s return value. The coordinate check
## confirms the tracks were computed from the same promoters as seqs, so a
## change to PROM.MAX.BP, PROM.MIN.BP or the annotation is caught here.
## Genes in an unscored region carry NA, and the region tables travel with
## the scores as attributes.
score_promoters_nupop <- function(seqs, occ_list, window = PROM.WINDOW) {
  coords <- .promoter_coords(seqs, "score_promoters_nupop")
  if (!isTRUE(all.equal(coords, attr(occ_list, "coords"), check.attributes = FALSE)))
    stop("score_promoters_nupop(): these promoters differ from the ones the cluster job scored. Save nupop_inputs.rda again in Section 6.1 and rerun nupop_occupancy.R.")
  ## Reduces each gene's occupancy track to the mean predicted occupancy over the Basehoar window of the TATA score (50 to 200 bp upstream of the ATG), so
  ## occupancy and TATA read the same stretch of promoter. A window made entirely of NA positions returns NA.
  occ_score <- vapply(names(seqs), function(g) {
    n      <- nchar(seqs[[g]])
    occ    <- occ_list[[g]]
    idx_lo <- max(1, n - window[2] + 1)
    idx_hi <- min(n, n - window[1] + 1)
    if (n == 0 || idx_hi < idx_lo || length(occ) < n) return(NA_real_)
    vals <- occ[idx_lo:idx_hi]
    if (all(is.na(vals))) NA_real_ else mean(vals, na.rm = TRUE)
  }, numeric(1))
  scores    <- data.frame(gene = names(seqs), occ_score = unname(occ_score),
                          row.names = NULL, stringsAsFactors = FALSE)
  attr(scores, "reduced_flank_regions") <- attr(occ_list, "reduced_flank_regions")
  attr(scores, "failed_regions")        <- attr(occ_list, "failed_regions")
  scores
}

## architecture_noise_check: tests whether a promoter feature associates with a species' own dispersion phi at fixed mean, log(DISP) ~ feature + log(MU)
## over the genes of one fit (a SPLIT.FITS data frame, Section 6.2). score is a numeric vector of one feature (tata_score, polyat_len or occ_score) named by
## gene. Published experiments predict the sign of the coefficient: positive for the TATA score and for occupancy (larger bursts in TATA-containing
## promoters and in promoters lacking a nucleosome-free region; Hornung et al. 2012, https://doi.org/10.1101/gr.139378.112) and negative for the
## poly(dA:dT) length (nucleosome-disfavoring sequences lower noise at a given mean; Dadiani et al. 2013, https://doi.org/10.1101/gr.149096.112;
## Sharon et al. 2014, https://doi.org/10.1101/gr.168773.113). r2_partial is the R-squared the feature adds to the model with log(MU) alone, the size of the association, which p cannot give at thousands
## of genes. The response and covariate columns of the result name the two fit columns.
architecture_noise_check <- function(fit, score, feature) {
  ## Confirms the two fit columns and the feature score are numeric before
  ## modelling, and names the column and its class when one is not
  for (col in c("DISP", "MU")) {
    v <- if (col %in% colnames(fit)) fit[, col] else NULL
    if (!is.numeric(v))
      stop(sprintf("architecture_noise_check(%s): fit column '%s' must be numeric, and it is %s. Fit columns: %s",
                   feature, col, if (is.null(v)) "absent" else paste(class(v), collapse = "/"),
                   paste(colnames(fit), collapse = ", ")), call. = FALSE)
  }
  if (!is.numeric(score) || is.null(names(score)))
    stop(sprintf("architecture_noise_check(%s): score must be a numeric vector named by gene, and it is %s",
                 feature, paste(class(score), collapse = "/")), call. = FALSE)
  g <- intersect(rownames(fit), names(score))
  y <- fit[g, "DISP"]; z <- fit[g, "MU"]; x <- score[g]
  ok  <- is.finite(y) & y > 0 & is.finite(z) & z > 0 & is.finite(x)
  m_full    <- lm(log(y[ok]) ~ x[ok] + log(z[ok]))
  m_reduced <- lm(log(y[ok]) ~ log(z[ok]))
  s <- summary(m_full)$coefficients
  data.frame(feature    = feature, response = "DISP", covariate = "MU", n = sum(ok),
             estimate   = unname(s["x[ok]", "Estimate"]),
             p          = unname(s["x[ok]", "Pr(>|t|)"]),
             r2_partial = summary(m_full)$r.squared - summary(m_reduced)$r.squared)
}

## Predicted sign of each tested quantity's cis contrast relative to the noise-oriented promoter shift (ARCH$<feature>_noise_delta, positive when the
## Se promoter carries the value tied to higher noise: a higher TATA score, a shorter poly(dA:dT) tract, a higher occupancy; Section 6.3), the one
## prespecified direction the concordance tests use. disp is the primary test: disp_cis_est = log2(DISP_Sc) - log2(DISP_Se) is negative when the Se
## allele is noisier, so sign(delta) should equal -sign(disp_cis_est) (-1). bsize is read from the identity log BSIZE = log MU + log DISP:
## a feature that raises DISP at fixed mean moves log BSIZE the same way, so sign(delta) should equal
## -sign(bsize_cis_est) (-1). The bsize test follows from the disp prediction and the mean contrast enters it, so
## it is a secondary check that carries no independent mechanism. kbal has no independent prediction and is not tested.
.PROMOTER_PREDICTED_SIGN <- c(disp = -1, bsize = -1)

## Genes eligible for the promoter concordance tests: in a class with a cis component, with the
## promoter shift (delta) and the cis estimate both defined, and neither exactly 0 (a zero has no
## sign to match). Shared by promoter_direction_test() and concordance_by_magnitude().
.concordance_eligible <- function(delta, est, reg_class, cis_classes = .CIS_CLASSES) {
  reg_class %in% cis_classes & !is.na(delta) & !is.na(est) & sign(delta) != 0 & sign(est) != 0
}

## .concordant: TRUE where the promoter shift delta has the predicted sign (.PROMOTER_PREDICTED_SIGN) relative to the cis estimate of quantity.
.concordant <- function(delta, est, quantity) sign(delta) == .PROMOTER_PREDICTED_SIGN[[quantity]] * sign(est)

## Tests whether the direction of each promoter feature's between-species
## shift matches the direction published experiments predict: a higher TATA score,
## a shorter poly(dA:dT) tract or a higher occupancy goes with higher DISP (Section 6.3).
## delta is the noise-oriented shift (ARCH$<feature>_noise_delta), positive when the Se
## promoter carries the value tied to higher noise. disp_cis_est = log2(DISP_Sc) - log2(DISP_Se),
## so a negative value means Se has the higher DISP and is the noisier allele, and the prediction is
## that delta > 0. A gene is
## concordant when sign(delta) == .PROMOTER_PREDICTED_SIGN[[quantity]] *
## sign(<quantity>_cis_est). disp is the primary, prespecified test, with predicted sign -1 (the
## noisier allele carries the feature value tied to higher noise). For quantity "bsize" the predicted sign is
## also -1 (log BSIZE = log MU + log DISP), so concordance there asks whether delta has the sign
## opposite to bsize_cis_est; it is a secondary test that follows from the disp prediction (see
## .PROMOTER_PREDICTED_SIGN). kbal is not tested. The result carries the
## quantity and the predicted sign beside each feature.
##
## The test runs on the full any-cis gene set (cis_classes), without the
## arch_frac magnitude cutoff used by promoter_noise_candidates(), because
## selecting on magnitude first would cost power. If promoter architecture is unrelated to which allele is noisier, concordance is not one half
## when either the promoter shifts or the cis estimates lean toward one species: with a the genes whose shift is positive and b those whose
## oriented estimate (predicted sign times the estimate) is positive, out of n, the expected concordance is (a b + (n - a)(n - b)) / n^2. The
## test therefore permutes the shifts across the eligible genes, which keeps both sign frequencies; the number concordant is then
## 2 X + n - a - b with X hypergeometric (the genes positive on both), so the one-sided permutation p-value (p) is exact, with no draws. The
## binomial test against one half (p_binom50) is kept beside it. Genes with delta or estimate equal to 0 are dropped. A non-significant
## result means the candidate tables in Section 6.5 should be read with caution.
promoter_direction_test <- function(contrasts, arch, reg_class, quantity = c("disp", "bsize"), cis_classes = .CIS_CLASSES) {
  quantity <- match.arg(quantity)
  stopifnot(nrow(contrasts) == length(reg_class), all(arch$gene == contrasts$gene, na.rm = TRUE))
  est <- contrasts[[paste0(quantity, "_cis_est")]]
  predicted_sign <- .PROMOTER_PREDICTED_SIGN[[quantity]]
  one_feature <- function(delta) {
    ok <- .concordance_eligible(delta, est, reg_class, cis_classes)
    n          <- sum(ok)
    n_conc     <- sum(.concordant(delta[ok], est[ok], quantity))
    a <- sum(delta[ok] > 0); b <- sum(predicted_sign * est[ok] > 0)
    x_min <- ceiling((n_conc - n + a + b) / 2)                       # concordant >= n_conc exactly when X >= x_min
    data.frame(quantity = quantity, predicted_sign = predicted_sign, n = n, n_concordant = n_conc,
               frac_concordant = if (n > 0) n_conc / n else NA_real_,
               frac_expected = if (n > 0) (a * b + (n - a) * (n - b)) / n^2 else NA_real_,
               p = if (n > 0) phyper(x_min - 1, b, n - b, a, lower.tail = FALSE) else NA_real_,
               p_binom50 = if (n > 0) binom.test(n_conc, n, p = 0.5, alternative = "greater")$p.value else NA_real_)
  }
  features <- c("TATA" = "tata_noise_delta", "poly(dA:dT)" = "polyat_noise_delta", "nucleosome occupancy (NuPoP)" = "occ_noise_delta")
  do.call(rbind, lapply(names(features), function(f) cbind(feature = f, one_feature(arch[[features[[f]]]]))))
}

## Splits the any-cis gene set used by promoter_direction_test() into
## n_bins equal-count bins by |delta| and reports the fraction concordant
## with the predicted sign of the cis estimate in each bin (.PROMOTER_PREDICTED_SIGN[[quantity]]). An effect confined to the most
## divergent promoters is diluted in the whole-set test but appears here as
## concordance rising from the smallest to the largest |delta| bin; no
## rise suggests there is no signal at any magnitude. Eligibility
## (cis_classes membership, both values defined, neither exactly 0) is
## rebuilt here so the function works on its own. est is the cis estimate of
## the tested quantity (disp_cis_est or bsize_cis_est).
##
## ci_lo/ci_hi are a normal-approximation 95% interval on each bin's
## proportion, adequate for the bin sizes this produces and meant only
## to show roughly how much a bin's estimate should be trusted, not as
## a formal per-bin test. trend_coef and trend_p (attached as
## attributes, since they describe the whole feature rather than any
## one bin) come from a logistic regression of concordance on
## log(|delta|), the formal version of "is the rate rising toward the
## extremes" that the binned table and its plot show informally.
concordance_by_magnitude <- function(delta, est, reg_class, quantity = c("disp", "bsize"), cis_classes = .CIS_CLASSES, n_bins = 10) {
  quantity <- match.arg(quantity)
  ok <- .concordance_eligible(delta, est, reg_class, cis_classes)

  d    <- abs(delta[ok])
  conc <- .concordant(delta[ok], est[ok], quantity)
  ## Equal-count bins from ranks: poly(dA:dT) length differences take few integer values, and ranking splits tied |delta| values across bin boundaries, so
  ## every bin holds n / n_bins genes. ties.method = "first" decides only on which side of a boundary a tie falls.
  bin <- ceiling(rank(d, ties.method = "first") / length(d) * n_bins)
  bin <- factor(pmin(bin, n_bins), levels = seq_len(n_bins))

  agg <- data.frame(
    bin          = seq_len(n_bins),
    n            = as.integer(tapply(conc, bin, length)),
    n_concordant = as.integer(tapply(conc, bin, sum)),
    mag_mean     = as.numeric(tapply(d, bin, mean)))
  agg$frac_concordant <- agg$n_concordant / agg$n
  se <- sqrt(agg$frac_concordant * (1 - agg$frac_concordant) / agg$n)
  agg$ci_lo <- pmax(0, agg$frac_concordant - 1.96 * se)
  agg$ci_hi <- pmin(1, agg$frac_concordant + 1.96 * se)

  attr(agg, "quantity") <- quantity
  if (sum(ok) < 2) { attr(agg, "trend_coef") <- attr(agg, "trend_p") <- NA_real_; return(agg) }    # no trend from fewer than two genes
  fit <- glm(conc ~ log(d), family = binomial)
  attr(agg, "trend_coef") <- unname(coef(fit)[2])
  attr(agg, "trend_p")    <- unname(summary(fit)$coefficients[2, 4])
  agg
}

## Bar plot of concordance_by_magnitude()'s output: one bar per bin,
## ordered smallest to largest |delta|, with the 95% interval as an
## error bar and a dashed reference line at the 50/50 null. Bars
## labeled with each bin's mean |delta| rather than a bin index, so the
## x-axis reads directly as a magnitude scale.
plot_concordance_by_magnitude <- function(cb, main = NULL) {
  bp <- barplot(cb$frac_concordant, ylim = c(0, 1), col = COLOR.GREY[["mid"]], names.arg = round(cb$mag_mean, 1), las = 2, ylab = "fraction concordant", xlab = "mean |delta| in bin", main = main)
  segments(bp, cb$ci_lo, bp, cb$ci_hi)
  abline(h = 0.5, lty = 2, col = COLOR.ACCENT)
}

## Lists genes worth inspecting by eye: a cis component of noise
## divergence together with a large shift in a promoter feature. Neither
## alone is informative: a promoter difference without a cis noise
## signature is unexplained by this section, and cis divergence without a
## promoter difference is not explained by anything measured here.
##
## Returns three tables (tata, polyat, occ). A gene needs a large shift in
## only one feature to qualify and may appear in several tables.
##
## Gating is on regulatory class. The Cis, Cis + trans and Opposing groups all
## require a significant cis sign test by construction
## (.CIS_CLASSES, classify_two_test(), Section 3.1), so each candidate has a tested cis
## effect rather than only a large total point estimate. The Trans and
## No difference groups and Ambiguous genes are excluded.
##
## "Large" is defined by rank, because a single-genome PWM score or
## tract-length difference has no null distribution: a gene qualifies when
## its |delta| is at or above the arch_frac quantile of |delta| over all
## genes (arch_frac = 0.90 keeps roughly the top 10%). Each feature's
## cutoff is computed on its own values, so the tables differ in size, and
## integer-valued polyat_noise_delta can keep more than 10% through ties.
##
## contrasts (BURST.CONTRASTS), pr (PR), arch (ARCH) and reg_class must share one gene order
## (true for BURST.CONTRASTS, PR and the REG.VEC entries by
## construction, and for ARCH after realignment to BURST.CONTRASTS$gene in
## Section 6.3). Each table is sorted by |<quantity>_cis_est|: cis compares
## the two alleles within the hybrid in one trans environment, the
## allele-specific quantity a promoter difference should track. Cis, trans
## and total estimates and p/q-values are all kept, so the reg_class call
## can be reconciled. concordant flags whether the gene's delta sign
## matches the predicted direction tested in promoter_direction_test() (the predicted sign of
## the quantity, .PROMOTER_PREDICTED_SIGN); a discordant
## gene can be a valid example but merits extra scrutiny. Raw values for
## both species (score or length, position, matched sequence) precede each
## feature's deltas, so an indel can be told apart from a substitution by
## reading the sequences in the table.
promoter_noise_candidates <- function(contrasts, pr, arch, reg_class, quantity = c("disp", "bsize"), cis_classes = .CIS_CLASSES, arch_frac = 0.90) {
  quantity <- match.arg(quantity)
  stopifnot(identical(as.character(pr$gene), as.character(contrasts$gene)), all(arch$gene == contrasts$gene, na.rm = TRUE), nrow(arch) == nrow(contrasts),
            length(reg_class) == nrow(contrasts))

  ## One table per promoter feature. delta names the shift that gates membership (at or above the arch_frac quantile of |delta| over all genes, computed on
  ## that feature's own values) and sets `concordant`; cols are the raw species values and deltas that precede it. occ_score_sc/_se are NuPoP's own
  ## occupancy scale (a 0-1 probability that a base is nucleosome-covered), kept beside occ_delta so a candidate can be checked against the occupancy
  ## track; concordant uses the noise-oriented shift <feature>_noise_delta, the sign convention of the whole section.
  feature_spec <- list(
    tata   = list(delta = "tata_noise_delta",
                  cols = c("tata_score_sc", "tata_score_se", "tata_pos_sc", "tata_pos_se",
                           "tata_motif_sc", "tata_motif_se", "tata_delta", "tata_pos_delta", "tata_noise_delta")),
    polyat = list(delta = "polyat_noise_delta",
                  cols = c("polyat_len_sc", "polyat_len_se", "polyat_pos_sc", "polyat_pos_se",
                           "polyat_tract_sc", "polyat_tract_se", "polyat_delta", "polyat_pos_delta", "polyat_noise_delta")),
    occ    = list(delta = "occ_noise_delta",
                  cols = c("occ_score_sc", "occ_score_se", "occ_delta", "occ_noise_delta")))
  prom_cols <- c("prom_len_sc", "prom_len_se", "prom_extended_sc", "prom_extended_se")
  missing_cols <- setdiff(c(unlist(lapply(feature_spec, `[[`, "cols"), use.names = FALSE), prom_cols), names(arch))
  if (length(missing_cols) > 0)
    stop(sprintf("ARCH lacks columns %s. Rerun Sections 6.1 to 6.3 to rebuild SCORE.SC, SCORE.SE and ARCH.", paste(missing_cols, collapse = ", ")))

  ## Columns shared by all three tables: gene, regulatory class and the cis, trans and total estimates, p-values and q-values (the q-values beside the raw
  ## p-values). Names carry the quantity prefix (disp_ or bsize_) so a table states which axis it was built from.
  ctx_cols <- c(paste0(quantity, "_", rep(c("cis", "trans", "total"), each = 2), c("_est", "_p")), paste0(quantity, "_", c("cis", "trans", "total"), "_q"))
  ctx_src  <- lapply(setNames(ctx_cols, ctx_cols), function(nm) if (grepl("_est$", nm)) contrasts[[nm]] else pr[[nm]])
  est_cis  <- ctx_src[[paste0(quantity, "_cis_est")]]
  cis_flag <- reg_class %in% cis_classes

  lapply(feature_spec, function(spec) {
    delta <- arch[[spec$delta]]
    cut   <- quantile(abs(delta), arch_frac, na.rm = TRUE)
    keep  <- cis_flag & !is.na(delta) & abs(delta) >= cut
    ctx <- data.frame(gene = contrasts$gene[keep], reg_class = reg_class[keep], lapply(ctx_src, `[`, keep), check.names = FALSE, stringsAsFactors = FALSE)
    arch_feature <- as.data.frame(arch[spec$cols], stringsAsFactors = FALSE)[keep, , drop = FALSE]
    arch_prom    <- as.data.frame(arch[prom_cols], stringsAsFactors = FALSE)[keep, , drop = FALSE]
    row.names(arch_feature) <- row.names(arch_prom) <- NULL
    out <- cbind(ctx, arch_feature, data.frame(concordant = .concordant(delta[keep], est_cis[keep], quantity)), arch_prom)
    out[order(-abs(est_cis[keep])), ]
  })
}

## ============================================================
## 25. SEURAT CLUSTERING, STABILITY AND MARKERS (Sections 7.1 to 7.4, cluster_stability.R)
## ============================================================

## to_seurat_counts: converts a count matrix to a Seurat-ready sparse matrix with dash-delimited feature names.
to_seurat_counts <- function(mat) {
  rownames(mat) <- gsub("_", "-", rownames(mat), fixed = TRUE)
  as(mat, "CsparseMatrix")
}

## prepare_dataset: normalization, variable features and PCA for one Seurat dataset. Counts are
## log-normalized; the number of variable features comes from the elbow of the ranked standardized-variance
## curve (hvg_elbow, plotted by plot_hvg_elbow); every gene in `genes` is scaled; PCA runs on the variable
## features. Returns the prepared object and the elbow result.
prepare_dataset <- function(obj, name, genes, figure_dir) {
  obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
  hvg <- hvg_elbow(obj)
  plot_hvg_elbow(hvg, name, figure_dir)
  obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = hvg$n_features, verbose = FALSE)
  obj <- ScaleData(obj, features = genes, verbose = FALSE)
  obj <- RunPCA(obj, features = VariableFeatures(object = obj), verbose = FALSE)
  list(obj = obj, hvg = hvg)
}

## hvg_elbow: data-driven nfeatures for FindVariableFeatures(). The ranked
## standardized-variance (vst) curve falls steeply over the few strongly
## variable genes and flattens into the bulk; the elbow is the last
## rank-to-rank drop larger than drop_frac of the curve's range, plus one,
## the same style as the PC elbow used for dimensionality selection. obj is
## refit with nfeatures = all genes so the search sees the complete ranking.
##
## The search covers genes with standardized variance >= floor (default 1,
## the fitted mean-variance trend itself); genes below the trend are
## under-dispersed and are not candidates for top variable genes, so the
## elbow is located within the above-trend part of the curve.
## Returns n_features (the chosen count), the full sorted curve (so
## plot_hvg_elbow() can show the cutoff on the whole ranking) and floor.
hvg_elbow <- function(obj, drop_frac = 0.001, floor = 1) {
  obj   <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = nrow(obj), verbose = FALSE)
  v_all <- sort(HVFInfo(obj, method = "vst")$variance.standardized, decreasing = TRUE)
  v     <- v_all[v_all >= floor]
  if (length(v) < 2) v <- v_all   # fallback if nothing clears the floor
  rng <- diff(range(v, na.rm = TRUE))
  d   <- v[-length(v)] - v[-1]
  hit <- which(d > drop_frac * rng)
  n   <- if (length(hit) == 0) length(v) else max(hit) + 1
  list(n_features = n, curve = v_all, floor = floor)
}

## Diagnostic plot for hvg_elbow()'s output: full standardized-variance
## curve (grey past the cutoff), chosen cutoff, and floor marked. label
## names the output file (extra/S_hvg_elbow_<label>.pdf) and plot title.
plot_hvg_elbow <- function(hvg, label, figure_dir) {
  pdf(file.path(figure_dir, sprintf("extra/S_hvg_elbow_%s.pdf", label)), width = 6, height = 5, useDingbats = FALSE)
  on.exit(dev.off(), add = TRUE)
  plot(hvg$curve, pch = 16, cex = 0.4, col = ifelse(seq_along(hvg$curve) <= hvg$n_features, "black", COLOR.GREY[["mid"]]),
       xlab = "gene rank (by standardized variance)", ylab = "standardized variance", main = sprintf("%s: HVG elbow at %d genes", label, hvg$n_features))
  abline(v = hvg$n_features, lty = 2, col = COLOR.ACCENT)
  abline(h = hvg$floor, lty = 3, col = COLOR.ACCENT)
  legend("topright", legend = c("chosen cutoff", sprintf("floor (%.1f)", hvg$floor)), lty = c(2, 3), col = c(COLOR.ACCENT, COLOR.ACCENT), bty = "n")
}

## elbow_pcs: number of PCs to retain, the elbow of each PC's share of the summed PC standard deviations (in percent): the last PC whose drop to
## the next exceeds 0.05 percentage points, plus one (one PC when no drop does). Returns the shares (pct), their cumulative sum (cumu) and the PC count (pcs).
elbow_pcs <- function(obj) {
  pct  <- 100 * obj[["pca"]]@stdev / sum(obj[["pca"]]@stdev)
  drop <- -diff(pct)                                   # fall from each PC to the next
  list(pct = pct, cumu = cumsum(pct), pcs = max(which(drop > 0.05), 0) + 1)
}

## cluster_cell_counts: the number of whole cells in each cluster. cell_id names the cell of every clustered column (DS.CELL.ID, Section 7.1), so the two
## allele views of a hybrid cell count once in a cluster that holds both and once in each of two clusters that hold one each; a cluster's count is then the
## number of independent cells behind it. For a dataset that holds each cell once it equals table(clusters). Returns a table named by cluster.
cluster_cell_counts <- function(clusters, cell_id) {
  stopifnot(length(clusters) == length(cell_id), !anyNA(clusters), !anyNA(cell_id))
  cl <- factor(clusters)
  table(cl[!duplicated(cbind(as.integer(cl), match(cell_id, unique(cell_id))))])
}

## cluster_dataset: resolution sweep for dataset d on its retained PCs (pcs[[d]]), the sweep plot, and a log
## line naming the chosen resolution (labels[[d]] is the dataset's readable name). cell_ids[[d]] names the
## cell of every column, so the size floor counts whole cells. Returns the sweep_cluster_resolution() result,
## whose obj carries the chosen clustering.
cluster_dataset <- function(d, ysc, pcs, labels, min_cells, figure_dir, cell_ids) {
  sweep <- sweep_cluster_resolution(ysc[[d]], dims = 1:pcs[[d]], min_cells = min_cells, cell_id = cell_ids[[d]])
  plot_resolution_sweep(sweep, d, figure_dir)
  cat(sprintf("%s: chosen resolution = %.2f, %d clusters, mean silhouette = %.3f\n",
              labels[[d]], sweep$chosen_res, sweep$chosen_n_clusters, sweep$chosen_sil))
  sweep
}

## sweep_cluster_resolution: chooses the Louvain resolution for one dataset.
## At each resolution in res_grid it clusters obj on the given PCs, skips
## any resolution that gives a single cluster or a cluster below min_cells
## whole cells (cluster_cell_counts() on cell_id, one id per column, so the
## two allele views of a hybrid cell count once; the size floor is applied
## before silhouette is consulted), and scores
## the rest by mean silhouette width (cluster::silhouette) on the same
## PCA-space distance used for clustering. It returns the COARSEST
## resolution whose silhouette is within tol of the maximum: silhouette
## curves are often flat near their top, and splitting a real cluster into
## arbitrary halves does not raise silhouette, so resolution increases only
## when it buys a real gain in separation.
## Returns chosen_res, chosen_sil, chosen_n_clusters, obj (the clustered
## Seurat object at that resolution, reusable without reclustering), grid
## (one row per resolution, for plotting) and min_cells.
sweep_cluster_resolution <- function(obj, dims, res_grid = seq(0.05, 1, by = 0.05), min_cells = 50, tol = 0.02, metric = "manhattan", cell_id = colnames(obj)) {
  stopifnot(length(cell_id) == ncol(obj), is.numeric(min_cells), length(min_cells) == 1)
  emb <- Embeddings(obj, "pca")[, dims, drop = FALSE]
  d   <- dist(emb, method = metric)
  obj <- FindNeighbors(obj, reduction = "pca", dims = dims, annoy.metric = metric, verbose = FALSE)

  grid <- lapply(res_grid, function(r) {
    o2    <- FindClusters(obj, resolution = r, verbose = FALSE)
    cl    <- Idents(o2)
    sizes <- cluster_cell_counts(cl, cell_id)
    # A single-cluster result passes the size floor but leaves silhouette
    # undefined (no second cluster to compare against), so it is excluded
    # together with results that break min_cells.
    if (length(sizes) < 2 || min(sizes) < min_cells) return(data.frame(res = r, ok = FALSE, sil = NA_real_, n_clusters = length(sizes), min_size = min(sizes)))
    sil <- mean(silhouette(as.integer(cl), d)[, 3])
    data.frame(res = r, ok = TRUE, sil = sil, n_clusters = length(sizes), min_size = min(sizes))
  })
  grid <- do.call(rbind, grid)

  ok_grid <- grid[grid$ok, ]
  if (nrow(ok_grid) == 0) stop("No resolution in res_grid keeps every cluster >= min_cells; widen res_grid or lower min_cells")
  best_sil  <- max(ok_grid$sil)
  near_max  <- ok_grid[ok_grid$sil >= best_sil - tol, ]
  chosen    <- near_max[which.min(near_max$res), ]

  obj <- FindClusters(obj, resolution = chosen$res, verbose = FALSE)
  list(chosen_res = chosen$res, chosen_sil = chosen$sil, chosen_n_clusters = chosen$n_clusters, obj = obj, grid = grid, min_cells = min_cells)
}

## Diagnostic plot for sweep_cluster_resolution()'s output: silhouette
## vs. resolution for every resolution that cleared the min-cluster-size
## guard, resolutions excluded by that guard marked separately along the
## bottom, and the chosen resolution marked. label names the output file
## (extra/S_resolution_sweep_<label>.pdf) and plot title; the size floor is the sweep's own (sweep$min_cells).
plot_resolution_sweep <- function(sweep, label, figure_dir) {
  g  <- sweep$grid
  ok <- g$ok
  pdf(file.path(figure_dir, sprintf("extra/S_resolution_sweep_%s.pdf", label)), width = 6, height = 5, useDingbats = FALSE)
  on.exit(dev.off(), add = TRUE)
  plot(g$res[ok], g$sil[ok], type = "b", pch = 16, xlab = "resolution", ylab = "mean silhouette width",
       main = sprintf("%s: resolution sweep", label), ylim = range(g$sil[ok], na.rm = TRUE))
  if (any(!ok)) points(g$res[!ok], rep(min(g$sil[ok], na.rm = TRUE), sum(!ok)), pch = 4, col = COLOR.GREY[["mid"]])
  abline(v = sweep$chosen_res, lty = 2, col = COLOR.ACCENT)
  legend("bottomright", legend = c("silhouette", sprintf("below %d cells/cluster", sweep$min_cells), "chosen"), pch = c(16, 4, NA), lty = c(NA, NA, 2), col = c("black", COLOR.GREY[["mid"]], COLOR.ACCENT), bty = "n")
}

## stability_task_rows: the candidate resolutions to bootstrap for dataset d: the chosen resolution plus the
## coarsest resolution on the plateau around the highest silhouette. Grid points are grouped into contiguous
## runs (in resolution order) of equal n_clusters, and the run holding the silhouette argmax is the plateau,
## so genuinely different partitions (e.g. 3 vs 5 clusters at nearly equal silhouette) stay on separate
## plateaus, which a silhouette tolerance cannot guarantee. ok is the grid restricted to resolutions that
## passed the size guard.
stability_task_rows <- function(d, sweeps) {
  ok <- sweeps[[d]]$grid[sweeps[[d]]$grid$ok, ]
  rl <- unique(c(sweeps[[d]]$chosen_res, local({
    ok  <- ok[order(ok$res), ]
    grp <- cumsum(c(1, diff(ok$n_clusters) != 0))
    target_grp <- grp[which.max(ok$sil)]
    min(ok$res[grp == target_grp])
  })))
  data.frame(dataset = d, res = rl,
             role = ifelse(rl == sweeps[[d]]$chosen_res, "chosen", "highest silhouette"),
             sil = ok$sil[match(rl, ok$res)], n_clusters = ok$n_clusters[match(rl, ok$res)],
             stringsAsFactors = FALSE)
}

## stability_dataset_inputs: the counts of dataset d as Seurat reads them (to_seurat_counts(): sparse, dash-delimited feature names), the columns of each
## cell (cell_cols, one entry per cell in order of first appearance in cell_ids[[d]], the order boot_resample_matrix() draws from: both allele views of a
## hybrid cell in HYBRID and MERGE, one column for every other cell) and the fit settings (nfeatures, dims_n, metric) the cluster job reuses for it.
stability_dataset_inputs <- function(d, counts, cell_ids, dims_n, metric, nfeatures, sweeps) {
  ids <- cell_ids[[d]]
  stopifnot(ncol(counts[[d]]) == ncol(sweeps[[d]]$obj), length(ids) == ncol(counts[[d]]), !anyNA(ids))
  list(counts = to_seurat_counts(counts[[d]]), cell_cols = unname(split(seq_along(ids), factor(ids, levels = unique(ids)))),
       nfeatures = nfeatures[[d]], dims_n = dims_n[[d]], metric = metric)
}

## boot_resample_matrix: draws every bootstrap resample of dataset d up front, one column per replicate,
## from a single seeded stream. The unit is the cell, not the column: the matrix holds indices into the
## cells of cell_ids[[d]] (in order of first appearance), n cells drawn with replacement per replicate, and
## the job takes every column of each drawn cell (stability_dataset_inputs()$cell_cols), so both allele
## views of a hybrid cell enter a replicate together, as often as the cell is drawn. A dataset whose
## columns are its cells (the parents, each single dataset) gets the same draws as a column resample.
## Fixing the draws before any Seurat call runs keeps each replicate an independent resample, because
## RunPCA() reseeds the global RNG (seed.use = 42) inside every replicate. The same matrix serves every
## candidate resolution of a dataset, so the resolution comparison is paired on identical draws.
boot_resample_matrix <- function(d, cell_ids, B, seed) {
  n <- length(unique(cell_ids[[d]]))
  with_local_seed(seed, matrix(replicate(B, sample.int(n, n, replace = TRUE)), nrow = n))
}

## diet_for_markers: strips a Seurat object to the counts and data layers FindMarkers needs, keeping the cluster job's input small.
diet_for_markers <- function(obj) DietSeurat(obj, layers = c("counts", "data"))

## bootstrap_ari_job: one bootstrap replicate (job j of the tasks x replicates table). It resamples the cells of the dataset (counts already in
## Seurat form, stability_dataset_inputs()) by the job's column of cell draws, each drawn cell bringing all of its columns (both allele views of a hybrid
## cell), reruns Normalize/HVG/Scale/PCA/Neighbors/Clusters at the original settings, and scores the adjusted Rand index against the reference
## clusters on the same resampled columns. A failed replicate returns NA and the job log names it.
bootstrap_ari_job <- function(j, inputs, jobs, tasks) {
  tk  <- tasks[jobs$k[j], ]
  d   <- inputs$data[[tk$dataset]]
  tryCatch({
    idx <- unlist(d$cell_cols[inputs$idx[[tk$dataset]][, jobs$b[j]]], use.names = FALSE)   # the columns of every drawn cell, in draw order
    boot_counts <- d$counts[, idx]
    colnames(boot_counts) <- make.unique(colnames(d$counts)[idx])                # a resampled column appears once per draw of its cell
    boot_obj <- CreateSeuratObject(counts = boot_counts)
    boot_obj <- NormalizeData(boot_obj, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
    boot_obj <- FindVariableFeatures(boot_obj, selection.method = "vst", nfeatures = d$nfeatures, verbose = FALSE)
    boot_obj <- ScaleData(boot_obj, features = rownames(boot_obj), verbose = FALSE)
    boot_obj <- RunPCA(boot_obj, features = VariableFeatures(boot_obj), verbose = FALSE)
    boot_obj <- FindNeighbors(boot_obj, reduction = "pca", dims = 1:d$dims_n, annoy.metric = d$metric, verbose = FALSE)
    boot_obj <- FindClusters(boot_obj, resolution = tk$res, verbose = FALSE)
    adjustedRandIndex(as.integer(inputs$ref[[tk$task]][idx]), as.integer(Idents(boot_obj)))
  }, error = function(e) { message(sprintf("%s replicate %d: %s", tk$task, jobs$b[j], conditionMessage(e))); NA_real_ })
}

## assemble_cluster_stability: summarizes one dataset's returned ARI vectors.
## table has one row per candidate resolution (sil, n_clusters, mean/min/max
## ARI, n_ok = completed replicates); final_res is the candidate with the
## highest mean ARI (ties go to the first row, the sweep's chosen
## resolution); final_obj is obj relabelled with the reference partition at
## final_res; ari keeps the raw vectors. The comparison report in analysis.R
## Section 7.3 and the downstream code read this list.
assemble_cluster_stability <- function(inputs, ari, dataset, obj) {
  rows <- inputs$tasks[inputs$tasks$dataset == dataset, ]
  a    <- ari[rows$task]
  table <- data.frame(res = rows$res, role = rows$role, sil = rows$sil, n_clusters = rows$n_clusters,
                      boot_mean_ari = vapply(a, mean, numeric(1), na.rm = TRUE),
                      boot_min_ari  = vapply(a, min,  numeric(1), na.rm = TRUE),
                      boot_max_ari  = vapply(a, max,  numeric(1), na.rm = TRUE),
                      n_ok = vapply(lapply(a, is.finite), sum, integer(1)), row.names = NULL)
  win <- which.max(table$boot_mean_ari)
  if (length(win) == 0)
    stop(sprintf("assemble_cluster_stability(): no completed bootstrap replicate for %s; check the cluster_stability.R log", dataset), call. = FALSE)
  labels <- inputs$ref[[rows$task[win]]]
  stopifnot(identical(names(labels), colnames(obj)))
  ## The reference partition at final_res becomes the object's identities and seurat_clusters, the state FindClusters() leaves behind.
  Idents(obj) <- labels
  obj$seurat_clusters <- labels
  list(table = table, final_res = rows$res[win], final_obj = obj, ari = a)
}

## UMAP with the shared cluster palette and on-plot labels as a second cue,
## so identity never depends on color alone. group.by = NULL uses Idents(obj).
umap_plot <- function(obj, title = NULL, group.by = NULL) {
  ids  <- if (is.null(group.by)) Idents(obj) else obj[[group.by, drop = TRUE]]
  lv   <- if (is.factor(ids)) levels(droplevels(ids)) else sort(unique(as.character(ids)))
  cols <- setNames(colorRampPalette(COLOR.CLUSTER)(length(lv)), lv)
  DimPlot(obj, reduction = "umap", group.by = group.by, cols = cols, label = TRUE, repel = TRUE) + ggtitle(title)
}

## umap_dataset: UMAP on the retained PCs of one clustered dataset, drawn with the shared cluster palette on
## the open device. Returns the object with its UMAP reduction.
umap_dataset <- function(obj, pcs, title) {
  obj <- suppressWarnings(RunUMAP(obj, dims = 1:pcs, verbose = FALSE))
  print(umap_plot(obj, title, group.by = "seurat_clusters"))
  obj
}

## metric_clusters: clusters of a Seurat object at one resolution using the annoy distance metric m on the
## first PCs (dims).
metric_clusters <- function(m, obj, dims, resolution) {
  o2 <- FindNeighbors(obj, reduction = "pca", dims = dims, annoy.metric = m, verbose = FALSE)
  o2 <- FindClusters(o2, resolution = resolution, verbose = FALSE)
  Idents(o2)
}

## dataset_marker_enrichment: for each cluster of dataset d at its final resolution, marker genes against the rest of the SAME dataset's
## cells (FindMarkers with ident.2 left at its default) and GO/KEGG over-representation of the up and down markers (run_enrichment).
## The object carries its own final, validated clustering in Idents, so the question answered is whether the clustering validated for
## THIS dataset corresponds to distinguishable biology; no GSEA is computed. A dataset with fewer than two clusters gives NULL (with a
## message); otherwise the entry is a list of markers/up/down/up_enrich/down_enrich/background/cluster_ids, one element per cluster.
dataset_marker_enrichment <- function(d, ari, inputs, marker_objs, labels, kegg_data, cores) {
  obj <- assemble_cluster_stability(inputs, ari, d, marker_objs[[d]])$final_obj
  cat(sprintf("marker enrichment: %s, %d clusters\n", labels[[d]], length(levels(Idents(obj))))); flush.console()
  cluster_ids <- sort(unique(as.character(Idents(obj))))
  if (length(cluster_ids) < 2) {
    cat(sprintf("%s: only one cluster found; skipping the per-cluster marker/enrichment comparison.\n", labels[[d]]))
    return(NULL)
  }

  markers_list <- mclapply(cluster_ids, function(cc) {
    m <- suppressWarnings(FindMarkers(obj, ident.1 = cc))
    m[order(m$avg_log2FC, decreasing = TRUE), ]
  }, mc.cores = cores, mc.preschedule = FALSE)
  names(markers_list) <- cluster_ids

  ## Strong markers (fold change above 1.25x and adjusted p below 1e-20) split by direction.
  up_list <- down_list <- markers_list
  for (cc in cluster_ids) {
    m <- markers_list[[cc]]
    strong <- abs(m$avg_log2FC) > log2(1.25) & m$p_val_adj < 1e-20
    up_list[[cc]]   <- m[strong & m$avg_log2FC > 0, ]
    down_list[[cc]] <- m[strong & m$avg_log2FC < 0, ]
  }

  ## Named fold-change vectors for the background and the up and down sets. avg_log2FC is selected by name:
  ## FindMarkers column order differs across Seurat versions.
  fc <- list(background = markers_list, up = up_list, down = down_list)
  for (kind in names(fc))
    for (cc in cluster_ids) fc[[kind]][[cc]] <- setNames(fc[[kind]][[cc]][["avg_log2FC"]], row.names(fc[[kind]][[cc]]))

  enrich <- setNames(mclapply(cluster_ids, function(cc) list(
    up   = run_enrichment(names(fc$up[[cc]]),   names(fc$background[[cc]]), kegg_data = kegg_data),
    down = run_enrichment(names(fc$down[[cc]]), names(fc$background[[cc]]), kegg_data = kegg_data)), mc.cores = cores, mc.preschedule = FALSE), cluster_ids)
  up_enrich   <- lapply(enrich, `[[`, "up")
  down_enrich <- lapply(enrich, `[[`, "down")

  list(markers = markers_list, up = up_list, down = down_list,
       up_enrich = up_enrich, down_enrich = down_enrich,
       background = fc$background, cluster_ids = cluster_ids)
}

## consistent_pair_row: keeps Sc-hybrid cluster sc as a pair only when its best Se-hybrid partner picks it
## back. sc: cluster id (character); sc_best_se and se_best_sc: best-partner lookups from the hybrid crosstab.
consistent_pair_row <- function(sc, sc_best_se, se_best_sc) {
  sc_id <- as.integer(sc); se_id <- sc_best_se[[sc]]
  if (!is.na(se_id) && identical(se_best_sc[[as.character(se_id)]], sc_id))
    data.frame(sc = sc_id, se = se_id) else NULL
}

## plot_cluster_marker_enrichment: writes the up/down marker enrichment of every cluster (from cluster_stability.R's dataset_marker_enrichment()) to one
## pdf, one barplot page per ontology (BP, MF, CC, KEGG) and direction, each titled "<label> cluster <id> vs rest" so pages are identifiable out of context.
plot_cluster_marker_enrichment <- function(res, label, pdf_path, width = 7, height = 5) {
  if (is.null(res)) return(invisible(NULL))
  pdf(pdf_path, width = width, height = height, useDingbats = FALSE)
  on.exit(dev.off(), add = TRUE)
  ## safe_plot: one page of the 10 top terms of an enrichment, built and printed inside tryCatch because enrichplot's barplot() can fail at print time on a
  ## result with very few rows; a failed page is reported and skipped, and an empty result draws nothing.
  safe_plot <- function(e, title) {
    if (is.null(e) || is.null(e@result) || nrow(e@result) == 0) return(invisible(NULL))
    tryCatch(print(barplot(e, showCategory = 10) + ggtitle(title)),
             error = function(err) cat(sprintf("  (%s: enrichment barplot failed to render - %s; skipped)\n", title, conditionMessage(err))))
    invisible(NULL)
  }
  for (cc in res$cluster_ids) {
    prefix <- sprintf("%s cluster %s vs rest (up = higher in %s) - ", label, cc, cc)
    for (ont in c("BP", "MF", "CC", "KEGG")) {
      safe_plot(res$up_enrich[[cc]][[ont]],   paste0(prefix, ont, ", up"))
      safe_plot(res$down_enrich[[cc]][[ont]], paste0(prefix, ont, ", down"))
    }
  }
}

## ============================================================
## 26. WITHIN- AND BETWEEN-CLUSTER NOISE (Section 7.5)
## ============================================================

## within_between_decomp: within- and between-cluster variance per gene from a Seurat cluster partition, on the scale of count / exposure divided by its
## mean over cells (a squared-CV scale), with Poisson shot noise removed; the analogue for cell states of the allele-pair decomposition of
## ploidy_components(). BETWEEN-cluster variance (the variance of the cluster means) is the cell-state-driven, extrinsic-like part; WITHIN-cluster variance
## after shot noise is the intrinsic-like residual among cells of one cluster.
## mat: genes x cells counts; expo: per-cell exposure (same column order); clusters: per-cell cluster label (same order, no NA). Clusters with fewer than
## min_cells cells (at least 2, the least a variance needs) are left out with a message, and the weights and gene means are computed over the other cells.
## The within-cluster variance uses the divisor n_c - 1 and subtracts each cell's shot noise. The between-cluster component is the weighted variance of the
## cluster means about the grand mean. Each mean carries sampling noise s_c^2 / n_c, of which the share (1 - w_c) does not cancel against the grand mean,
## and that share is subtracted, so small clusters do not inflate the between-cluster variance. Both corrections make the pair unbiased on average rather
## than an exact partition of the total variance: var_within can come out slightly negative for a gene whose within-cluster biological variance is near
## zero, and is returned as is and floored at zero only in the ratio; var_between can likewise fall to or below zero, and the ratio is then NA.
## Returns a list: table (one row per gene: var_within, var_between, ratio_within_between) and cluster_n (one row per cluster: cell count and whether the
## cluster entered the decomposition).
within_between_decomp <- function(mat, expo, clusters, min_cells = 2) {
  stopifnot(ncol(mat) == length(expo), ncol(mat) == length(clusters), !anyNA(clusters),
            is.numeric(min_cells), length(min_cells) == 1, min_cells >= 2)
  cl        <- as.character(clusters)
  n_all     <- table(cl)
  small     <- names(n_all)[n_all < min_cells]
  if (length(small) > 0) {
    message(sprintf("within_between_decomp(): leaving out %d cluster(s) with fewer than %d cells (%s)", length(small), min_cells, paste(small, collapse = ", ")))
    use  <- !(cl %in% small)
    mat  <- mat[, use, drop = FALSE]; expo <- expo[use]; cl <- cl[use]
  }
  cl_levels <- sort(unique(cl))
  N         <- ncol(mat)

  a  <- sweep(mat, 2, expo, "/")
  ma <- rowMeans(a)
  ok_gene <- is.finite(ma) & ma > 0
  ap <- a / pmax(ma, 1e-10)
  shot_cell <- sweep(mat, 2, expo^2, "/") / pmax(ma^2, 1e-10)

  var_within  <- numeric(nrow(mat))
  var_between <- numeric(nrow(mat))
  for (cc in cl_levels) {
    idx   <- which(cl == cc)
    n     <- length(idx)
    w     <- n / N
    cmean <- rowMeans(ap[, idx, drop = FALSE])
    cvar  <- rowSums((ap[, idx, drop = FALSE] - cmean)^2) / (n - 1)
    cshot <- rowMeans(shot_cell[, idx, drop = FALSE])
    var_within  <- var_within + w * (cvar - cshot)
    var_between <- var_between + w * ((cmean - 1)^2 - (1 - w) * cvar / n)
  }
  ratio <- pmax(var_within, 0) / var_between
  ratio[!ok_gene | !is.finite(ratio) | var_between <= 0] <- NA_real_

  list(
    table = data.frame(gene = rownames(mat), var_within = var_within, var_between = var_between,
                        ratio_within_between = ratio, row.names = NULL),
    cluster_n = data.frame(cluster = names(n_all), n_cells = as.integer(n_all), used = !(names(n_all) %in% small), row.names = NULL)
  )
}

## cluster_phi_table: every gene's dispersion in one group fitted twice on the same cells with the pipeline's estimator, with one mean for all cells (phi) and
## with one mean per cell cluster and a shared dispersion (phi_clust, fit_dispersion(cluster = )), so the two differ only by the clusters' mean differences.
## With an expression factor that is a cluster level c_k times a within-cluster factor of variance phi_clust, phi = (1 + Var c)(1 + phi_clust) - 1, and
## share = 1 - phi_clust / phi is the part of phi the cluster means carry. mat is genes x cells, expo the cells' offsets (a hybrid allele's own genome library
## over D) and cluster one label per cell. share is NA when phi is not positive or
## phi_clust failed, 1 when phi_clust is 0, and below 0 when the cluster means explain less than the K - 1 extra mean parameters cost the adjusted likelihood.
## Returns one row per gene: gene, phi, phi_clust, n_clusters (clusters with counts) and share.
cluster_phi_table <- function(mat, expo, cluster) {
  stopifnot(ncol(mat) == length(expo), is.numeric(expo), all(is.finite(expo) & expo > 0), length(cluster) == ncol(mat), !anyNA(cluster))
  f <- vapply(seq_len(nrow(mat)), function(i) {
    y <- as.numeric(mat[i, ])
    b <- fit_dispersion(y, expo, "NB", cluster = cluster)
    c(phi = fit_dispersion(y, expo, "NB")[["disp"]], phi_clust = b[["disp"]], n_clusters = b[["n_clusters"]])
  }, numeric(3))
  ok <- is.finite(f["phi", ]) & f["phi", ] > 0 & is.finite(f["phi_clust", ])
  data.frame(gene = rownames(mat), phi = f["phi", ], phi_clust = f["phi_clust", ], n_clusters = f["n_clusters", ],
             share = ifelse(ok, 1 - f["phi_clust", ] / f["phi", ], NA_real_), row.names = NULL)
}

## Genome-wide distribution of within_between_decomp()'s ratio for one
## dataset. Values above 1 (log10 > 0) mean within-cluster variance
## exceeds between-cluster variance for that gene, i.e. residual noise
## among cells sharing a cluster outweighs the variance attributable to
## cluster identity. A large fraction of genes above 1 means the clustering
## captures a modest share of total variance (graded rather than sharply
## separated cell states). The fraction above 1 is taken over every gene with
## a finite ratio. Genes whose within-cluster variance is zero after the shot-noise
## subtraction (ratio 0, the most between-dominated end) cannot be placed on a log
## axis, so they are counted in the title and left out of the histogram.
## Returns n (genes with a finite ratio), n_zero and the fraction above 1 invisibly for logging.
plot_within_between_hist <- function(wb, main = NULL, brk = 40) {
  r <- wb$table$ratio_within_between
  r <- r[is.finite(r)]
  n_zero <- sum(r == 0)
  frac_above_1 <- mean(r > 1)
  lx <- log10(r[r > 0])
  h <- hist(lx, breaks = brk, plot = FALSE)
  if (is.null(main)) main <- sprintf("n = %d genes (%d with within = 0 not shown), %.0f%% with within > between", length(r), n_zero, 100 * frac_above_1)
  plot(h, col = COLOR.GREY[["light"]], border = "white", xlab = "log10(within / between)", ylab = "# of genes", main = main)
  abline(v = 0, lty = 2, col = COLOR.ACCENT)
  invisible(list(n = length(r), n_zero = n_zero, frac_above_1 = frac_above_1))
}

## Scatter of within_between_decomp()'s ratio (log10) against one burst
## kinetics quantity, for one dataset. quantity is a named vector (names
## = gene, already on the desired plotting scale, e.g. log2(mean)) so the
## same function covers mean, dispersion, and burst size without
## three near-duplicate copies. The comparison is by rank (Spearman),
## since the ratio can span orders of magnitude without a linear
## relationship to the burst quantity; the dashed line is a least-squares
## guide on the plotted scale. rho uses every gene with a finite ratio, zeros
## included (ranks need no log); genes with ratio 0 cannot be placed on the log
## axis and are left out of the points and the guide line, and counted in the title.
## Returns n (genes in rho), n_zero and rho invisibly.
plot_within_between_vs_quantity <- function(wb, quantity, xlab, main = NULL) {
  idx <- match(wb$table$gene, names(quantity))
  ok  <- is.finite(wb$table$ratio_within_between) & !is.na(idx) & is.finite(quantity[idx])
  r   <- wb$table$ratio_within_between[ok]; x <- quantity[idx[ok]]
  rho <- suppressWarnings(cor(x, r, method = "spearman"))
  pos <- r > 0
  n_zero <- sum(!pos)
  if (is.null(main)) main <- sprintf("n = %d (%d with within = 0 not shown), Spearman rho = %.3f", length(r), n_zero, rho)
  y <- log10(r[pos])
  plot(x[pos], y, pch = 16, cex = 0.4, col = adjustcolor(COLOR.GREY[["dark"]], 0.38), xlab = xlab, ylab = "log10(within / between)", main = main)
  abline(lm(y ~ x[pos]), col = COLOR.ACCENT, lty = 2)
  invisible(list(n = length(r), n_zero = n_zero, rho = rho))
}

## report_within_between_by_class: plot_within_between_by_class() for two datasets side by side
## (e.g. Sc and Se parent) against one classification axis, in one call:
## aligns the class vector (indexed like BURST.CONTRASTS$gene, e.g.
## REG.VEC$disp or DOM.VEC$bsize; Ambiguous and unclassified genes fall out
## because class_levels holds neither) to each dataset's own gene table via match(),
## writes both panels to one pdf, and prints the omnibus test and Tukey
## pairwise comparisons (when significant) for both datasets. Returns
## both class_anova() results invisibly, named by lab_a/lab_b.
report_within_between_by_class <- function(wb_a, wb_b, class, gene_ref, class_levels, colors,
                                            lab_a, lab_b, axis_label, pdf_path, width = 11, height = 5.5) {
  ## Boxplot of within_between_decomp()'s ratio (log10), split by a
  ## regulatory or dominance class, for one dataset, with class_anova()'s
  ## omnibus test run internally and returned invisibly (F, df, p, eta^2,
  ## and Tukey pairwise comparisons if the omnibus test clears sig). class
  ## is aligned to wb$table$gene (match() against BURST.CONTRASTS$gene);
  ## class_levels fixes the level order (e.g. REG.CLASS or DOM.CLASS), so
  ## Ambiguous and unclassified genes fall out as NA, and
  ## colors should be the matching per-level color vector (e.g.
  ## COLOR.LIST.1 or COLOR.LIST.2). main is left to the caller (e.g. a
  ## species label); the test statistics are returned for separate
  ## reporting rather than crowding the plot title.
  plot_within_between_by_class <- function(wb, class, class_levels, colors, main = NULL) {
    x  <- log10(wb$table$ratio_within_between)
    ok <- is.finite(x) & !is.na(class)
    ## genes with ratio 0 have no log value; they are counted on the console, not dropped silently
    n_zero <- sum(wb$table$ratio_within_between == 0 & !is.na(factor(class, levels = class_levels)), na.rm = TRUE)
    if (n_zero > 0) message(sprintf("within/between by class: %d gene(s) with within = 0 left out of the log10 comparison", n_zero))
    x  <- x[ok]; cl <- factor(class[ok], levels = class_levels)
    res <- class_anova(x, cl)
    boxplot(x ~ cl, col = colors, las = 2, ylab = "log10(within / between)", main = main, border = COLOR.GREY[["dark"]])
    invisible(res)
  }

  cls_a <- class[match(wb_a$table$gene, gene_ref)]
  cls_b <- class[match(wb_b$table$gene, gene_ref)]

  pdf(pdf_path, width = width, height = height, useDingbats = FALSE)
  on.exit(dev.off(), add = TRUE)
  par(mfrow = c(1, 2), mar = c(7, 4.5, 3, 1))
  res_a <- plot_within_between_by_class(wb_a, cls_a, class_levels, colors, main = lab_a)
  res_b <- plot_within_between_by_class(wb_b, cls_b, class_levels, colors, main = lab_b)

  res <- setNames(list(res_a, res_b), c(lab_a, lab_b))
  for (lab in names(res)) {
    r <- res[[lab]]
    cat(sprintf("%s: within/between by %s, F(%d,%d) = %.2f, p = %.3g, eta^2 = %.3f\n", lab, axis_label, r$df1, r$df2, r$f, r$p, r$eta_sq))
    if (!is.null(r$tukey)) { cat(sprintf("%s: Tukey pairwise (%s)\n", lab, axis_label)); print(r$tukey) }
  }
  invisible(res)
}

## ============================================================
## 27. CELL-STATE SCORES, COVARIATE DIAGNOSTIC AND COMPOSITION BOUND (Sections 7.6 to 7.8)
## ============================================================

## go_gene_set: all genes annotated to a GO biological-process term, including descendant
## terms (GOALL), from org.Sc.sgd.db, the annotation source used for every enrichment test in
## this pipeline. Gene sets drawn from the annotation are independent of any cluster's own
## markers, like the ordered cell-cycle marker lists (CELL.CYCLE.CANDIDATES).
go_gene_set <- function(go_id, orgdb = org.Sc.sgd.db) {
  unique(AnnotationDbi::select(orgdb, keys = go_id, keytype = "GOALL", columns = "ORF")$ORF)
}

## CELL.CYCLE.CANDIDATES: ordered marker candidates (gene symbols) of the four cell-cycle waves (Spellman et al. 1998): G1S, the SBF/MBF wave of the
## CLN2 cluster; S, the histone genes; G2M, the CLB2 cluster, which includes SWI5 and ACE2, transcribed in G2/M; MG1, the SIC1 cluster with the
## daughter-specific targets of Ace2. marker_orfs() keeps the first CELL.CYCLE.N of each whose ORF is in the data, so a gene without a one-to-one
## ortholog passes to the next candidate. analysis/checks/state_groups.R reads the same lists.
CELL.CYCLE.CANDIDATES <- list(
  G1S = c("CLN1", "CLN2", "PCL1", "CLB5", "CLB6", "RNR1", "CDC21", "POL30", "RAD27", "RFA1", "CDC45", "POL1", "POL12", "MRC1"),
  S   = c("HTA1", "HTA2", "HTB1", "HTB2", "HHT1", "HHT2", "HHF1", "HHF2", "HHO1"),
  G2M = c("CLB1", "CLB2", "CDC5", "CDC20", "SWI5", "ACE2", "BUD4", "CHS2", "MOB1", "KIP2"),
  MG1 = c("SIC1", "PCL9", "ASH1", "CDC6", "EGT2", "CTS1", "DSE1", "DSE2", "SCW11", "AMN1"))
CELL.CYCLE.N <- 10

## marker_orfs: the first n symbols of an ordered candidate list whose ORF (org.Sc.sgd.db, GENENAME to ORF) is among present (the genes of the data).
marker_orfs <- function(symbols, present, n = CELL.CYCLE.N, orgdb = org.Sc.sgd.db) {
  stopifnot(is.character(symbols), length(symbols) >= 1, is.character(present), is.numeric(n), length(n) == 1, n >= 1)
  orf <- suppressMessages(AnnotationDbi::mapIds(orgdb, keys = symbols, keytype = "GENENAME", column = "ORF", multiVals = "first"))
  head(unique(orf[!is.na(orf) & orf %in% present]), n)
}

## module_z: depth-aware z of one module's summed counts per cell, within one group (Section 7.6 and analysis/checks/state_groups.R). The score is L = log2((T + pseudo) / s), with T the module sum
## and s the cell's depth factor. Counting noise gives L a variance of about v = 1 / ((E + pseudo) ln(2)^2), where E = 2^m s is the count expected
## at the group median m of L, so a shallow cell's score is noisier. The biological variance tau2 is the extra variance that brings the standardized
## residuals (L - m) / sqrt(tau2 + v) to a median absolute value of qnorm(0.75), that of a unit normal; it is 0 when counting noise alone reaches it.
## The median keeps a rare tail of cells from widening the scale it is measured against. z = (L - center) / sqrt(tau2 + v), the center being the
## group median, or a pooled center when one is given. Returns z, tau2, the center and the median counting SD of a cell's score.
module_z <- function(total, depth_factor, pseudo = 0.5, center = NULL) {
  stopifnot(is.numeric(total), is.numeric(depth_factor), length(total) == length(depth_factor), length(total) > 2, all(is.finite(total)), all(total >= 0),
            all(is.finite(depth_factor)), all(depth_factor > 0), is.numeric(pseudo), length(pseudo) == 1, pseudo > 0,
            is.null(center) || (is.numeric(center) && length(center) == 1 && is.finite(center)))
  L <- log2((total + pseudo) / depth_factor)
  m <- median(L)
  v <- 1 / ((2^m * depth_factor + pseudo) * log(2)^2)
  excess <- function(t2) median(abs(L - m) / sqrt(t2 + v)) - qnorm(0.75)   # decreasing in t2
  tau2 <- 0
  if (excess(0) > 0) {
    hi <- max(mad(L)^2, median(v), 1e-8)
    while (excess(hi) > 0) hi <- 2 * hi
    tau2 <- uniroot(excess, c(0, hi), tol = 1e-10)$root
  }
  list(z = (L - if (is.null(center)) m else center) / sqrt(tau2 + v), tau2 = tau2, center = if (is.null(center)) m else center, count_sd = median(sqrt(v)))
}

## module_z_matrix: module_z() for each named gene set of sets on one group's counts (genes x cells, both alleles summed for a hybrid cell, so the state
## is the cell's), as a cells x modules matrix of z-scores. depth_factor is each cell's library over the reference depth; a set's genes absent from mat
## are dropped, and a set with fewer than min_genes genes left stops the call.
module_z_matrix <- function(mat, depth_factor, sets, pseudo = 0.5, min_genes = 3) {
  stopifnot(is.list(sets), !is.null(names(sets)), ncol(mat) == length(depth_factor))
  sets <- lapply(sets, intersect, rownames(mat))
  if (any(lengths(sets) < min_genes)) stop(sprintf("module_z_matrix(): fewer than %d genes in the data for %s", min_genes, paste(names(sets)[lengths(sets) < min_genes], collapse = ", ")))
  z <- vapply(sets, function(m) module_z(colSums(mat[m, , drop = FALSE]), depth_factor, pseudo)$z, numeric(ncol(mat)))
  rownames(z) <- colnames(mat)
  z
}

## add_state_scores: adds the module z-scores of one dataset (module_z_matrix(), cells x modules) to its Seurat object as <module>.z, with Phase, the
## cell-cycle wave whose z is highest (every cell is at some phase). Draws a violin plot of every z by cluster and the phase composition of each cluster,
## and prints the phase composition and the mean z of every module by cluster, so the clusters can be named by state. Returns obj.
add_state_scores <- function(obj, z, label, pdf_path, cycle_levels = names(CELL.CYCLE.CANDIDATES), width = 9, height = 8) {
  stopifnot(is.matrix(z), all(cycle_levels %in% colnames(z)), all(Cells(obj) %in% rownames(z)))
  z <- z[Cells(obj), , drop = FALSE]
  for (m in colnames(z)) obj[[paste0(m, ".z")]] <- z[, m]
  obj$Phase <- factor(cycle_levels[max.col(z[, cycle_levels, drop = FALSE], ties.method = "first")], levels = cycle_levels)

  pdf(pdf_path, width = width, height = height, useDingbats = FALSE)
  on.exit(dev.off(), add = TRUE)
  print(suppressWarnings(VlnPlot(obj, features = paste0(colnames(z), ".z"), ncol = 2, pt.size = 0, cols = colorRampPalette(COLOR.CLUSTER)(nlevels(Idents(obj))))))
  phase_by_cluster <- prop.table(table(Idents(obj), obj$Phase), margin = 1)
  barplot(t(phase_by_cluster), col = COLOR.PHASE[colnames(phase_by_cluster)], legend.text = TRUE, args.legend = list(x = "topright", bty = "n"),
          las = 2, ylab = "fraction of cells", main = sprintf("%s: cell-cycle phase composition by cluster", label))
  cat(sprintf("%s: cell-cycle phase composition by cluster\n", label)); print(round(phase_by_cluster, 3))
  cat(sprintf("%s: mean module z by cluster\n", label)); print(round(apply(z, 2, tapply, Idents(obj), mean), 3))
  obj
}

## state_cluster_table: one row per cluster of a dataset's final clustering (Idents) with its cell count, the share of its cells in each cell-cycle
## phase, the share whose program z (Program.z) exceeds thr, and the mean z of every module, so each cluster can be named by the states it holds.
## obj must carry add_state_scores()'s columns.
state_cluster_table <- function(obj, dataset, thr = 2.5, cycle_levels = names(CELL.CYCLE.CANDIDATES)) {
  stopifnot(is.numeric(thr), length(thr) == 1, "Program.z" %in% colnames(obj[[]]), "Phase" %in% colnames(obj[[]]))
  cl <- Idents(obj); md <- obj[[]]
  zc <- grep("\\.z$", colnames(md), value = TRUE)
  ph <- prop.table(table(cl, factor(md$Phase, levels = cycle_levels)), margin = 1)
  out <- data.frame(dataset = dataset, cluster = levels(cl), cells = as.vector(table(cl)), row.names = NULL)
  for (p in cycle_levels) out[[paste0("phase_", p)]] <- as.vector(ph[, p])
  out$program_high <- as.vector(tapply(md$Program.z > thr, cl, mean))
  for (z in zc) out[[paste0("mean_", z)]] <- as.vector(tapply(md[[z]], cl, mean))
  out
}

## cell_cycle_continuum(obj): one continuous cell-cycle position per cell.
## The G1/S and G2/M phase z-scores (add_state_scores()) trace a roughly circular
## path through the cycle, so their first principal component is the closest
## one-dimensional summary. A rank correlation against this axis is
## unchanged by per-object recentering or rescaling. Returns a named numeric
## vector, one value per cell
cell_cycle_continuum <- function(obj) {
  missing <- setdiff(c("G1S.z", "G2M.z"), colnames(obj[[]]))
  if (length(missing) > 0)
    stop(sprintf("cell_cycle_continuum(): %s not found; run add_state_scores() on this object first and reassign its result", paste(missing, collapse = ", ")))
  sc  <- obj[[c("G1S.z", "G2M.z")]]
  pc1 <- prcomp(sc, scale. = TRUE)$x[, 1]
  setNames(pc1, rownames(sc))
}

## cell_cycle_continuum_shared(obj1, obj2): cell-cycle axis for comparing two
## objects (used by species_composition_report(), Section 7.8). prcomp() centers its
## scores to mean zero, so each object's separately fitted axis has mean zero
## by construction. One PCA on the pooled G1S.z/G2M.z of both objects,
## with each object's cells projected onto the shared PC1, puts both on one
## scale so a difference in cell-cycle composition shows up as a difference
## in means. Use cell_cycle_continuum() for the covariate-noise diagnostic
## (Section 7.7). Returns list(x1, x2), named by cell
cell_cycle_continuum_shared <- function(obj1, obj2) {
  sc1    <- obj1[[c("G1S.z", "G2M.z")]]
  sc2    <- obj2[[c("G1S.z", "G2M.z")]]
  scores <- prcomp(rbind(sc1, sc2), scale. = TRUE)$x[, 1]
  list(x1 = setNames(scores[seq_len(nrow(sc1))], rownames(sc1)),
       x2 = setNames(scores[(nrow(sc1) + 1):length(scores)], rownames(sc2)))
}

## metabolic_state_cluster(obj): discrete metabolic state per cell from the
## continuous module z-scores of add_state_scores() (e.g.
## Glycolysis.z/OXPHOS.z/RiBi.z/Program.z). A cell can sit high on several pathways at
## once, so k-means on all scores jointly captures states defined by a
## combination that per-pathway thresholds would miss. k-means is fit once for every k in
## k_range (nstart = 10 random starts each) and the fit with the highest mean silhouette
## width is returned as it was scored (ties go to the smaller k), so the labels are the
## clustering the silhouette judged. The starts come from their own seeded stream (seed),
## and the caller's random number state is restored on exit, so the states are the same on
## every run and the function does not move any other draw.
## Returns a factor of state labels, one per cell
metabolic_state_cluster <- function(obj, score_names = c("Glycolysis.z", "OXPHOS.z", "RiBi.z", "Program.z"), k_range = 2:4, seed = 1) {
  missing <- setdiff(score_names, colnames(obj[[]]))
  if (length(missing) > 0)
    stop(sprintf("metabolic_state_cluster(): %s not found; run add_state_scores() on this object first and reassign its result", paste(missing, collapse = ", ")))
  scores <- scale(as.matrix(obj[[score_names]]))
  stopifnot(is.numeric(seed), length(seed) == 1, is.finite(seed),
            is.numeric(k_range), length(k_range) >= 1, all(k_range >= 2), all(k_range < nrow(scores)))
  d    <- dist(scores)
  fits <- with_local_seed(seed, lapply(k_range, function(k) kmeans(scores, centers = k, nstart = 10)))
  sil  <- vapply(fits, function(fit) mean(silhouette(fit$cluster, d)[, 3]), numeric(1))
  km   <- fits[[which.max(sil)]]
  setNames(factor(km$cluster), rownames(scores))
}

## covariate_noise_diagnostic(): tests whether per-cell NB Pearson residuals
## (nb_residuals(), from the exposure-offset fit) depend on cell-cycle
## position or metabolic state. The squared correlation of a gene's residual
## with a covariate is the share of its residual variance that covariate
## explains, so a small effect size means unmodelled cell state contributes
## little to the measured noise. Cell-cycle axis: per-gene Spearman rho and
## BH q. Metabolic state: per-gene Kruskal-Wallis BH q and eta-squared
## (fraction of residual variance explained by state). program, when given, is
## each cell's derepression and stress program z (the covariate of Section 2.5),
## with a per-gene Spearman rho and BH q. The fit is not
## refitted with these covariates. Prints the fraction of genes at q < 0.05
## and the median effect size, and returns one row per gene
covariate_noise_diagnostic <- function(mat, expo, fit, cc_axis, metab_state, label, program = NULL) {
  cells <- Reduce(intersect, list(colnames(mat), names(cc_axis), names(metab_state), if (is.null(program)) colnames(mat) else names(program)))
  R   <- nb_residuals(mat[, cells], expo[cells], fit)
  cc  <- cc_axis[cells]
  met <- droplevels(metab_state[cells])
  pr  <- if (is.null(program)) NULL else program[cells]

  ## spear: every gene's Spearman rho with covariate z and its p-value, from one cor.test() per gene
  spear <- function(z) t(apply(R, 1, function(r) { st <- suppressWarnings(cor.test(r, z, method = "spearman")); c(rho = unname(st$estimate), p = st$p.value) }))
  ## Spearman correlation with the cell-cycle axis, and eta^2 (share of residual variance explained by metabolic state) with its Kruskal-Wallis p-value.
  cs <- spear(cc); cc_rho <- cs[, "rho"]; cc_p <- cs[, "p"]
  met_eta <- met_p <- setNames(rep(NA_real_, nrow(R)), rownames(R))
  for (i in seq_len(nrow(R))) {
    r <- R[i, ]
    ss <- summary(aov(r ~ met))[[1]][["Sum Sq"]]
    met_eta[i] <- ss[1] / sum(ss)
    met_p[i]   <- suppressWarnings(kruskal.test(r, met)$p.value)
  }
  cc_q  <- p.adjust(cc_p, method = "BH")
  met_q <- p.adjust(met_p, method = "BH")
  pr_rho <- pr_q <- setNames(rep(NA_real_, nrow(R)), rownames(R))
  if (!is.null(pr)) {
    ps <- spear(pr); pr_rho <- ps[, "rho"]; pr_q <- p.adjust(ps[, "p"], method = "BH")
    cat(sprintf("%s: derepression and stress program, %d / %d genes (%.1f%%) at q < 0.05, median |rho| = %.3f\n",
                label, sum(pr_q < 0.05, na.rm = TRUE), length(pr_q), 100 * mean(pr_q < 0.05, na.rm = TRUE), median(abs(pr_rho), na.rm = TRUE)))
  }

  cat(sprintf("%s: cell-cycle axis, %d / %d genes (%.1f%%) at q < 0.05, median |rho| = %.3f\n",
              label, sum(cc_q < 0.05, na.rm = TRUE), length(cc_q), 100 * mean(cc_q < 0.05, na.rm = TRUE), median(abs(cc_rho), na.rm = TRUE)))
  cat(sprintf("%s: metabolic state, %d / %d genes (%.1f%%) at q < 0.05, median eta^2 = %.3f\n",
              label, sum(met_q < 0.05, na.rm = TRUE), length(met_q), 100 * mean(met_q < 0.05, na.rm = TRUE), median(met_eta, na.rm = TRUE)))

  data.frame(gene = rownames(R), cc_rho = cc_rho, cc_q = cc_q, met_eta = met_eta, met_q = met_q, program_rho = pr_rho, program_q = pr_q, row.names = NULL)
}

## Histogram pair for covariate_noise_diagnostic()'s output: per-gene
## Spearman rho against the cell-cycle axis, and per-gene eta-squared
## against metabolic state, so the effect-size distribution behind the
## significance counts is visible rather than only the summary numbers
plot_covariate_noise_diagnostic <- function(diag_df, label) {
  par(mfrow = c(1, 2), mar = c(5, 4.5, 3, 1))
  hist(diag_df$cc_rho, breaks = 40, col = COLOR.GREY[["mid"]], border = NA,
       xlab = "Spearman rho, residual vs cell-cycle axis", main = sprintf("%s: cell cycle", label))
  hist(diag_df$met_eta, breaks = 40, col = COLOR.GREY[["mid"]], border = NA,
       xlab = "eta-squared, residual vs metabolic state", main = sprintf("%s: metabolic state", label))
}

## species_composition_bound: the composition shift of one axis between two species or allele views and the noise shift it can produce. A small
## covariate-noise effect (covariate_noise_diagnostic(), Section 7.7) rules out a cell-state confound on the cross-species comparison only if the two views
## also differ little in composition along that axis. The axis (the cell-cycle axis, or one metabolic module score) is compared by Cohen's d (pooled SD, so d
## is the composition shift in SD units of the axis) and a rank test. Multiplying |d| by the matching Section 7.7 effect size (a correlation) gives the
## expected shift, in residual-SD units, that a composition difference of that size can produce (a linear, bivariate-normal approximation:
## E[Y | X shifted by d SD] = rho * d SD). That shift (bound_sd) is a shift in residual-SD units; the variance share is roughly its square. The bound sizes
## the confound and is no refit or test of any specific contrast; with thousands of cells any test rejects, so the p-value is descriptive. paired = FALSE
## compares different cells (the parents) with the rank-sum test; paired = TRUE compares two views of the same cells (the Sc and Se alleles of the hybrid
## cells), matched by cell name, with the signed-rank test, which treats the pairs as pairs. Cohen's d keeps the pooled SD in both cases, since a paired d_z
## would inflate the bound with the allele correlation.
species_composition_bound <- function(x1, x2, effect_size, label, axis_label, paired) {
  if (paired) {
    stopifnot(!is.null(names(x1)), !is.null(names(x2)), setequal(names(x1), names(x2)))
    x2 <- x2[names(x1)]
  }
  d     <- (mean(x1, na.rm = TRUE) - mean(x2, na.rm = TRUE)) / sqrt((var(x1, na.rm = TRUE) + var(x2, na.rm = TRUE)) / 2)
  ok    <- is.finite(x1) & is.finite(x2)
  test  <- if (paired) "signed-rank" else "rank-sum"
  wt    <- if (paired) wilcox.test(x1[ok], x2[ok], paired = TRUE, exact = FALSE) else wilcox.test(x1, x2, exact = FALSE)
  bound_sd <- abs(d) * effect_size
  cat(sprintf("%s, %s: Cohen's d = %.3f (%s p = %.2g, descriptive), noise-association effect size = %.3f, bound on expected noise shift = %.3f residual SD\n",
              label, axis_label, d, test, wt$p.value, effect_size, bound_sd))
  data.frame(label = label, axis = axis_label, cohens_d = d, test = test, test_p = wt$p.value, effect_size = effect_size, bound_sd = bound_sd)
}

## species_composition_report: species_composition_bound() on the cell-cycle axis and on each metabolic module score for one species/allele pair. The effect
## size of each axis is the larger of the two views' median per-gene Section 7.7 effect sizes, so the bound reflects the stronger covariate dependence of the
## two. For the metabolic scores sqrt(median eta-squared) is the effect size: eta-squared is the categorical analogue of a squared correlation, so its square
## root is on the same standardized scale as Cohen's d and the cell-cycle rho.
species_composition_report <- function(cc1, cc2, met1, met2, diag1, diag2, label, paired = FALSE) {
  cc_effect  <- max(median(abs(diag1$cc_rho), na.rm = TRUE), median(abs(diag2$cc_rho), na.rm = TRUE))
  met_effect <- sqrt(max(median(diag1$met_eta, na.rm = TRUE), median(diag2$met_eta, na.rm = TRUE)))
  rows <- list(species_composition_bound(cc1, cc2, cc_effect, label, "cell-cycle axis", paired))
  for (sn in colnames(met1)) rows[[length(rows) + 1]] <- species_composition_bound(met1[, sn], met2[, sn], met_effect, label, sn, paired)
  do.call(rbind, rows)
}

## ============================================================
## 28. GO ENRICHMENT SETS AND JOBS (Section 8, go_enrich.R)
## ============================================================

## build_reg_go_sets: the gene sets of the regulatory classes of one quantity, tested at two levels as the classes are built: one set per group (what the two
## primary tests establish: No difference, Cis, Trans, Cis + trans, Opposing) and, within each group, one set per resolved sub-label (Cis: only, Opposing:
## compensatory, ...); an unresolved split names no sub-label and stays in its group's set only. Each set is split by direction, the species whose allele or
## trans environment is higher: the sign of the cis contrast for the groups where cis is significant (Cis, Cis + trans, Opposing; in Cis + trans cis and
## trans share it) and of the trans contrast for the Trans group, so a compensatory gene, whose parents do not differ, has a direction. No difference has none
## and gives one set (_all). Set names strip spaces and punctuation, with "+" written as "and": "Cis + trans: equal" -> "Cisandtransequal_Sc".
## attr(, "universe") holds the genes the scheme classified for this quantity (a group other than NA), within universe: the background each set is tested
## against, since a gene that could not be classified could not have entered a set, and eligibility leans toward expressed, well-measured genes.
build_reg_go_sets <- function(contrasts, pr, universe, quantity = c("mean", "disp", "bsize", "kbal"), sig = 0.05) {
  quantity <- match.arg(quantity)
  ct   <- two_test_class(contrasts, pr, quantity, "regulation", sig)
  ref  <- ifelse(ct$group %in% "Trans", "trans", "cis")
  est  <- ifelse(ref == "cis", contrasts[[paste0(quantity, "_cis_est")]], contrasts[[paste0(quantity, "_trans_est")]])
  dirn <- ifelse(ct$group %in% "No difference", "all", ifelse(!is.finite(est) | est == 0, NA, ifelse(est > 0, "Sc", "Se")))
  genes <- contrasts$gene
  tag  <- function(k) gsub("[^A-Za-z]", "", gsub("+", "and", k, fixed = TRUE))
  sets <- list()
  for (lv in list(list(v = ct$group, k = unique(ct$group[!is.na(ct$group) & ct$group != "Ambiguous"])),
                  list(v = ifelse(grepl(": ", ct$class, fixed = TRUE), ct$class, NA), k = unique(ct$class[grepl(": ", ct$class, fixed = TRUE)]))))
    for (k in sort(lv$k)) for (d in unique(dirn[lv$v %in% k & !is.na(dirn)]))
      sets[[paste0(tag(k), "_", d)]] <- intersect(genes[lv$v %in% k & dirn %in% d], universe)
  structure(sets, universe = intersect(genes[!is.na(ct$group)], universe))
}

## build_component_go_sets: "any-cis" or "any-trans" gene sets, pooled across regulatory class: every gene whose cis (or trans) contrast is significant
## (q < sig): the genes of .CIS_CLASSES (or .TRANS_CLASSES) plus any Ambiguous gene with that contrast significant, split by the sign of that component's
## own estimate (Sc or Se higher). It is read straight from the q-values and estimates.
## Returns a two-element named list, "AnyCis_Sc"/"AnyCis_Se" or "AnyTrans_Sc"/"AnyTrans_Se" depending on `component`, with attr(, "universe") the genes whose
## contrast was tested (a q-value), within universe, as the background of both sets.
build_component_go_sets <- function(contrasts, pr, universe, component = c("cis", "trans"), quantity = c("mean", "disp", "bsize", "kbal"), sig = 0.05) {
  component <- match.arg(component)
  quantity  <- match.arg(quantity)
  i     <- match(contrasts$gene, pr$gene)
  p_c   <- pr[[paste0(quantity, "_", component, "_q")]][i]
  est   <- contrasts[[paste0(quantity, "_", component, "_est")]]
  sigc  <- !is.na(p_c) & p_c < sig
  genes <- contrasts$gene
  tag   <- if (component == "cis") "AnyCis" else "AnyTrans"

  by_dir <- list(Sc = intersect(genes[sigc & est > 0], universe), Se = intersect(genes[sigc & est < 0], universe))
  structure(setNames(by_dir, paste0(tag, "_", names(by_dir))), universe = intersect(genes[!is.na(p_c)], universe))
}

## Splits genes into low, average and high groups by a continuous score, using the outer quantiles
## (probs) as cutoffs. Genes with a missing score or a missing ID belong to no group, so the three
## gene vectors hold only valid IDs for enrichment against a shared background.
frac_group_sets <- function(genes, score, probs = c(0.25, 0.75)) {
  scored <- !is.na(genes) & !is.na(score)
  genes <- genes[scored]; score <- score[scored]
  cuts <- quantile(score, probs)
  list(Low     = genes[score <= cuts[1]],
       Average = genes[score >  cuts[1] & score < cuts[2]],
       High    = genes[score >= cuts[2]])
}

## ora_jobs: one over-representation job per gene set in sets (named group::set), against universe: one vector shared by every set, or a list named as sets
## holding each set's own background (the genes eligible for the contrast or classification the set comes from).
ora_jobs <- function(sets, universe, group) {
  stopifnot(!is.list(universe) || identical(names(universe), names(sets)))
  setNames(lapply(names(sets), function(k) list(kind = "ora", genes = sets[[k]], universe = if (is.list(universe)) universe[[k]] else universe)),
           paste0(group, "::", names(sets)))
}

## gse_job_set: the rank-based enrichment jobs (BP, MF, CC) for rank list q of ranks_lists, named GSE::GO.GSE.<q>.<ontology>.
gse_job_set <- function(q, ranks_lists) {
  onts <- c("BP", "MF", "CC")
  setNames(lapply(onts, function(o) list(kind = "gse", ranks = ranks_lists[[q]], ont = o)), sprintf("GSE::GO.GSE.%s.%s", q, onts))
}

## go_enrich_job: one enrichment job k. Over-representation jobs call run_enrichment(); rank-based jobs call gseGO() on a job-specific
## seed (with_local_seed()) so permutation p-values reproduce. A failed job returns NULL and the job log names it.
go_enrich_job <- function(k, go_inputs, jobs, kegg_data) {
  tryCatch({
    job <- jobs[[k]]
    if (job$kind == "ora") {
      run_enrichment(job$genes, job$universe, fdr = go_inputs$GO.FDR, kegg_data = kegg_data)
    } else {
      with_local_seed(go_inputs$SEED.GO + k, suppressWarnings(gseGO(geneList = job$ranks, OrgDb = org.Sc.sgd.db, keyType = "ORF", ont = job$ont, nPermSimple = 100000)))
    }
  }, error = function(e) { message(sprintf("%s: %s", names(jobs)[k], conditionMessage(e))); NULL })
}

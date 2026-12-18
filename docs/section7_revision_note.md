# Section 7 revision note

Section 2.5 (`analysis/analysis.R`) now conditions every contrast on the derepression and stress program (Methods Appendix E draft,
`docs/methods_appendix_E_state_conditioning.md`). Several parts of Section 7 describe the same cell states with different definitions. This note lists what
to revise so that Section 7 describes the states that Section 2.5 conditions on, and states the two-culture design where it matters.

Status of the revisions below in `analysis/analysis.R`: item 1 is implemented (7.6 scores `STATE.MEMBERS` and the cell-cycle lists of ST1,
`CELL.CYCLE.CANDIDATES`, with the depth-aware z of `module_z()`). Item 3 is implemented (7.6 reports the program frequency of each culture, `STATE.PROGRAM.FREQ`, and 7.8 states that its parent against hybrid comparisons compare cultures). Item 4
is implemented except its last comparison: the clusters are named by state (`STATE.CLUSTER.TABLE`), 7.4 states the two-culture caveat, and 7.5 compares the
between-cluster share of variance with the program slope |tau| (`WB.VS.PROGRAM`) rather than with the conditioned change in dispersion. Item 2 is open:
7.7 still runs its own covariate-noise association for the program. Item 5 is Methods text. Item 6 is implemented.

## What changed in the premises

- The parents were grown in one tube and the hybrid in another. Every comparison of parental with hybrid cells in Section 7 (7.4 cluster consistency between
  hybrid alleles and parents, 7.8 `COMP.BOUND.TRANS`) compares cultures as well as genotypes. Comparisons within one culture (Pc against Pe, the two hybrid
  alleles, the clustering of each dataset) are unaffected.
- Check ST1 (`analysis/checks/state_groups.R`, depth-aware scores) found:
  - cell-cycle phase is the only state axis that explains clear transcriptome structure outside its marker genes (R² with PCs up to 0.52 in Pe and 0.58 in the
    hybrid), with phase proportions similar in all three groups;
  - derepression and stress are one program (score correlation 0.56; 10 of 12 derepressed Pc cells and 10 of 10 derepressed Pe cells are also stressed);
  - in Pc this program is the first PC (13.6% of variance, Spearman 0.83 with the stress score), a gradient across the culture with the extreme cells at its end;
  - the stressed state marks 4.0% of Pc, 5.9% of Pe and 0.25% of hybrid cells (z > 2.5);
  - PC1 of Pe and of the hybrid tracks the number of detected genes (Spearman 0.67), not a state.

## Proposed revisions

1. **7.6 module scoring.** Replace the NonFerm module (GO:0006097 and GO:0006635) with the 20-gene program of Section 2.5 (`STATE.MEMBERS`), so one definition
   serves the scoring, the conditioning and the figures. Revise the cell-cycle gene lists: SWI5 and ACE2 are transcribed in the CLB2 (G2/M) wave, and the M/G1
   list of three genes (SIC1, SWI5, ACE2) is too short to score; ST1 uses SIC1, PCL9, ASH1, CDC6, EGT2, CTS1, DSE1, DSE2, SCW11 and AMN1. Score with the
   depth-aware z of `module_z()` rather than `AddModuleScore()`, so groups sequenced to different depths share one scale.
2. **7.7 covariate-noise diagnostic.** Keep the cell-cycle axis. Report the program as the covariate that Section 2.5 conditions on, with its frequency per
   culture, and point to `STATE.FLAG.SUMMARY` for its effect on the contrasts instead of repeating a separate noise association.
3. **7.8 composition comparison.** State that the parent against hybrid comparisons (`COMP.BOUND.TRANS`) compare cultures. Report the program frequency
   difference between the parental and hybrid cultures as a culture-confounded phenotype, not as a hybrid effect.
4. **7.3 to 7.5 clustering.** Cross-tabulate the Seurat clusters of each dataset against the ST1 labels (cycle phase and program) to name the clusters by
   state. In Pc, check whether a cluster follows the program gradient of PC1. Add the two-culture caveat to the 7.4 consistency of hybrid allele clusters with
   parental clusters. Compare the 7.5 between-cluster share of variance with the change in dispersion under conditioning (`COND.CONTRASTS`, `d disp`), since
   both measure the variance that cell states explain.
6. **Cells and allele views (decided: option A).** A hybrid cell enters `HYBRID` and `MERGE` twice, as its Sc and its Se allele view (`HYBSC_<barcode>`,
   `HYBSE_<barcode>`). Both views stay columns for clustering, so each allele's expression places it, but the two views are one cell. 7.1 builds the cell of
   every column once (`CELL.ID`, `DS.CELL.ID`) and pairs the views by barcode (`HYB.PAIR`). Every place in Section 7 where columns of `HYBRID` or `MERGE` are
   counted, tested or resampled, and what it does now:
   - 7.3 resolution sweep, floor `MIN.CLUSTER.CELLS`: counts whole cells per cluster (`cluster_cell_counts()`, `sweep_cluster_resolution(cell_id = )`); the
     grid's `min_size` is in cells. A hybrid cluster of 45 cells (90 columns) no longer passes a floor of 50.
   - 7.3 stability bootstrap (`boot_resample_matrix()`, `stability_dataset_inputs()`, `bootstrap_ari_job()`, `cluster_stability.R`): draws cells, every
     index drawn locally before any Seurat call; a drawn hybrid cell brings both views, as often as it is drawn. Parents and the single datasets get the
     same draws as before. The key (`CSTAB.KEY`) carries `cell_id`, so an output from column resampling stops at `check_cluster_key()`.
   - 7.3 silhouette and bootstrap ARI: kept on columns. They score the partition of the clustered points, both views included, and are no test n.
   - 7.2 variable features, scaling and PCA, 7.3 UMAP: on columns, the clustering itself.
   - 7.4 `BIG.CLUSTERS`: whole cells per sample (`cluster_cell_counts()`); each sample's columns already held each cell once, so the clusters are unchanged.
   - 7.4 hybrid crosstab, consistent pairs and the share of hybrid cells in a consistent pair: pair the views by barcode (`HYB.PAIR`), one count per cell;
     `HYBRID.CONSISTENT.CLUSTER.CELLS` now holds cell ids.
   - 7.4 pseudobulk correlations: one view per cell within each sample, n = genes; unchanged.
   - 7.6 program frequency and Fisher tests (`STATE.PROGRAM.FREQ`): the hybrid n is its cells, one row of `STATE.Z.CELLS$HYB.SC` each (asserted); unchanged.
   - 7.5 (parents only), 7.6 scores and cluster tables, 7.7 diagnostics and 7.8 composition bounds run on the single datasets, each cell once; unchanged.
   7.3 also reads the count matrices with `mget(DS.NAMES, inherits = TRUE)`, since the matrices live outside the `local()` block that packages the inputs.
5. **Methods main text.** Add one paragraph to the main Methods stating the two-culture design and which contrasts it affects, with the pointer sentence to
   Appendix E.

## Reruns that the revision would need

Section 7 only (local), and `cluster_stability.R` only if 7.3 changes its inputs. Checkpoint 7 would gain the ST1-style labels if 7.6 adopts them.
Item 6 changes the inputs of 7.3 (cell resampling, the cell-count floor and the key), so it needs Section 7 from 7.1 and a resubmission of
`cluster_stability.R` (`cluster_stability.sub`); Section 8 reads nothing from Section 7 and is unaffected.

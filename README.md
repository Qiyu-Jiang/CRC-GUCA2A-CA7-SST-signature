# GUCA2A/CA7/SST study - supplementary README

CRC GUCA2A/CA7/SST differentiation-associated gene triad study - supplementary materials and code for this study.
Generated 2026-09-10; last updated 2026-12-16 (added Tables S23b, S41b and S44, Figure S17, and the reproducibility/readout reframing; all numbers verified against the project archives).

## Correction notice: nested re-selection CV (2026-11)

The original single-seed nested-CV implementation (`P0_03_nested_cv.R`) saturated in 7 of 10
folds; pooled held-out AUC 0.528 in Table S27 is an artefact of that fit, not evidence that
re-selection destroys the signature. The analysis was rebuilt with fold-local scaling, LASSO
and a logistic learner over 5 partitions x 10 folds (`Supplementary_Code/nested_stable.R`):

| Quantity | Value |
|---|---|
| Fixed three-gene AUC | 0.980 (SD 0.040) |
| Nested re-selection AUC | 0.999 (SD 0.009) |
| Paired Delta (fixed - nested) | -0.019 (95% CI -0.030 to -0.009) |
| GUCA2A / CA7 / SST selected | 50/50 / 0/50 / 0/50 |

These absolute AUCs are reported only to compute the paired difference; the manuscript reports
DeltaAUC (fixed - nested), not these absolute values.


Tables S23, S24 and S27 are retained unchanged as a historical record; S28 and S29 (fixed-gene
repeated CV) are unaffected. Details: `Supplementary_Code/ANALYSIS_CORRECTION.md`.

## Supplementary document generation

The assembled `Supplementary_Materials_COMPLETE.docx` is generated from the CSVs in
`Supplementary_Tables/`:

```bash
python Supplementary_Code/rebuild_supplementary_tables.py     --docx Supplementary_Materials_COMPLETE.docx --csv-dir Supplementary_Tables
```

An earlier version of the assembled document carried abbreviated copies of nine per-sample tables (S3, S5, S7, S9, S11,
S12, S18, S27, S32, each labelled "Showing first N of M"), an S25 block placed after S29, and a
caption/table mismatch around S6/S6b. The script restores the full tables, relocates S25, fixes
S6/S6b and appends S38 (HPA protein-level evidence), so the docx and the CSVs cannot drift apart.
S9 and S11 are transposed (samples in rows, 150 x 21 and 150 x 29) for readability; the
untransposed matrices remain available as the original CSV files.

## Supplementary_Figures (17 figures)

- Figure S1: PCA before/after ComBat batch correction (training cohort, top-2000 MAD genes)
- Figure S2: ANN in-sample ROC (reproduction of the reported AUC 0.987)
- Figure S3: ANN stratified 10-fold cross-validation ROC (AUC 0.907, 95% CI 0.830-0.984)
- Figure S4: ANN external validation ROC on GSE110224 (AUC 0.820) with logistic comparator (0.841)
- Figure S5: Feature-selection frequency over 100 repeats (80% stratified subsamples; LASSO + RF)
- Figure S6: Per-cell-type ssGSEA boxplots, Senbabaoglu 20-cell signature (Control vs Tumour; 20 facets)
- Figure S7: Per-cell-type ssGSEA boxplots, Charoentong 28-cell signature (28 facets)
- Figure S8: Spearman heatmap, feature genes vs Charoentong 28 cell types
- Figure S9: Immune-checkpoint correlations, training cohort (15 checkpoint genes)
- Figure S10: Immune-checkpoint correlations, TCGA tumour cohort
- Figure S11: TCGA tumour expression boxplot (RSEM, three signature genes; zeros shown at 0.5)
- Figure S12: CellChat rankNet comparison, relative information flow (EpiSigHigh vs EpiSigLow)
- Figure S13: CellChat bubble plot, epithelial subsets as signal senders
- Figure S14: CellChat pathway-level communication difference, all 61 pathways
- Figure S15: TCGA cross-platform performance of the fixed three-gene model (ROC/AUC summary)
- Figure S16: GSEA running-enrichment plots for the three signature genes (KEGG c2.cp.kegg)
- Figure S17: DSigDB drug-enrichment bubble plot for GUCA2A, CA7 and SST
## Supplementary_Tables (48 CSV files; S1–S44 plus S6b/S23b/S33b/S41b complete as CSVs)
- Table S38: HPA protein-level evidence
- Table S39: genes selected within each of the 50 nested re-selection folds (median panel 24 genes)
- Table S40: gene-selection frequency across the 50 nested folds (genes in >= 10 folds)
- Table S41: post hoc ESTIMATE-based purity sensitivity (logFC unadjusted vs purity-adjusted, by cohort)
- Table S41b: model-free within-cohort rank comparison (not purity-adjusted)
- Table S44: molecular docking summary
 for the three signature genes (antibody IDs, reliability, normal-colon cell-type staining, CRC IHC counts) - new, added 2026-10-19
- Table S23: Fully nested re-selection CV, held-out metrics (10 folds, historical)
- Table S23b: Corrected 50-fold nested re-selection, per-fold AUC and triad selection
- Table S24: Features selected within each fold of the nested re-selection CV
- Table S28: Fixed-gene repeated CV summary (ANN 0.912 ± 0.011 / logistic 0.940 ± 0.003)
- Table S29: Fixed-gene repeated CV, per-partition metrics (5 seeds)
- Table S27: Full nested-CV held-out predictions (150 rows)
- Table S36: Checkpoint correlations with BH adjustment (both cohorts, 87 tests)
- Table S37: Frozen-z-score external sensitivity (ANN 0.706 / logistic 0.848)
- Note: Table_S33 = Table_S9 and Table_S33b = Table_S11 (identical files kept for numbering continuity)
- Table S25: Ten-seed consensus, full training set (43-candidate pool)
- Table S26: Ten-seed consensus under 80% downsampling
- Table S1: Dataset overview (GEO accessions, platforms, sample counts)
- Table S2: Leave-one-dataset-out sensitivity (3 genes, logFC/adjP per exclusion)
- Table S3: Downsampling stability - feature selection (3 seeds, fixed-RF version)
- Table S4: Downsampling stability - DEG of the three genes (3 seeds)
- Table S5: Seeded feature lists on the full training set (3 seeds)
- Table S6: ANN performance summary (repro/CV/external, AUC + DeLong CI)
- Table S7: ANN external predictions at sample level (GSE110224)
- Table S8: Feature-selection frequency (LASSO/RF, 100 repeats)
- Table S9/S10: Senbabaoglu ssGSEA scores / correlations
- Table S11/S12: Charoentong ssGSEA scores / correlations
- Table S13/S14: Immune-checkpoint correlations (training / TCGA)
- Table S15: TCGA non-synonymous mutations and GISTIC CNA (all zero for the three genes)
- Table S16: TCGA KM summary (log-rank p, HR)
- Table S17: TCGA GISTIC details (molecular-data endpoint output)
- Table S18/S19: UALCAN promoter-methylation boxstats / medians
- Table S33b: per-sample ssGSEA scores, Charoentong 28-cell (per-sample variant of S11)
- Table S20/S21: CellChat pathway diff / pathway probability summary

## Supplementary_Code (analysis scripts)
R 4.6.1 scripts (numbered in pipeline order) + Python helpers:
01-03: ANN validation, sensitivity analysis (LODO/downsampling/seeds), feature stability
04: selection frequency (100 repeats)
05/05b: ssGSEA with two immune signatures (GSVA)
06: checkpoint correlations
07: TCGA KM/mutation/CNA (cBioPortal API data)
08/08b: CellChat pipeline and merge comparison
09: UALCAN methylation boxplots from embedded Highcharts stats
10-12: Python helpers (cBioPortal API pull, Charoentong supplement fetch/parse)
main_pipeline_fixed__: the corrected original pipeline scripts (paths, seeds, input names)

## Environment
R 4.6.1 (limma, sva, WGCNA, glmnet, e1071, randomForest, neuralnet, pROC, GSVA, Seurat 5.5.1, CellChat 2.1.2, survival, pheatmap);
Python 3.13 (requests, openpyxl, pypdf). AutoDock Vina 1.2.7 standalone (download: github.com/ccsb-scripps/AutoDock-Vina/releases).

## Notes
- GDC (api.gdc.cancer.gov) returned persistent 500 errors during the retry window; the raw-count matrix was replaced by
  GEPIA2 screenshots (Figure panels) + cBioPortal data. Re-run 10_cbioportal_api_pull.py + a GDC manifest query when the server recovers.
- cellchat_diff.pdf is a placeholder (netVisual_diff is unavailable in CellChat 2.1.2); rankNet and bubble cover the comparison.
- Browser-verification screenshots (GEPIA2/UALCAN source pages) are kept under project archive\06.* and are not part of this package.

## Citation

If you use these materials, please cite the associated manuscript: "Loss of the Differentiation-Associated GUCA2A/CA7/SST Gene Triad in Colorectal Cancer: A Comprehensive Multi-Cohort Characterization with Candidate Diagnostic Potential".

Zenodo DOI: to be minted via the Zenodo-GitHub integration after the first release (v1.0.0 tag is prepared for this purpose).

## Figure corrections (2026-11-19)

- **S6 / S7** are per-cell-type faceted boxplots (20 Senbabaoglu / 28 Charoentong panels); earlier pooled two-box versions are removed.
- **S11** is the log-safe TCGA expression boxplot (zeros shown at 0.5); the previous PDF with an impossible p-value annotation is removed.
- **S12** is the relative-information-flow panel only; the absolute panel is Figure 8A in the paper.
- **S14** shows all 61 pathways (EpiSigHigh minus EpiSigLow); the top-12 subset is Figure 8B.
- **S15** is the TCGA cross-platform ROC/AUC summary (380 tumours + 51 normals).
- **S16 (new)** contains GSEA running-enrichment plots for the three signature genes (KEGG c2.cp.kegg, 186 pathways, eps = 0). Enrichment scores reproduce the pipeline run exactly (0.80656 / 0.76006 / -0.53622 / -0.58590); NES values are those of `26.GSEA/*.result.txt`.
- **Text correction**: GSEA was run per gene, not on a "combined expression score"; the ranked list is tumour-only (n = 117) and the metric is the mean difference between the median-split halves.
- Rebuild scripts: `Supplementary_Code/figure_rebuild_*.py|R`, verification: `Supplementary_Code/verify_GSEA_clusterProfiler.R`; GSEA source tables in `GSEA_source_data/`.

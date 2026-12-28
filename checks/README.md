# Reading the results

Start with [results.csv](results.csv). Each row shows the printed test score, the numerical refit with original preprocessing, the refit at fixed dimension and the score after repeating selection. For GBM, a blank selected dimension denotes no complete factor candidate. The LUAD factor refit is included as a check on the numerical method.

**Splits 0–4** are validation folds. **Split 5** is the test set. It plays no part in choosing a dimension. Model numbers 0–3 denote factor models, 4–6 penalized regressions, 7–10 PCA regressions and 11 the clinical comparator.

| Files | Contents |
| --- | --- |
| [Table 2](table2.csv), [digitized points](digitized.csv), [agreement](cv_match.csv), [selections](selections.csv) | Published values, extracted validation scores and the selection replay. Columns a–e are plotting order. With missing GBM points, a letter need not identify a particular fold. |
| [LGG](LGG_impute.csv), [GBM](GBM_impute.csv), [LUSC](LUSC_impute.csv) | Numbers of missing entries, affected rows and columns, observed entries changed and incorrect fills. |
| [Joint refits](grid.csv), [14-node check](grid14.csv) | `legacy` applies the released indexing. `paired` fixes cell selection using the full cohort mean. `train` also restricts the mean to training data. `C` retains diagnostic scores and `accepted` masks failed fits. `min_psi` is the smallest residual variance across updates. |
| [Sensitivity](factor.csv) | Fixed dimensions. Order 0 decouples the time model. `flip` reverses the initial methylation loadings only. It was excluded from model selection. |
| [LGG PCA](LGG_train.csv), [GBM PCA](GBM_train.csv), [LUAD PCA](LUAD_train.csv), [LUSC PCA](LUSC_train.csv) | All four PCA dimensions using training means. Suffixes `_as_coded`, `_multi` and `_rna` denote the legacy imputer, paired full-cohort means and expression alone. `_feature_check` records input sizes and copy number overlap diagnostics. |
| [Penalized](L1.csv), [clinical](gold.csv), [source fits](source_fit.csv), [validation](validation.json) | Comparator scores and cross-checks. In the JSON, each comparator array gives fold count, maximum absolute discrepancy and selected test count. The simulation calls and imputation demo refer to the original code. |
| [Distances](geometry.txt), [splits](split_check.csv), [inputs](firehose.csv) | Figure 2A coordinate comparison, partition checks and download manifest. |
| [SIM5 matrices](SIM5_matrices.csv), [PCA](SIM5_pca.csv), [seed check](SIM5_generator.csv) | Checks on the older deposit. Replaying the revision seed did not reconstruct these matrices. None of these scores replaces Table 2. |

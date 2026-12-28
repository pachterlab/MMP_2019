# Corrections to McCurdy, Molinaro and Pachter (2019)

[Paper](https://doi.org/10.1002/sim.8151) · [Illustrated report](../review/MMP_2019.pdf) · [Updated estimates](../checks/results.csv) · [Code changes](https://github.com/pachterlab/MMP_2019/compare/original-2019...7b6e0d530871f3d6005ddbd84a03ad3987303409)

These retrospective corrections accompany the code. The journal article remains as published.

### Imputation of methylation measurements · Table 2 and Figure 2A

The original function found missing cells as pairs of row and column indices. Assigning to `X.iloc[rows, columns]` selected every intersection of the listed rows and columns. In three reconstructed matrices, the attempt to fill 5,148 missing values changed **308,652 observed entries** in memory. The [fix](../software/survival/corrections.py) fills only missing cells using each feature’s mean in the training partition. Both the factor and regression pipelines use it.

[![Synthetic example. The two missing entries are teal. The original code also overwrites the observed 2 and 6, shown in orange.](../figures/cells.png)](../figures/cells.pdf)

On the same held-out patients, fixing imputation and repeating five-fold model selection **improves lower-grade glioma concordance from 0.810 to 0.827**. The [three groups in Figure 2A](../figures/geometry.png) persist. The effect varies by cohort.

| Factor model | Original refit | Fixed at original dimension | Fixed after reselection |
| --- | ---: | ---: | ---: |
| Lower-grade glioma | 0.810 (5) | 0.803 (5) | **0.827 (2)** |
| Glioblastoma | 0.459 (2) | 0.459 (2) | Inconclusive |
| Lung squamous cell carcinoma | 0.500 (15) | 0.507 (15) | 0.478 (10) |

Parentheses give the number of factors. The [numerical refits](../checks/grid.csv) use deterministic quadrature. The paper reports 0.51 for lung squamous cell carcinoma. In glioblastoma every dimension failed the residual variance check in one validation fold, so 0.459 describes only a fixed two-factor fit. Lung adenocarcinoma used no methylation measurements.

### PCA model selection · Table 2

Both the [pipeline](../software/survival/pipeline.py) and [table script](../software/survival/make_table2.py) used `7:10`, omitting model 10 because Python excludes the upper endpoint. The corrected slice `7:11` includes all four fitted models. [Validation plots](../figures/selection.png) · [Original and revised selections](../checks/selections.csv)

| PCA comparator | Components | Original test score | Corrected test score |
| --- | ---: | ---: | ---: |
| Lower-grade glioma | 4 → 5 | 0.835 | 0.813 |
| Glioblastoma | 3 → 5 | 0.477 | 0.385 |
| Lung adenocarcinoma | 3 → 3 | 0.695 | 0.695 |
| Lung squamous cell carcinoma | 2 → 15 | 0.463 | 0.299 |

The original omission favored PCA in all three affected cohorts. The imputation fix alone left the PCA scores unchanged. The revised exporter also places model numbers in the correct column and handles all 27 rows when clinical comparators are omitted.

### SIM5 · Sections 2.5 and 3.2

The original generator changed **both** event and censoring times to Weibull. The [corrected generators](../software/survival/survival_funct_v1.py) change only the event distribution, retaining exponential censoring as described. The [tests](../tests/test_corrections.py) check both draws. The archived SIM5 matrices have 170 observed events and the paper reports 175. We cannot identify the exact historical input, so we give no replacement SIM5 score.

The [report](../review/MMP_2019.pdf#page=4) also records the iteration counts and corrections to the censoring notation in the supplement.

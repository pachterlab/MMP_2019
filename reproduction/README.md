# Reproducing the analysis

The [report](../review/MMP_2019.pdf) and [results table](../checks/results.csv) distinguish data extracted from the paper, numerical reconstructions using the original preprocessing, and refits with the corrections. All commands below run from the repository root.

## Quick check

We used Python 3.9.6. The [requirements](../requirements.txt) pin the packages used in that environment. The offline check needs only NumPy, pandas and Click.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
make check
```

The [regression tests](../tests/test_corrections.py) exercise observed cells, missing entries, training-only means, complete-fold selection, both simulation paths and the exporter with and without clinical comparators. [summary.py](summary.py) rebuilds the clinical table from saved fold scores. It checks the selected dimensions, 150 comparator validation scores, ten corresponding test scores, 19 published cross-validation summaries and the imputation totals. This check reads aggregate files and needs no paper PDFs or raw cohort files.

## Clinical refits

```sh
make refit
```

This additionally requires R, curl, several GB of free disk space and access to the public archives. The run writes into `build/`, `sources/` and `checks/`. Use a fresh working copy to compare with the committed outputs. To prepare inputs separately use `make data`. Existing inputs are verified by SHA-256. To supply any missing files manually, use the names in the two manifests below.

1. [inputs.py](inputs.py) retrieves the pinned [2019 revision](https://github.com/srmcc/survival_factor_model/tree/1fbfbe1c4ce664178af3471b9d4b2c8c86f8480b), including its original splits, as well as the [TCGA2STAT 1.2 gene table](https://github.com/cran/TCGA2STAT/tree/56260a9a42884c2884a7dfd0716d36d9cb872127), pandas 0.19.2 indexing source and clinical workbooks for [GBM](https://ars.els-cdn.com/content/image/1-s2.0-S0092867413012087-mmc7.xlsx) and [LUAD](https://pmc-oa-opendata.s3.amazonaws.com/PMC4231481.1/NIHMS629713-supplement-Supllementary_information_2.xlsx). Paths in [sources.sha256](sources.sha256) are relative to `sources/`. The historical comparison executes selected functions from the verified source files.
2. [archive.py](archive.py) verifies the [25 Broad Firehose files from January 2016](../checks/firehose.csv), about 2.5 GB in total. Sample lists, processed matrices and third-party source data stay outside version control. [clinical.py](clinical.py) reconstructs times, indicators and expression measurements. [multi.py](multi.py) adds mutation, copy number and methylation blocks. We used primary tumour samples and held the feature filters fixed across refits to isolate imputation. All zero-sum filters and removal of test cases within a fit follow the published pipeline. We mirror the overlap handling of [CNTools](https://github.com/bioc/CNTools/blob/3d57ef665540218997394d2a3a19be8cf07362aa/src/getratios.c). The historical version was unspecified.
3. [impute.py](impute.py) runs the original assignment and counts changes. [corrections.py](../software/survival/corrections.py) implements paired assignment, training means and SI-7 selection. All three PCA preprocessing choices give the same concordance at each clinical dimension and split. [source_test.py](source_test.py) also tests the original SVD and regression functions on expression inputs. The penalized comparator check uses RNA alone. [gold.py](gold.py) covers the two available clinical comparators. We did not recover the required LGG and LUSC workbooks.
4. [factor.py](factor.py) implements ten updates of the joint model. The two log rates depend on a projection of a conditional Gaussian. We integrate in that subspace and include the orthogonal residual covariance in the second moments. [grid.py](grid.py) evaluates 8 nodes per axis, then 14 for LGG and LUSC with corrected imputation. The original code used Metropolis–Hastings. The [validation script](validation.py) checks the vectorized covariate updates against isolated original functions and tests the original imputer and SIM5 draws. [summary.py](summary.py) excludes incomplete candidates, including those with residual variance at or below 0.00005 in any fold, before model selection.
5. [sim.py](sim.py) checks every split list and runs the archived SIM5 matrices as a historical comparison. Those earlier files differ from the published simulation. The exact five simulated benchmarks and the historical stochastic chain were not reconstructed.

The original likelihood diagnostic can emit a log-of-zero warning for censored records. The diagnostic does not enter the score. On the tested Mac, NumPy also emitted floating-point status warnings during some matrix products. The clinical concordance calculations check for finite inputs and predictions. BLAS, sign conventions for singular vectors, variance ties and package versions can affect numerical refits. The fixed fifteen-factor LUSC fit is particularly sensitive to initialization.

## Figure 2A

The [projection script](projections.py) reads the 168 training markers in Figure 2A and removes duplicate strokes and fills. It uses the printed axis calibration and the source plotting order, observed deaths followed by censored observations. Coordinates are compared directly, without estimating a rotation or scale. We report the correlation between all pairwise Euclidean distances as a descriptive check. Many pairs share a patient.

To re-extract Table 2 and validation points, place the journal [article](https://doi.org/10.1002/sim.8151) and [supplement](https://onlinelibrary.wiley.com/doi/10.1002/sim.8151#support-information-section) in `sources/article.pdf` and `sources/supp.pdf`. [compare.py](compare.py) uses page positions specific to these versions and requires Poppler's `pdftotext`. The committed tables let `make refit` run without the PDFs.

| File | SHA-256 of the version used |
| --- | --- |
| Article | `cd0f9d219078ef9111f877a5f443781020d9faa0374871560c8502b5d7201032` |
| Supplement | `cf4ae9baacf48941d83718a961a1dcb6947f5924afcb8fa711b3869919b2a7c3` |

```sh
make extract     # optional, before refitting, requires both PDFs
make refit
make plots       # requires the article PDF and refitted matrices
make report      # also works directly with the committed vector figures
```

The report uses pdfLaTeX, newtx, Source Sans Pro and the packages in [MMP_2019.tex](../review/MMP_2019.tex).

## Historical software

[The original release](https://github.com/srmcc/survival_factor_model/tree/1fbfbe1c4ce664178af3471b9d4b2c8c86f8480b) is Shannon McCurdy’s `revisions` branch at commit `1fbfbe1`. The local tag [original-2019](https://github.com/pachterlab/MMP_2019/tree/original-2019/software) preserves the computational source, configuration specifications and documentation, omitting sample lists, simulation matrices and the upstream ignore file. [The patched tree](../software/) retains the historical Python 2.7 architecture. `make legacy` assembles a separate working directory under `build/legacy/` with the patched code and original splits. It expects the target directory to be absent. The historical program has additional dependencies and external data requirements. We tested the corrections and the Python 3 reconstruction. We did not execute the entire Python 2 pipeline.

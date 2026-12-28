# Factor analysis for survival time prediction

Shannon McCurdy, Annette Molinaro and Lior Pachter, [**Factor analysis for survival time prediction with informative censoring and diverse covariates**](https://doi.org/10.1002/sim.8151), *Statistics in Medicine* **38**, 3719–3732 (2019).

Corrections to the results in the publication are [here](correction/).

[**Reproducibility report (PDF)**](review/MMP_2019.pdf) · [**Corrected code**](software/survival/) · [**Original 2019 code**](https://github.com/srmcc/survival_factor_model/tree/1fbfbe1c4ce664178af3471b9d4b2c8c86f8480b) · [**Updated results**](checks/results.csv) · [**Reproduction instructions**](reproduction/)

The paper asks whether a few latent factors can summarize different kinds of tumour measurements and predict survival when the time to loss of follow-up can itself depend on the factors.

## What we reproduced

**The three groups in Figure 2A remain visible after correcting the imputation code.** We reconstructed the lower-grade glioma analysis from the archived TCGA inputs. The correlation between the interpoint distances in the published plot and the corrected two-factor reconstruction is 0.99986.

[![Lower-grade glioma. The 168 published training points in Figure 2A, a refit using the original imputation, and the corrected refit.](figures/geometry.png)](figures/geometry.pdf)

Circles denote observed deaths and triangles denote censored observations. All three panels show the same training set. The first panel uses coordinates extracted from the paper. [How the comparison was made](reproduction/#figure-2a)

- All four cohorts match the sample counts, event counts and molecular block sizes in Table 1. Within each cohort the [five validation groups and test set](checks/split_check.csv) are disjoint.
- **150 validation scores** agree with the published plots within 0.000002. These comprise 80 PCA scores, 60 penalized regression scores and 10 clinical comparator scores. All ten corresponding selected test scores agree with Table 2 at the printed precision. [Checks](checks/validation.json)
- For the proposed factor model, the lower-grade glioma reconstruction with the original imputation recovers **all 20 validation scores** to plotting precision and the published test score of 0.81. The reconstruction uses deterministic numerical integration in place of the original Monte Carlo sampler.

## What changed

For lower-grade glioma, **the corrected factor model selects two factors and scores 0.827**, up from 0.810 in the original reconstruction. At five factors, fixing imputation alone gives 0.803. Repeating the validation step accounts for the improvement. The corrected PCA comparison scores 0.813. The two methods therefore reverse order on these 69 test patients.

| Held-out concordance | Factor model in Table 2 | Corrected factor refit | PCA in Table 2 | Corrected PCA |
| --- | ---: | ---: | ---: | ---: |
| Lower-grade glioma | 0.81 | **0.827** | 0.83 | 0.813 |
| Glioblastoma | 0.46 | Inconclusive | 0.48 | 0.385 |
| Lung adenocarcinoma | 0.50 | Unaffected | 0.70 | 0.695 |
| Lung squamous cell carcinoma | 0.51 | 0.478 | 0.46 | 0.299 |

Higher concordance means more comparable patient pairs were ordered correctly. The lung adenocarcinoma analysis had no methylation block and retained the same PCA model. In glioblastoma no factor dimension passed the residual variance check in every validation fold. The [correction](correction/) gives the fixed-dimension comparisons and explains the separate PCA indexing error. These comparisons reuse the original splits. Small differences on these test sets do not establish superiority in another cohort.

## Reproduce the results

With Python 3.9 and the [listed dependencies](requirements.txt), run

```sh
python3 -m pip install -r requirements.txt
make check
```

This runs the regression tests, repeats model selection from the saved fold scores and checks the results offline. For the clinical refits from the original archives, see [`make refit`](reproduction/). The [report](review/MMP_2019.pdf) distinguishes the numerical reconstruction from the historical analyses that remain unavailable, including the exact SIM5 run.

## Source and license

The [first commit](https://github.com/pachterlab/MMP_2019/tree/original-2019/software) preserves the source, specifications and documentation from Shannon McCurdy’s [2019 revision](https://github.com/srmcc/survival_factor_model/commit/1fbfbe1c4ce664178af3471b9d4b2c8c86f8480b). The [code changes](https://github.com/pachterlab/MMP_2019/compare/original-2019...7b6e0d530871f3d6005ddbd84a03ad3987303409) retain the original Python 2 structure. The [Python 3 reconstruction](reproduction/) shares the corrected imputation and selection functions. Code is distributed under the [GNU GPL](LICENSE). The TCGA archives, sample lists and third-party publications are retrieved separately.

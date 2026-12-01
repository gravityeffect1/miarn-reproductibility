# Breast cancer miRNA signatures | Cross-cohort reproducibility benchmark

Patient-aware computational transcriptomics using independent public breast cancer microarray cohorts. This project investigates how molecular annotation, sample-local preprocessing and statistically controlled feature selection influence cross-cohort transfer.

## Results

A 30-feature regularised logistic regression signature achieved **AUROC 1.000**, **96.77% balanced accuracy**, **93.55% sensitivity**, and **100% specificity** on 54 specimens from 33 inferred patient groups in GSE38167. All 21 matched tumour–normal pairs were correctly ordered. The decision threshold (0.25) was selected using development data only. Compared with the locally reproduced baseline, false negatives fell from 11 to 2 with no additional false positives.

![External ROC curves](figures/12_roc_neon.png)

| GSE38167 metric | Reproduced baseline | Literature-guided | Data-driven |
|---|---:|---:|---:|
| AUROC | 0.9734 | 0.9299 | **1.0000** |
| Balanced accuracy | 0.8226 | 0.8226 | **0.9677** |
| Sensitivity | 0.6452 | 0.6452 | **0.9355** |
| Specificity | 1.0000 | 1.0000 | 1.0000 |
| Brier score (lower better) | 0.1399 | **0.1229** | 0.1423 |
| Paired concordance | 20/21 | 20/21 | **21/21** |

![Performance comparison](figures/13_performance_neon.png)

## Study design

- Development: [GSE45666](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE45666), 116 arrays, 98 inferred patient groups; 113 patient–tissue observations following median replicate aggregation.
- External retrospective evaluation: [GSE38167](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE38167), 54 primary tumour/adjacent-normal specimens, 33 inferred patient groups; lymph-node metastases excluded.
- Harmonised space: 844 shared human historical annotation IDs, including 16 let-7 annotations; 15 exact literature-derived candidate IDs. The shared rank universe is defined by platform annotations, including those of the external platform, not external expression values or labels.
- Sample-local preprocessing: median probe aggregation and within-specimen percentile ranks; no cohort-wide quantile normalisation in revised models.
- Nested five-outer/three-inner grouped cross-validation; scaling, feature selection and model tuning inside training partitions. Thresholds determined from inner development predictions. The external cohort is retrospective; the protocol does not tune hyperparameters or thresholds on its labels.
- Two modelling arms: fixed literature-guided features versus data-driven ANOVA feature selection. Final data-driven model: 30 features, clipped log-rank representation, L2 logistic regression, C=0.01, unweighted.

![Outer validation](figures/08_nested_folds.png)

## Molecular and statistical interpretation

Paired Wilcoxon analysis with BH correction complements predictive evaluation. The data-driven signature achieved concordant tumour–normal ordering across every matched external pair.

![Paired scores](figures/11_patient_score_landscape.png)

![Paired expression changes](figures/09_paired_rank_heatmap.png)

![Model coefficients](figures/10_signature_lollipop.png)

The literature-guided arm yields the lowest external Brier score. Discrimination and calibration are distinct objectives.

![Score distributions](figures/03_score_distributions.png)

![Calibration](figures/04_calibration.png)

## Reproduction

Use Python 3.11 and the dependencies in requirements.txt. Run notebooks from the repository root in order. The baseline and revised notebooks preserve the executed results from 1 December 2026. GEO files are downloaded over HTTPS and cached locally. Figures can be regenerated directly from exported CSVs with `python scripts/plot_results.py` and `python scripts/plot_colour.py`.

```bash
conda create -n mirna-research python=3.11 -y
conda activate mirna-research
pip install -r requirements.txt
python -m notebook
```

- `miRNA_00_baseline.ipynb`: historical method and diagnostics.
- `miRNA_01_revised_benchmark.ipynb`: harmonised benchmark and nested evaluation.
- `results/`: exported numerical results; `figures/`: PNG and SVG graphics.

## Original-panel null comparison

![Original panel versus random panels](figures/14_random_panel_distribution.png)

This null benchmark evaluates the original 15-feature literature-derived panel, not the revised 30-feature signature.

## Interpretation and limitations

This is a retrospective tissue-discrimination benchmark, not a clinical diagnostic or treatment-response study. GSE38167 was previously inspected in the historical experiment; revised evaluation is therefore not a pristine holdout. Perfect empirical AUROC is specific to these 54 specimens and the empirical bootstrap interval degenerates under complete separation. The sample-local transform operates on deposited GEO VALUE measurements, not independently reprocessed raw scanner files. Historical identifier agreement is not sequence-level verification; replicate provenance and platform scale require further verification. Baseline comparisons bundle multiple methodological changes. The original-panel random-panel benchmark (empirical p=0.120 in the local rerun) does not establish superiority of the literature-derived panel over random panels. No claim of causal biomarker discovery is made.

Next validation target: [GSE40525](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE40525), subject to frozen-feature compatibility and independence checks. No third-cohort result is reported.

**Author:** Sara-Mihaela Șova | Computational biology research portfolio

# Data Cleaning, Quality Control, and Preprocessing Methodology

**Project**: KEAP1/NRF2 Axis in Oral Squamous Cell Carcinoma (OSCC)  
**Dataset**: TCGA-HNSC Oral Cavity Sub-Cohort (`n = 240` RNA-seq profiles from `223` unique patients: `224` tumours, `16` paired solid tissue normals)  
**Purpose**: Reference methodology and quality-control summary for manuscript preparation (*Materials and Methods*, *Results*, and *Limitations*)

---

## Table of Contents

1. [Cohort Overview & Summary Metrics](#1-cohort-overview--summary-metrics)
2. [Preprocessing Workflow](#2-preprocessing-workflow)
3. [Data Acquisition & Sample Composition](#3-data-acquisition--sample-composition)
4. [Sequencing Depth & Low-Count Gene Filtering](#4-sequencing-depth--low-count-gene-filtering)
5. [Expression Normalisation & Dual-Matrix Design](#5-expression-normalisation--dual-matrix-design)
6. [Batch Effect Assessment](#6-batch-effect-assessment)
7. [Outlier Detection, Hierarchical Clustering, and PCA](#7-outlier-detection-hierarchical-clustering-and-pca)
8. [Cohort Reporting Notes & Limitations](#8-cohort-reporting-notes--limitations)
9. [Draft Manuscript Methods Text](#9-draft-manuscript-methods-text)
10. [QC Figures & Key References](#10-qc-figures--key-references)

---

## 1. Cohort Overview & Summary Metrics

RNA-sequencing gene count data and curated clinical metadata for the TCGA-HNSC oral cavity (OSCC) sub-cohort were subjected to standardised quality control, low-count filtering, batch diagnostics, and variance-stabilising normalisation prior to pathway scoring, differential expression, survival modelling, immune deconvolution, and pharmacogenomic analyses.

| Preprocessing Step | Rule / Method | Cohort Result |
|---|---|---|
| **Initial Gene Universe** | GDC STAR-Counts (protein-coding HGNC symbols) | `19,938` genes × `240` RNA-seq profiles (`0` missing values) |
| **Cohort Composition** | TCGA primary tumour vs. solid tissue normal | `224` tumour profiles (`223` patients) + `16` paired normals |
| **Library Depth QC** | Total mapped protein-coding reads per sample | `22.93M – 90.12M` reads (median `52.67M`; `0` excluded) |
| **Low-Count Gene Filter** | `≥ 10` raw counts in `≥ 10%` of samples (`≥ 24` samples) | `16,591` genes retained (`83.21%`); `3,347` removed (`16.79%`) |
| **Batch Effect Evaluation** | One-way ANOVA $R^2$ on PC1 (`Center`, `TSS`, `Plate`) | No batch correction applied; raw integer counts preserved |
| **Normalisation** | `DESeq2` blind Variance-Stabilizing Transformation (`VST`) | `16,591 × 240` matrix; VST range `4.22 – 23.52` (median `9.55`) |
| **Outlier Screening** | Mean pairwise Euclidean distance `> mean + 3 SD` (`221.50`) | `3` samples flagged for sensitivity review (`0` excluded) |
| **Global Variance Structure** | PCA across all `16,591` VST genes | PC1: `12.89%`, PC2: `9.60%`, PC3: `8.32%` (Top 10 PCs: `53.66%`) |

---

## 2. Preprocessing Workflow

```text
┌─────────────────────────────────────────────────────────────────────────┐
│ 1. Input Cohort & Clinical Alignment                                    │
│    • 19,938 protein-coding genes x 240 TCGA-HNSC oral cavity profiles   │
│    • 224 tumour profiles (223 unique patients) + 16 paired normals      │
└────────────────────────────────────┬────────────────────────────────────┘
                                     ▼
┌─────────────────────────────────────────────────────────────────────────┐
│ 2. Sequencing Depth Quality Control                                     │
│    • Library sizes: 22.93M - 90.12M reads (median 52.67M)               │
│    • All 240 profiles passed minimum depth criteria (0 excluded)        │
└────────────────────────────────────┬────────────────────────────────────┘
                                     ▼
┌─────────────────────────────────────────────────────────────────────────┐
│ 3. Low-Count Gene Filtering                                             │
│    • Threshold: >= 10 raw counts in >= 10% of samples (>= 24 profiles)  │
│    • Retained: 16,591 genes (83.21%) | Excluded: 3,347 genes (16.79%)   │
└────────────────────────────────────┬────────────────────────────────────┘
                                     ▼
┌─────────────────────────────────────────────────────────────────────────┐
│ 4. Normalisation & Dual-Matrix Output                                   │
│    • Unmodified integer counts retained for DESeq2 GLM modelling        │
│    • Blind DESeq2 VST (range 4.22 - 23.52) generated for GSVA, PCA,     │
│      clustering, correlation, and Cox survival analyses                 │
└────────────────────────────────────┬────────────────────────────────────┘
                                     ▼
┌─────────────────────────────────────────────────────────────────────────┐
│ 5. Technical Batch & Outlier Audit                                      │
│    • Single sequencing centre (UNC, Center 07); ComBat-seq omitted to   │
│      avoid overfitting 80 sparse TSS-plate strata and preserve counts   │
│    • 3 samples flagged (> mean + 3 SD Euclidean distance = 221.50) and  │
│      retained after confirming adequate depth (45.87M - 70.85M reads)  │
└─────────────────────────────────────────────────────────────────────────┘
```

---

## 3. Data Acquisition & Sample Composition

* **Expression Data**: Raw STAR-Counts (`augmented_star_gene_counts.tsv`) from the Genomic Data Commons (GDC) TCGA-HNSC oral cavity subset were pre-curated to **`19,938` unique HGNC protein-coding gene symbols** across **`240` RNA-seq profiles** (`0` missing entries).
* **Sample Composition**:
  * **Tumour Tissue (`n = 224` profiles from `223` unique patients)**: `220` standard frozen primary tumour vials (`01A`) and `4` vial-`01B` primary tumour samples.
  * **Adjacent Solid Tissue Normal (`n = 16` profiles from `16` unique patients)**: `11A` normal mucosa samples, each paired with a corresponding tumour sample in the cohort.
* **Downstream Cohort Subsets**:
  * **Normalisation, QC, & Pathway Scoring**: All `240` profiles (`224` tumour + `16` normal).
  * **Differential Expression, Immune Deconvolution, & Drug Sensitivity**: Tumour-only subset (`n = 224` profiles: `112` NRF2-High vs. `112` NRF2-Low).
  * **Overall Survival Analysis**: Deduplicated to `1` tumour profile per unique patient (`n = 223`) and restricted to patients with positive follow-up duration (`n = 222` patients; `98` deaths, `124` censored).

---

## 4. Sequencing Depth & Low-Count Gene Filtering

### 4.1 Library Size Assessment
Per-sample total mapped protein-coding read counts ranged from **`22.93M` to `90.12M` reads**:
* **Full cohort (`n = 240`)**: median `52.67M` reads (mean `53.24M`).
* **Tumour profiles (`n = 224`)**: median `52.51M` reads.
* **Normal profiles (`n = 16`)**: median `59.81M` reads.

Because all profiles substantially exceeded standard bulk RNA-seq depth thresholds (`10M–15M` reads), no samples were removed for low sequencing depth.

### 4.2 Low-Count Gene Filtering
To eliminate unexpressed or stochastically noisy transcripts prior to statistical modelling, genes were required to achieve **$\ge 10$ raw counts in $\ge 10\%$ of samples ($\ge 24$ of `240` profiles)**:
* **Retained**: **`16,591` protein-coding genes (`83.21%`)**
* **Removed**: **`3,347` low-abundance genes (`16.79%`)**

This prevalence filter stabilises negative binomial dispersion estimates and improves Benjamini-Hochberg false discovery rate (FDR) power while remaining permissive enough to preserve genes expressed in specific molecular or histological subpopulations.

---

## 5. Expression Normalisation & Dual-Matrix Design

To satisfy the distinct statistical assumptions of downstream methods, two parallel matrices were generated from the `16,591`-gene dataset:

1. **Filtered Integer Count Matrix (for Differential Expression)**:
   * Exact, unmodified raw integer counts were preserved for `DESeq2` negative binomial Generalized Linear Model (GLM) testing, allowing internal median-of-ratios size factor estimation and empirical Bayes dispersion shrinkage without upstream distortion.
2. **Blind Variance-Stabilizing Transformation (`VST`) Matrix (for Unsupervised & Pathway Analyses)**:
   * Computed via `DESeq2::vst(..., blind = TRUE)` so that dispersion estimation is agnostic to experimental labels (`~ 1` internally), preventing information leakage prior to PCA, clustering, and pathway classification.
   * VST removes count heteroscedasticity across the expression dynamic range, yielding homoscedastic continuous $\log_2$-scale values (**range: `4.2163 – 23.5197`, median `9.5451`**) used for GSVA/ssGSEA pathway scoring, PCA, hierarchical clustering, correlation analyses, and Cox proportional hazards regression.

---

## 6. Batch Effect Assessment

All `240` samples were sequenced at a **single TCGA Genome Characterization Center** (`Center 07`, University of North Carolina), eliminating cross-center platform heterogeneity. Potential batch structure across **Tissue Source Site (`TSS`, `22` levels)**, **Sequencing Plate (`Plate`, `19` levels)**, and their **interaction (`Batch_TSS_Plate`, `80` levels)** was quantified via one-way ANOVA ($R^2$) against the first principal component (`PC1`) of the `16,591`-gene VST matrix:

| Factor | Levels ($k$) | Degrees of Freedom ($k-1$) | Variance Explained on PC1 ($R^2$) |
|---|---|---|---|
| **Sequencing Center** | `1` (`07` UNC) | `0` | Constant (`0%`) |
| **Tissue Condition** (`Tumor` vs. `Normal`) | `2` | `1` | `0.1017` (`10.2%`) |
| **Tissue Source Site (`TSS`)** | `22` | `21` | `0.1081` (`10.8%`) |
| **Sequencing Plate (`Plate`)** | `19` | `18` | `0.1561` (`15.6%`) |
| **Combined `Batch_TSS_Plate`** | `80` | `79` | `0.3757` (`37.6%`) |

### Rationale for Omitting Statistical Batch Removal (`ComBat-seq`)
Although the combined `Batch_TSS_Plate` interaction yielded $R^2 = 0.3757$ on PC1, this value is inflated by **high dimensionality (`79` degrees of freedom across `240` samples)**, averaging only `3` samples per stratum with many singleton or tumour-only batches. Applying empirical Bayes count adjustment (`ComBat-seq`) across `80` sparse strata risks overfitting, removing genuine biological/clinical variation correlated with recruiting center (e.g., regional tobacco exposure or stage mix), and altering integer count distributions before NRF2 stratification. Accordingly, **statistical batch correction was intentionally omitted**, and unmodified counts were retained.

---

## 7. Outlier Detection, Hierarchical Clustering, and PCA

* **Principal Component Analysis (PCA)**: Across all `16,591` filtered VST genes, the first three components accounted for **`12.89%` (PC1)**, **`9.60%` (PC2)**, and **`8.32%` (PC3)** of total variance (`53.66%` cumulative across PC1–PC10).
* **Hierarchical Clustering & Distance Screening**: Pairwise sample-to-sample Euclidean distances were computed in `16,591`-gene VST space and clustered using Ward's minimum-variance method (`ward.D2`). Using an upper threshold of $\text{mean} + 3\text{ SD}$ (`168.12 + 3 × 17.79 = 221.50`), **`3` samples** exceeded the distance cutoff:
  * `TCGA-F7-A624` (`Tumor`, `Stage II`, `54.47M` reads, mean distance `227.15`)
  * `TCGA-CV-6933` (`Solid_Tissue_Normal`, `Stage III`, `70.85M` reads, mean distance `236.07`)
  * `TCGA-CV-6939` (`Solid_Tissue_Normal`, `Stage IVA`, `45.87M` reads, mean distance `246.20`)
* **Retention Decision**: All `3` flagged samples had high sequencing depth (`45.87M–70.85M` reads), and two were adjacent normal tissues (`2/16`) whose large mean Euclidean distance reflects biological separation from the `93.3%`-tumour cohort rather than technical failure. All `3` samples were therefore **flagged (`outlier_flag = TRUE`) and retained** rather than excluded.

---

## 8. Cohort Reporting Notes & Limitations

When reporting cohort numbers and clinical characteristics in the manuscript, please note the following verified characteristics of the TCGA-HNSC oral cavity dataset:

1. **Profile vs. Patient Count (`240` Profiles / `224` Tumours / `223` Unique Patients)**:
   * One patient (`TCGA-UF-A71A`) has two tumour RNA-seq files (`224` tumour profiles from `223` unique patients). Patient-level survival analyses deduplicated to `1` profile per patient (`n = 223`) and excluded `1` patient (`TCGA-CQ-A4CA`) lacking follow-up duration, yielding **`n = 222` survival patients** (`98` events, `124` censored).
2. **TCGA Biospecimen & Clinical Heterogeneity in the `224`-Tumour Set**:
   * **Preservation vial**: `220` frozen (`01A`) and `4` non-standard/FFPE-type vial (`01B`: `TCGA-CV-A6K0`, `TCGA-BA-4077`, `TCGA-QK-A8Z9`, `TCGA-CV-A6JO`).
   * **Tumor classification**: `219` annotated as `primary`, `2` as `recurrence` (`TCGA-CN-4736`, `TCGA-DQ-5625`), `1` as `Prior primary` (`TCGA-HD-8635`, `Stage 0`—also contributes `1` paired normal), `1` as `Subsequent Primary` (`TCGA-DQ-7594`), and `1` as `Synchronous primary` (`TCGA-CQ-7063`).
   * **Missing clinical covariates**: AJCC pathologic stage is unavailable for `25` tumour profiles, age at diagnosis/index for `1` (`TCGA-CQ-A4CA`), and smoking status/duration is unreported or unspecified for `4`.
   * **Unrecorded variables in the cleaned clinical table**: Anatomical subsite (`C02–C06`) was applied upstream prior to matrix export, and HPV status and treatment regimen variables are not present in this cleaned metadata table (histologic grade and days to last follow-up were merged for survival modelling).

---

## 9. Draft Manuscript Methods Text

> **Data Acquisition, Quality Control, and Preprocessing**  
> Bulk RNA-sequencing STAR-Counts and clinical metadata for the TCGA-HNSC oral cavity squamous cell carcinoma (OSCC) sub-cohort were retrieved from the Genomic Data Commons (GDC), comprising `240` RNA-seq profiles (`224` tumour samples from `223` unique patients and `16` paired adjacent normal tissue samples) across `19,938` unique protein-coding genes. All samples were sequenced at a single TCGA center (University of North Carolina, Center 07), and library sizes ranged from `22.93` to `90.12` million mapped protein-coding reads (median `52.67` million); no samples were excluded for low sequencing depth. Genes with low expression were filtered out by retaining only transcripts with `≥ 10` raw counts in at least `10%` of samples (`≥ 24` profiles), resulting in `16,591` genes (`83.21%`) for downstream analysis. Unmodified integer counts were preserved for negative binomial differential expression modelling in `DESeq2`, while a blind Variance-Stabilizing Transformation (`DESeq2::vst`, `blind = TRUE`) was generated for unsupervised principal component analysis (PCA), Ward.D2 hierarchical clustering, pathway activity scoring (GSVA/ssGSEA), and survival modelling. Evaluation of technical covariates against PC1 via one-way ANOVA indicated modest variance attributable to tissue source site ($R^2 = 0.108$) and plate ($R^2 = 0.156$); statistical batch removal (`ComBat-seq`) was omitted to avoid overfitting across `80` sparse source-site–by–plate strata and to preserve unmodified counts. Sample-to-sample Euclidean distance screening in `16,591`-gene VST space identified three profiles (`1` tumour, `2` normal) exceeding `mean + 3 SD` (`221.50`), all of which showed high sequencing depth (`45.87M–70.85M` reads) and were retained following QC verification. For overall survival analyses, tumour profiles were deduplicated to one record per patient (`n = 223`) and restricted to patients with documented positive follow-up (`n = 222`).

---

## 10. QC Figures & Key References

### Quality Control Figures (Available for Supplementary Material)
* **Library Sizes**: [`01_preprocessing_library_sizes.pdf`](file:///c:/Users/dipak/Desktop/Riku/NyberMan/KEAP1_NRF2_OSCC_Project/06_figures/01_preprocessing_library_sizes.pdf)
* **Gene Filtering Summary**: [`gene_filtering_summary.png`](file:///c:/Users/dipak/Desktop/Riku/NyberMan/KEAP1_NRF2_OSCC_Project/02_qc/gene_filtering_summary.png)
* **PCA by Tissue Condition & Scree Plot**: [`01_preprocessing_PCA_final.pdf`](file:///c:/Users/dipak/Desktop/Riku/NyberMan/KEAP1_NRF2_OSCC_Project/06_figures/01_preprocessing_PCA_final.pdf)
* **PCA by Batch Factors (TSS & Plate)**: [`01_preprocessing_PCA_batch_factors.pdf`](file:///c:/Users/dipak/Desktop/Riku/NyberMan/KEAP1_NRF2_OSCC_Project/06_figures/01_preprocessing_PCA_batch_factors.pdf)
* **Sample-Sample Distance Heatmap**: [`01_preprocessing_sample_distance_heatmap.pdf`](file:///c:/Users/dipak/Desktop/Riku/NyberMan/KEAP1_NRF2_OSCC_Project/06_figures/01_preprocessing_sample_distance_heatmap.pdf)
* **Hierarchical Clustering Dendrogram (Ward.D2)**: [`01_preprocessing_dendrogram.pdf`](file:///c:/Users/dipak/Desktop/Riku/NyberMan/KEAP1_NRF2_OSCC_Project/06_figures/01_preprocessing_dendrogram.pdf)

### Key Methodological Citations
1. **DESeq2 & VST Normalisation**: Love, M. I., Huber, W., & Anders, S. (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology*, 15(12), 550. [doi:10.1186/s13059-014-0550-8](https://doi.org/10.1186/s13059-014-0550-8)
2. **TCGA-HNSC Cohort**: Cancer Genome Atlas Network. (2015). Comprehensive genomic characterization of head and neck squamous cell carcinomas. *Nature*, 517(7536), 576–582. [doi:10.1038/nature14129](https://doi.org/10.1038/nature14129)

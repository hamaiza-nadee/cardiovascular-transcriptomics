# Exploratory Transcriptomic Reanalysis of Recurrent Cardiovascular Events Following Acute Myocardial Infarction

## Project overview

This project investigates differences in peripheral blood gene-expression profiles between patients with and without recurrent cardiovascular events following acute myocardial infarction (AMI).

Using the publicly available **GSE48060** dataset, I performed an exploratory reanalysis of Affymetrix microarray expression data in R, focusing on differential expression, probe annotation, multiple-testing correction, and data visualisation.

The project combines clinical interest in cardiovascular disease with computational analysis of transcriptomic data.

## Research question

Do peripheral blood transcriptomic profiles differ between patients who experienced recurrent cardiovascular events following AMI and those who did not?

## Dataset

- **GEO accession:** [GSE48060](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE48060)
- **Platform:** Affymetrix Human Genome U133 Plus 2.0 Array (GPL570)
- **Original sample set:** 52 samples
- **AMI subset analysed:** 31 patients
  - 5 recurrent-event patients
  - 26 patients without recorded recurrent events
- **Tissue:** Peripheral blood

The analysis used the processed expression matrix and corresponding GEO metadata.

## Reproducing the analysis

### 1. Set up the R environment

The analysis was performed in R 4.4.2. Install the required packages:

```r
install.packages(c("ggplot2", "ggrepel", "dplyr"))

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

BiocManager::install(c(
  "GEOquery",
  "Biobase",
  "limma",
  "AnnotationDbi",
  "hgu133plus2.db"
))
```

### 2. Retrieve the GEO dataset

```r
dir.create("data", showWarnings = FALSE)

library(GEOquery)

gse <- getGEO("GSE48060", GSEMatrix = TRUE)
eset <- gse[[1]]

saveRDS(eset, "data/GSE48060_eset.rds")
```

### 3. Run the analysis scripts

Run these scripts in order from the repository root:

```r
source("scripts/01_data_preparation.R")
source("scripts/02_differential_expression.R")
source("scripts/03_probe_annotation.R")
source("scripts/04_visualisation.R")
```

The scripts generate analysis-ready objects, result tables, and visualisations in the `results/` directory.

The raw input and intermediate RDS files are excluded from this public repository and must be generated locally.

## Analysis workflow

1. **Data preparation:** Retrieved the processed expression matrix and metadata, selected AMI samples, and checked sample alignment and missing values.
2. **Differential expression:** Applied the `limma` linear modelling framework with empirical Bayes moderation to compare recurrent-event and non-recurrent groups.
3. **Multiple-testing correction:** Applied the Benjamini–Hochberg procedure to control the false discovery rate.
4. **Probe annotation:** Annotated Affymetrix probe sets using `hgu133plus2.db` and separated single-symbol, multiple-symbol, and unannotated probes.
5. **Exploratory candidate selection:** Identified probes with raw p < 0.05 and absolute log2 fold change ≥ log2(1.2).
6. **Visualisation:** Generated principal component analysis (PCA), a volcano plot, and a heatmap of the top 30 single-symbol exploratory candidates.

## Key findings

| Analysis measure | Result |
|---|---:|
| AMI samples analysed | 31 |
| Recurrent-event group | 5 |
| Non-recurrent group | 26 |
| Probes with raw p < 0.05 | 2,363 |
| Probes with adjusted p < 0.05 | 0 |
| Probes with absolute log2 fold change ≥ log2(1.2) | 3,180 |
| Exploratory candidate probes meeting both raw-p and fold-change criteria | 1,126 |

The exploratory candidate set comprised:

- 911 probes with a single gene-symbol annotation
- 28 probes with multiple gene-symbol annotations
- 187 probes without an assigned gene symbol

**No probe sets met the Benjamini–Hochberg adjusted p-value threshold of 0.05.** Therefore, the nominal candidates should not be interpreted as statistically confirmed differentially expressed genes or validated biomarkers.

## Visualisations

### Principal component analysis

PCA of the 31 AMI samples showed substantial overlap between the clinical groups, without clear separation.

![PCA of AMI samples](results/figures/PCA_AMI_groups.png)

### Volcano plot

The volcano plot displays raw p-values and log2 fold changes. Exploratory candidates are distinguished from probes that do not meet the nominal p-value and fold-change criteria.

![Volcano plot](results/figures/volcano_plot.png)

### Exploratory candidate heatmap

The heatmap displays row-scaled expression values for the top 30 single-symbol candidate probes, selected by raw p-value.

![Top 30 candidate heatmap](results/figures/top30_candidate_heatmap.png)

## Repository structure

```text
├── data/                  # Excluded from Git; obtain from GEO
├── scripts/
│   ├── 01_data_preparation.R
│   ├── 02_differential_expression.R
│   ├── 03_probe_annotation.R
│   └── 04_visualisation.R
├── results/
│   ├── figures/
│   └── tables/
├── docs/
├── references/
├── .gitignore
└── README.md
```

## Limitations

- The recurrent-event group contains only five patients, limiting statistical power and making estimates potentially unstable.
- The analysis includes 26 patients without recorded recurrent events, whereas the original publication's recurrent-event comparison used five recurrent-event and 22 event-free patients. This is therefore an exploratory reanalysis, not an exact replication of the original comparison.
- The original outcome was a composite of cardiovascular events rather than a single clinical endpoint.
- No probe sets passed the adjusted p-value threshold of 0.05.
- Nominal candidate selection is exploratory and requires independent validation.
- Microarray probe annotation can be ambiguous, including multiple-symbol mappings and potential cross-hybridisation.
- Peripheral blood expression profiles do not directly represent gene expression in myocardial tissue.
- The analysis does not establish causality or identify clinically validated predictive biomarkers.

## Tools and packages

- R
- Bioconductor
- `limma`
- `Biobase`
- `AnnotationDbi`
- `hgu133plus2.db`
- `ggplot2`
- `dplyr`

## Data source and acknowledgement

The dataset was obtained from the NCBI Gene Expression Omnibus (GEO), accession **GSE48060**.

The original study is:

Suresh et al. (2014). *Transcriptome from circulating cells suggests dysregulated pathways associated with long-term recurrent events following first-time myocardial infarction.* Journal of Molecular and Cellular Cardiology.

DOI: [10.1016/j.yjmcc.2014.04.017](https://doi.org/10.1016/j.yjmcc.2014.04.017)

This repository presents an independent exploratory reanalysis of publicly available data. It does not reproduce all analyses from the original publication.
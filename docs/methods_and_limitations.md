# Methods and Limitations

## 1. Study objective

This project conducted an exploratory transcriptomic reanalysis of publicly available peripheral blood gene-expression data to investigate differences between patients with and without recurrent cardiovascular events following acute myocardial infarction (AMI).

The analysis focused on differential expression, probe annotation, exploratory candidate identification, and visual assessment of expression patterns.

## 2. Dataset and sample selection

The analysis used the Gene Expression Omnibus (GEO) dataset GSE48060, generated using the Affymetrix Human Genome U133 Plus 2.0 microarray platform (GPL570).

The original dataset contained 52 samples:

- 31 AMI patient samples.
- 21 normal control samples.

Only the AMI patients were included in the recurrent-event comparison.

The selected AMI cohort comprised:

- 5 patients with recurrent events.
- 26 patients without recorded recurrent events.

The expression matrix contained 54,675 probe sets. Sample identifiers were matched against GEO metadata to ensure correct sample ordering. Missing expression values and sample alignment were checked before analysis.

## 3. Differential expression analysis

Differential expression analysis was performed using the Bioconductor package `limma`.

A linear model was fitted for each probe set using the clinical group as the explanatory variable:

`expression ~ group`

The non-recurrent group was used as the reference category.

The `lmFit()` function fitted the linear models, followed by `eBayes()` to apply empirical Bayes moderation of the standard errors.

Differential-expression results were extracted using `topTable()`, with Benjamini–Hochberg adjustment for multiple testing.

The contrast of interest was recurrent events versus no recurrence.

A positive log2 fold change indicates relatively higher expression in the recurrent-event group, while a negative value indicates relatively lower expression.

## 4. Statistical findings

The analysis identified:

- 2,363 probe sets with nominal p-values below 0.05.
- Zero probe sets with Benjamini–Hochberg adjusted p-values below 0.05.
- 3,180 probe sets with absolute log2 fold change greater than or equal to log2(1.2).

The absence of FDR-significant probe sets indicates that no differential-expression findings met the selected multiple-testing-adjusted significance threshold.

Given the small recurrent-event group, these results should be interpreted cautiously. The analysis may have limited power to detect differences after correction for testing thousands of probe sets.

## 5. Probe annotation

Probe sets were annotated using the Bioconductor annotation package `hgu133plus2.db`, with `AnnotationDbi` used to retrieve gene symbols and gene names.

The annotation process identified:

- 43,122 probe sets with a single gene-symbol mapping.
- 1,528 probe sets with multiple gene-symbol mappings.
- 10,025 probe sets without an assigned gene symbol.

Probe annotation is not equivalent to definitive gene identification. Multiple mappings and potential cross-hybridisation can complicate biological interpretation.

## 6. Exploratory candidate selection

An exploratory candidate set was defined using two criteria:

- Raw p-value below 0.05.
- Absolute log2 fold change greater than or equal to log2(1.2).

This identified 1,126 candidate probe sets:

- 911 with a single gene-symbol mapping.
- 28 with multiple gene-symbol mappings.
- 187 without an assigned gene symbol.

These candidates were selected using nominal statistical significance and an effect-size threshold. They did not pass the FDR-adjusted significance threshold.

Therefore, they should be treated as hypothesis-generating observations rather than confirmed differentially expressed genes.

## 7. Data visualisation

### Principal component analysis

PCA was performed on the AMI expression matrix after transposing it so that samples represented observations and probe sets represented variables.

The analysis used centring without variance scaling.

PC1 explained approximately 29.87% of the variance, while PC2 explained approximately 13.59%, accounting for 43.46% combined.

The PCA plot showed substantial overlap between recurrent-event and non-recurrent groups, without clear separation.

### Volcano plot

The volcano plot displayed log2 fold changes against negative log10-transformed raw p-values.

Probe sets were categorised as:

- FDR significant.
- Exploratory candidates.
- Not significant.

No probe sets were classified as FDR significant.

### Candidate heatmap

A heatmap was generated using the top 30 single-symbol exploratory candidate probe sets ranked by raw p-value.

Expression values were scaled across samples for each probe set using row-wise Z-score transformation.

The heatmap was used for descriptive visual assessment, not independent confirmation of differential expression.

## 8. Limitations

### Small recurrent-event group

Only five patients were included in the recurrent-event group. This substantially limits statistical power and makes effect estimates potentially unstable.

### Difference from the original comparison

The original publication's recurrent-event comparison used five recurrent-event and 22 event-free patients. The current analysis included five recurrent-event and 26 patients without recorded recurrent events.

The current work is therefore an exploratory reanalysis rather than an exact replication. The four additional patients have not been assumed to have complete follow-up or identical outcome ascertainment.

### Multiple testing

No probe sets passed the Benjamini–Hochberg adjusted p-value threshold of 0.05. Nominal p-values should not be interpreted as definitive evidence.

### Composite clinical outcome

The original study used a composite recurrent-event outcome. Different cardiovascular events may have distinct biological mechanisms, which cannot be separated in this analysis.

### Probe annotation

Affymetrix probe sets may map to multiple genes or lack a gene-symbol annotation. Probe-level findings require cautious interpretation.

### Peripheral blood versus cardiac tissue

The dataset represents peripheral blood expression profiles. These cannot be assumed to reflect gene-expression changes within myocardial tissue or specific cardiac cell populations.

### Lack of independent validation

No independent cohort, experimental validation, or functional follow-up was performed in this project.

Consequently, the findings cannot establish causal mechanisms, validated biomarkers, or clinical predictive utility.

## 9. Interpretation

This reanalysis demonstrates an exploratory computational workflow for investigating peripheral blood transcriptomic data following AMI.

Although nominal candidate probe sets were identified, none met the FDR-adjusted significance threshold. The substantial overlap observed in PCA further indicates that the two clinical groups were not clearly separated by the first two principal components.

The results highlight the challenges of interpreting high-dimensional transcriptomic data with a very small clinical subgroup and support the need for larger cohorts and independent validation.
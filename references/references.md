# References

## 1. Dataset

NCBI Gene Expression Omnibus (GEO). **GSE48060: Transcriptome from circulating cells associated with long-term recurrent events following first-time myocardial infarction.**

- Accession: [GSE48060](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE48060)
- Platform: [GPL570 — Affymetrix Human Genome U133 Plus 2.0 Array](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL570)

## 2. Original research study

Suresh, R., Li, X., Chiriac, A., Goel, K., Terzic, A., Perez-Terzic, C., & Nelson, T. J. (2014). Transcriptome from circulating cells suggests dysregulated pathways associated with long-term recurrent events following first-time myocardial infarction. *Journal of Molecular and Cellular Cardiology, 74*, 13–21.

- DOI: [10.1016/j.yjmcc.2014.04.017](https://doi.org/10.1016/j.yjmcc.2014.04.017)
- PMID: [24801707](https://pubmed.ncbi.nlm.nih.gov/24801707/)
- Full text: [PMC4115027](https://pmc.ncbi.nlm.nih.gov/articles/PMC4115027/)

## 3. Statistical analysis

Ritchie, M. E., et al. (2015). limma powers differential expression analyses for RNA-sequencing and microarray studies. *Nucleic Acids Research, 43*(7), e47.

- DOI: [10.1093/nar/gkv007](https://doi.org/10.1093/nar/gkv007)

## 4. Software and packages

The analysis was performed using:

- R version 4.4.2.
- Windows 11 (64-bit).
- limma 3.62.2 — differential expression analysis.
- Biobase 2.66.0 — expression-set data handling.
- AnnotationDbi 1.68.0 and hgu133plus2.db 3.13.0 — microarray probe annotation.
- ggplot2 4.0.3 and ggrepel 0.9.8 — data visualization.
- dplyr 1.2.1 — data manipulation.
- BiocGenerics 0.52.0, IRanges 2.40.1 and S4Vectors 0.44.0 — supporting Bioconductor packages.

Additional package versions are available through the R `sessionInfo()` output.
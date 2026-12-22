
# ============================================================
# GSE48060: Data Preparation
# Exploratory analysis of recurrent cardiovascular events
# following acute myocardial infarction
# ============================================================

# Load required package
library(Biobase)

# 1. Load saved GEO expression set
eset <- readRDS("data/GSE48060_eset.rds")

# 2. Extract expression matrix and sample metadata
expr <- exprs(eset)
metadata <- pData(eset)

# 3. Check dataset dimensions
dim(expr)
dim(metadata)

# 4. Identify AMI patients
ami_metadata <- metadata[
  metadata[["disease status:ch1"]] %in% c(
    "patient with recurrent events",
    "patient without recurrent events"
  ),
  ,
  drop = FALSE
]

# 5. Match metadata order to expression matrix
sample_order <- match(
  ami_metadata$geo_accession,
  colnames(expr)
)

stopifnot(!anyNA(sample_order))

ami_expr <- expr[, sample_order, drop = FALSE]

# 6. Define recurrence groups
group <- factor(
  ami_metadata[["disease status:ch1"]],
  levels = c(
    "patient without recurrent events",
    "patient with recurrent events"
  ),
  labels = c("No recurrence", "Recurrent events")
)

# 7. Verify sample alignment and group sizes
stopifnot(
  identical(colnames(ami_expr), ami_metadata$geo_accession)
)

table(group)
dim(ami_expr)

# 8. Check missing values
sum(is.na(ami_expr))

# 9. Save analysis-ready objects
saveRDS(ami_expr, "data/AMI_expression.rds")
saveRDS(ami_metadata, "data/AMI_metadata.rds")
saveRDS(group, "data/AMI_group.rds")


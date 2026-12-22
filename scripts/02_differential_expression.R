
# ============================================================
# GSE48060: Differential Expression Analysis
# Recurrent vs non-recurrent events following AMI
# ============================================================

# Load required packages
library(limma)

# Load prepared AMI data
ami_expr <- readRDS("data/AMI_expression.rds")
group <- readRDS("data/AMI_group.rds")

# Confirm data dimensions and group sizes
stopifnot(
  ncol(ami_expr) == length(group),
  identical(
    colnames(ami_expr),
    names(group)
  ) || length(group) == ncol(ami_expr)
)

print(dim(ami_expr))
print(table(group))

# Set the reference group
group <- relevel(group, ref = "No recurrence")

# Create the study design
design <- model.matrix(~ group)

# Fit linear models
fit <- lmFit(ami_expr, design)

# Empirical Bayes moderation
fit_ebayes <- eBayes(fit)

# Extract differential-expression results
results <- topTable(
  fit_ebayes,
  coef = "groupRecurrent events",
  number = Inf,
  adjust.method = "BH",
  sort.by = "P"
)

# Inspect results
print(dim(results))
print(head(results, 15))

# Summarise statistical findings
cat(
  "Probes with raw P < 0.05:",
  sum(results$P.Value < 0.05, na.rm = TRUE),
  "\n"
)

cat(
  "Probes with adjusted P < 0.05:",
  sum(results$adj.P.Val < 0.05, na.rm = TRUE),
  "\n"
)

cat(
  "Probes with absolute logFC >= log2(1.2):",
  sum(abs(results$logFC) >= log2(1.2), na.rm = TRUE),
  "\n"
)

# Save differential-expression results
dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)

write.csv(
  results,
  "results/tables/differential_expression.csv",
  row.names = TRUE
)

saveRDS(
  results,
  "results/tables/differential_expression.rds"
)

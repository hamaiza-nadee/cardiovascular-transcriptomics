
# ============================================================
# GSE48060: Probe Annotation and Candidate Selection
# ============================================================

library(AnnotationDbi)
library(hgu133plus2.db)
library(dplyr)

# Load differential-expression results
results <- readRDS(
  "results/tables/differential_expression.rds"
)

# Retrieve probe annotations
annotation <- AnnotationDbi::select(
  hgu133plus2.db,
  keys = rownames(results),
  keytype = "PROBEID",
  columns = c("SYMBOL", "GENENAME")
)

# Remove duplicate annotation rows
annotation_unique <- annotation %>%
  distinct(PROBEID, SYMBOL, GENENAME)

# Combine multiple gene-symbol mappings into one row per probe
annotation_summary <- annotation_unique %>%
  group_by(PROBEID) %>%
  summarise(
    SYMBOLS = paste(
      sort(unique(na.omit(SYMBOL))),
      collapse = "; "
    ),
    GENENAMES = paste(
      sort(unique(na.omit(GENENAME))),
      collapse = "; "
    ),
    n_symbols = n_distinct(SYMBOL, na.rm = TRUE),
    .groups = "drop"
  )

# Replace empty annotation strings with NA
annotation_summary$SYMBOLS[
  annotation_summary$SYMBOLS == ""
] <- NA

annotation_summary$GENENAMES[
  annotation_summary$GENENAMES == ""
] <- NA

# Join annotations to differential-expression results
results_df <- data.frame(
  PROBEID = rownames(results),
  results,
  row.names = NULL
)

results_annotated <- left_join(
  results_df,
  annotation_summary,
  by = "PROBEID"
)

# Check annotation dimensions
print(dim(results_annotated))
print(table(
  ifelse(
    is.na(results_annotated$SYMBOLS),
    "No symbol",
    ifelse(
      results_annotated$n_symbols > 1,
      "Multiple symbols",
      "Single symbol"
    )
  )
))

# Select exploratory candidates
candidate_genes <- results_annotated %>%
  filter(
    P.Value < 0.05,
    abs(logFC) >= log2(1.2)
  ) %>%
  arrange(P.Value)

# Separate candidates by annotation status
candidates_single_symbol <- candidate_genes %>%
  filter(!is.na(SYMBOLS), n_symbols == 1)

candidates_multiple_symbols <- candidate_genes %>%
  filter(!is.na(SYMBOLS), n_symbols > 1)

candidates_unannotated <- candidate_genes %>%
  filter(is.na(SYMBOLS))

# Summarise candidate counts
cat("Total exploratory candidate probes:",
    nrow(candidate_genes), "\n")

cat("Single-symbol probes:",
    nrow(candidates_single_symbol), "\n")

cat("Multiple-symbol probes:",
    nrow(candidates_multiple_symbols), "\n")

cat("Unannotated probes:",
    nrow(candidates_unannotated), "\n")

# Save annotation and candidate tables
dir.create(
  "results/tables",
  recursive = TRUE,
  showWarnings = FALSE
)

write.csv(
  results_annotated,
  "results/tables/differential_expression_annotated.csv",
  row.names = FALSE
)

write.csv(
  candidate_genes,
  "results/tables/exploratory_candidates.csv",
  row.names = FALSE
)

write.csv(
  candidates_single_symbol,
  "results/tables/candidates_single_symbol.csv",
  row.names = FALSE
)

write.csv(
  candidates_multiple_symbols,
  "results/tables/candidates_multiple_symbols.csv",
  row.names = FALSE
)

write.csv(
  candidates_unannotated,
  "results/tables/candidates_unannotated.csv",
  row.names = FALSE
)

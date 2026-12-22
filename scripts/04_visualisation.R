
# ============================================================
# GSE48060: Data Visualisation
# Exploratory analysis of recurrent events following AMI
# ============================================================

library(ggplot2)
library(dplyr)
library(ggrepel)

# ------------------------------------------------------------
# 1. Load analysis data
# ------------------------------------------------------------

ami_expr <- readRDS("data/AMI_expression.rds")
group <- readRDS("data/AMI_group.rds")

results_annotated <- read.csv(
  "results/tables/differential_expression_annotated.csv"
)

candidates_single_symbol <- read.csv(
  "results/tables/candidates_single_symbol.csv"
)

# ------------------------------------------------------------
# 2. Principal Component Analysis (PCA)
# ------------------------------------------------------------

pca <- prcomp(
  t(ami_expr),
  center = TRUE,
  scale. = FALSE
)

variance <- (pca$sdev^2 / sum(pca$sdev^2)) * 100

pca_data <- data.frame(
  Sample = rownames(pca$x),
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2],
  Group = group
)

pca_plot <- ggplot(
  pca_data,
  aes(x = PC1, y = PC2, color = Group)
) +
  geom_point(size = 3, alpha = 0.85) +
  labs(
    title = "PCA of AMI Samples",
    subtitle = "GSE48060: recurrent vs non-recurrent events",
    x = paste0("PC1 (", round(variance[1], 2), "%)"),
    y = paste0("PC2 (", round(variance[2], 2), "%)"),
    color = "Clinical group"
  ) +
  theme_classic()

ggsave(
  "results/figures/PCA_AMI_groups.png",
  pca_plot,
  width = 8,
  height = 6,
  dpi = 300
)

# ------------------------------------------------------------
# 3. Volcano plot
# ------------------------------------------------------------

results_annotated$Category <- "Not significant"

results_annotated$Category[
  results_annotated$P.Value < 0.05 &
    abs(results_annotated$logFC) >= log2(1.2)
] <- "Exploratory candidate"

results_annotated$Category[
  results_annotated$adj.P.Val < 0.05
] <- "FDR significant"

results_annotated$Category <- factor(
  results_annotated$Category,
  levels = c(
    "Not significant",
    "Exploratory candidate",
    "FDR significant"
  )
)

volcano_plot <- ggplot(
  results_annotated,
  aes(x = logFC, y = -log10(P.Value), color = Category)
) +
  geom_point(alpha = 0.65, size = 1.2) +
  geom_vline(
    xintercept = c(-log2(1.2), log2(1.2)),
    linetype = "dashed"
  ) +
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed"
  ) +
  labs(
    title = "Volcano Plot: Recurrent vs Non-recurrent AMI",
    x = "Log2 Fold Change",
    y = "-Log10 Raw P-value",
    color = "Result category"
  ) +
  theme_classic()

ggsave(
  "results/figures/volcano_plot.png",
  volcano_plot,
  width = 8,
  height = 6,
  dpi = 300
)

# ------------------------------------------------------------
# 4. Heatmap of top 30 single-symbol candidates
# ------------------------------------------------------------

top30 <- candidates_single_symbol %>%
  arrange(P.Value) %>%
  slice_head(n = 30)

top30_expr <- ami_expr[
  top30$PROBEID,
  ,
  drop = FALSE
]

rownames(top30_expr) <- top30$SYMBOLS

heatmap_scaled <- t(scale(t(top30_expr)))

heatmap_data <- as.data.frame(as.table(heatmap_scaled))

colnames(heatmap_data) <- c(
  "Gene",
  "Sample",
  "Expression"
)

heatmap_data$Group <- rep(
  group,
  each = nrow(heatmap_scaled)
)

heatmap_data$Group <- factor(
  heatmap_data$Group,
  levels = c("No recurrence", "Recurrent events")
)

heatmap_plot <- ggplot(
  heatmap_data,
  aes(x = Sample, y = Gene, fill = Expression)
) +
  geom_tile() +
  facet_grid(
    ~ Group,
    scales = "free_x",
    space = "free_x"
  ) +
  labs(
    title = "Top 30 Exploratory Candidate Probes",
    subtitle = "Row-scaled expression across AMI samples",
    x = "Samples",
    y = "Gene symbol",
    fill = "Z-score"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(size = 7)
  )

ggsave(
  "results/figures/top30_candidate_heatmap.png",
  heatmap_plot,
  width = 12,
  height = 8,
  dpi = 300
)

# ------------------------------------------------------------
# 5. Completion check
# ------------------------------------------------------------

cat("Visualisation completed.\n")

print(
  file.exists(
    c(
      "results/figures/PCA_AMI_groups.png",
      "results/figures/volcano_plot.png",
      "results/figures/top30_candidate_heatmap.png"
    )
  )
)


file.exists(
  c(
    "results/figures/PCA_AMI_groups.png",
    "results/figures/volcano_plot.png",
    "results/figures/top30_candidate_heatmap.png"
  )
)

cat("Volcano condition:\n")
grep(
  "P.Value < 0.05",
  readLines("scripts/04_visualisation.R"),
  value = TRUE
)

cat("\nRepeated gene symbols in top 30:\n")
sum(duplicated(top30$SYMBOLS))


x <- readLines("scripts/04_visualisation.R")

grep(
  "Category|P.Value|logFC|adj.P.Val",
  x,
  value = TRUE
)




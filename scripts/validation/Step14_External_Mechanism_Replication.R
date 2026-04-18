.libPaths(c("./R_libs", .libPaths()))

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tibble)
  library(tidyr)
  library(ggrepel)
})

get_project_root <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) {
    script_path <- normalizePath(sub("^--file=", "", file_arg[1]))
    return(normalizePath(file.path(dirname(script_path), "..", "..")))
  }
  normalizePath(getwd())
}

setwd(get_project_root())

expr_path <- "./03_ProcessedData/GSE145467_exprSet.rds"
pdata_path <- "./03_ProcessedData/GSE145467_pdata.rds"
annot_path <- "./03_ProcessedData/GPL4133_annotation.csv"
results_dir <- "./04_Results/Restart_Analysis"
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

core_genes <- c(
  "GRN", "SORT1", "TNFRSF1A", "TLR4",
  "PIK3R1", "EGFR", "SRC", "AKT1",
  "CS", "ACO2", "CYCS",
  "CDC42", "ACTB", "RHOA"
)

cat("=== Step14: External mechanism replication in GSE145467 ===\n")
expr_mat <- readRDS(expr_path)
pdata <- readRDS(pdata_path)
annot <- read.csv(annot_path, check.names = FALSE)

pdata$Group <- case_when(
  grepl("impaired spermatogensis", pdata[["testis tissue:ch1"]], ignore.case = TRUE) ~ "iNOA_like",
  grepl("normal spermatogenesis", pdata[["testis tissue:ch1"]], ignore.case = TRUE) ~ "Normal",
  TRUE ~ "Other"
)
pdata <- subset(pdata, Group %in% c("Normal", "iNOA_like"))
pdata$Group <- factor(pdata$Group, levels = c("Normal", "iNOA_like"))

annot_map <- annot %>%
  transmute(
    ProbeID = as.character(ID),
    GeneSymbol = `Gene symbol`
  ) %>%
  filter(!is.na(GeneSymbol), GeneSymbol != "") %>%
  mutate(GeneSymbol = sub(" .*", "", GeneSymbol))

expr_df <- as.data.frame(expr_mat)
expr_df$ProbeID <- rownames(expr_df)

gene_expr <- inner_join(expr_df, annot_map, by = "ProbeID") %>%
  filter(GeneSymbol %in% core_genes) %>%
  select(-ProbeID) %>%
  group_by(GeneSymbol) %>%
  summarise(across(where(is.numeric), mean), .groups = "drop")

valid_genes <- intersect(core_genes, gene_expr$GeneSymbol)
cat("Valid genes recovered in GSE145467:\n")
print(valid_genes)

expr_core <- gene_expr %>%
  filter(GeneSymbol %in% valid_genes) %>%
  column_to_rownames("GeneSymbol") %>%
  as.matrix()

expr_long <- expr_core %>%
  t() %>%
  as.data.frame() %>%
  rownames_to_column("SampleID") %>%
  left_join(
    pdata %>%
      transmute(SampleID = geo_accession, Group),
    by = "SampleID"
  ) %>%
  pivot_longer(cols = all_of(valid_genes), names_to = "Gene", values_to = "Expression")

stats_tbl <- expr_long %>%
  group_by(Gene) %>%
  summarise(
    normal_mean = mean(Expression[Group == "Normal"], na.rm = TRUE),
    inoa_mean = mean(Expression[Group == "iNOA_like"], na.rm = TRUE),
    log2FC_proxy = inoa_mean - normal_mean,
    p_value = suppressWarnings(wilcox.test(Expression ~ Group)$p.value),
    .groups = "drop"
  ) %>%
  mutate(
    padj = p.adjust(p_value, method = "BH"),
    sig = ifelse(padj < 0.05, "FDR<0.05", "NS")
  ) %>%
  arrange(padj, p_value)

cat("\nGene-level replication summary:\n")
print(stats_tbl, row.names = FALSE)

expr_wide <- expr_long %>%
  select(SampleID, Group, Gene, Expression) %>%
  pivot_wider(names_from = Gene, values_from = Expression)

grn_sort1_cor <- cor.test(expr_wide$GRN, expr_wide$SORT1, method = "spearman")
pik3r1_cycs_cor <- cor.test(expr_wide$PIK3R1, expr_wide$CYCS, method = "spearman")

plot_stats <- stats_tbl %>%
  mutate(
    label = ifelse(padj < 0.1 | Gene %in% c("GRN", "SORT1", "PIK3R1", "CYCS", "CDC42", "EGFR"), Gene, "")
  )

p_box <- ggplot(expr_long, aes(x = Group, y = Expression, fill = Group)) +
  geom_boxplot(width = 0.58, alpha = 0.45, outlier.shape = NA, color = "black") +
  geom_jitter(aes(color = Group), width = 0.12, size = 1.8, alpha = 0.9) +
  facet_wrap(~Gene, scales = "free_y", ncol = 4) +
  scale_fill_manual(values = c("Normal" = "#4C78A8", "iNOA_like" = "#D64F4F")) +
  scale_color_manual(values = c("Normal" = "#4C78A8", "iNOA_like" = "#D64F4F")) +
  theme_bw(base_size = 11) +
  theme(
    legend.position = "none",
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold")
  ) +
  labs(
    title = "A. External replication of core mechanistic genes in GSE145467",
    x = NULL,
    y = "Normalized expression"
  )

p_volcano <- ggplot(plot_stats, aes(x = log2FC_proxy, y = -log10(padj + 1e-300), color = sig)) +
  geom_point(size = 2.2, alpha = 0.9) +
  geom_text_repel(
    data = subset(plot_stats, label != ""),
    aes(x = log2FC_proxy, y = -log10(padj + 1e-300), label = label),
    size = 3,
    box.padding = 0.25,
    point.padding = 0.15,
    max.overlaps = Inf,
    segment.color = "grey55",
    inherit.aes = FALSE
  ) +
  scale_color_manual(values = c("FDR<0.05" = "#D64F4F", "NS" = "grey55")) +
  theme_classic(base_size = 11) +
  theme(
    legend.position = "top",
    plot.title = element_text(face = "bold")
  ) +
  labs(
    title = "B. External cohort effect direction and significance",
    x = "Mean expression shift (iNOA_like - Normal)",
    y = expression(-log[10]~adjusted~P),
    color = NULL
  )

p_corr1 <- ggplot(expr_wide, aes(x = GRN, y = SORT1, color = Group)) +
  geom_point(size = 2.4, alpha = 0.95) +
  geom_smooth(method = "lm", se = FALSE, color = "black", linewidth = 0.8) +
  scale_color_manual(values = c("Normal" = "#4C78A8", "iNOA_like" = "#D64F4F")) +
  theme_bw(base_size = 11) +
  theme(plot.title = element_text(face = "bold")) +
  labs(
    title = paste0(
      "C. GRN-SORT1 co-expression (rho = ",
      round(unname(grn_sort1_cor$estimate), 3),
      ", p = ",
      signif(grn_sort1_cor$p.value, 3),
      ")"
    ),
    x = "GRN",
    y = "SORT1"
  )

p_corr2 <- ggplot(expr_wide, aes(x = PIK3R1, y = CYCS, color = Group)) +
  geom_point(size = 2.4, alpha = 0.95) +
  geom_smooth(method = "lm", se = FALSE, color = "black", linewidth = 0.8) +
  scale_color_manual(values = c("Normal" = "#4C78A8", "iNOA_like" = "#D64F4F")) +
  theme_bw(base_size = 11) +
  theme(plot.title = element_text(face = "bold")) +
  labs(
    title = paste0(
      "D. PIK3R1-CYCS co-expression (rho = ",
      round(unname(pik3r1_cycs_cor$estimate), 3),
      ", p = ",
      signif(pik3r1_cycs_cor$p.value, 3),
      ")"
    ),
    x = "PIK3R1",
    y = "CYCS"
  )

ggsave(file.path(results_dir, "Figure_S4_External_Boxplot.pdf"), p_box, width = 11.5, height = 8.5)
ggsave(file.path(results_dir, "Figure_S4_External_Boxplot.png"), p_box, width = 11.5, height = 8.5, dpi = 320)
ggsave(file.path(results_dir, "Figure_S4_External_Volcano.pdf"), p_volcano, width = 7.0, height = 6.0)
ggsave(file.path(results_dir, "Figure_S4_External_Volcano.png"), p_volcano, width = 7.0, height = 6.0, dpi = 320)
ggsave(file.path(results_dir, "Figure_S4_External_Corr_GRN_SORT1.pdf"), p_corr1, width = 5.5, height = 4.5)
ggsave(file.path(results_dir, "Figure_S4_External_Corr_GRN_SORT1.png"), p_corr1, width = 5.5, height = 4.5, dpi = 320)
ggsave(file.path(results_dir, "Figure_S4_External_Corr_PIK3R1_CYCS.pdf"), p_corr2, width = 5.5, height = 4.5)
ggsave(file.path(results_dir, "Figure_S4_External_Corr_PIK3R1_CYCS.png"), p_corr2, width = 5.5, height = 4.5, dpi = 320)

write.csv(stats_tbl, file.path(results_dir, "Step14_GSE145467_CoreGene_Stats.csv"), row.names = FALSE)
write.csv(expr_long, file.path(results_dir, "Step14_GSE145467_CoreGene_LongTable.csv"), row.names = FALSE)
write.csv(expr_wide, file.path(results_dir, "Step14_GSE145467_CoreGene_WideTable.csv"), row.names = FALSE)

cat("\nSaved outputs:\n")
cat(" -", file.path(results_dir, "Figure_S4_External_Boxplot.pdf"), "\n")
cat(" -", file.path(results_dir, "Figure_S4_External_Volcano.pdf"), "\n")
cat(" -", file.path(results_dir, "Figure_S4_External_Corr_GRN_SORT1.pdf"), "\n")
cat(" -", file.path(results_dir, "Figure_S4_External_Corr_PIK3R1_CYCS.pdf"), "\n")
cat(" -", file.path(results_dir, "Step14_GSE145467_CoreGene_Stats.csv"), "\n")
cat("\nStep14 complete.\n")

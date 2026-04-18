suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(patchwork)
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

cat("=== Figure 3: Maturity Deviation & Objective Stress Correlation ===\n\n")

cat("1. 加载 Phase4 结果（含 Internal_Maturity_Deviation + 客观模块分数）...\n")
phase4_res <- readRDS("./04_Results/Restart_Analysis/Phase4_UCell_Rescoring_Results.rds")
adult_sertoli <- phase4_res$seurat_with_scores

meta <- adult_sertoli@meta.data

cat("   细胞数:", nrow(meta), "\n")
cat("   分组:\n")
print(table(meta$Adult_Disease_Group))

cat("\n2. 确认关键列存在...\n")
maturity_col <- phase4_res$maturity_column
cat("   成熟偏离度列:", maturity_col, "\n")

if (!("New_Total_Stress_Score" %in% colnames(meta))) {
  cat("   计算 New_Total_Stress_Score...\n")
  meta$New_Total_Stress_Score <- rowSums(
    meta[, c("Mito_Obj_Stress", "Cyto_Obj_Stress", "Immune_Obj_Stress",
             "Ribosome_Obj", "Splicing_Obj")],
    na.rm = TRUE
  )
}

cat("\n3. 组间统计（成熟偏离度）...\n")
group_stats <- meta %>%
  group_by(Adult_Disease_Group) %>%
  summarize(
    n_cells = n(),
    mean_dev = mean(.data[[maturity_col]], na.rm = TRUE),
    median_dev = median(.data[[maturity_col]], na.rm = TRUE),
    sd_dev = sd(.data[[maturity_col]], na.rm = TRUE),
    mean_stress = mean(New_Total_Stress_Score, na.rm = TRUE),
    .groups = "drop"
  )
print(group_stats)

wilcox_test <- wilcox.test(
  as.formula(paste(maturity_col, "~ Adult_Disease_Group")),
  data = meta
)
cat(sprintf("\n   Wilcoxon: W = %.0f, P = %.2e\n", wilcox_test$statistic, wilcox_test$p.value))

cat("\n4. 相关性分析（成熟偏离度 vs 客观总应激分数）...\n")
cor_test <- cor.test(
  meta[[maturity_col]],
  meta$New_Total_Stress_Score,
  method = "spearman",
  use = "complete.obs"
)
cat(sprintf("   细胞水平: rho = %.4f, P = %.4f\n", cor_test$estimate, cor_test$p.value))

sample_means <- meta %>%
  group_by(orig.ident, Adult_Disease_Group) %>%
  summarize(
    mean_dev = mean(.data[[maturity_col]], na.rm = TRUE),
    mean_stress = mean(New_Total_Stress_Score, na.rm = TRUE),
    n_cells = n(),
    .groups = "drop"
  )

sample_cor <- cor.test(
  sample_means$mean_dev,
  sample_means$mean_stress,
  method = "spearman",
  use = "complete.obs"
)
cat(sprintf("   样本水平: rho = %.4f, P = %.4f\n", sample_cor$estimate, sample_cor$p.value))

cat("\n5. 分组内相关性...\n")
within_group_cor <- meta %>%
  group_by(Adult_Disease_Group) %>%
  summarize(
    rho = cor(.data[[maturity_col]], New_Total_Stress_Score, method = "spearman", use = "complete.obs"),
    n = n(),
    .groups = "drop"
  )
print(within_group_cor)

cat("\n6. 绘制 Figure 3...\n")

p_violin <- ggplot(meta, aes(x = Adult_Disease_Group, y = .data[[maturity_col]], fill = Adult_Disease_Group)) +
  geom_violin(scale = "width", trim = TRUE, alpha = 0.72, color = NA) +
  geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white", color = "black", linewidth = 0.25) +
  stat_summary(fun = mean, geom = "point", shape = 23, size = 2.5, fill = "#F4E285", color = "black") +
  scale_fill_manual(values = c("Adult_Normal" = "#4C78A8", "Adult_iNOA" = "#D64F4F")) +
  labs(
    title = "A. Internal-reference maturity deviation",
    subtitle = sprintf("Wilcoxon P = %.2e", wilcox_test$p.value),
    x = NULL,
    y = "Scaled Euclidean deviation from adult normal reference"
  ) +
  theme_bw(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 11),
    plot.subtitle = element_text(hjust = 0.5, size = 10),
    legend.position = "none",
    axis.text.x = element_text(face = "bold")
  )

p_scatter <- ggplot(meta, aes(x = .data[[maturity_col]], y = New_Total_Stress_Score, color = Adult_Disease_Group)) +
  geom_point(alpha = 0.35, size = 0.8) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.9, color = "black", linetype = "dashed") +
  scale_color_manual(values = c("Adult_Normal" = "#4C78A8", "Adult_iNOA" = "#D64F4F")) +
  labs(
    title = "B. Maturity deviation vs objective stress burden",
    subtitle = sprintf("Spearman rho = %.4f, P = %.4f", cor_test$estimate, cor_test$p.value),
    x = "Internal maturity deviation",
    y = "Objective total stress score (5 modules sum)"
  ) +
  theme_bw(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 11),
    plot.subtitle = element_text(hjust = 0.5, size = 10),
    legend.position = "bottom",
    legend.title = element_blank()
  )

p_sample <- ggplot(sample_means, aes(x = mean_dev, y = mean_stress, color = Adult_Disease_Group, label = orig.ident)) +
  geom_point(size = 3.5) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.9, color = "black", linetype = "dashed") +
  geom_text_repel(size = 3.2, box.padding = 0.3, max.overlaps = Inf) +
  scale_color_manual(values = c("Adult_Normal" = "#4C78A8", "Adult_iNOA" = "#D64F4F")) +
  labs(
    title = "C. Sample-level correlation",
    subtitle = sprintf("Spearman rho = %.4f, P = %.4f", sample_cor$estimate, sample_cor$p.value),
    x = "Mean maturity deviation",
    y = "Mean objective stress score"
  ) +
  theme_bw(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 11),
    plot.subtitle = element_text(hjust = 0.5, size = 10),
    legend.position = "bottom",
    legend.title = element_blank()
  )

figure_3 <- (p_violin | (p_scatter / p_sample + plot_layout(heights = c(1.2, 1)))) +
  plot_layout(widths = c(1, 1.5)) +
  plot_annotation(
    title = "Figure 3. Internal-reference maturity deviation and its correlation with total pathological stress burden",
    theme = theme(
      plot.title = element_text(face = "bold", size = 15, hjust = 0.5)
    )
  )

results_dir <- "./04_Results/Restart_Analysis"
ggsave(
  file.path(results_dir, "Figure_3_Maturity_Stress_Correlation.pdf"),
  figure_3,
  width = 14,
  height = 8
)

ggsave(
  file.path(results_dir, "Figure_3_Maturity_Stress_Correlation.png"),
  figure_3,
  width = 14,
  height = 8,
  dpi = 320
)

cat("\n=== Figure 3 saved ===\n")
cat("PDF:", file.path(results_dir, "Figure_3_Maturity_Stress_Correlation.pdf"), "\n")
cat("PNG:", file.path(results_dir, "Figure_3_Maturity_Stress_Correlation.png"), "\n")

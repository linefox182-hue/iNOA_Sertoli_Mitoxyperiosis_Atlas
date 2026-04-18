.libPaths(c("./R_libs", .libPaths()))

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(magick)
  library(dplyr)
  library(tidyr)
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

results_dir <- "./04_Results/Restart_Analysis"
celloracle_dir <- file.path(results_dir, "CellOracle_CurrentModel")

cat("=== Assembling Supplementary Figure 6: CellOracle Virtual Knockout ===\n")

p_egr1 <- ggplot() +
  annotation_custom(
    grid::rasterGrob(
      magick::image_read(file.path(celloracle_dir, "EGR1_KO", "Figure_VKO_EGR1_Quiver.pdf")),
      interpolate = TRUE
    ),
    xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf
  ) +
  theme_void() +
  labs(title = "A. EGR1 virtual knockout") +
  theme(plot.title = element_text(face = "bold", size = 11, hjust = 0.5))

p_fos <- ggplot() +
  annotation_custom(
    grid::rasterGrob(
      magick::image_read(file.path(celloracle_dir, "FOS_KO", "Figure_VKO_FOS_Quiver.pdf")),
      interpolate = TRUE
    ),
    xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf
  ) +
  theme_void() +
  labs(title = "B. FOS virtual knockout") +
  theme(plot.title = element_text(face = "bold", size = 11, hjust = 0.5))

p_jun <- ggplot() +
  annotation_custom(
    grid::rasterGrob(
      magick::image_read(file.path(celloracle_dir, "JUN_KO", "Figure_VKO_JUN_Quiver.pdf")),
      interpolate = TRUE
    ),
    xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf
  ) +
  theme_void() +
  labs(title = "C. JUN virtual knockout") +
  theme(plot.title = element_text(face = "bold", size = 11, hjust = 0.5))

summary_df <- read.csv(file.path(celloracle_dir, "Step17_CellOracle_ThreeTF_Summary.csv"))

tf_colors <- c("EGR1" = "#B2182B", "FOS" = "#D64F4F", "JUN" = "#E6A014")

cluster_df <- summary_df %>%
  filter(type == "cluster") %>%
  mutate(
    gene = factor(gene, levels = c("EGR1", "FOS", "JUN")),
    group = factor(group, levels = c("Cluster_2", "Cluster_17", "Cluster_18"))
  )

p_cluster <- ggplot(cluster_df, aes(x = group, y = mean_shift, fill = gene)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7, color = "black", linewidth = 0.3) +
  geom_text(
    aes(label = sprintf("%.3f", mean_shift)),
    position = position_dodge(width = 0.8),
    vjust = -0.3,
    size = 3,
    fontface = "bold"
  ) +
  scale_fill_manual(values = tf_colors, name = "TF") +
  theme_classic(base_size = 11) +
  theme(
    legend.position = "top",
    plot.title = element_text(face = "bold", size = 11, hjust = 0.5),
    axis.text.x = element_text(face = "bold"),
    axis.title.x = element_blank()
  ) +
  labs(
    title = "D. Cluster-wise sensitivity to virtual knockout",
    y = "Mean shift magnitude"
  ) +
  ylim(0, max(cluster_df$mean_shift) * 1.25)

state_df <- summary_df %>%
  filter(type == "state") %>%
  mutate(
    gene = factor(gene, levels = c("EGR1", "FOS", "JUN")),
    group = factor(group, levels = c("early_stable", "transitional_stress", "late_exhaustion"))
  )

p_state <- ggplot(state_df, aes(x = group, y = mean_shift, fill = gene)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7, color = "black", linewidth = 0.3) +
  geom_text(
    aes(label = sprintf("%.3f", mean_shift)),
    position = position_dodge(width = 0.8),
    vjust = -0.3,
    size = 3,
    fontface = "bold"
  ) +
  scale_fill_manual(values = tf_colors, name = "TF") +
  theme_classic(base_size = 11) +
  theme(
    legend.position = "top",
    plot.title = element_text(face = "bold", size = 11, hjust = 0.5),
    axis.text.x = element_text(face = "bold", angle = 15, hjust = 1),
    axis.title.x = element_blank()
  ) +
  labs(
    title = "E. Injury-state-specific destabilization after virtual knockout",
    y = "Mean shift magnitude"
  ) +
  ylim(0, max(state_df$mean_shift) * 1.25)

figure_s6 <- (p_egr1 | p_fos | p_jun) / (p_cluster | p_state) +
  plot_layout(heights = c(1, 0.8)) +
  plot_annotation(
    title = "Supplementary Figure 6. CellOracle virtual knockout reveals an EGR1/FOS-dominated nuclear stress module stabilizing late Sertoli injury states",
    theme = theme(plot.title = element_text(face = "bold", size = 13, hjust = 0.5))
  )

ggsave(
  file.path(results_dir, "Supplementary_Figure_6_CellOracle_VKO_Combined.pdf"),
  figure_s6,
  width = 16,
  height = 11
)

ggsave(
  file.path(results_dir, "Supplementary_Figure_6_CellOracle_VKO_Combined.png"),
  figure_s6,
  width = 16,
  height = 11,
  dpi = 300
)

cat("Supplementary Figure 6 saved!\n\n")

cat("=== Assembly complete ===\n")
cat("Output files:\n")
cat("  - Supplementary_Figure_6_CellOracle_VKO_Combined.pdf\n")
cat("  - Supplementary_Figure_6_CellOracle_VKO_Combined.png\n")

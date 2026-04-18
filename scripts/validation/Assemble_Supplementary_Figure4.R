.libPaths(c("./R_libs", .libPaths()))

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(magick)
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

cat("=== Assembling Supplementary Figure 4: External Cohort Replication ===\n")

p_box <- ggplot() +
  annotation_custom(
    grid::rasterGrob(
      magick::image_read(file.path(results_dir, "Figure_S4_External_Boxplot.png")),
      interpolate = TRUE
    ),
    xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf
  ) +
  theme_void() +
  labs(title = "A. External replication of core mechanistic genes in GSE145467") +
  theme(plot.title = element_text(face = "bold", size = 12, hjust = 0.5))

p_volcano <- ggplot() +
  annotation_custom(
    grid::rasterGrob(
      magick::image_read(file.path(results_dir, "Figure_S4_External_Volcano.png")),
      interpolate = TRUE
    ),
    xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf
  ) +
  theme_void() +
  labs(title = "B. External cohort effect direction and significance") +
  theme(plot.title = element_text(face = "bold", size = 12, hjust = 0.5))

p_corr_grn_sort1 <- ggplot() +
  annotation_custom(
    grid::rasterGrob(
      magick::image_read(file.path(results_dir, "Figure_S4_External_Corr_GRN_SORT1.png")),
      interpolate = TRUE
    ),
    xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf
  ) +
  theme_void() +
  labs(title = "C. GRN-SORT1 co-expression") +
  theme(plot.title = element_text(face = "bold", size = 12, hjust = 0.5))

p_corr_pik3r1_cycs <- ggplot() +
  annotation_custom(
    grid::rasterGrob(
      magick::image_read(file.path(results_dir, "Figure_S4_External_Corr_PIK3R1_CYCS.png")),
      interpolate = TRUE
    ),
    xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf
  ) +
  theme_void() +
  labs(title = "D. PIK3R1-CYCS co-expression") +
  theme(plot.title = element_text(face = "bold", size = 12, hjust = 0.5))

figure_s4 <- p_box / (p_volcano | (p_corr_grn_sort1 | p_corr_pik3r1_cycs)) +
  plot_layout(heights = c(1, 0.9)) +
  plot_annotation(
    title = "Supplementary Figure 4. External cohort replication of core mechanistic genes and key pathogenic axes",
    theme = theme(plot.title = element_text(face = "bold", size = 14, hjust = 0.5))
  )

ggsave(
  file.path(results_dir, "Supplementary_Figure_4_External_Replication_Combined.pdf"),
  figure_s4,
  width = 16,
  height = 14
)

ggsave(
  file.path(results_dir, "Supplementary_Figure_4_External_Replication_Combined.png"),
  figure_s4,
  width = 16,
  height = 14,
  dpi = 300
)

cat("Supplementary Figure 4 saved!\n\n")

cat("=== Assembly complete ===\n")
cat("Output files:\n")
cat("  - Supplementary_Figure_4_External_Replication_Combined.pdf\n")
cat("  - Supplementary_Figure_4_External_Replication_Combined.png\n")

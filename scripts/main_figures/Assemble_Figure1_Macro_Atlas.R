suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(grid)
  library(png)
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

wrap_png <- function(path, title = NULL) {
  img <- rasterGrob(readPNG(path), interpolate = TRUE)
  ggplot() +
    annotation_custom(img, xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf) +
    labs(title = title) +
    theme_void() +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = 11),
      plot.margin = margin(4, 4, 4, 4)
    )
}

results_dir <- "./04_Results/Restart_Analysis"

p1 <- wrap_png(
  file.path(results_dir, "Fig1A_GSE149512_Atlas_Annotation_UMAP.png"),
  "A. Adult strict testicular atlas UMAP"
)

p2 <- wrap_png(
  file.path(results_dir, "Fig1C_GSE149512_CellType_Composition.png"),
  "B. Relative cell-type composition"
)

p3 <- wrap_png(
  file.path(results_dir, "Fig1B_GSE149512_Annotation_DotPlot.png"),
  "C. Canonical marker DotPlot"
)

figure_1_final <- (p1 | p2) / p3 +
  plot_layout(heights = c(1.5, 1)) +
  plot_annotation(
    title = "Figure 1. Adult strict macro-atlas of the human testicular microenvironment",
    theme = theme(
      plot.title = element_text(face = "bold", size = 15, hjust = 0.5)
    )
  )

ggsave(
  file.path(results_dir, "Figure_1_Macro_Atlas_Clean.pdf"),
  figure_1_final,
  width = 14,
  height = 10
)

ggsave(
  file.path(results_dir, "Figure_1_Macro_Atlas_Clean.png"),
  figure_1_final,
  width = 14,
  height = 10,
  dpi = 320
)

cat("Saved clean macro Figure 1.\n")

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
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

deg_results <- readRDS("./04_Results/Restart_Analysis/Phase1_DEG_Results_Full.rds")
mcode_res <- readRDS("./04_Results/Restart_Analysis/Phase3_MCODE_Results.rds")
phase4_res <- readRDS("./04_Results/Restart_Analysis/Phase4_UCell_Rescoring_Results.rds")
adult_sertoli <- phase4_res$seurat_with_scores

deg_df <- deg_results %>%
  as.data.frame() %>%
  tibble::rownames_to_column("gene") %>%
  mutate(
    sig = case_when(
      p_val_adj < 0.05 & avg_log2FC > 0.25 ~ "Up",
      p_val_adj < 0.05 & avg_log2FC < -0.25 ~ "Down",
      TRUE ~ "NS"
    )
  )

label_genes <- c("AKT1", "CDC42", "RHOA", "BAX", "CYCS", "SRSF1", "RPL4", "IFI16")
label_df <- deg_df %>% filter(gene %in% label_genes)

p_volcano <- ggplot(deg_df, aes(x = avg_log2FC, y = -log10(p_val_adj + 1e-300), color = sig)) +
  geom_point(alpha = 0.45, size = 0.8) +
  scale_color_manual(values = c("Up" = "#D64F4F", "Down" = "#4C78A8", "NS" = "grey80")) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50") +
  geom_vline(xintercept = c(-0.25, 0.25), linetype = "dashed", color = "grey50") +
  geom_point(data = label_df, color = "black", shape = 21, fill = "#F4E285", size = 2.2, stroke = 0.3) +
  geom_text_repel(
    data = label_df,
    aes(x = avg_log2FC, y = -log10(p_val_adj + 1e-300), label = gene),
    size = 3,
    box.padding = 0.25,
    point.padding = 0.15,
    max.overlaps = Inf,
    segment.color = "grey60",
    inherit.aes = FALSE
  ) +
  labs(
    title = "A. Adult iNOA vs adult normal Sertoli DEGs",
    x = expression(log[2]~Fold~Change),
    y = expression(-log[10]~adjusted~P)
  ) +
  theme_bw(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 11))

hub_summary <- mcode_res$hub_summary %>%
  mutate(
    Module_Label = recode(
      Cluster,
      "MCODE_C1" = "Mito",
      "MCODE_C2" = "Cyto",
      "MCODE_C5" = "Splicing",
      "MCODE_C6" = "Ribosome",
      "MCODE_C8" = "IFN",
      .default = "Other"
    )
  )

module_fill <- c(
  "Mito" = "#355070",
  "Cyto" = "#6A994E",
  "Splicing" = "#BC4749",
  "Ribosome" = "#D4A373",
  "IFN" = "#7B2CBF",
  "Other" = "#BDBDBD"
)

p_mcode <- ggplot(hub_summary, aes(x = reorder(Cluster, N_Genes), y = N_Genes, fill = Module_Label)) +
  geom_col(width = 0.72) +
  geom_text(aes(label = paste0(Module_Label, "\n", N_Genes, " genes")), hjust = 1.02, color = "white", size = 3) +
  scale_fill_manual(values = module_fill) +
  coord_flip() +
  labs(title = "B. Objective STRING-MCODE subnetworks", x = NULL, y = "Genes per cluster") +
  theme_bw(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 11), legend.position = "none")

meta_long <- adult_sertoli@meta.data %>%
  select(Adult_Disease_Group, Mito_Obj_Stress, Cyto_Obj_Stress, Immune_Obj_Stress, Ribosome_Obj, Splicing_Obj) %>%
  pivot_longer(cols = -Adult_Disease_Group, names_to = "Module", values_to = "Score") %>%
  mutate(
    Adult_Disease_Group = factor(Adult_Disease_Group, levels = c("Adult_Normal", "Adult_iNOA")),
    Module = factor(
      Module,
      levels = c("Mito_Obj_Stress", "Cyto_Obj_Stress", "Immune_Obj_Stress", "Ribosome_Obj", "Splicing_Obj"),
      labels = c("Mito", "Cyto", "Immune/IFN", "Ribosome", "Splicing")
    )
  )

p_violin <- ggplot(meta_long, aes(x = Adult_Disease_Group, y = Score, fill = Adult_Disease_Group)) +
  geom_violin(scale = "width", trim = TRUE, alpha = 0.72, color = NA) +
  geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white", color = "black", linewidth = 0.25) +
  stat_summary(fun = mean, geom = "point", shape = 23, size = 1.8, fill = "#F4E285", color = "black") +
  scale_fill_manual(values = c("Adult_Normal" = "#4C78A8", "Adult_iNOA" = "#D64F4F")) +
  facet_wrap(~Module, scales = "free_y", ncol = 5) +
  labs(title = "C. Objective pathology-module activity", x = NULL, y = "UCell score") +
  theme_bw(base_size = 10) +
  theme(
    plot.title = element_text(face = "bold", size = 11),
    legend.position = "none",
    strip.text = element_text(face = "bold", size = 9),
    axis.text.x = element_text(face = "bold")
  )

figure_2 <- (p_volcano | p_mcode) / p_violin +
  plot_layout(heights = c(1, 1.05)) +
  plot_annotation(
    title = "Figure 2. Data-driven objective pathology modules in adult iNOA Sertoli cells",
    theme = theme(
      plot.title = element_text(face = "bold", size = 15, hjust = 0.5)
    )
  )

ggsave("./04_Results/Restart_Analysis/Figure_2_Objective_Pathology_Modules.pdf", figure_2, width = 14, height = 10.5)
ggsave("./04_Results/Restart_Analysis/Figure_2_Objective_Pathology_Modules.png", figure_2, width = 14, height = 10.5, dpi = 320)

cat("Saved Figure 2 pathology modules.\n")

suppressPackageStartupMessages({
  library(Seurat)
  library(CellChat)
  library(ggplot2)
  library(dplyr)
  library(patchwork)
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

cat("=== Figure 4: Inflammatory Macrophage Communication ===\n\n")

output_dir <- "./04_Results/Restart_Analysis"

cat("1. 加载核心数据...\n")

target_obj <- readRDS("03_ProcessedData/GSE149512_AdultStrict_TargetedMacSertoli.rds")

cellchat_normal <- readRDS("03_ProcessedData/GSE149512_CellChat_AdultStrict_Targeted_Normal.rds")
cellchat_inoa <- readRDS("03_ProcessedData/GSE149512_CellChat_AdultStrict_Targeted_iNOA.rds")

cat("   更新 CellChat 对象...\n")
cellchat_normal <- updateCellChat(cellchat_normal)
cellchat_inoa <- updateCellChat(cellchat_inoa)

cat("   合并 CellChat 对象...\n")
object.list <- list(Adult_Normal = cellchat_normal, Adult_iNOA = cellchat_inoa)
cellchat_merged <- mergeCellChat(object.list, add.names = names(object.list))

cat("   数据准备完毕！\n")

cat("\n2. 绘制 Fig 4A: Inflammatory-Drive 得分小提琴图...\n")

mac_meta <- target_obj@meta.data %>%
  filter(Targeted_CellGroup %in% c("Inflammatory_Macs", "Other_Macs")) %>%
  mutate(
    Adult_Disease_Group = factor(Adult_Disease_Group, levels = c("Adult_Normal", "Adult_iNOA")),
    Macrophage_State = factor(Macrophage_State, levels = c("Inflammatory_Macs", "Other_Macs"))
  )

p_4A <- ggplot(mac_meta, aes(x = Adult_Disease_Group, y = Inflammatory_Drive_UCell, fill = Adult_Disease_Group)) +
  geom_violin(scale = "width", trim = TRUE, alpha = 0.75, color = NA) +
  geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white", color = "black", linewidth = 0.25) +
  stat_summary(fun = mean, geom = "point", shape = 23, size = 2, fill = "#F4E285", color = "black") +
  facet_wrap(~Macrophage_State, ncol = 2) +
  scale_fill_manual(values = c("Adult_Normal" = "#4C78A8", "Adult_iNOA" = "#D64F4F")) +
  labs(
    title = "A. Inflammatory-Drive score in macrophage subsets",
    x = NULL,
    y = "Inflammatory_Drive_UCell"
  ) +
  theme_bw(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 11),
    legend.position = "none",
    strip.text = element_text(face = "bold", size = 10),
    axis.text.x = element_text(face = "bold")
  )

cat("\n3. 绘制 Fig 4B: TNF 全局信息流柱状图...\n")

tnf_data <- data.frame(
  Group = factor(c("Adult_Normal", "Adult_iNOA"), levels = c("Adult_Normal", "Adult_iNOA")),
  InfoFlow = c(0.0104, 0.0397)
)

p_4B <- ggplot(tnf_data, aes(x = Group, y = InfoFlow, fill = Group)) +
  geom_col(width = 0.6, color = "black", linewidth = 0.3) +
  geom_text(aes(label = round(InfoFlow, 4)), vjust = -0.5, size = 4, fontface = "bold") +
  scale_fill_manual(values = c("Adult_Normal" = "#4C78A8", "Adult_iNOA" = "#D64F4F")) +
  labs(
    title = "B. Global TNF information flow",
    x = NULL,
    y = "Communication probability"
  ) +
  theme_bw(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 11),
    legend.position = "none",
    axis.text.x = element_text(face = "bold")
  ) +
  ylim(0, 0.05) +
  annotate("text", x = 1.5, y = 0.042, label = "3.82-fold increase", color = "#D64F4F", fontface = "bold", size = 4)

cat("\n4. 绘制 Fig 4C: 巨噬细胞相关通讯对比...\n")

df_norm_all <- subsetCommunication(cellchat_normal)
df_inoa_all <- subsetCommunication(cellchat_inoa)

if (nrow(df_norm_all) > 0) df_norm_all$Group <- "Adult_Normal"
if (nrow(df_inoa_all) > 0) df_inoa_all$Group <- "Adult_iNOA"
df_combined <- bind_rows(df_norm_all, df_inoa_all)

df_plot <- df_combined %>%
  filter(
    (source == "Inflammatory_Macs" & target == "Sertoli") |
    (source == "Inflammatory_Macs" & pathway_name == "TNF") |
    (source == "Other_Macs" & target == "Sertoli")
  ) %>%
  mutate(
    interaction_label = paste0(interaction_name, "\n(", source, " -> ", target, ")"),
    neg_log_pval = -log10(pval + 1e-5),
    Group = factor(Group, levels = c("Adult_Normal", "Adult_iNOA")),
    pathway_group = case_when(
      pathway_name == "GRN" ~ "GRN (Targeted to Sertoli)",
      pathway_name == "TNF" ~ "TNF (Paracrine in Macrophages)",
      TRUE ~ pathway_name
    )
  )

p_4C <- ggplot(df_plot, aes(x = Group, y = interaction_label)) +
  geom_point(aes(size = neg_log_pval, color = prob)) +
  scale_color_gradientn(colors = c("lightgrey", "#D64F4F"), name = "Probability") +
  scale_size_continuous(range = c(3, 10), name = "-log10(P)") +
  labs(
    title = "C. Macrophage-mediated signaling: targeted vs. paracrine",
    x = NULL,
    y = NULL
  ) +
  theme_bw(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 11, hjust = 0.5),
    axis.text.y = element_text(size = 9, color = "black"),
    axis.text.x = element_text(face = "bold", size = 11),
    panel.grid.major.x = element_blank(),
    strip.text = element_text(face = "bold", size = 10)
  ) +
  facet_grid(rows = vars(pathway_group), scales = "free_y", space = "free_y")

cat("\n5. 组装 Figure 4...\n")

figure_4 <- (p_4A | p_4B) / p_4C +
  plot_layout(heights = c(1, 1.5)) +
  plot_annotation(
    title = "Figure 4. Inflammatory macrophage expansion, amplified TNF information flow, and the GRN-SORT1 targeted communication axis",
    theme = theme(
      plot.title = element_text(face = "bold", size = 15, hjust = 0.5)
    )
  )

ggsave(
  file.path(output_dir, "Figure_4_Macrophage_Communication.pdf"),
  figure_4,
  width = 14,
  height = 10
)

ggsave(
  file.path(output_dir, "Figure_4_Macrophage_Communication.png"),
  figure_4,
  width = 14,
  height = 10,
  dpi = 320
)

cat("\n=== Figure 4 saved ===\n")
cat("PDF:", file.path(output_dir, "Figure_4_Macrophage_Communication.pdf"), "\n")
cat("PNG:", file.path(output_dir, "Figure_4_Macrophage_Communication.png"), "\n")

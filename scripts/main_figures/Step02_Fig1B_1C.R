suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(tibble)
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

sample_anno <- tibble(
  sample_id = c(
    "LZ002", "LZ003", "LZ004", "LZ005", "LZ007", "LZ008", "LZ009", "LZ010",
    "LZ011", "LZ012", "LZ013", "LZ014", "LZ015", "LZ016", "LZ017", "LZ018", "LZ019"
  ),
  primary_label = c(
    "Adult_Genetic_NOA", "Adult_Normal_Strict", "Adult_Genetic_NOA", "Annotation_Conflict",
    "Pediatric_Normal", "Pediatric_Normal", "Pediatric_Normal", "Adult_Genetic_NOA",
    "Pediatric_Normal", "Adult_Genetic_NOA", "Adult_Normal_Strict", "Adult_Normal_Strict",
    "Adult_Normal_Strict", "Late_Adolescent_Normal", "Adult_iNOA", "Adult_iNOA", "Adult_iNOA"
  )
)

cat("Loading annotated atlas...\n")
sc_obj <- readRDS("./03_ProcessedData/GSE149512_Harmony_UMAP_AnnotatedAtlas.rds")
sc_obj$Sample_Primary_Label <- sample_anno$primary_label[match(sc_obj$orig.ident, sample_anno$sample_id)]
sc_obj$Adult_Disease_Group <- ifelse(
  sc_obj$Sample_Primary_Label == "Adult_Normal_Strict",
  "Adult_Normal",
  ifelse(sc_obj$Sample_Primary_Label == "Adult_iNOA", "Adult_iNOA", NA_character_)
)

sc_obj <- subset(sc_obj, subset = !is.na(Adult_Disease_Group))

celltype_order <- c(
  "Sertoli cells",
  "Macrophages",
  "Leydig/interstitial cells",
  "Peritubular myoid/stromal cells",
  "Peritubular myoid/pericytes",
  "Contractile myoid cells",
  "Endothelial cells",
  "Interstitial stromal cells",
  "Unresolved interstitial-like cells",
  "T cells",
  "Spermatogonial-like germ cells",
  "Differentiating spermatogonia",
  "Meiotic germ cells",
  "Cycling germ cells",
  "Cycling meiotic germ cells",
  "Rare germ-like cells"
)

sc_obj$Atlas_CellType <- factor(sc_obj$Atlas_CellType, levels = celltype_order)

marker_list <- list(
  "Sertoli" = c("SOX9", "WT1", "CLDN11", "FSHR"),
  "Leydig/interstitial" = c("INSL3", "CYP11A1", "CYP17A1", "STAR"),
  "Peritubular myoid" = c("ACTA2", "MYH11"),
  "Endothelial" = c("PECAM1", "VWF"),
  "Pan-germ" = c("DDX4", "DAZL"),
  "Spermatogonia" = c("MAGEA4", "UCHL1", "GFRA1", "UTF1"),
  "Spermatocytes" = c("SYCP3", "PIWIL1"),
  "Spermatids" = c("PRM1", "PRM2", "TNP1", "ACRV1"),
  "Macrophage" = c("CD68", "CSF1R", "CD163", "MRC1"),
  "T cell" = c("CD3D", "CD8A")
)

marker_table <- bind_rows(
  lapply(names(marker_list), function(lineage) {
    tibble(cell_lineage = lineage, marker = marker_list[[lineage]])
  })
) %>%
  mutate(Present_in_Object = marker %in% rownames(sc_obj))

write.csv(
  marker_table,
  "./04_Results/Restart_Analysis/Step02_Fig1B_MarkerPresence.csv",
  row.names = FALSE
)

marker_genes <- marker_table$marker[marker_table$Present_in_Object]

cat("Plotting DotPlot with expanded literature-backed markers...\n")
p_dot <- DotPlot(
  sc_obj,
  features = unique(marker_genes),
  group.by = "Atlas_CellType",
  cols = c("lightgrey", "#B2182B"),
  dot.scale = 7
) +
  RotatedAxis() +
  labs(
    title = "Expanded canonical marker support for adult strict atlas annotation",
    x = "Marker genes",
    y = NULL
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    panel.grid.major = element_line(linewidth = 0.2),
    panel.grid.minor = element_blank()
  )

ggsave(
  "./04_Results/Restart_Analysis/Fig1B_GSE149512_Annotation_DotPlot.pdf",
  plot = p_dot,
  width = 18,
  height = 8.8
)

ggsave(
  "./04_Results/Restart_Analysis/Fig1B_GSE149512_Annotation_DotPlot.png",
  plot = p_dot,
  width = 18,
  height = 8.8,
  dpi = 300
)

cat("Calculating adult strict disease-group cell-type proportions...\n")
prop_df <- sc_obj@meta.data %>%
  count(Adult_Disease_Group, Atlas_CellType, name = "n_cells") %>%
  group_by(Adult_Disease_Group) %>%
  mutate(Percentage = 100 * n_cells / sum(n_cells)) %>%
  ungroup()

write.csv(
  prop_df,
  "./04_Results/Restart_Analysis/Step02_Fig1C_AdultStrict_CellType_Proportions.csv",
  row.names = FALSE
)

atlas_colors <- c(
  "Sertoli cells" = "#355070",
  "Macrophages" = "#BC4749",
  "Leydig/interstitial cells" = "#D4A373",
  "Peritubular myoid/stromal cells" = "#6A994E",
  "Peritubular myoid/pericytes" = "#386641",
  "Contractile myoid cells" = "#588157",
  "Endothelial cells" = "#277DA1",
  "Interstitial stromal cells" = "#B08968",
  "Unresolved interstitial-like cells" = "#7F5539",
  "T cells" = "#7B2CBF",
  "Spermatogonial-like germ cells" = "#F4A261",
  "Differentiating spermatogonia" = "#E76F51",
  "Meiotic germ cells" = "#F28482",
  "Cycling germ cells" = "#F6BD60",
  "Cycling meiotic germ cells" = "#FFB703",
  "Rare germ-like cells" = "#FFD166"
)

cat("Plotting stacked proportion barplot...\n")
p_bar <- ggplot(prop_df, aes(x = Adult_Disease_Group, y = Percentage, fill = Atlas_CellType)) +
  geom_col(width = 0.72, color = "white", linewidth = 0.2) +
  scale_fill_manual(values = atlas_colors, drop = FALSE) +
  labs(
    title = "Cell-type composition shift in the adult strict cohort",
    x = NULL,
    y = "Percentage of cells",
    fill = "Cell type"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    legend.position = "right",
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(face = "bold")
  )

ggsave(
  "./04_Results/Restart_Analysis/Fig1C_GSE149512_CellType_Composition.pdf",
  plot = p_bar,
  width = 10.5,
  height = 7.8
)

ggsave(
  "./04_Results/Restart_Analysis/Fig1C_GSE149512_CellType_Composition.png",
  plot = p_bar,
  width = 10.5,
  height = 7.8,
  dpi = 300
)

cat("Saving adult strict grouped atlas...\n")
saveRDS(
  sc_obj,
  "./03_ProcessedData/GSE149512_Harmony_UMAP_AnnotatedAtlas_Grouped.rds",
  compress = FALSE
)

cat("Done.\n")

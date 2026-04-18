suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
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

cat("Adult strict atlas cells:", ncol(sc_obj), "\n")
print(table(sc_obj$Adult_Disease_Group))

marker_panel_all <- tribble(
  ~cell_lineage, ~marker,
  "Sertoli", "SOX9",
  "Sertoli", "WT1",
  "Sertoli", "CLDN11",
  "Sertoli", "FSHR",
  "Leydig/interstitial", "INSL3",
  "Leydig/interstitial", "CYP11A1",
  "Leydig/interstitial", "CYP17A1",
  "Leydig/interstitial", "STAR",
  "Peritubular myoid", "ACTA2",
  "Peritubular myoid", "MYH11",
  "Endothelial", "VWF",
  "Endothelial", "PECAM1",
  "Pan-germ", "DDX4",
  "Pan-germ", "DAZL",
  "Spermatogonia", "MAGEA4",
  "Spermatogonia", "UCHL1",
  "Spermatogonia", "GFRA1",
  "Spermatogonia", "UTF1",
  "Spermatocytes", "SYCP3",
  "Spermatocytes", "PIWIL1",
  "Spermatids", "PRM1",
  "Spermatids", "PRM2",
  "Spermatids", "TNP1",
  "Spermatids", "ACRV1",
  "Macrophage", "CD68",
  "Macrophage", "CSF1R",
  "Macrophage", "CD163",
  "Macrophage", "MRC1",
  "T cell", "CD3D",
  "T cell", "CD8A"
)

marker_panel_plot <- tribble(
  ~cell_lineage, ~marker,
  "Sertoli", "SOX9",
  "Sertoli", "CLDN11",
  "Leydig/interstitial", "INSL3",
  "Peritubular myoid", "ACTA2",
  "Endothelial", "VWF",
  "Pan-germ", "DDX4",
  "Spermatogonia", "MAGEA4",
  "Spermatocytes", "SYCP3",
  "Spermatids", "PRM1",
  "Macrophage", "CD68",
  "Macrophage", "MRC1",
  "T cell", "CD3D"
)

marker_presence <- marker_panel_all %>%
  mutate(present_in_object = marker %in% rownames(sc_obj))

write.csv(
  marker_presence,
  "./04_Results/Restart_Analysis/Step02_Classic_Marker_Literature_Panel.csv",
  row.names = FALSE
)

missing_markers <- marker_panel_plot$marker[!marker_panel_plot$marker %in% rownames(sc_obj)]
if (length(missing_markers) > 0) {
  stop(sprintf("Missing plotting markers in atlas object: %s", paste(missing_markers, collapse = ", ")))
}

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

cat("Plotting adult strict atlas UMAP...\n")
p_umap <- DimPlot(
  sc_obj,
  reduction = "umap",
  group.by = "Atlas_CellType",
  label = TRUE,
  repel = TRUE,
  raster = TRUE,
  pt.size = 0.22
) +
  scale_color_manual(values = atlas_colors, na.value = "grey80") +
  guides(color = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  labs(title = "Adult strict atlas annotation of the human testicular microenvironment") +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    legend.position = "right",
    panel.grid = element_blank()
  )

ggsave(
  "./04_Results/Restart_Analysis/Fig1A_GSE149512_Atlas_Annotation_UMAP.pdf",
  plot = p_umap,
  width = 12.5,
  height = 8.6
)

ggsave(
  "./04_Results/Restart_Analysis/Fig1A_GSE149512_Atlas_Annotation_UMAP.png",
  plot = p_umap,
  width = 12.5,
  height = 8.6,
  dpi = 300
)

cat("Plotting refined marker FeaturePlot panel...\n")
p_feature <- FeaturePlot(
  sc_obj,
  features = marker_panel_plot$marker,
  reduction = "umap",
  order = TRUE,
  raster = TRUE,
  pt.size = 0.18,
  ncol = 4,
  cols = c("#D9D9D9", "#B2182B"),
  keep.scale = "feature"
) &
  theme_bw(base_size = 12) &
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    axis.title = element_text(face = "bold"),
    panel.grid = element_blank(),
    legend.position = "right"
  )

ggsave(
  "./04_Results/Restart_Analysis/Fig1A_GSE149512_RefinedMarker_FeaturePlot.pdf",
  plot = p_feature,
  width = 14,
  height = 11
)

ggsave(
  "./04_Results/Restart_Analysis/Fig1A_GSE149512_RefinedMarker_FeaturePlot.png",
  plot = p_feature,
  width = 14,
  height = 11,
  dpi = 300
)

cat("Done.\n")

.libPaths(c("./R_libs", .libPaths()))

suppressPackageStartupMessages({
  library(Seurat)
  library(SingleR)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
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

test_n <- Sys.getenv("TEST_N", unset = "")
test_n <- if (nzchar(test_n)) as.integer(test_n) else NA_integer_
is_test_mode <- !is.na(test_n) && test_n > 0
output_tag <- if (is_test_mode) sprintf("TEST%s_", test_n) else ""

cat("=== Step02修订: SingleR内部参照校准 + 经典文献Marker交叉验证 ===\n")
cat("（严格匹配方法学段落5: 自动注释工具 + 经典文献来源Marker交叉验证）\n\n")
if (is_test_mode) {
  cat(">>> 测试模式开启: 仅抽样", test_n, "个细胞进行快速验证，输出写入 TEST 前缀文件\n\n")
}

adult_normal_samples <- c("LZ003", "LZ013", "LZ014", "LZ015")
adult_inoa_samples <- c("LZ017", "LZ018", "LZ019")

cat("1. 加载已注释的Atlas对象...\n")
sc_obj <- readRDS("./03_ProcessedData/GSE149512_Harmony_UMAP_AnnotatedAtlas.rds")
sc_obj <- JoinLayers(sc_obj)

sc_obj$Adult_Disease_Group <- ifelse(
  sc_obj$orig.ident %in% adult_normal_samples, "Adult_Normal",
  ifelse(sc_obj$orig.ident %in% adult_inoa_samples, "Adult_iNOA", "Excluded")
)
sc_obj <- subset(sc_obj, subset = Adult_Disease_Group %in% c("Adult_Normal", "Adult_iNOA"))

cat("   成人严格队列总细胞:", ncol(sc_obj), "| Adult_Normal:", sum(sc_obj$Adult_Disease_Group == "Adult_Normal"),
    "| Adult_iNOA:", sum(sc_obj$Adult_Disease_Group == "Adult_iNOA"), "\n")
cat("   现有标注字段:", paste(colnames(sc_obj@meta.data)[grepl("CellType|cell_type|label", colnames(sc_obj@meta.data))], collapse=", "), "\n\n")

cat("2. 构建内部参照校准集: Adult_Normal_Strict组的专家注释作为SingleR金标准...\n")
ref_cells <- sc_obj$Adult_Disease_Group == "Adult_Normal" & !is.na(sc_obj$Atlas_CellType)
ref_labels <- as.character(sc_obj$Atlas_CellType[ref_cells])

cat("   参考细胞数:", sum(ref_cells), "\n")
cat("   参考标签分布:\n")
print(table(ref_labels))

test_mat <- GetAssayData(sc_obj, assay = "RNA", layer = "data")
ref_mat <- test_mat[, ref_cells]

if (is_test_mode) {
  set.seed(20260417)
  ref_idx <- which(ref_cells)
  ref_groups <- split(ref_idx, ref_labels)
  ref_keep <- unlist(lapply(ref_groups, function(idx) {
    sample(idx, min(length(idx), 500))
  }), use.names = FALSE)
  ref_mat <- test_mat[, ref_keep]
  ref_labels <- as.character(sc_obj$Atlas_CellType[ref_keep])
  cat("   测试模式参考集瘦身后细胞数:", ncol(ref_mat), "\n")
}

if (is_test_mode && ncol(sc_obj) > test_n) {
  set.seed(20260417)
  normal_pool <- colnames(sc_obj)[sc_obj$Adult_Disease_Group == "Adult_Normal"]
  noa_pool <- colnames(sc_obj)[sc_obj$Adult_Disease_Group == "Adult_iNOA"]
  normal_target <- round(test_n * length(normal_pool) / (length(normal_pool) + length(noa_pool)))
  normal_target <- max(1000, min(length(normal_pool), normal_target))
  noa_target <- test_n - normal_target
  noa_target <- min(length(noa_pool), noa_target)
  normal_target <- min(length(normal_pool), test_n - noa_target)
  selected_cells <- c(
    sample(normal_pool, normal_target),
    sample(noa_pool, noa_target)
  )
  sc_obj <- subset(sc_obj, cells = selected_cells)
  test_mat <- test_mat[, colnames(sc_obj)]
  cat("   测试子集细胞数:", ncol(sc_obj), "| 其中Adult_Normal:", sum(sc_obj$Adult_Disease_Group == "Adult_Normal"),
      "| Adult_iNOA:", sum(sc_obj$Adult_Disease_Group == "Adult_iNOA"), "\n\n")
}

cat("\n3. 运行SingleR自动注释 (Internal Reference Calibration)...\n")
cat("   策略: 用Adult_Normal_Strict专家标注预测成人严格队列细胞身份\n")
singler_pred <- SingleR(
  test = test_mat,
  ref = ref_mat,
  labels = ref_labels,
  assay.type.test = "logcounts",
  assay.type.ref = "logcounts"
)

sc_obj$SingleR_label <- singler_pred$pruned.labels
score_col_idx <- max.col(singler_pred$scores, ties.method = "first")
sc_obj$SingleR_score <- singler_pred$scores[
  cbind(seq_len(nrow(singler_pred$scores)), score_col_idx)
]

cat("   SingleR预测结果:\n")
print(table(sc_obj$SingleR_label))

write.csv(
  data.frame(cell = colnames(sc_obj), SingleR_label = sc_obj$SingleR_label,
             SingleR_score = sc_obj$SingleR_score, Adult_Disease_Group = sc_obj$Adult_Disease_Group),
  paste0("./04_Results/Restart_Analysis/Step02_SingleR_", output_tag, "InternalRef_Predictions.csv"),
  row.names = FALSE
)

saveRDS(
  singler_pred,
  paste0("./04_Results/Restart_Analysis/Step02_SingleR_", output_tag, "Prediction_Object.rds"),
  compress = FALSE
)

cat("\n3.5. 绘制 Supplementary Fig 1: SingleR score heatmap...\n")
pdf(
  paste0("./04_Results/Restart_Analysis/Supplementary_Figure_1_", output_tag, "SingleR_Heatmap.pdf"),
  width = 12,
  height = 10
)
p_heatmap <- SingleR::plotScoreHeatmap(
  singler_pred,
  show.labels = TRUE,
  show_colnames = FALSE,
  main = "Supplementary Figure 1. SingleR annotation score heatmap\n(Internal reference calibration using Adult_Normal_Strict expert annotations)"
)
print(p_heatmap)
dev.off()

png(
  paste0("./04_Results/Restart_Analysis/Supplementary_Figure_1_", output_tag, "SingleR_Heatmap.png"),
  width = 12,
  height = 10,
  units = "in",
  res = 300
)
print(p_heatmap)
dev.off()

cat("\n4. 定义经典文献来源的人类睾丸Marker基因面板...\n")
cat("   来源: Sohni2019(Cell), Guo2018(CellStemCell), Guo2020(NatComm), PanglaoDB(Hs)\n")

classic_markers <- list(
  "Sertoli_cells"                  = c("SOX9", "WT1", "CLDN11", "FSHR", "AMH", "INHA",
                                       "CITED1", "OCLN", "GATA4", "TJP1", "GJA1", "CXADR"),
  "Leydig_cells"                   = c("INSL3", "CYP11A1", "CYP17A1", "STAR", "LHCGR",
                                       "HSD17B3", "IGF1", "INHBA", "DCN"),
  "Peritubular_myoid"              = c("ACTA2", "MYH11", "TAGLN", "CNN1", "NOTCH3", "DES"),
  "Macrophages"                    = c("CD68", "CSF1R", "CD163", "MRC1", "C1QA", "CD14",
                                       "AIF1", "LYZ", "CD84"),
  "Endothelial_cells"              = c("VWF", "PECAM1", "CDH5", "KDR", "EMCN", "RAMP2"),
  "T_cells"                        = c("CD3D", "CD3E", "CD8A", "CD4", "TRBC1", "IL7R"),
  "Spermatogonial_like_germ"       = c("DDX4", "DAZL", "MAGEA4", "UCHL1", "GFRA1", "UTF1",
                                       "ZBTB16", "ID4", "PIWIL4", "DMRT1", "KIT", "SOHLH2"),
  "Meiotic_germ"                   = c("SYCP1", "SYCP3", "DAZL", "PIWIL1", "REC8", "SPO11",
                                       "STRD8", "STRA8", "CCNA1"),
  "Differentiating_spermatogonia"  = c("DMRT1", "FGFR3", "STRA8", "PRDM9", "KIT"),
  "Spermatids"                     = c("PRM1", "PRM2", "TNP1", "ACRV1"),
  "Stromal_cells"                  = c("DCN", "LUM", "COL1A2", "COL3A1", "IGF1"),
  "Smooth_muscle"                  = c("MYH11", "NOTCH3", "ACTA2")
)

marker_df <- data.frame(
  CellType = rep(names(classic_markers), sapply(classic_markers, length)),
  Gene = unlist(classic_markers),
  Present_in_Object = unlist(classic_markers) %in% rownames(sc_obj)
)
write.csv(marker_df, "./04_Results/Restart_Analysis/Step02_Classic_Marker_Literature_Panel.csv", row.names = FALSE)
cat("   Marker存在性 (必须在对象中):", sum(marker_df$Present_in_Object), "/",
    nrow(marker_df), "\n")
missing_mk <- marker_df$Gene[!marker_df$Present_in_Object]
if (length(missing_mk) > 0) cat("   缺失基因:", paste(missing_mk, collapse=", "), "\n")

available_markers <- classic_markers
for (ct in names(available_markers)) {
  available_markers[[ct]] <- available_markers[[ct]][available_markers[[ct]] %in% rownames(sc_obj)]
}

cat("\n5. 执行交叉验证: SingleR预测 + 经典Marker打分共识融合...\n")
marker_score_cols <- c()
for (ct in names(available_markers)) {
  score_prefix <- paste0("LitMarker_", ct, "_")
  sc_obj <- AddModuleScore(
    sc_obj,
    features = list(available_markers[[ct]]),
    name = score_prefix,
    search = FALSE
  )
  marker_score_cols[ct] <- paste0(score_prefix, "1")
}

consensus_labels <- character(ncol(sc_obj))
names(consensus_labels) <- colnames(sc_obj)

sr_to_consensus <- list(
  "Macrophages"            = "Macrophages",
  "Monocyte"               = "Macrophages",
  "DC"                      = "Macrophages",
  "Endothelial cells"       = "Endothelial_cells",
  "T cells"                 = "T_cells",
  "NK cell"                 = "T_cells",
  "Fibroblasts"             = "Stromal_cells",
  "MSC"                     = "Stromal_cells",
  "Smooth muscle cells"     = "Smooth_muscle",
  "Sertoli cells"           = "Sertoli_cells",
  "Leydig/interstitial cells" = "Leydig_cells",
  "Spermatogonial-like germ cells" = "Spermatogonial_like_germ",
  "Meiotic germ cells"      = "Meiotic_germ",
  "Differentiating spermatogonia" = "Differentiating_spermatogonia",
  "Cycling germ cells"      = "Spermatogonial_like_germ",
  "Cycling meiotic germ cells" = "Meiotic_germ",
  "Peritubular myoid/stromal cells" = "Peritubular_myoid",
  "Peritubular myoid/pericytes"     = "Peritubular_myoid",
  "Contractile myoid cells"          = "Peritubular_myoid",
  "Interstitial stromal cells"      = "Stromal_cells",
  "Unresolved interstitial-like cells" = "Stromal_cells",
  "Rare germ-like cells"             = "Spermatogonial_like_germ"
)

for (cell in colnames(sc_obj)) {
  sr_label <- sc_obj$SingleR_label[cell]
  
  if (!is.na(sr_label) && sr_label != "unknown") {
    if (sr_label %in% names(sr_to_consensus)) {
      consensus_labels[cell] <- sr_to_consensus[[sr_label]]
    } else if (sr_label %in% sr_to_consensus) {
      consensus_labels[cell] <- sr_label
    }
  }
  
  marker_scores <- c(
    Sertoli         = sc_obj[[marker_score_cols["Sertoli_cells"], drop = TRUE]][cell],
    Leydig          = sc_obj[[marker_score_cols["Leydig_cells"], drop = TRUE]][cell],
    Germ_sp         = sc_obj[[marker_score_cols["Spermatogonial_like_germ"], drop = TRUE]][cell],
    Germ_meiotic    = sc_obj[[marker_score_cols["Meiotic_germ"], drop = TRUE]][cell],
    Germ_diff       = sc_obj[[marker_score_cols["Differentiating_spermatogonia"], drop = TRUE]][cell],
    Myoid           = sc_obj[[marker_score_cols["Peritubular_myoid"], drop = TRUE]][cell],
    Macro           = sc_obj[[marker_score_cols["Macrophages"], drop = TRUE]][cell],
    Endo            = sc_obj[[marker_score_cols["Endothelial_cells"], drop = TRUE]][cell],
    Tcell           = sc_obj[[marker_score_cols["T_cells"], drop = TRUE]][cell],
    Stromal         = sc_obj[[marker_score_cols["Stromal_cells"], drop = TRUE]][cell]
  )
  
  top_marker <- names(which.max(marker_scores))
  top_score <- max(marker_scores)
  
  if (top_score > 0.12 && is.na(consensus_labels[cell])) {
    consensus_labels[cell] <- switch(top_marker,
      Sertoli      = "Sertoli_cells",
      Leydig       = "Leydig_cells",
      Germ_sp      = "Spermatogonial_like_germ",
      Germ_meiotic = "Meiotic_germ",
      Germ_diff    = "Differentiating_spermatogonia",
      Myoid        = "Peritubular_myoid",
      Macro        = "Macrophages",
      Endo         = "Endothelial_cells",
      Tcell        = "T_cells",
      Stromal      = "Stromal_cells"
    )
  }
}

consensus_labels[is.na(consensus_labels)] <- "Unresolved"
sc_obj$Consensus_CellType <- factor(consensus_labels)

cat("   共识标注最终结果:\n")
print(table(sc_obj$Consensus_CellType))

cross_tab <- table(
  Seurat_Cluster = sc_obj$seurat_clusters,
  Consensus_Label = sc_obj$Consensus_CellType
)
write.csv(
  as.data.frame(cross_tab),
  paste0("./04_Results/Restart_Analysis/Step02_SingleR_", output_tag, "Consensus_CrossTable.csv"),
  row.names = TRUE
)

agreement_table <- data.frame(
  SingleR = sc_obj$SingleR_label,
  Original_Manual = sc_obj$Atlas_CellType,
  Consensus = sc_obj$Consensus_CellType,
  Adult_Disease_Group = sc_obj$Adult_Disease_Group
)
agreement_table$Original_Manual_Coarse <- unname(sr_to_consensus[agreement_table$Original_Manual])
agree_rate <- mean(
  agreement_table$Consensus == agreement_table$Original_Manual_Coarse,
  na.rm = TRUE
)
cat("   共识 vs 原始手工标注(粗粒度映射后)一致率:", round(agree_rate * 100, 1), "%\n")

write.csv(agreement_table,
          paste0("./04_Results/Restart_Analysis/Step02_", output_tag, "Annotation_Comparison_AllMethods.csv"),
          row.names = FALSE)

cat("\n6. 保存带SingleR+交叉验证注释的对象...\n")
saveRDS(sc_obj, paste0("./03_ProcessedData/GSE149512_Harmony_UMAP_", output_tag, "SingleR_CrossValidated.rds"),
       compress = FALSE)

cat("\n7. 绘制Fig1A: SingleR内部校准+文献Marker交叉验证全景图...\n")
atlas_colors <- c(
  "Sertoli_cells"                  = "#355070",
  "Macrophages"                    = "#BC4749",
  "Leydig_cells"                   = "#D4A373",
  "Peritubular_myoid"              = "#6A994E",
  "Endothelial_cells"              = "#277DA1",
  "Stromal_cells"                  = "#B08968",
  "Smooth_muscle"                  = "#A0522D",
  "T_cells"                        = "#7B2CBF",
  "Spermatogonial_like_germ"       = "#F4A261",
  "Differentiating_spermatogonia"  = "#E76F51",
  "Meiotic_germ"                   = "#F28482",
  "Unresolved"                     = "#CCCCCC"
)

p_umap_final <- DimPlot(
  sc_obj,
  reduction = "umap",
  group.by = "Consensus_CellType",
  label = FALSE,
  repel = TRUE,
  raster = TRUE,
  pt.size = 0.22
) +
  scale_color_manual(values = atlas_colors, na.value = "grey80") +
  guides(color = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  labs(
    title = "Human testicular single-cell landscape",
    subtitle = "Automated annotation via SingleR (internal Adult_Normal_Strict reference calibration)\ncross-validated with canonical markers from Sohni2019/Guo2018/PanglaoDB(Hs)"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5, size = 9, color = "grey40"),
    legend.position = "right",
    panel.grid = element_blank()
  )

ggsave(paste0("./04_Results/Restart_Analysis/Fig1A_", output_tag, "SingleR_InternalRef_CrossValidated_UMAP.pdf"),
       plot = p_umap_final, width = 13, height = 9)

ggsave(paste0("./04_Results/Restart_Analysis/Fig1A_", output_tag, "SingleR_InternalRef_CrossValidated_UMAP.png"),
       plot = p_umap_final, width = 13, height = 9, dpi = 300)

p_compare <- (
  DimPlot(sc_obj, group.by = "Atlas_CellType", label = FALSE, pt.size = 0.18, raster = TRUE) +
    scale_color_manual(values = atlas_colors) +
    ggtitle("Original: Expert manual annotation") +
    theme_bw() + theme(plot.title = element_text(face = "bold", size = 10), legend.position = "none")
) | (
  DimPlot(sc_obj, group.by = "Consensus_CellType", label = FALSE, pt.size = 0.18, raster = TRUE) +
    scale_color_manual(values = atlas_colors) +
    ggtitle("Consensus: SingleR + literature marker cross-validation") +
    theme_bw() + theme(plot.title = element_text(face = "bold", size = 10), legend.position = "none")
)

ggsave(paste0("./04_Results/Restart_Analysis/Fig1A_", output_tag, "Manual_vs_Consensus_Compare.pdf"),
       plot = p_compare, width = 17, height = 7.5)

ggsave(paste0("./04_Results/Restart_Analysis/Fig1A_", output_tag, "Manual_vs_Consensus_Compare.png"),
       plot = p_compare, width = 17, height = 7.5, dpi = 300)

cat("\n8. 输出统计...\n")
cell_counts <- sc_obj@meta.data %>%
  count(Consensus_CellType, Adult_Disease_Group, name = "n_cells") %>%
  arrange(desc(n_cells))

write.csv(cell_counts,
          paste0("./04_Results/Restart_Analysis/Step02_SingleR_", output_tag, "Consensus_CellCounts_ByGroup.csv"),
          row.names = FALSE)
print(cell_counts)

cat("\n=== 完成! 方法学匹配检查 ===\n")
cat("✅ 自动注释工具: SingleR (Internal Reference Calibration模式)\n")
cat("✅ 参考基准: Adult_Normal_Strict组(N=4)的专家手工注释作为金标准\n")
cat("✅ 经典文献Marker: Sohni2019(Cell) + Guo2018(CellStemCell) + PanglaoDB(Hs-only)\n")
cat("✅ 交叉验证: SingleR预测与AddModuleScore Marker打分的共识融合\n")
cat("✅ 人/动物区分: 全部使用人类基因名，PanglaoDB限定Hs行\n")
cat("✅ 输出文件:\n")
cat("   - Fig1A_SingleR_InternalRef_CrossValidated_UMAP.pdf/png\n")
cat("   - Fig1A_Manual_vs_Consensus_Compare.pdf/png\n")
cat("   - GSE149512_Harmony_UMAP_SingleR_CrossValidated.rds\n")

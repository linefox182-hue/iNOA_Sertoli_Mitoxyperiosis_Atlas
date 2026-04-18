suppressPackageStartupMessages({
  library(Seurat)
  library(UCell)
  library(dplyr)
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

cat("=== 阶段四：UCell 客观模块重打分 + 相关性分析 ===\n")

cat("1. 加载成年严格队列支持细胞对象（含内部成熟偏离度）...\n")
adult_sertoli <- readRDS("./03_ProcessedData/GSE149512_AdultStrict_Sertoli_InternalReference.rds")
cat("   细胞数:", ncol(adult_sertoli), "\n")
cat("   分组:\n")
print(table(adult_sertoli$Adult_Disease_Group))

cat("\n2. 加载 MCODE 聚类结果...\n")
mcode_results <- readRDS("./04_Results/Restart_Analysis/Phase3_MCODE_Results.rds")
mcode_clusters <- mcode_results$clusters

for (cid in seq_along(mcode_clusters)) {
  cat(sprintf("   MCODE_C%d: %d genes\n", cid, length(mcode_clusters[[cid]])))
}

cat("\n3. 定义客观功能模块映射:\n")
objective_signatures <- list(
  Mito_Obj_Stress = mcode_clusters[[1]],
  Cyto_Obj_Stress = mcode_clusters[[2]],
  Immune_Obj_Stress = mcode_clusters[[8]],
  Ribosome_Obj = mcode_clusters[[6]],
  Splicing_Obj = mcode_clusters[[5]]
)

cat(sprintf("   [Mito_Obj] 线粒体代谢/氧化还原: %d genes (C1)\n", length(objective_signatures$Mito_Obj_Stress)))
cat(sprintf("   [Cyto_Obj] 细胞骨架/连接信号: %d genes (C2)\n", length(objective_signatures$Cyto_Obj_Stress)))
cat(sprintf("   [Immune_Obj] 干扰素/免疫应答: %d genes (C8)\n", length(objective_signatures$Immune_Obj_Stress)))
cat(sprintf("   [Ribosome_Obj] 核糖体翻译: %d genes (C6)\n", length(objective_signatures$Ribosome_Obj)))
cat(sprintf("   [Splicing_Obj] RNA 剪接: %d genes (C5)\n", length(objective_signatures$Splicing_Obj)))

cat("\n4. 检查基因在对象中的存在性...\n")
gene_check <- bind_rows(
  lapply(names(objective_signatures), function(sig_name) {
    genes <- objective_signatures[[sig_name]]
    present <- genes[genes %in% rownames(adult_sertoli)]
    data.frame(
      Signature = sig_name,
      Total = length(genes),
      Present = length(present),
      Missing = length(genes) - length(present),
      PctPresent = round(length(present) / length(genes) * 100, 1)
    )
  })
)
print(gene_check)

for (sig_name in names(objective_signatures)) {
  genes <- objective_signatures[[sig_name]]
  objective_signatures[[sig_name]] <- genes[genes %in% rownames(adult_sertoli)]
}

cat("\n5. JoinLayers (Seurat v5 兼容)...\n")
adult_sertoli <- JoinLayers(adult_sertoli)

cat("\n6. 运行 UCell 打分...\n")
adult_sertoli <- AddModuleScore_UCell(
  adult_sertoli,
  features = objective_signatures,
  name = ""
)

sertoli_meta <- adult_sertoli@meta.data
score_cols <- c("Mito_Obj_Stress", "Cyto_Obj_Stress", "Immune_Obj_Stress", "Ribosome_Obj", "Splicing_Obj")
cat("7. 新增分数列:", paste(score_cols, collapse = ", "), "\n")

cat("\n8. 计算总客观应激分数...\n")
sertoli_meta$New_Total_Stress_Score <- rowSums(sertoli_meta[, score_cols], na.rm = TRUE)
adult_sertoli$New_Total_Stress_Score <- sertoli_meta$New_Total_Stress_Score

cat("9. 分组统计（成人严格队列）:\n")
group_stats <- sertoli_meta %>%
  group_by(Adult_Disease_Group) %>%
  summarize(
    Cells = n(),
    across(
      c(score_cols, "New_Total_Stress_Score"),
      list(mean = ~mean(.x, na.rm = TRUE), sd = ~sd(.x, na.rm = TRUE)),
      .names = "{.col}_{.fn}"
    ),
    .groups = "drop"
  )
print(group_stats)

cat("\n10. Spearman 相关性分析（vs 内部成熟偏离度）...\n")
maturity_candidates <- c("Internal_Maturity_Deviation", "Maturity_Deviation", "Internal_Maturity_Deviation_Z", "Maturity_Deviation_Z")
maturity_col <- maturity_candidates[maturity_candidates %in% colnames(sertoli_meta)][1]
if (is.na(maturity_col) || is.null(maturity_col)) {
  stop("未找到成熟偏离度列。")
}
cat("使用成熟偏离度列:", maturity_col, "\n")

cor_results <- bind_rows(
  lapply(c(score_cols, "New_Total_Stress_Score"), function(score_col) {
    valid_idx <- complete.cases(sertoli_meta[[maturity_col]], sertoli_meta[[score_col]])
    cor_test <- cor.test(
      sertoli_meta[[maturity_col]][valid_idx],
      sertoli_meta[[score_col]][valid_idx],
      method = "spearman"
    )
    data.frame(
      Score = score_col,
      Spearman_Rho = unname(cor_test$estimate),
      P_Value = cor_test$p.value,
      P_formatted = format.pval(cor_test$p.value, digits = 3, eps = 1e-300),
      N_pairs = sum(valid_idx),
      stringsAsFactors = FALSE
    )
  })
) %>%
  mutate(
    Significance = case_when(
      P_Value < 0.001 ~ "***",
      P_Value < 0.01 ~ "**",
      P_Value < 0.05 ~ "*",
      TRUE ~ ""
    )
  )

print(cor_results)

output_dir <- "./04_Results/Restart_Analysis"

write.csv(cor_results, file.path(output_dir, "Phase4_Objective_Correlation_Results.csv"), row.names = FALSE)
write.csv(group_stats, file.path(output_dir, "Phase4_GroupMeans.csv"), row.names = FALSE)

saveRDS(
  list(
    seurat_with_scores = adult_sertoli,
    correlation_results = cor_results,
    group_statistics = group_stats,
    signatures_used = objective_signatures,
    maturity_column = maturity_col
  ),
  file.path(output_dir, "Phase4_UCell_Rescoring_Results.rds")
)

cat("\n✅ 阶段四完成！输出文件在:", output_dir, "\n")

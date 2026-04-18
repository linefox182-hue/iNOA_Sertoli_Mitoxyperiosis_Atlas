suppressPackageStartupMessages({
  library(Seurat)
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

cat("=== 阶段一：R语言提取纯客观差异基因 (DEGs) ===\n")

cat("1. 加载成年严格队列支持细胞对象...\n")
adult_sertoli_seurat <- readRDS("./03_ProcessedData/GSE149512_AdultStrict_Sertoli_BaselineCalibrated.rds")

cat("2. 查看对象基本信息:\n")
print(adult_sertoli_seurat)

cat("\n3. 查看元数据列名:\n")
print(colnames(adult_sertoli_seurat@meta.data))

cat("\n4. 查看 Adult_Disease_Group 分布:\n")
print(table(adult_sertoli_seurat$Adult_Disease_Group))
cat("   对应样本:\n")
print(table(adult_sertoli_seurat$orig.ident, adult_sertoli_seurat$Adult_Disease_Group))

Idents(adult_sertoli_seurat) <- "Adult_Disease_Group"

cat("\n4.5. JoinLayers (Seurat v5 兼容)...\n")
adult_sertoli_seurat <- JoinLayers(adult_sertoli_seurat)

cat("\n5. 运行差异分析 (Adult_iNOA vs Adult_Normal 上调基因)...\n")
deg_results <- FindMarkers(
  adult_sertoli_seurat,
  ident.1 = "Adult_iNOA",
  ident.2 = "Adult_Normal",
  min.pct = 0.1,
  logfc.threshold = 0.25
)

cat("\n6. 差异分析结果概览:\n")
print(head(deg_results))
cat("总差异基因数:", nrow(deg_results), "\n")

cat("\n7. 严格过滤: P.adj < 0.05 且 log2FC > 0.25 (上调)...\n")
significant_up_genes <- subset(deg_results, p_val_adj < 0.05 & avg_log2FC > 0.25)

cat("显著上调基因数:", nrow(significant_up_genes), "\n")

deg_gene_list <- rownames(significant_up_genes)

cat("\n8. 显著上调基因列表 (前20个):\n")
print(head(deg_gene_list, 20))

cat("\n9. 总计基因数:", length(deg_gene_list), "\n")

output_dir <- "./04_Results/Restart_Analysis"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

output_file <- file.path(output_dir, "iNOA_Sertoli_Up_DEGs.txt")
write.table(deg_gene_list, file = output_file, quote = FALSE, row.names = FALSE, col.names = FALSE)

cat("\n✅ 已导出至:", output_file, "\n")
cat("   基因数量:", length(deg_gene_list), "\n")

if (length(deg_gene_list) >= 500 && length(deg_gene_list) <= 2000) {
  cat("   📊 基因数量在理想范围 (500~2000) 内！\n")
} else if (length(deg_gene_list) < 500) {
  cat("   ⚠️ 基因数量偏少 (<500)，可考虑放宽 logfc.threshold\n")
} else {
  cat("   ⚠️ 基因数量偏多 (>2000)，可考虑提高筛选标准\n")
}

saveRDS(deg_results, file.path(output_dir, "Phase1_DEG_Results_Full.rds"))
cat("\n完整 DEG 结果已保存为: Phase1_DEG_Results_Full.rds\n")

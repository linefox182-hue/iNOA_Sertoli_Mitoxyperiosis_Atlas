suppressPackageStartupMessages({
  library(igraph)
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

cat("=== 阶段三（修订版）：MCODE 拓扑学自动聚类 ===\n")

tsv_file <- "./04_Results/Restart_Analysis/string_interactions_short.tsv"
net_df <- read.delim(tsv_file, stringsAsFactors = FALSE, check.names = FALSE)

cat("1. 加载STRING网络:", nrow(net_df), "条边\n")
cat("   score 范围:", min(net_df$score), "~", max(net_df$score), "\n")

score_threshold <- 0.4
filtered_net <- subset(net_df, net_df$score >= score_threshold)
cat("2. 筛选置信度 >=", score_threshold, ":", nrow(filtered_net), "条边\n")

g <- graph_from_data_frame(
  filtered_net[, c("preferredName_A", "preferredName_B")],
  directed = FALSE
)
g <- simplify(g, remove.multiple = TRUE, remove.loops = TRUE)

cat("3. 构建igraph对象:\n")
cat("   节点:", vcount(g), "| 边:", ecount(g), "\n")

if (ecount(g) == 0) {
  stop("网络为空！请检查阈值设置。")
}

cat("\n--- MCODE 密度聚类 ---\n")

mcode_clusters <- list()
visited <- rep(FALSE, vcount(g))
names(visited) <- V(g)$name
cluster_id <- 0

current_g <- g
max_iter <- 150
max_clusters <- 20

for (iter in seq_len(max_iter)) {
  if (cluster_id >= max_clusters) break
  remaining_idx <- which(!visited)
  if (length(remaining_idx) < 3) break

  current_names <- names(remaining_idx)

  node_densities <- sapply(current_names, function(vname) {
    nbrs <- neighbors(current_g, vname)
    if (length(nbrs) < 2) return(0)
    ego_nodes <- c(vname, nbrs$name)
    ego_sub <- induced_subgraph(current_g, ego_nodes[ego_nodes %in% current_names])
    if (ecount(ego_sub) == 0) return(0)
    edge_density(ego_sub)
  })
  names(node_densities) <- current_names

  best_seed <- names(which.max(node_densities))
  seed_density <- max(node_densities)

  if (seed_density < 0.2) break

  cluster_genes <- c(best_seed)
  expand_queue <- setdiff(neighbors(current_g, best_seed)$name, cluster_genes)

  for (expansion in seq_len(20)) {
    if (length(expand_queue) == 0) break
    candidate_densities <- sapply(expand_queue, function(cand) {
      test_genes <- unique(c(cluster_genes, cand))
      test_genes_filtered <- test_genes[test_genes %in% V(current_g)$name]
      if (length(test_genes_filtered) < 3) return(0)
      test_sub <- induced_subgraph(current_g, test_genes_filtered)
      edge_density(test_sub)
    })

    density_threshold <- seed_density * 0.5
    accepted <- names(candidate_densities[candidate_densities >= density_threshold])

    if (length(accepted) > 0) {
      cluster_genes <- unique(c(cluster_genes, accepted))
      new_frontier <- unique(unlist(lapply(accepted, function(a) {
        neighbors(current_g, a)$name
      })))
      expand_queue <- setdiff(new_frontier, cluster_genes)
    } else {
      break
    }
  }

  cluster_genes <- cluster_genes[cluster_genes %in% V(g)$name]

  if (length(cluster_genes) >= 3) {
    cluster_id <- cluster_id + 1
    mcode_clusters[[cluster_id]] <- sort(unique(cluster_genes))

    cl_sub <- induced_subgraph(g, mcode_clusters[[cluster_id]])
    cl_dens <- round(edge_density(cl_sub), 4)
    cl_score <- round(cl_dens * length(mcode_clusters[[cluster_id]]), 2)

    cat(sprintf("  Cluster %d: %3d genes | density=%.3f | score=%.2f | Top5: %s\n",
                cluster_id, length(mcode_clusters[[cluster_id]]),
                cl_dens, cl_score,
                paste(head(names(sort(degree(cl_sub), decreasing = TRUE)), 5), collapse = ",")))

    visited[mcode_clusters[[cluster_id]]] <- TRUE
  } else {
    visited[best_seed] <- TRUE
  }
}

cat("\n共识别", length(mcode_clusters), "个 MCODE Cluster (>=3 genes)\n")

if (length(mcode_clusters) == 0) {
  warning("未找到MCODE聚类，尝试使用全部网络...")
  g_full <- graph_from_data_frame(
    net_df[, c("preferredName_A", "preferredName_B")],
    directed = FALSE
  )
  g_full <- simplify(g_full)

  louvain_full <- cluster_louvain(g_full)
  large_comms <- which(sizes(louvain_full) >= 10)

  cat("使用 Louvain 社区检测替代:\n")
  for (i in seq_along(large_comms)) {
    cid <- large_comms[i]
    comm_genes <- sort(V(g_full)$name[membership(louvain_full) == cid])
    cluster_id <- cluster_id + 1
    mcode_clusters[[cluster_id]] <- comm_genes
    cat(sprintf("  Community %d: %d genes\n", cluster_id, length(comm_genes)))
  }
}

cat("\n--- Hub 基因鉴定 ---\n")
hub_df <- data.frame()

for (cid in seq_along(mcode_clusters)) {
  cg <- mcode_clusters[[cid]]
  cs <- induced_subgraph(g, cg[cg %in% V(g)$name])

  deg_cs <- degree(cs)
  bet_cs <- betweenness(cs)

  top_deg <- head(names(sort(deg_cs, decreasing = TRUE)), 5)
  top_bet <- head(names(sort(bet_cs, decreasing = TRUE)), 3)

  hub_df <- rbind(hub_df, data.frame(
    Cluster = paste0("MCODE_C", cid),
    N_Genes = length(cg),
    Density = round(edge_density(cs), 4),
    MCODE_Score = round(edge_density(cs) * length(cg), 2),
    Hub_ByDegree = paste(top_deg, collapse = ", "),
    Hub_ByBetweenness = paste(top_bet, collapse = ", "),
    stringsAsFactors = FALSE
  ))
}
print(hub_df)

cat("\n--- 先验基因定位验证 ---\n")
prior_genes <- c("BAX", "RHOA", "TNFRSF1A", "BAK1", "BID", "TLR2", "TLR4",
                 "MYD88", "TJP1", "GJA1", "CLDN11", "CDC42", "JAM3",
                 "CXADR", "RICTOR")

location_df <- data.frame()
for (gene in prior_genes) {
  in_net <- gene %in% V(g)$name
  rec <- data.frame(Gene = gene, In_Network = ifelse(in_net, "YES", "NO"),
                    Degree = ifelse(in_net, degree(g, gene), NA),
                    MCODE_Cluster = NA, stringsAsFactors = FALSE)
  if (in_net) {
    for (cid in seq_along(mcode_clusters)) {
      if (gene %in% mcode_clusters[[cid]]) {
        rec$MCODE_Cluster <- paste0("MCODE_C", cid)
        break
      }
    }
  }
  location_df <- rbind(location_df, rec)
}
print(location_df)

output_dir <- "./04_Results/Restart_Analysis"
write.csv(hub_df, file.path(output_dir, "Phase3_MCODE_Summary.csv"), row.names = FALSE)
write.csv(location_df, file.path(output_dir, "Phase3_TargetGene_Location.csv"), row.names = FALSE)

for (cid in seq_along(mcode_clusters)) {
  write.table(mcode_clusters[[cid]],
              file.path(output_dir, paste0("Phase3_MCODE_C", cid, "_Genes.txt")),
              quote = FALSE, row.names = FALSE, col.names = FALSE)
}

cat("\n--- 各Cluster基因列表预览 ---\n")
for (cid in seq_along(mcode_clusters)) {
  genes <- mcode_clusters[[cid]]
  cat(sprintf("[MCODE_C%d] (%d genes): %s\n",
              cid, length(genes),
              paste(head(genes, 15), collapse = ", ")))
  if (length(genes) > 15) cat(sprintf("   ... + %d more\n", length(genes) - 15))
}

saveRDS(list(
  clusters = mcode_clusters,
  hub_summary = hub_df,
  target_location = location_df,
  graph = g
), file.path(output_dir, "Phase3_MCODE_Results.rds"))

cat("\n✅ 阶段三完成！输出文件在:", output_dir, "\n")

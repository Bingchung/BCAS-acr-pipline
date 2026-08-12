# SSN 网络图共用函数与常量（由 19_export_ssn_networks.R 与 20_export_submission_manuscript.R 共享）
# - get_sting_genes: 读取 STING/IFN 主题基因集（用于过滤展示边）
# - build_net: 构建边表（hub 过滤 + 每 hub 前 N 条边；T1 按 |deltaPCC|、T2 按共识次数）
# - plot_net: ggplot 网络图（节点类别颜色、|deltaPCC| 线宽、可选图例）
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(igraph)
})

FONT_NET <- "Arial"

hub_genes <- c("Irf3", "Tbk1", "Rsad2", "Stat1", "Irf7", "Cxcl10",
               "Ifnar1", "Zbp1", "Isg15", "Ifit1", "Cgas", "Sting1")
sensor_adaptor <- c("cgas", "sting1", "tmem173", "mb21d1", "tbk1", "zbp1", "ddx58",
                    "dhx58", "mavs", "ifnar1", "ifnar2", "trim21", "ddx3x")
tf_amplifier <- c("irf1", "irf3", "irf7", "irf9", "stat1", "stat2", "irgm1", "irgm2")
isg_effector <- c("rsad2", "cxcl10", "isg15", "ifit1", "ifit2", "ifit3", "oas1a", "oas1b",
                  "oas1g", "oas2", "oas3", "oasl1", "oasl2", "mx1", "mx2", "usp18",
                  "gbp1", "gbp2", "gbp3", "gbp5", "ifi44", "ifi44l", "ifitm1", "ifitm3",
                  "rtp4", "eif2ak2", "pml", "bst2")

get_sting_genes <- function(root) {
  theme_genes <- fread(file.path(root, "results/ssn/focus_inflammation_vascular_lipid/theme_gene_sets.tsv"), sep = "\t")
  tolower(theme_genes[theme == "sting_ifn"]$gene)
}

build_net <- function(edge_file, sting_genes, min_n = 0L, top_partners = 4L, sample_dir = NULL) {
  e <- fread(edge_file, sep = "\t")
  if ("n_samples" %in% names(e)) e <- e[n_samples >= min_n]
  e[, a := sub("\\+.*", "", edge)]
  e[, b := sub(".*\\+", "", edge)]
  keep <- tolower(e$a) %in% sting_genes | tolower(e$b) %in% sting_genes
  e <- e[keep]
  if ("mean_deltaPCC_BA" %in% names(e)) {
    e[, delta := mean_deltaPCC_BA]
  } else if (!is.null(sample_dir)) {
    files <- list.files(sample_dir, pattern = "\\.txt$", full.names = TRUE)
    dp <- rbindlist(lapply(files, function(fp) {
      d <- fread(fp, sep = "\t")
      d[, edge := paste(pmin(Gene1, Gene2), pmax(Gene1, Gene2), sep = "+")]
      # STRING 背景可能同时包含两个方向；先在动物内折叠为一条无向边。
      d[, .(deltaPCC = mean(deltaPCC)), by = edge]
    }))
    dp <- dp[, .(delta = mean(deltaPCC, na.rm = TRUE)), by = edge]
    e <- merge(e, dp, by = "edge", all.x = TRUE)
    if (anyNA(e$delta)) {
      stop("共识边无法在样本级 SSN 输出中匹配 deltaPCC。", call. = FALSE)
    }
  } else {
    e[, delta := 1]
  }
  has_n <- "n_samples" %in% names(e)
  if (!has_n) {
    e[, n_samples := 1L]
  }
  e[, hub_a := a %in% hub_genes]
  e[, hub_b := b %in% hub_genes]
  e <- e[hub_a | hub_b]
  # 选边：T2 按共识次数 n_samples（稳定基因集）；T1 无共识概念，按涌现幅度 |deltaPCC|
  e[, rank_val := if (has_n) n_samples else abs(delta)]
  setorderv(e, "rank_val", order = -1L)
  e[, hub_key := ifelse(hub_a, a, b)]
  e[, rank_hub := frank(-rank_val, ties.method = "first"), by = hub_key]
  e <- e[rank_hub <= top_partners]
  e[, rank_val := NULL]
  e <- e[, .(a, b, n_samples, delta)]
  e <- e[!duplicated(e)]
  list(edges = e)
}

canonicalize_net_edges <- function(edges) {
  required <- c("a", "b", "delta")
  missing <- setdiff(required, names(edges))
  if (length(missing) || !nrow(edges)) {
    stop("网络边表为空或缺少 a、b、delta 字段。", call. = FALSE)
  }

  canonical <- copy(edges)
  if (anyNA(canonical[, ..required])) {
    stop("网络边表的端点或 delta 不能包含 NA。", call. = FALSE)
  }
  canonical[, `:=`(
    node_a = pmin(as.character(a), as.character(b)),
    node_b = pmax(as.character(a), as.character(b))
  )]
  canonical[, `:=`(a = node_a, b = node_b)]
  canonical[, c("node_a", "node_b") := NULL]

  # igraph 不保证无向边端点顺序；先规范化键，避免合并时静默丢边。
  conflicts <- canonical[, .(n_delta = uniqueN(delta)), by = .(a, b)][n_delta > 1L]
  if (nrow(conflicts)) {
    stop("同一无向边存在冲突的 delta 值。", call. = FALSE)
  }
  unique(canonical, by = c("a", "b", "delta"))
}

plot_net <- function(edges, title, subtitle = NULL, seed = 42L, show_legend = TRUE, font = FONT_NET) {
  edge_values <- canonicalize_net_edges(edges)
  g <- graph_from_data_frame(edge_values[, .(a, b)], directed = FALSE)
  set.seed(seed)
  lay <- layout_with_fr(g)
  deg <- igraph::degree(g)
  nd <- data.table(gene = V(g)$name, x = lay[, 1], y = lay[, 2], degree = as.integer(deg))
  nd[, node_class := fifelse(tolower(gene) %in% sensor_adaptor, "Sensor / adaptor",
                      fifelse(tolower(gene) %in% tf_amplifier, "TF / amplifier",
                      fifelse(tolower(gene) %in% isg_effector, "ISG / effector", "Partner")))]
  el <- as.data.table(as_edgelist(g))
  setnames(el, c("a", "b"))
  el[, `:=`(a = pmin(a, b), b = pmax(a, b))]
  el <- merge(el, edge_values[, .(a, b, delta)], by = c("a", "b"), all.x = TRUE)
  if (anyNA(el$delta)) {
    stop("网络布局边与效应值合并失败。", call. = FALSE)
  }
  el <- merge(el, nd[, .(a = gene, x1 = x, y1 = y)], by = "a")
  el <- merge(el, nd[, .(b = gene, x2 = x, y2 = y)], by = "b")
  ggplot() +
    geom_segment(data = el, aes(x = x1, y = y1, xend = x2, yend = y2,
                                 linewidth = abs(delta)),
                 color = "grey55", alpha = 0.85) +
    scale_linewidth_continuous(range = c(0.3, 2.2), name = "|deltaPCC|") +
    geom_point(data = nd, aes(x, y, size = degree, fill = node_class),
               shape = 21, color = "grey30", stroke = 0.4) +
    scale_fill_manual(values = c("Sensor / adaptor" = "#E64B35",
                                 "TF / amplifier" = "#E69F00",
                                 "ISG / effector" = "#4DBBD5",
                                 "Partner" = "#BDBDBD")) +
    scale_size_continuous(range = c(3, 10), guide = "none") +
    geom_text(data = nd, aes(x, y, label = gene), size = 3.4, family = font, vjust = -1.0) +
    labs(title = title, subtitle = subtitle) +
    theme_void(base_family = font) +
    theme(plot.title = element_text(size = 13, face = "bold", hjust = 0.5, family = font),
          plot.subtitle = element_text(size = 10, hjust = 0.5, family = font),
          legend.position = if (show_legend) "bottom" else "none",
          legend.title = element_text(size = 9),
          legend.box = "horizontal")
}

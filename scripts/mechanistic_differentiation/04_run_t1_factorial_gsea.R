#!/usr/bin/env Rscript
# 机制分化分析：Phase 4 —— T1 四组 BCAS x Acr factorial GSEA
# 输入:
#   results/mouse_first_batch_count/de_all_contrasts.tsv（T1 四组全部对比）
#   data/reference/gene_sets/sad_mechanism_axes_mouse.gmt（7+3 轴）
#   data/reference/gene_sets/*.gmt（106 内部子通路）
#   config/mechanistic_differentiation.yml（contrast 角色定义）
# 输出:
#   results/mechanistic_differentiation/03_t1_factorial/gene_level_statistics.tsv
#   results/mechanistic_differentiation/03_t1_factorial/T1_factorial_axis_fgsea.tsv
#   results/mechanistic_differentiation/03_t1_factorial/T1_factorial_internal_pathway_fgsea.tsv
# 方法:
#   statistic = sign(logFC) x sqrt(QLF F)（与 count 主线一致，de_all_contrasts 的 statistic 列已是该值）
#   fgseaMultilevel；轴 minSize=3/maxSize=5000，内部通路 minSize=10/maxSize=500（与既有 count 流水线一致）
#   seed=20260809（见 config）
suppressPackageStartupMessages({
  library(data.table)
  library(fgsea)
})

args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args) >= 1) args[1] else "."
out_dir <- file.path(root, "results/mechanistic_differentiation/03_t1_factorial")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

cfg <- yaml::yaml.load(readChar(
  file.path(root, "config/mechanistic_differentiation.yml"),
  file.info(file.path(root, "config/mechanistic_differentiation.yml"))$size,
  useBytes = TRUE))

read_gmt_local <- function(path) {
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
  fields <- strsplit(lines[nzchar(lines)], "\t", fixed = FALSE)
  fields <- fields[lengths(fields) >= 3L]
  sets <- lapply(fields, function(x) unique(x[-c(1L, 2L)]))
  names(sets) <- vapply(fields, `[[`, character(1), 1L)
  if (anyDuplicated(names(sets))) stop("GMT 基因集名称必须唯一: ", path)
  sets
}

build_ranked <- function(de, cid) {
  sub <- de[contrast_id == cid]
  sub <- sub[tested %in% c(TRUE, "TRUE") & is.finite(statistic)]
  sub <- sub[!duplicated(gene_id)]
  if (anyDuplicated(sub$gene_id)) stop("统计量 gene_id 重复: ", contrast_id)
  setNames(sub$statistic, sub$gene_id)
}

run_fgsea <- function(ranked, sets, min_size, max_size, seed, eps) {
  set.seed(as.integer(seed))
  res <- fgseaMultilevel(pathways = sets, stats = ranked,
                         minSize = min_size, maxSize = max_size, eps = eps)
  res <- as.data.frame(res, stringsAsFactors = FALSE)
  res$leading_edge <- vapply(res$leadingEdge, function(x) paste(x, collapse = ";"),
                             character(1))
  res$leadingEdge <- NULL
  names(res) <- sub("pval", "p_value", names(res), fixed = TRUE)
  names(res) <- sub("padj", "fdr", names(res), fixed = TRUE)
  res[, c("pathway", "p_value", "fdr", "log2err", "ES", "NES", "size", "leading_edge")]
}

# ---- 输入 ----
de <- fread(file.path(root, "results/mouse_first_batch_count/de_all_contrasts.tsv"),
            sep = "\t")
stopifnot(unique(de$analysis_variant) == "four_group_unadjusted")

contrast_def <- rbindlist(cfg$t1_factorial$contrasts)
stopifnot(all(contrast_def$id %in% unique(de$contrast_id)))

axis_gmt <- file.path(root, "data/reference/gene_sets/sad_mechanism_axes_mouse.gmt")
manifest <- fread(file.path(root, "data/reference/gene_sets/sad_mechanism_axes_manifest.tsv"),
                  sep = "\t")

# 内部子通路 ID（与 compare_count_axis_fgsea.R 同规则）
pathway_id_re <- "^[A-Z][A-Z0-9_]+$"
internal_ids <- unique(unlist(lapply(strsplit(manifest$source_sets, ";"), function(x) {
  x <- trimws(x); x[grepl(pathway_id_re, x)]
})))

gmt_files <- c(
  hallmark   = "data/reference/gene_sets/hallmark_mouse_2026.1.gmt",
  reactome   = "data/reference/gene_sets/reactome_mouse_2026.1.gmt",
  go_bp      = "data/reference/gene_sets/go_bp_mouse_2026.1.gmt",
  go_cc      = "data/reference/gene_sets/go_cc_mouse_2026.1.gmt",
  go_mf      = "data/reference/gene_sets/go_mf_mouse_2026.1.gmt",
  kegg_medicus = "data/reference/gene_sets/kegg_medicus_mouse_ensembl116.gmt",
  kegg_legacy  = "data/reference/gene_sets/kegg_legacy_mouse_ensembl116.gmt",
  acrolein     = "data/reference/gene_sets/acrolein_exploratory_mouse_v1.gmt"
)
all_sets <- list()
for (f in gmt_files) {
  all_sets <- c(all_sets, read_gmt_local(file.path(root, f)))
}
internal_sets <- all_sets[names(all_sets) %in% internal_ids]
cat("内部子通路基因集加载: 目标", length(internal_ids),
    "，小鼠 GMT 中存在", length(internal_sets),
    "，缺失 ", length(setdiff(internal_ids, names(all_sets))), "\n")

axis_sets <- read_gmt_local(axis_gmt)

# ---- 基因级统计表 ----
gene_out <- de[, .(contrast_id, gene_id, symbol, gene_type, log_fc, statistic,
                   ql_f, p_value, fdr, tested)]
gene_out <- gene_out[contrast_id %in% contrast_def$id]
gene_out[, role := contrast_def$role[match(contrast_id, contrast_def$id)]]
setorderv(gene_out, c("contrast_id", "p_value"))
fwrite(gene_out, file.path(out_dir, "gene_level_statistics.tsv"), sep = "\t")
cat("基因级统计: ", nrow(gene_out), " 行 -> ",
    file.path(out_dir, "gene_level_statistics.tsv"), "\n")

# ---- fgsea ----
eps <- as.numeric(cfg$count_method$fgsea$eps)
# 种子：BA vs Sham 复用归档流水线种子以便精确复现（轴=seed_T1，内部=count 流水线 seed）；
# 其余对比使用 factorial 种子。
seed_axis_ba <- as.integer(cfg$count_method$fgsea$seed_T1)
seed_internal_ba <- 20260801L  # 与 config/mouse_first_batch_count.yml fgsea_seed 一致
seed_other <- as.integer(cfg$count_method$fgsea$seed_factorial)

axis_rows <- list()
internal_rows <- list()
for (i in seq_len(nrow(contrast_def))) {
  cid <- contrast_def$id[i]
  ranked <- build_ranked(de, cid)
  cat("对比 ", cid, ": 排名基因 ", length(ranked), "\n")

  seed_axis <- if (cid == "BCAS_Acr_vs_Sham") seed_axis_ba else seed_other
  seed_internal <- if (cid == "BCAS_Acr_vs_Sham") seed_internal_ba else seed_other
  ra <- run_fgsea(ranked, axis_sets, 3L, 5000L, seed_axis, eps)
  ra$contrast_id <- cid
  ra$role <- contrast_def$role[i]
  axis_rows[[cid]] <- ra

  ri <- run_fgsea(ranked, internal_sets, 10L, 500L, seed_internal, eps)
  ri$contrast_id <- cid
  ri$role <- contrast_def$role[i]
  internal_rows[[cid]] <- ri
}

axis_out <- rbindlist(axis_rows)
axis_out[, axis := pathway]
axis_out[, pathway := NULL]
setcolorder(axis_out, c("axis", "contrast_id", "role", "p_value", "fdr", "log2err",
                        "ES", "NES", "size", "leading_edge"))
setorderv(axis_out, c("contrast_id", "p_value"))
fwrite(axis_out, file.path(out_dir, "T1_factorial_axis_fgsea.tsv"), sep = "\t")

internal_out <- rbindlist(internal_rows)
internal_out[, axis := manifest$axis[match(pathway, unlist(strsplit(manifest$source_sets, ";")))]]
# axis 归属修正：一个 pathway 只属于一个轴（manifest 唯一匹配）
pathway_axis <- unique(data.table(
  pathway = unlist(lapply(manifest$source_sets, function(x) trimws(strsplit(x, ";")[[1]]))),
  axis = rep(manifest$axis, lengths(strsplit(manifest$source_sets, ";")))
))
internal_out[, axis := NULL]
internal_out <- merge(internal_out, pathway_axis, by = "pathway", all.x = TRUE)
setcolorder(internal_out, c("pathway", "axis", "contrast_id", "role", "p_value",
                            "fdr", "log2err", "ES", "NES", "size", "leading_edge"))
setorderv(internal_out, c("contrast_id", "p_value"))
fwrite(internal_out, file.path(out_dir, "T1_factorial_internal_pathway_fgsea.tsv"), sep = "\t")

# ---- 健全性校验: BCAS_Acr_vs_Sham 轴级应复现 count_axis_fgsea.tsv month1 ----
arch <- fread(file.path(root, "results/count_axis_comparison/count_axis_fgsea.tsv"),
              sep = "\t")
arch1 <- arch[timepoint == "month1" & analysis == "count"]
ba <- axis_out[contrast_id == "BCAS_Acr_vs_Sham"]
m <- merge(ba[, .(axis, NES_new = NES, fdr_new = fdr)],
           arch1[, .(axis, NES_arch = NES, fdr_arch = fdr)], by = "axis")
cat("健全性校验（BA vs Sham 轴级 vs 归档 month1）: ",
    "Spearman=", round(cor(m$NES_new, m$NES_arch, method = "spearman"), 6),
    ", max|ΔNES|=", round(max(abs(m$NES_new - m$NES_arch), na.rm = TRUE), 8),
    " (n=", nrow(m), ")\n", sep = "")

cat("轴级 factorial fgsea: ", nrow(axis_out), " 行 -> ",
    file.path(out_dir, "T1_factorial_axis_fgsea.tsv"), "\n")
cat("内部子通路 factorial fgsea: ", nrow(internal_out), " 行 -> ",
    file.path(out_dir, "T1_factorial_internal_pathway_fgsea.tsv"), "\n")

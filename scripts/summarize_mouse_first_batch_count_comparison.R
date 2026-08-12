#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
project_root <- normalizePath(if (length(args)) args[[1L]] else ".", mustWork = TRUE)
setwd(project_root)

r_files <- sort(list.files(file.path(project_root, "R"), pattern = "[.]R$", full.names = TRUE))
invisible(lapply(r_files, sys.source, envir = globalenv()))
required_packages <- c("data.table", "edgeR", "jsonlite", "yaml")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop("缺少第一批count比较汇总依赖：", paste(missing_packages, collapse = ", "))
}

config <- read_yaml_config(file.path(project_root, "config", "mouse_first_batch_count.yml"))
resolve_path <- function(path) file.path(project_root, path)
output_dir <- resolve_path(config$output_dir)

main_de <- data.table::fread(
  file.path(output_dir, "de_BCAS_Acr_vs_Sham.tsv"),
  data.table = FALSE, check.names = FALSE
)
camera <- data.table::fread(
  file.path(output_dir, "camera.tsv"), data.table = FALSE, check.names = FALSE
)
main_fgsea <- data.table::fread(
  file.path(output_dir, "fgsea.tsv"), data.table = FALSE, check.names = FALSE
)
sensitivity_fgsea <- data.table::fread(
  file.path(output_dir, "sensitivity", "fgsea_sensitivity.tsv"),
  data.table = FALSE, check.names = FALSE
)

pathway_robustness <- build_mouse_first_batch_pathway_robustness(
  camera, main_fgsea, sensitivity_fgsea
)
atomic_write_tsv(pathway_robustness, file.path(output_dir, "pathway_robustness.tsv"))

previous_pathway <- data.table::fread(
  resolve_path(config$input$previous_pathway_robustness),
  data.table = FALSE, check.names = FALSE
)
pathway_comparison <- compare_mouse_first_batch_pathways(
  pathway_robustness, previous_pathway
)
atomic_write_tsv(
  pathway_comparison,
  file.path(output_dir, "previous_tpm_pathway_comparison.tsv")
)

previous_de <- data.table::fread(
  resolve_path(config$input$previous_de), data.table = FALSE, check.names = FALSE
)
gene_comparison <- compare_mouse_first_batch_gene_effects(main_de, previous_de)
atomic_write_tsv(
  gene_comparison,
  file.path(output_dir, "previous_tpm_gene_comparison.tsv")
)

count_matrix <- data.table::fread(
  resolve_path(config$input$counts), data.table = FALSE, check.names = FALSE
)
expected_matrix <- data.table::fread(
  resolve_path(config$input$expected_counts), data.table = FALSE, check.names = FALSE
)
tpm_matrix <- data.table::fread(
  resolve_path(config$input$tpm), data.table = FALSE, check.names = FALSE
)
manifest <- data.table::fread(
  resolve_path(config$input$metadata), data.table = FALSE, check.names = FALSE
)
manifest <- validate_mouse_first_batch_manifest(manifest)

previous_fdr <- previous_de[
  previous_de$tested %in% TRUE & previous_de$fdr < 0.05,
  c("gene_id", "symbol", "log_fc", "p_value", "fdr"),
  drop = FALSE
]
current_position <- match(previous_fdr$gene_id, main_de$gene_id)
matrix_position <- match(previous_fdr$gene_id, count_matrix$gene_id)
previous_fdr_audit <- data.frame(
  gene_id = previous_fdr$gene_id,
  symbol = previous_fdr$symbol,
  previous_tpm_log_fc = previous_fdr$log_fc,
  previous_tpm_p_value = previous_fdr$p_value,
  previous_tpm_fdr = previous_fdr$fdr,
  present_in_current_matrix = !is.na(matrix_position),
  tested_in_current_count = !is.na(current_position),
  current_count_log_fc = main_de$log_fc[current_position],
  current_count_p_value = main_de$p_value[current_position],
  current_count_fdr = main_de$fdr[current_position],
  exclusion_reason = ifelse(
    is.na(matrix_position), "GENCODE M39矩阵缺失",
    ifelse(is.na(current_position), "未通过edgeR表达过滤", "进入当前count模型")
  ),
  stringsAsFactors = FALSE
)
atomic_write_tsv(
  previous_fdr_audit,
  file.path(output_dir, "previous_tpm_fdr_gene_audit.tsv")
)

top_gene_ids <- unique(c(
  main_de$gene_id[order(main_de$p_value)][seq_len(min(20L, nrow(main_de)))],
  previous_fdr$gene_id
))
selection_reason <- vapply(top_gene_ids, function(gene_id) {
  reasons <- character()
  if (gene_id %in% main_de$gene_id[main_de$fdr < 0.05]) {
    reasons <- c(reasons, "current_count_fdr")
  }
  if (gene_id %in% main_de$gene_id[order(main_de$p_value)][seq_len(min(20L, nrow(main_de)))]) {
    reasons <- c(reasons, "current_count_top20_p")
  }
  if (gene_id %in% previous_fdr$gene_id) {
    reasons <- c(reasons, "previous_tpm_fdr")
  }
  paste(reasons, collapse = ";")
}, character(1))
names(selection_reason) <- top_gene_ids

abundance_rows <- lapply(top_gene_ids, function(gene_id) {
  expected_position <- match(gene_id, expected_matrix$gene_id)
  count_position <- match(gene_id, count_matrix$gene_id)
  tpm_position <- match(gene_id, tpm_matrix$gene_id)
  if (anyNA(c(expected_position, count_position, tpm_position))) return(NULL)
  data.frame(
    gene_id = gene_id,
    symbol = expected_matrix$symbol[[expected_position]],
    selection_reason = selection_reason[[gene_id]],
    sample_id = manifest$sample_id,
    group = manifest$group,
    sequencing_run_head = manifest$sequencing_run_head,
    expected_count = as.numeric(expected_matrix[expected_position, manifest$sample_id]),
    length_scaled_count = as.numeric(count_matrix[count_position, manifest$sample_id]),
    tpm = as.numeric(tpm_matrix[tpm_position, manifest$sample_id]),
    stringsAsFactors = FALSE
  )
})
top_gene_abundance <- do.call(rbind, abundance_rows)
atomic_write_tsv(
  top_gene_abundance,
  file.path(output_dir, "top_gene_abundance_audit.tsv")
)

# 与主模型相同的过滤和TMM归一化用于报告PCA方差，避免直接对原始count做PCA。
bundle <- read_mouse_first_batch_count_bundle(resolve_path(config$input$counts), manifest)
main_fit <- fit_mouse_first_batch_count(bundle$counts, manifest, adjust_run = FALSE)
log_cpm <- edgeR::cpm(main_fit$dge, log = TRUE, prior.count = 2)
pca <- stats::prcomp(t(log_cpm), scale. = FALSE)
pca_percent <- 100 * pca$sdev^2 / sum(pca$sdev^2)
pca_variance <- data.frame(
  component = paste0("PC", seq_along(pca_percent)),
  variance_percent = pca_percent,
  cumulative_variance_percent = cumsum(pca_percent),
  stringsAsFactors = FALSE
)
atomic_write_tsv(pca_variance, file.path(output_dir, "pca_variance.tsv"))

finite_gene <- is.finite(gene_comparison$previous_tpm_log_fc) &
  is.finite(gene_comparison$current_count_log_fc)
gene_summary <- list(
  common_tested_genes = sum(finite_gene),
  log_fc_pearson = stats::cor(
    gene_comparison$previous_tpm_log_fc[finite_gene],
    gene_comparison$current_count_log_fc[finite_gene]
  ),
  log_fc_spearman = stats::cor(
    gene_comparison$previous_tpm_log_fc[finite_gene],
    gene_comparison$current_count_log_fc[finite_gene],
    method = "spearman"
  ),
  direction_agreement = mean(gene_comparison$same_direction[finite_gene]),
  previous_tpm_nominal = sum(gene_comparison$previous_tpm_p_value < 0.05),
  current_count_nominal = sum(gene_comparison$current_count_p_value < 0.05),
  both_nominal = sum(
    gene_comparison$previous_tpm_p_value < 0.05 &
      gene_comparison$current_count_p_value < 0.05
  ),
  previous_tpm_fdr = sum(gene_comparison$previous_tpm_fdr < 0.05),
  current_count_fdr = sum(gene_comparison$current_count_fdr < 0.05),
  both_fdr = sum(
    gene_comparison$previous_tpm_fdr < 0.05 &
      gene_comparison$current_count_fdr < 0.05
  )
)

finite_pathway <- is.finite(pathway_comparison$previous_tpm_nes) &
  is.finite(pathway_comparison$current_count_nes)
pathway_summary <- list(
  common_finite_pathways = sum(finite_pathway),
  nes_pearson = stats::cor(
    pathway_comparison$previous_tpm_nes[finite_pathway],
    pathway_comparison$current_count_nes[finite_pathway]
  ),
  nes_spearman = stats::cor(
    pathway_comparison$previous_tpm_nes[finite_pathway],
    pathway_comparison$current_count_nes[finite_pathway],
    method = "spearman"
  ),
  direction_agreement = mean(pathway_comparison$same_direction[finite_pathway]),
  previous_tpm_robust = sum(pathway_comparison$previous_tpm_robust),
  current_count_robust_unadjusted = sum(pathway_comparison$current_count_robust),
  both_unadjusted_robust = sum(pathway_comparison$both_unadjusted_robust),
  current_robust_including_run = sum(pathway_comparison$current_robust_including_run)
)

summary_path <- file.path(output_dir, "analysis_summary.json")
summary <- jsonlite::read_json(summary_path, simplifyVector = TRUE)
summary$robust_unadjusted_pathways <- sum(pathway_robustness$robust_unadjusted)
summary$robust_including_run_pathways <- sum(pathway_robustness$robust_including_run)
summary$previous_tpm_gene_comparison <- gene_summary
summary$previous_tpm_pathway_comparison <- pathway_summary
summary$top_gene_caveat <- paste0(
  "唯一主模型FDR基因Gm74587在Sham三只均为0，",
  "且直接6只和全部逐只留一模型均未达FDR。"
)
jsonlite::write_json(summary, summary_path, pretty = TRUE, auto_unbox = TRUE)

cat(
  "第一批count比较汇总完成：",
  sum(pathway_robustness$robust_unadjusted), "条未校正稳健通路，",
  sum(pathway_robustness$robust_including_run), "条同时通过run校正。\n",
  sep = ""
)

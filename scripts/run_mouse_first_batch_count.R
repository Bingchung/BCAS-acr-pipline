#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
project_root <- normalizePath(if (length(args)) args[[1L]] else ".", mustWork = TRUE)
setwd(project_root)

r_files <- sort(list.files(file.path(project_root, "R"), pattern = "[.]R$", full.names = TRUE))
invisible(lapply(r_files, sys.source, envir = globalenv()))
required_packages <- c(
  "data.table", "digest", "edgeR", "fgsea", "jsonlite", "limma", "yaml"
)
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop("缺少第一批小鼠count分析依赖：", paste(missing_packages, collapse = ", "))
}

config <- read_yaml_config(file.path(project_root, "config", "mouse_first_batch_count.yml"))
resolve_path <- function(path) file.path(project_root, path)
output_dir <- resolve_path(config$output_dir)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(output_dir, "sensitivity"), recursive = TRUE, showWarnings = FALSE)

manifest <- data.table::fread(
  resolve_path(config$input$metadata), data.table = FALSE, check.names = FALSE
)
manifest <- validate_mouse_first_batch_manifest(manifest)
bundle <- read_mouse_first_batch_count_bundle(
  resolve_path(config$input$counts), manifest
)

main_fit <- fit_mouse_first_batch_count(bundle$counts, manifest, adjust_run = FALSE)
main_tables <- lapply(colnames(main_fit$contrast), function(contrast_id) {
  mouse_first_batch_count_de_table(
    main_fit, contrast_id, bundle$annotation, "four_group_unadjusted"
  )
})
names(main_tables) <- colnames(main_fit$contrast)
de_all <- do.call(rbind, main_tables)
rownames(de_all) <- NULL
main_de <- main_tables[[config$model$primary_contrast]]
atomic_write_tsv(de_all, file.path(output_dir, "de_all_contrasts.tsv"))
atomic_write_tsv(main_de, file.path(output_dir, "de_BCAS_Acr_vs_Sham.tsv"))

# 直接6只和逐只留一不借用其他处理组估计离散度，用于衡量小样本稳定性。
primary_ids <- manifest$sample_id[manifest$group %in% c("Sham", "BCAS-Acr")]
sensitivity_specs <- c(list(direct_6 = character()), stats::setNames(
  lapply(primary_ids, function(sample) sample), paste0("leave_", primary_ids)
))
sensitivity_fits <- lapply(sensitivity_specs, function(excluded) {
  fit_mouse_first_batch_primary_count(bundle$counts, manifest, excluded = excluded)
})
sensitivity_tables <- lapply(names(sensitivity_fits), function(id) {
  mouse_first_batch_count_de_table(
    sensitivity_fits[[id]], "BCAS_Acr_vs_Sham", bundle$annotation, id
  )
})
names(sensitivity_tables) <- names(sensitivity_fits)
for (id in names(sensitivity_tables)) {
  atomic_write_tsv(
    sensitivity_tables[[id]],
    file.path(output_dir, "sensitivity", paste0(id, "_de.tsv"))
  )
}

aligned_summary <- function(reference, current, id, excluded, adjusted_for_run) {
  position <- match(reference$gene_id, current$gene_id)
  valid <- !is.na(position)
  data.frame(
    sensitivity_id = id,
    excluded_samples = paste(excluded, collapse = ";"),
    adjusted_for_run = adjusted_for_run,
    tested_genes = sum(valid),
    pearson_log_fc = stats::cor(reference$log_fc[valid], current$log_fc[position[valid]]),
    spearman_statistic = stats::cor(
      reference$statistic[valid], current$statistic[position[valid]], method = "spearman"
    ),
    direction_agreement = mean(
      sign(reference$log_fc[valid]) == sign(current$log_fc[position[valid]])
    ),
    nominal_p_below_0_05 = sum(current$p_value < 0.05),
    fdr_below_0_05 = sum(current$fdr < 0.05),
    stringsAsFactors = FALSE
  )
}
sensitivity_summary <- do.call(rbind, lapply(names(sensitivity_tables), function(id) {
  aligned_summary(
    main_de, sensitivity_tables[[id]], id, sensitivity_specs[[id]], FALSE
  )
}))

adjusted_fit <- NULL
adjusted_de <- NULL
if (isTRUE(config$model$run_adjusted_sensitivity)) {
  adjusted_fit <- fit_mouse_first_batch_count(bundle$counts, manifest, adjust_run = TRUE)
  adjusted_de <- mouse_first_batch_count_de_table(
    adjusted_fit, "BCAS_Acr_vs_Sham", bundle$annotation, "four_group_run_adjusted"
  )
  atomic_write_tsv(
    adjusted_de,
    file.path(output_dir, "sensitivity", "four_group_run_adjusted_de.tsv")
  )
  sensitivity_summary <- rbind(
    sensitivity_summary,
    aligned_summary(main_de, adjusted_de, "four_group_run_adjusted", "", TRUE)
  )
}
atomic_write_tsv(
  sensitivity_summary,
  file.path(output_dir, "sensitivity", "gene_level_sensitivity_summary.tsv")
)

# 去除唯一跨run桥接样本C55后，四组+run设计应当秩亏，明确校正依赖单只小鼠。
without_c55 <- manifest[manifest$sample_id != "C55", , drop = FALSE]
without_c55$group <- factor(
  without_c55$group, levels = c("Sham", "BCAS", "Acr", "BCAS-Acr")
)
rank_design <- cbind(
  stats::model.matrix(~ 0 + group, without_c55),
  run = as.integer(without_c55$sequencing_run_head != "LH00373:135")
)
run_adjustment_audit <- data.frame(
  design = c("all_12_four_group_plus_run", "leave_C55_four_group_plus_run"),
  n_samples = c(nrow(manifest), nrow(without_c55)),
  design_columns = c(ncol(adjusted_fit$design), ncol(rank_design)),
  design_rank = c(qr(adjusted_fit$design)$rank, qr(rank_design)$rank),
  full_rank = c(
    qr(adjusted_fit$design)$rank == ncol(adjusted_fit$design),
    qr(rank_design)$rank == ncol(rank_design)
  ),
  interpretation = c(
    "C55跨run桥接使模型形式上可估计",
    "去除C55后run与BCAS-Acr完全混杂，证明校正依赖单只桥接样本"
  ),
  stringsAsFactors = FALSE
)
atomic_write_tsv(run_adjustment_audit, file.path(output_dir, "run_adjustment_audit.tsv"))

collections <- lapply(config$pathway$collections, function(collection) {
  read_gmt(resolve_path(collection$path))
})
collection_min_sizes <- vapply(config$pathway$collections, function(collection) {
  as.integer(collection$min_size %||% config$pathway$min_size)
}, integer(1))

run_count_pathways <- function(fitted, de, variant, run_camera_test = FALSE) {
  camera_tables <- list()
  fgsea_tables <- list()
  for (collection_name in names(collections)) {
    min_size <- collection_min_sizes[[collection_name]]
    if (isTRUE(run_camera_test)) {
      indices <- limma::ids2indices(collections[[collection_name]], rownames(fitted$dge))
      camera <- edgeR::camera.DGEList(
        fitted$dge, index = indices, design = fitted$design,
        contrast = fitted$contrast[, "BCAS_Acr_vs_Sham"],
        inter.gene.cor = config$pathway$camera_inter_gene_cor,
        sort = FALSE
      )
      camera_tables[[collection_name]] <- data.frame(
        pathway = rownames(camera), n_genes = camera$NGenes,
        direction = camera$Direction, p_value = camera$PValue, fdr = camera$FDR,
        collection = collection_name, analysis_variant = variant,
        stringsAsFactors = FALSE
      )
    }
    statistic <- stats::setNames(de$statistic, de$gene_id)
    fgsea <- run_fgsea_preranked(
      statistic, collections[[collection_name]], min_size = min_size,
      max_size = config$pathway$max_size, eps = config$pathway$fgsea_eps,
      seed = config$pathway$fgsea_seed
    )
    fgsea$collection <- collection_name
    # 与人类fgsea统一方向契约，正NES表示BCAS-Acr相对Sham上调。
    fgsea$direction <- ifelse(fgsea$NES >= 0, "Up", "Down")
    fgsea$analysis_variant <- variant
    fgsea_tables[[collection_name]] <- fgsea
  }
  list(
    camera = if (length(camera_tables)) do.call(rbind, camera_tables) else data.frame(),
    fgsea = do.call(rbind, fgsea_tables)
  )
}
main_pathway <- run_count_pathways(
  main_fit, main_de, "four_group_unadjusted", run_camera_test = TRUE
)
main_pathway$camera <- main_pathway$camera[order(
  main_pathway$camera$collection, main_pathway$camera$fdr
), , drop = FALSE]
main_pathway$fgsea <- main_pathway$fgsea[order(
  main_pathway$fgsea$collection, main_pathway$fgsea$fdr
), , drop = FALSE]
atomic_write_tsv(main_pathway$camera, file.path(output_dir, "camera.tsv"))
atomic_write_tsv(main_pathway$fgsea, file.path(output_dir, "fgsea.tsv"))

pathway_sensitivity_ids <- c("direct_6", "leave_D11", "leave_D23")
pathway_sensitivity <- lapply(pathway_sensitivity_ids, function(id) {
  run_count_pathways(
    sensitivity_fits[[id]], sensitivity_tables[[id]], id, run_camera_test = FALSE
  )$fgsea
})
if (!is.null(adjusted_fit)) {
  pathway_sensitivity[["four_group_run_adjusted"]] <- run_count_pathways(
    adjusted_fit, adjusted_de, "four_group_run_adjusted", run_camera_test = FALSE
  )$fgsea
}
pathway_sensitivity <- do.call(rbind, pathway_sensitivity)
rownames(pathway_sensitivity) <- NULL
atomic_write_tsv(
  pathway_sensitivity,
  file.path(output_dir, "sensitivity", "fgsea_sensitivity.tsv")
)

pathway_summary <- do.call(rbind, lapply(unique(pathway_sensitivity$analysis_variant), function(id) {
  current <- pathway_sensitivity[pathway_sensitivity$analysis_variant == id, , drop = FALSE]
  key_main <- paste(main_pathway$fgsea$collection, main_pathway$fgsea$pathway)
  key_current <- paste(current$collection, current$pathway)
  position <- match(key_main, key_current)
  valid <- !is.na(position) & is.finite(main_pathway$fgsea$NES) &
    is.finite(current$NES[position])
  data.frame(
    sensitivity_id = id,
    tested_pathways = sum(valid),
    pearson_nes = stats::cor(main_pathway$fgsea$NES[valid], current$NES[position[valid]]),
    spearman_nes = stats::cor(
      main_pathway$fgsea$NES[valid], current$NES[position[valid]], method = "spearman"
    ),
    direction_agreement = mean(
      sign(main_pathway$fgsea$NES[valid]) == sign(current$NES[position[valid]])
    ),
    stringsAsFactors = FALSE
  )
}))
atomic_write_tsv(
  pathway_summary,
  file.path(output_dir, "sensitivity", "fgsea_sensitivity_summary.tsv")
)

# 新旧矩阵在稳定Ensembl ID上比较，并以全交叉相关检查样本身份而非只看同名列。
expected_table <- data.table::fread(
  resolve_path(config$input$expected_counts), data.table = FALSE, check.names = FALSE
)
new_tpm_table <- data.table::fread(
  resolve_path(config$input$tpm), data.table = FALSE, check.names = FALSE
)
old_table <- data.table::fread(
  resolve_path(config$input$previous_expression), data.table = FALSE, check.names = FALSE
)
common_ids <- Reduce(intersect, list(expected_table$gene_id, new_tpm_table$gene_id, old_table$id))
new_position <- match(common_ids, expected_table$gene_id)
new_tpm_position <- match(common_ids, new_tpm_table$gene_id)
old_position <- match(common_ids, old_table$id)
sample_comparison <- do.call(rbind, lapply(manifest$sample_id, function(sample) {
  old_count <- old_table[[paste0(sample, "_count")]][old_position]
  new_count <- expected_table[[sample]][new_position]
  old_tpm <- old_table[[paste0(sample, "_tpm")]][old_position]
  new_tpm <- new_tpm_table[[sample]][new_tpm_position]
  valid_count <- is.finite(old_count) & is.finite(new_count) & (old_count + new_count > 0)
  valid_tpm <- is.finite(old_tpm) & is.finite(new_tpm) & (old_tpm + new_tpm > 0)
  data.frame(
    sample_id = sample,
    common_genes = length(common_ids),
    count_nonzero_union = sum(valid_count),
    count_log1p_pearson = stats::cor(log1p(old_count[valid_count]), log1p(new_count[valid_count])),
    count_spearman = stats::cor(old_count[valid_count], new_count[valid_count], method = "spearman"),
    tpm_nonzero_union = sum(valid_tpm),
    tpm_log1p_pearson = stats::cor(log1p(old_tpm[valid_tpm]), log1p(new_tpm[valid_tpm])),
    tpm_spearman = stats::cor(old_tpm[valid_tpm], new_tpm[valid_tpm], method = "spearman"),
    old_count_sum = sum(old_count), new_expected_count_sum = sum(new_count),
    stringsAsFactors = FALSE
  )
}))
atomic_write_tsv(sample_comparison, file.path(output_dir, "old_new_sample_comparison.tsv"))

identity_rows <- lapply(manifest$sample_id, function(new_sample) {
  new_values <- log1p(expected_table[[new_sample]][new_position])
  do.call(rbind, lapply(manifest$sample_id, function(old_sample) {
    old_values <- log1p(old_table[[paste0(old_sample, "_count")]][old_position])
    data.frame(
      new_sample_id = new_sample, old_sample_id = old_sample,
      correlation = stats::cor(new_values, old_values),
      stringsAsFactors = FALSE
    )
  }))
})
identity <- do.call(rbind, identity_rows)
identity$best_old_match <- ave(
  identity$correlation, identity$new_sample_id,
  FUN = function(values) values == max(values)
)
atomic_write_tsv(identity, file.path(output_dir, "old_new_sample_identity.tsv"))

supplier <- data.table::fread(
  resolve_path(config$input$supplier_de), data.table = FALSE, check.names = FALSE
)
position <- match(supplier$id, main_de$gene_id)
supplier_comparison <- data.frame(
  gene_id = supplier$id,
  symbol = supplier$Symbol,
  supplier_log_fc = supplier[["log2(fc)"]],
  supplier_p_value = supplier$PValue,
  supplier_fdr = supplier$FDR,
  new_log_fc = main_de$log_fc[position],
  new_p_value = main_de$p_value[position],
  new_fdr = main_de$fdr[position],
  same_direction = sign(supplier[["log2(fc)"]]) == sign(main_de$log_fc[position]),
  stringsAsFactors = FALSE
)
atomic_write_tsv(
  supplier_comparison, file.path(output_dir, "supplier_125_comparison.tsv")
)

log_cpm <- edgeR::cpm(main_fit$dge, log = TRUE, prior.count = 2)
pca <- stats::prcomp(t(log_cpm), scale. = FALSE)
pca_variance <- 100 * pca$sdev^2 / sum(pca$sdev^2)
pca_table <- data.frame(
  sample_id = rownames(pca$x),
  group = manifest$group[match(rownames(pca$x), manifest$sample_id)],
  sequencing_run_head = manifest$sequencing_run_head[match(rownames(pca$x), manifest$sample_id)],
  PC1 = pca$x[, 1L], PC2 = pca$x[, 2L], PC3 = pca$x[, 3L],
  stringsAsFactors = FALSE
)
atomic_write_tsv(pca_table, file.path(output_dir, "pca.tsv"))

summary <- list(
  status = "WARN",
  evidence_level = "来源明确的Salmon/tximport count重分析；主比较受测序run混杂",
  primary_contrast = "BCAS-Acr - Sham",
  total_genes = nrow(bundle$counts),
  tested_genes = nrow(main_de),
  nominal_p_below_0_05 = sum(main_de$p_value < 0.05),
  fdr_below_0_05 = sum(main_de$fdr < 0.05),
  direct_6_fdr_below_0_05 = sum(sensitivity_tables$direct_6$fdr < 0.05),
  run_adjusted_fdr_below_0_05 = sum(adjusted_de$fdr < 0.05),
  camera_fdr_below_0_05 = sum(main_pathway$camera$fdr < 0.05),
  fgsea_fdr_below_0_05 = sum(main_pathway$fgsea$fdr < 0.05, na.rm = TRUE),
  supplier_candidates = nrow(supplier_comparison),
  supplier_direction_concordance = mean(supplier_comparison$same_direction, na.rm = TRUE),
  supplier_candidates_new_nominal = sum(supplier_comparison$new_p_value < 0.05, na.rm = TRUE),
  supplier_candidates_new_fdr = sum(supplier_comparison$new_fdr < 0.05, na.rm = TRUE),
  run_adjustment_depends_on_C55 = !run_adjustment_audit$full_rank[[2L]],
  notes = c(
    "直接6只比较中处理组与测序run完全混杂。",
    "四组+run校正形式上可估计，但完全依赖Acr组C55这一只跨run桥接样本。",
    "正logFC、正统计量和正NES均表示BCAS-Acr相对Sham上调。"
  )
)
jsonlite::write_json(
  summary, file.path(output_dir, "analysis_summary.json"),
  pretty = TRUE, auto_unbox = TRUE
)

input_files <- c(
  counts = resolve_path(config$input$counts),
  metadata = resolve_path(config$input$metadata),
  previous_expression = resolve_path(config$input$previous_expression),
  previous_de = resolve_path(config$input$previous_de),
  previous_pathway_robustness = resolve_path(config$input$previous_pathway_robustness),
  supplier_de = resolve_path(config$input$supplier_de),
  config = file.path(project_root, "config", "mouse_first_batch_count.yml")
)
run_manifest <- data.frame(
  input_id = names(input_files),
  path = normalizePath(input_files, winslash = "/", mustWork = TRUE),
  sha256 = vapply(input_files, digest::digest, character(1), algo = "sha256", file = TRUE),
  stringsAsFactors = FALSE
)
atomic_write_tsv(run_manifest, file.path(output_dir, "run_manifest.tsv"))
writeLines(capture.output(sessionInfo()), file.path(output_dir, "session_info.txt"))

comparison_environment <- new.env(parent = globalenv())
sys.source(file.path(project_root, "scripts", "summarize_mouse_first_batch_count_comparison.R"),
           envir = comparison_environment)
cat(
  "第一批count分析完成：", nrow(main_de), "个基因进入主模型，",
  sum(main_de$fdr < 0.05), "个主模型FDR基因。\n",
  sep = ""
)

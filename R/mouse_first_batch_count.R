read_mouse_first_batch_count_bundle <- function(path, manifest) {
  require_package("data.table", "第一批小鼠count导入需要data.table")
  manifest <- validate_mouse_first_batch_manifest(manifest)
  if (!file.exists(path)) {
    abort_pipeline(paste0("第一批小鼠count文件不存在：", path), "bcas_input_error")
  }
  table <- data.table::fread(path, data.table = FALSE, check.names = FALSE)
  annotation_columns <- c("gene_id", "symbol", "gene_type")
  if (!all(annotation_columns %in% names(table)) ||
      !all(manifest$sample_id %in% names(table))) {
    abort_pipeline("count矩阵缺少GENCODE注释或样本列。", "bcas_input_error")
  }
  gene_ids <- as.character(table$gene_id)
  if (anyNA(gene_ids) || any(!grepl("^ENSMUSG[0-9]+(_PAR_Y)?$", gene_ids)) ||
      anyDuplicated(gene_ids)) {
    abort_pipeline("count矩阵要求唯一非空ENSMUSG ID。", "bcas_input_error")
  }
  counts <- as.matrix(table[, manifest$sample_id, drop = FALSE])
  suppressWarnings(storage.mode(counts) <- "double")
  rownames(counts) <- gene_ids
  if (anyNA(counts) || any(!is.finite(counts)) || any(counts < 0)) {
    abort_pipeline("count矩阵必须为有限非负数值。", "bcas_input_error")
  }
  annotation <- table[, annotation_columns, drop = FALSE]
  rownames(annotation) <- annotation$gene_id
  list(counts = counts, annotation = annotation, manifest = manifest)
}

mouse_first_batch_count_contrasts <- function() {
  c(
    BCAS_Acr_vs_Sham = "BCAS_Acr - Sham",
    BCAS_vs_Sham = "BCAS - Sham",
    Acr_vs_Sham = "Acr - Sham",
    Interaction = "BCAS_Acr - BCAS - Acr + Sham",
    BCAS_Acr_vs_Acr = "BCAS_Acr - Acr",
    BCAS_Acr_vs_BCAS = "BCAS_Acr - BCAS"
  )
}

build_mouse_first_batch_count_design <- function(manifest, adjust_run = FALSE) {
  manifest <- validate_mouse_first_batch_manifest(manifest)
  metadata <- manifest[manifest$included, , drop = FALSE]
  metadata$group <- factor(
    metadata$group, levels = c("Sham", "BCAS", "Acr", "BCAS-Acr")
  )
  group_design <- stats::model.matrix(~ 0 + group, metadata)
  colnames(group_design) <- c("Sham", "BCAS", "Acr", "BCAS_Acr")
  design <- group_design
  if (isTRUE(adjust_run)) {
    run_levels <- unique(metadata$sequencing_run_head)
    if (length(run_levels) != 2L) {
      abort_pipeline("run校正敏感性要求恰好两个测序run。", "bcas_design_error")
    }
    reference_run <- names(sort(table(metadata$sequencing_run_head), decreasing = TRUE))[[1L]]
    metadata$sequencing_run_head <- stats::relevel(
      factor(metadata$sequencing_run_head), ref = reference_run
    )
    run_design <- stats::model.matrix(~ sequencing_run_head, metadata)[, -1L, drop = FALSE]
    colnames(run_design) <- "Run_nonreference"
    design <- cbind(group_design, run_design)
  }
  rownames(design) <- metadata$sample_id
  rank <- qr(design)$rank
  list(
    metadata = metadata,
    design = design,
    full_rank = rank == ncol(design),
    rank = rank,
    columns = ncol(design),
    adjust_run = isTRUE(adjust_run)
  )
}

fit_mouse_first_batch_count <- function(counts, manifest, adjust_run = FALSE) {
  require_package("edgeR", "第一批小鼠count模型需要edgeR")
  require_package("limma", "第一批小鼠count模型需要limma contrast")
  design_spec <- build_mouse_first_batch_count_design(manifest, adjust_run = adjust_run)
  if (!design_spec$full_rank) {
    abort_pipeline(
      "第一批小鼠count设计矩阵不满秩；处理效应与测序run不可分离。",
      "bcas_design_error"
    )
  }
  samples <- design_spec$metadata$sample_id
  if (!setequal(colnames(counts), samples)) {
    abort_pipeline("第一批小鼠count与样本清单不一致。", "bcas_input_error")
  }
  dge <- edgeR::DGEList(counts = counts[, samples, drop = FALSE])
  keep <- edgeR::filterByExpr(dge, design = design_spec$design, min.count = 5L)
  dge <- dge[keep, , keep.lib.sizes = FALSE]
  dge <- edgeR::calcNormFactors(dge, method = "TMM")
  dge <- edgeR::estimateDisp(dge, design_spec$design, robust = TRUE)
  fit <- edgeR::glmQLFit(dge, design_spec$design, robust = TRUE)
  contrast <- limma::makeContrasts(
    contrasts = unname(mouse_first_batch_count_contrasts()),
    levels = design_spec$design
  )
  colnames(contrast) <- names(mouse_first_batch_count_contrasts())
  list(
    dge = dge, fit = fit, contrast = contrast,
    metadata = design_spec$metadata, design = design_spec$design,
    adjust_run = design_spec$adjust_run
  )
}

fit_mouse_first_batch_primary_count <- function(counts, manifest, excluded = character()) {
  require_package("edgeR", "第一批小鼠主比较count模型需要edgeR")
  manifest <- validate_mouse_first_batch_manifest(manifest)
  metadata <- manifest[
    manifest$included & manifest$group %in% c("Sham", "BCAS-Acr") &
      !manifest$sample_id %in% excluded,
    , drop = FALSE
  ]
  metadata$group <- factor(metadata$group, levels = c("Sham", "BCAS-Acr"))
  if (any(table(metadata$group) < 2L)) {
    abort_pipeline("直接主比较每组至少需要2只小鼠。", "bcas_design_error")
  }
  design <- stats::model.matrix(~ 0 + group, metadata)
  colnames(design) <- c("Sham", "BCAS_Acr")
  rownames(design) <- metadata$sample_id
  dge <- edgeR::DGEList(counts = counts[, metadata$sample_id, drop = FALSE])
  keep <- edgeR::filterByExpr(dge, design = design, min.count = 5L)
  dge <- dge[keep, , keep.lib.sizes = FALSE]
  dge <- edgeR::calcNormFactors(dge, method = "TMM")
  dge <- edgeR::estimateDisp(dge, design, robust = TRUE)
  fit <- edgeR::glmQLFit(dge, design, robust = TRUE)
  contrast <- matrix(c(-1, 1), ncol = 1L, dimnames = list(colnames(design), "BCAS_Acr_vs_Sham"))
  list(
    dge = dge, fit = fit, contrast = contrast,
    metadata = metadata, design = design, adjust_run = FALSE
  )
}

mouse_first_batch_count_de_table <- function(fitted, contrast_id, annotation,
                                              analysis_variant) {
  if (!contrast_id %in% colnames(fitted$contrast)) {
    abort_pipeline(paste0("count模型不存在对比：", contrast_id), "bcas_design_error")
  }
  test <- edgeR::glmQLFTest(fitted$fit, contrast = fitted$contrast[, contrast_id])
  top <- edgeR::topTags(test, n = Inf, sort.by = "none")$table
  positions <- match(rownames(top), annotation$gene_id)
  data.frame(
    analysis_id = "mouse_first_batch_count",
    analysis_variant = analysis_variant,
    assay_type = "salmon_tximport_length_scaled_count",
    contrast_id = contrast_id,
    gene_id = rownames(top),
    symbol = annotation$symbol[positions],
    gene_type = annotation$gene_type[positions],
    log_fc = as.numeric(top$logFC),
    log_cpm = as.numeric(top$logCPM),
    statistic = sign(top$logFC) * sqrt(pmax(top$F, 0)),
    ql_f = as.numeric(top$F),
    p_value = as.numeric(top$PValue),
    fdr = as.numeric(top$FDR),
    # 该表仅包含通过filterByExpr的基因；显式标记以满足统一跨物种效应契约。
    tested = TRUE,
    n_total = nrow(fitted$metadata),
    adjusted_for_run = fitted$adjust_run,
    stringsAsFactors = FALSE
  )
}

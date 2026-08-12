#!/usr/bin/env Rscript

# 第二月3对3原始数据的独立gene-level count分析。
# 只估计 BA2 与 Sham2 的横断面效应，不把两月与一月合并拟合时间交互。
args <- commandArgs(trailingOnly = TRUE)
project_root <- normalizePath(if (length(args)) args[[1L]] else ".", mustWork = TRUE)
setwd(project_root)

invisible(lapply(
  c("R/conditions.R", "R/config.R", "R/pathway_analysis.R"),
  function(path) sys.source(file.path(project_root, path), envir = environment())
))
required_packages <- c("data.table", "edgeR", "fgsea", "jsonlite", "limma", "yaml")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop("缺少第二月count分析依赖：", paste(missing_packages, collapse = ", "))
}

config <- read_yaml_config(file.path(project_root, "config/mouse_timecourse_t2_count.yml"))
resolve_path <- function(path) file.path(project_root, path)
output_dir <- resolve_path(config$output_dir)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

metadata <- data.table::fread(resolve_path(config$input$metadata), data.table = FALSE,
                               check.names = FALSE)
counts_table <- data.table::fread(resolve_path(config$input$counts), data.table = FALSE,
                                  check.names = FALSE)
required_meta <- c("sample_id", "mouse_id", "group", "timepoint_month", "sex")
missing_meta <- setdiff(required_meta, names(metadata))
if (length(missing_meta)) {
  stop("T2 metadata缺少字段：", paste(missing_meta, collapse = ", "))
}
if (nrow(metadata) != 6L || anyDuplicated(metadata$sample_id) ||
    any(metadata$timepoint_month != 2) || any(table(metadata$group) != 3L)) {
  stop("T2 count分析要求6个样本、timepoint=2且BA2/Sham2各3只。")
}
annotation_columns <- c("gene_id", "symbol", "gene_type")
if (!all(annotation_columns %in% names(counts_table)) ||
    !all(metadata$sample_id %in% names(counts_table))) {
  stop("T2 count矩阵缺少注释列或样本列。")
}
gene_id <- as.character(counts_table$gene_id)
if (anyNA(gene_id) || any(!grepl("^ENSMUSG[0-9]+(_PAR_Y)?$", gene_id)) ||
    anyDuplicated(gene_id)) {
  stop("T2 count矩阵要求唯一有效的ENSMUSG gene_id。")
}
counts <- as.matrix(counts_table[, metadata$sample_id, drop = FALSE])
suppressWarnings(storage.mode(counts) <- "double")
if (anyNA(counts) || any(!is.finite(counts)) || any(counts < 0)) {
  stop("T2 count矩阵必须为有限非负数值。")
}
rownames(counts) <- gene_id
annotation <- counts_table[, annotation_columns, drop = FALSE]
rownames(annotation) <- annotation$gene_id

metadata$group <- factor(metadata$group, levels = c("Sham2", "BA2"))
design <- stats::model.matrix(~ 0 + group, metadata)
colnames(design) <- c("Sham2", "BA2")
rownames(design) <- metadata$sample_id
contrast <- limma::makeContrasts(BA2_vs_Sham2 = BA2 - Sham2, levels = design)

dge <- edgeR::DGEList(counts = counts[, metadata$sample_id, drop = FALSE])
keep <- edgeR::filterByExpr(dge, design = design, min.count = 5L)
filter_audit <- data.frame(
  gene_id = gene_id, symbol = annotation$symbol, gene_type = annotation$gene_type,
  tested = keep, stringsAsFactors = FALSE
)
atomic_write_tsv(filter_audit, file.path(output_dir, "gene_filter_audit.tsv"))
dge <- dge[keep, , keep.lib.sizes = FALSE]
dge <- edgeR::calcNormFactors(dge, method = "TMM")
dge <- edgeR::estimateDisp(dge, design, robust = isTRUE(config$model$robust_dispersion))
fit <- edgeR::glmQLFit(dge, design, robust = isTRUE(config$model$robust_qlfit))
qlf <- edgeR::glmQLFTest(fit, contrast = contrast[, "BA2_vs_Sham2"])
top <- edgeR::topTags(qlf, n = Inf, sort.by = "none")$table
positions <- match(rownames(top), annotation$gene_id)
de <- data.frame(
  analysis_id = "mouse_timecourse_t2_count",
  analysis_variant = "direct_6",
  assay_type = "salmon_tximport_length_scaled_count",
  contrast_id = "BA2_vs_Sham2",
  gene_id = rownames(top), symbol = annotation$symbol[positions],
  gene_type = annotation$gene_type[positions], log_fc = as.numeric(top$logFC),
  log_cpm = as.numeric(top$logCPM),
  statistic = sign(top$logFC) * sqrt(pmax(top$F, 0)),
  ql_f = as.numeric(top$F), p_value = as.numeric(top$PValue),
  fdr = as.numeric(top$FDR), tested = TRUE, n_total = nrow(metadata),
  stringsAsFactors = FALSE
)
atomic_write_tsv(de, file.path(output_dir, "de_BA2_vs_Sham2.tsv"))

sample_qc <- data.frame(
  sample_id = metadata$sample_id, mouse_id = metadata$mouse_id,
  group = metadata$group, timepoint_month = metadata$timepoint_month,
  raw_count_sum = colSums(counts), filtered_count_sum = colSums(dge$counts),
  library_size_after_filter = dge$samples$lib.size,
  tmm_norm_factor = dge$samples$norm.factors,
  stringsAsFactors = FALSE
)
atomic_write_tsv(sample_qc, file.path(output_dir, "sample_qc.tsv"))
log_cpm <- edgeR::cpm(dge, log = TRUE, prior.count = 2)
pca <- stats::prcomp(t(log_cpm), scale. = FALSE)
pca_variance <- 100 * pca$sdev^2 / sum(pca$sdev^2)
pca_table <- data.frame(
  sample_id = rownames(pca$x),
  group = metadata$group[match(rownames(pca$x), metadata$sample_id)],
  PC1 = pca$x[, 1L], PC2 = pca$x[, 2L],
  PC3 = pca$x[, 3L], stringsAsFactors = FALSE
)
atomic_write_tsv(pca_table, file.path(output_dir, "pca.tsv"))
atomic_write_tsv(data.frame(
  component = paste0("PC", seq_along(pca_variance)),
  variance_percent = pca_variance, stringsAsFactors = FALSE
), file.path(output_dir, "pca_variance.tsv"))

collections <- lapply(config$pathway$collections, function(entry) read_gmt(resolve_path(entry$path)))
collection_min_sizes <- vapply(config$pathway$collections, function(entry) {
  as.integer(entry$min_size %||% config$pathway$min_size)
}, integer(1))
camera_tables <- list()
fgsea_tables <- list()
statistic <- stats::setNames(de$statistic, de$gene_id)
for (collection_name in names(collections)) {
  genesets <- collections[[collection_name]]
  indices <- limma::ids2indices(genesets, rownames(dge), remove.empty = TRUE)
  if (length(indices)) {
    camera <- edgeR::camera.DGEList(
      dge, index = indices, design = design,
      contrast = contrast[, "BA2_vs_Sham2"],
      inter.gene.cor = config$pathway$camera_inter_gene_cor, sort = FALSE
    )
    camera_tables[[collection_name]] <- data.frame(
      pathway = rownames(camera), n_genes = camera$NGenes,
      direction = camera$Direction, p_value = camera$PValue,
      fdr = camera$FDR, collection = collection_name,
      analysis_id = "mouse_timecourse_t2_count", contrast_id = "BA2_vs_Sham2",
      stringsAsFactors = FALSE
    )
  }
  fgsea <- run_fgsea_preranked(
    statistic, genesets, min_size = collection_min_sizes[[collection_name]],
    max_size = config$pathway$max_size, eps = config$pathway$fgsea_eps,
    seed = config$pathway$fgsea_seed
  )
  fgsea$collection <- collection_name
  fgsea$direction <- ifelse(fgsea$NES >= 0, "Up", "Down")
  fgsea$analysis_id <- "mouse_timecourse_t2_count"
  fgsea$contrast_id <- "BA2_vs_Sham2"
  fgsea_tables[[collection_name]] <- fgsea
}
camera_result <- do.call(rbind, camera_tables)
fgsea_result <- do.call(rbind, fgsea_tables)
camera_result <- camera_result[order(camera_result$collection, camera_result$fdr), , drop = FALSE]
fgsea_result <- fgsea_result[order(fgsea_result$collection, fgsea_result$fdr), , drop = FALSE]
atomic_write_tsv(camera_result, file.path(output_dir, "camera.tsv"))
atomic_write_tsv(fgsea_result, file.path(output_dir, "fgsea.tsv"))

jsonlite::write_json(
  list(
    stage = "mouse_timecourse_t2_count",
    status = "PASS",
    analysis_id = "mouse_timecourse_t2_count",
    contrast = "BA2_vs_Sham2",
    n_total = nrow(metadata), n_tested = sum(keep),
    group_sizes = list(BA2 = 3L, Sham2 = 3L),
    design = "~0 + group; no batch/run covariate because all six T2 libraries share one run",
    count_input = "tximport lengthScaledTPM count-like matrix",
    pca_variance_percent = as.numeric(pca_variance),
    md5_policy = "按用户要求暂不以供应商MD5作为阻断条件",
    pathway_collections = names(collections)
  ), file.path(output_dir, "stage_summary.json"), pretty = TRUE, auto_unbox = TRUE
)
cat("第二月count分析完成：", sum(keep), "个基因通过过滤，",
    "BA2_vs_Sham2输出差异和通路结果。\n", sep = "")

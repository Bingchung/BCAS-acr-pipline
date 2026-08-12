safe_artifact_id <- function(value) {
  value <- as.character(value)
  if (length(value) != 1L || !grepl("^[A-Za-z0-9_.-]+$", value)) {
    abort_pipeline("产物标识只能包含字母、数字、点、下划线和连字符。", "bcas_output_error")
  }
  value
}

atomic_write_tsv <- function(table, path) {
  require_package("data.table", "写入 TSV 产物需要 data.table")
  directory <- dirname(path)
  if (!dir.exists(directory)) dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  temporary <- tempfile(pattern = ".tsv-", tmpdir = directory)
  on.exit(if (file.exists(temporary)) unlink(temporary), add = TRUE)
  data.table::fwrite(table, temporary, sep = "\t", quote = FALSE, na = "NA")
  if (!file.rename(temporary, path)) {
    abort_pipeline(paste0("无法原子写入 TSV：", path), "bcas_output_error")
  }
  normalizePath(path, winslash = "/", mustWork = TRUE)
}

analysis_artifact_id <- function(analysis) {
  analysis$config$analysis_id %||%
    paste(
      unique(analysis$table$cohort_id),
      unique(analysis$table$region),
      unique(analysis$table$contrast_id),
      sep = "__"
    )
}

write_analysis_artifacts <- function(analysis, deseq2_table = data.frame(),
                                     root = "results/human_bulk") {
  artifact_id <- safe_artifact_id(analysis_artifact_id(analysis))
  directory <- file.path(root, artifact_id)
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  de_path <- atomic_write_tsv(analysis$table, file.path(directory, "de_full.tsv"))
  metadata_path <- atomic_write_tsv(
    analysis$metadata,
    file.path(directory, "sample_manifest_analysis.tsv")
  )
  qc_path <- write_qc_json(
    analysis$gates,
    file.path(directory, "qc.json"),
    context = artifact_id
  )
  deseq2_path <- NULL
  if (nrow(deseq2_table)) {
    deseq2_path <- atomic_write_tsv(
      deseq2_table,
      file.path(directory, "deseq2_sensitivity.tsv")
    )
  }
  outputs <- list(de_table = de_path, metadata = metadata_path, qc = qc_path)
  if (!is.null(deseq2_path)) {
    outputs$deseq2_sensitivity <- deseq2_path
  }
  require_package("digest", "阶段摘要需要配置哈希")
  summary <- make_stage_summary(
    stage = artifact_id,
    status = gate_status(analysis$gates),
    inputs = list(
      cohort_id = unique(analysis$table$cohort_id),
      region = unique(analysis$table$region),
      model_id = analysis$model_id,
      config_hash = digest::digest(analysis$config, algo = "sha256")
    ),
    outputs = outputs,
    metrics = list(
      tested_genes = nrow(analysis$table),
      samples = nrow(analysis$design_spec$metadata),
      fdr_below_0_05 = sum(analysis$table$fdr < 0.05),
      deseq2_tested_genes = sum(deseq2_table$tested %||% logical()),
      deseq2_fdr_below_0_05 = sum((deseq2_table$fdr %||% numeric()) < 0.05)
    ),
    gates = analysis$gates,
    message = "队列内差异分析完成；WARN 项须结合阶段报告解释。"
  )
  summary_path <- write_stage_summary(summary, file.path(directory, "stage_summary.json"))
  paths <- c(de = de_path, metadata = metadata_path, qc = qc_path)
  if (!is.null(deseq2_path)) {
    paths[["deseq2"]] <- deseq2_path
  }
  paths[["summary"]] <- summary_path
  paths
}
write_pathway_artifacts <- function(analysis, camera_table, fgsea_table,
                                    root = "results/human_bulk") {
  artifact_id <- safe_artifact_id(analysis_artifact_id(analysis))
  directory <- file.path(root, artifact_id)
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  c(
    camera = atomic_write_tsv(camera_table, file.path(directory, "camera.tsv")),
    fgsea = atomic_write_tsv(fgsea_table, file.path(directory, "fgsea.tsv"))
  )
}

write_meta_artifacts <- function(meta_table, pathway_meta_table = data.frame(),
                                 root = "results/human_bulk/meta") {
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  paths <- character()
  outputs <- list()
  if (nrow(meta_table)) {
    paths[["meta"]] <- atomic_write_tsv(
      meta_table,
      file.path(root, "signed_stouffer.tsv")
    )
    outputs$meta_table <- paths[["meta"]]
  }
  if (nrow(pathway_meta_table)) {
    paths[["pathway_meta"]] <- atomic_write_tsv(
      pathway_meta_table,
      file.path(root, "pathway_signed_stouffer.tsv")
    )
    outputs$pathway_meta_table <- paths[["pathway_meta"]]
  }
  high_weight <- sum((meta_table$weight_gate %||% character()) == "WARN") +
    sum((pathway_meta_table$weight_gate %||% character()) == "WARN")
  summary <- make_stage_summary(
    "human_meta",
    if (!length(paths)) "WARN" else if (high_weight) "WARN" else "PASS",
    outputs = outputs,
    metrics = list(
      meta_genes = nrow(meta_table),
      pathway_meta_rows = nrow(pathway_meta_table),
      gene_strata = length(unique(meta_table$meta_stratum %||% character())),
      pathway_strata = length(unique(pathway_meta_table$meta_stratum %||% character())),
      high_weight_rows = high_weight
    ),
    message = if (!length(paths)) {
      "没有脑区与比较组合达到最小队列数，未执行 Meta。"
    } else {
      "基因和 CAMERA 通路的有方向 Stouffer 已按脑区和比较分层完成。"
    }
  )
  paths[["summary"]] <- write_stage_summary(
    summary,
    file.path(root, "stage_summary.json")
  )
  paths
}

render_rmarkdown_report <- function(template, output_file, params = list()) {
  require_package("rmarkdown", "渲染 HTML 报告需要 rmarkdown 和 pandoc")
  if (!file.exists(template)) {
    abort_pipeline(paste0("报告模板不存在：", template), "bcas_output_error")
  }
  directory <- dirname(output_file)
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  rendered <- rmarkdown::render(
    input = template,
    output_file = basename(output_file),
    output_dir = directory,
    params = params,
    envir = new.env(parent = globalenv()),
    encoding = "UTF-8",
    quiet = TRUE
  )
  normalizePath(rendered, winslash = "/", mustWork = TRUE)
}

select_artifact_path <- function(artifacts, key) {
  expected_files <- c(
    de = "de_full.tsv",
    deseq2 = "deseq2_sensitivity.tsv",
    metadata = "sample_manifest_analysis.tsv",
    qc = "qc.json",
    summary = "stage_summary.json",
    camera = "camera.tsv",
    fgsea = "fgsea.tsv",
    meta = "signed_stouffer.tsv",
    pathway_meta = "pathway_signed_stouffer.tsv",
    gene_similarity = "gene_similarity.tsv",
    de_overlap = "de_overlap.tsv",
    pathway_summary = "pathway_summary.tsv",
    pathway_detail = "pathway_detail.tsv",
    eoad_signature_manifest = "signature_manifest.tsv",
    eoad_gene_similarity = "gene_similarity.tsv",
    eoad_de_overlap = "de_overlap.tsv",
    eoad_gene_overlap = "gene_overlap.tsv",
    eoad_enrichment = "signature_enrichment.tsv",
    timecourse_human_signature_manifest = "signature_manifest.tsv",
    timecourse_human_similarity = "gene_similarity.tsv",
    timecourse_human_delta = "similarity_delta.tsv",
    timecourse_human_enrichment = "signature_enrichment.tsv",
    timecourse_human_enrichment_delta = "enrichment_delta.tsv",
    timecourse_human_overlap = "de_overlap.tsv",
    timecourse_human_gene_overlap = "gene_overlap.tsv"
  )
  if (!key %in% names(expected_files)) {
    abort_pipeline(paste0("未知产物键：", key), "bcas_output_error")
  }
  if (!is.null(names(artifacts)) && key %in% names(artifacts)) {
    return(unname(artifacts[[key]]))
  }
  matches <- as.character(artifacts)[basename(as.character(artifacts)) == expected_files[[key]]]
  if (length(matches) != 1L) {
    abort_pipeline(
      paste0("无法唯一定位报告产物：", expected_files[[key]]),
      "bcas_output_error"
    )
  }
  matches
}

render_cohort_report <- function(analysis, artifacts, pathway_artifacts,
                                 template = "reports/03_cohort_results.Rmd") {
  artifact_id <- safe_artifact_id(analysis_artifact_id(analysis))
  render_rmarkdown_report(
    template,
    file.path("reports", "rendered", paste0(artifact_id, ".html")),
    params = list(
      cohort_id = artifact_id,
      de_table = select_artifact_path(artifacts, "de"),
      deseq2_table = optional_artifact_path(artifacts, "deseq2"),
      stage_summary = select_artifact_path(artifacts, "summary"),
      camera_table = select_artifact_path(pathway_artifacts, "camera"),
      fgsea_table = select_artifact_path(pathway_artifacts, "fgsea")
    )
  )
}

optional_artifact_path <- function(artifacts, key) {
  tryCatch(
    select_artifact_path(artifacts, key),
    bcas_output_error = function(error) NULL
  )
}

render_meta_report <- function(meta_artifacts,
                               template = "reports/04_human_meta.Rmd") {
  render_rmarkdown_report(
    template,
    file.path("reports", "rendered", "human_meta.html"),
    params = list(
      meta_table = optional_artifact_path(meta_artifacts, "meta"),
      pathway_table = optional_artifact_path(meta_artifacts, "pathway_meta")
    )
  )
}

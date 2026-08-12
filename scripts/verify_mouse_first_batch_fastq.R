#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
project_root <- if (length(args)) args[[1L]] else "."
if (!requireNamespace("data.table", quietly = TRUE) ||
    !requireNamespace("jsonlite", quietly = TRUE)) {
  stop("缺少第一批FASTQ验证依赖：data.table、jsonlite。")
}

sys.source(file.path(project_root, "R", "conditions.R"), envir = environment())
sys.source(file.path(project_root, "R", "mouse_first_batch_quant.R"), envir = environment())

manifest_path <- file.path(
  project_root, "data", "manifests", "mouse_first_batch_fastq_manifest.tsv"
)
output_dir <- file.path(project_root, "results", "mouse_first_batch_quant")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

manifest <- data.table::fread(manifest_path, data.table = FALSE, check.names = FALSE)
manifest <- validate_mouse_first_batch_manifest(manifest)

records <- lapply(seq_len(nrow(manifest)), function(index) {
  sample <- manifest[index, , drop = FALSE]
  lapply(c("mate1", "mate2"), function(mate) {
    relative_path <- sample[[paste0(mate, "_path")]]
    path <- file.path(project_root, relative_path)
    expected_bytes <- as.numeric(sample[[paste0(mate, "_bytes")]])
    expected_md5 <- sample[[paste0(mate, "_md5")]]
    exists <- file.exists(path)
    observed_bytes <- if (exists) unname(file.info(path)$size) else NA_real_
    observed_md5 <- if (exists && identical(observed_bytes, expected_bytes)) {
      unname(tools::md5sum(path))
    } else {
      NA_character_
    }
    status <- if (!exists) {
      "MISSING"
    } else if (!identical(observed_bytes, expected_bytes)) {
      "SIZE_MISMATCH"
    } else if (!identical(observed_md5, expected_md5)) {
      "MD5_MISMATCH"
    } else {
      "PASS"
    }
    data.frame(
      sample_id = sample$sample_id,
      group = sample$group,
      mate = mate,
      path = relative_path,
      expected_bytes = expected_bytes,
      observed_bytes = observed_bytes,
      expected_md5 = expected_md5,
      observed_md5 = observed_md5,
      status = status,
      stringsAsFactors = FALSE
    )
  })
})
verification <- do.call(rbind, unlist(records, recursive = FALSE))
data.table::fwrite(
  verification,
  file.path(output_dir, "fastq_verification.tsv"),
  sep = "\t", quote = FALSE, na = "NA"
)

confounding <- assess_mouse_first_batch_run_confounding(manifest)
data.table::fwrite(
  confounding,
  file.path(output_dir, "sequencing_run_confounding.tsv"),
  sep = "\t", quote = FALSE, na = "NA"
)
jsonlite::write_json(
  list(
    stage = "mouse_first_batch_fastq_verification",
    status = if (all(verification$status == "PASS")) "WARN" else "FAIL",
    files_passed = sum(verification$status == "PASS"),
    files_total = nrow(verification),
    primary_comparison_fully_confounded = confounding$fully_confounded,
    warning = confounding$interpretation
  ),
  file.path(output_dir, "verification_summary.json"),
  pretty = TRUE, auto_unbox = TRUE
)

if (!all(verification$status == "PASS")) {
  message("第一批FASTQ完整性验证失败；原始文件保持不变。")
  quit(save = "no", status = 2L)
}
cat(
  "第一批FASTQ验证完成：", nrow(verification), "个文件全部通过MD5；",
  "主比较测序run完全混杂=", confounding$fully_confounded, "。\n",
  sep = ""
)

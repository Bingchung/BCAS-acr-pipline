#!/usr/bin/env Rscript

# 将第二月 Salmon 转录本定量结果聚合到 GENCODE M39 基因层级。
args <- commandArgs(trailingOnly = TRUE)
project_root <- normalizePath(if (length(args)) args[[1L]] else ".", mustWork = TRUE)
setwd(project_root)

required_packages <- c("data.table", "jsonlite", "rtracklayer", "tximport")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop("缺少第二月 Salmon 导入依赖：", paste(missing_packages, collapse = ", "))
}

manifest_path <- file.path(
  project_root, "data", "manifests", "mouse_timecourse_t2_quant_manifest.tsv"
)
manifest <- data.table::fread(manifest_path, data.table = FALSE, check.names = FALSE)
required_manifest <- c(
  "sample_id", "mouse_id", "group", "treatment", "timepoint_month",
  "sequencing_run_head", "mate1_path", "mate2_path", "mate1_sha256",
  "mate2_sha256", "mate1_bytes", "mate2_bytes"
)
missing_manifest <- setdiff(required_manifest, names(manifest))
if (length(missing_manifest)) {
  stop("第二月定量清单缺少字段：", paste(missing_manifest, collapse = ", "))
}
if (nrow(manifest) != 6L || anyDuplicated(manifest$sample_id) ||
    !all(manifest$timepoint_month == 2)) {
  stop("第二月定量清单必须包含6个唯一且timepoint=2的样本。")
}
if (!setequal(manifest$group, c("BA2", "Sham2")) ||
    any(table(manifest$group) != 3L)) {
  stop("第二月样本必须为BA2和Sham2各3只。")
}

gtf_path <- file.path(
  project_root, "data", "reference", "gencode_mouse_M39",
  "gencode.vM39.chr_patch_hapl_scaff.annotation.gtf.gz"
)
quant_root <- file.path(project_root, "data", "interim", "mouse_timecourse_t2", "salmon")
output_dir <- file.path(project_root, "results", "mouse_timecourse_t2_quant")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
quant_files <- file.path(quant_root, manifest$sample_id, "quant.sf")
names(quant_files) <- manifest$sample_id
if (!all(file.exists(quant_files))) {
  stop("缺少第二月 quant.sf：", paste(names(quant_files)[!file.exists(quant_files)], collapse = ", "))
}
if (!file.exists(gtf_path)) stop("缺少 GENCODE M39 GTF：", gtf_path)

gtf <- rtracklayer::import(gtf_path, format = "gtf")
transcripts <- gtf[as.character(gtf$type) == "transcript"]
tx2gene <- unique(data.frame(
  tx_id = sub("[.][0-9]+$", "", as.character(transcripts$transcript_id)),
  gene_id = sub("[.][0-9]+$", "", as.character(transcripts$gene_id)),
  stringsAsFactors = FALSE
))
tx2gene <- tx2gene[
  !is.na(tx2gene$tx_id) & nzchar(tx2gene$tx_id) &
    !is.na(tx2gene$gene_id) & nzchar(tx2gene$gene_id), , drop = FALSE
]
if (anyDuplicated(tx2gene$tx_id)) stop("GENCODE M39 transcript ID 不唯一。")

txi <- tximport::tximport(
  quant_files, type = "salmon", tx2gene = tx2gene,
  ignoreTxVersion = TRUE, countsFromAbundance = "no"
)
txi_length_scaled <- tximport::tximport(
  quant_files, type = "salmon", tx2gene = tx2gene,
  ignoreTxVersion = TRUE, countsFromAbundance = "lengthScaledTPM"
)
expected_counts <- txi$counts[, manifest$sample_id, drop = FALSE]
length_scaled_counts <- txi_length_scaled$counts[, manifest$sample_id, drop = FALSE]
tpm <- txi$abundance[, manifest$sample_id, drop = FALSE]

gene_annotation <- unique(data.frame(
  gene_id = sub("[.][0-9]+$", "", as.character(transcripts$gene_id)),
  symbol = as.character(transcripts$gene_name),
  gene_type = as.character(transcripts$gene_type),
  stringsAsFactors = FALSE
))
gene_annotation <- gene_annotation[!duplicated(gene_annotation$gene_id), , drop = FALSE]
gene_annotation <- gene_annotation[
  match(rownames(expected_counts), gene_annotation$gene_id), , drop = FALSE
]
if (anyNA(gene_annotation$gene_id) || anyDuplicated(gene_annotation$gene_id)) {
  stop("GENCODE M39 注释无法与 Salmon 基因聚合结果一一对应。")
}

write_matrix <- function(matrix, file_name) {
  table <- data.frame(gene_annotation, matrix, check.names = FALSE, stringsAsFactors = FALSE)
  data.table::fwrite(
    table, file.path(output_dir, file_name), sep = "\t", quote = FALSE, na = "NA"
  )
}
write_matrix(expected_counts, "gene_expected_counts.tsv")
write_matrix(length_scaled_counts, "gene_counts_length_scaled.tsv")
write_matrix(tpm, "gene_tpm.tsv")

read_json_or_empty <- function(path) {
  if (!file.exists(path)) return(list())
  jsonlite::read_json(path, simplifyVector = TRUE)
}
qc_rows <- lapply(seq_len(nrow(manifest)), function(index) {
  sample_id <- manifest$sample_id[[index]]
  meta <- read_json_or_empty(file.path(quant_root, sample_id, "aux_info", "meta_info.json"))
  fastp <- read_json_or_empty(file.path(
    output_dir, "fastq_qc", paste0(sample_id, ".fastp.json")
  ))
  before <- fastp$summary$before_filtering
  after <- fastp$summary$after_filtering
  data.frame(
    sample_id = sample_id,
    mouse_id = manifest$mouse_id[[index]],
    group = manifest$group[[index]],
    timepoint_month = manifest$timepoint_month[[index]],
    sequencing_run_head = manifest$sequencing_run_head[[index]],
    inferred_library_type = paste(meta$library_types, collapse = ","),
    salmon_processed_fragments = as.numeric(meta$num_processed),
    salmon_mapped_fragments = as.numeric(meta$num_mapped),
    salmon_mapping_rate_percent = as.numeric(meta$percent_mapped),
    fastp_reads_before = as.numeric(before$total_reads),
    fastp_reads_after = as.numeric(after$total_reads),
    fastp_q30_rate_after = as.numeric(after$q30_rate),
    fastp_gc_content_after = as.numeric(after$gc_content),
    stringsAsFactors = FALSE
  )
})
sample_qc <- do.call(rbind, qc_rows)
data.table::fwrite(sample_qc, file.path(output_dir, "sample_quantification_qc.tsv"),
                    sep = "\t", quote = FALSE, na = "NA")
data.table::fwrite(manifest, file.path(output_dir, "sample_manifest.tsv"),
                    sep = "\t", quote = FALSE, na = "NA")

jsonlite::write_json(
  list(
    stage = "mouse_timecourse_t2_salmon_import",
    status = "PASS",
    reference = "GENCODE M39 / GRCm39 / Ensembl 116",
    quantifier = "Salmon 1.10.3 decoy-aware mapping-only",
    genes = nrow(expected_counts), samples = ncol(expected_counts),
    timepoint_month = 2,
    groups = list(BA2 = 3L, Sham2 = 3L),
    md5_policy = "按用户要求暂不以供应商MD5作为阻断条件；保留本地SHA-256清单",
    count_contract = list(
      gene_expected_counts = "Salmon概率分配得到的未取整基因级expected count",
      gene_counts_length_scaled = "tximport lengthScaledTPM count-like矩阵，用于T2基因级差异分析",
      gene_tpm = "Salmon聚合的基因级TPM，用于表达谱和QC，不进入edgeR模型"
    )
  ),
  file.path(output_dir, "stage_summary.json"), pretty = TRUE, auto_unbox = TRUE
)
cat("第二月 Salmon 导入完成：", nrow(expected_counts), "个基因，",
    ncol(expected_counts), "个样本。\n", sep = "")

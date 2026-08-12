mouse_first_batch_expected_design <- function() {
  data.frame(
    sample_id = c(
      "C41", "C49", "D23", "D3", "D11", "D21",
      "D36", "D37", "D38", "C51", "C53", "C55"
    ),
    group = c(
      rep("Sham", 3L), rep("BCAS-Acr", 3L),
      rep("BCAS", 3L), rep("Acr", 3L)
    ),
    treatment = c(
      rep("Sham", 3L), rep("BCAS-Acr", 3L),
      rep("BCAS", 3L), rep("Acr", 3L)
    ),
    bcas_status = c(rep(0L, 3L), rep(1L, 6L), rep(0L, 3L)),
    acrolein_status = c(rep(0L, 3L), rep(1L, 3L), rep(0L, 3L), rep(1L, 3L)),
    stringsAsFactors = FALSE
  )
}

validate_mouse_first_batch_manifest <- function(manifest) {
  required <- c(
    "sample_id", "group", "treatment", "bcas_status", "acrolein_status",
    "sequencing_run_head", "mate1_path", "mate2_path", "mate1_md5",
    "mate2_md5", "mate1_bytes", "mate2_bytes", "paired", "included"
  )
  missing <- setdiff(required, names(manifest))
  if (length(missing)) {
    abort_pipeline(
      paste0("第一批小鼠样本清单缺少字段：", paste(missing, collapse = ", ")),
      "bcas_input_error"
    )
  }
  if (nrow(manifest) != 12L || anyDuplicated(manifest$sample_id) ||
      anyNA(manifest$sample_id) || any(!nzchar(manifest$sample_id))) {
    abort_pipeline("第一批小鼠样本清单必须包含12个唯一非空样本。", "bcas_input_error")
  }
  manifest$included <- as.logical(manifest$included)
  manifest$paired <- as.logical(manifest$paired)
  if (anyNA(manifest$included) || anyNA(manifest$paired) ||
      !all(manifest$included) || !all(manifest$paired)) {
    abort_pipeline("第一批原始数据要求12个样本全部纳入且均为双端测序。", "bcas_input_error")
  }

  expected <- mouse_first_batch_expected_design()
  observed <- manifest[match(expected$sample_id, manifest$sample_id), names(expected), drop = FALSE]
  rownames(observed) <- NULL
  if (anyNA(observed$sample_id) || !identical(observed, expected)) {
    abort_pipeline("第一批小鼠样本与用户确认的四组二因素编码不一致。", "bcas_input_error")
  }
  group_size <- table(factor(manifest$group, levels = c("Sham", "BCAS-Acr", "BCAS", "Acr")))
  if (!identical(as.integer(group_size), rep(3L, 4L))) {
    abort_pipeline("Sham、BCAS-Acr、BCAS、Acr必须各有3只小鼠。", "bcas_input_error")
  }
  valid_md5 <- function(value) grepl("^[0-9a-f]{32}$", value)
  if (anyNA(manifest$sequencing_run_head) || any(!nzchar(manifest$sequencing_run_head)) ||
      any(!valid_md5(manifest$mate1_md5)) || any(!valid_md5(manifest$mate2_md5)) ||
      any(!is.finite(as.numeric(manifest$mate1_bytes))) ||
      any(!is.finite(as.numeric(manifest$mate2_bytes))) ||
      any(as.numeric(manifest$mate1_bytes) <= 0) ||
      any(as.numeric(manifest$mate2_bytes) <= 0)) {
    abort_pipeline("测序run、MD5或FASTQ字节数不合法。", "bcas_input_error")
  }
  manifest
}

assess_mouse_first_batch_run_confounding <- function(manifest) {
  manifest <- validate_mouse_first_batch_manifest(manifest)
  primary <- manifest[manifest$group %in% c("Sham", "BCAS-Acr"), , drop = FALSE]
  primary$group <- factor(primary$group, levels = c("Sham", "BCAS-Acr"))
  primary$sequencing_run_head <- factor(primary$sequencing_run_head)
  design <- stats::model.matrix(~ group + sequencing_run_head, data = primary)
  run_by_group <- table(primary$group, primary$sequencing_run_head)
  data.frame(
    comparison = "BCAS-Acr_vs_Sham",
    n_samples = nrow(primary),
    n_groups = nlevels(primary$group),
    n_runs = nlevels(primary$sequencing_run_head),
    design_columns = ncol(design),
    design_rank = qr(design)$rank,
    fully_confounded = qr(design)$rank < ncol(design),
    run_by_group = paste(
      apply(run_by_group, 1L, function(values) paste(values, collapse = ",")),
      collapse = ";"
    ),
    interpretation = if (qr(design)$rank < ncol(design)) {
      "主处理效应与测序run不可同时估计；重新定量不能消除该混杂"
    } else {
      "主处理效应与测序run可分别估计"
    },
    stringsAsFactors = FALSE
  )
}

round_mouse_expected_counts <- function(counts) {
  if (!is.matrix(counts) || anyNA(counts) || any(!is.finite(counts)) ||
      any(counts < 0)) {
    abort_pipeline("Salmon expected count必须是有限非负矩阵。", "bcas_input_error")
  }
  rounded <- round(counts)
  if (max(rounded, na.rm = TRUE) <= .Machine$integer.max) {
    storage.mode(rounded) <- "integer"
  }
  rounded
}

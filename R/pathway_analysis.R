validate_ranked_statistics <- function(statistic) {
  if (!is.numeric(statistic) || is.null(names(statistic))) {
    abort_pipeline("预排序统计量必须是带 gene_id 名称的数值向量。", "bcas_pathway_error")
  }
  if (anyNA(statistic) || any(!is.finite(statistic)) || any(!nzchar(names(statistic))) ||
      anyDuplicated(names(statistic))) {
    abort_pipeline("预排序统计量不得包含 NA/Inf、空名称或重复 gene_id。", "bcas_pathway_error")
  }
  sort(statistic, decreasing = TRUE)
}

validate_gene_sets <- function(gene_sets) {
  if (!is.list(gene_sets) || !length(gene_sets) || is.null(names(gene_sets)) ||
      any(!nzchar(names(gene_sets))) || anyDuplicated(names(gene_sets))) {
    abort_pipeline("gene_sets 必须是具有唯一非空名称的非空列表。", "bcas_pathway_error")
  }
  lapply(gene_sets, function(genes) unique(as.character(genes[nzchar(genes)])))
}

run_camera <- function(expression, design, contrast, gene_sets,
                       inter_gene_cor = 0.01) {
  require_package("limma", "CAMERA 需要 limma")
  gene_sets <- validate_gene_sets(gene_sets)
  gene_ids <- rownames(expression)
  if (is.null(gene_ids) || anyDuplicated(gene_ids)) {
    abort_pipeline("CAMERA 表达对象必须具有唯一 gene_id 行名。", "bcas_pathway_error")
  }
  index <- limma::ids2indices(gene_sets, gene_ids, remove.empty = TRUE)
  if (!length(index)) {
    abort_pipeline("没有基因集与表达矩阵发生重叠。", "bcas_pathway_error")
  }
  result <- limma::camera(
    expression,
    index = index,
    design = design,
    contrast = contrast,
    inter.gene.cor = inter_gene_cor,
    sort = FALSE
  )
  result$pathway <- rownames(result)
  rownames(result) <- NULL
  names(result) <- sub("NGenes", "n_genes", names(result), fixed = TRUE)
  names(result) <- sub("Direction", "direction", names(result), fixed = TRUE)
  names(result) <- sub("PValue", "p_value", names(result), fixed = TRUE)
  names(result) <- sub("FDR", "fdr", names(result), fixed = TRUE)
  result[, c("pathway", setdiff(names(result), "pathway")), drop = FALSE]
}

run_camera_preranked <- function(statistic, gene_sets, inter_gene_cor = 0.01) {
  require_package("limma", "cameraPR 需要 limma")
  statistic <- validate_ranked_statistics(statistic)
  gene_sets <- validate_gene_sets(gene_sets)
  index <- limma::ids2indices(gene_sets, names(statistic), remove.empty = TRUE)
  result <- limma::cameraPR(
    statistic,
    index = index,
    inter.gene.cor = inter_gene_cor,
    sort = FALSE
  )
  result$pathway <- rownames(result)
  rownames(result) <- NULL
  names(result) <- sub("NGenes", "n_genes", names(result), fixed = TRUE)
  names(result) <- sub("Direction", "direction", names(result), fixed = TRUE)
  names(result) <- sub("PValue", "p_value", names(result), fixed = TRUE)
  names(result) <- sub("FDR", "fdr", names(result), fixed = TRUE)
  result[, c("pathway", setdiff(names(result), "pathway")), drop = FALSE]
}

run_fgsea_preranked <- function(statistic, gene_sets, min_size = 10L,
                                max_size = 500L, eps = 1e-10,
                                seed = 20260730L) {
  require_package("fgsea", "预排序 GSEA 需要 fgsea")
  statistic <- validate_ranked_statistics(statistic)
  gene_sets <- validate_gene_sets(gene_sets)
  if (length(seed) != 1L || is.na(seed) || !is.finite(seed)) {
    abort_pipeline("fgsea seed 必须是有限数值标量。", "bcas_config_error")
  }
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  previous_seed <- if (had_seed) get(".Random.seed", envir = .GlobalEnv) else NULL
  on.exit({
    if (had_seed) {
      assign(".Random.seed", previous_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(as.integer(seed))
  result <- fgsea::fgseaMultilevel(
    pathways = gene_sets,
    stats = statistic,
    minSize = min_size,
    maxSize = max_size,
    eps = eps
  )
  result <- as.data.frame(result, stringsAsFactors = FALSE)
  result$leading_edge <- vapply(
    result$leadingEdge,
    function(x) paste(as.character(x), collapse = ";"),
    character(1)
  )
  result$leadingEdge <- NULL
  names(result) <- sub("pval", "p_value", names(result), fixed = TRUE)
  names(result) <- sub("padj", "fdr", names(result), fixed = TRUE)
  valid <- is.finite(result$NES) & is.finite(result$p_value) & is.finite(result$fdr)
  result$calculation_status <- ifelse(valid, "PASS", "WARN")
  if (any(!valid)) {
    warning(
      paste0(
        "fgsea 有 ", sum(!valid),
        " 个通路因统计量不平衡等原因无法计算完整 NES/P/FDR；已保留并标记为 WARN。"
      ),
      call. = FALSE
    )
  }
  result[order(result$p_value, result$pathway), , drop = FALSE]
}
decorate_pathway_result <- function(table, analysis, method) {
  if (!is.data.frame(table)) {
    abort_pipeline("通路结果必须是 data.frame。", "bcas_pathway_error")
  }
  method <- match.arg(method, c("camera", "fgsea"))
  context <- analysis$table
  scalar_context <- function(field) {
    value <- unique(context[[field]])
    if (length(value) != 1L || is.na(value) || !nzchar(as.character(value))) {
      abort_pipeline(
        paste0("通路结果上下文字段不唯一：", field),
        "bcas_pathway_error"
      )
    }
    value
  }
  cohort_id <- scalar_context("cohort_id")
  region <- scalar_context("region")
  contrast_id <- scalar_context("contrast_id")
  n_total <- unique(context$n_total)
  if (length(n_total) != 1L || is.na(n_total) || n_total <= 0) {
    abort_pipeline("通路结果 n_total 必须是正数标量。", "bcas_pathway_error")
  }
  if (!nrow(table)) {
    return(data.frame(
      cohort_id = character(), region = character(), contrast_id = character(),
      method = character(), n_total = integer(), pathway = character(),
      stringsAsFactors = FALSE
    ))
  }
  required <- c("pathway", "p_value", "fdr")
  missing <- setdiff(required, names(table))
  if (length(missing)) {
    abort_pipeline(
      paste0("通路结果缺少字段：", paste(missing, collapse = ", ")),
      "bcas_pathway_error"
    )
  }
  if (anyNA(table$pathway) || any(!nzchar(table$pathway)) ||
      anyDuplicated(table$pathway)) {
    abort_pipeline("单队列通路名称必须非空且唯一。", "bcas_pathway_error")
  }
  result <- table
  if (identical(method, "fgsea")) {
    if (!"NES" %in% names(result)) {
      abort_pipeline("fgsea 结果缺少 NES 字段。", "bcas_pathway_error")
    }
    valid <- is.finite(result$NES) & is.finite(result$p_value) & is.finite(result$fdr)
    result$calculation_status <- ifelse(valid, "PASS", "WARN")
    result$direction <- ifelse(valid, ifelse(result$NES >= 0, "Up", "Down"), NA_character_)
  } else if (!"direction" %in% names(result)) {
    abort_pipeline("CAMERA 结果缺少 direction。", "bcas_pathway_error")
  }
  prefix <- data.frame(
    cohort_id = rep(as.character(cohort_id), nrow(result)),
    region = rep(as.character(region), nrow(result)),
    contrast_id = rep(as.character(contrast_id), nrow(result)),
    method = rep(method, nrow(result)),
    n_total = rep(as.integer(n_total), nrow(result)),
    stringsAsFactors = FALSE
  )
  cbind(prefix, result)
}

validate_camera_meta_table <- function(table) {
  required <- c(
    "cohort_id", "region", "contrast_id", "method", "n_total",
    "pathway", "direction", "p_value"
  )
  missing <- setdiff(required, names(table))
  if (length(missing)) {
    abort_pipeline(
      paste0("CAMERA Meta 输入缺少字段：", paste(missing, collapse = ", ")),
      "bcas_pathway_error"
    )
  }
  scalar_fields <- c("cohort_id", "region", "contrast_id", "method", "n_total")
  invalid_scalar <- vapply(table[scalar_fields], function(x) length(unique(x)) != 1L, logical(1))
  if (any(invalid_scalar) || !identical(unique(table$method), "camera")) {
    abort_pipeline("单个 CAMERA 表必须只有一个队列、脑区、比较、方法和样本数。", "bcas_pathway_error")
  }
  if (anyDuplicated(table$pathway) || anyNA(table$p_value) ||
      any(table$p_value < 0 | table$p_value > 1) ||
      any(!table$direction %in% c("Up", "Down")) ||
      anyNA(table$n_total) || any(table$n_total <= 0)) {
    abort_pipeline("CAMERA Meta 输入包含重复通路、非法方向、P 值或样本数。", "bcas_pathway_error")
  }
  invisible(TRUE)
}

run_stratified_pathway_stouffer <- function(camera_tables, min_cohorts = 2L,
                                            p_value_floor = 1e-300,
                                            max_single_cohort_weight = 0.80) {
  if (!is.list(camera_tables)) {
    abort_pipeline("CAMERA Meta 输入必须是队列表列表。", "bcas_pathway_error")
  }
  camera_tables <- Filter(function(x) is.data.frame(x) && nrow(x), camera_tables)
  if (!length(camera_tables)) return(data.frame())
  invisible(lapply(camera_tables, validate_camera_meta_table))
  keys <- vapply(camera_tables, function(x) {
    paste(unique(x$region), unique(x$contrast_id), sep = "||")
  }, character(1))
  all_strata <- split(camera_tables, keys)
  duplicated_strata <- vapply(all_strata, function(tables) {
    ids <- vapply(tables, function(x) unique(x$cohort_id), character(1))
    anyDuplicated(ids) > 0L
  }, logical(1))
  if (any(duplicated_strata)) {
    abort_pipeline("同一脑区和比较内不允许重复 cohort_id。", "bcas_pathway_error")
  }
  strata <- Filter(
    function(x) length(x) >= min_cohorts,
    all_strata
  )
  if (!length(strata)) return(data.frame())

  combined <- lapply(names(strata), function(stratum_id) {
    long <- do.call(rbind, lapply(strata[[stratum_id]], function(table) {
      table[, c(
        "cohort_id", "region", "contrast_id", "pathway",
        "direction", "p_value", "n_total"
      ), drop = FALSE]
    }))
    pathway_rows <- split(long, long$pathway)
    rows <- lapply(pathway_rows, function(pathway) {
      if (nrow(pathway) < min_cohorts) return(NULL)
      pathway <- pathway[order(pathway$cohort_id), , drop = FALSE]
      direction_sign <- ifelse(pathway$direction == "Up", 1, -1)
      z <- signed_z_from_p(pathway$p_value, direction_sign, p_value_floor)
      weights <- sqrt(pathway$n_total)
      combined_z <- sum(weights * z) / sqrt(sum(weights^2))
      data.frame(
        meta_stratum = stratum_id,
        pathway = pathway$pathway[1L],
        region = pathway$region[1L],
        contrast_id = pathway$contrast_id[1L],
        method = "camera_signed_stouffer",
        k = nrow(pathway),
        z_score = combined_z,
        direction = if (combined_z >= 0) "Up" else "Down",
        p_value = 2 * stats::pnorm(-abs(combined_z)),
        direction_pattern = paste0(
          pathway$cohort_id, ":", pathway$direction,
          collapse = ";"
        ),
        same_direction = length(unique(pathway$direction)) == 1L,
        max_weight = max(weights^2 / sum(weights^2)),
        loo_sign_stable = stouffer_leave_one_out_stable(z, weights, combined_z),
        stringsAsFactors = FALSE
      )
    })
    result <- do.call(rbind, Filter(Negate(is.null), rows))
    if (is.null(result) || !nrow(result)) return(NULL)
    result$fdr <- stats::p.adjust(result$p_value, method = "BH")
    result$weight_gate <- ifelse(
      result$max_weight <= max_single_cohort_weight,
      "PASS",
      "WARN"
    )
    result[order(result$p_value, result$pathway), , drop = FALSE]
  })
  result <- do.call(rbind, Filter(Negate(is.null), combined))
  if (is.null(result)) return(data.frame())
  rownames(result) <- NULL
  result
}

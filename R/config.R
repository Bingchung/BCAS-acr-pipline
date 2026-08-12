`%||%` <- function(x, y) {
  if (is.null(x)) y else x
}

read_yaml_config <- function(path) {
  require_package("yaml", "无法读取项目配置")
  if (length(path) != 1L || !file.exists(path)) {
    abort_pipeline(
      paste0("配置文件不存在：", paste(path, collapse = ", ")),
      class = "bcas_config_error"
    )
  }
  # HPC 节点可能没有可用的 UTF-8 locale，因此不能依赖 read_yaml 的本地编码默认值。
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
  config <- yaml::yaml.load(paste(lines, collapse = "\n"))
  if (!is.list(config) || is.null(config$version)) {
    abort_pipeline(
      paste0("配置文件缺少顶层 `version`：", path),
      class = "bcas_config_error"
    )
  }
  config
}

read_cohort_configs <- function(directory) {
  if (!dir.exists(directory)) {
    return(list())
  }
  paths <- sort(list.files(
    directory,
    pattern = "[.](yml|yaml)$",
    full.names = TRUE,
    ignore.case = TRUE
  ))
  configs <- lapply(paths, read_yaml_config)
  configs <- Filter(function(x) !identical(x$enabled, FALSE), configs)
  if (!length(configs)) {
    return(list())
  configs <- Filter(function(x) !identical(x$analysis_enabled, FALSE), configs)
  }
  ids <- vapply(configs, function(x) x$cohort_id %||% NA_character_, character(1))
  if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
    abort_pipeline(
      "队列配置必须包含非空且唯一的 `cohort_id`。",
      class = "bcas_config_error"
    )
  }
  names(configs) <- ids
  configs
}

get_config_entry <- function(config, section, id) {
  entries <- config[[section]]
  if (is.null(entries) || is.null(entries[[id]])) {
    abort_pipeline(
      paste0("配置 `", section, "` 中不存在条目 `", id, "`。"),
      class = "bcas_config_error"
    )
  }
  entries[[id]]
}

read_gmt <- function(path) {
  if (!file.exists(path)) {
    abort_pipeline(paste0("GMT 文件不存在：", path), class = "bcas_config_error")
  }
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
  fields <- strsplit(lines[nzchar(lines)], "\t", fixed = FALSE)
  invalid <- lengths(fields) < 3L
  if (any(invalid)) {
    abort_pipeline(
      paste0("GMT 存在少于 3 列的行：", paste(which(invalid), collapse = ", ")),
      class = "bcas_config_error"
    )
  }
  sets <- lapply(fields, function(x) unique(x[-c(1L, 2L)]))
  names(sets) <- vapply(fields, `[[`, character(1), 1L)
  if (anyDuplicated(names(sets))) {
    abort_pipeline("GMT 基因集名称必须唯一。", class = "bcas_config_error")
  }
  sets
}

load_enabled_gene_sets <- function(config) {
  collections <- config$collections %||% list()
  enabled <- Filter(
    function(x) isTRUE(x$enabled) && !identical(x$pathway_enabled, FALSE),
    collections
  )
  if (!length(enabled)) {
    return(list())
  }
  loaded <- lapply(enabled, function(x) {
    if (!identical(x$source, "gmt")) {
      abort_pipeline(
        paste0("暂不支持基因集来源：", x$source),
        class = "bcas_config_error"
      )
    }
    read_gmt(x$path)
  })
  result <- list()
  for (collection in loaded) {
    duplicated <- intersect(names(result), names(collection))
    if (length(duplicated)) {
      abort_pipeline(
        paste0("启用的基因集集合存在重名：", paste(duplicated, collapse = ", ")),
        class = "bcas_config_error"
      )
    }
    result[names(collection)] <- collection
  }
  result
}

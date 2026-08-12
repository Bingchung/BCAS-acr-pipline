# 构造带类别的错误，便于测试精确区分数据契约、设计矩阵和运行环境失败。
abort_pipeline <- function(message, class = "bcas_pipeline_error", details = list()) {
  condition <- c(list(message = message, call = NULL), details)
  class(condition) <- c(class, "error", "condition")
  stop(condition)
}

require_package <- function(package, reason = NULL) {
  if (!requireNamespace(package, quietly = TRUE)) {
    suffix <- if (is.null(reason)) "" else paste0("；", reason)
    abort_pipeline(
      paste0("缺少必需的 R 包 `", package, "`", suffix, "。"),
      class = "bcas_dependency_error"
    )
  }
  invisible(TRUE)
}

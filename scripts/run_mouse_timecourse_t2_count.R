#!/usr/bin/env Rscript

# 显式把公共函数载入全局环境，避免 lapply 匿名环境丢失配置和输出函数。
args <- commandArgs(trailingOnly = TRUE)
project_root <- normalizePath(if (length(args)) args[[1L]] else ".", mustWork = TRUE)
setwd(project_root)
for (path in c(
  "R/conditions.R", "R/config.R", "R/artifacts.R", "R/pathway_analysis.R"
)) {
  sys.source(file.path(project_root, path), envir = .GlobalEnv)
}
sys.source(
  file.path(project_root, "scripts", "run_mouse_timecourse_t2_count_core.R"),
  envir = .GlobalEnv
)

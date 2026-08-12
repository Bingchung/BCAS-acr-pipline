# 转录组投稿图的轻量视觉辅助函数。
# 这些函数只依赖 base R；绘图脚本显式加载 ggplot2，避免为样式工具引入新包。

transcriptome_pathway_labels <- function(pathways) {
  if (!is.character(pathways)) {
    stop("pathways 必须是字符向量。", call. = FALSE)
  }

  label_map <- c(
    KEGG_OXIDATIVE_PHOSPHORYLATION = "Oxidative phosphorylation",
    KEGG_LYSOSOME = "Lysosome",
    KEGG_GLUTATHIONE_METABOLISM = "Glutathione metabolism",
    KEGG_CYTOKINE_CYTOKINE_RECEPTOR_INTERACTION = "Cytokine-cytokine receptor interaction",
    KEGG_JAK_STAT_SIGNALING_PATHWAY = "JAK-STAT signaling pathway",
    KEGG_FATTY_ACID_METABOLISM = "Fatty acid metabolism",
    KEGG_CHEMOKINE_SIGNALING_PATHWAY = "Chemokine signaling pathway",
    KEGG_COMPLEMENT_AND_COAGULATION_CASCADES = "Complement and coagulation cascades",
    KEGG_FOCAL_ADHESION = "Focal adhesion",
    KEGG_ECM_RECEPTOR_INTERACTION = "ECM-receptor interaction",
    KEGG_ADHERENS_JUNCTION = "Adherens junction",
    KEGG_SPHINGOLIPID_METABOLISM = "Sphingolipid metabolism",
    KEGG_GLYCEROLIPID_METABOLISM = "Glycerolipid metabolism",
    KEGG_ANTIGEN_PROCESSING_AND_PRESENTATION = "Antigen processing and presentation",
    KEGG_B_CELL_RECEPTOR_SIGNALING_PATHWAY = "B cell receptor signaling pathway",
    KEGG_CYTOSOLIC_DNA_SENSING_PATHWAY = "Cytosolic DNA-sensing pathway",
    KEGG_LEUKOCYTE_TRANSENDOTHELIAL_MIGRATION = "Leukocyte transendothelial migration",
    KEGG_NOD_LIKE_RECEPTOR_SIGNALING_PATHWAY = "NOD-like receptor signaling pathway",
    KEGG_RIG_I_LIKE_RECEPTOR_SIGNALING_PATHWAY = "RIG-I-like receptor signaling pathway",
    KEGG_TOLL_LIKE_RECEPTOR_SIGNALING_PATHWAY = "Toll-like receptor signaling pathway",
    KEGG_T_CELL_RECEPTOR_SIGNALING_PATHWAY = "T cell receptor signaling pathway",
    KEGG_ADIPOCYTOKINE_SIGNALING_PATHWAY = "Adipocytokine signaling pathway",
    KEGG_GLYCEROPHOSPHOLIPID_METABOLISM = "Glycerophospholipid metabolism",
    KEGG_INSULIN_SIGNALING_PATHWAY = "Insulin signaling pathway",
    KEGG_PPAR_SIGNALING_PATHWAY = "PPAR signaling pathway",
    KEGG_PEROXISOME = "Peroxisome",
    KEGG_REGULATION_OF_AUTOPHAGY = "Regulation of autophagy",
    KEGG_TIGHT_JUNCTION = "Tight junction",
    KEGG_VASCULAR_SMOOTH_MUSCLE_CONTRACTION = "Vascular smooth muscle contraction",
    KEGG_VEGF_SIGNALING_PATHWAY = "VEGF signaling pathway"
  )

  labels <- unname(label_map[pathways])
  missing <- is.na(labels)
  if (any(missing)) {
    # 未登记的新通路仍需得到可读标签，避免内部字段名直接进入投稿图。
    fallback <- gsub("_", " ", sub("^KEGG_", "", pathways[missing]))
    labels[missing] <- tools::toTitleCase(tolower(fallback))
  }
  labels
}

transcriptome_evidence_score <- function(p_values, cap = 4, floor = 0.5) {
  if (!is.numeric(p_values) || length(cap) != 1L || length(floor) != 1L ||
      !is.finite(cap) || !is.finite(floor) || cap <= floor || floor <= 0) {
    stop("p_values、cap 与 floor 的类型或取值无效。", call. = FALSE)
  }
  invalid <- !is.na(p_values) & (!is.finite(p_values) | p_values < 0 | p_values > 1)
  if (any(invalid)) {
    stop("P/FDR 必须位于 [0, 1]。", call. = FALSE)
  }

  safe_values <- pmax(p_values, .Machine$double.xmin)
  pmax(floor, pmin(-log10(safe_values), cap))
}

transcriptome_significance <- function(p_values, threshold = 0.05) {
  if (!is.numeric(p_values) || length(threshold) != 1L ||
      !is.finite(threshold) || threshold <= 0 || threshold >= 1) {
    stop("显著性阈值或 P/FDR 类型无效。", call. = FALSE)
  }
  invalid <- !is.na(p_values) & (!is.finite(p_values) | p_values < 0 | p_values > 1)
  if (any(invalid)) {
    stop("P/FDR 必须位于 [0, 1]。", call. = FALSE)
  }

  factor(!is.na(p_values) & p_values < threshold,
         levels = c(FALSE, TRUE),
         labels = c("Not significant", "Significant"))
}

transcriptome_symmetric_limit <- function(values, step = 0.5, minimum = 1) {
  if (!is.numeric(values) || !is.numeric(step) || !is.numeric(minimum) ||
      length(step) != 1L || length(minimum) != 1L ||
      !is.finite(step) || !is.finite(minimum) || step <= 0 || minimum <= 0) {
    stop("values、step 与 minimum 的类型或取值无效。", call. = FALSE)
  }
  finite_values <- values[is.finite(values)]
  if (!length(finite_values)) {
    stop("至少需要一个有限效应值计算色标范围。", call. = FALSE)
  }
  max(minimum, ceiling(max(abs(finite_values)) / step) * step)
}

transcriptome_validate_table <- function(data, required_columns, expected_values = NULL,
                                         key_column = NULL, data_name = "输入数据") {
  if (!is.data.frame(data) || !is.character(required_columns) || !length(required_columns) ||
      !is.character(data_name) || length(data_name) != 1L || !nzchar(data_name)) {
    stop("数据表校验参数无效。", call. = FALSE)
  }
  missing_columns <- setdiff(required_columns, names(data))
  if (length(missing_columns)) {
    stop(sprintf("%s 缺少字段：%s", data_name, paste(missing_columns, collapse = ", ")),
         call. = FALSE)
  }

  if (!is.null(expected_values)) {
    if (!is.character(key_column) || length(key_column) != 1L ||
        !key_column %in% names(data) || !is.character(expected_values)) {
      stop("预期值校验参数无效。", call. = FALSE)
    }
    missing_values <- setdiff(expected_values, data[[key_column]])
    if (length(missing_values)) {
      stop(sprintf("%s 缺少 %s：%s", data_name, key_column,
                   paste(missing_values, collapse = ", ")), call. = FALSE)
    }
  }
  invisible(TRUE)
}

transcriptome_figure_theme <- function(base_family = "Arial", base_size = 9) {
  if (!is.character(base_family) || length(base_family) != 1L || !nzchar(base_family) ||
      !is.numeric(base_size) || length(base_size) != 1L ||
      !is.finite(base_size) || base_size <= 0) {
    stop("字体或字号参数无效。", call. = FALSE)
  }

  # 投稿图只保留轴线与刻度，让数据承担主要视觉重量，同时确保缩版后仍可读。
  ggplot2::theme_classic(base_family = base_family, base_size = base_size) +
    ggplot2::theme(
      axis.line = ggplot2::element_line(colour = "#343434", linewidth = 0.35),
      axis.ticks = ggplot2::element_line(colour = "#343434", linewidth = 0.35),
      axis.ticks.length = grid::unit(1.4, "mm"),
      axis.text = ggplot2::element_text(colour = "#222222"),
      axis.title = ggplot2::element_text(colour = "#222222"),
      plot.title = ggplot2::element_text(face = "bold", size = base_size + 1.5,
                                         colour = "#111111", margin = ggplot2::margin(b = 2)),
      plot.subtitle = ggplot2::element_text(size = base_size - 0.5, colour = "#555555",
                                            margin = ggplot2::margin(b = 7)),
      plot.tag = ggplot2::element_text(face = "bold", size = base_size + 2,
                                       colour = "#111111"),
      plot.tag.position = "topleft",
      legend.position = "bottom",
      legend.box = "vertical",
      legend.margin = ggplot2::margin(t = 2),
      legend.key.height = grid::unit(3.5, "mm"),
      legend.key.width = grid::unit(7, "mm"),
      legend.title = ggplot2::element_text(face = "bold"),
      plot.margin = ggplot2::margin(8, 10, 8, 12)
    )
}


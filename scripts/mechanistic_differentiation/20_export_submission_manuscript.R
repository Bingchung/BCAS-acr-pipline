#!/usr/bin/env Rscript
# 转录组主图 v2 投稿版（KEGG 单一通路来源）
#   a) 组合效应：气泡颜色 = NES，面积 = 截断后的 -log10(FDR)，黑边 = FDR < 0.05
#   b) 双时间：四类通路程序在独立 T1/T2 队列中的气泡矩阵
#   c) STING 焦点：同时导出气泡矩阵与效应热图候选版；二者均明确 nominal P 口径
#   d/e) SSN 网络原生构建并以矢量图层进入组合图
# 字体 Arial（Linux 使用度量兼容字体），PDF 为矢量，PNG 由 ragg 以 300 dpi 输出
# 输出: results/figures/Figure_7{A,B,C}_*.pdf/png + Figure_7_combined.pdf/png
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args) >= 1) args[1] else "."
required_packages <- c("ggplot2", "patchwork", "data.table", "igraph", "ragg")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
modern_stack <- getRversion() >= package_version("4.5.0") &&
  packageVersion("ggplot2") >= package_version("4.0.0") &&
  packageVersion("patchwork") >= package_version("1.3.0")
if (length(missing_packages) || !modern_stack) {
  stop(
    paste0(
      "绘图脚本必须通过 环境 bcas-acr-rnaseq 启动；",
      "当前 R=", getRversion(),
      "，ggplot2=", packageVersion("ggplot2"),
      "，patchwork=", packageVersion("patchwork"),
      if (length(missing_packages)) {
        paste0("，缺少包：", paste(missing_packages, collapse = ", "))
      } else {
        ""
      }
    ),
    call. = FALSE
  )
}
source(file.path(root, "scripts/mechanistic_differentiation/manuscript_figure_helpers.R"))
source(file.path(root, "scripts/mechanistic_differentiation/ssn_network_helpers.R"))

fig_dir <- file.path(root, "results/figures")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
in_dir <- file.path(root, "results/mechanistic_differentiation/08_sting_focus")
FONT <- "Arial"
theme_set(transcriptome_figure_theme(base_family = FONT, base_size = 9))

kegg <- fread(file.path(in_dir, "kegg_three_theme_fgsea_T1_all_T2.tsv"), sep = "	")
isg <- fread(file.path(in_dir, "cgas_sting_gene_level_T1_T2.tsv"), sep = "	")

a_paths <- c(
  "KEGG_OXIDATIVE_PHOSPHORYLATION",
  "KEGG_LYSOSOME",
  "KEGG_GLUTATHIONE_METABOLISM",
  "KEGG_CYTOKINE_CYTOKINE_RECEPTOR_INTERACTION",
  "KEGG_JAK_STAT_SIGNALING_PATHWAY",
  "KEGG_FATTY_ACID_METABOLISM"
)
b_theme <- data.table(
  theme = c(
    rep("Inflammation", 4),
    rep("Vascular", 3),
    rep("Lipid metabolism", 3),
    rep("Mitochondria / lysosome", 2)
  ),
  pathway = c(
    "KEGG_CYTOKINE_CYTOKINE_RECEPTOR_INTERACTION",
    "KEGG_CHEMOKINE_SIGNALING_PATHWAY",
    "KEGG_JAK_STAT_SIGNALING_PATHWAY",
    "KEGG_COMPLEMENT_AND_COAGULATION_CASCADES",
    "KEGG_FOCAL_ADHESION",
    "KEGG_ECM_RECEPTOR_INTERACTION",
    "KEGG_ADHERENS_JUNCTION",
    "KEGG_FATTY_ACID_METABOLISM",
    "KEGG_SPHINGOLIPID_METABOLISM",
    "KEGG_GLYCEROLIPID_METABOLISM",
    "KEGG_OXIDATIVE_PHOSPHORYLATION",
    "KEGG_LYSOSOME"
  )
)
core_genes <- c(
  "Irf7", "Cxcl10", "Ifit1", "Ifit3", "Isg15", "Oas1a", "Oasl1", "Oasl2",
  "Stat1", "Gbp2", "Gbp5", "Usp18", "Trim30a", "Sting1", "Cgas"
)
# 该子集沿用历史聚焦展示，未形成预注册筛选规则，因此只能作描述性展示。

transcriptome_validate_table(
  kegg,
  c(
    "pathway", "T1_BCAS_Acr_vs_Sham_NES", "T1_BCAS_Acr_vs_Sham_fdr",
    "T1_BCAS_vs_Sham_NES", "T1_BCAS_vs_Sham_fdr",
    "T1_Acr_vs_Sham_NES", "T1_Acr_vs_Sham_fdr", "T2_NES", "T2_fdr"
  ),
  unique(c(a_paths, b_theme$pathway)),
  "pathway",
  "KEGG 绘图数据"
)
transcriptome_validate_table(
  isg,
  c("symbol", "T1_joint_logFC", "T1_joint_p", "T2_logFC", "T2_p"),
  core_genes,
  "symbol",
  "STING/ISG 绘图数据"
)

# 面积编码在极小 P 值处截断，避免个别强信号吞没其余点；黑边单独传达阈值判断。
prepare_bubble_metrics <- function(data, p_column) {
  p_values <- data[[p_column]]
  data[, evidence := transcriptome_evidence_score(p_values)]
  data[, significance := transcriptome_significance(p_values)]
  data
}

bubble_scales <- function(effect_title, effect_limit, evidence_title, significance_labels) {
  list(
    scale_fill_gradient2(
      low = "#3B4CC0",
      mid = "#F7F7F7",
      high = "#B40426",
      midpoint = 0,
      limits = c(-effect_limit, effect_limit),
      name = effect_title
    ),
    scale_size_continuous(
      range = c(2.3, 6.1),
      limits = c(0.5, 4),
      breaks = c(1, 2, 3, 4),
      labels = c("1", "2", "3", ">=4"),
      name = evidence_title
    ),
    scale_colour_manual(
      values = c("Not significant" = "#C6C6C6", "Significant" = "#111111"),
      breaks = "Significant",
      labels = significance_labels[1],
      name = NULL
    ),
    guides(
      fill = guide_colourbar(
        order = 1,
        title.position = "top",
        display = "rectangles",
        barwidth = grid::unit(27, "mm"),
        barheight = grid::unit(2.5, "mm")
      ),
      size = guide_legend(
        order = 2,
        title.position = "top",
        override.aes = list(fill = "#F7F7F7", colour = "#777777")
      ),
      colour = guide_legend(
        order = 3,
        title.position = "top",
        override.aes = list(fill = "#F7F7F7", size = 4, shape = 21, stroke = 0.6)
      )
    )
  )
}

bubble_theme <- theme(
  axis.title.y = element_blank(),
  axis.text.x = element_text(face = "bold", margin = margin(t = 4)),
  axis.text.y = element_text(margin = margin(r = 4)),
  legend.box = "horizontal",
  legend.spacing.x = grid::unit(3, "mm")
)

# ============ 面板 a：组合效应气泡矩阵 ============
a_dt <- kegg[pathway %in% a_paths]
plot_a <- rbind(
  a_dt[, .(pathway, contrast = "BCAS vs Sham", NES = T1_BCAS_vs_Sham_NES, fdr = T1_BCAS_vs_Sham_fdr)],
  a_dt[, .(pathway, contrast = "Acr vs Sham", NES = T1_Acr_vs_Sham_NES, fdr = T1_Acr_vs_Sham_fdr)],
  a_dt[, .(pathway, contrast = "BCAS+Acr vs Sham", NES = T1_BCAS_Acr_vs_Sham_NES,
           fdr = T1_BCAS_Acr_vs_Sham_fdr)]
)
plot_a <- prepare_bubble_metrics(plot_a, "fdr")
plot_a[, pathway_label := factor(
  transcriptome_pathway_labels(pathway),
  levels = rev(transcriptome_pathway_labels(a_paths))
)]
plot_a[, contrast := factor(contrast, levels = c("BCAS vs Sham", "Acr vs Sham", "BCAS+Acr vs Sham"))]

# ============ 面板 b：四类通路程序 × 双时间 ============
b_dt <- merge(
  b_theme,
  kegg[, .(
    pathway,
    T1_NES = T1_BCAS_Acr_vs_Sham_NES,
    T1_fdr = T1_BCAS_Acr_vs_Sham_fdr,
    T2_NES,
    T2_fdr
  )],
  by = "pathway",
  sort = FALSE
)
plot_b <- rbind(
  b_dt[, .(theme, pathway, timepoint = "T1 (1 month)", NES = T1_NES, fdr = T1_fdr)],
  b_dt[, .(theme, pathway, timepoint = "T2 (2 months)", NES = T2_NES, fdr = T2_fdr)]
)
plot_b <- prepare_bubble_metrics(plot_b, "fdr")
plot_b[, theme := factor(
  theme,
  levels = c("Inflammation", "Vascular", "Lipid metabolism", "Mitochondria / lysosome")
)]
plot_b[, pathway_label := factor(
  transcriptome_pathway_labels(pathway),
  levels = rev(transcriptome_pathway_labels(b_theme$pathway))
)]
plot_b[, timepoint := factor(timepoint, levels = c("T1 (1 month)", "T2 (2 months)"))]

# ============ 面板 c：STING/type I IFN 基因程序 ============
gene_dt <- isg[symbol %in% core_genes]
plot_c <- data.table(
  gene = rep(gene_dt$symbol, 2),
  timepoint = rep(c("T1 (1 month)", "T2 (2 months)"), each = nrow(gene_dt)),
  logFC = c(gene_dt$T1_joint_logFC, gene_dt$T2_logFC),
  p_value = c(gene_dt$T1_joint_p, gene_dt$T2_p)
)
plot_c <- prepare_bubble_metrics(plot_c, "p_value")
# 两种候选图使用同一预设顺序，避免按 T2 效应重新排序而强化视觉趋势。
plot_c[, gene := factor(gene, levels = rev(core_genes))]
plot_c[, timepoint := factor(timepoint, levels = c("T1 (1 month)", "T2 (2 months)"))]
plot_c[, nominal_marker := fifelse(significance == "Significant", "*", "")]

if (any(!is.finite(plot_a$NES)) || any(!is.finite(plot_b$NES)) ||
    any(!is.finite(plot_c$logFC))) {
  stop("选定面板包含缺失或非有限效应值，停止导出以避免静默丢点。", call. = FALSE)
}

nes_limit <- transcriptome_symmetric_limit(c(plot_a$NES, plot_b$NES))
logfc_limit <- transcriptome_symmetric_limit(plot_c$logFC)

pa <- ggplot(
  plot_a,
  aes(x = contrast, y = pathway_label, fill = NES, size = evidence, colour = significance)
) +
  geom_point(shape = 21, stroke = 0.5) +
  bubble_scales(
    "NES",
    nes_limit,
    expression(-log[10](FDR)),
    c("FDR < 0.05", "FDR >= 0.05")
  ) +
  scale_x_discrete(labels = c(
    "BCAS vs Sham" = "BCAS\nvs Sham",
    "Acr vs Sham" = "Acr\nvs Sham",
    "BCAS+Acr vs Sham" = "BCAS+Acr\nvs Sham"
  )) +
  labs(
    tag = "a",
    title = "Combined vs single-hit comparisons",
    subtitle = "T1 (1 month) | FDR across 30 preselected KEGG pathways",
    x = NULL
  ) +
  bubble_theme

pb <- ggplot(
  plot_b,
  aes(x = timepoint, y = pathway_label, fill = NES, size = evidence, colour = significance)
) +
  geom_point(shape = 21, stroke = 0.5) +
  bubble_scales(
    "NES",
    nes_limit,
    expression(-log[10](FDR)),
    c("FDR < 0.05", "FDR >= 0.05")
  ) +
  scale_x_discrete(labels = c(
    "T1 (1 month)" = "T1\n(1 month)",
    "T2 (2 months)" = "T2\n(2 months)"
  )) +
  facet_grid(
    rows = vars(theme),
    scales = "free_y",
    space = "free_y"
  ) +
  labs(
    tag = "b",
    title = "Pathway programs across time points",
    subtitle = "Independent cohorts | vs timepoint-matched Sham",
    x = NULL
  ) +
  bubble_theme +
  theme(
    strip.background = element_blank(),
    strip.text.y = element_text(angle = 0, face = "bold", colour = "#333333"),
    panel.spacing.y = grid::unit(1.2, "mm"),
    plot.margin = margin(8, 10, 8, 8)
  )
pb_boxed <- pb +
  labs(
    subtitle = "Independent cohorts | boxed pathway programs | vs timepoint-matched Sham"
  ) +
  theme(
    strip.background = element_rect(
      fill = "#F2F2F2", colour = "#5F6368", linewidth = 0.5
    ),
    strip.text.y = element_text(angle = 0, face = "bold", colour = "#222222"),
    panel.border = element_rect(fill = NA, colour = "#5F6368", linewidth = 0.55),
    panel.spacing.y = grid::unit(1.8, "mm")
  )

pc <- ggplot(
  plot_c,
  aes(x = timepoint, y = gene, fill = logFC, size = evidence, colour = significance)
) +
  geom_point(shape = 21, stroke = 0.5) +
  bubble_scales(
    expression(log[2] * FC),
    logfc_limit,
    expression(-log[10](P)),
    c("P < 0.05", "P >= 0.05")
  ) +
  scale_x_discrete(labels = c(
    "T1 (1 month)" = "T1\n(1 month)",
    "T2 (2 months)" = "T2\n(2 months)"
  )) +
  scale_y_discrete(labels = function(x) parse(text = paste0("italic(", x, ")"))) +
  labs(
    tag = "c",
    title = "STING / type I interferon gene program",
    subtitle = "Descriptive 15-gene subset | nominal P; no T2 gene passes FDR",
    x = NULL
  ) +
  bubble_theme
pc_heatmap <- ggplot(
  plot_c,
  aes(x = timepoint, y = gene, fill = logFC)
) +
  geom_tile(width = 0.82, height = 0.88, colour = "#F2F2F2", linewidth = 0.35) +
  geom_text(
    aes(label = nominal_marker),
    colour = "#111111",
    family = FONT,
    fontface = "bold",
    size = 3.2,
    vjust = 0.72
  ) +
  scale_fill_gradient2(
    low = "#3B4CC0",
    mid = "#F7F7F7",
    high = "#B40426",
    midpoint = 0,
    limits = c(-logfc_limit, logfc_limit),
    name = expression(log[2] * FC)
  ) +
  scale_x_discrete(
    labels = c(
      "T1 (1 month)" = "T1\n(1 month)",
      "T2 (2 months)" = "T2\n(2 months)"
    ),
    expand = expansion(add = 0.12)
  ) +
  scale_y_discrete(
    labels = function(x) parse(text = paste0("italic(", x, ")")),
    expand = expansion(add = 0.06)
  ) +
  coord_fixed(ratio = 0.45, clip = "off") +
  labs(
    tag = "c",
    title = "STING / type I interferon effect heatmap",
    subtitle = "Descriptive 15-gene subset | * nominal P < 0.05\nNo displayed gene passes FDR < 0.05",
    x = NULL,
    y = NULL
  ) +
  guides(
    fill = guide_colourbar(
      title.position = "top",
      display = "rectangles",
      barwidth = grid::unit(27, "mm"),
      barheight = grid::unit(2.5, "mm")
    )
  ) +
  theme(
    axis.ticks = element_blank(),
    axis.text.x = element_text(face = "bold", margin = margin(t = 4)),
    axis.text.y = element_text(margin = margin(r = 4)),
    panel.grid = element_blank(),
    legend.position = "bottom",
    plot.margin = margin(8, 8, 8, 8)
  )

# ============ 面板 d/e：原生 SSN 网络 ============
sting_genes <- get_sting_genes(root)
net_t1 <- build_net(
  file.path(root, "results/mechanistic_differentiation/08_sting_focus/ssn_emergence_edges_t1.tsv"),
  sting_genes
)
net_t2 <- build_net(
  file.path(root, "results/ssn/mouse_expanded_ref/08.group_rewiring/BA2(2月)/01.consensus_edges.csv"),
  sting_genes,
  min_n = 2L,
  sample_dir = file.path(root, "results/ssn/mouse_expanded_ref/02.ssn_output")
)
p_d <- plot_net(
  net_t1$edges,
  "d  SSN: T1 emergence (STING/IFN theme)",
  subtitle = "SSN emergence, 2.33x enrichment (p = 1.1e-5); edge width = |deltaPCC|",
  seed = 42L,
  show_legend = TRUE
)
p_e <- plot_net(
  net_t2$edges,
  "e  SSN: T2 rewiring (BCAS+Acr)",
  subtitle = "6-sham ref, supported by >= 2/3 mice; edge width = |deltaPCC|; T2 = 2 mo (independent cohort)",
  seed = 42L,
  show_legend = TRUE
)

# ============ 输出：独立面板 + 全图预览 ============
ggsave(file.path(fig_dir, "Figure_7A_combined_effects.pdf"), pa,
       width = 7.2, height = 4.6, device = cairo_pdf)
ggsave(file.path(fig_dir, "Figure_7A_combined_effects.png"), pa,
       width = 7.2, height = 4.6, dpi = 300, bg = "white", device = ragg::agg_png)
ggsave(file.path(fig_dir, "Figure_7B_dual_time.pdf"), pb,
       width = 7.2, height = 6.8, device = cairo_pdf)
ggsave(file.path(fig_dir, "Figure_7B_dual_time.png"), pb,
       width = 7.2, height = 6.8, dpi = 300, bg = "white", device = ragg::agg_png)
ggsave(file.path(fig_dir, "Figure_7B_dual_time_boxed_bubble.pdf"), pb_boxed,
       width = 7.2, height = 7.0, device = cairo_pdf)
ggsave(file.path(fig_dir, "Figure_7B_dual_time_boxed_bubble.png"), pb_boxed,
       width = 7.2, height = 7.0, dpi = 300, bg = "white", device = ragg::agg_png)
ggsave(file.path(fig_dir, "Figure_7C_STING_focus.pdf"), pc,
       width = 5.4, height = 5.8, device = cairo_pdf)
ggsave(file.path(fig_dir, "Figure_7C_STING_focus.png"), pc,
       width = 5.4, height = 5.8, dpi = 300, bg = "white", device = ragg::agg_png)
ggsave(file.path(fig_dir, "Figure_7C_STING_effect_heatmap.pdf"), pc_heatmap,
       width = 5.2, height = 5.8, device = cairo_pdf)
ggsave(file.path(fig_dir, "Figure_7C_STING_effect_heatmap.png"), pc_heatmap,
       width = 5.2, height = 5.8, dpi = 300, bg = "white", device = ragg::agg_png)
combined <- pa / pb / pc / p_d / p_e +
  plot_layout(heights = c(0.85, 1.25, 1.05, 1.25, 1.25))
combined_pdf <- file.path(fig_dir, "Figure_7_combined.pdf")
combined_png <- file.path(fig_dir, "Figure_7_combined.png")
ggsave(combined_pdf, combined, width = 12, height = 24, device = cairo_pdf)
ggsave(
  combined_png,
  combined,
  width = 12,
  height = 24,
  dpi = 300,
  bg = "white",
  device = ragg::agg_png
)

cat("主图 A-C、B/C 候选版与全矢量组合 PDF/高质量 PNG 已导出 ->", fig_dir, "\n")






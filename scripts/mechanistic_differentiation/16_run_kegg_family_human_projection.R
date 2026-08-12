#!/usr/bin/env Rscript
# KEGG legacy 三主题通路重投影：家族 AD 模型（5xFAD/AppNL-G-F/3xTg）+ 人类 SAD 队列
# 目的：补充图（BCAS+Acr vs 家族）与主图同源（KEGG legacy），人类队列用人类版 GMT。
# 输入:
#   results/mouse_benchmark/mouse_benchmark_de.tsv          (5xFAD 基因级 DE)
#   results/mouse_reference_comparison/reference_de.tsv     (AppNL-G-F / 3xTg 基因级 DE)
#   results/human_bulk/<GSE>/de_full.tsv                    (人类 SAD 核心队列 DE)
#   同 13 脚本的 KEGG legacy 33 条通路（小鼠/人类 GMT）
# 输出:
#   results/mechanistic_differentiation/08_sting_focus/kegg_family_human_projection.tsv
suppressPackageStartupMessages({
  library(data.table)
  library(fgsea)
})

args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args) >= 1) args[1] else "."
out_dir <- file.path(root, "results/mechanistic_differentiation/08_sting_focus")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

keep <- c(
  "KEGG_CYTOKINE_CYTOKINE_RECEPTOR_INTERACTION", "KEGG_CHEMOKINE_SIGNALING_PATHWAY",
  "KEGG_TOLL_LIKE_RECEPTOR_SIGNALING_PATHWAY", "KEGG_NOD_LIKE_RECEPTOR_SIGNALING_PATHWAY",
  "KEGG_RIG_I_LIKE_RECEPTOR_SIGNALING_PATHWAY", "KEGG_CYTOSOLIC_DNA_SENSING_PATHWAY",
  "KEGG_JAK_STAT_SIGNALING_PATHWAY", "KEGG_T_CELL_RECEPTOR_SIGNALING_PATHWAY",
  "KEGG_B_CELL_RECEPTOR_SIGNALING_PATHWAY", "KEGG_ANTIGEN_PROCESSING_AND_PRESENTATION",
  "KEGG_LEUKOCYTE_TRANSENDOTHELIAL_MIGRATION", "KEGG_COMPLEMENT_AND_COAGULATION_CASCADES",
  "KEGG_VEGF_SIGNALING_PATHWAY", "KEGG_FOCAL_ADHESION", "KEGG_ECM_RECEPTOR_INTERACTION",
  "KEGG_TIGHT_JUNCTION", "KEGG_ADHERENS_JUNCTION", "KEGG_VASCULAR_SMOOTH_MUSCLE_CONTRACTION",
  "KEGG_FATTY_ACID_METABOLISM", "KEGG_SPHINGOLIPID_METABOLISM",
  "KEGG_GLYCEROLIPID_METABOLISM", "KEGG_GLYCEROPHOSPHOLIPID_METABOLISM",
  "KEGG_PPAR_SIGNALING_PATHWAY", "KEGG_ADIPOCYTOKINE_SIGNALING_PATHWAY",
  "KEGG_INSULIN_SIGNALING_PATHWAY", "KEGG_OXIDATIVE_PHOSPHORYLATION",
  "KEGG_LYSOSOME", "KEGG_REGULATION_OF_AUTOPHAGY", "KEGG_PEROXISOME",
  "KEGG_GLUTATHIONE_METABOLISM")

run_fgsea <- function(stat_vec, sets, seed = 20260809L) {
  stat_vec <- stat_vec[is.finite(stat_vec) & !is.na(names(stat_vec))]
  stat_vec <- stat_vec[!duplicated(names(stat_vec))]
  set.seed(seed)
  fgseaMultilevel(pathways = sets, stats = sort(stat_vec, decreasing = TRUE),
                  minSize = 10L, maxSize = 500L, eps = 1e-10)
}

# ---- 1. 家族模型 ----
mb <- fread(file.path(root, "results/mouse_benchmark/mouse_benchmark_de.tsv"), sep = "\t")
ref_de <- fread(file.path(root, "results/mouse_reference_comparison/reference_de.tsv"), sep = "\t")
mouse_sets <- fgsea::gmtPathways(file.path(root, "data/reference/gene_sets/kegg_legacy_mouse_ensembl116.gmt"))
mouse_sets <- mouse_sets[names(mouse_sets) %in% keep]

family_def <- list(
  "5xFAD" = c("GSE168137_hippocampus_4m_Female", "GSE168137_hippocampus_4m_Male",
              "GSE168137_hippocampus_8m_Female", "GSE168137_hippocampus_8m_Male",
              "GSE168137_hippocampus_12m_Female", "GSE168137_hippocampus_12m_Male",
              "GSE168137_hippocampus_18m_Female", "GSE168137_hippocampus_18m_Male"),
  "AppNL-G-F" = c("GSE290305_NLGF_W3_all", "GSE290305_NLGF_W8_all", "GSE290305_NLGF_W24_all"),
  "3xTg-AD" = c("GSE167601_3xTg_8M", "GSE167601_3xTg_10M")
)

rows <- list()
for (fam in names(family_def)) {
  for (sid in family_def[[fam]]) {
    if (sid %in% unique(mb$comparison_id)) {
      d <- mb[comparison_id == sid & tested == TRUE]
      stat <- setNames(as.numeric(d$statistic), as.character(d$gene_id))
    } else if (sid %in% unique(ref_de$reference_id)) {
      d <- ref_de[reference_id == sid & tested == TRUE]
      stat <- setNames(as.numeric(d$statistic), as.character(d$gene_id))
    } else {
      cat("跳过（无 DE 数据）:", sid, "\n"); next
    }
    res <- run_fgsea(stat, mouse_sets)
    rows[[length(rows) + 1]] <- data.table(
      species = "mouse", family = fam, signature_id = sid,
      pathway = res$pathway, NES = res$NES, fdr = res$padj)
  }
}

# ---- 2. 人类 SAD 核心队列 ----
human_def <- c(
  "GSE173955__hippocampus", "GSE28146__CA1_gray_matter_incipient_AD",
  "GSE29378__CA1", "GSE29378__CA3",
  "GSE318560__hippocampus_AD", "GSE36980__hippocampus_AD")
human_sets <- fgsea::gmtPathways(file.path(root, "data/reference/gene_sets/kegg_legacy_human_2026.1.gmt"))
human_sets <- human_sets[names(human_sets) %in% keep]

for (dir_id in human_def) {
  fp <- file.path(root, "results/human_bulk", dir_id, "de_full.tsv")
  if (!file.exists(fp)) { cat("跳过（无文件）:", fp, "\n"); next }
  d <- fread(fp, sep = "\t")
  d <- d[tested == TRUE]
  stat <- setNames(as.numeric(d$statistic), as.character(d$gene_id))
  res <- run_fgsea(stat, human_sets)
  rows[[length(rows) + 1]] <- data.table(
    species = "human", family = "human_SAD", signature_id = dir_id,
    pathway = res$pathway, NES = res$NES, fdr = res$padj)
}

out <- rbindlist(rows)
# 汇总：family/人类 median NES 与同向比例（参考自己 T2 方向）
self_t2 <- fread(file.path(out_dir, "kegg_three_theme_fgsea_T1_all_T2.tsv"), sep = "\t")
t2_dir <- self_t2[, .(pathway, T2_NES)]
out <- merge(out, t2_dir, by = "pathway", all.x = TRUE)
out[, same_as_T2 := !is.na(NES) & !is.na(T2_NES) & sign(NES) == sign(T2_NES)]

fwrite(out, file.path(out_dir, "kegg_family_human_projection.tsv"), sep = "\t")

summ <- out[, .(median_NES = median(NES, na.rm = TRUE),
                n_same_as_T2 = sum(same_as_T2, na.rm = TRUE),
                n_eval = sum(!is.na(NES))), by = .(species, family, pathway)]
fwrite(summ, file.path(out_dir, "kegg_family_human_summary.tsv"), sep = "\t")

cat("家族/人类 KEGG 投影: ", nrow(out), " 行（", length(unique(out$signature_id)), " 个 signature）\n")
print(summ[pathway %in% c("KEGG_CYTOKINE_CYTOKINE_RECEPTOR_INTERACTION",
                          "KEGG_COMPLEMENT_AND_COAGULATION_CASCADES",
                          "KEGG_OXIDATIVE_PHOSPHORYLATION",
                          "KEGG_FATTY_ACID_METABOLISM",
                          "KEGG_VEGF_SIGNALING_PATHWAY",
                          "KEGG_LYSOSOME")][order(pathway, species, family)])
cat("\n输出 -> ", file.path(out_dir, "kegg_family_human_projection.tsv"), "\n")

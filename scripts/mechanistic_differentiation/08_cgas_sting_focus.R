#!/usr/bin/env Rscript
# cGAS-STING 焦点分析（合作老师指导项）
# 目标：在 BCAS+Acr 模型中检查 mtDNA-cGAS-STING 通路关键节点的 T1/T2 转录变化，
#       并对照炎症、血管损伤、脂质代谢三主因（合作者判断）。
# 输入:
#   results/mouse_first_batch_count/de_all_contrasts.tsv   (T1 四组 factorial，count 主线)
#   results/mouse_timecourse_t2_count/de_BA2_vs_Sham2.tsv   (T2 direct_6，count 主线)
#   results/mouse_first_batch_quant/gene_counts_length_scaled.tsv (表达定量，判断低表达过滤)
# 输出:
#   results/mechanistic_differentiation/08_sting_focus/cgas_sting_gene_level_T1_T2.tsv
# 说明:
#   - 基因分组按 Quan et al. 2025 (Mol Neurodegener) 综述的通路结构；
#   - 经典细胞因子（Ifnb1/Il6/Tnf/Il1b）在 bulk 海马低表达被过滤，标记 NOT_TESTED，
#     不能据此否定通路，需单细胞/蛋白层面补充。
suppressPackageStartupMessages({
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args) >= 1) args[1] else "."
out_dir <- file.path(root, "results/mechanistic_differentiation/08_sting_focus")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---- 通路基因清单（小鼠符号，Ensembl 116）----
modules <- list(
  sensor_adaptor = c("Cgas", "Sting1", "Tbk1", "Ikbke", "Irf3", "Irf7"),
  nfkb = c("Nfkb1", "Nfkb2", "Rela", "Relb", "Nfkbia", "Nfkbib", "Nfkbiz"),
  type1_ifn_isg = c("Ifnb1", "Ifna4", "Ifna2", "Cxcl10", "Isg15", "Oasl1", "Oasl2",
                    "Oas1a", "Oas2", "Mx1", "Mx2", "Ifit1", "Ifit2", "Ifit3",
                    "Stat1", "Stat2", "Jak1", "Tyk2"),
  cytokines = c("Il6", "Tnf", "Il1b", "Il18", "Ccl2", "Ccl5"),
  mtdna_release_mito = c("Tfam", "Bax", "Bak1", "Vdac1", "Vdac2", "Mfn1", "Mfn2",
                         "Dnm1l", "Opa1", "Pink1", "Prkn", "Casp1", "Gbp2", "Gbp5",
                         "Nlrp3", "Hmgb1"),
  negative_reg = c("Trex1", "Trim30a", "Socs1", "Socs3", "Usp18", "Nlrc3")
)
module_of <- setNames(rep(names(modules), lengths(modules)), unlist(modules))
genes <- names(module_of)

# ---- T1 DE（6 对比，count 主线四组未校正设计）----
t1 <- fread(file.path(root, "results/mouse_first_batch_count/de_all_contrasts.tsv"),
            sep = "\t")
t1 <- t1[symbol %in% genes]
t1_duplicates <- t1[, .N, by = .(symbol, contrast_id)][N > 1L]
if (nrow(t1_duplicates)) {
  stop("T1 STING/ISG 数据存在重复 symbol + contrast_id。", call. = FALSE)
}
t1_cast <- dcast(t1, symbol ~ contrast_id,
                 value.var = c("log_fc", "fdr", "p_value", "statistic"),
                 fun.aggregate = function(x) x[1])
setnames(t1_cast, old = c("log_fc_BCAS_Acr_vs_Sham", "fdr_BCAS_Acr_vs_Sham", "p_value_BCAS_Acr_vs_Sham",
                          "log_fc_Interaction", "fdr_Interaction", "p_value_Interaction",
                          "log_fc_BCAS_vs_Sham", "fdr_BCAS_vs_Sham",
                          "log_fc_Acr_vs_Sham", "fdr_Acr_vs_Sham"),
         new = c("T1_joint_logFC", "T1_joint_fdr", "T1_joint_p",
                 "T1_interaction_logFC", "T1_interaction_fdr", "T1_interaction_p",
                 "T1_BCAS_logFC", "T1_BCAS_fdr",
                 "T1_Acr_logFC", "T1_Acr_fdr"))

# ---- T2 DE（direct_6）----
t2 <- fread(file.path(root, "results/mouse_timecourse_t2_count/de_BA2_vs_Sham2.tsv"),
            sep = "\t")
t2 <- t2[symbol %in% genes, .(symbol, T2_logFC = log_fc, T2_fdr = fdr, T2_p = p_value)]
if (anyDuplicated(t2$symbol)) {
  stop("T2 STING/ISG 数据存在重复 symbol。", call. = FALSE)
}

# ---- 表达定量（判断过滤原因）----
q <- fread(file.path(root, "results/mouse_first_batch_quant/gene_counts_length_scaled.tsv"),
           sep = "\t")
sample_cols <- setdiff(names(q), c("gene_id", "symbol", "gene_type"))
q[, mean_count := rowMeans(.SD, na.rm = TRUE), .SDcols = sample_cols]
q <- q[, .(mean_count = mean(mean_count, na.rm = TRUE)), by = symbol]

# ---- 合并 ----
m <- data.table(symbol = genes)
m[, module := module_of[symbol]]
m <- merge(m, t1_cast, by = "symbol", all.x = TRUE)
m <- merge(m, t2, by = "symbol", all.x = TRUE)
m <- merge(m, q, by = "symbol", all.x = TRUE)

m[, tested_T1 := !is.na(T1_joint_logFC)]
m[, tested_T2 := !is.na(T2_logFC)]
m[!tested_T1 & !tested_T2, status := "NOT_TESTED_low_expr_or_absent"]
m[tested_T1 | tested_T2, status := "tested"]

# 方向标注使用 nominal P<0.05；FDR 保留为独立字段，不混用口径。
m[, T1_dir := fifelse(tested_T1 & T1_joint_p < 0.05,
                      fifelse(T1_joint_logFC > 0, "T1_up(nom)", "T1_down(nom)"),
                      fifelse(tested_T1, "T1_ns", "NOT_TESTED"))]
m[, T2_dir := fifelse(tested_T2 & T2_p < 0.05,
                      fifelse(T2_logFC > 0, "T2_up(nom)", "T2_down(nom)"),
                      fifelse(tested_T2, "T2_ns", "NOT_TESTED"))]

setorderv(m, c("module", "symbol"))
fwrite(m, file.path(out_dir, "cgas_sting_gene_level_T1_T2.tsv"), sep = "\t")

cat("cGAS-STING 基因清单: ", length(genes), " 基因, ", length(modules), " 模块\n")
cat("T1 可评估: ", sum(m$tested_T1), "；T2 可评估: ", sum(m$tested_T2), "\n")
cat("T1 joint nominal P<0.05 且上调: ", sum(m$T1_dir == "T1_up(nom)"), "\n")
cat("T2 nominal P<0.05 且上调: ", sum(m$T2_dir == "T2_up(nom)"), "\n")
cat("低表达被过滤（含经典细胞因子）: ", sum(m$status == "NOT_TESTED_low_expr_or_absent"), "\n")
print(m[, .N, by = module])


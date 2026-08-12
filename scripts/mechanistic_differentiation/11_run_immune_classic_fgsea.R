#!/usr/bin/env Rscript
# 免疫经典通路补充 fgsea（KEGG/REACTOME/GO 细颗粒，覆盖 STING/cGAS 相关与炎症经典通路）
# 目的：补上 106 内部清单未覆盖的免疫通路级证据（Cytosolic DNA-sensing / Toll / NOD / RIG-I / Cytokine 等）
# 输入:
#   results/mouse_first_batch_count/de_all_contrasts.tsv   (T1 6 对比 statistic)
#   results/mouse_timecourse_t2_count/de_BA2_vs_Sham2.tsv   (T2 statistic)
#   data/reference/gene_sets/{kegg_medicus,kegg_legacy,reactome,hallmark,go_bp}_mouse*.gmt
# 输出:
#   results/mechanistic_differentiation/08_sting_focus/immune_classic_pathway_fgsea_T1_T2.tsv
# 说明: 与 factorial 同口径（statistic=sign(logFC)*sqrt(F)，fgseaMultilevel minSize=10 maxSize=500 eps=1e-10 seed=20260809）
suppressPackageStartupMessages({
  library(data.table)
  library(fgsea)
})

args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args) >= 1) args[1] else "."
out_dir <- file.path(root, "results/mechanistic_differentiation/08_sting_focus")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---- 1. 免疫候选通路关键词（用于 GMT 条目筛选）----
kw <- "cytosolic|dna sensing|toll|nod|rig|chemokine|cytokine|jak|t cell|t_cell|b cell|b_cell|nk cell|natural killer|fc gamma|leukocyte|antigen|mhc|interferon|tnf|complement|interleukin|il-1|il-6|il-18|inflammasome|pyroptosis|nf-kappa|nfkb|innate|adaptive|lymphocyte|monocyte|macrophage|mast cell|eosinophil|neutrophil|platelet activation|defense response|immune"

gmt_files <- c(
  kegg_medicus = file.path(root, "data/reference/gene_sets/kegg_medicus_mouse_ensembl116.gmt"),
  kegg_legacy = file.path(root, "data/reference/gene_sets/kegg_legacy_mouse_ensembl116.gmt"),
  reactome = file.path(root, "data/reference/gene_sets/reactome_mouse_2026.1.gmt"),
  hallmark = file.path(root, "data/reference/gene_sets/hallmark_mouse_2026.1.gmt"),
  go_bp = file.path(root, "data/reference/gene_sets/go_bp_mouse_2026.1.gmt")
)

sets <- list()
for (nm in names(gmt_files)) {
  if (!file.exists(gmt_files[nm])) next
  gs <- fgsea::gmtPathways(gmt_files[nm])
  hit <- grepl(kw, names(gs), ignore.case = TRUE)
  for (p in names(gs)[hit]) sets[[paste0(nm, "__", p)]] <- gs[[p]]
}
cat("免疫候选通路: ", length(sets), " 条\n")

# ---- 2. T1 排名（6 对比）----
t1 <- fread(file.path(root, "results/mouse_first_batch_count/de_all_contrasts.tsv"), sep = "\t")
t1 <- t1[tested == TRUE]
contrasts_t1 <- c("BCAS_Acr_vs_Sham", "BCAS_vs_Sham", "Acr_vs_Sham", "Interaction")
rank_t1 <- lapply(contrasts_t1, function(cid) {
  r <- t1[contrast_id == cid, .(gene_id, statistic)]
  setkeyv(r, "statistic")
  setNames(r$statistic, r$gene_id)
})
names(rank_t1) <- contrasts_t1

# ---- 3. T2 排名 ----
t2 <- fread(file.path(root, "results/mouse_timecourse_t2_count/de_BA2_vs_Sham2.tsv"), sep = "\t")
t2 <- t2[tested == TRUE]
rank_t2 <- setNames(t2$statistic, t2$gene_id)

# ---- 4. fgsea（与 factorial 同参数）----
seed <- 20260809L
run_fgsea <- function(ranked, sets, seed) {
  set.seed(seed)
  fgseaMultilevel(pathways = sets, stats = ranked,
                  minSize = 10L, maxSize = 500L, eps = 1e-10)
}
res_t1 <- lapply(rank_t1, function(r) run_fgsea(r, sets, seed))
res_t2 <- run_fgsea(rank_t2, sets, seed)

# ---- 5. 合并输出 ----
m <- data.table(pathway = names(sets))
for (cid in contrasts_t1) {
  dt <- as.data.table(res_t1[[cid]][, .(pathway, NES, padj)])
  setnames(dt, c("pathway", paste0("T1_", cid, "_NES"), paste0("T1_", cid, "_fdr")))
  m <- merge(m, dt, by = "pathway", all.x = TRUE)
}
dt2 <- as.data.table(res_t2[, .(pathway, NES, padj)])
setnames(dt2, c("pathway", "T2_NES", "T2_fdr"))
m <- merge(m, dt2, by = "pathway", all.x = TRUE)
m[, collection := sub("__.*", "", pathway)]
m[, pathway_short := sub("^[^_]+__", "", pathway)]
setorderv(m, c("T1_BCAS_Acr_vs_Sham_fdr", "T2_fdr"))
fwrite(m, file.path(out_dir, "immune_classic_pathway_fgsea_T1_T2.tsv"), sep = "\t")

# ---- 6. 摘要：关键经典通路 ----
key <- c("CYTOSOLIC|TOLL|NOD|RIG|CHEMOKINE|CYTOKINE|JAK|T_CELL|B_CELL|NK|FC_GAMMA|LEUKOCYTE|ANTIGEN|MHC|INTERFERON|TNF|COMPLEMENT|NF_KAPPA|INFLAMMASOME|PYROPTOSIS|IL6|IL_6")
sub <- m[grepl(key, pathway_short, ignore.case = TRUE)]
cat("关键通路摘要（T1 joint / T2 / interaction）：\n")
print(sub[order(sub$T1_BCAS_Acr_vs_Sham_fdr), .(pathway_short,
  T1_NES = round(T1_BCAS_Acr_vs_Sham_NES, 2), T1_fdr = signif(T1_BCAS_Acr_vs_Sham_fdr, 2),
  T2_NES = round(T2_NES, 2), T2_fdr = signif(T2_fdr, 2),
  Int_NES = round(T1_Interaction_NES, 2), Int_fdr = signif(T1_Interaction_fdr, 2))][1:40])
cat("\n输出 -> ", file.path(out_dir, "immune_classic_pathway_fgsea_T1_T2.tsv"), "\n")

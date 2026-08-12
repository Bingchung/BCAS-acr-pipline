#!/usr/bin/env Rscript
# KEGG legacy 四类预设程序（炎症/血管/脂质/线粒体-溶酶体）fgsea
# T1 全部 6 对比（joint/BCAS/Acr/Interaction/acr_add_on/bcas_add_on）+ T2
# 输出: results/mechanistic_differentiation/08_sting_focus/kegg_three_theme_fgsea_T1_all_T2.tsv
suppressPackageStartupMessages({
  library(data.table)
  library(fgsea)
})

args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args) >= 1) args[1] else "."
out_dir <- file.path(root, "results/mechanistic_differentiation/08_sting_focus")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---- KEGG legacy 四类预设通路（按程序分组，供主图使用）----
theme_paths <- list(
  inflammation = c("KEGG_CYTOKINE_CYTOKINE_RECEPTOR_INTERACTION",
                   "KEGG_CHEMOKINE_SIGNALING_PATHWAY",
                   "KEGG_TOLL_LIKE_RECEPTOR_SIGNALING_PATHWAY",
                   "KEGG_NOD_LIKE_RECEPTOR_SIGNALING_PATHWAY",
                   "KEGG_RIG_I_LIKE_RECEPTOR_SIGNALING_PATHWAY",
                   "KEGG_CYTOSOLIC_DNA_SENSING_PATHWAY",
                   "KEGG_JAK_STAT_SIGNALING_PATHWAY",
                   "KEGG_T_CELL_RECEPTOR_SIGNALING_PATHWAY",
                   "KEGG_B_CELL_RECEPTOR_SIGNALING_PATHWAY",
                   "KEGG_ANTIGEN_PROCESSING_AND_PRESENTATION",
                   "KEGG_LEUKOCYTE_TRANSENDOTHELIAL_MIGRATION",
                   "KEGG_COMPLEMENT_AND_COAGULATION_CASCADES"),
  vascular = c("KEGG_VEGF_SIGNALING_PATHWAY",
               "KEGG_FOCAL_ADHESION",
               "KEGG_ECM_RECEPTOR_INTERACTION",
               "KEGG_TIGHT_JUNCTION",
               "KEGG_ADHERENS_JUNCTION",
               "KEGG_VASCULAR_SMOOTH_MUSCLE_CONTRACTION",
               "KEGG_LEUKOCYTE_TRANSENDOTHELIAL_MIGRATION",
               "KEGG_COMPLEMENT_AND_COAGULATION_CASCADES"),
  lipid = c("KEGG_FATTY_ACID_METABOLISM",
            "KEGG_SPHINGOLIPID_METABOLISM",
            "KEGG_GLYCEROLIPID_METABOLISM",
            "KEGG_GLYCEROPHOSPHOLIPID_METABOLISM",
            "KEGG_PPAR_SIGNALING_PATHWAY",
            "KEGG_ADIPOCYTOKINE_SIGNALING_PATHWAY",
            "KEGG_INSULIN_SIGNALING_PATHWAY"),
  mito_lys = c("KEGG_OXIDATIVE_PHOSPHORYLATION",
               "KEGG_LYSOSOME",
               "KEGG_REGULATION_OF_AUTOPHAGY",
               "KEGG_PEROXISOME",
               "KEGG_GLUTATHIONE_METABOLISM")
)
keep <- unique(unlist(theme_paths))
stopifnot(length(keep) == 30L)

gmt <- fgsea::gmtPathways(file.path(root, "data/reference/gene_sets/kegg_legacy_mouse_ensembl116.gmt"))
sets <- gmt[names(gmt) %in% keep]
stopifnot(length(sets) == length(keep))

# ---- T1 排名（6 对比）----
t1 <- fread(file.path(root, "results/mouse_first_batch_count/de_all_contrasts.tsv"), sep = "\t")
t1 <- t1[tested == TRUE]
contrasts_t1 <- c("BCAS_Acr_vs_Sham", "BCAS_vs_Sham", "Acr_vs_Sham", "Interaction",
                  "BCAS_Acr_vs_BCAS", "BCAS_Acr_vs_Acr")
rank_t1 <- lapply(contrasts_t1, function(cid) {
  r <- t1[contrast_id == cid, .(gene_id, statistic)]
  setkeyv(r, "statistic")
  setNames(r$statistic, r$gene_id)
})
names(rank_t1) <- contrasts_t1

# ---- T2 排名 ----
t2 <- fread(file.path(root, "results/mouse_timecourse_t2_count/de_BA2_vs_Sham2.tsv"), sep = "\t")
t2 <- t2[tested == TRUE]
rank_t2 <- setNames(t2$statistic, t2$gene_id)

# ---- fgsea ----
run_fgsea <- function(ranked, sets, seed) {
  set.seed(seed)
  fgseaMultilevel(pathways = sets, stats = ranked,
                  minSize = 10L, maxSize = 500L, eps = 1e-10)
}
seed <- 20260809L
res_t1 <- lapply(rank_t1, function(r) run_fgsea(r, sets, seed))
res_t2 <- run_fgsea(rank_t2, sets, seed)

m <- data.table(pathway = names(sets))
theme_of <- setNames(rep(names(theme_paths), lengths(theme_paths)), unlist(theme_paths))
m[, theme := theme_of[pathway]]
for (cid in contrasts_t1) {
  dt <- as.data.table(res_t1[[cid]][, .(pathway, NES, padj)])
  setnames(dt, c("pathway", paste0("T1_", cid, "_NES"), paste0("T1_", cid, "_fdr")))
  m <- merge(m, dt, by = "pathway", all.x = TRUE)
}
dt2 <- as.data.table(res_t2[, .(pathway, NES, padj)])
setnames(dt2, c("pathway", "T2_NES", "T2_fdr"))
m <- merge(m, dt2, by = "pathway", all.x = TRUE)
setorderv(m, c("theme", "pathway"))
fwrite(m, file.path(out_dir, "kegg_three_theme_fgsea_T1_all_T2.tsv"), sep = "\t")

cat("KEGG 预设通路: ", nrow(m), " 条（", length(theme_paths), " 类程序）\n")
print(m[, .(pathway, theme,
            T1_NES = round(T1_BCAS_Acr_vs_Sham_NES, 2), T1_fdr = signif(T1_BCAS_Acr_vs_Sham_fdr, 2),
            Acr_add_NES = round(T1_BCAS_Acr_vs_BCAS_NES, 2), Acr_add_fdr = signif(T1_BCAS_Acr_vs_BCAS_fdr, 2),
            BCAS_add_NES = round(T1_BCAS_Acr_vs_Acr_NES, 2), BCAS_add_fdr = signif(T1_BCAS_Acr_vs_Acr_fdr, 2),
            Int_fdr = signif(T1_Interaction_fdr, 2),
            T2_NES = round(T2_NES, 2), T2_fdr = signif(T2_fdr, 2))])
cat("\n输出 -> ", file.path(out_dir, "kegg_three_theme_fgsea_T1_all_T2.tsv"), "\n")


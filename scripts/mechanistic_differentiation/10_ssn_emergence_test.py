#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""SSN 层面的 interaction 涌现测试（T1 第一批，ref = 3 只 Sham 正常对照）

DE 层面：Interaction = mean(BA) - mean(BCAS) - mean(Acr)（2x2 交互项，Sham 基线≈0）。
SSN 层面：每条边的组效应 = 组内平均 deltaPCC（相对 Sham 基线，Sham 自身无网络、近似 0），
同样定义 Interaction = mean_deltaPCC(BA) - mean_deltaPCC(BCAS) - mean_deltaPCC(Acr)，
用样本标签置换检验（B 次）获得经验 p 值。

输出:
  results/mechanistic_differentiation/08_sting_focus/ssn_emergence_edges_t1.tsv
  results/mechanistic_differentiation/08_sting_focus/ssn_emergence_theme_enrichment_t1.tsv
说明:
  - 缺失边（样本中未达显著重连）deltaPCC 填 0（保守近似：未显著≈无变化）；
  - 置换采用整体样本标签置换（零假设：组间无差异）；
  - 四主题基因集与 focus_inflammation_vascular_lipid/theme_gene_sets.tsv 保持一致。
"""
import os
import sys
import numpy as np
import pandas as pd
from scipy.stats import hypergeom

ROOT = sys.argv[1] if len(sys.argv) > 1 else "."
SSN_DIR = os.path.join(ROOT, "results/ssn/mouse_first_batch/02.ssn_output")
OUT_DIR = os.path.join(ROOT, "results/mechanistic_differentiation/08_sting_focus")
os.makedirs(OUT_DIR, exist_ok=True)

GROUPS = {
    "BA": ["D3", "D11", "D21"],
    "BCAS": ["D36", "D37", "D38"],
    "Acr": ["C51", "C53", "C55"],
}
B_PERM = 999
CAND_INTERACTION = 0.15   # 候选边阈值（观测 |交互|），控制置换规模

# ---- 1. 读逐样本 SSN ----
frames = []
for g, samples in GROUPS.items():
    for s in samples:
        df = pd.read_csv(os.path.join(SSN_DIR, f"ssn_{s}.txt"), sep="\t")
        df["edge"] = df[["Gene1", "Gene2"]].apply(lambda r: "+".join(sorted([str(r["Gene1"]), str(r["Gene2"])])), axis=1)
        df = df[["edge", "deltaPCC"]].copy()
        df = df.drop_duplicates(subset="edge")
        df.columns = ["edge", s]
        frames.append(df)

mat = frames[0]
for df in frames[1:]:
    mat = mat.merge(df, on="edge", how="outer")
mat = mat.fillna(0.0)
samples = [s for _, ss in GROUPS.items() for s in ss]
X = mat[samples].to_numpy(dtype=np.float32)
edge_ids = mat["edge"].to_numpy()

print(f"唯一边数: {len(edge_ids)}; deltaPCC 分位数: ",
      np.round(np.percentile(X[np.abs(X) > 1e-9], [1, 25, 50, 75, 99]), 3))

# ---- 2. 组均值与交互项 ----
idx_BA = [samples.index(s) for s in GROUPS["BA"]]
idx_BCAS = [samples.index(s) for s in GROUPS["BCAS"]]
idx_ACR = [samples.index(s) for s in GROUPS["Acr"]]
mean_BA = X[:, idx_BA].mean(axis=1)
mean_BCAS = X[:, idx_BCAS].mean(axis=1)
mean_ACR = X[:, idx_ACR].mean(axis=1)
interaction = mean_BA - mean_BCAS - mean_ACR

# ---- 3. 候选边 + 置换检验 ----
cand = np.abs(interaction) >= CAND_INTERACTION
Xc = X[cand]
inter_c = interaction[cand]
print(f"候选边: {cand.sum()}（|交互|>={CAND_INTERACTION}）")

rng = np.random.default_rng(20260809)
n_perm = 0
perm_counts = np.zeros(Xc.shape[0], dtype=np.int32)
obs_abs = np.abs(inter_c)
while n_perm < B_PERM:
    perm = rng.permutation(9)
    ba, bcas, acr = perm[:3], perm[3:6], perm[6:9]
    stat = Xc[:, ba].mean(axis=1) - Xc[:, bcas].mean(axis=1) - Xc[:, acr].mean(axis=1)
    perm_counts += (np.abs(stat) >= obs_abs).astype(np.int32)
    n_perm += 1
emp_p = (perm_counts + 1) / (B_PERM + 1)

out = pd.DataFrame({
    "edge": edge_ids[cand],
    "mean_deltaPCC_BA": mean_BA[cand],
    "mean_deltaPCC_BCAS": mean_BCAS[cand],
    "mean_deltaPCC_Acr": mean_ACR[cand],
    "interaction": inter_c,
    "empirical_p": emp_p,
})
out = out[out["empirical_p"] < 0.05].sort_values("empirical_p")
out.to_csv(os.path.join(OUT_DIR, "ssn_emergence_edges_t1.tsv"), sep="\t", index=False)
print(f"涌现边（交互 p<0.05）: {len(out)}")

# ---- 4. 四主题富集（超几何）----
theme_file = os.path.join(ROOT, "results/ssn/focus_inflammation_vascular_lipid/theme_gene_sets.tsv")
theme_df = pd.read_csv(theme_file, sep="\t")
themes = theme_df.groupby("theme")["gene"].apply(set).to_dict()

bg_file = os.path.join(ROOT, "results/ssn/mouse_first_batch/01.ssn_input/background.txt")
bg = pd.read_csv(bg_file, sep="\t", header=None, names=["a", "b"])
bg["edge"] = bg[["a", "b"]].apply(
    lambda row: "+".join(sorted((str(row["a"]), str(row["b"])))),
    axis=1,
)
# 涌现边已规范为无向边，富集背景也必须使用同一统计单位。
bg_edges = bg["edge"].drop_duplicates().tolist()
print(f"背景网络边: {len(bg_edges)}")

def theme_edges(edge_list, genes):
    # 统一小写匹配（theme 集为小写，background/SSN 用官方大小写）
    return [e for e in edge_list if any(g.lower() in genes for g in e.split("+"))]

N = len(bg_edges)
rows = []
emergence_edges = out["edge"].tolist()
# 涌现边涉及的基因（供解读）
emergence_genes = [g for e in emergence_edges for g in e.split("+")]
from collections import Counter
print("\n涌现边涉及基因 top20：")
for g, c in Counter(emergence_genes).most_common(20):
    print(f"  {g}: {c}")
for theme, genes in themes.items():
    genes = {g.lower() for g in genes}
    K = len(theme_edges(bg_edges, genes))          # 背景中主题边数
    n = len(emergence_edges)                        # 涌现边数
    k = len(theme_edges(emergence_edges, genes))    # 涌现中主题边数
    pval = hypergeom.sf(k - 1, N, K, n)
    rows.append({"theme": theme, "emergence_edges": n, "theme_edges_in_emergence": k,
                 "background_theme_edges": K, "background_total": N,
                 "enrichment_fold": (k / n) / (K / N) if n and K else np.nan,
                 "hypergeom_p": pval})
enr = pd.DataFrame(rows).sort_values("hypergeom_p")
enr.to_csv(os.path.join(OUT_DIR, "ssn_emergence_theme_enrichment_t1.tsv"), sep="\t", index=False)
print("\n主题富集：")
print(enr.to_string(index=False))

# -*- coding: utf-8 -*-
"""SSN4PaCDM 样本特异网络（SSN）方法的本地化实现——核心模块。

忠实复刻 ZaakZoeng/SSN4PaCDM（https://github.com/ZaakZoeng/SSN4PaCDM）的流程与统计量：

1. 数据预处理：按基因符号去重（取均值）、丢弃全 NaN / 全 0 行；
2. STRING PPI 背景网络：combined_score >= 700，且仅保留表达矩阵中出现的基因；
3. 逐样本 SSN：参考样本计算 r1，加入该样本后计算 r2，
   deltaPCC = r2 - r1，Z = deltaPCC / ((1 - PCC^2) / (n - 1))，
   p = 1 - Phi(|Z|)，保留 p < 阈值 的边（与 NAR 2016 公式一致）；
4. 合并各样本边表（inner join，与仓库行为一致）；
5. 两组间 Levene 方差检验 + Student/Welch t 检验，
   保留 bool_variance != 0 且 bool_significant != 0 的边；
6. 边内基因排序去重、按 p 值排序；p < 0.0001 网络按度取 top10 hub；
7. 度轨迹统计（IQR/中位数）与箱线图；hub 邻接基因列表做 KEGG 富集。

与仓库实现的差异（均在本模块与阶段文档中说明）：
- 逐样本 SSN 支持多进程并行，统计量完全不变（仓库为单进程）；
- 输入输出路径、分组、比较对、阈值、物种由调用方配置（仓库为硬编码）；
- KEGG 富集使用 gseapy（Enrichr KEGG 基因集）代替
  clusterProfiler + 本地 KEGG.db（KEGG.db 已从 Bioconductor 归档，不可复现安装）。
"""

from __future__ import annotations

import csv
import os
from collections import Counter
from dataclasses import dataclass
from typing import Sequence

import numpy as np
import pandas as pd
import scipy.stats as stat

# 与仓库一致的常量
PCC_CLAMP = 0.99999999          # 避免 PCC 恰好为 ±1 导致除零
DEFAULT_EDGE_PVALUE = 0.01      # 逐样本 SSN 边保留阈值
DEFAULT_TTEST_PVALUE = 0.05     # 组间 t 检验显著阈值
DEFAULT_HUB_PVALUE = 0.0001     # 候选功能网络边阈值
STRING_SCORE_THRESHOLD = 700    # STRING combined_score 背景网络阈值


# ---------------------------------------------------------------- 数据预处理

def samples_data_preprocessing(df_file: pd.DataFrame) -> pd.DataFrame:
    """与仓库 cell 4 完全一致：按索引（基因符号）去重取均值，丢全 NaN/全 0 行。"""
    df_file = df_file.groupby(df_file.index).mean()      # 重复基因取均值
    df_file = df_file.dropna(axis=0, how="all")          # 丢弃所有值均为 NaN 的行
    df_file = df_file.loc[(df_file != 0).any(axis=1)]         # 丢弃所有值均为 0 的行
    return df_file


def read_expression_matrix(path: str, symbol_col: str = "symbol",
                           sample_cols: Sequence[str] | None = None) -> pd.DataFrame:
    """读取本地 count/TPM 矩阵，返回以基因符号为索引、样本为列的 DataFrame。

    path 第一列为 gene_id，symbol 列提供基因符号；多余注释列（如 gene_type）被丢弃。
    """
    df = pd.read_csv(path, sep="\t", dtype={symbol_col: str})
    if sample_cols is None:
        sample_cols = [c for c in df.columns if c not in ("gene_id", symbol_col, "gene_type")]
    missing = [c for c in sample_cols if c not in df.columns]
    if missing:
        raise ValueError(f"样本列缺失: {missing}")
    df = df.set_index(symbol_col)[list(sample_cols)]
    return samples_data_preprocessing(df)


def count_undirected_edge_support(edge_tables: Sequence[pd.DataFrame]) -> Counter[str]:
    """统计无向边被多少个样本支持，同一样本内的正反向记录只计一次。

    STRING 背景文件可能同时包含 A-B 与 B-A。逐样本 SSN 会继承这两个方向，
    因此必须先在样本内规范化并去重，再汇总跨样本支持数。
    """
    required = {"Gene1", "Gene2"}
    support: Counter[str] = Counter()
    for table in edge_tables:
        missing = required.difference(table.columns)
        if missing:
            raise ValueError(f"SSN 边表缺少字段: {sorted(missing)}")
        sample_edges = {
            "+".join(sorted((str(row.Gene1), str(row.Gene2))))
            for row in table.loc[:, ["Gene1", "Gene2"]].itertuples(index=False)
        }
        support.update(sample_edges)
    return support


def map_to_string(df_expr: pd.DataFrame, string_info_path: str):
    """与仓库 cell 9 一致：把表达矩阵基因映射到 STRING 蛋白 ID。

    返回 (id2name, expr_mapped)：
    - id2name：DataFrame，列为 [#string_protein_id, preferred_name]，
      仅含表达矩阵中出现的基因；
    - expr_mapped：仅保留能映射到 STRING 的基因后的表达矩阵。
    """
    df_info = pd.read_csv(string_info_path, sep="\t", low_memory=False)
    df_info = df_info.iloc[:, :2]                        # #string_protein_id, preferred_name
    key = df_expr.index.name or "GeneSymbol"             # 兼容不同输入矩阵的索引名
    df_file = df_expr.reset_index().rename(columns={key: "GeneSymbol"}).merge(
        df_info, how="inner", left_on="GeneSymbol", right_on="preferred_name"
    )
    id2name = df_file.iloc[:, -2:]                       # 基因 ID 映射两列
    expr_mapped = df_file.drop(id2name.columns, axis=1).set_index("GeneSymbol")
    return id2name.reset_index(drop=True), expr_mapped


def build_background_network(id2name: pd.DataFrame, string_links_path: str,
                             score_threshold: int = STRING_SCORE_THRESHOLD) -> pd.DataFrame:
    """与仓库 cell 16 一致：由 STRING links 构建背景网络并过滤 combined_score。"""
    df_link = pd.read_csv(string_links_path, sep=" ")
    df_link = df_link.merge(id2name, left_on="protein1", right_on="#string_protein_id")
    df_link = df_link.merge(id2name, left_on="protein2", right_on="#string_protein_id")
    df_link = df_link[["preferred_name_x", "preferred_name_y", "combined_score"]]
    df_link = df_link[df_link["combined_score"] >= score_threshold]
    return df_link


# ---------------------------------------------------------------- SSN 打分

def ssn_score(delta: float, pcc: float, nn: int) -> float:
    """与仓库 cell 20 / NAR 2016 一致的 SSN Z 分数：
    Z = deltaPCC / ((1 - PCC^2) / (n - 1))。
    """
    pcc = min(max(pcc, -PCC_CLAMP), PCC_CLAMP)           # 避免 PCC 恰好为 ±1
    z = delta / ((1 - pcc**2) / (nn - 1))
    return z


def _edge_pvalue(gene1_vals, gene2_vals, sample_val1, sample_val2, nn):
    """计算单条边加入样本后的 deltaPCC 与 SSN p 值（1 - Phi(|Z|)，单尾）。"""
    r1 = stat.pearsonr(gene1_vals, gene2_vals)[0]
    r2 = stat.pearsonr(gene1_vals + [sample_val1], gene2_vals + [sample_val2])[0]
    delta_pcc = r2 - r1
    z = ssn_score(delta_pcc, r1, nn)
    p_value = 1 - stat.norm.cdf(abs(z))
    return delta_pcc, p_value


def _load_expr_dict(path: str):
    """读取 ref/per 表达文件，返回 (基因->数值列表, 样本名列)。"""
    df = pd.read_csv(path, sep="\t", index_col=0)
    samples = list(df.columns)
    return {gene: list(map(float, row)) for gene, row in df.iterrows()}, samples


def construct_single_network(f_ref: str, f_per: str, f_bg: str, dir_fold: str,
                             sample_names: Sequence[str],
                             param_pvalue: float = DEFAULT_EDGE_PVALUE,
                             jobs: int = 1) -> None:
    """与仓库 cell 22/23 等价：对每个实验样本构建 SSN 边文件。

    每样本输出 ssn_<sample>.txt，表头 Gene1\\tGene2\\tdeltaPCC\\tp-value。
    仅统计量不变地引入多进程并行（jobs>1 时按样本并行）。
    """
    os.makedirs(dir_fold, exist_ok=True)
    tasks = [(sample, f_ref, f_per, f_bg, dir_fold, param_pvalue) for sample in sample_names]
    if jobs > 1 and len(tasks) > 1:
        from multiprocessing import Pool
        with Pool(processes=jobs) as pool:
            pool.map(_construct_one_sample, tasks)
    else:
        for task in tasks:
            _construct_one_sample(task)


def _construct_one_sample(task) -> None:
    """单个样本的 SSN 构建（可被多进程池调用）。"""
    sample, f_ref, f_per, f_bg, dir_fold, param_pvalue = task
    ref_data, _ = _load_expr_dict(f_ref)
    per_data, per_samples = _load_expr_dict(f_per)
    nn = len(next(iter(ref_data.values())))              # 参考样本数 n
    sample_idx = per_samples.index(sample)               # 该样本在 per 文件中的列位置
    output_path = os.path.join(dir_fold, f"ssn_{sample}.txt")
    with open(output_path, "w") as fw:
        fw.write("Gene1\tGene2\tdeltaPCC\tp-value\n")
        with open(f_bg) as f:
            for line in f:
                parts = line.split()
                if len(parts) < 2:
                    continue
                gene1, gene2 = parts[0], parts[1]
                if gene1 not in ref_data or gene2 not in ref_data:
                    continue
                ref1, ref2 = ref_data[gene1], ref_data[gene2]
                delta_pcc, p_value = _edge_pvalue(
                    ref1, ref2, per_data[gene1][sample_idx], per_data[gene2][sample_idx], nn
                )
                if p_value < param_pvalue:
                    fw.write(f"{gene1}\t{gene2}\t{delta_pcc}\t{p_value}\n")


# ---------------------------------------------------------------- 向量化引擎（统计量等价）

def _rowcorr(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """逐行 Pearson 相关（与 scipy.pearsonr 同公式；常数列返回 nan）。"""
    ac = a - a.mean(axis=1, keepdims=True)
    bc = b - b.mean(axis=1, keepdims=True)
    num = (ac * bc).sum(axis=1)
    den = np.sqrt((ac ** 2).sum(axis=1) * (bc ** 2).sum(axis=1))
    return np.divide(num, den, out=np.full(num.shape, np.nan), where=den != 0)


def construct_single_network_vec(f_ref: str, f_per: str, f_bg: str, dir_fold: str,
                                 sample_names: Sequence[str],
                                 param_pvalue: float = DEFAULT_EDGE_PVALUE,
                                 jobs: int = 1) -> None:
    """向量化逐样本建网：与 construct_single_network 统计量完全一致（NAR 2016 公式）。

    差异仅为性能：把逐边两次 scipy.pearsonr 改为分块 numpy 行相关；
    p 值公式、PCC 钳位、边保留阈值（p<param_pvalue）均不变。
    等价性校验：PaCDM 原数据逐样本边数与 top10 hub 10/10 一致（见 run_intra_controls 文档）。
    """
    os.makedirs(dir_fold, exist_ok=True)
    tasks = [(sample, f_ref, f_per, f_bg, dir_fold, param_pvalue) for sample in sample_names]
    if jobs > 1 and len(tasks) > 1:
        from multiprocessing import Pool
        with Pool(processes=jobs) as pool:
            pool.map(_construct_one_sample_vec, tasks)
    else:
        for task in tasks:
            _construct_one_sample_vec(task)


def _construct_one_sample_vec(task) -> None:
    """单个样本的向量化 SSN 构建。"""
    sample, f_ref, f_per, f_bg, dir_fold, param_pvalue = task
    ref = pd.read_csv(f_ref, sep="\t", index_col=0)
    per = pd.read_csv(f_per, sep="\t", index_col=0)
    nn = ref.shape[1]
    sample_idx = list(per.columns).index(sample)
    genes = set(ref.index) & set(per.index)
    gidx = {g: i for i, g in enumerate(ref.index)}
    bg = pd.read_csv(f_bg, sep="\t", header=None, usecols=[0, 1])
    bg = bg[bg[0].isin(genes) & bg[1].isin(genes)]
    rvals = ref.values
    pvals = per.values
    output_path = os.path.join(dir_fold, f"ssn_{sample}.txt")
    chunk = 50000
    with open(output_path, "w") as fw:
        fw.write("Gene1\tGene2\tdeltaPCC\tp-value\n")
        for start in range(0, len(bg), chunk):
            sub = bg.iloc[start:start + chunk]
            ia = [gidx[g] for g in sub[0]]
            ib = [gidx[g] for g in sub[1]]
            r1 = _rowcorr(rvals[ia], rvals[ib])
            xa = pvals[ia, sample_idx]
            xb = pvals[ib, sample_idx]
            r2 = _rowcorr(np.column_stack([rvals[ia], xa]),
                          np.column_stack([rvals[ib], xb]))
            delta = r2 - r1
            pcc = np.clip(r1, -PCC_CLAMP, PCC_CLAMP)
            z = delta / ((1 - pcc ** 2) / (nn - 1))
            p = 1 - stat.norm.cdf(np.abs(z))
            keep = np.flatnonzero(p < param_pvalue)
            for idx in keep:
                fw.write(f"{sub.iloc[idx, 0]}\t{sub.iloc[idx, 1]}\t"
                         f"{delta[idx]}\t{p[idx]}\n")


# ---------------------------------------------------------------- 合并与组间检验

def get_read_file(file_dir: str, file_path: str) -> pd.DataFrame:
    """与仓库 cell 25 一致：读取单样本 SSN 文件，转为 edge->deltaPCC 长表。"""
    file_name = file_path.split(".")[0]
    df = pd.read_csv(os.path.join(file_dir, file_path), sep="\t")
    df["edge"] = df["Gene1"] + "+" + df["Gene2"]
    df = df[["edge", "deltaPCC"]].rename(columns={"deltaPCC": file_name})
    return df


def merge_res_file(files_dir: str, sample_names: Sequence[str]) -> pd.DataFrame:
    """与仓库 cell 25 一致：按 edge 内连接合并多样本 SSN 结果。

    注意：pd.merge(..., how='inner') 意味着某条边只要在任一比较样本中未通过
    逐样本 p<0.01 过滤，就会整体缺失——这是仓库的原始行为，予以保留。
    """
    files_list = [f"ssn_{s}.txt" for s in sample_names]
    df = get_read_file(files_dir, files_list[0])
    for filepath in files_list[1:]:
        df_temp = get_read_file(files_dir, filepath)
        df = pd.merge(df, df_temp, on="edge")
    return df.set_index("edge")


def t_test(a, b):
    """与仓库 cell 29 一致：Levene 方差检验 + Student/Welch t 检验。

    返回 (lev_p, int(equal_var), t_p, int(t_p<0.05))。
    """
    lev_p = stat.levene(a, b)[1]     # Levene 检验 p 值
    equal_var = lev_p > 0.05         # 方差齐性判定
    res = stat.ttest_ind(a, b, equal_var=equal_var)
    return lev_p, int(equal_var), res[1], int(res[1] < 0.05)


def get_t_test_result(df_type1: pd.DataFrame, df_type2: pd.DataFrame, result_path: str) -> None:
    """与仓库 cell 29 一致：逐边做两组间 t 检验并写 CSV。"""
    df_former_tr = df_type1.T
    df_latter_tr = df_type2.T
    with open(result_path, "w", encoding="utf-8", newline="") as f:
        csv_writer = csv.writer(f)
        csv_writer.writerow(["edge", "variance", "bool_variance", "p_value", "bool_significant"])
        for i in df_former_tr.columns:
            res = t_test(df_former_tr[i].tolist(), df_latter_tr[i].tolist())
            csv_writer.writerow([i, *res])


def ttest_res_processing(csv_path: str) -> pd.DataFrame:
    """与仓库 cell 33 一致：保留方差齐且显著（bool_variance!=0 & bool_significant!=0）的边。"""
    df = pd.read_csv(csv_path)
    df = df[(df["bool_variance"] != 0) & (df["bool_significant"] != 0)]
    df = df[["edge", "p_value"]]
    return df


def process_edges(res_edges: pd.DataFrame) -> pd.DataFrame:
    """与仓库 cell 39 一致：边内基因排序去重、按 p 值升序、拆 Gene1/Gene2。"""
    res_edges = res_edges.copy()
    res_edges["edge"] = res_edges["edge"].apply(lambda x: "+".join(sorted(x.split("+"))))
    res_edges = res_edges.drop_duplicates()
    res_edges = res_edges.sort_values(by="p_value", ascending=True)
    res_edges["Gene1"] = res_edges["edge"].apply(lambda x: x.split("+")[0])
    res_edges["Gene2"] = res_edges["edge"].apply(lambda x: x.split("+")[1])
    return res_edges


# ---------------------------------------------------------------- Hub 与度统计

def top10_hub_genes(filtered_edges: pd.DataFrame) -> list[str]:
    """与仓库 cell 44 一致：按网络度取 top10 hub 基因。"""
    degree_dict: dict[str, int] = {}
    for _, row in filtered_edges.iterrows():
        for gene in [row["Gene1"], row["Gene2"]]:
            degree_dict[gene] = degree_dict.get(gene, 0) + 1
    sorted_degrees = sorted(degree_dict.items(), key=lambda x: x[1], reverse=True)
    return [gene for gene, _ in sorted_degrees[:10]]


def degree_statistics(res_edges: pd.DataFrame, hub_genes: Sequence[str],
                      n_top: int = 10) -> pd.DataFrame:
    """与仓库 cell 47 语义一致：逐边计算 top10 基因度轨迹。

    与仓库差异（性能优化，输出语义不变）：
    - 仓库对每条边用 head(i)+iterrows 重算全网络度（O(n^2)，只适合 ~1000 条边），
      这里改为增量维护度并仅记录候选 hub 基因的轨迹（O(n log n)），
      可支撑数万条边的网络；
    - 仓库只在最终选取 10 个候选 hub 列，这里直接只输出这些列。

    返回 DataFrame：行=档位(10..len(edges))，列=候选基因，
    值为该档位下基因的度（不在 top10 记 0，与仓库一致）。
    """
    all_genes = sorted(set(res_edges["Gene1"]).union(res_edges["Gene2"]))
    gene_idx = {g: i for i, g in enumerate(all_genes)}
    deg = np.zeros(len(all_genes), dtype=np.int64)
    traj: dict[str, list[int]] = {g: [] for g in hub_genes}
    hub_locs = [(g, gene_idx[g]) for g in hub_genes if g in gene_idx]

    # 先累计前 n_top-1 条边，使轨迹从第 n_top 条边开始（与仓库 range(10, ...) 对齐）
    for _, row in res_edges.head(n_top - 1).iterrows():
        deg[gene_idx[row["Gene1"]]] += 1
        deg[gene_idx[row["Gene2"]]] += 1

    for _, row in res_edges.iloc[n_top - 1:].iterrows():
        deg[gene_idx[row["Gene1"]]] += 1
        deg[gene_idx[row["Gene2"]]] += 1
        top_locs = set(np.argpartition(-deg, n_top)[:n_top].tolist())
        for gene, loc in hub_locs:
            traj[gene].append(int(deg[loc]) if loc in top_locs else 0)
    return pd.DataFrame(traj)


def iqr_median_table(degree_df: pd.DataFrame) -> pd.DataFrame:
    """与仓库 cell 50 一致：按 IQR 升序输出基因的 IQR 与中位数。"""
    iqr_values = degree_df.quantile(0.75) - degree_df.quantile(0.25)
    median_values = degree_df.median()
    table = pd.DataFrame({"Gene": iqr_values.index, "IQR": iqr_values.values,
                          "Median": median_values.values})
    return table.sort_values(by="IQR", ascending=True)


def load_symbol_to_entrez(map_path: str, taxid: int = 10090) -> dict[str, str]:
    """从 MGI 同源表（HOM_MouseHumanSequence.rpt）加载 物种符号 -> EntrezGene ID 映射。

    Enrichr 的 KEGG_2021_Mouse/Human 基因集以 Entrez ID 组织，提交前需转换；
    该表同时记录了 human/mouse 同源关系，可复用于后续跨物种步骤。
    """
    df = pd.read_csv(map_path, sep="\t", low_memory=False,
                     usecols=["NCBI Taxon ID", "Symbol", "EntrezGene ID"])
    df = df[df["NCBI Taxon ID"] == taxid].dropna(subset=["EntrezGene ID"])
    return dict(zip(df["Symbol"], df["EntrezGene ID"].astype(str)))


# ---------------------------------------------------------------- KEGG 富集（gseapy）

def kegg_gene_list(target_genes: Sequence[str], filtered_edges: pd.DataFrame) -> list[str]:
    """与仓库 cell 59 一致：hub 基因 + 其在候选网络中直接相连的基因。"""
    connected_1 = filtered_edges[filtered_edges["Gene1"].isin(target_genes)]["Gene2"]
    connected_2 = filtered_edges[filtered_edges["Gene2"].isin(target_genes)]["Gene1"]
    connected = pd.concat([connected_1, connected_2]).drop_duplicates().tolist()
    return sorted(set(target_genes).union(connected))


def kegg_enrichment_gseapy(gene_list: Sequence[str], library: str = "KEGG_2021_Mouse",
                           out_dir: str | None = None):
    """使用 gseapy（Enrichr）做 KEGG 富集。

    差异说明：仓库用 R clusterProfiler + 本地 KEGG.db（hsa/mmu，已归档不可复现安装），
    这里改用 Enrichr 的 KEGG_2021_Mouse / KEGG_2021_Human 基因集，结果字段与
    clusterProfiler 的 enrichKEGG 兼容（Term/Overlap/P-value/Adjusted P-value/Genes）。
    """
    import gseapy as gp
    enr = gp.enrichr(gene_list=gene_list, gene_sets=library,
                     organism="mouse" if "Mouse" in library else "human",
                     outdir=None)
    df = enr.results
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
        df.to_csv(os.path.join(out_dir, "kegg_enrichment.csv"), index=False)
        plot_enrichment(df, out_dir, library)
    return df


def plot_enrichment(df: pd.DataFrame, out_dir: str, library: str) -> None:
    """KEGG 富集结果点图（-log10(P) 横轴），与仓库 dotplot 表达意图一致。"""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    top = df.head(20).copy()
    top["neglog10p"] = -np.log10(top["Adjusted P-value"].replace(0, np.nan))
    top = top.dropna(subset=["neglog10p"]).sort_values("neglog10p")
    fig, ax = plt.subplots(figsize=(8, max(4, 0.4 * len(top))))
    ax.scatter(top["neglog10p"], range(len(top)), s=top["Overlap"].str.split("/").str[0].astype(float) * 20,
               c=top["Adjusted P-value"], cmap="Reds_r")
    ax.set_yticks(range(len(top)))
    ax.set_yticklabels(top["Term"], fontsize=8)
    ax.set_xlabel("-log10(Adjusted P)")
    ax.set_title(f"KEGG enrichment ({library})")
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "kegg_dotplot.pdf"), dpi=300)
    plt.close(fig)


# ---------------------------------------------------------------- 运行配置

@dataclass
class RunConfig:
    """一次 SSN 分析的完整配置（对应一个物种/数据集）。"""
    name: str                          # 运行名，如 mouse_first_batch
    expression_path: str               # count/TPM 矩阵路径
    string_info_path: str              # STRING protein.info 路径
    string_links_path: str             # STRING protein.links 路径
    ref_samples: Sequence[str]         # 参考（对照）样本
    per_samples: Sequence[str]         # 实验样本（逐样本建网）
    comparisons: Sequence[tuple[str, Sequence[str], Sequence[str]]]  # (名称, 组A样本, 组B样本)
    out_root: str                      # 输出根目录
    symbol_col: str = "symbol"
    score_threshold: int = STRING_SCORE_THRESHOLD
    edge_pvalue: float = DEFAULT_EDGE_PVALUE
    ttest_pvalue: float = DEFAULT_TTEST_PVALUE
    hub_pvalue: float = DEFAULT_HUB_PVALUE
    jobs: int = 1
    kegg_library: str | None = None    # 如 KEGG_2021_Mouse；None 则跳过 KEGG
    entrez_map_path: str | None = None # 符号->Entrez 映射（MGI HOM 表）；供 KEGG 使用

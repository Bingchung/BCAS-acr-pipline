# BCAS + acrolein 小鼠模型 RNA-seq 分析代码

[English](README_en.md)

本仓库仅发布我们负责的 RNA-seq 生物信息学分析代码。行为学、病理学、免疫染色、Western blot、16S 及其他团队制作的图不在本仓库范围内；论文图件和真实分析数据目前也不随代码发布。

## 数据状态

本项目 RNA-seq 数据将在 NCBI GEO 发布，当前预留编号：`GSEXXXXXX`。

`data/manifests/` 只包含字段模板，不包含真实 FASTQ 路径、文件校验和或表达矩阵。GEO 公开后，将 accession 和下载后的文件填入模板即可运行。

## 代码范围

```text
R/                              输入校验、Salmon 导入、edgeR 与 fgsea 函数
config/                         T1、T2 与机制分析配置
scripts/
  quantify_mouse_*.sh           fastp + Salmon 定量
  import_mouse_*_salmon.R       tximport 基因层聚合
  run_mouse_*_count*.R          edgeR 差异分析
  mechanistic_differentiation/  KEGG、cGAS-STING、跨队列投影和 Figure 7 绘图
  ssn/ssn_pipeline.py           样本特异网络核心实现
data/manifests/                 空白样本信息模板
docs/                           方法、输入输出与执行顺序
environment/                    mamba 环境
tests/                          代码仓库静态校验
```

## 分析概览

- T1：Sham、BCAS、Acr、BCAS+Acr 四组析因设计。
- T2：独立动物队列的 BCAS+Acr 与同期 Sham 比较，每组 `n = 3`。
- 定量：Salmon 1.10.3、GENCODE M39 / GRCm39、Ensembl 116、tximport。
- 差异分析：edgeR `filterByExpr(min.count = 5)`、TMM、robust dispersion、quasi-likelihood F-test。
- 通路：`fgseaMultilevel`；主图限定 30 条预设 KEGG legacy 通路。
- 网络：STRING v11.5、combined score >= 700 的样本特异网络与置换检验。

T1 与 T2 是独立队列，不能当作同一动物的纵向重复测量。

## 使用

当前版本用于代码审阅和方法归档。GEO 数据公开后，按 [执行顺序](docs/run_order.md) 准备输入。全部流程均为 CPU 任务，不需要 GPU。

```bash
mamba env create -f environment/environment.yml
python3 tests/validate_repository.py .
python3 tests/validate_repository.py . --release
```

严格门禁会在 `GSEXXXXXX` 或 GitHub 地址占位符尚未替换时失败。

## 许可

代码采用 MIT License。数据使用应遵循 GEO、论文及外部 AD 数据集的原始许可要求。

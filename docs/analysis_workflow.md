# RNA-seq 分析流程与复现边界

## 论文映射

0811 稿件第 2.13 节记录服务商流程：海马 TRIzol 提取、poly(A)+ 建库、Illumina NovaSeq 6000 Plus 测序及 Omicsmart 初始分析。论文 Figure 7 所用的可复现重分析进一步采用以下冻结流程：

1. Salmon 1.10.3 以 decoy-aware 模式对 GENCODE M39 / GRCm39、Ensembl 116 注释定量。
2. tximport 导入 gene-level length-scaled counts。
3. edgeR `filterByExpr(min.count = 5)`、TMM 标准化、robust dispersion 和 quasi-likelihood F-test。
4. 用 `sign(logFC) * sqrt(F)` 排序并运行 `fgseaMultilevel`。
5. 把家族性 AD 小鼠模型与人类散发性 AD 队列重新投影到相同 KEGG legacy 通路集。
6. 使用 STRING v11.5、combined score >= 700 构建样本特异网络（SSN）。

两套描述分别对应“服务商初始处理”和“Figure 7 可复现重分析”，不应混写成单一软件流程。正式投稿前建议在正文方法中明确此关系。

## 设计矩阵

T1 包含 Sham、BCAS、Acr、BCAS+Acr 四组。核心对比为：

- `BCAS+Acr - Sham`
- `BCAS - Sham`
- `Acr - Sham`
- `BCAS+Acr - BCAS - Acr + Sham`
- `BCAS+Acr - BCAS`
- `BCAS+Acr - Acr`

全部 T1 文库同期建库。服务商确认 run header 差异来自合同外补测和 header 标注错误，未作为模型协变量。T2 是独立动物队列，只做 `BCAS+Acr - timepoint-matched Sham`。

## 仓库可复现层级

当前公开包从冻结的 Figure source data 开始，可重绘图和审计论文报告值。FASTQ、完整 count 矩阵、所有外部队列 DE 表及逐动物 SSN 中间件应通过 GEO/稳定数据归档提供，不适合直接提交 Git。GEO 公布后，应一并冻结样本表、文件 SHA-256、参考转录组校验和与上游脚本版本。

## 关键限制

- T1/T2 是独立队列，不支持正式纵向推断。
- 主图 FDR 范围为 30 条预设 KEGG legacy 通路。
- T2 每组 `n = 3`，单基因 nominal P 仅作描述。
- Figure 7C 的 15 基因子集没有预设统计选择规则。
- STING 活化主要受定位与翻译后事件调节；转录结果不能证明通路已被功能性激活。


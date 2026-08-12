# 执行顺序

当前版本不包含真实数据，以下命令需在 GEO `GSEXXXXXX` 公开并按 `data/manifests/` 准备输入后运行。

## 1. T1 定量与差异分析

```bash
THREADS=8 bash scripts/quantify_mouse_first_batch.sh
mamba run -n bcas-acr-rnaseq Rscript scripts/run_mouse_first_batch_count.R .
```

## 2. T2 定量与差异分析

```bash
THREADS=8 bash scripts/quantify_mouse_timecourse_t2.sh
mamba run -n bcas-acr-rnaseq Rscript scripts/import_mouse_timecourse_t2_salmon.R .
mamba run -n bcas-acr-rnaseq Rscript scripts/run_mouse_timecourse_t2_count.R .
```

## 3. 通路与 cGAS-STING 分析

```bash
mamba run -n bcas-acr-rnaseq Rscript scripts/mechanistic_differentiation/04_run_t1_factorial_gsea.R .
mamba run -n bcas-acr-rnaseq Rscript scripts/mechanistic_differentiation/08_cgas_sting_focus.R .
mamba run -n bcas-acr-rnaseq Rscript scripts/mechanistic_differentiation/11_run_immune_classic_fgsea.R .
mamba run -n bcas-acr-rnaseq Rscript scripts/mechanistic_differentiation/13_run_kegg_three_theme_fgsea.R .
```

跨 AD 队列投影脚本 `16_run_kegg_family_human_projection.R` 还需要对应公开队列的冻结差异分析表。外部数据不随本仓库重复分发。

## 4. SSN 与绘图

`scripts/ssn/ssn_pipeline.py` 是通用 SSN 核心实现；`10_ssn_emergence_test.py` 执行 T1 交互涌现置换检验。最终绘图入口为 `20_export_submission_manuscript.R`，需前述结果全部生成后运行。

脚本中的随机种子、阈值和输入输出约定均保留为论文分析时的冻结值。

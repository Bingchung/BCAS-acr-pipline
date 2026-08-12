# 数据目录

真实 RNA-seq 数据暂不放入本代码仓库，计划存放于 NCBI GEO：`GSEXXXXXX`。

- `mouse_first_batch_fastq_manifest.template.tsv`：T1 四组 FASTQ manifest 字段模板。
- `mouse_timecourse_t2_quant_manifest.template.tsv`：T2 两组 FASTQ manifest 字段模板。

正式数据发布后，将模板复制为脚本要求的无 `.template` 文件名，并填入下载后的相对路径、文件大小和校验和。不要把本机绝对路径写入公开版本。

#!/usr/bin/env python3
"""校验代码-only RNA-seq 发布目录及正式发布占位符。"""

from __future__ import annotations

import argparse
import pathlib
import re
import sys

REQUIRED_FILES = (
    "R/mouse_first_batch_quant.R",
    "R/mouse_first_batch_count.R",
    "R/pathway_analysis.R",
    "config/mouse_first_batch_count.yml",
    "config/mouse_timecourse_t2_count.yml",
    "scripts/quantify_mouse_first_batch.sh",
    "scripts/quantify_mouse_timecourse_t2.sh",
    "scripts/import_mouse_first_batch_salmon.R",
    "scripts/import_mouse_timecourse_t2_salmon.R",
    "scripts/run_mouse_first_batch_count.R",
    "scripts/run_mouse_timecourse_t2_count.R",
    "scripts/mechanistic_differentiation/04_run_t1_factorial_gsea.R",
    "scripts/mechanistic_differentiation/08_cgas_sting_focus.R",
    "scripts/mechanistic_differentiation/10_ssn_emergence_test.py",
    "scripts/mechanistic_differentiation/13_run_kegg_three_theme_fgsea.R",
    "scripts/mechanistic_differentiation/16_run_kegg_family_human_projection.R",
    "scripts/mechanistic_differentiation/20_export_submission_manuscript.R",
    "scripts/ssn/ssn_pipeline.py",
    "data/manifests/mouse_first_batch_fastq_manifest.template.tsv",
    "data/manifests/mouse_timecourse_t2_quant_manifest.template.tsv",
    "docs/run_order.md",
    "environment/environment.yml",
)

FORBIDDEN_SUFFIXES = {".docx", ".xlsx", ".xls", ".png", ".pdf", ".fastq", ".fq"}
SENSITIVE = re.compile(
    r"/export/home/|BEGIN (?:RSA |OPENSSH |EC )?PRIVATE KEY|"
    r"(?:api[_-]?key|password|token)\\s*[:=]",
    re.IGNORECASE,
)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", nargs="?", default=".")
    parser.add_argument("--release", action="store_true")
    args = parser.parse_args()
    root = pathlib.Path(args.root).resolve()
    errors: list[str] = []

    for relative in REQUIRED_FILES:
        path = root / relative
        if not path.is_file() or path.stat().st_size == 0:
            errors.append(f"缺少或为空：{relative}")

    for path in root.rglob("*"):
        if not path.is_file():
            continue
        relative = path.relative_to(root).as_posix()
        if path.suffix.lower() in FORBIDDEN_SUFFIXES or path.name.endswith((".fastq.gz", ".fq.gz")):
            errors.append(f"代码-only 仓库不应包含：{relative}")
        data = path.read_bytes()
        if data.startswith(b"\\xef\\xbb\\xbf"):
            errors.append(f"文件含 UTF-8 BOM：{relative}")
        if b"\\x00" not in data:
            text = data.decode("utf-8", errors="replace")
            if SENSITIVE.search(text):
                errors.append(f"疑似敏感信息或本机绝对路径：{relative}")

    for path in (root / "data" / "manifests").glob("*.template.tsv"):
        if len(path.read_text(encoding="utf-8").splitlines()) != 1:
            errors.append(f"数据模板不应包含真实样本行：{path.name}")

    if args.release:
        for relative in ("README.md", "README_en.md", "CITATION.cff", "manifests/data_accession.tsv"):
            text = (root / relative).read_text(encoding="utf-8")
            for placeholder in ("GSEXXXXXX", "github.com/OWNER/REPOSITORY"):
                if placeholder in text:
                    errors.append(f"{relative} 仍包含占位符 {placeholder}")

    if errors:
        print("仓库校验失败：", file=sys.stderr)
        print("\\n".join(f"- {item}" for item in errors), file=sys.stderr)
        return 1
    print("代码仓库校验通过。" if not args.release else "正式发布门禁通过。")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

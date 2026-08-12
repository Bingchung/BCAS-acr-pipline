#!/usr/bin/env bash
set -euo pipefail

# R输出包含中文摘要；保留C排序，同时为字符编码选择节点已有的UTF-8 locale。
if locale -a 2>/dev/null | grep -qx 'zh_CN.utf8'; then
  unset LC_ALL
  export LANG=zh_CN.utf8
  export LC_CTYPE=zh_CN.utf8
  export LC_COLLATE=C
  export LC_MESSAGES=C
else
  export LANG=C
  export LC_ALL=C
fi
THREADS="${THREADS:-8}"
MAMBA_BIN="${MAMBA_BIN:-mamba}"
QUANT_PREFIX=("${MAMBA_BIN}" run --no-capture-output -n bcas-acr-rnaseq)
BULK_PREFIX=("${MAMBA_BIN}" run --no-capture-output -n bcas-acr-rnaseq)

MANIFEST="data/manifests/mouse_first_batch_fastq_manifest.tsv"
REFERENCE_DIR="data/reference/gencode_mouse_M39"
CLEAN_DIR="data/interim/mouse_first_batch/fastp"
QUANT_DIR="data/interim/mouse_first_batch/salmon"
OUTPUT_DIR="results/mouse_first_batch_quant"
QC_DIR="${OUTPUT_DIR}/fastq_qc"
mkdir -p "${REFERENCE_DIR}" "${CLEAN_DIR}" "${QUANT_DIR}" "${QC_DIR}" provenance/runs

# 正常定量必须先验证原始数据；仅准备参考时不要求FASTQ已经就位。
if [[ "${PREP_REFERENCE_ONLY:-0}" != "1" ]]; then
  "${BULK_PREFIX[@]}" Rscript scripts/verify_mouse_first_batch_fastq.R .
fi

download_if_missing() {
  local destination="$1"
  local url="$2"
  local partial="${destination}.partial"
  if [[ -s "${destination}" ]]; then
    return 0
  fi
  curl --fail --location --retry 3 --continue-at - --output "${partial}" "${url}"
  mv "${partial}" "${destination}"
}

TRANSCRIPTS_GZ="${REFERENCE_DIR}/gencode.vM39.transcripts.fa.gz"
GTF_GZ="${REFERENCE_DIR}/gencode.vM39.chr_patch_hapl_scaff.annotation.gtf.gz"
GENOME_GZ="${REFERENCE_DIR}/GRCm39.primary_assembly.genome.fa.gz"
OFFICIAL_MD5="${REFERENCE_DIR}/MD5SUMS"
GENTROME_GZ="${REFERENCE_DIR}/gencode.vM39.GRCm39.gentrome.fa.gz"
DECOYS="${REFERENCE_DIR}/GRCm39.decoys.txt"
INDEX_DIR="${REFERENCE_DIR}/salmon_index"

download_if_missing \
  "${TRANSCRIPTS_GZ}" \
  "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M39/gencode.vM39.transcripts.fa.gz"
download_if_missing \
  "${GTF_GZ}" \
  "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M39/gencode.vM39.chr_patch_hapl_scaff.annotation.gtf.gz"
download_if_missing \
  "${GENOME_GZ}" \
  "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M39/GRCm39.primary_assembly.genome.fa.gz"
download_if_missing \
  "${OFFICIAL_MD5}" \
  "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M39/MD5SUMS"

awk '$2 == "gencode.vM39.transcripts.fa.gz" ||
     $2 == "gencode.vM39.chr_patch_hapl_scaff.annotation.gtf.gz" ||
     $2 == "GRCm39.primary_assembly.genome.fa.gz" {print}' \
  "${OFFICIAL_MD5}" > "${REFERENCE_DIR}/official_reference.md5"
(
  cd "${REFERENCE_DIR}"
  md5sum -c official_reference.md5
)

if [[ ! -s "${DECOYS}" ]]; then
  "${QUANT_PREFIX[@]}" pigz -cd "${GENOME_GZ}" | \
    awk '/^>/{name=$1; sub(/^>/, "", name); print name}' > "${DECOYS}.partial"
  mv "${DECOYS}.partial" "${DECOYS}"
fi

# 全基因组decoy降低未注释基因组来源reads被错误分配到转录本的风险。
if [[ ! -s "${GENTROME_GZ}" ]]; then
  cat "${TRANSCRIPTS_GZ}" "${GENOME_GZ}" > "${GENTROME_GZ}.partial"
  mv "${GENTROME_GZ}.partial" "${GENTROME_GZ}"
fi

if [[ -d "${INDEX_DIR}" && ! -s "${INDEX_DIR}/versionInfo.json" ]]; then
  echo "发现不完整的GENCODE M39 Salmon索引，请人工审计后移走：${INDEX_DIR}" >&2
  exit 1
fi
if [[ ! -s "${INDEX_DIR}/versionInfo.json" ]]; then
  index_tmp="${INDEX_DIR}.tmp.$$"
  "${QUANT_PREFIX[@]}" salmon index \
    -t "${GENTROME_GZ}" -d "${DECOYS}" -i "${index_tmp}" \
    -k 31 --gencode -p "${THREADS}"
  mv "${index_tmp}" "${INDEX_DIR}"
fi

sha256sum "${TRANSCRIPTS_GZ}" "${GTF_GZ}" "${GENOME_GZ}" \
  "${GENTROME_GZ}" "${DECOYS}" > "${REFERENCE_DIR}/checksums.sha256"
if [[ "${PREP_REFERENCE_ONLY:-0}" == "1" ]]; then
  echo "GENCODE M39/GRCm39 decoy-aware Salmon参考已准备完成。"
  exit 0
fi

# 扫描全部R1 read头而非只抽查首条，确认每个样本没有隐藏的多run拼接。
run_audit_tmp="${OUTPUT_DIR}/fastq_run_audit.tsv.partial"
printf 'sample_id\texpected_run\tobserved_run\tread_pairs\tstatus\n' > "${run_audit_tmp}"
tail -n +2 "${MANIFEST}" | while IFS=$'\t' read -r \
  sample group treatment bcas acr expected_run mate1 mate2 md5_1 md5_2 \
  bytes_1 bytes_2 age sex strain paired included note; do
  observed_tmp="${OUTPUT_DIR}/${sample}.run_audit.partial"
  "${QUANT_PREFIX[@]}" pigz -cd "${mate1}" | awk '
    NR % 4 == 1 {
      header = substr($1, 2)
      # 同一AG运行存在标准冒号头和带时间戳的下划线头，统一提取仪器运行ID。
      if (match(header, /AG[0-9]+-[0-9]+/)) {
        run = substr(header, RSTART, RLENGTH)
      } else if (index(header, ":")) {
        split(header, part, ":"); run = part[1] ":" part[2]
      } else {
        run = header
      }
      count[run]++
    }
    END {for (run in count) print run "\t" count[run]}
  ' > "${observed_tmp}"
  while IFS=$'\t' read -r observed_run read_pairs; do
    status="PASS"
    if [[ "${observed_run}" != "${expected_run}" ]]; then status="RUN_MISMATCH"; fi
    printf '%s\t%s\t%s\t%s\t%s\n' \
      "${sample}" "${expected_run}" "${observed_run}" "${read_pairs}" "${status}" \
      >> "${run_audit_tmp}"
  done < "${observed_tmp}"
  rm -f "${observed_tmp}"
done
mv "${run_audit_tmp}" "${OUTPUT_DIR}/fastq_run_audit.tsv"
audit_rows="$(tail -n +2 "${OUTPUT_DIR}/fastq_run_audit.tsv" | wc -l)"
audit_samples="$(tail -n +2 "${OUTPUT_DIR}/fastq_run_audit.tsv" | cut -f1 | sort -u | wc -l)"
if [[ "${audit_rows}" -eq 12 && "${audit_samples}" -eq 12 ]] && \
  awk -F '\t' 'NR > 1 && $5 != "PASS" {exit 1}' "${OUTPUT_DIR}/fastq_run_audit.tsv"; then
  :
else
  echo "FASTQ全文件read头run审计失败：要求12个样本各有且仅有一个预期run。" >&2
  exit 1
fi

tail -n +2 "${MANIFEST}" | while IFS=$'\t' read -r \
  sample group treatment bcas acr expected_run mate1 mate2 md5_1 md5_2 \
  bytes_1 bytes_2 age sex strain paired included note; do
  clean_r1="${CLEAN_DIR}/${sample}_1.fastq.gz"
  clean_r2="${CLEAN_DIR}/${sample}_2.fastq.gz"
  if [[ ! -s "${clean_r1}" || ! -s "${clean_r2}" ]]; then
    "${QUANT_PREFIX[@]}" fastp \
      --in1 "${mate1}" --in2 "${mate2}" \
      --out1 "${clean_r1}" --out2 "${clean_r2}" \
      --detect_adapter_for_pe --correction --thread "${THREADS}" \
      --html "${QC_DIR}/${sample}.fastp.html" \
      --json "${QC_DIR}/${sample}.fastp.json"
  fi
  sample_dir="${QUANT_DIR}/${sample}"
  if [[ ! -s "${sample_dir}/quant.sf" ]]; then
    "${QUANT_PREFIX[@]}" salmon quant \
      -i "${INDEX_DIR}" -l A \
      -1 "${clean_r1}" -2 "${clean_r2}" \
      --validateMappings --gcBias --seqBias \
      -p "${THREADS}" -o "${sample_dir}"
  fi
done

"${BULK_PREFIX[@]}" Rscript scripts/import_mouse_first_batch_salmon.R .
"${QUANT_PREFIX[@]}" multiqc --force --outdir "${QC_DIR}" "${QC_DIR}" "${QUANT_DIR}"
sha256sum \
  "${OUTPUT_DIR}/gene_expected_counts.tsv" \
  "${OUTPUT_DIR}/gene_counts_rounded.tsv" \
  "${OUTPUT_DIR}/gene_counts_length_scaled.tsv" \
  "${OUTPUT_DIR}/gene_tpm.tsv" \
  > "${OUTPUT_DIR}/output_checksums.sha256"

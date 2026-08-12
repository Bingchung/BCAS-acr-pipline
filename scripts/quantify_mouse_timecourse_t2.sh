#!/usr/bin/env bash
set -euo pipefail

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

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
THREADS="${THREADS:-8}"
MAMBA_BIN="${MAMBA_BIN:-mamba}"
QUANT_PREFIX=("$MAMBA_BIN" run --no-capture-output -n bcas-acr-rnaseq)
MANIFEST="data/manifests/mouse_timecourse_t2_quant_manifest.tsv"
REFERENCE_DIR="data/reference/gencode_mouse_M39"
INDEX_DIR="$REFERENCE_DIR/salmon_index"
CLEAN_DIR="data/interim/mouse_timecourse_t2/fastp"
QUANT_DIR="data/interim/mouse_timecourse_t2/salmon"
OUTPUT_DIR="results/mouse_timecourse_t2_quant"
QC_DIR="$OUTPUT_DIR/fastq_qc"
RUN_LOG="$OUTPUT_DIR/quantification_run.log"
mkdir -p "$CLEAN_DIR" "$QUANT_DIR" "$QC_DIR" "$OUTPUT_DIR"

if [[ ! -s "$MANIFEST" ]]; then echo "缺少T2量化manifest：$MANIFEST" >&2; exit 1; fi
if [[ ! -s "$INDEX_DIR/versionInfo.json" ]]; then echo "缺少完整Salmon索引：$INDEX_DIR" >&2; exit 1; fi
if [[ "$THREADS" -gt 8 ]]; then echo "THREADS最多允许8；当前=$THREADS" >&2; exit 1; fi

printf 'sample_id\tgroup\tmate1\tmate2\tstatus\n' > "$OUTPUT_DIR/fastq_input_audit.tsv"
while IFS=$'\t' read -r sample_id mouse_id group treatment timepoint submission_batch run age sex strain mate1 mate2 sha1 sha2 bytes1 bytes2; do
  [[ "$sample_id" == "sample_id" ]] && continue
  [[ -s "$mate1" && -s "$mate2" ]] || { echo "FASTQ缺失：$sample_id" >&2; exit 1; }
  printf '%s\t%s\t%s\t%s\tPASS\n' "$sample_id" "$group" "$mate1" "$mate2" >> "$OUTPUT_DIR/fastq_input_audit.tsv"
  clean_r1="$CLEAN_DIR/${sample_id}_1.fastq.gz"
  clean_r2="$CLEAN_DIR/${sample_id}_2.fastq.gz"
  fastp_json="$QC_DIR/${sample_id}.fastp.json"
  fastp_html="$QC_DIR/${sample_id}.fastp.html"
  if [[ ! -s "$clean_r1" || ! -s "$clean_r2" || ! -s "$fastp_json" ]]; then
    echo "[$(date '+%F %T')] fastp $sample_id" | tee -a "$RUN_LOG"
    "${QUANT_PREFIX[@]}" fastp \
      --in1 "$mate1" --in2 "$mate2" \
      --out1 "$clean_r1" --out2 "$clean_r2" \
      --detect_adapter_for_pe --correction --thread "$THREADS" \
      --html "$fastp_html" --json "$fastp_json"
  else
    echo "[$(date '+%F %T')] fastp已存在，跳过 $sample_id" | tee -a "$RUN_LOG"
  fi
  sample_dir="$QUANT_DIR/$sample_id"
  if [[ ! -s "$sample_dir/quant.sf" ]]; then
    mkdir -p "$sample_dir"
    echo "[$(date '+%F %T')] salmon $sample_id" | tee -a "$RUN_LOG"
    "${QUANT_PREFIX[@]}" salmon quant \
      -i "$INDEX_DIR" -l A \
      -1 "$clean_r1" -2 "$clean_r2" \
      --validateMappings --gcBias --seqBias \
      -p "$THREADS" -o "$sample_dir"
  else
    echo "[$(date '+%F %T')] quant.sf已存在，跳过 $sample_id" | tee -a "$RUN_LOG"
  fi
done < "$MANIFEST"

if command -v multiqc >/dev/null 2>&1; then
  "${QUANT_PREFIX[@]}" multiqc --force --outdir "$QC_DIR" "$QC_DIR" "$QUANT_DIR" || true
fi
sha256sum "$OUTPUT_DIR/fastq_input_audit.tsv" "$RUN_LOG" > "$OUTPUT_DIR/run_checksums.sha256"
echo "T2 fastp/Salmon完成；结果目录=$QUANT_DIR" | tee -a "$RUN_LOG"

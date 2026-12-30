#!/usr/bin/env bash
# Step 00: Official 10x Chromium 3' v3 STARsolo quantification (16 bp CB + 12 bp UMI)
# and organellar (chloroplast / mitochondrial) alignment audit of STAR-unmapped R2 reads.
#
# Required environment variables (or edit defaults below):
#   WORK_DIR        : Base working directory for analysis outputs (default: parent of scripts/)
#   GENOME_DIR      : Pre-built STAR v2.7.11b genome index for the Qu-1 reference assembly (PRJCA038715)
#   FASTQ_R1        : Path to Read 1 FASTQ (.fastq.gz; 16 bp cell barcode + 12 bp UMI)
#   FASTQ_R2        : Path to Read 2 FASTQ (.fastq.gz; cDNA insert)
#   WHITELIST_V3    : Official 10x Genomics 3' v3 barcode whitelist (3M-february-2018.txt)
#   CP_FASTA        : Populus simonii chloroplast reference genome (NCBI NC_037418.1)
#   MT_FASTA        : Populus tremula mitochondrial reference genome (NCBI NC_028096.1)
#   THREADS         : CPU threads (default: 32)
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
WORK_DIR="${WORK_DIR:-$(cd "$SCRIPT_DIR/.." && pwd)}"
THREADS="${THREADS:-32}"

GENOME_DIR="${GENOME_DIR:?Set GENOME_DIR to the STAR index directory for the Qu-1 genome}"
FASTQ_R1="${FASTQ_R1:?Set FASTQ_R1 to the 10x v3 Read 1 FASTQ (.fastq.gz)}"
FASTQ_R2="${FASTQ_R2:?Set FASTQ_R2 to the 10x v3 Read 2 FASTQ (.fastq.gz)}"
WHITELIST_V3="${WHITELIST_V3:-$WORK_DIR/00_inputs/3M-february-2018.txt}"
CP_FASTA="${CP_FASTA:-$WORK_DIR/00_inputs/Populus_simonii_NC_037418.1_cp.fasta}"
MT_FASTA="${MT_FASTA:-$WORK_DIR/00_inputs/Populus_tremula_NC_028096.1_mito.fasta}"
STAR_BIN="${STAR_BIN:-STAR}"
MINIMAP2_BIN="${MINIMAP2_BIN:-minimap2}"
PYTHON_BIN="${PYTHON_BIN:-python3}"

STAR_OUT="$WORK_DIR/01_starsolo_v3"
ORG_OUT="$WORK_DIR/02_organelle_audit"
mkdir -p "$STAR_OUT" "$ORG_OUT"

echo "[Step 00a] Running STARsolo v2.7.11b (10x Chromium 3' v3: 16 bp CB + 12 bp UMI)..."
"$STAR_BIN" \
  --runThreadN "$THREADS" \
  --genomeDir "$GENOME_DIR" \
  --readFilesIn "$FASTQ_R2" "$FASTQ_R1" \
  --readFilesCommand zcat \
  --outFileNamePrefix "$STAR_OUT/" \
  --soloType CB_UMI_Simple \
  --soloCBstart 1 \
  --soloCBlen 16 \
  --soloUMIstart 17 \
  --soloUMIlen 12 \
  --soloBarcodeReadLength 0 \
  --soloCBwhitelist "$WHITELIST_V3" \
  --soloUMIdedup 1MM_CR \
  --soloCellFilter EmptyDrops_CR \
  --soloFeatures Gene GeneFull Velocyto \
  --outSAMtype BAM SortedByCoordinate \
  --limitBAMsortRAM 128000000000 \
  --outSAMattributes NH HI AS nM CR CY UR UY CB UB GX GN \
  --outReadsUnmapped Fastx

echo "[Step 00b] Quantifying organellar reads among STAR-unmapped R2 reads (Unmapped.out.mate1)..."
UNMAPPED_R2="$STAR_OUT/Unmapped.out.mate1"
if [[ -f "$UNMAPPED_R2" && -f "$CP_FASTA" && -f "$MT_FASTA" ]]; then
  "$MINIMAP2_BIN" -x sr -t "$THREADS" --secondary=no "$CP_FASTA" "$UNMAPPED_R2" \
    | awk '$6 != "*" {print $1}' | sort -u > "$ORG_OUT/cp_mapped_read_ids.txt"
  "$MINIMAP2_BIN" -x sr -t "$THREADS" --secondary=no "$MT_FASTA" "$UNMAPPED_R2" \
    | awk '$6 != "*" {print $1}' | sort -u > "$ORG_OUT/mt_mapped_read_ids.txt"

  "$PYTHON_BIN" - "$STAR_OUT/Log.final.out" "$UNMAPPED_R2" "$ORG_OUT/cp_mapped_read_ids.txt" "$ORG_OUT/mt_mapped_read_ids.txt" "$ORG_OUT/organelle_read_summary.json" << 'PYEOF'
import json, re, sys
from pathlib import Path

log_text = Path(sys.argv[1]).read_text()
m_tot = re.search(r"Number of input reads \|\s*(\d+)", log_text)
m_uni = re.search(r"Uniquely mapped reads number \|\s*(\d+)", log_text)
total_in = int(m_tot.group(1))
uniq_map = int(m_uni.group(1))

with open(sys.argv[2], "rb") as fh:
    total_unmapped = sum(1 for _ in fh) // 4
cp_reads = sum(1 for _ in open(sys.argv[3]))
mt_reads = sum(1 for _ in open(sys.argv[4]))

summary = {
    "total_unmapped_reads": total_unmapped,
    "unmapped_mapped_to_cp": cp_reads,
    "unmapped_mapped_to_mt": mt_reads,
    "total_input_reads": total_in,
    "uniquely_mapped_reads": uniq_map,
    "cp_pct_of_all_reads": round(100.0 * cp_reads / total_in, 4),
    "mt_pct_of_all_reads": round(100.0 * mt_reads / total_in, 4),
    "cp_pct_of_unmapped": round(100.0 * cp_reads / max(total_unmapped, 1), 4),
    "mt_pct_of_unmapped": round(100.0 * mt_reads / max(total_unmapped, 1), 4),
}
Path(sys.argv[5]).write_text(json.dumps(summary, indent=2) + "\n")
print(json.dumps(summary, indent=2))
PYEOF
else
  echo "Skipping organellar alignment audit (Unmapped.out.mate1 or organellar FASTA not found)."
fi

echo "STEP00_STARSOLO_AND_ORGANELLE_DONE"

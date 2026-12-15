#!/bin/bash
#SBATCH -J rarb-cut-qc-map-peak
#SBATCH -p ojfat
#SBATCH -N 1
#SBATCH -n 100
#SBATCH -o %x-%j-%u.out
#SBATCH --mem=200G

# =============================================================================
# RARB scCUT&Tag (human heart, 5 libraries): QC -> fastp -> bowtie2 -> dedup ->
# bigWig -> MACS2 peaks
#
# Merges the former 01-qc.sh, 02-trim-map.sh, 05-bam2bw.sh and
# 04-mergebam-callpeak.sh into one job.
#
# Steps:
#   1. FastQC on the raw reads + MultiQC
#   2. fastp trimming (writes fastp/<sample>_1.fq.gz, _2.fq.gz, .html)
#   3. bowtie2 (local, very-sensitive-local, insert 10-700 bp) -> SAM
#   4. samtools view -> sort -> Picard MarkDuplicates -> index both BAMs
#   5. bamCoverage (RPKM, 50 bp bins) -> st_bw/ and rmdup_bw/
#   6. MACS2 callpeak on the deduplicated BAM -> peaks/<sample>_sorted_rmdup_*
#      plus peaks/all-stage-peaks-number.txt
# =============================================================================

set -euo pipefail

# -- Paths --------------------------------------------------------------------
WORK_DIR=${WORK_DIR:-./human_heart_RARB_cut}
WORK_DIR=$(cd "$WORK_DIR" && pwd)
BOWTIE2_IDX=${BOWTIE2_IDX:-"${WORK_DIR}/reference/human/genome/hg38-bowtie2"}

cd "${WORK_DIR}"

# -- Parameters ---------------------------------------------------------------
THREADS=${SLURM_NTASKS:-100}    # threads for fastp / bowtie2 / samtools / fastqc
BW_THREADS=20                   # threads for bamCoverage
BW_BIN=50                       # bin size of the bigWig tracks (bp)

# MACS2 callpeak settings, as in 04-mergebam-callpeak.sh.
MACS_GENOME=hs
MACS_Q=0.05                     # -p 0.05
PEAK_DIR=${WORK_DIR}/bowtie2/bam/peaks

# Sample names, derived from the raw read pairs (<sample>.R1.fq.gz).
shopt -s nullglob
read1_files=( ./*.R1.fq.gz )
if ((${#read1_files[@]} == 0)); then
  echo "Error: no *.R1.fq.gz files found in ${WORK_DIR}" >&2
  exit 1
fi
SAMPLES=()
for read1 in "${read1_files[@]}"; do
  sample=${read1##*/}
  sample=${sample%.R1.fq.gz}
  if [[ ! -f "${sample}.R2.fq.gz" ]]; then
    echo "Error: missing paired read file ${sample}.R2.fq.gz" >&2
    exit 1
  fi
  SAMPLES+=("${sample}")
done

if [[ ! -f "${BOWTIE2_IDX}.1.bt2" && ! -f "${BOWTIE2_IDX}.1.bt2l" ]]; then
  echo "Error: Bowtie2 index was not found at ${BOWTIE2_IDX}" >&2
  exit 1
fi

mkdir -p fastqc fastp bowtie2/sam bowtie2/bam
mkdir -p bowtie2/bam/st_bw bowtie2/bam/rmdup_bw

source ~/.bashrc
conda activate rnaseq

# -- 1. FastQC + MultiQC on the raw reads --------------------------------------
for s in "${SAMPLES[@]}"; do
  if [ ! -f fastqc/${s}.R1_fastqc.zip ]; then
    fastqc -t 50 -o ./fastqc "${s}.R1.fq.gz" "${s}.R2.fq.gz"
  fi
done
multiqc -o fastqc ./fastqc

# -- 2. fastp trimming ---------------------------------------------------------
for s in "${SAMPLES[@]}"; do
  if [ ! -f fastp/${s}_1.fq.gz ]; then
    fastp -w "${THREADS}" \
      -i "${s}.R1.fq.gz" -I "${s}.R2.fq.gz" \
      -o "fastp/${s}_1.fq.gz" -O "fastp/${s}_2.fq.gz" \
      -h "fastp/${s}.html"
  fi
done

# -- 3 + 4. bowtie2, sort and remove duplicates --------------------------------
for s in "${SAMPLES[@]}"; do
  if [ ! -f "bowtie2/sam/${s}.sam" ]; then
  bowtie2 --rg-id "${s}" --rg "SM:${s}" -p "${THREADS}" --local --very-sensitive-local \
      --no-unal --no-mixed --no-discordant --phred33 -I 10 -X 700 \
      -1 "fastp/${s}_1.fq.gz" -2 "fastp/${s}_2.fq.gz" \
      -x "${BOWTIE2_IDX}" -S "./bowtie2/sam/${s}.sam"
  fi

  conda activate cuttag
  if [ ! -f "bowtie2/bam/${s}_sorted.bam" ]; then
    samtools view -@ "${THREADS}" -bhS "./bowtie2/sam/${s}.sam" \
      -o "./bowtie2/bam/${s}.bam"
    samtools sort -@ 10 "./bowtie2/bam/${s}.bam" \
      -o "./bowtie2/bam/${s}_sorted.bam"
  fi
  if [ ! -f "bowtie2/bam/${s}_sorted_rmdup.bam" ]; then
    picard MarkDuplicates \
      VALIDATION_STRINGENCY=SILENT \
      REMOVE_DUPLICATES=true \
      READ_NAME_REGEX=null \
      ASSUME_SORTED=true \
      I="bowtie2/bam/${s}_sorted.bam" \
      O="bowtie2/bam/${s}_sorted_rmdup.bam" \
      M="bowtie2/bam/${s}_dup_metrics.txt"
  fi
  samtools index -@ "${THREADS}" "bowtie2/bam/${s}_sorted_rmdup.bam"
  samtools index -@ "${THREADS}" "bowtie2/bam/${s}_sorted.bam"
  conda activate rnaseq
done

# -- 5. bigWig tracks ----------------------------------------------------------
conda activate cuttag
cd "${WORK_DIR}/bowtie2/bam"
for s in "${SAMPLES[@]}"; do
  if [ ! -f "rmdup_bw/${s}_sorted_rmdup.bw" ]; then
    bamCoverage -bs "${BW_BIN}" -p "${BW_THREADS}" --normalizeUsing RPKM \
      -b "${s}_sorted_rmdup.bam" -o "rmdup_bw/${s}_sorted_rmdup.bw"
  fi
done

# -- 6. MACS2 callpeak on the deduplicated BAM ---------------------------------
mkdir -p "${PEAK_DIR}"
for s in "${SAMPLES[@]}"; do
  if [ ! -f "${PEAK_DIR}/${s}_sorted_rmdup_peaks.narrowPeak" ]; then
    echo "macs2 for ${s}_sorted_rmdup.bam"
    macs2 callpeak -f BAMPE \
      -t "${s}_sorted_rmdup.bam" \
      -g "${MACS_GENOME}" \
      -n "${s}_sorted_rmdup" \
      --outdir "${PEAK_DIR}" \
      -B --SPMR -p "${MACS_Q}"
  fi
done

echo "Done: QC, trimming, mapping, deduplication, bigWig and MACS2 peaks for: ${SAMPLES[*]}"

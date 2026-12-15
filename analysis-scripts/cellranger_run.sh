#!/bin/bash
#SBATCH -J cellranger
#SBATCH -o cellranger-%u-%j.out
#SBATCH -p ojfat
#SBATCH -N 1
#SBATCH -n 100
#SBATCH -t 144:00:00
#SBATCH --mem=520GB

# =============================================================================
# Cell Ranger count for the human heart scRNA-seq libraries.
# =============================================================================

set -euo pipefail

# -- Paths --------------------------------------------------------------------
WORK_DIR=${WORK_DIR:-"${HOME}/human_heart_scrna"}
TRANSCRIPTOME=${TRANSCRIPTOME:-"${HOME}/software/refdata-gex-GRCh38-2024-A"}
FASTQ_DIR=${FASTQ_DIR:-"${WORK_DIR}"}
SAMPLE_FILE=${SAMPLE_FILE:-"${WORK_DIR}/cellrangeruniq.txt"}

# -- Parameters ---------------------------------------------------------------
LOCAL_CORES=${SLURM_NTASKS:-100}    # cellranger --localcores
LOCAL_MEM=480                       # cellranger --localmem (GB)

if [[ ! -d "${WORK_DIR}" ]]; then
  echo "Error: WORK_DIR does not exist: ${WORK_DIR}" >&2
  exit 1
fi
if [[ ! -d "${TRANSCRIPTOME}" ]]; then
  echo "Error: transcriptome reference does not exist: ${TRANSCRIPTOME}" >&2
  exit 1
fi
if [[ ! -f "${SAMPLE_FILE}" ]]; then
  echo "Error: sample list does not exist: ${SAMPLE_FILE}" >&2
  exit 1
fi

WORK_DIR=$(cd "${WORK_DIR}" && pwd)
FASTQ_DIR=$(cd "${FASTQ_DIR}" && pwd)
TRANSCRIPTOME=$(cd "${TRANSCRIPTOME}" && pwd)
SAMPLE_FILE=$(cd "$(dirname "${SAMPLE_FILE}")" && pwd)/$(basename "${SAMPLE_FILE}")
cd "${WORK_DIR}"

source ~/.bashrc

while IFS= read -r sample || [[ -n "${sample}" ]]; do
  sample=${sample%$'\r'}
  [[ -z "${sample}" || "${sample}" == \#* ]] && continue

  if [ -f "${sample}/outs/metrics_summary.csv" ]; then
    echo "skip ${sample}: outs/metrics_summary.csv exists"
    continue
  fi

  echo "[$(date '+%F %T')] cellranger count ${sample}"
  cellranger count \
    --id "${sample}" \
    --transcriptome "${TRANSCRIPTOME}" \
    --create-bam true \
    --localcores "${LOCAL_CORES}" \
    --localmem "${LOCAL_MEM}" \
    --fastqs "${FASTQ_DIR}" \
    --sample "${sample}"
  echo "[$(date '+%F %T')] done ${sample}"
done < "${SAMPLE_FILE}"

echo "All samples finished."

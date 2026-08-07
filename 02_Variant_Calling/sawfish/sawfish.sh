#!/bin/bash

set -euo pipefail

# ============================================================
# Configuration
# ============================================================

# --- Directory paths ---
INPUT_DIR="${INPUT_DIR:-./input}"                      # Input BAM directory
OUTPUT_DIR="${OUTPUT_DIR:-./output}"                   # Per-sample output root
SCRIPT_DIR="${SCRIPT_DIR:-./script}"                   # Generated SLURM script dir
LOG_DIR="${LOG_DIR:-./log}"                            # SLURM log dir
WORK_DIR="${WORK_DIR:-.}"                              # Working directory for sawfish runs

# --- Reference files ---
REF_FA="${REF_FA:-./ref/GCA_000001405.15_GRCh38_no_alt_analysis_set.fa}"
EXPECTED_CN_BED="${EXPECTED_CN_BED:-./ref/expected_cn.hg38.XY.bed}"
CNV_EXCLUDED_BED="${CNV_EXCLUDED_BED:-./ref/annotation_and_common_cnv.hg38.bed.gz}"

# --- Software ---
CONDA_ENV="${CONDA_ENV:-sawfish}"
TMPDIR="${TMPDIR:-/tmp}"

# --- Sawfish parameters ---
SAWFISH_THREADS="${SAWFISH_THREADS:-8}"

# --- Metadata ---
META_FILE="${META_FILE:-./metadata/ID.list}"           # Tab-separated metadata

# --- SLURM defaults ---
SLURM_PARTITION="${SLURM_PARTITION:-batch}"
SLURM_QOS="${SLURM_QOS:-high}"
SLURM_CPUS="${SLURM_CPUS:-8}"
SLURM_MEM="${SLURM_MEM:-128G}"

# --- Sample filter (grep pattern, set empty for all) ---
SAMPLE_FILTER="${SAMPLE_FILTER:-}"

# ============================================================
# Main
# ============================================================

mkdir -p "${OUTPUT_DIR}" "${SCRIPT_DIR}" "${LOG_DIR}" "${WORK_DIR}"

# Build sample list
sample_cmd="ls ${INPUT_DIR}"
if [ -n "${SAMPLE_FILTER}" ]; then
    sample_cmd="${sample_cmd} | grep '${SAMPLE_FILTER}'"
fi

sample_count=0
skip_count=0

for sample in $(eval "${sample_cmd}"); do
    # --- Metadata lookup ---
    cpc_id=$(get_meta "${sample}" 5)

    if [ -z "${cpc_id}" ]; then
        log "WARNING: No metadata for ${sample}, skipping."
        continue
    fi

    # --- Skip if output already exists ---
    if [ -s "${WORK_DIR}/${cpc_id}/candidate.sv.bcf" ]; then
        log "[SKIP] ${sample} (${cpc_id}) - candidate.sv.bcf exists."
        skip_count=$((skip_count + 1))
        continue
    fi

    # --- Generate SLURM script ---
    local script_file="${SCRIPT_DIR}/${cpc_id}_new.sh"
    local input_bam="${INPUT_DIR}/${sample}/${sample}.hg38.sorted.bam"

    cat > "${script_file}" << SCRIPT_EOF
#!/bin/bash
#SBATCH --job-name=saw.${cpc_id}
#SBATCH --partition=${SLURM_PARTITION}
#SBATCH --output=${LOG_DIR}/${cpc_id}.std
#SBATCH --error=${LOG_DIR}/${cpc_id}.err
#SBATCH --qos=${SLURM_QOS}
#SBATCH --mincpus=${SLURM_CPUS}
#SBATCH --mem=${SLURM_MEM}

set -euo pipefail

export TMPDIR=${TMPDIR}

# Activate environment
source "\$(dirname "\$(which conda)")/../etc/profile.d/conda.sh" 2>/dev/null || true
conda activate ${CONDA_ENV} 2>/dev/null || source activate ${CONDA_ENV} 2>/dev/null || true

cd ${WORK_DIR}

echo "[\$(date)] Running Sawfish for ${cpc_id}..."

rm -rf ${cpc_id}

sawfish discover \
    --threads ${SAWFISH_THREADS} \
    --ref ${REF_FA} \
    --expected-cn ${EXPECTED_CN_BED} \
    --cnv-excluded-regions ${CNV_EXCLUDED_BED} \
    --bam ${input_bam} \
    --output-dir ${cpc_id}

echo "[\$(date)] Sawfish done for ${cpc_id}."
SCRIPT_EOF

    chmod +x "${script_file}"

    # --- Submit job ---
    log "[SUBMIT] ${sample} (CPC: ${cpc_id})"
    sbatch "${script_file}"

    sample_count=$((sample_count + 1))
done

log "=== Done: ${sample_count} submitted, ${skip_count} skipped ==="

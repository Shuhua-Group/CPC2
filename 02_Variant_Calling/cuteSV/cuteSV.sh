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

# --- Reference files ---
REF_FA="${REF_FA:-./ref/GCA_000001405.15_GRCh38_no_alt_analysis_set.fa}"

# --- Software ---
CONDA_ENV="${CONDA_ENV:-cutesv}"

# --- cuteSV parameters ---
CUTESV_THREADS="${CUTESV_THREADS:-4}"
CUTESV_MAX_CLUSTER_BIAS_INS="${CUTESV_MAX_CLUSTER_BIAS_INS:-1000}"
CUTESV_DIFF_RATIO_MERGING_INS="${CUTESV_DIFF_RATIO_MERGING_INS:-0.9}"
CUTESV_MAX_CLUSTER_BIAS_DEL="${CUTESV_MAX_CLUSTER_BIAS_DEL:-1000}"
CUTESV_DIFF_RATIO_MERGING_DEL="${CUTESV_DIFF_RATIO_MERGING_DEL:-0.5}"

# --- SLURM defaults ---
SLURM_PARTITION="${SLURM_PARTITION:-batch}"
SLURM_CPUS="${SLURM_CPUS:-4}"
SLURM_MEM="${SLURM_MEM:-16G}"

# --- Sample filter (grep pattern, set empty for all) ---
SAMPLE_FILTER="${SAMPLE_FILTER:-}"

# ============================================================
# Main
# ============================================================

mkdir -p "${OUTPUT_DIR}" "${SCRIPT_DIR}" "${LOG_DIR}"

# Build sample list
sample_cmd="ls ${INPUT_DIR}"
if [ -n "${SAMPLE_FILTER}" ]; then
    sample_cmd="${sample_cmd} | grep '${SAMPLE_FILTER}'"
fi

sample_count=0
skip_count=0

for sample in $(eval "${sample_cmd}"); do
    # --- Skip if output VCF already exists ---
    if [ -f "${OUTPUT_DIR}/${sample}/${sample}.hg38.cutesv2.vcf" ]; then
        log "[SKIP] ${sample} - VCF exists."
        skip_count=$((skip_count + 1))
        continue
    fi

    # --- Generate SLURM script ---
    local script_file="${SCRIPT_DIR}/${sample}.sh"
    local sample_outdir="${OUTPUT_DIR}/${sample}"
    local input_bam="${INPUT_DIR}/${sample}/${sample}.hg38.sorted.bam"

    cat > "${script_file}" << SCRIPT_EOF
#!/bin/bash
#SBATCH --job-name=${sample}
#SBATCH --partition=${SLURM_PARTITION}
#SBATCH --output=${LOG_DIR}/${sample}.std
#SBATCH --error=${LOG_DIR}/${sample}.err
#SBATCH --mincpus=${SLURM_CPUS}
#SBATCH --mem=${SLURM_MEM}

set -euo pipefail

# Activate environment
source "\$(dirname "\$(which conda)")/../etc/profile.d/conda.sh" 2>/dev/null || true
conda activate ${CONDA_ENV} 2>/dev/null || source activate ${CONDA_ENV} 2>/dev/null || true

mkdir -p "${sample_outdir}"

echo "[\$(date)] Running cuteSV for ${sample}..."

cuteSV \
    -t ${CUTESV_THREADS} \
    "${input_bam}" \
    "${REF_FA}" \
    "${sample_outdir}/${sample}.hg38.cutesv2.vcf" \
    "${sample_outdir}" \
    --max_cluster_bias_INS ${CUTESV_MAX_CLUSTER_BIAS_INS} \
    --diff_ratio_merging_INS ${CUTESV_DIFF_RATIO_MERGING_INS} \
    --max_cluster_bias_DEL ${CUTESV_MAX_CLUSTER_BIAS_DEL} \
    --diff_ratio_merging_DEL ${CUTESV_DIFF_RATIO_MERGING_DEL}

echo "[\$(date)] cuteSV done for ${sample}."
SCRIPT_EOF

    chmod +x "${script_file}"

    # --- Submit job ---
    log "[SUBMIT] ${sample}"
    sbatch "${script_file}"

    sample_count=$((sample_count + 1))
done

log "=== Done: ${sample_count} submitted, ${skip_count} skipped ==="

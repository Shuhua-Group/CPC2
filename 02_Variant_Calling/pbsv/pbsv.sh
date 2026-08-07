#!/bin/bash
# ============================================================
# PBSV Structural Variant Calling Pipeline (SLURM Job Generator)
# ============================================================
# Generates and submits per-sample SLURM jobs for PBSV:
#   1. pbsv discover - detect SV signatures from BAM
#   2. pbsv call     - call SVs from signatures
#
# Usage: bash pbsv_pipeline.sh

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
TRF_BED="${TRF_BED:-./ref/human_GRCh38_no_alt_analysis_set.trf.bed}"

# --- Software ---
CONDA_ENV="${CONDA_ENV:-pacbio}"

# --- PBSV parameters ---
PBSV_THREADS="${PBSV_THREADS:-8}"

# --- Metadata ---
META_FILE="${META_FILE:-./metadata/ID.list}"           # Tab-separated metadata
META_COL="${META_COL:-4}"                              # Column for sample ID in pbsv

# --- SLURM defaults ---
SLURM_PARTITION="${SLURM_PARTITION:-batch}"
SLURM_QOS="${SLURM_QOS:-high}"
SLURM_CPUS="${SLURM_CPUS:-8}"
SLURM_MEM="${SLURM_MEM:-64G}"

# --- Sample filter ---
SAMPLE_FILTER="${SAMPLE_FILTER:-}"

# ============================================================
# Helper functions
# ============================================================

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"; }

get_meta() {
    local sample="$1"
    local col="$2"
    grep "${sample}" "${META_FILE}" | cut -f "${col}" | head -1
}

# ============================================================
# Main
# ============================================================

log "=== PBSV Pipeline Generator ==="

mkdir -p "${OUTPUT_DIR}" "${SCRIPT_DIR}" "${LOG_DIR}"

sample_cmd="ls ${INPUT_DIR}"
if [ -n "${SAMPLE_FILTER}" ]; then
    sample_cmd="${sample_cmd} | grep '${SAMPLE_FILTER}'"
fi

sample_count=0
skip_count=0

for sample in $(eval "${sample_cmd}"); do
    # --- Metadata lookup ---
    cpc_id=$(get_meta "${sample}" "${META_COL}")

    if [ -z "${cpc_id}" ]; then
        log "WARNING: No metadata for ${sample}, skipping."
        continue
    fi

    # --- Skip if output VCF already exists ---
    if [ -f "${OUTPUT_DIR}/${sample}/${sample}.hg38.pbsv.vcf" ]; then
        log "[SKIP] ${sample} (${cpc_id}) - VCF exists."
        skip_count=$((skip_count + 1))
        continue
    fi

    # --- Generate SLURM script ---
    local script_file="${SCRIPT_DIR}/${sample}.sh"
    local sample_outdir="${OUTPUT_DIR}/${sample}"
    local input_bam="${INPUT_DIR}/${sample}/${sample}.hg38.sorted.bam"
    local sig_file="${sample_outdir}/${sample}.hg38.svsig.gz"
    local vcf_file="${sample_outdir}/${sample}.hg38.pbsv.vcf"

    cat > "${script_file}" << SCRIPT_EOF
#!/bin/bash
#SBATCH --job-name=${sample}
#SBATCH --partition=${SLURM_PARTITION}
#SBATCH --output=${LOG_DIR}/${sample}.std
#SBATCH --error=${LOG_DIR}/${sample}.err
#SBATCH --qos=${SLURM_QOS}
#SBATCH --mincpus=${SLURM_CPUS}
#SBATCH --mem=${SLURM_MEM}

set -euo pipefail

# Activate environment
source "\$(dirname "\$(which conda)")/../etc/profile.d/conda.sh" 2>/dev/null || true
conda activate ${CONDA_ENV} 2>/dev/null || source activate ${CONDA_ENV} 2>/dev/null || true

mkdir -p "${sample_outdir}"

# ---- Step 1: Discover SV signatures ----
echo "[\$(date)] Running pbsv discover for ${cpc_id}..."

pbsv discover \
    "${input_bam}" \
    "${sig_file}" \
    --tandem-repeats "${TRF_BED}" \
    --sample "${cpc_id}"

echo "[\$(date)] pbsv discover done."

# ---- Step 2: Call variants ----
echo "[\$(date)] Running pbsv call for ${cpc_id}..."

pbsv call \
    -j ${PBSV_THREADS} \
    "${REF_FA}" \
    "${sig_file}" \
    "${vcf_file}"

echo "[\$(date)] pbsv done for ${cpc_id}."
SCRIPT_EOF

    chmod +x "${script_file}"

    # --- Submit job ---
    log "[SUBMIT] ${sample} (CPC: ${cpc_id})"
    sbatch "${script_file}"

    sample_count=$((sample_count + 1))
done

log "=== Done: ${sample_count} submitted, ${skip_count} skipped ==="

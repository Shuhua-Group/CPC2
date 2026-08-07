#!/bin/bash
# ============================================================
# Sniffles2 SV Calling Pipeline (SLURM Job Generator)
# ============================================================
# Generates and submits per-sample SLURM jobs for Sniffles2.
# Runs on both hg38 and chm13 alignments.
#
# Usage: bash sniffles_pipeline.sh

set -euo pipefail

# ============================================================
# Configuration
# ============================================================

# --- Directory paths ---
INPUT_DIR="${INPUT_DIR:-./input}"                      # Input BAM directory
OUTPUT_DIR="${OUTPUT_DIR:-./output}"                   # Per-sample output root
SCRIPT_DIR="${SCRIPT_DIR:-./script}"                   # Generated SLURM script dir
LOG_DIR="${LOG_DIR:-./log}"                            # SLURM log dir

# --- Reference files (hg38) ---
REF_HG38="${REF_HG38:-./ref/hg38/GCA_000001405.15_GRCh38_no_alt_analysis_set.fa}"
TRF_HG38="${TRF_HG38:-./ref/hg38/human_GRCh38_no_alt_analysis_set.trf.bed}"

# --- Reference files (chm13) ---
REF_CHM13="${REF_CHM13:-./ref/chm13/chm13v2.0.fa}"
TRF_CHM13="${TRF_CHM13:-./ref/chm13/human_chm13v2.0_maskedY_rCRS.trf.bed}"

# --- Software ---
CONDA_ENV="${CONDA_ENV:-sniffles}"

# --- Metadata ---
META_FILE="${META_FILE:-./metadata/ID.list}"
META_COL="${META_COL:-4}"

# --- SLURM defaults ---
SLURM_PARTITION="${SLURM_PARTITION:-batch}"
SLURM_CPUS="${SLURM_CPUS:-4}"
SLURM_MEM="${SLURM_MEM:-16G}"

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

log "=== Sniffles2 Pipeline Generator ==="

mkdir -p "${OUTPUT_DIR}" "${SCRIPT_DIR}" "${LOG_DIR}"

sample_cmd="ls ${INPUT_DIR}"
if [ -n "${SAMPLE_FILTER}" ]; then
    sample_cmd="${sample_cmd} | grep '${SAMPLE_FILTER}'"
fi

sample_count=0
skip_count=0

for sample in $(eval "${sample_cmd}"); do
    cpc_id=$(get_meta "${sample}" "${META_COL}")

    if [ -z "${cpc_id}" ]; then
        log "WARNING: No metadata for ${sample}, skipping."
        continue
    fi

    local bam_hg38="${INPUT_DIR}/${sample}/${sample}.hg38.sorted.bam"
    local bam_chm13="${INPUT_DIR}/${sample}/${sample}.chm13.sorted.bam"

    # --- Skip if inputs missing or output exists ---
    if [ ! -f "${bam_hg38}.bai" ] || [ ! -f "${bam_chm13}.bai" ]; then
        log "[SKIP] ${sample} - BAM/BAI missing."
        skip_count=$((skip_count + 1))
        continue
    fi

    if [ -f "${OUTPUT_DIR}/${sample}/${sample}.hg38.sniffles.vcf.gz" ]; then
        log "[SKIP] ${sample} (${cpc_id}) - VCF exists."
        skip_count=$((skip_count + 1))
        continue
    fi

    # --- Generate SLURM script ---
    local script_file="${SCRIPT_DIR}/${sample}.sh"
    local sample_outdir="${OUTPUT_DIR}/${sample}"

    cat > "${script_file}" << SCRIPT_EOF
#!/bin/bash
#SBATCH --job-name=${sample}
#SBATCH --partition=${SLURM_PARTITION}
#SBATCH --output=${LOG_DIR}/${sample}.std
#SBATCH --error=${LOG_DIR}/${sample}.err
#SBATCH --mincpus=${SLURM_CPUS}
#SBATCH --mem=${SLURM_MEM}

set -euo pipefail

source "\$(dirname "\$(which conda)")/../etc/profile.d/conda.sh" 2>/dev/null || true
conda activate ${CONDA_ENV} 2>/dev/null || source activate ${CONDA_ENV} 2>/dev/null || true

mkdir -p "${sample_outdir}"

# ---- hg38 ----
echo "[\$(date)] Running Sniffles2 (hg38) for ${cpc_id}..."

sniffles \
    --input "${bam_hg38}" \
    --reference "${REF_HG38}" \
    --tandem-repeats "${TRF_HG38}" \
    --vcf "${sample_outdir}/${sample}.hg38.sniffles.vcf.gz" \
    --snf "${sample_outdir}/${sample}.hg38.sniffles.snf"

echo "[\$(date)] Sniffles2 (hg38) done."

# ---- chm13 ----
echo "[\$(date)] Running Sniffles2 (chm13) for ${cpc_id}..."

sniffles \
    --input "${bam_chm13}" \
    --reference "${REF_CHM13}" \
    --tandem-repeats "${TRF_CHM13}" \
    --vcf "${sample_outdir}/${sample}.chm13.sniffles.vcf.gz" \
    --snf "${sample_outdir}/${sample}.chm13.sniffles.snf"

echo "[\$(date)] Sniffles2 (chm13) done."
SCRIPT_EOF

    chmod +x "${script_file}"

    log "[SUBMIT] ${sample} (CPC: ${cpc_id})"
    sbatch "${script_file}"
    sample_count=$((sample_count + 1))
done

log "=== Done: ${sample_count} submitted, ${skip_count} skipped ==="

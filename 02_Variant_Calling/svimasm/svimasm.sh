#!/bin/bash
# ============================================================
# SVIM-asm SV Calling Pipeline (SLURM Job Generator)
# ============================================================
# Generates and submits per-sample SLURM jobs for SVIM-asm:
#   1. Minimap2 alignment of assembled contigs to CHM13
#   2. SVIM-asm: diploid + haploid (hap1, hap2) SV calling
#
# Usage: bash svimasm_pipeline.sh

set -euo pipefail

# ============================================================
# Configuration
# ============================================================

# --- Directory paths ---
INPUT_DIR="${INPUT_DIR:-./input}"                      # Assembled contig FASTA dir
OUTPUT_DIR="${OUTPUT_DIR:-./output}"                   # Per-sample output root
SCRIPT_DIR="${SCRIPT_DIR:-./script}"                   # Generated SLURM script dir
LOG_DIR="${LOG_DIR:-./log}"                            # SLURM log dir

# --- Reference ---
REF_CHM13="${REF_CHM13:-./ref/chm13/chm13v2.0.fa}"

# --- Software ---
MINIMAP2_BIN="${MINIMAP2_BIN:-minimap2}"
CONDA_ENV="${CONDA_ENV:-svimasm}"
TMPDIR="${TMPDIR:-/tmp}"

# --- Parameters ---
THREADS="${THREADS:-16}"
SLURM_CPUS="${SLURM_CPUS:-16}"
SLURM_MEM="${SLURM_MEM:-32G}"

# --- Metadata ---
META_FILE="${META_FILE:-./metadata/ID.list}"
META_COL="${META_COL:-4}"

# --- SLURM defaults ---
SLURM_PARTITION="${SLURM_PARTITION:-batch}"
SLURM_QOS="${SLURM_QOS:-high}"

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

log "=== SVIM-asm Pipeline Generator ==="

mkdir -p "${OUTPUT_DIR}" "${SCRIPT_DIR}" "${LOG_DIR}"

sample_cmd="ls ${INPUT_DIR}"
if [ -n "${SAMPLE_FILTER}" ]; then
    sample_cmd="${sample_cmd} | grep '${SAMPLE_FILTER}'"
fi

sample_count=0

for sample in $(eval "${sample_cmd}"); do
    # Extract base sample ID (before "+")
    local berry_id
    berry_id=$(echo "${sample}" | cut -d "+" -f 1)

    cpc_id=$(get_meta "${berry_id}" "${META_COL}")

    if [ -z "${cpc_id}" ]; then
        log "WARNING: No metadata for ${sample} (berry: ${berry_id}), skipping."
        continue
    fi

    # --- Generate SLURM script ---
    local script_file="${SCRIPT_DIR}/${cpc_id}.sh"
    local cpc_outdir="${OUTPUT_DIR}/${cpc_id}"
    local hap1_fa="${INPUT_DIR}/${sample}/${cpc_id}.1.fa"
    local hap2_fa="${INPUT_DIR}/${sample}/${cpc_id}.2.fa"

    cat > "${script_file}" << SCRIPT_EOF
#!/bin/bash
#SBATCH --job-name=svim.${cpc_id}
#SBATCH --partition=${SLURM_PARTITION}
#SBATCH --output=${LOG_DIR}/${cpc_id}.std
#SBATCH --error=${LOG_DIR}/${cpc_id}.err
#SBATCH --qos=${SLURM_QOS}
#SBATCH --mincpus=${SLURM_CPUS}
#SBATCH --mem=${SLURM_MEM}

set -euo pipefail

export TMPDIR=${TMPDIR}

source "\$(dirname "\$(which conda)")/../etc/profile.d/conda.sh" 2>/dev/null || true
conda activate ${CONDA_ENV} 2>/dev/null || source activate ${CONDA_ENV} 2>/dev/null || true

mkdir -p "${cpc_outdir}"

# ---- Step 1: Minimap2 alignment (hap1) ----
echo "[\$(date)] Aligning hap1 for ${cpc_id}..."

${MINIMAP2_BIN} -ax asm20 --cs -r2k --eqx -t ${THREADS} \
    "${REF_CHM13}" \
    "${hap1_fa}" \
    > "${cpc_outdir}/${cpc_id}.hap1.chm13.bam"

samtools sort -@ ${THREADS} \
    -o "${cpc_outdir}/${cpc_id}.hap1.chm13.sorted.bam" \
    "${cpc_outdir}/${cpc_id}.hap1.chm13.bam"

samtools index "${cpc_outdir}/${cpc_id}.hap1.chm13.sorted.bam"
rm -f "${cpc_outdir}/${cpc_id}.hap1.chm13.bam"

echo "[\$(date)] hap1 alignment done."

# ---- Step 2: Minimap2 alignment (hap2) ----
echo "[\$(date)] Aligning hap2 for ${cpc_id}..."

${MINIMAP2_BIN} -ax asm20 --cs -r2k --eqx -t ${THREADS} \
    "${REF_CHM13}" \
    "${hap2_fa}" \
    > "${cpc_outdir}/${cpc_id}.hap2.chm13.bam"

samtools sort -@ ${THREADS} \
    -o "${cpc_outdir}/${cpc_id}.hap2.chm13.sorted.bam" \
    "${cpc_outdir}/${cpc_id}.hap2.chm13.bam"

samtools index "${cpc_outdir}/${cpc_id}.hap2.chm13.sorted.bam"
rm -f "${cpc_outdir}/${cpc_id}.hap2.chm13.bam"

echo "[\$(date)] hap2 alignment done."

# ---- Step 3: SVIM-asm diploid ----
echo "[\$(date)] Running SVIM-asm diploid for ${cpc_id}..."

svim-asm diploid \
    "${cpc_outdir}/SVIM-asm-dip" \
    "${cpc_outdir}/${cpc_id}.hap1.chm13.sorted.bam" \
    "${cpc_outdir}/${cpc_id}.hap2.chm13.sorted.bam" \
    "${REF_CHM13}"

# ---- Step 4: SVIM-asm haploid (hap1) ----
echo "[\$(date)] Running SVIM-asm haploid (hap1) for ${cpc_id}..."

svim-asm haploid \
    "${cpc_outdir}/SVIM-asm-hap1" \
    "${cpc_outdir}/${cpc_id}.hap1.chm13.sorted.bam" \
    "${REF_CHM13}"

# ---- Step 5: SVIM-asm haploid (hap2) ----
echo "[\$(date)] Running SVIM-asm haploid (hap2) for ${cpc_id}..."

svim-asm haploid \
    "${cpc_outdir}/SVIM-asm-hap2" \
    "${cpc_outdir}/${cpc_id}.hap2.chm13.sorted.bam" \
    "${REF_CHM13}"

echo "[\$(date)] SVIM-asm done for ${cpc_id}."
SCRIPT_EOF

    chmod +x "${script_file}"

    log "[SUBMIT] ${sample} (CPC: ${cpc_id})"
    sbatch "${script_file}"
    sample_count=$((sample_count + 1))
done

log "=== Done: ${sample_count} submitted ==="

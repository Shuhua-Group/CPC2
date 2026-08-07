#!/bin/bash
# ============================================================
# DeepVariant + HiPhase Pipeline (SLURM Job Generator)
# ============================================================
# Generates and submits per-sample SLURM jobs for:
#   1. DeepVariant (PacBio model) variant calling
#   2. HiPhase phasing & haplotagging
#   3. VCF tabix indexing
#
# Sex-aware: Female (XX) -> standard calling
#            Male (XY) -> --haploid_contigs=chrX,chrY + PAR BED
#
# Usage: bash deepvariant_pipeline.sh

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
PAR_BED="${PAR_BED:-./ref/GRCh38_PAR.bed}"

# --- Software ---
SINGULARITY_DV="${SINGULARITY_DV:-./singularity/deepvariant-1.6.1.sif}"
SINGULARITY_BIN="${SINGULARITY_BIN:-singularity}"
CONDA_ENV="${CONDA_ENV:-pacbio}"
TMPDIR="${TMPDIR:-/tmp}"

# --- Metadata ---
META_FILE="${META_FILE:-./metadata/ID.list}"           # Tab-separated metadata

# --- SLURM defaults ---
SLURM_PARTITION="${SLURM_PARTITION:-batch}"
SLURM_QOS="${SLURM_QOS:-high}"
SLURM_CPUS="${SLURM_CPUS:-16}"
SLURM_MEM="${SLURM_MEM:-250G}"

# --- Sample filter (grep pattern, set empty for all) ---
SAMPLE_FILTER="${SAMPLE_FILTER:-}"
SAMPLE_EXCLUDE="${SAMPLE_EXCLUDE:-}"

# ============================================================
# Helper functions
# ============================================================

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"; }

# Look up metadata column by sample ID
get_meta() {
    local sample="$1"
    local col="$2"
    grep "${sample}" "${META_FILE}" | cut -f "${col}" | head -1
}

# ============================================================
# Main
# ============================================================

mkdir -p "${OUTPUT_DIR}" "${SCRIPT_DIR}" "${LOG_DIR}"

# Build sample list
sample_cmd="ls ${INPUT_DIR}"
if [ -n "${SAMPLE_FILTER}" ]; then
    sample_cmd="${sample_cmd} | grep '${SAMPLE_FILTER}'"
fi
if [ -n "${SAMPLE_EXCLUDE}" ]; then
    sample_cmd="${sample_cmd} | grep -v '${SAMPLE_EXCLUDE}'"
fi

sample_count=0
skip_count=0

for sample in $(eval "${sample_cmd}"); do
    # --- Metadata lookup ---
    cpc_id=$(get_meta "${sample}" 5)
    kara=$(get_meta "${sample}" 9)

    if [ -z "${cpc_id}" ]; then
        log "WARNING: No metadata for ${sample}, skipping."
        continue
    fi

    # --- Skip if phased VCF already exists ---
    if [ -f "${OUTPUT_DIR}/${cpc_id}/${cpc_id}.hg38.phased.vcf.gz" ]; then
        log "[SKIP] ${sample} (${cpc_id}) - phased VCF exists."
        skip_count=$((skip_count + 1))
        continue
    fi

    # --- Determine sex-specific DeepVariant args ---
    local dv_extra_args=""
    if [ "${kara}" != "XX" ]; then
        # Male (XY): haploid sex chromosomes + PAR regions
        dv_extra_args="--haploid_contigs=chrX,chrY --par_regions_bed=${PAR_BED}"
    fi
    # Female (XX): no extra args needed

    # --- Generate SLURM script ---
    local script_file="${SCRIPT_DIR}/${sample}.sh"
    local cpc_outdir="${OUTPUT_DIR}/${cpc_id}"

    cat > "${script_file}" << 'SCRIPT_EOF'
#!/bin/bash

set -euo pipefail

# Activate environment
source "$(dirname "$(which conda)")/../etc/profile.d/conda.sh" 2>/dev/null || true
conda activate __CONDA_ENV__ 2>/dev/null || source activate __CONDA_ENV__ 2>/dev/null || true

export TMPDIR=__TMPDIR__

INPUT_BAM="__INPUT_DIR__/__SAMPLE__/__SAMPLE__.hg38.sorted.bam"
CPC_OUTDIR="__CPC_OUTDIR__"
CPC_ID="__CPC_ID__"

mkdir -p "${CPC_OUTDIR}"

# ---- Step 1: DeepVariant ----
if [ ! -s "${CPC_OUTDIR}/${CPC_ID}.hg38.deepvariant.vcf.gz" ]; then
    echo "[$(date)] Running DeepVariant for ${CPC_ID}..."

    __SINGULARITY_BIN__ exec \
        __SINGULARITY_DV__ \
        /opt/deepvariant/bin/run_deepvariant \
        --model_type PACBIO \
        --ref __REF_FA__ \
        --reads "${INPUT_BAM}" \
        --sample_name "${CPC_ID}" \
        --output_vcf "${CPC_OUTDIR}/${CPC_ID}.hg38.deepvariant.vcf.gz" \
        --output_gvcf "${CPC_OUTDIR}/${CPC_ID}.hg38.deepvariant.gvcf.gz" \
        --num_shards=__CPUS__ \
        __DV_EXTRA_ARGS__

    echo "[$(date)] DeepVariant done."
else
    echo "[$(date)] DeepVariant VCF exists, skipping."
fi

# ---- Step 2: HiPhase ----
HAPLOTAG_BAM="${CPC_OUTDIR}/${CPC_ID}.hg38.sorted.haplotagged.bam"

if [ ! -s "${HAPLOTAG_BAM}.bai" ]; then
    echo "[$(date)] Running HiPhase for ${CPC_ID}..."

    hiphase -t __CPUS__ \
        --ignore-read-groups \
        --bam "${INPUT_BAM}" \
        --reference __REF_FA__ \
        --vcf "${CPC_OUTDIR}/${CPC_ID}.hg38.deepvariant.vcf.gz" \
        --output-vcf "${CPC_OUTDIR}/${CPC_ID}.hg38.phased.vcf.gz" \
        --output-bam "${HAPLOTAG_BAM}" \
        --haplotag-file "${CPC_OUTDIR}/${CPC_ID}.haptag" \
        --summary-file "${CPC_OUTDIR}/${CPC_ID}.summary.tsv" \
        --stats-file "${CPC_OUTDIR}/${CPC_ID}.stats.csv" \
        --blocks-file "${CPC_OUTDIR}/${CPC_ID}.blocks.tsv"

    echo "[$(date)] HiPhase done."
else
    echo "[$(date)] Haplotagged BAM exists, skipping HiPhase."
fi

# ---- Step 3: Indexing ----
if [ ! -s "${HAPLOTAG_BAM}.bai" ]; then
    samtools index -@ __CPUS__ "${HAPLOTAG_BAM}"
fi

if [ ! -s "${CPC_OUTDIR}/${CPC_ID}.hg38.phased.vcf.gz.tbi" ]; then
    tabix -p vcf "${CPC_OUTDIR}/${CPC_ID}.hg38.phased.vcf.gz"
fi

echo "[$(date)] Pipeline complete for ${CPC_ID}."
SCRIPT_EOF

    # --- Substitute placeholders ---
    sed -i '' \
        -e "s|__JOBNAME__|p.${sample}|g" \
        -e "s|__PARTITION__|${SLURM_PARTITION}|g" \
        -e "s|__LOGDIR__|${LOG_DIR}|g" \
        -e "s|__SAMPLE__|${sample}|g" \
        -e "s|__QOS__|${SLURM_QOS}|g" \
        -e "s|__CPUS__|${SLURM_CPUS}|g" \
        -e "s|__MEM__|${SLURM_MEM}|g" \
        -e "s|__CONDA_ENV__|${CONDA_ENV}|g" \
        -e "s|__TMPDIR__|${TMPDIR}|g" \
        -e "s|__INPUT_DIR__|${INPUT_DIR}|g" \
        -e "s|__CPC_OUTDIR__|${cpc_outdir}|g" \
        -e "s|__CPC_ID__|${cpc_id}|g" \
        -e "s|__SINGULARITY_BIN__|${SINGULARITY_BIN}|g" \
        -e "s|__SINGULARITY_DV__|${SINGULARITY_DV}|g" \
        -e "s|__REF_FA__|${REF_FA}|g" \
        -e "s|__DV_EXTRA_ARGS__|${dv_extra_args}|g" \
        "${script_file}"

    chmod +x "${script_file}"

    # --- Append external stat script (if exists) ---
    if [ -f "stat_example.sh" ]; then
        sed "s/example/${cpc_id}/g" stat_example.sh >> "${script_file}"
    fi

    # --- Submit job ---
    log "[SUBMIT] ${sample} (CPC: ${cpc_id}, sex: ${kara})"
    sbatch "${script_file}"

    sample_count=$((sample_count + 1))
done

log "=== Done: ${sample_count} submitted, ${skip_count} skipped ==="

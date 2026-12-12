#!/usr/bin/env bash
# =============================================================================
# Pangenome-based NGS Genotyping (trio cohort)
# =============================================================================
# For each trio (child, father, mother) in the tab-separated trio table:
#   1. Build a KMC k-mer set from paired-end FASTQ files.
#   2. Sample haplotypes from a minigraph-cactus GBZ graph with vg.
#   3. Deconstruct the sampled graph to a VCF and prepare PanGenie input.
#   4. Genotype structural variants with PanGenie against CHM13.
#
# A SLURM job script is written to:
#   ${OUT_DIR}/<population>/<sample>/run.sh
# Jobs are NOT submitted by default; set SUBMIT_JOBS=true to submit via sbatch.
#
# Usage:
#   ./NGS_genotyping.sh                     # generate job scripts only
#   SUBMIT_JOBS=true ./NGS_genotyping.sh    # generate and submit jobs
#   ./NGS_genotyping.sh --help
#
# Trio table format (tab-separated, no header):
#   child<TAB>father<TAB>mother<TAB>population
#
# All paths and parameters can be overridden with environment variables.
#
# Dependencies: vg, PanGenie, KMC (kmc), bcftools, bgzip, gzip/zcat, sed, sbatch
#
# =============================================================================

set -euo pipefail

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"; }

if [[ "${1:-}" == "-h" || "${1:-}" == "--help" ]]; then
    awk 'NR == 1 {next} /^#/ {sub(/^# ?/, ""); print; next} /^$/ {next} {exit}' "$0"
    exit 0
fi

# ============================================================
# Configuration
# ============================================================

# --- Input data ---
TRIO_LIST="${TRIO_LIST:-./trio.pop.list}"   # TSV: child, father, mother, population
FQ_DIR="${FQ_DIR:-./fastq}"                 # <sample>_1.fastq.gz / <sample>_2.fastq.gz

# --- Output / temporary ---
OUT_DIR="${OUT_DIR:-./output}"
KFF_DIR="${KFF_DIR:-./kff_tmp}"             # KMC k-mer sets
TMP_DIR="${TMP_DIR:-./tmp}"                 # Per-sample temporary directory

# --- Graph & reference ---
GRAPH_GBZ="${GRAPH_GBZ:-./graph/pangenome.gbz}"
GRAPH_HAPL="${GRAPH_HAPL:-./graph/pangenome.hapl}"
REF_FA="${REF_FA:-./ref/chm13v2.0.rmchrM.fa}"

# --- Software ---
VG_BIN="${VG_BIN:-vg}"
PANGENIE_BIN="${PANGENIE_BIN:-PanGenie}"
KMC_ENV="${KMC_ENV:-kmc_env}"               # Conda environment providing kmc

# --- Parameters ---
THREADS="${THREADS:-32}"
K_SIZE="${K_SIZE:-29}"
KMC_MEM="${KMC_MEM:-75}"                    # GB for kmc -m
CHROMS="${CHROMS:-chr1,chr2,chr3,chr4,chr5,chr6,chr7,chr8,chr9,chr10,chr11,chr12,chr13,chr14,chr15,chr16,chr17,chr18,chr19,chr20,chr21,chr22,chrX,chrY}"

# --- SLURM ---
SLURM_PARTITION="${SLURM_PARTITION:-batch}"
SLURM_CPUS="${SLURM_CPUS:-${THREADS}}"
SLURM_MEM="${SLURM_MEM:-120G}"
SUBMIT_JOBS="${SUBMIT_JOBS:-false}"

# ============================================================
# Main
# ============================================================

if [[ ! -f "$TRIO_LIST" ]]; then
    log "ERROR: trio table not found: $TRIO_LIST"
    exit 1
fi

mkdir -p "$OUT_DIR" "$KFF_DIR" "$TMP_DIR"

generated=0
while IFS=$'\t' read -r child pat mat pop || [[ -n "${child:-}" ]]; do
    pop="${pop:-}"
    if [[ -z "$child" || "$child" == \#* ]]; then
        continue
    fi
    if [[ -z "$pat" || -z "$mat" || -z "$pop" ]]; then
        log "WARN: skipping malformed line: ${child}\t${pat}\t${mat}\t${pop}"
        continue
    fi
    pop="${pop%$'\r'}"                      # tolerate CRLF line endings

    for sample in "$child" "$pat" "$mat"; do
        sample_outdir="${OUT_DIR}/${pop}/${sample}"
        sample_tmp="${TMP_DIR}/${sample}"
        sample_kff_dir="${KFF_DIR}/${pop}"
        script_file="${sample_outdir}/run.sh"

        mkdir -p "$sample_tmp" "$sample_outdir" "$sample_kff_dir"

        printf '%s\n%s\n' \
            "${FQ_DIR}/${sample}_1.fastq.gz" \
            "${FQ_DIR}/${sample}_2.fastq.gz" \
            > "${sample_kff_dir}/${sample}.file.list"

        cat > "$script_file" << SCRIPT_EOF
#!/usr/bin/env bash
#SBATCH --job-name=${sample}
#SBATCH --partition=${SLURM_PARTITION}
#SBATCH --output=${sample_outdir}/${sample}.slurm.out
#SBATCH --error=${sample_outdir}/${sample}.slurm.err
#SBATCH --mincpus=${SLURM_CPUS}
#SBATCH --mem=${SLURM_MEM}

set -euo pipefail

export TMPDIR="${sample_tmp}"

# --- k-mer counting (skip if the k-mer set already exists) ---
if [[ ! -f "${sample_kff_dir}/${sample}.kff" ]]; then
    source "\$(dirname "\$(which conda)")/../etc/profile.d/conda.sh" 2>/dev/null || true
    conda activate ${KMC_ENV} 2>/dev/null || source activate ${KMC_ENV} 2>/dev/null || true
    kmc -k${K_SIZE} -m${KMC_MEM} -okff -t${THREADS} -hp \\
        @"${sample_kff_dir}/${sample}.file.list" \\
        "${sample_kff_dir}/${sample}" \\
        "${sample_tmp}"
fi

# --- Sample haplotypes from the pangenome graph ---
"${VG_BIN}" haplotypes -v 2 -t "${THREADS}" --include-reference --diploid-sampling \\
    -i "${GRAPH_HAPL}" \\
    -k "${sample_kff_dir}/${sample}.kff" \\
    -g "${sample_outdir}/${sample}.gbz" \\
    "${GRAPH_GBZ}"

# --- Deconstruct graph and prepare PanGenie input VCF ---
"${VG_BIN}" deconstruct -t "${THREADS}" -P CHM13 "${sample_outdir}/${sample}.gbz" \\
    | sed 's/CHM13#0#//g' \\
    | bgzip --threads "${THREADS}" > "${sample_outdir}/${sample}.CHM13.vcf.gz"
bcftools index --threads "${THREADS}" "${sample_outdir}/${sample}.CHM13.vcf.gz"
bcftools view --threads "${THREADS}" \\
    -r "${CHROMS}" \\
    -s ^GRCh38 -a -c1 --force-samples \\
    "${sample_outdir}/${sample}.CHM13.vcf.gz" \\
    > "${sample_outdir}/${sample}.CHM13.pangenie_input.vcf"

# --- Genotype with PanGenie ---
"${PANGENIE_BIN}" \\
    -i <(zcat "${FQ_DIR}/${sample}_1.fastq.gz" "${FQ_DIR}/${sample}_2.fastq.gz") \\
    -r "${REF_FA}" \\
    -s "${sample}" -t "${THREADS}" -j "${THREADS}" \\
    -v "${sample_outdir}/${sample}.CHM13.pangenie_input.vcf" \\
    -o "${sample_outdir}/${sample}.CHM13.pangenie_out"

rm -f "${sample_outdir}/${sample}.CHM13.pangenie_out_histogram.histo" \\
      "${sample_outdir}/${sample}.CHM13.pangenie_out_path_segments.fasta"
SCRIPT_EOF

        chmod +x "$script_file"
        generated=$((generated + 1))

        if [[ "$SUBMIT_JOBS" == true ]]; then
            log "SUBMIT  ${sample} (${pop}): ${script_file}"
            sbatch "$script_file"
        else
            log "WRITTEN ${sample} (${pop}): ${script_file}"
        fi
    done
done < "$TRIO_LIST"

log "Done: ${generated} job scripts generated under ${OUT_DIR}"
if [[ "$SUBMIT_JOBS" != true ]]; then
    log "Set SUBMIT_JOBS=true to submit them with sbatch."
fi

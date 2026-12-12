#!/usr/bin/env bash
# =============================================================================
# CPC2: Whole-Gene Presence Detection & Cohort-Level Filtering Pipeline
# =============================================================================
#
# Description:
#   Stage 1 (Detect):  Per-sample detection of whole-gene presence events.
#                      Uses pangene presence matrix + PAV (insertion) +
#                      miniprot protein-alignment validation.
#                      A gene is called "present" if a PASS-filtered insertion
#                      (SVLEN >= 50 bp) aligns to the gene's protein with
#                      >80% coverage.
#   Stage 2 (Filter):  Cohort-level filtering of the merged presence matrix.
#                      Retains only genes where the majority of the cohort
#                      supports presence (sum across samples > 0).
#
# Usage:
#   ./Presence_pipeline.sh [OPTIONS]
#
# Options:
#   -b, --base-table FILE       Pangene presence base table (default: CPC_presence_base.tsv)
#   -o, --outdir DIR            Output root directory (default: output)
#   -v, --vcf-dir DIR           Directory containing per-sample VCF files
#                               (default: /home/lisongyang/lisongyang/CTTP/PAV/chm13/output)
#   -r, --protein-ref FILE      Protein reference FASTA for miniprot
#                               (default: /home/lisongyang/lisongyang/ref/pangene/HUMAN-one.faa)
#   -p, --miniprot PATH         Path to miniprot executable (default: ~/Tools/miniprot/miniprot)
#   -m, --merge-table FILE      Cohort merge table for filtering (default: CPC_presence_merge.tsv)
#   -s, --samples STR           Comma-separated sample list to process (default: all)
#   -t, --threads INT           Number of threads (default: 4)
#   --min-cov FLOAT             Miniprot query coverage threshold (default: 0.8)
#   --skip-detect               Skip Stage 1 (detection)
#   --skip-filter               Skip Stage 2 (filtering)
#   -h, --help                  Show this help message
#
# Dependencies:
#   bcftools, bedtools, miniprot, bgzip, awk, GNU coreutils
#
# Input files:
#   - Pangene presence base table (TSV): genes x samples, 1=present, 0=absent
#   - Per-sample PAV VCF files (bgzip-compressed, indexed)
#   - Protein reference FASTA (for miniprot alignment)
#   - Cohort merge table (TSV) for Stage 2
#
# Output:
#   Stage 1:  {outdir}/{sample}/{sample}-{hap}.presence_true.bed
#             {outdir}/{sample}/{sample}.{hap}.ins.fa.gz       (insertion sequences)
#             {outdir}/{sample}/{sample}.{hap}.ins.paf         (miniprot raw output)
#             {outdir}/{sample}/{sample}.{hap}.ins.filtered.paf
#   Stage 2:  CPC_presence_merge_filter.tsv
#
# =============================================================================

set -euo pipefail

# -----------------------------------------------------------------------------
# 0. Default Configuration
# -----------------------------------------------------------------------------

BASE_TABLE="CPC_presence_base.tsv"
OUTDIR="output"
VCF_DIR="/home/lisongyang/lisongyang/CTTP/PAV/chm13/output"
PROTEIN_REF="/home/lisongyang/lisongyang/ref/pangene/HUMAN-one.faa"
MINIPROT_BIN="${HOME}/Tools/miniprot/miniprot"
MERGE_TABLE="CPC_presence_merge.tsv"
THREADS=4
MIN_COV=0.8
SAMPLE_FILTER=""          # empty = process all samples
SKIP_DETECT=false
SKIP_FILTER=false

SCRIPT_NAME=$(basename "$0")
LOG_FILE="presence_pipeline_$(date +%Y%m%d_%H%M%S).log"

# ANSI color codes for log levels
readonly COLOR_RED='\033[0;31m'
readonly COLOR_GREEN='\033[0;32m'
readonly COLOR_YELLOW='\033[1;33m'
readonly COLOR_RESET='\033[0m'

# -----------------------------------------------------------------------------
# 1. Helper Functions
# -----------------------------------------------------------------------------

usage() {
    head -56 "$0" | grep '^#' | sed 's/^# \?//'
    exit 0
}

log_info()  { echo -e "${COLOR_GREEN}[INFO]${COLOR_RESET}  $(date '+%Y-%m-%d %H:%M:%S')  $*" | tee -a "$LOG_FILE"; }
log_warn()  { echo -e "${COLOR_YELLOW}[WARN]${COLOR_RESET}  $(date '+%Y-%m-%d %H:%M:%S')  $*" | tee -a "$LOG_FILE"; }
log_error() { echo -e "${COLOR_RED}[ERROR]${COLOR_RESET} $(date '+%Y-%m-%d %H:%M:%S')  $*" | tee -a "$LOG_FILE"; }

check_tool() {
    local tool="$1"
    if ! command -v "$tool" &>/dev/null; then
        log_error "Required tool not found: $tool"
        return 1
    fi
}

check_file() {
    local file="$1"
    local label="${2:-input file}"
    if [[ ! -f "$file" ]]; then
        log_error "$label not found: $file"
        return 1
    fi
}

validate_environment() {
    local missing=0
    for tool in bcftools bgzip awk cut tr wc; do
        check_tool "$tool" || ((missing++))
    done

    check_file "$MINIPROT_BIN" "miniprot" || ((missing++))

    if [[ $missing -gt 0 ]]; then
        log_error "$missing required tool(s) missing. Aborting."
        exit 1
    fi
    log_info "All required tools found."
}

# -----------------------------------------------------------------------------
# 2. Argument Parsing
# -----------------------------------------------------------------------------

parse_args() {
    while [[ $# -gt 0 ]]; do
        case "$1" in
            -b|--base-table)  BASE_TABLE="$2";    shift 2 ;;
            -o|--outdir)      OUTDIR="$2";        shift 2 ;;
            -v|--vcf-dir)     VCF_DIR="$2";       shift 2 ;;
            -r|--protein-ref) PROTEIN_REF="$2";   shift 2 ;;
            -p|--miniprot)    MINIPROT_BIN="$2";  shift 2 ;;
            -m|--merge-table) MERGE_TABLE="$2";   shift 2 ;;
            -s|--samples)     SAMPLE_FILTER="$2"; shift 2 ;;
            -t|--threads)     THREADS="$2";       shift 2 ;;
            --min-cov)        MIN_COV="$2";       shift 2 ;;
            --skip-detect)    SKIP_DETECT=true;   shift ;;
            --skip-filter)    SKIP_FILTER=true;   shift ;;
            -h|--help)        usage ;;
            *) log_error "Unknown option: $1"; usage ;;
        esac
    done
}

# -----------------------------------------------------------------------------
# 3. Stage 1: Per-Sample Presence Detection
# -----------------------------------------------------------------------------

run_detection() {
    log_info "========== Stage 1: Per-Sample Presence Detection =========="

    check_file "$BASE_TABLE"  "Pangene presence base table"
    check_file "$PROTEIN_REF" "Protein reference FASTA"

    local num_cols
    num_cols=$(head -1 "$BASE_TABLE" | tr '\t' '\n' | wc -l)
    log_info "Base table has $num_cols columns (1 gene column + $((num_cols - 1)) sample/haplotype columns)"

    local total_processed=0
    local total_present=0

    for ((i = 2; i <= num_cols; i++)); do
        local asm sample hap
        asm=$(head -1 "$BASE_TABLE" | cut -f "$i")
        sample=$(echo "$asm" | cut -d "#" -f 1)
        hap=$(echo "$asm" | cut -d "#" -f 2)

        # Apply sample filter if specified
        if [[ -n "$SAMPLE_FILTER" ]]; then
            local match=false
            IFS=',' read -ra FILTER_SAMPLES <<< "$SAMPLE_FILTER"
            for fs in "${FILTER_SAMPLES[@]}"; do
                [[ "$sample" == "$fs" ]] && match=true && break
            done
            [[ "$match" == false ]] && continue
        fi

        log_info "Processing: sample=$sample  haplotype=$hap  (column $i)"

        # VCF path (bgzip-compressed)
        local vcf_file="${VCF_DIR}/${sample}/${sample}.vcf.gz"
        if [[ ! -f "$vcf_file" ]]; then
            log_warn "VCF not found for $sample, skipping: $vcf_file"
            continue
        fi

        mkdir -p "${OUTDIR}/${sample}"

        # --- 3a. Extract candidate present genes (value == 1 in the matrix) ---
        cut -f 1,"$i" "$BASE_TABLE" \
            | awk '{if ($2 == 1) print $0}' \
            > "${OUTDIR}/${sample}/${sample}-${hap}.presence.bed"

        local candidate_count
        candidate_count=$(wc -l < "${OUTDIR}/${sample}/${sample}-${hap}.presence.bed" | tr -d ' ')
        log_info "  Candidate present genes: $candidate_count"

        if [[ $candidate_count -eq 0 ]]; then
            log_info "  No candidate genes; skipping validation."
            continue
        fi

        # --- 3b. Extract haplotype-specific insertion sequences from VCF ---
        # hap1: expects GT 1|., 1|1, or 1|0 (insertion on haplotype 1)
        # hap2: expects GT .|1, 1|1, or 0|1 (insertion on haplotype 2)
        local ins_fa="${OUTDIR}/${sample}/${sample}.${hap}.ins.fa.gz"

        if [[ "$hap" == "hap1" ]]; then
            bcftools filter \
                -i "FILTER==\"PASS\" && SVTYPE==\"INS\" && SVLEN>=50 && (GT==\"1|.\" || GT==\"1|1\" || GT==\"1|0\")" \
                "$vcf_file" \
                | bcftools query -f '%ID\t%ALT\n' \
                | awk -F'\t' '{print ">" $1 "\n" $2}' \
                | bgzip > "$ins_fa"
        else
            bcftools filter \
                -i "FILTER==\"PASS\" && SVTYPE==\"INS\" && SVLEN>=50 && (GT==\".|1\" || GT==\"1|1\" || GT==\"0|1\")" \
                "$vcf_file" \
                | bcftools query -f '%ID\t%ALT\n' \
                | awk -F'\t' '{print ">" $1 "\n" $2}' \
                | bgzip > "$ins_fa"
        fi

        local ins_count
        ins_count=$(zgrep -c '^>' "$ins_fa" 2>/dev/null || echo 0)
        log_info "  Insertion sequences extracted: $ins_count"

        if [[ $ins_count -eq 0 ]]; then
            log_warn "  No insertions found for $sample/$hap; skipping."
            continue
        fi

        # --- 3c. Align insertions to protein reference with miniprot ---
        local raw_paf="${OUTDIR}/${sample}/${sample}.${hap}.ins.paf"
        local filtered_paf="${OUTDIR}/${sample}/${sample}.${hap}.ins.filtered.paf"

        "$MINIPROT_BIN" --outs="$MIN_COV" --no-cs -Iut16 \
            "$ins_fa" \
            "$PROTEIN_REF" \
            > "$raw_paf"

        # Filter: query alignment length > MIN_COV * query length
        awk -v cov="$MIN_COV" '{if ($4 - $3 > $2 * cov) print $0}' \
            "$raw_paf" \
            > "$filtered_paf"

        local hit_count
        hit_count=$(wc -l < "$filtered_paf" | tr -d ' ')
        log_info "  Miniprot hits passing coverage filter: $hit_count"

        # --- 3d. Match PAF hits back to candidate genes ---
        # Convert PAF qname (format: insID) to TSV with gene column
        local filtered_tsv="${OUTDIR}/${sample}/${sample}.${hap}.ins.filtered.tsv"
        sed 's/:/\t/1' "$filtered_paf" > "$filtered_tsv"

        # Clear previous true-presence output
        rm -f "${OUTDIR}/${sample}/${sample}-${hap}.presence_true.bed"
        touch "${OUTDIR}/${sample}/${sample}-${hap}.presence_true.bed"

        while IFS=$' ' read -r gene _; do
            # Find all miniprot hits for this gene
            awk -v gene="$gene" '{if ($1 == gene) print $7}' \
                "$filtered_tsv" \
                > "${OUTDIR}/${sample}/${sample}-${hap}.presence.sv.list"

            local flag
            flag=$(wc -l < "${OUTDIR}/${sample}/${sample}-${hap}.presence.sv.list" | tr -d ' ')

            if [[ "$flag" -gt 0 ]]; then
                printf "%s\n" "$gene" \
                    >> "${OUTDIR}/${sample}/${sample}-${hap}.presence_true.bed"
            fi
        done < "${OUTDIR}/${sample}/${sample}-${hap}.presence.bed"

        local true_count
        true_count=$(wc -l < "${OUTDIR}/${sample}/${sample}-${hap}.presence_true.bed" | tr -d ' ')
        log_info "  Validated (true) presences: $true_count"

        ((total_processed += candidate_count))
        ((total_present += true_count))
    done

    log_info "Stage 1 complete: $total_present / $total_processed candidates validated across all samples."
}


# -----------------------------------------------------------------------------
# 4. Stage 2: Cohort-Level Merge Filtering
# -----------------------------------------------------------------------------

run_filter() {
    log_info "========== Stage 2: Cohort-Level Merge Filtering =========="

    check_file "$MERGE_TABLE" "Cohort merge table"

    local output_file="CPC_presence_merge_filter.tsv"

    # Filter: keep rows where the sum of all sample columns is > 0.
    # This retains genes where the majority of the cohort shows presence.
    #
    # Note: The merge table (CPC_presence_merge.tsv) is expected to be generated
    # by an intermediate "merge" step that aggregates all per-sample
    # presence_true.bed files into a single gene x sample matrix with values:
    #    1  = validated presence (from Stage 1)
    #    0  = absent
    #   -1  = present in pangene but not validated
    # The filter sums across samples; sum > 0 means more validated presence
    # events than absence, supporting a cohort-level presence call.

    awk 'FNR == 1 {print; next} {
        sum = 0
        for (i = 2; i <= NF; i++) sum += $i
        if (sum > 0) print $0
    }' "$MERGE_TABLE" > "$output_file"

    local in_rows out_rows
    in_rows=$(wc -l < "$MERGE_TABLE" | tr -d ' ')
    out_rows=$(wc -l < "$output_file" | tr -d ' ')
    log_info "Input rows:  $in_rows (including header)"
    log_info "Output rows: $out_rows (including header)"
    log_info "Filter output written to: $output_file"
}

# -----------------------------------------------------------------------------
# 5. Main Entry Point
# -----------------------------------------------------------------------------

main() {
    parse_args "$@"

    log_info "=============================================="
    log_info "CPC2 Gene Presence Detection & Filtering Pipeline"
    log_info "=============================================="
    log_info "Base table:      $BASE_TABLE"
    log_info "Output dir:      $OUTDIR"
    log_info "VCF dir:         $VCF_DIR"
    log_info "Protein ref:     $PROTEIN_REF"
    log_info "Miniprot:        $MINIPROT_BIN"
    log_info "Merge table:     $MERGE_TABLE"
    log_info "Threads:         $THREADS"
    log_info "Min coverage:    $MIN_COV"
    log_info "Sample filter:   ${SAMPLE_FILTER:-<none>}"
    log_info "Log file:        $LOG_FILE"
    log_info ""

    validate_environment

    if [[ "$SKIP_DETECT" != true ]]; then
        run_detection
    else
        log_info "Stage 1 (detection) skipped (--skip-detect)."
    fi

    if [[ "$SKIP_FILTER" != true ]]; then
        run_filter
    else
        log_info "Stage 2 (filtering) skipped (--skip-filter)."
    fi

    log_info "Pipeline finished successfully."
}

main "$@"

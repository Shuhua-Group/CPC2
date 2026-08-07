#!/usr/bin/env bash
# =============================================================================
# CPC2: Whole-Gene Absence Detection & Cohort-Level Filtering Pipeline
# =============================================================================
#
# Description:
#   Stage 1 (Detect):  Per-sample detection of whole-gene absence events.
#                      Uses pangene absence matrix + PAV (deletion) validation.
#                      A gene is called "absent" if validated deletions cover
#                      >80% of the gene body.
#   Stage 2 (Filter):  Cohort-level filtering of the merged absence matrix.
#                      Retains only genes where the majority of the cohort
#                      supports absence (sum across samples < 0).
#
# Usage:
#   ./Absence_pipeline.sh [OPTIONS]
#
# Options:
#   -b, --base-table FILE       Pangene absence base table (default: CPC_absence_base.tsv)
#   -g, --gene-list FILE        Gene coordinate list (default: chm13_autosome_gene.list)
#   -m, --merge-table FILE      Cohort merge table for filtering (default: CPC_absence_merge.tsv)
#   -o, --outdir DIR            Output root directory (default: output)
#   -v, --vcf-dir DIR           Directory containing per-sample VCF files
#                               (default: /home/lisongyang/lisongyang/CTTP/PAV/chm13/output)
#   -s, --samples STR           Comma-separated sample list to process (default: all)
#   -t, --threads INT           Number of threads (default: 4)
#   --skip-detect               Skip Stage 1 (detection)
#   --skip-filter               Skip Stage 2 (filtering)
#   -h, --help                  Show this help message
#
# Dependencies:
#   bcftools, bedtools, awk, GNU coreutils
#
# Input files:
#   - Pangene absence base table (TSV): genes x samples, 0=absent, 1=present
#   - Gene coordinate list: chr start end gene_id
#   - Per-sample PAV VCF files (bgzip-compressed, indexed)
#   - Cohort merge table (TSV) for Stage 2
#
# Output:
#   Stage 1:  {outdir}/{sample}/{sample}-{hap}.absence_true.bed
#   Stage 2:  CPC_absence_merge_filter.tsv
#
# =============================================================================

set -euo pipefail

# -----------------------------------------------------------------------------
# 0. Default Configuration
# -----------------------------------------------------------------------------

BASE_TABLE="CPC_absence_base.tsv"
GENE_LIST="chm13_autosome_gene.list"
MERGE_TABLE="CPC_absence_merge.tsv"
OUTDIR="output"
VCF_DIR="/home/lisongyang/lisongyang/CTTP/PAV/chm13/output"
THREADS=4
SAMPLE_FILTER=""          # empty = process all samples
SKIP_DETECT=false
SKIP_FILTER=false

SCRIPT_NAME=$(basename "$0")
LOG_FILE="absence_pipeline_$(date +%Y%m%d_%H%M%S).log"

# ANSI color codes for log levels
readonly COLOR_RED='\033[0;31m'
readonly COLOR_GREEN='\033[0;32m'
readonly COLOR_YELLOW='\033[1;33m'
readonly COLOR_RESET='\033[0m'

# -----------------------------------------------------------------------------
# 1. Helper Functions
# -----------------------------------------------------------------------------

usage() {
    head -50 "$0" | grep '^#' | sed 's/^# \?//'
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
    for tool in bcftools bedtools awk cut tr wc; do
        check_tool "$tool" || ((missing++))
    done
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
            -b|--base-table)  BASE_TABLE="$2";  shift 2 ;;
            -g|--gene-list)   GENE_LIST="$2";   shift 2 ;;
            -m|--merge-table) MERGE_TABLE="$2"; shift 2 ;;
            -o|--outdir)      OUTDIR="$2";      shift 2 ;;
            -v|--vcf-dir)     VCF_DIR="$2";     shift 2 ;;
            -s|--samples)     SAMPLE_FILTER="$2"; shift 2 ;;
            -t|--threads)     THREADS="$2";     shift 2 ;;
            --skip-detect)    SKIP_DETECT=true;  shift ;;
            --skip-filter)    SKIP_FILTER=true;  shift ;;
            -h|--help)        usage ;;
            *) log_error "Unknown option: $1"; usage ;;
        esac
    done
}

# -----------------------------------------------------------------------------
# 3. Stage 1: Per-Sample Absence Detection
# -----------------------------------------------------------------------------

run_detection() {
    log_info "========== Stage 1: Per-Sample Absence Detection =========="

    check_file "$BASE_TABLE"   "Pangene absence base table"
    check_file "$GENE_LIST"    "Gene coordinate list"

    local num_cols
    num_cols=$(head -1 "$BASE_TABLE" | tr '\t' '\n' | wc -l)
    log_info "Base table has $num_cols columns (1 gene column + $((num_cols - 1)) sample/haplotype columns)"

    local total_processed=0
    local total_absent=0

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

        # VCF path (bgzip-compressed, expects .vcf.gz extension)
        local vcf_file="${VCF_DIR}/${sample}/${sample}.vcf.gz"
        if [[ ! -f "$vcf_file" ]]; then
            log_warn "VCF not found for $sample, skipping: $vcf_file"
            continue
        fi

        # Ensure VCF index exists
        if [[ ! -f "${vcf_file}.tbi" ]] && [[ ! -f "${vcf_file}.csi" ]]; then
            log_info "Indexing VCF: $vcf_file"
            bcftools index -t "$vcf_file" || {
                log_warn "Failed to index VCF for $sample, skipping"
                continue
            }
        fi

        mkdir -p "${OUTDIR}/${sample}"

        # --- 3a. Extract candidate absent genes (value == 0 in the matrix) ---
        cut -f 1,"$i" "$BASE_TABLE" \
            | awk '{if ($2 == 0) print $0}' \
            > "${OUTDIR}/${sample}/${sample}-${hap}.absence.bed"

        local candidate_count
        candidate_count=$(wc -l < "${OUTDIR}/${sample}/${sample}-${hap}.absence.bed" | tr -d ' ')
        log_info "  Candidate absent genes: $candidate_count"

        if [[ $candidate_count -eq 0 ]]; then
            log_info "  No candidate genes; skipping validation."
            continue
        fi

        # --- 3b. Annotate candidates with genomic coordinates ---
        awk 'NR==FNR {a[$1]=1; next} FNR==1 {next} $4 in a' \
            "${OUTDIR}/${sample}/${sample}-${hap}.absence.bed" \
            "$GENE_LIST" \
            > "${OUTDIR}/${sample}/${sample}-${hap}.absence_with_coord.bed"

        # --- 3c. Validate each candidate via PAV deletion evidence ---
        # GT filter depends on haplotype:
        #   hap1: expects 1|1, 1|0, or 1|.  (deletion on haplotype 1)
        #   hap2: expects 1|1, 0|1, or .|1  (deletion on haplotype 2)
        local gt_filter
        if [[ "$hap" == "hap1" ]]; then
            gt_filter='GT=="1|1" || GT=="1|0" || GT=="1|."'
        else
            gt_filter='GT=="1|1" || GT=="0|1" || GT==".|1"'
        fi

        # Clear previous true-absence output for this sample/hap
        rm -f "${OUTDIR}/${sample}/${sample}-${hap}.absence_true.bed"
        touch "${OUTDIR}/${sample}/${sample}-${hap}.absence_true.bed"

        while IFS=$' ' read -r chr start end gene; do
            # Create a temporary BED for the current gene region
            printf "%s\t%s\t%s\n" "$chr" "$start" "$end" \
                > "${OUTDIR}/${sample}/${sample}.gene.bed"

            # Query PASS-filtered deletions (SVLEN < -50) with matching GT,
            # merge overlapping intervals, intersect with the gene region
            local del_length
            del_length=$(bcftools view -r "${chr}:${start}-${end}" "$vcf_file" \
                | bcftools filter -i "FILTER==\"PASS\" && SVLEN<-50 && (${gt_filter})" \
                | bcftools query -f '%CHROM\t%POS\t%INFO/SVLEN\n' \
                | awk -v OFS='\t' '{print $1, $2, $2 - $3}' \
                | bedtools merge \
                | bedtools intersect -a - -b "${OUTDIR}/${sample}/${sample}.gene.bed" \
                | awk '{sum += $3 - $2} END {print sum + 0}')

            # Gene absence threshold: deletion must cover > 80% of gene length
            local gene_length=$(( (end - start) * 4 / 5 ))

            if [[ "$del_length" -gt "$gene_length" ]]; then
                printf "%s\t%s\t%s\t%s\n" "$chr" "$start" "$end" "$gene" \
                    >> "${OUTDIR}/${sample}/${sample}-${hap}.absence_true.bed"
            fi
        done < "${OUTDIR}/${sample}/${sample}-${hap}.absence_with_coord.bed"

        local true_count
        true_count=$(wc -l < "${OUTDIR}/${sample}/${sample}-${hap}.absence_true.bed" | tr -d ' ')
        log_info "  Validated (true) absences: $true_count"

        ((total_processed += candidate_count))
        ((total_absent += true_count))
    done

    log_info "Stage 1 complete: $total_absent / $total_processed candidates validated across all samples."
}


# -----------------------------------------------------------------------------
# 4. Stage 2: Cohort-Level Merge Filtering
# -----------------------------------------------------------------------------

run_filter() {
    log_info "========== Stage 2: Cohort-Level Merge Filtering =========="

    check_file "$MERGE_TABLE" "Cohort merge table"

    local output_file="CPC_absence_merge_filter.tsv"

    # Filter: keep rows where the sum of all sample columns is < 0.
    # This retains genes where the majority of the cohort shows absence.
    #
    # Note: The merge table (CPC_absence_merge.tsv) is expected to be generated
    # by an intermediate "merge" step that aggregates all per-sample
    # absence_true.bed files into a single gene x sample matrix with values:
    #    1  = present
    #    0  = absent
    #   -1  = validated absence (from Stage 1)
    # The filter then sums across samples; sum < 0 means more validated
    # absence events than presence, supporting a cohort-level absence call.

    awk 'FNR == 1 {print; next} {
        sum = 0
        for (i = 2; i <= NF; i++) sum += $i
        if (sum < 0) print $0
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
    log_info "CPC2 Gene Absence Detection & Filtering Pipeline"
    log_info "=============================================="
    log_info "Base table:      $BASE_TABLE"
    log_info "Gene list:       $GENE_LIST"
    log_info "Merge table:     $MERGE_TABLE"
    log_info "Output dir:      $OUTDIR"
    log_info "VCF dir:         $VCF_DIR"
    log_info "Threads:         $THREADS"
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

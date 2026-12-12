#!/bin/bash

set -euo pipefail

# ============================================================
# Configuration
# ============================================================

# --- Directories ---
OUTPUT_DIR="${OUTPUT_DIR:-./output}"                    # Per-sample output root
INPUT_DIR="${INPUT_DIR:-./input}"                       # Raw input FASTA directory
REF_DIR="${REF_DIR:-./ref}"                             # Reference files directory

# --- Reference files ---
CHM13_GENOME="${REF_DIR}/chm13.genome.txt"              # CHM13 chromosome sizes (chr\tlen)
CHM13_FAI="${REF_DIR}/chm13v2.0.fa.fai"                 # CHM13 FASTA index
CHM13_CHR_LIST="${REF_DIR}/chm13.chr.list"              # CHM13 chromosome list (no chrM)

# --- Thresholds ---
T2T_AUTOSOME_PROP="${T2T_AUTOSOME_PROP:-0.9}"           # Min alignment proportion for autosome T2T
T2T_CHRY_PROP="${T2T_CHRY_PROP:-0.6}"                   # Min alignment proportion for chrY T2T
TELO_MIN_LEN="${TELO_MIN_LEN:-10}"                      # Min telomere array length (bp)
GAP_WINDOW_SIZE="${GAP_WINDOW_SIZE:-10000}"             # Window size for gap density (bp)

# --- Threads ---
THREADS="${THREADS:-4}"

# ============================================================
# Argument parsing
# ============================================================
ALL_SAMPLES=false
DO_GAP_DENSITY=false
SAMPLE_ID=""
META_FILE=""

usage() {
    echo "Usage: $0 [options]"
    echo ""
    echo "Options:"
    echo "  -s SAMPLE    Process a single sample (steps 1-4)"
    echo "  -a           Process all samples in OUTPUT_DIR (steps 1-4)"
    echo "  -g           Run cross-sample gap density analysis (step 5)"
    echo "  -m FILE      Metadata file (tab-separated: sample_id sex ...)"
    echo "  -h           Show this help"
    echo ""
    echo "Environment variables:"
    echo "  OUTPUT_DIR   Per-sample output root      [default: ./output]"
    echo "  INPUT_DIR    Raw input FASTA directory   [default: ./input]"
    echo "  REF_DIR      Reference files directory   [default: ./ref]"
    exit 0
}

while getopts "s:agm:h" opt; do
    case $opt in
        s) SAMPLE_ID="$OPTARG" ;;
        a) ALL_SAMPLES=true ;;
        g) DO_GAP_DENSITY=true ;;
        m) META_FILE="$OPTARG" ;;
        h) usage ;;
        *) usage ;;
    esac
done

if [ -z "$META_FILE" ]; then
    echo "ERROR: Metadata file (-m) is required."
    usage
fi

if [ -z "$SAMPLE_ID" ] && [ "$ALL_SAMPLES" = false ] && [ "$DO_GAP_DENSITY" = false ]; then
    echo "ERROR: Specify -s, -a, or -g."
    usage
fi

# ============================================================
# Helper functions
# ============================================================

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"; }

get_sex() {
    # Return Female or Male for a given sample from metadata
    local sid="$1"
    awk -v s="$sid" '$1 == s {print $2}' "$META_FILE"
}

get_all_samples() {
    ls "$OUTPUT_DIR" 2>/dev/null || true
}

# ============================================================
# Step 1: Chromosome anchoring & strand orientation correction
# ============================================================
run_chromosome_anchor() {
    local sample="$1"
    local sample_dir="${OUTPUT_DIR}/${sample}"

    log "[${sample}] Step 1: Chromosome anchoring & strand correction"

    for hap in 1 2; do
        local paf="${sample_dir}/${sample}.hap${hap}.mashmap.chm13.paf"
        local raw_fa="${INPUT_DIR}/${sample}/${sample}.${hap}.fa"
        local summary="${sample_dir}/${sample}.${hap}.summary"
        local out_fa="${sample_dir}/${sample}.${hap}.fasta"

        if [ -s "$out_fa" ] && [ -s "${out_fa}.fai" ] && [ -s "$summary" ]; then
            log "[${sample}.hap${hap}] Output exists, skipping."
            continue
        fi

        if [ ! -f "$paf" ]; then
            log "[${sample}.hap${hap}] ERROR: PAF file not found: $paf"
            log "[${sample}.hap${hap}] Run mashmap first: mashmap -f one-to-one --pi 99 --segLength 100000 --dense -r chm13v2.0.fa -q ${raw_fa} --output ${paf}"
            continue
        fi

        if [ ! -f "$raw_fa" ]; then
            log "[${sample}.hap${hap}] ERROR: Raw FASTA not found: $raw_fa"
            continue
        fi

        > "${sample_dir}/forward.${hap}.txt"
        > "${sample_dir}/reverse.${hap}.txt"
        > "$summary"

        # Process each contig
        while read -r contig contig_len _; do
            local chr="" base="" strand="" proportion=""

            # Find best chromosome match
            local chrinfo
            chrinfo=$(grep "$contig" "$paf" \
                | sort -k6,6V -k8,8n \
                | awk -v OFS='\t' '{print $6,$8,$9}' \
                | bedtools merge \
                | awk '{sum[$1] += $3-$2} END {for (chr in sum) print chr, sum[chr]}' \
                | sort -k2,2nr | head -1)

            if [ -n "$chrinfo" ]; then
                chr=$(echo "$chrinfo" | cut -d ' ' -f 1)
                base=$(echo "$chrinfo" | cut -d ' ' -f 2)

                # Determine strand
                strand=$(grep "$contig" "$paf" | grep "$chr" \
                    | sort -k6,6V -k8,8n \
                    | awk -v OFS='\t' '{print $6,$8,$9,$5}' \
                    | awk '{sum[$4] += $3-$2} END {for (s in sum) print s, sum[s]}' \
                    | sort -k2,2nr | head -1 | cut -d ' ' -f 1)

                proportion=$(echo "$base $contig_len" | awk '{printf "%.2f", $1/$2}')

                if [ "$strand" = "-" ]; then
                    echo "$contig" >> "${sample_dir}/reverse.${hap}.txt"
                else
                    echo "$contig" >> "${sample_dir}/forward.${hap}.txt"
                fi
            else
                echo "$contig" >> "${sample_dir}/forward.${hap}.txt"
            fi

            echo -e "${contig}\t${contig_len}\t${chr}\t${base}\t${proportion}" >> "$summary"
        done < "${raw_fa}.fai"

        # Reverse-complement contigs on negative strand and merge
        if [ -s "${sample_dir}/reverse.${hap}.txt" ]; then
            seqkit grep -f "${sample_dir}/reverse.${hap}.txt" "$raw_fa" > "${sample_dir}/test.fasta"
            seqkit seq -r -p "${sample_dir}/test.fasta" > "${sample_dir}/test_r.fasta"
        else
            touch "${sample_dir}/test_r.fasta"
        fi

        if [ -s "${sample_dir}/forward.${hap}.txt" ]; then
            seqkit grep -f "${sample_dir}/forward.${hap}.txt" "$raw_fa" > "${sample_dir}/forward.fasta"
        else
            touch "${sample_dir}/forward.fasta"
        fi

        cat "${sample_dir}/forward.fasta" "${sample_dir}/test_r.fasta" > "$out_fa"
        samtools faidx "$out_fa"

        # Cleanup temp files
        rm -f "${sample_dir}/test.fasta" "${sample_dir}/test_r.fasta" "${sample_dir}/forward.fasta" \
              "${sample_dir}/forward.${hap}.txt" "${sample_dir}/reverse.${hap}.txt"

        log "[${sample}.hap${hap}] Chromosome anchoring complete."
    done
}


# ============================================================
# Step 2: Telomere detection
# ============================================================
run_telomere_detect() {
    local sample="$1"
    local sample_dir="${OUTPUT_DIR}/${sample}"

    log "[${sample}] Step 2: Telomere detection"

    for hap in 1 2; do
        local fa="${sample_dir}/${sample}.${hap}.fasta"
        local out_tsv="${sample_dir}/${sample}_${hap}_telo.tsv"

        if [ -s "$out_tsv" ]; then
            log "[${sample}.hap${hap}] Telomere TSV exists, skipping."
            continue
        fi

        if [ ! -f "$fa" ]; then
            log "[${sample}.hap${hap}] ERROR: Anchored FASTA not found: $fa"
            continue
        fi

        seqtk telo -s CCCTAA "$fa" > "$out_tsv"
        log "[${sample}.hap${hap}] Telomere detection complete."
    done
}


# ============================================================
# Step 3: T2T (telomere-to-telomere) identification
# ============================================================
run_t2t_identify() {
    local sample="$1"
    local sample_dir="${OUTPUT_DIR}/${sample}"

    log "[${sample}] Step 3: T2T identification"

    local t2t_file="${sample_dir}/${sample}.T2T.stat"
    if [ -s "$t2t_file" ]; then
        log "[${sample}] T2T file exists, skipping."
        return
    fi

    for hap in 1 2; do
        local summary="${sample_dir}/${sample}.${hap}.summary"
        local telo_tsv="${sample_dir}/${sample}_${hap}_telo.tsv"

        if [ ! -f "$summary" ]; then
            log "[${sample}.hap${hap}] ERROR: Summary file not found: $summary"
            continue
        fi

        # Process top 30 contigs by alignment proportion
        sort -k5,5nr "$summary" | head -30 | while read -r contig contig_len _ chr _ proportion; do

            # Count telomere ends (both ends with array > TELO_MIN_LEN)
            local telo_count=0
            if [ -f "$telo_tsv" ]; then
                telo_count=$(grep "$contig" "$telo_tsv" \
                    | awk -v ml="$TELO_MIN_LEN" '{if($2!=-1 && $3-$2 > ml) print $0}' \
                    | wc -l)
            fi

            if [ -z "$chr" ] || [ "$chr" = "" ]; then
                continue
            fi

            # Autosomes: proportion > 0.9 and both telomeres
            if [ "$chr" != "chrY" ]; then
                if [ "$(echo "$proportion > $T2T_AUTOSOME_PROP" | bc -l)" = "1" ] && [ "$telo_count" = "2" ]; then
                    echo -e "${sample}\t${contig}\t${contig_len}\t${chr}" >> "$t2t_file"
                fi
            else
                # chrY: proportion > 0.6 and both telomeres
                if [ "$(echo "$proportion > $T2T_CHRY_PROP" | bc -l)" = "1" ] && [ "$telo_count" = "2" ]; then
                    echo -e "${sample}\t${contig}\t${contig_len}\t${chr}" >> "$t2t_file"
                fi
            fi
        done
    done

    if [ -s "$t2t_file" ]; then
        log "[${sample}] T2T identification complete."
    else
        log "[${sample}] WARNING: No T2T contigs identified."
    fi
}


# ============================================================
# Step 4: Per-chromosome contig statistics
# ============================================================
run_chr_statistics() {
    local sample="$1"
    local sample_dir="${OUTPUT_DIR}/${sample}"

    log "[${sample}] Step 4: Chromosome statistics"

    local sex
    sex=$(get_sex "$sample")

    if [ -z "$sex" ]; then
        log "[${sample}] ERROR: Sex not found in metadata file."
        return
    fi

    # Prepare CHM13 chromosome list (autosomes + sex chromosomes)
    local chr_list
    if [ "$sex" = "Female" ]; then
        chr_list=($(seq 1 22) "X")
    else
        chr_list=($(seq 1 22) "X" "Y")
    fi

    for hap in 1 2; do
        local summary="${sample_dir}/${sample}.${hap}.summary"
        local t2t_file="${sample_dir}/${sample}.T2T.stat"
        local chr_stat="${sample_dir}/${sample}.${hap}.chr.stat"

        if [ ! -f "$summary" ]; then
            log "[${sample}.hap${hap}] ERROR: Summary file not found."
            continue
        fi

        > "$chr_stat"

        for chr_num in "${chr_list[@]}"; do
            local chr_name="chr${chr_num}"
            local ctg_num

            ctg_num=$(awk -v var="$chr_name" '{if($3==var && $4!="") print $0}' "$summary" | wc -l)

            # If single contig, check T2T status
            if [ "$ctg_num" = "1" ]; then
                local t2t_flag=0
                if [ -s "$t2t_file" ]; then
                    t2t_flag=$(grep "h${hap}tg" "$t2t_file" 2>/dev/null \
                        | awk -v var="$chr_name" '{if($4==var && $3!="") print $0}' \
                        | wc -l)
                fi
                if [ "$t2t_flag" != "1" ]; then
                    ctg_num=2
                fi
            fi

            # Special handling for sex chromosomes
            if [ "$sex" = "Female" ] && [ "$chr_name" = "chrY" ]; then
                ctg_num=0
            fi

            echo -e "${chr_name}\t${ctg_num}" >> "$chr_stat"
        done

        log "[${sample}.hap${hap}] Chromosome statistics complete."
    done
}


# ============================================================
# Step 5: Cross-sample gap density analysis
# ============================================================
run_gap_density() {
    log "Step 5: Cross-sample gap density analysis"

    if [ ! -f "$CHM13_GENOME" ]; then
        log "ERROR: CHM13 genome file not found: $CHM13_GENOME"
        return
    fi

    # Create genome windows
    local windows_bed="${OUTPUT_DIR}/windows_${GAP_WINDOW_SIZE}bp.bed"
    if [ ! -s "$windows_bed" ]; then
        bedtools makewindows -g "$CHM13_GENOME" -w "$GAP_WINDOW_SIZE" > "$windows_bed"
        log "Created genome windows: $windows_bed"
    fi

    # Collect gap coverage across all samples
    local covered_bed="${OUTPUT_DIR}/all_covered.bed"
    > "$covered_bed"

    local sample_count=0
    for sample in $(get_all_samples); do
        local sample_dir="${OUTPUT_DIR}/${sample}"

        for hap in 1 2; do
            local gap_bed="${sample_dir}/${sample}.hap${hap}.gap.bed"
            if [ -f "$gap_bed" ]; then
                bedtools intersect -a "$windows_bed" -b "$gap_bed" -wa -u \
                    | awk '{print $0 "\t1"}' >> "$covered_bed"
            fi
        done
        sample_count=$((sample_count + 1))
    done

    if [ ! -s "$covered_bed" ]; then
        log "WARNING: No gap BED files found. Run gap_stat.sh first to generate gap BED files."
        return
    fi

    # Count samples per window
    local density_bed="${OUTPUT_DIR}/window_gap_density.bed"
    awk '{key = $1 "\t" $2 "\t" $3} {count[key]++} END {for (k in count) print k, count[k]}' "$covered_bed" \
        | sort -k1,1 -k2,2n > "$density_bed"

    log "Gap density results saved to: $density_bed"
    log "Processed ${sample_count} samples."

    # Cleanup
    rm -f "$covered_bed"
}


# ============================================================
# Main
# ============================================================

main() {
    log "=== Contig Analysis Pipeline ==="
    log "Output dir: $OUTPUT_DIR"
    log "Input dir:  $INPUT_DIR"
    log "Ref dir:    $REF_DIR"
    log "Metadata:   $META_FILE"

    # Collect samples to process
    local samples=()
    if [ -n "$SAMPLE_ID" ]; then
        samples=("$SAMPLE_ID")
    elif [ "$ALL_SAMPLES" = true ]; then
        readarray -t samples < <(get_all_samples)
    fi

    # Run per-sample steps (1-4)
    if [ ${#samples[@]} -gt 0 ]; then
        for sample in "${samples[@]}"; do
            log ">>> Processing sample: ${sample} <<<"

            mkdir -p "${OUTPUT_DIR}/${sample}"

            run_chromosome_anchor "$sample"
            run_telomere_detect "$sample"
            run_t2t_identify "$sample"
            run_chr_statistics "$sample"

            log ">>> Sample ${sample} complete <<<"
            echo ""
        done
    fi

    # Run cross-sample step (5)
    if [ "$DO_GAP_DENSITY" = true ]; then
        run_gap_density
    fi

    log "=== Pipeline finished ==="
}

main

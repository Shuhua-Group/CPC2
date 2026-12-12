##Step 1: Genome correctness quality control using merqury

#For sample with NGS & TGS data
meryl count k=21 ${sample}.IlluminaPCRfree.fastq.gz output ${sample}.IlluminaPCRfree.k21.meryl
meryl count k=21 ${sample}.Revio.fastq.gz output ${sample}.hifi.k21.meryl
meryl union-sum [ greater-than 1 ${sample}.IlluminaPCRfree.k21.meryl ] [ greater-than 1 ${sample}.hifi.k21.meryl ] output ${sample}.reads_db.meryl
#For sample with TGS data only
meryl count k=31 ${sample}.Revio.fastq.gz output ${sample}.reads_db.meryl

merqury.sh ${sample}.reads_db.meryl ${sample}.1.fa ${sample}.2.fa ${sample}.merqury


##Step2: Genome completeness quality control using asmgene and compleasm

#asmgene
minimap2 -cxsplice:hq -t 8 ${sample}.${hap}.fasta Homo_sapiens.GRCh38.cdna.all.fa.gz > ${sample}.${hap}.paf  
paftools.js asmgene -i 0.97 -a ${sample}.${hap}.paf cDNA_to_chm13.paf > ${sample}.${hap}.asmgene.out 

#compleasm
compleasm run -l primates -L busco_db/primates -t 16 -a ${sample}.${hap}.fa.gz -o ${sample}_${hap}_compleasm 

##Step3: Genome reliability quality control by Flagger


# ---- Configurable Parameters ----
sample=${1:-${sample}}                     # Sample ID
threads=${2:-16}                           # Step1 threads
step2_threads=4                            # Step2 threads

# ---- Input Data Paths ----
# Modify the following paths as needed
hap1="./input/${sample}.1.fa.gz"           # Haplotype 1 FASTA
hap2="./input/${sample}.2.fa.gz"           # Haplotype 2 FASTA
hifireads="./input/${sample}.hifi.bam"     # HiFi reads (BAM or FASTQ)

# ---- Software Paths ----
sif="./software/flagger-v1.2.0.sif"        # Flagger Singularity image
alpha_tsv="./software/alpha_optimum_trunc_exp_gaussian_w_16000_n_50.HiFi_DC_1.2_DEC_2024.v1.1.0.tsv"

# ---- Working Directory ----
wkdir="./${sample}"

# ---- Environment ----
export SINGULARITYENV_PATH="/home/programs/bin:$PATH"

if [ -z "${sample}" ]; then
    echo "Error: Please provide a sample ID."
    echo "Usage: $0 <sample> [threads]"
    exit 1
fi

mkdir -p "${wkdir}"
cd "${wkdir}"

echo "============================================"
echo "Flagger Pipeline for sample: ${sample}"
echo "Working directory: $(pwd)"
echo "============================================"

if [ -s "${wkdir}/Winnowmap_Out/prediction_summary_final.tsv" ]; then
    echo "[SKIP] Step 1 final output already exists. Skipping to Step 2."
else

    # ---- Step 1.1: Generate whole-genome BED ----
    if [ ! -s "${sample}.whole_genome.bed" ]; then
        echo "[RUN] Generating Reference BED..."
        zcat ${hap1} ${hap2} > ${sample}.diploid.fa
        samtools faidx ${sample}.diploid.fa
        awk -v OFS="\t" '{print $1, 0, $2}' ${sample}.diploid.fa.fai > ${sample}.whole_genome.bed
    else
        echo "[SKIP] Reference BED exists."
    fi

    # ---- Step 1.2 & 1.3: Mapping ----
    if [ ! -s "${wkdir}/${sample}.winnowmap.sort.bam.bai" ]; then
        echo "[RUN] Starting Mapping Pipeline..."

        # Step 1.2: BAM to FASTQ (if needed)
        if [[ "${hifireads}" == *.bam ]]; then
            echo "Converting BAM to FASTQ..."
            bam2fastq -o ${wkdir}/${sample}.hifi ${hifireads} -j ${threads}
            hifi_fq="${wkdir}/${sample}.hifi.fastq.gz"
        else
            hifi_fq="${hifireads}"
        fi

        # Step 1.3: Winnowmap alignment
        echo "Aligning with Winnowmap..."
        winnowmap -k 15 -I 10G -Y -ax map-pb --MD --cs -L --eqx -t ${threads} \
            ${wkdir}/${sample}.diploid.fa ${hifi_fq} \
            | samtools sort -@ ${threads} -o ${wkdir}/${sample}.winnowmap.sort.bam
        samtools index -@ ${threads} ${wkdir}/${sample}.winnowmap.sort.bam

    else
        echo "[SKIP] Winnowmap BAM and Index already exist."
    fi

    # ---- Step 1.4: Create annotation JSON ----
    printf '{"whole_genome" : "%s"}\n' "${wkdir}/${sample}.whole_genome.bed" > ${wkdir}/${sample}.annotations_path.json

    # ---- Step 1.5: Run HMM-Flagger ----
    mkdir -p ${wkdir}/Winnowmap_Out

    # 1.5a: BAM to COV
    if [ ! -s "${wkdir}/${sample}.winnowmap.coverage_file.cov.gz" ]; then
        echo "[RUN] Generating coverage file..."
        singularity exec --contain -B /share:/share -B /mnt:/mnt -B ${wkdir}:${wkdir} \
            ${sif} \
            /home/programs/bin/bam2cov \
            --bam ${wkdir}/${sample}.winnowmap.sort.bam \
            --output ${wkdir}/${sample}.winnowmap.coverage_file.cov.gz \
            --annotationJson ${wkdir}/${sample}.annotations_path.json \
            --threads ${threads} \
            --baselineAnnotation whole_genome
    else
        echo "[SKIP] Coverage file already exists."
    fi

    # 1.5b: HMM Flagger main
    echo "[RUN] Running HMM-Flagger..."
    singularity exec --contain -B /share:/share -B /mnt:/mnt -B ${wkdir}:${wkdir} \
        ${sif} \
        /home/programs/bin/hmm_flagger \
        --input ${wkdir}/${sample}.winnowmap.coverage_file.cov.gz \
        --outputDir ${wkdir}/Winnowmap_Out \
        --alphaTsv ${alpha_tsv} \
        --labelNames Err,Dup,Hap,Col \
        --threads ${threads}

fi

if [ ! -s "${sample}.diploid.fa.gz" ]; then
    echo "[RUN] Generating diploid FASTA (bgzip)..."
    zcat ${hap1} ${hap2} | bgzip -@ ${step2_threads} > ${sample}.diploid.fa.gz
    samtools faidx ${sample}.diploid.fa.gz
fi

if [ ! -s "${wkdir}/${sample}.self_hom_alignment.bam.bai" ]; then


    minimap2 -k 19 -a -x asm5 -D -I8g -t ${step2_threads} \
        ${wkdir}/${sample}.diploid.fa.gz \
        ${wkdir}/${sample}.diploid.fa.gz \
        | samtools view -h -b \
        | samtools sort -@ ${step2_threads} \
        > ${wkdir}/${sample}.self_hom_alignment.bam

    samtools index -@ ${step2_threads} ${wkdir}/${sample}.self_hom_alignment.bam
else
    echo "[SKIP] Self-alignment BAM and Index already exist."
fi

singularity exec --contain -B /share:/host_share -B /mnt:/mnt -B ${wkdir}:${wkdir} \
    ${sif} \
    python3 /home/programs/src/filter_hmm_flagger_calls.py \
    --inputBam ${wkdir}/${sample}.self_hom_alignment.bam \
    --inputBed ${wkdir}/Winnowmap_Out/final_flagger_prediction.bed \
    --outputBed ${wkdir}/${sample}.final_flagger_prediction.conservative.bed \
    --threads ${step2_threads}

# ---- Step 2.5: Cleanup ----
if [ -s "${sample}.final_flagger_prediction.conservative.bed" ]; then
    echo "Step 2 finished. Cleaning up large intermediate files..."

    rm -f ${sample}.diploid.fa.gz ${sample}.diploid.fa.gz.fai ${sample}.diploid.fa.gz.gzi \
          ${sample}.self_hom_alignment.bam ${sample}.self_hom_alignment.bam.bai

    echo "Step 2 cleanup complete for ${sample}."
else
    echo "Error: Step 2 output not found. Keeping intermediate files for debugging."
    exit 1
fi
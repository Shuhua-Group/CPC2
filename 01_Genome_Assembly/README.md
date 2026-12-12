# Genome Assembly and Quality Control

> High quality assemblies and quality assessment for the CPC.Ref2 cohort.

## Contents

- [1. Genome assembly and preprocessing](#1-genome-assembly-and-preprocessing)
  - [1.1 Primary assembly](#11-primary-assembly)
  - [1.2 Post-assembly processing](#12-post-assembly-processing)
- [2. Assembly quality assessment](#2-assembly-quality-assessment)
  - [2.1 Quality value (QV)](#21-quality-value-qv)
  - [2.2 Gene completeness](#22-gene-completeness)
  - [2.3 Assembly reliability](#23-assembly-reliability)
  - [2.4 Anchoring and near-complete contig identification](#24-anchoring-and-t2t-contig-definition)
- [3. Repository layout](#3-repository-layout)
- [4. Tool versions](#4-tool-versions)

---

## 1. Genome assembly and preprocessing

### 1.1 Primary assembly

Haplotype assemblies were generated with **hifiasm** (v0.20.0-r639) from PacBio HiFi and ONT ultra-long reads. For 24 samples with parental data, k-mer libraries were built from HiFi reads with **yak** (v0.1r56) and hifiasm was run in trio mode for fully phased assemblies.

```bash
# Trio mode (with parental data)
yak count -k31 -b37 -t16 -o pat.yak pat.fastq.gz
yak count -k31 -b37 -t16 -o mat.yak mat.fastq.gz
hifiasm -o ${sample} --telo-m CCCTAA --ul 0.02 -1 pat.yak -2 mat.yak --ul ont.fastq.gz hifi.fastq.gz

# HiFi + ONT ultra-long, or HiFi only
hifiasm -o ${sample} --telo-m CCCTAA --ul 0.02 --ul ont.fastq.gz hifi.fastq.gz
hifiasm -o ${sample} hifi.fastq.gz
```

### 1.2 Post-assembly processing

Primary assemblies were cleaned and standardized for pangenome construction. Unless otherwise specified, all CPC.Ref2 analyses use the processed version.

1. **Short rDNA contig filtering** — the highly repetitive short rDNA contigs  interfere with whole-genome alignment and SV detection. Using verkko's  `screen-assembly.pl` (v2.2.1), contigs < 100 kb with > 85% rDNA content were removed.

```bash
awk -F'\t' '{print "path" "\t" $1 "\t" $1}' "$fai" > ${sample}.hap1.scfmap
perl $screen_assembly_pl --assembly $asm --graph $gfa \
  --graphmap ${sample}.${hap}.scfmap --hifi-coverage ${sample}.${hap}.hifi.csv \
  --contaminant rdna $rdna_fa --output ${sample}.${hap}.rDNAremoved --threads 4
```

2. **Contamination screening** — NCBI FCS (v0.5.4) removed adapter/vector sequences (FCS-adaptor) and foreign organisms (FCS-GX), notably EBV in LCL-derived samples. Foreign DNA was usually whole contigs and removed outright; adapters were embedded and their removal split the contig, e.g.`h1tg0000001l → h1tg0000001a / h1tg0000001b`.

```bash
run_fcsadaptor.sh --fasta-input $rm_rDNA_fa --output-dir ${outdir} \
  --euk --container-engine singularity --image fcs-adaptor.sif
cat $rm_rDNA_fa | python3 ${FCS_HOME}/fcs.py clean genome \
  --action-report ${outdir}/fcs_adaptor_report.txt --output ${outdir}/$rmad_fa \
  --contam-fasta-out ${outdir}/${sample}.adaptor.fasta

python3 ${FCS_HOME}/fcs.py screen genome --fasta $rmad_fa \
  --out-dir ${outdir} --gx-db ${gxdb} --tax-id 9606
cat $rmad_fa | python3 ${FCS_HOME}/fcs.py clean genome \
  --action-report ${outdir}/${sample}.clean.9606.fcs_gx_report.txt \
  --output ${sample}.9606.clean.fasta --contam-fasta-out ${sample}.9606.contam.fasta
```

3. **Misjoin detection and correction** — contigs were aligned to CHM13 with minimap2 and screened for inter-chromosomal misjoins > 5 Mb with `paftools.js misjoin`. All 32 events across 474 samples were manually inspected and corrected. Misjoined and contaminated contigs never overlapped.

```bash
minimap2 -c -x asm20 --cs --eqx -t 4 chm13v2.0.fa ${asm} > ${asm}.paf
paftools.js misjoin -c chm13_centromere.bed -e -p -l 5m -g 5m ${asm}.paf
```

4. **Strand correction and PanSN naming** — reverse-strand contigs were reverse-complemented with seqkit (v2.8.1), and all contigs renamed with fastix (v0.1.0) to the unique format `SAMPLE#Hap#Contig`.

Full commands: [`scripts/assembly.sh`](scripts/assembly.sh).

---

## 2. Assembly quality assessment

Assemblies were evaluated by the **3C principles**: correctness, contiguity and completeness.

### 2.1 Quality value (QV)

QV was estimated with meryl (v1.3) and merqury (v1.4). Samples with NGS data used a hybrid 21-mer library ([T2T-Polish/merqury](https://github.com/arangrhie/T2T-Polish/tree/master/merqury)); samples without NGS used a HiFi-only 31-mer library.

```bash
# NGS + TGS
meryl count k=21 ${sample}.IlluminaPCRfree.fastq.gz output ${sample}.IlluminaPCRfree.k21.meryl
meryl count k=21 ${sample}.Revio.fastq.gz output ${sample}.hifi.k21.meryl
meryl union-sum [ greater-than 1 ${sample}.IlluminaPCRfree.k21.meryl ] \
  [ greater-than 1 ${sample}.hifi.k21.meryl ] output ${sample}.reads_db.meryl
# TGS only
meryl count k=31 ${sample}.Revio.fastq.gz output ${sample}.reads_db.meryl

merqury.sh ${sample}.reads_db.meryl ${sample}.1.fa ${sample}.2.fa ${sample}.merqury
```

### 2.2 Gene completeness

Single- and multi-copy gene completeness was assessed with compleasm (v0.2.6) and minimap2 `asmgene`, using the primates BUSCO set and CHM13 as references, respectively.

```bash
minimap2 -cxsplice:hq -t 8 ${sample}.${hap}.fasta Homo_sapiens.GRCh38.cdna.all.fa.gz \
  > ${sample}.${hap}.paf
paftools.js asmgene -i 0.97 -a ${sample}.${hap}.paf cDNA_to_chm13.paf \
  > ${sample}.${hap}.asmgene.out
compleasm run -l primates -L busco_db/primates -t 16 \
  -a ${sample}.${hap}.fa.gz -o ${sample}_${hap}_compleasm
```

### 2.3 Assembly reliability

Residual misassemblies were screened with two complementary approaches: **Flagger** and **NucFlag** .

**Flagger** — HiFi reads were mapped back to the diploid assembly and errors called with HMM-Flagger, followed by conservative filtering against the assembly self-alignment.

```bash
winnowmap -k 15 -I 10G -Y -ax map-pb --MD --cs -L --eqx \
  ${sample}.diploid.fa ${hifi_fq} | samtools sort -o ${sample}.winnowmap.sort.bam
singularity exec ${sif} /home/programs/bin/bam2cov \
  --bam ${wkdir}/${sample}.winnowmap.sort.bam \
  --output ${wkdir}/${sample}.winnowmap.coverage_file.cov.gz \
  --annotationJson ${wkdir}/${sample}.annotations_path.json \
  --baselineAnnotation whole_genome
singularity exec ${sif} /home/programs/bin/hmm_flagger \
  --input ${wkdir}/${sample}.winnowmap.coverage_file.cov.gz \
  --outputDir ${wkdir}/Winnowmap_Out --alphaTsv ${alpha_tsv} \
  --labelNames Err,Dup,Hap,Col
minimap2 -k 19 -a -x asm5 -D -I8g \
  ${sample}.diploid.fa.gz ${sample}.diploid.fa.gz > ${sample}.self_hom_alignment.bam
singularity exec ${sif} python3 /home/programs/src/filter_hmm_flagger_calls.py \
  --inputBam ${wkdir}/${sample}.self_hom_alignment.bam \
  --inputBed ${wkdir}/Winnowmap_Out/final_flagger_prediction.bed \
  --outputBed ${wkdir}/${sample}.final_flagger_prediction.conservative.bed
```

**NucFlag** — call misassemblies from long-read alignments, then summarize:

```bash
nucflag call -i ${sample}.winnowmap.sort.bam -f asm.fa.gz -b regions.bed -o misassemblies.bed
nucflag status -i misassemblies.bed > status.bed
```

`nucflag consensus` combines calls from multiple callers into a unified BED.

### 2.4 Anchoring and near-complete contig definition

Contigs were anchored to T2T-CHM13 with mashmap (v3.1.3). We defined near-complete contigs using three complementary criteria assessing chromosomal assignment, reference coverage and telomeric sequence recovery.
```bash
mashmap -f one-to-one --pi 99 --segLength 100000 --dense \
  -r chm13v2.0.fa -q ${sample}.${hap}.fa \
  --output ${sample}.${hap}.mashmap.chm13.paf
```
A **naer-complete contig** met all criteria:

1. Maps to a single chromosome, with no > 1 Mb translocation or chromosome fusion.
2. Covers > 95% of the chromosome (90% for chr9, 80% for chrY).
3. `seqtk telo` detects intact telomeres at both ends (> 100 CCCTAA/TTAGGG repeats).


---

## 3. Repository layout

```
01_Genome_Assembly/
├── README.md
├── scripts/
│   ├── assembly.sh                   # hifiasm assembly + post-processing (§1)
│   ├── assembly_QC.sh                # QV, gene completeness, Flagger (§2.1–2.3)
│   └── contig_analysis_pipeline.sh   # anchoring, gap density, T2T contigs (§2.4)
└── data/
    └── Assembly_meta_data.tsv        # per-sample QC for 474 samples
```


---

## 4. Tool versions

| Step | Tool | Version |
|------|------|---------|
| Primary assembly | hifiasm | v0.20.0-r639 |
| Trio phasing | yak | v0.1r56 |
| Short rDNA contig filtering | verkko (`screen-assembly.pl`) | v2.2.1 |
| Contamination screening | NCBI FCS | v0.5.4 |
| Alignment / misjoin detection | minimap2 | v2.28-r1221-dirty |
| Strand correction | seqkit | v2.8.1 |
| PanSN renaming | fastix | v0.1.0 |
| Quality value | meryl / merqury | v1.3 / v1.4 |
| Gene completeness | compleasm | v0.2.6 |
| Assembly reliability | Flagger (HMM-Flagger) | v1.2.0 |
| Read alignment for Flagger | Winnowmap | v2.0.3 |
| Assembly reliability | NucFlag | v1.0.0 |
| Contig anchoring | mashmap | v3.1.3 |

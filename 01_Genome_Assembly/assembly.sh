##Step 1: Genome assembly using hifiasm

##Pacbio HiFi+ONT ultra long (trio)
yak count -k31 -b37 -t16 -o pat.yak pat.fastq.gz
yak count -k31 -b37 -t16 -o mat.yak mat.fastq.gz
hifiasm -o ${sample} --telo-m CCCTAA --ul 0.02 -1 pat.yak -2 mat.yak --ul ont.fastq.gz hifi.fastq.gz

##Pacbio HiFi+ONT ultra long
hifiasm -o ${sample} --telo-m CCCTAA --ul 0.02 --ul ont.fastq.gz hifi.fastq.gz

##HiFi-only
hifiasm -o ${sample} hifi.fastq.gz


##Step 2: Remove rDNA contamination from the assembly
perl $screen_assembly_pl --assembly $asm --graph $gfa \
  --graphmap ${wd}/rm_rDNA/${sample}/input/${sample}.${hap}.scfmap \
  --hifi-coverage ${wd}/rm_rDNA/${sample}/input/${sample}.${hap}.hifi.csv \
  --contaminant rdna $rdna_fa \
  --output ${sample}.${hap}.rDNAremoved \
  --threads 4



##Step 3: Remove adaptor and vector contamination from the assembly

#FCS-adaptor remove adaptor and vector contamination
run_fcsadaptor.sh --fasta-input $rm_rDNA_fa --output-dir ${outdir} --euk --container-engine singularity --image fcs-adaptor.sif               

cat $rm_rDNA_fa |python3 fcs.py clean genome \
  --action-report ${outdir}/fcs_adaptor_report.txt \
  --output ${outdir}/$rmad_fa \
  --contam-fasta-out ${outdir}/${sample}.adaptor.fasta 

#FCS-GX remove foreign organism contamination
python3 /home/lisongyang/Tools/FCS/fcs.py screen genome --fasta $rmad_fa --out-dir ${outdir} --gx-db ${gxdb} --tax-id 9606 \

cat $rmad_fa | python3 fcs.py clean genome \
--action-report ${outdir}/${sample}.clean.9606.fcs_gx_report.txt \
--output ${sample}.9606.clean.fasta \
--contam-fasta-out ${sample}.9606.contam.fasta

##Step 4: Misjoin detection and correction
minimap2 -c -x asm20 --cs --eqx -t 4  chm13v2.0.fa  ${asm} > ${asm}.paf 
paftools.js misjoin -c chm13_centromere.bed -e -p -l 5m -g 5m ${asm}.paf 


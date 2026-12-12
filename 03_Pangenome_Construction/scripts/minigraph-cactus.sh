#For CPC2.coreRef
cactus-pangenome ./js-${ref} CPC2_234_${ref}_seqfile \
    --outDir cpc2-20250527-mc-${ref} \
    --outName cpc2-234-20250527-mc-${ref} \
    --logFile cpc2-20250527-mc-${ref}.log \
    --reference [CHM13 GRCh38 | GRCh38 CHM13] \
    --lastTrain --snarlStats --filter 46 \
    --giraffe --viz --haplo --vcf --vcfwave \
    --chrom-vg --chrom-og --gfa clip full \
    --gbz clip full filter \
    --mgCores 32 \
    --mapCores 16 \
    --consCores 32 \
    --indexCores 64 \
    --maxMemory 2.5T

#For CPC2.allRef
cactus-pangenome ./js-${ref} CPC2_477_${ref}_seqfile \
    --outDir cpc2-20250527-mc-${ref}  \
    --outName cpc2-477-20250527-mc-${ref}  \
    --logFile cpc2-20250527-mc-${ref}.log \
    --reference [CHM13 GRCh38 | GRCh38 CHM13] \
    --lastTrain --snarlStats --filter 95 \
    --giraffe --viz --haplo --vcf --vcfwave \
    --chrom-vg --chrom-og --gfa clip full \
    --gbz clip full filter \
    --mgCores 32 \
    --mapCores 16 \
    --consCores 32 \
    --indexCores 64 \
    --maxMemory 2.5T

#For CPC2-HPRC2 combined graph(CHM13-ref-only)
cactus-pangenome ./js-${ref} CPC2_HPRC2_467_${ref}_seqfile \
    --outDir cpc2-hprc2-20250906-mc-${ref}  \
    --outName cpc2-477-20250906-mc-${ref}  \
    --logFile cpc2-20250906-mc-${ref}.log \
    --reference [CHM13 GRCh38 | GRCh38 CHM13] \
    --lastTrain --snarlStats --filter 93 \
    --giraffe --viz --haplo --vcf --vcfwave \
    --chrom-vg --chrom-og --gfa clip full \
    --gbz clip full filter \
    --mgCores 32 \
    --mapCores 16 \
    --consCores 32 \
    --indexCores 64 \
    --maxMemory 2.5T
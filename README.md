# Chinese Pangenome Consortium Phase.II
<<<<<<< HEAD
## Introduction
Here, we present the Chinese Pangenome Reference 2.0 (CPC.Ref2), a major expansion in scale, resolution, and functional depth. CPC.Ref2 comprises 948 high quality genome assemblies generated from 474 individuals representing 60 ethnic groups across China. In addition to achieving unprecedented assembly continuity and accuracy at population scale, CPC.Ref2 integrates multiple layers of functional genomics data, including full-length transcriptomes, chromatin accessibility profiles, and DNA methylation maps, enabling systematic annotation of coding and non-coding elements. This framework allows us to characterize population-specific structural variation, dynamic gene copy events, regulatory diversity, archaic introgression, and signatures of natural selection with high precision.
=======
# Introduction
Here, we present the Chinese Pangenome Reference 2.0 (CPC.Ref2), a major expansion in scale, resolution, and functional depth. CPC.Ref2 comprises 948 haplotype-resolved, near-T2T genome assemblies generated from 474 individuals representing 60 ethnic groups across China. In addition to achieving unprecedented assembly continuity and accuracy at population scale, CPC.Ref2 integrates multiple layers of functional genomics data, including full-length transcriptomes, chromatin accessibility profiles, and DNA methylation maps, enabling systematic annotation of coding and non-coding elements. This framework allows us to characterize population-specific structural variation, dynamic gene copy events, regulatory diversity, archaic introgression, and signatures of natural selection with high precision.
>>>>>>> 89927a8 (Fix formatting in README.md and add Data Availability section)


## Repository Structure

### [01_Genome_Assembly](01_Genome_Assembly/)
Genome assembly (hifiasm), QC, and contig-to-chromosome anchoring with near-complete assessment against CHM13.

### [02_Variant_Calling](02_Variant_Calling/)
Multi-caller SNV & SV detection from PacBio HiFi data:

| Tool | Purpose |
|------|---------|
| [deepvariant/](02_Variant_Calling/deepvariant/) | SNV calling + HiPhase phasing & haplotagging |
| [cuteSV/](02_Variant_Calling/cuteSV/) | Long-read SV detection |
| [pbsv/](02_Variant_Calling/pbsv/) | PacBio SV detection (discover + call) |
| [sniffles/](02_Variant_Calling/sniffles/) | Long-read SV detection (hg38 + chm13) |
| [sawfish/](02_Variant_Calling/sawfish/) | CNV/SV discovery with copy-number awareness |
| [svimasm/](02_Variant_Calling/svimasm/) | Assembly-based SV calling (diploid + haploid) |
| [PAV/](02_Variant_Calling/PAV/) | Pangenome-based variant genotyping |
| [SVPOP/](02_Variant_Calling/SVPOP/) | Population-level SV merging |

### [03_Pangenome_Construction](03_Pangenome_Construction/)
Minigraph-Cactus pangenome graphs for CPC2 samples (234 and 477 sample panels) on CHM13 and GRCh38.

### [04_Gene_Copy_Event](04_Gene_Copy_Event/)
Gene copy-number variation analysis (presence / absence detection) across the population.

### [05_QTL_Mapping](05_QTL_Mapping/)
Expression (eQTL) and chromatin accessibility (caQTL) mapping by TensorQTL.

<<<<<<< HEAD
## Data Availability
=======
# Data Availbility
>>>>>>> 89927a8 (Fix formatting in README.md and add Data Availability section)
The use of genetic data in this study has been approved by the National Health Commission of the People’s Republic of China (No. 2025BAT01059). We have deposited our data at the National Genomics Data Center (NGDC) under the BioProject PRJCA046231 and are available upon approved application. Genome assemblies for all 474 samples have been deposited in the Genome Warehouse (GWH) database (https://ngdc.cncb.ac.cn/gwh/). Raw PacBio HiFi reads with epigenomic modification information, including 5mC methylation data for 474 samples and Fiber-seq data for 355 samples, have been deposited in the Genome Sequence Archive (GSA, https://ngdc.cncb.ac.cn/gsa-human) database under the accession HRA022524 and HRA022598. ONT ultra-long reads for 415 samples were archived under the accession HRA022525. Iso-Seq reads for 355 samples were deposited under the accession HRA022530. Pangenome references are freely available at this [CPC website](https://pog.fudan.edu.cn/cpc-dev/#/data), other resources with more detailed information can be found at this page. 
In accordance with ethical approval and informed consent, raw sequencing and assembly data are not publicly available but can be accessed through a controlled access procedure. Qualified researchers may apply to the Data Access Committee of CPC at National Genomics Data Center (NGDC), providing a research proposal and institutional approval. Approved data may be used solely for the purposes stated in the application, and requests from academic institutions are typically processed within four weeks. For detailed instructions on requesting access, please refer to the GSA-Human Request Guide for Users (https://ngdc.cncb.ac.cn/gsa-human/document/GSA-Human_Request_Guide_for_Users_us.pdf ).

## Notice
The manuscript is currently under review. The pangenome resource is provisionally accessible to reviewers only, for the purpose of evaluation and feedback. To preserve confidentiality during peer review, certain sample-level metadata on this page have been redacted. Upon formal acceptance of the manuscript, all associated data, including the complete pangenome dataset and full sample annotations, will be made publicly available for download.

# Contact
Correspondence and requests for materials should be addressed to S.X. (Email: xushua@fudan.edu.cn).
For technical questions and bug reports, please contact S.L. (Email: songyangli22@m.fudan.edu.cn).

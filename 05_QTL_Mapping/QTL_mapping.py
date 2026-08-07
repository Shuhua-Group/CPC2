import numpy as np
import pandas as pd
import torch
import tensorqtl
from tensorqtl import pgen, cis, trans, post, genotypeio, susie
import sys


def filter_susie_residual_variance(genotype_df, covariates_df, min_variance=np.finfo(np.float32).eps, chunk_size=4096):
    if covariates_df is None or covariates_df.shape[1] == 0:
        residual_variance = genotype_df.var(axis=1, ddof=1)
        return residual_variance.notna() & (residual_variance > min_variance)

    aligned_covariates = covariates_df.loc[genotype_df.columns]
    dof = genotype_df.shape[1] - aligned_covariates.shape[1] - 2
    if dof <= 0:
        raise ValueError(f"SuSiE requires positive residual degrees of freedom, got {dof}.")

    covariate_matrix = aligned_covariates.to_numpy(dtype=np.float64, copy=True)
    covariate_matrix -= covariate_matrix.mean(axis=0, keepdims=True)
    q_matrix, _ = np.linalg.qr(covariate_matrix, mode='reduced')

    genotype_values = genotype_df.to_numpy(dtype=np.float64, copy=False)
    keep_mask = np.zeros(genotype_values.shape[0], dtype=bool)
    for start in range(0, genotype_values.shape[0], chunk_size):
        stop = start + chunk_size
        chunk = genotype_values[start:stop].copy()
        chunk -= chunk.mean(axis=1, keepdims=True)
        chunk -= (chunk @ q_matrix) @ q_matrix.T
        residual_variance = chunk.var(axis=1, ddof=1)
        keep_mask[start:stop] = np.isfinite(residual_variance) & (residual_variance > min_variance)

    return pd.Series(keep_mask, index=genotype_df.index)


def prepare_susie_genotypes(pgr, sample_ids, variant_df, covariates_df):
    genotype_df = pgr.load_genotypes().loc[:, sample_ids].astype(np.float32)
    genotype_df = genotype_df.replace(-9, np.nan)

    row_mean = genotype_df.mean(axis=1)
    valid_mask = row_mean.notna()
    genotype_df = genotype_df.loc[valid_mask]
    row_mean = row_mean.loc[valid_mask]

    genotype_df = genotype_df.T.fillna(row_mean).T
    genotype_df = genotype_df.loc[genotype_df.var(axis=1) > 0]
    residual_mask = filter_susie_residual_variance(genotype_df, covariates_df)
    dropped_variants = int((~residual_mask).sum())
    if dropped_variants > 0:
        print(f"Filtered {dropped_variants} variants with zero/invalid residual variance before SuSiE.")
    genotype_df = genotype_df.loc[residual_mask]
    variant_df = variant_df.loc[genotype_df.index].copy()
    return genotype_df, variant_df

plink_prefix_path = sys.argv[1]
expression_bed = sys.argv[2]
covariates_file = sys.argv[3]
prefix = sys.argv[4]

phenotype_df, phenotype_pos_df = tensorqtl.read_phenotype_bed(expression_bed)
covariates_df = pd.read_csv(covariates_file, sep='\t', index_col=0).T
pgr = pgen.PgenReader(plink_prefix_path,  select_samples=phenotype_df.columns)
genotype_df = pgr.load_dosages()
variant_df = pgr.variant_df
variant_df["chrom"] = "chr"+variant_df["chrom"]

cis.map_nominal(genotype_df, pgr.variant_df, phenotype_df, phenotype_pos_df, prefix ,covariates_df=covariates_df,write_top=True, write_stats=True)
pairs_df = pd.DataFrame()
for i in range(1,23):
    chr = "chr" + str(i)
    pairs_df2 = pd.read_parquet(f'{prefix}.cis_qtl_pairs.{chr}.parquet')
    pairs_df = pd.concat([pairs_df,pairs_df2])

cis_df = cis.map_cis(genotype_df, pgr.variant_df, phenotype_df, phenotype_pos_df, covariates_df=covariates_df, seed=42, warn_monomorphic=False)
post.calculate_qvalues(cis_df, fdr=0.05, qvalue_lambda=0.85)
pval_dict = cis_df['pval_nominal_threshold'].to_dict()
qval_dict = cis_df['qval'].to_dict()
susie_genotype_df, susie_variant_df = prepare_susie_genotypes(pgr, phenotype_df.columns, variant_df, covariates_df)
susie_df = susie.map(
    susie_genotype_df,
    susie_variant_df,
    phenotype_df,
    phenotype_pos_df,
    covariates_df,
    maf_threshold=0.01,
    estimate_residual_variance=False,
    warn_monomorphic=True,
)
susie_df.to_csv(prefix + ".susie.eqtl.txt",sep="\t")
indep_df = cis.map_independent(genotype_df, pgr.variant_df, cis_df, phenotype_df, phenotype_pos_df, covariates_df)
indep_df.to_csv(prefix + ".cond.eqtl.txt",index=False,sep="\t")

pairs_df['pval_nominal_threshold'] = pairs_df["phenotype_id"].map(pval_dict)
pairs_df['qval'] = pairs_df["phenotype_id"].map(qval_dict)
sig_pairs_df = pairs_df[(pairs_df['pval_nominal'] <= pairs_df['pval_nominal_threshold']) & (pairs_df['qval']<=0.05)]
sig_pairs_df.to_csv(prefix + ".eqtl.txt",index=False,sep="\t")
sig_top_df = sig_pairs_df.sort_values(by=['pval_nominal'], ascending=[True]).groupby('phenotype_id').first()
sig_top_df.to_csv(prefix + ".top.eqtl.txt",sep="\t")
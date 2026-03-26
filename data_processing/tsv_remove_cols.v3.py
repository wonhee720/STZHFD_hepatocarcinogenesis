# 24.05.21 - LWH
# script to remove columns from tsv format except for essential columns for vcf
# This is required to tsvtovcf the BotSeq filter results for additional annotation
# Revised after server breakdown 

import pandas as pd
import sys

tsv_path = sys.argv[1]
vcf_path = sys.argv[2]
pair = sys.argv[3]
tumor = pair.split("-")[0]
normal = pair.split("-")[1]

df = pd.read_csv(tsv_path, sep="\t", header=0, dtype={'CHROM':str, 'POS':int,'REF':str,'ALT':str})

df = df.rename(columns={'CHROM':'#CHROM'})

df_out = df[['#CHROM','POS','ID','REF','ALT','QUAL','FILTER']]

df_out['FILTER'] = 'PASS' # If not changed, vep annotation error occurs due to no header describing "str10" after tsvtovcf
df_out["AS_FilterStatus"] = "SITE"
df_out[f'GT:::{tumor}'] = "."
df_out[f'GT:::{normal}'] = "."

df_out.to_csv(vcf_path, sep="\t", index=False, header=True)
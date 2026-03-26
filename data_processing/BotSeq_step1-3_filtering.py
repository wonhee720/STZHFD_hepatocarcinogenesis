import os
import sys
import re
import copy
import yaml
import array
import warnings
import pysam 
import cyvcf2
# import igv
import allel
import time
import tempfile
import subprocess
import shlex
import pyranges as pr
import pickle as pkl
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from venn import venn
from matplotlib_venn import venn2
from collections import defaultdict
from collections import Counter
from scipy.stats import norm
from rpy2.robjects import pandas2ri
import rpy2.robjects as ro
from pandas.api.types import CategoricalDtype
from Bio import SeqIO
from PIL import Image
from IPython.display import display
import matplotlib.font_manager as fm
import scipy.stats as stat
from matplotlib.legend_handler import HandlerTuple
import matplotlib.font_manager
import logging

import scripts

chromosomes = [str(i) for i in list(range(1, 20)) + ['X', 'Y']]
chrom_cat_type = CategoricalDtype(categories=chromosomes, ordered=True)

def sampleNameBam(bamFile):
    """get @RG SM: information as sample name from BAM header"""
    bam = pysam.AlignmentFile(bamFile)
    name = bam.header['RG'][0]['SM']
    return name

std=150
trim_bp=0

def filter(info_list,n_info):

	if info_list=="NA":
		return 2, []
	block_rinfo=info_list.split(',')

	if n_info=="NA" and block_rinfo[0]!="NA":
		return 1, []
	if float(n_info)<3:
		return 1 ,[]
	vaf=float(block_rinfo[2])/(float(n_info))
	if int(block_rinfo[2])<3:
		if vaf>0.9:
			pass
		else:
			return 1, []

	if (float(block_rinfo[1])+float(block_rinfo[2]))==0:
		return 1, []
    
	if vaf<0.9:
		return "vaf error", []

	if float(block_rinfo[4])<30:
		return "MQ error", []

	if block_rinfo[6]=="NA" or block_rinfo[9]=="NA":

		return "dist error", []
	if float(block_rinfo[6])<trim_bp or float(block_rinfo[9])<trim_bp: # modified to receive trimming length as input
		return "dist error", []
	if float(block_rinfo[11])>=std:
		return "NM error", []

	return 0, block_rinfo[6]



def assembly_filter(info_list):
	if info_list=="NA":
		return 2
	block_rinfo=info_list.split(",")
	if float(block_rinfo[8])>=2:
		return 1
	return 0

def clip_filter(info_list):
	block_rinfo=info_list.split(",")
	if float(block_rinfo[3])>0.2:
		return 1
	elif float(block_rinfo[0])==0 and float(block_rinfo[1])==0:
		return 2
	return 0

def baseqfilter(info_list):
	block_rinfo=info_list
	if block_rinfo=="NA":
		return 1
	elif float(block_rinfo)<20: ### Need to optimize this threshold 
		return 2
	return 0



###### Step1. Filer with trimming ###### 
df = scripts.vcf.tidydf(path).df

df = df.astype({'Distance_from_template_end':float, 'Loca_left_from_medial_reverse':float, 'Loca_right_from_medial_forward':float, 'Loca_left_from_template_end':float,
             'Loca_right_from_template_end':float, 'F1R2_NM':float, 'F2R1_NM':float})

# Trim 35bp from both lateral ends in both forward & reverse reads
# Can change this value and check different results, but does not differ greatly
df = df[~(df['Distance_from_template_end']<35)]

# Filter out NM tag higher than 5
df = df[~((df['F1R2_NM']>5)|(df['F2R1_NM']>5))]

fasta = pysam.FastaFile("GRCm38.p6.all_upper_edited.majorchr.fa")



df[['context_3', 'substitution']] = df.apply(lambda x: scripts.sig.context_3(fasta, x['CHROM'], x['POS'], x['ALT']), axis=1, result_type='expand')


###### Step2. Filer with annotated information ###### 

df["C57BL_6NJ_vaf"] = df["C57BL_6NJ_vaf"].fillna(0).astype(float)
df["dbSNP"] = df["C57BL_6NJ_vaf"] > 0

query_string = '(pon_vafPct < 1)'
df = df.query(query_string, engine='python')
df = df[(~df['dbSNP']) & (df[f"vaf_all:::{normal}"] < 0.05)]


###### Step3. Filering mutations also found in unmatched samples ######

 merged_snvs = scripts.vcf.tidydf("snvs.annotfilter.merged.readinfo.v2.vcf.gz") # vcf containing all mutations from all BotSeq samples to filter out project specific sequencing errors 
 merged_snvs_df = merged_snvs.df

 for tumor in tumor_id_list:
    rest_of_samples = copy.deepcopy(sample_id_list)
    rest_of_samples.remove(tumor)

    var_read_list = [f"var_read_all:::{x}" for x in rest_of_samples]
    merged_snvs_df[f"PON_for_{tumor}"] = merged_snvs_df[var_read_list].apply(np.sum, axis=1)

df = df.merge(merged_snvs_df[["CHROM","POS","REF","ALT",f"PON_for_{tumor}"]], on=["CHROM","POS","REF","ALT"], how="left")

df = df[df[f"PON_for_{tumor}"]<2] 

df.to_csv(f"fin.filtered.modi.vep.readinfo.dbsnp.pon.annotfilter.mergefilter.vcf", sep="\t", index=False) # Fianl vcf
 

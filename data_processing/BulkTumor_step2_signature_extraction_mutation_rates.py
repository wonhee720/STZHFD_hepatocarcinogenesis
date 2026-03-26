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


df_sig = pd.read_csv("path.to.filtered.vcf", sep="\t", header=0)
df_sig[['context_3', 'substitution']] = df_sig.apply(lambda x: scripts.sig.context_3(fasta, x['CHROM'], x['POS'], x['ALT']), axis=1, result_type='expand')

result = scripts.sig.sample_decomposition(scripts.sig.data_generation_96(df=df, column_name='context_3', sample_id=str(pair+" "+ "custom trimming")), genome_build = "mm10", model='mSTAM',
                                         de_novo='denovo_mSTAM_Tumor_Org')

sig_result_dfs_denovo = result[2]


sig_dict = {}
tSNV_count = df_sig.shape[0]

for sig_no in list(sig_result_dfs_denovo['Signature']):
    prop = float(list(sig_result_dfs_denovo[sig_result_dfs_denovo['Signature'] == sig_no].loc[:,'prop'])[0].rstrip("%"))
    sig_dict[sig_no] = (prop/100) * tSNV_count
    

genome = pd.read_csv("genome.txt", "\t", header=None)
# Subtract X, Y chromosome from (total haploid) x 2
whole_genome = genome[1].sum()*2 - genome.loc[20,1] - genome.loc[19,1]

# Coverage in Mbp
path = f"{x}/{x}.fin.covered_region.txt" # Regions with at least 5 reads
f = open(path,'r')
lines = f.readlines()
line = lines[78]

perct = line.split(" ")[8][:-1]
tumor_coverage = whole_genome*(float(perct)/100)/1000000

mutrate_dicts = {}
for sig in ['SBS-A','SBS-C','SBS-D','SBS-E']:
    
    mutrate_dicts[sig] = sig_dict[sig]/tumor_coverage # Mutation rate (per Mbp)
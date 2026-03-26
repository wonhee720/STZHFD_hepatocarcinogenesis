import os
import sys
import re
import copy
import yaml
import array
import warnings
import pysam 
import cyvcf2
import copy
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
from matplotlib import font_manager
from matplotlib.colors import LogNorm
import seaborn as sns
from matplotlib_venn import venn2
from collections import defaultdict
from collections import Counter
from scipy.stats import norm
from scipy.stats import ttest_ind
from rpy2.robjects import pandas2ri
import rpy2.robjects as ro
from pandas.api.types import CategoricalDtype
from Bio import SeqIO
from PIL import Image
from IPython.display import display
from Bio import Phylo
import ete3
from ete3 import TreeStyle, Tree
from pprint import pprint
import matplotlib.font_manager as fm
import statsmodels.api as sm
import statistics
from scipy import stats
from scipy.stats import f_oneway
import sigProfilerPlotting as sigPlt
from SigProfilerExtractor import subroutines as sub
from SigProfilerMatrixGenerator.scripts import SigProfilerMatrixGeneratorFunc as matGen
from scipy.stats import chisquare
import logging

import scripts

chromosomes = [str(i) for i in list(range(1, 23)) + ['X', 'Y', 'MT']]
chrom_cat_type = CategoricalDtype(categories=chromosomes, ordered=True)

path = "path.to.vcf"
df = scripts.vcf.tidydf(path).df


# Filtering step 1 

df["C57BL_6NJ_vaf"] = df["C57BL_6NJ_vaf"].fillna(0).astype(float) # from dbSNP known germline sites
df["dbSNP"] = df["C57BL_6NJ_vaf"] > 0

df = df[(~df['dbSNP']) & (df[f"vaf_all:::{normal_sample}"] < 0.05)] # Filter out those found in matched normal sample


# Filtering step 2

df["TN_more_than_5"] = (df["Tumor_Depth"] > 5) & (df["Normal_Depth"] > 5)  # Filter out low depth areas
df=df[df["TN_more_than_5"] == True]

df = df
df = df[(df[f"var_read_lowqual:::{tumor_original}"] + df[f"other_read_highqual:::{tumor_original}"] + df[f"other_read_lowqual:::{tumor_original}"] 
           < df[f"var_read_all:::{tumor_original}"] * 0.75)]

df = df[df[f"var_meanMQ_all:::{tumor_original}"]>=40]
df = df[df[f"ref_meanMQ_all:::{normal_original}"]>=40]


df.to_csv("path.to.filtered.vcf", sep="\t", index=False)
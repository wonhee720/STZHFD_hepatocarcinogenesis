#!/home/users/wonhee720/anaconda3/envs/genome_new/bin/python

# Filter script after hard trim 5bp (trimming 5bp from both ends of forward andr reverse reads)
# Filters 35bp from template ends 
# Filters NM tag > 5 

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

import scripts

chromosomes = [str(i) for i in list(range(1, 20)) + ['X', 'Y']]
chrom_cat_type = CategoricalDtype(categories=chromosomes, ordered=True)


with open ("/home/users/wonhee720/Projects/08_mSTAM_BS/sample_config.yaml") as file:
    sample_yaml = yaml.safe_load(file)
    sample_id_list = list(sample_yaml['sample'].keys())
    pair_id_list = list(sample_yaml['pair'].keys())
    tumor_id_list = list(sample_yaml['tumor'].keys())
#    original_id_dict = dict(sample_yaml['original'])


trim = [0,5,10,15,20,30,50,100]
hardtrim = [0,5,10,15,20,30,50]


def sampleNameBam(bamFile):
    """get @RG SM: information as sample name from BAM header"""
    bam = pysam.AlignmentFile(bamFile)
    name = bam.header['RG'][0]['SM']
    return name


font_path = "/home/users/wonhee720/anaconda3/envs/genome_new/lib/python3.8/site-packages/matplotlib/mpl-data/fonts/ttf/arial.ttf"
font_name = fm.FontProperties(fname=font_path).get_name()
fasta = pysam.FastaFile("/home/users/wonhee720/tools/References/GRCm38_mm10_references/GRCm38.p6.all_upper_edited.majorchr.fa")

plt.rcParams['font.family'] = font_name
plt.rcParams['font.size'] = '16'

mut_types = ['A>C', 'A>G', 'A>T', 'C>A', 'C>G', 'C>T', 'G>A', 'G>C', 'G>T', 'T>A', 'T>C', 'T>G']
sig_palette = sns.color_palette(n_colors=12)


### Functions ###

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


pair = sys.argv[1]
input_snv_path = sys.argv[2]

df = pd.read_csv(input_snv_path, sep="\t", header=0)


for k, row in df.iterrows():
    normal_info=row[9].split(':')

    if int(normal_info[4])>=1:
            continue

    F1R2_info=row[12].split(';')
    F2R1_info=row[13].split(';')
    
    F1R2_assembly_info=row[16].split(';')
    F2R1_assembly_info=row[17].split(';')
    
    type="NA"
    
    F1R2_tot_n_info=row[20].split(";")
    F2R1_tot_n_info=row[21].split(";")
    
    F1R2_dist_info=row[25].split(";")
    F2R1_dist_info=row[26].split(";")
    
    F1R2_baseq_info=row[29].split(";")
    F2R1_baseq_info=row[30].split(";")
    
    asmble_stat=0
    
    for i in range(0,len(row[12].split(";"))):
        
        try:
            assembly_filter(F1R2_assembly_info[i])
            assembly_filter(F2R1_assembly_info[i])
        except:
            asmble_stat=1
            break
        
        if (filter(F1R2_info[i], F1R2_tot_n_info[i]))[0]==0 and assembly_filter(F1R2_assembly_info[i])==0 and baseqfilter(F1R2_baseq_info[i])==0 and (filter(F2R1_info[i], F2R1_tot_n_info[i]))[0]==0 and assembly_filter(F2R1_assembly_info[i])==0 and baseqfilter(F2R1_baseq_info[i])==0:
            type="DS_mut"
            break

        elif ((filter(F1R2_info[i], F1R2_tot_n_info[i]))[0]==0 and assembly_filter(F1R2_assembly_info[i])==0 and (filter(F2R1_info[i], F2R1_tot_n_info[i]))[0]==0 and assembly_filter(F2R1_assembly_info[i])==0) and (baseqfilter(F1R2_baseq_info[i])!=0 or baseqfilter(F2R1_baseq_info[i])!=0):
            type="filter"
            break

        elif (filter(F1R2_info[i],F1R2_tot_n_info[i])==1 and  filter(F2R1_info[i],F2R1_tot_n_info[i])==0 and assembly_filter(F2R1_assembly_info[i])==0) or (filter(F1R2_info[i],F1R2_tot_n_info[i])==0 and assembly_filter(F1R2_assembly_info[i])==0 and filter(F2R1_info[i],F2R1_tot_n_info[i])==1):
            type="SS_mut"
            break
        
        elif (filter(F1R2_info[i],F1R2_tot_n_info[i])==2 and assembly_filter(F1R2_assembly_info[i])==2 and  filter(F2R1_info[i],F2R1_tot_n_info[i])==0 and assembly_filter(F2R1_assembly_info[i])==0) or (filter(F1R2_info[i],F1R2_tot_n_info[i])==0 and assembly_filter(F1R2_assembly_info[i])==0 and filter(F2R1_info[i],F2R1_tot_n_info[i])==2 and assembly_filter(F2R1_assembly_info[i])==2):
            type="only_SS_lib_mut"
            break
        else:
            type="NA"
            
    F1R2_loc_info = F1R2_info[i].split(",")
    F2R1_loc_info = F2R1_info[i].split(",")
    
    if type=="NA":
        print("NA")

    if type=="DS_mut":
        #print(str(row[0]) + "\t" + str(row[1]) +  "\t" + str(F1R2_dist_info[i])+"\t"+(F2R1_dist_info[i])+"\t"+(F1R2_loc_info[6])+"\t"+ 
        #      (F1R2_loc_info[9]) + "\t" + (F2R1_loc_info[6]) + "\t" + (F2R1_loc_info[9]))
        
        if F1R2_dist_info[i].split(",")[0] == 'NA':
            df.loc[k,'Forward'] = False
            
        else:
            df.loc[k,'Forward'] = True
            
        
        if F1R2_dist_info[i].split(",")[1] == 'NA':
            df.loc[k,'Reverse'] = False
        else:
            df.loc[k,'Reverse'] = True
        
        
        # Insert NM value into new column
        df.loc[k, 'F1R2_NM'] = F1R2_loc_info[11]
        df.loc[k, 'F2R1_NM'] = F2R1_loc_info[11]
        
        # Insert BQ value into new column
        df.loc[k,'F1R2_BQ'] = F1R2_baseq_info[i]
        df.loc[k,'F2R1_BQ'] = F2R1_baseq_info[i]
        
        # Insert new values into the new column (Location from left end of template, location from right end of template, minimal distance from template end)
        # Cases where calls are located in only forward reads
        
        if (F1R2_dist_info[i].split(",")[0] != 'NA') & (F1R2_dist_info[i].split(",")[1] == 'NA'):
            df.loc[k, 'Loca_left_from_template_end']= F1R2_loc_info[6]
            df.loc[k, 'Loca_right_from_medial_forward'] = F1R2_loc_info[9]
            df.loc[k, 'Distance_from_template_end'] = F1R2_loc_info[6]
        
            
        # Cases where calls are located in only reverse reads
        elif (F1R2_dist_info[i].split(",")[0] == 'NA') & (F1R2_dist_info[i].split(",")[1] != 'NA'):
            df.loc[k, 'Loca_right_from_template_end']= F1R2_loc_info[9]
            df.loc[k, 'Loca_left_from_medial_reverse'] = F1R2_loc_info[6]
            df.loc[k, 'Distance_from_template_end'] = F1R2_loc_info[9]   
        
        
        # Cases where calls are located in both forward and reverse reads
        else:
            forward_left_dist = float(F1R2_dist_info[i].split(",")[0])
            reverse_left_dist = float(F1R2_dist_info[i].split(",")[1])
            
            # Template length longer than 151
            if (forward_left_dist!=reverse_left_dist):
                read_length = 151
                template_length = forward_left_dist + (read_length - reverse_left_dist)
                df.loc[k,'Loca_left_from_template_end'] = forward_left_dist
                df.loc[k, 'Loca_right_from_medial_forward'] = 151-forward_left_dist
                df.loc[k,'Loca_right_from_template_end'] = template_length - forward_left_dist
                df.loc[k, 'Loca_left_from_medial_reverse'] = 151-(template_length - forward_left_dist)
                
                df.loc[k, 'Distance_from_template_end'] = min(forward_left_dist, template_length - forward_left_dist)
                
            # Template length equal to or less than 151
            else:
                # Use max location information (median is skewed due to forward-reverse read interactive effect)
                read_length = (int(F1R2_loc_info[7]) + int(F1R2_loc_info[10]) + 1)
                template_length = read_length
                df.loc[k,'Loca_left_from_template_end'] = forward_left_dist
                df.loc[k, 'Loca_right_from_medial_forward'] = template_length-forward_left_dist
                df.loc[k,'Loca_right_from_template_end'] = template_length - forward_left_dist
                df.loc[k, 'Loca_left_from_medial_reverse'] = forward_left_dist
                
                df.loc[k, 'Distance_from_template_end'] = min(forward_left_dist, template_length - forward_left_dist)
        
        
    elif type=="SS_mut":
        print("SS_mut")
        
    elif type=="only_SS_lib_mut":
        print("only_SS_lib_mut")
        
    elif type=="filter":
        print("filter")
        
    if asmble_stat ==1:
        continue
        
    continue
 

df.rename(columns={'#CHROM':'CHROM'}, inplace=True)
df['base_change'] = df['REF'] + ">" + df['ALT']


### Signature plot according to different trimming legnth at both template ends (soft trim) ###

df = df[~df['Distance_from_template_end'].isna()]
df = df.astype({'Distance_from_template_end':float, 'Loca_left_from_medial_reverse':float, 'Loca_right_from_medial_forward':float, 'Loca_left_from_template_end':float,
             'Loca_right_from_template_end':float})
df_filtered = {}

for bp in trim:
    bp = int(bp)
    df_trimmed = df[~(df['Distance_from_template_end']<bp)]

    df_trimmed[['context_3', 'substitution']] = df.apply(lambda x: scripts.sig.context_3(fasta, x['CHROM'], x['POS'], x['ALT']), axis=1, result_type='expand')
    
    df_filtered[bp] = df_trimmed


for bp in trim:
    result = scripts.sig.sample_decomposition(scripts.sig.data_generation_96(df=df_filtered[bp], column_name='context_3',sample_id=str(pair+" "+ f"{bp} bp trimmed")), 
                                                                                 model='mSTAM', genome_build = "mm10")
    display(result[0])
    result[0].save(f'/home/users/wonhee720/Projects/08_mSTAM_BS/06_results/signature/softtrim{bp}/{pair}_{bp}trim_SBS_signature.png')




### Mutation distribution along the insert plot according to differing trimming bp ###

for bp, v in df_filtered.items():
    df_tmp = v[v['Forward']==True]
    sns.displot(data=df_tmp, x='Loca_left_from_template_end', kde=True, color = '#ff6699', bins=30)
    sample = pair.split('-')[0]
    plt.suptitle(f"Distribution of mutation in {sample} with {bp} bp trimmed")
    plt.xlabel("Distance from left-end in forward read")
    plt.tight_layout()
    plt.savefig(f"/home/users/wonhee720/Projects/08_mSTAM_BS/06_results/dist_distribution/softtrim{bp}/{pair}_mut_dist_Fread.png", bbox_inches = "tight", dpi=300)
    plt.show()


for bp, v in df_filtered.items():
    for mut, color in zip(mut_types, sig_palette):
        # Mutation distribution per base change type
        df_tmp = v[v['base_change']==mut]
        df_tmp = df_tmp[df_tmp['Forward']==True]
        sns.displot(data=df_tmp, x='Loca_left_from_template_end', kde=True, color = color, bins=30)
        sample = pair.split('-')[0]
        modi_mut = "_".join(mut.split(">"))
        plt.suptitle(f"Distribution of {modi_mut} mutation in {sample} with {bp} bp trimmed")
        plt.xlabel("Distance from left-end in forward read")
        plt.tight_layout()            
        plt.savefig(f"/home/users/wonhee720/Projects/08_mSTAM_BS/06_results/dist_distribution/softtrim{bp}/{pair}_{modi_mut}_mut_dist_Fread.png", bbox_inches = "tight", dpi=300)
        plt.show()


for bp, v in df_filtered.items():
    df_tmp = v[v['Reverse']==True]
    sns.displot(data=df_tmp, x='Loca_right_from_template_end', kde=True, color = '#6699ff', bins=30)
    sample = pair.split('-')[0]
    plt.suptitle(f"Distribution of mutation in {sample} with {bp} bp trimmed")
    plt.xlabel("Distance from right-end in reverse read")
    plt.tight_layout()
    plt.savefig(f"/home/users/wonhee720/Projects/08_mSTAM_BS/06_results/dist_distribution/softtrim{bp}/{pair}_mut_dist_Rread.png", bbox_inches = "tight", dpi=300)
    plt.show()


for bp, v in df_filtered.items():
    for mut, color in zip(mut_types, sig_palette):
        # Mutation distribution per base change type
        df_tmp = v[v['base_change']==mut]
        df_tmp = df_tmp[df_tmp['Reverse']==True]
        sns.displot(data=df_tmp, x='Loca_right_from_template_end', kde=True, color = color, bins=30)
        sample = pair.split('-')[0]
        modi_mut = "_".join(mut.split(">"))
        plt.suptitle(f"Distribution of {modi_mut} mutation in {sample} with {bp} bp trimmed")
        plt.xlabel("Distance from right-end in reverse read")
        plt.tight_layout()
        plt.savefig(f"/home/users/wonhee720/Projects/08_mSTAM_BS/06_results/dist_distribution/softtrim{bp}/{pair}_{modi_mut}_mut_dist_Rread.png", bbox_inches = "tight",dpi=300)
        plt.show()



###################### Making final filtered outcomes ####################

















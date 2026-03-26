# 22.09.16
# script for calculating adjusted depth excluding trimmed areas for mutation rate analysis
# Trim 5bp at both ends of both forward & reverse reads

import pandas as pd
import sys

path_depth = sys.argv[1]
path_depth_trim5bp = sys.argv[2]

df = pd.read_csv(path_depth, sep="\t", header=0, 
	dtype={'CHR1':str, 'POS1':int, 'POS2':int, 'POS3':int,'POS4':int, 'CHR2':str})

df['POS1'] = df['POS1']+5
df['POS2'] = df['POS2']-5
df['POS3'] = df['POS3']+5
df['POS4'] = df['POS4']-5

df.to_csv(path_depth_trim5bp, sep="\t", header=True, index=False)
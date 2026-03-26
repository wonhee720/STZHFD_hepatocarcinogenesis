# 2022.08.17
# modified for LWH Bot-seq in mSTAM
# No "m" character in front of the chromosome names
# Chrom X = Chrom 20 / Chrom Y = Chrom 21

import sys

vcf_file=file(sys.argv[1])
vcf_line=vcf_file.readline().rstrip()

chrom=[]

for i in range(1,22):
	chrom.append(str(i))


while "##" in vcf_line:
	vcf_line=vcf_file.readline().rstrip()
	continue

header=vcf_line
vcf_line=vcf_file.readline().rstrip()
prev_chr=""
n=0
while vcf_line:
#	print vcf_line
	vcf_info=vcf_line.split("\t")
	if vcf_info[0]=="X" or vcf_info[0]=="Y":
		cur_chr=vcf_info[0].replace("X","20").replace("Y","21")
	elif len(vcf_info[0])==1 :
		cur_chr="0"+vcf_info[0]
	else:
		cur_chr=vcf_info[0]
	if prev_chr!=cur_chr:
		if n==0:
			out_file=file(sys.argv[1].replace(".vcf",".%s.vcf"%(cur_chr)),"w")
			out_file.write(header+"\n")
		else:
			out_file.close()
			out_file=file(sys.argv[1].replace(".vcf",".%s.vcf"%(cur_chr)),"w")
			out_file.write(header+"\n")
	out_file.write(vcf_line+"\n")
	prev_chr=cur_chr
	vcf_line=vcf_file.readline().rstrip()
	n+=1
	if n%1000==0:
		print n
	continue



# 22.08.23
# modified by LWH 
# Need to optimize baseqfilter threshold. BQ is quite low after BQSR in BotSeq samples
# Modified to receive trimming length as input

import sys
##for v12.info.txt#
std=150
trim=int(sys.argv[2])

def filter(info_list,n_info):
#	print "filter"
#	print info_list
#	print n_info
#	raw_input()
	if info_list=="NA":
		return 2, []
	block_rinfo=info_list.split(',')
##0,0,NA,NA : deletion
##deletion
	if n_info=="NA" and block_rinfo[0]!="NA":
#		print "hit"
#		print block_rinfo[0]
		return 1, []
	if float(n_info)<3:
		return 1 ,[]
	vaf=float(block_rinfo[2])/(float(n_info))
	if int(block_rinfo[2])<3:
#		if block_rinfo[1]==1
		if vaf>0.9:
			pass
		else:
			return 1, []

##0,0,NA,NA : deletion
##deletion
	
	if (float(block_rinfo[1])+float(block_rinfo[2]))==0:
		return 1, []
##low_variant_count
##vaf
	if vaf<0.9:
		return "vaf error", []
##mapping_quality
	if float(block_rinfo[4])<30:
		return "MQ error", []
##length_from_end
	if block_rinfo[6]=="NA" or block_rinfo[9]=="NA":
#		print info_list
		return "dist error", []
	if float(block_rinfo[6])<trim or float(block_rinfo[9])<trim: # modified to receive trimming length as input
		return "dist error", []
	if float(block_rinfo[11])>=std:
		return "NM error", []
#	if float(block_rinfo[4].split(
	return 0, block_rinfo[6]



def assembly_filter(info_list):
#	print "assembly_filter_info_list"
#	print info_list
	if info_list=="NA":
		return 2
	block_rinfo=info_list.split(",")
	if float(block_rinfo[8])>=2:
		return 1
	return 0

def clip_filter(info_list):
#	print info_list
	
	block_rinfo=info_list.split(",")
	if float(block_rinfo[3])>0.2:
		return 1
	elif float(block_rinfo[0])==0 and float(block_rinfo[1])==0:
		return 2
	return 0

def baseqfilter(info_list):
	print info_list
	block_rinfo=info_list
	if block_rinfo=="NA":
		return 1
#	elif float(block_rinfo)<30: 
	elif float(block_rinfo)<20: ### Need to optimize this threshold 
		return 2
	return 0

vcf_file=file(sys.argv[1])
vcf_line=vcf_file.readline().rstrip()
head=vcf_line

out_file1=file(sys.argv[1]+".DS_mut.v5.%s.%s.filtered.vcf"%(std,trim),"w")
out_file2=file(sys.argv[1]+".SS_mut.v5.%s.%s.filtered.vcf"%(std,trim),"w")
out_file3=file(sys.argv[1]+".only_SS_lib_mut.v5.%s.%s.filtered.vcf"%(std,trim),"w")
out_file4=file(sys.argv[1]+".NA.%s.%s.vcf"%(std,trim),"w")
out_file5=file(sys.argv[1]+".%s.out.vcf"%(trim),"w")

out_file1.write(head+"\t"+"F1R2_dist(r1,r2)\tF2R1_dist(r1,r2)"+"\n")
out_file2.write(head+"\n")
out_file3.write(head+"\n")
out_file4.write(head+"\n")
out_file5.write(head+"\t"+"F1R2_dist(r1,r2)\tF2R1_dist(r1,r2)"+"\n")

#out_file.write(vcf_line+"\ttype\n")
vcf_line=vcf_file.readline().rstrip()

if "#" in vcf_line:
	vcf_line=vcf_file.readline().rstrip()
	

while vcf_line:
	vcf_info=vcf_line.split('\t')
	if "GL00" in vcf_info[0]  or vcf_info[0]=="MT":
		vcf_line=vcf_file.readline().rstrip()
		continue

        normal_info=vcf_info[9].split(':')
#	print vcf_line
#	print normal_info
        if int(normal_info[4])>=1:
                vcf_line=vcf_file.readline().rstrip()
                continue

	
	F1R2_info=vcf_info[12].split(';')
	F2R1_info=vcf_info[13].split(';')

	F1R2_assembly_info=vcf_info[16].split(';')
	F2R1_assembly_info=vcf_info[17].split(';')
	type="NA"
#	print vcf_info
#	print vcf_info[20]
#	print vcf_info[21]
	F1R2_tot_n_info=vcf_info[20].split(";")
	F2R1_tot_n_info=vcf_info[21].split(";")


	F1R2_dist_info=vcf_info[25].split(";")
	F2R1_dist_info=vcf_info[26].split(";")
#
#	print vcf_info
#	print vcf_info[32]
#	print vcf_info[33]
#	F1R2_clip_info=vcf_info[32].split(";")
#	F2R1_clip_info=vcf_info[33].split(";")

	F1R2_baseq_info=vcf_info[29].split(";")
	F2R1_baseq_info=vcf_info[30].split(";")

#	print vcf_info
#	print F1R2_tot_n_info
#	print F1R2_dist_info
#	print F1R2_baseq_info
#	print vcf_info[20]
#	print vcf_info[24]
#	print vcf_info[28]
#	raw_input()
#	print F1R2_dist_info
#	print F2R1_dist_info
#	raw_input()
	asmble_stat=0
	for i in range(0,len(vcf_info[12].split(";"))):
#		print vcf_info
#		print("return")
#		print(filter(F1R2_info[i]))
#		print(filter(F2R1_info[i]))
#		print F1R2_info[i]
#		print F2R1_info[i]
#	       raw_input()
#	       F1R2_info[i]
#		print vcf_info
#		print i
		try:
			assembly_filter(F1R2_assembly_info[i])
			assembly_filter(F2R1_assembly_info[i])
		except:
			asmble_stat=1
			break
		"""
		print vcf_info
		print i
		print "info"
		print F1R2_info[i]
		print F2R1_info[i]
		print "assembly_info"
		print F1R2_assembly_info
		print F2R1_assembly_info
		print F1R2_assembly_info[i]
		print F2R1_assembly_info[i]
		print "n_info"
		print F1R2_tot_n_info
		print F2R1_tot_n_info
		print filter(F1R2_info[i], F1R2_tot_n_info[i])
#		print raw_input()
		"""
#		print clip_filter(F1R2_clip_info[i])
#		print clip_filter(F2R1_clip_info[i])
#		raw_input()
		if (filter(F1R2_info[i], F1R2_tot_n_info[i]))[0]==0 and assembly_filter(F1R2_assembly_info[i])==0 and baseqfilter(F1R2_baseq_info[i])==0 and (filter(F2R1_info[i], F2R1_tot_n_info[i]))[0]==0 and assembly_filter(F2R1_assembly_info[i])==0 and baseqfilter(F2R1_baseq_info[i])==0:
			type="DS_mut"
#			print type
#			print "hit"
			break

#		elif ((filter(F1R2_info[i], F1R2_tot_n_info[i]))[0]==0 and assembly_filter(F1R2_assembly_info[i])==0 and (filter(F2R1_info[i], F2R1_tot_n_info[i]))[0]==0 and assembly_filter(F2R1_assembly_info[i])==0) and (clip_filter(F1R2_clip_info[i])!=0 or clip_filter(F2R1_clip_info[i])!=0):
#			type="filter"
#			print type
#			print "hit"
#			break
		elif ((filter(F1R2_info[i], F1R2_tot_n_info[i]))[0]==0 and assembly_filter(F1R2_assembly_info[i])==0 and (filter(F2R1_info[i], F2R1_tot_n_info[i]))[0]==0 and assembly_filter(F2R1_assembly_info[i])==0) and (baseqfilter(F1R2_baseq_info[i])!=0 or baseqfilter(F2R1_baseq_info[i])!=0):
			type="filter"
#			print type
#			print "hit"
			break

		elif (filter(F1R2_info[i],F1R2_tot_n_info[i])==1 and  filter(F2R1_info[i],F2R1_tot_n_info[i])==0 and assembly_filter(F2R1_assembly_info[i])==0) or (filter(F1R2_info[i],F1R2_tot_n_info[i])==0 and assembly_filter(F1R2_assembly_info[i])==0 and filter(F2R1_info[i],F2R1_tot_n_info[i])==1):
			type="SS_mut"
			break
		
		elif (filter(F1R2_info[i],F1R2_tot_n_info[i])==2 and assembly_filter(F1R2_assembly_info[i])==2 and  filter(F2R1_info[i],F2R1_tot_n_info[i])==0 and assembly_filter(F2R1_assembly_info[i])==0) or (filter(F1R2_info[i],F1R2_tot_n_info[i])==0 and assembly_filter(F1R2_assembly_info[i])==0 and filter(F2R1_info[i],F2R1_tot_n_info[i])==2 and assembly_filter(F2R1_assembly_info[i])==2):
			type="only_SS_lib_mut"
			break
		else:
			type="NA"
#	       if type!="NA":
#		       break
#	print type
#       raw_input()
	print "1"
	print type
	if type=="NA":
		out_file4.write(vcf_line+"\t"+str(filter(F1R2_info[i],F1R2_tot_n_info[i]))+"\t"+str(filter(F2R1_info[i],F2R1_tot_n_info[i]))+"\n")
#		vcf_line=vcf_file.readline().rstrip()
#		continue
	if type=="DS_mut":
		out_file1.write(vcf_line+"\t"+str(F1R2_dist_info[i])+"\t"+(F2R1_dist_info[i])+"\n")
		print "1"
	elif type=="SS_mut":
		out_file2.write(vcf_line+"\n")
	elif type=="only_SS_lib_mut":
		out_file3.write(vcf_line+"\n")
	elif type=="filter":
		print "2"
#		raw_input()
		out_file5.write(vcf_line+"\t"+str(F1R2_dist_info[i])+"\t"+(F2R1_dist_info[i])+"\n")
	print "a"
	if asmble_stat==1:
#		print vcf_line
#		print assembly_filter(F1R2_assembly_info[i])
#		print assembly_filter(F2R1_assembly_info[i])
#		raw_input()
		vcf_line=vcf_file.readline().rstrip()
#		out_file4.write(vcf_line+"\n")
		continue
#	out_file.write(vcf_line+"\t"+type+"\n")


#       for rinfo in vcf_info[10].split(';'):
#	       print rinfo
#	       if filter(rinfo) ==1:
#		       continue
#	       else:
#		       out_file.write(vcf_line+'\n')
#	print vcf_line
	vcf_line=vcf_file.readline().rstrip()
	continue

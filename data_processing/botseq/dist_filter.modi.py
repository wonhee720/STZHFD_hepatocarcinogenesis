import sys

vcf_file=file(sys.argv[1])
vcf_line=vcf_file.readline().rstrip()
out_file1=file(sys.argv[1]+".dist_filtered.vcf","w")
out_file2=file(sys.argv[1]+".dist_out.vcf","w")
out_file1.write(vcf_line+"\n")
out_file2.write(vcf_line+"\n")

vcf_line=vcf_file.readline().rstrip()


mut_list=["C>A","C>G","C>T","T>A","T>C","T>G"]
while vcf_line:
	vcf_info=vcf_line.split("\t")
	mt_type=vcf_info[3]+">"+vcf_info[4]
	F1R2_dist_info=vcf_info[32].split(",")
#	F2R1_dist_info=vcf_info[33].split(",")

	if mt_type in mut_list:
		if F1R2_dist_info[0]=="NA":
			out_file1.write(vcf_line+"\n")
		elif float(F1R2_dist_info[0])>=100: 
			out_file1.write(vcf_line+"\n")
		else:
			out_file2.write(vcf_line+"\n")
	else:
		if F1R2_dist_info[1]=="NA":
			out_file1.write(vcf_line+"\n")
		elif float(F1R2_dist_info[1])>50:
			out_file2.write(vcf_line+"\n")
		else:
			out_file2.write(vcf_line+"\n")
	vcf_line=vcf_file.readline().rstrip()
	continue
			
	
	

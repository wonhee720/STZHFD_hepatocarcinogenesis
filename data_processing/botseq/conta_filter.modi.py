# modified for mm10
# Primary hepatocyte BotSeq의 경우 이 step 그냥 건너뜀
# 2022.08.22 - LWH

import sys

vcf_file=file(sys.argv[1])
out_file1=file(sys.argv[1]+".cont_filtered.vcf","w")
#out_file2=file(sys.argv[1]+".cont_out.vcf","w")

vcf_line=vcf_file.readline().rstrip()

out_file1.write(vcf_line+"\n")
#out_file2.write(vcf_line+"\n")

vcf_line=vcf_file.readline().rstrip()



while vcf_line:
	vcf_info=vcf_line.split("\t")
	HEK_info=vcf_info[-1].split(";")
#	print HEK_info
	if int(HEK_info[1])>3:
		pass
		#out_file2.write(vcf_line+"\n")
	else:
		out_file1.write(vcf_line+"\n")
	vcf_line=vcf_file.readline().rstrip()
	continue

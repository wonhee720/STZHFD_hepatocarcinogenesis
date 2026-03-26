import sys

list_file=file(sys.argv[1])
list_line=list_file.readline().rstrip()

list_dic={}

while list_line:
	id=list_line.split(".snp")[0]
	if id in list_dic.keys():
		list_dic[id].append(list_line)
	else:
		list_dic[id]=[list_line]
	list_line=list_file.readline().rstrip()
	continue

for id in list_dic.keys():
	out_file=file(id+".snp.exclude.reheader.somatic.merged.vcf.v13.info.txt.v4.rasm","w")	
	i=0
	for fn in list_dic[id]:
		print fn
		vcf_file=file(fn)
		vcf_line=vcf_file.readline().rstrip()
		head=vcf_line
		while "#" in vcf_line:
			vcf_line=vcf_file.readline().rstrip()
		if i==0:
			out_file.write(head+"\n")
		while vcf_line:
			out_file.write(vcf_line+"\n")
			vcf_line=vcf_file.readline().rstrip()
			continue
		i+=1
		continue
	out_file.close()
	
				

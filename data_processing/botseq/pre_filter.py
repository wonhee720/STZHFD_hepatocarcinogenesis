import sys

txt_file=file(sys.argv[1])
n=0
out_file=file(sys.argv[1].replace(".vcf",".somatic.vcf"),"w")
txt_line=txt_file.readline()
out_file.write(txt_line)
txt_line=txt_file.readline()
while txt_line:
	if "MT" in txt_line or "GL00" in txt_line:
		txt_line=txt_file.readline()
		continue
	txt_info=txt_line.split("\t")
	if "SOMATIC" in txt_line:
		out_file.write(txt_line)
	txt_line=txt_file.readline()
	continue

#print n
	

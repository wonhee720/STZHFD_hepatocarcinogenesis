import sys

bed_file=file(sys.argv[1])
out_file=file(sys.argv[1].split(".s")[0]+".fin.covered_region.txt","w")
print sys.argv[1].split(".s")[0]+".fin.covered_region.txt"


bed_line=bed_file.readline().rstrip()
num=0
while bed_line:
	bed_info=bed_line.split("\t")
	length=(int(bed_info[2])-int(bed_info[1])+1)*int(bed_info[3])
	num=num+length
	bed_line=bed_file.readline().rstrip()
	continue

print "%s\t%s"%(sys.argv[1].split(".s")[0],str(num))
out_file.write("%s\t%s"%(sys.argv[1].split(".s")[0],str(num)))
out_file.close()

import sys

bed_file=file(sys.argv[1])
bed_file_overlap=file(sys.argv[2])
out_file=file(sys.argv[1].split(".s")[0]+".fin.covered_region.txt","w")
print sys.argv[1].split(".s")[0]+".fin.covered_region.txt"


bed_line=bed_file.readline().rstrip()
num=0
while bed_line:
	bed_info=bed_line.split("\t")
	length=(int(bed_info[2])-int(bed_info[1])+1)
	num=num+length
	bed_line=bed_file.readline().rstrip()
	continue

print num

bed_line_overlap=bed_file_overlap.readline().rstrip()
while bed_line_overlap:
	bed_info_overlap=bed_line_overlap.split("\t")
	length=(int(bed_info_overlap[2])-int(bed_info_overlap[1])+1-int(bed_info_overlap[3]))
	num=num+length
	bed_line_overlap=bed_file_overlap.readline().rstrip()
	continue

print num

print "%s\t%s"%(sys.argv[1].split(".s")[0],str(num))
out_file.write("%s\t%s"%(sys.argv[1].split(".s")[0],str(num)))
out_file.close()

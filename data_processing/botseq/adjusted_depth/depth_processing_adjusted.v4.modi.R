## 2022.09.17 last updated
## modified for mm10 by LWH
## modified to calculate adjusted depth. This script receives depth file which have been trimmed 5bp at each ends of all reads
## In this script, it takes additional filtering (trimming) at both ends of the read template (5' of forward read, 3' of reverse read) into account
## Receives trimmed bps at both ends of the read template as third argument

library(dplyr)
library(tidyverse)
args=commandArgs(trailingOnly=TRUE)
options(scipen=999)
#df<-read_tsv("/home/users/ayh/Projects/25_transplantation/06_botseq/210204/05_bam_depth/test.txt.depth.v8.txt",col_types=cols("CHR1"=col_character(),"CHR2"=col_character(),"F1R2(n,mq)"=col_character(),
#                                    "F2R1(n,mq)"=col_character(),
#                                    "F1R1(n,mq)"=col_character(),
#                                    "F2R2(n,mq)"=col_character()))

#df<-read_tsv("/home/users/ayh/Projects/25_transplantation/06_botseq/210204/05_bam_depth/YHA-cancer-HC06-S16L002-wgs-ILLUMINA.fmarked.realigned.recal.bam.depth.v8.txt",col_types=cols("CHR1"=col_character(),
 #                                                                                                                             "CHR2"=col_character(),
 #                                                                                                                             "F1R2(n,mq)"=col_character(),
 #                                                                                                                             "F2R1(n,mq)"=col_character(),
 #                                                                                                                             "F1R1(n,mq)"=col_character(),
 #                                                                                                                             "F2R2(n,mq)"=col_character()))

df<-read_tsv(args[1],col_types=cols("CHR1"=col_character(),
                                                                                                                                                                                      "CHR2"=col_character(),
                                                                                                                                                                                      "F1R2(n,mq)"=col_character(),
                                                                                                                                                                                      "F2R1(n,mq)"=col_character(),
                                                                                                                                                                                      "F1R1(n,mq)"=col_character(),
                                                                                                                                                                                      "F2R2(n,mq)"=col_character()))
#df
#df
#df<-
split_df<-df%>%separate(`F1R1(n,mq)`,c("F1R1_n","F1R1_mq"),",") %>%
  separate(`F1R2(n,mq)`,c("F1R2_n","F1R2_mq"),",") %>%
  separate(`F2R1(n,mq)`,c("F2R1_n","F2R1_mq"),",") %>%
  separate(`F2R2(n,mq)`,c("F2R2_n","F2R2_mq"),",")
#split_df
#split_df[-1]
#is.na(split_df)
#split_df
split_df[-1] <- lapply(split_df[-1], as.numeric)
#split_df
#split_df
#sorted_split_df%>%head(10)
### in block, <4 eliminate
split_3_df<-split_df%>%filter(F1R2_n>=3 & F1R2_mq>=20 & F2R1_n>=3 &F2R1_mq>=20) 
#splo
#split_3_df
uniq_split_3_df<-split_3_df
#uniq_split_3_df<-uniq_split_3_df%>%mutate(dist=abs(POS1-POS4))
uniq_split_3_df<-uniq_split_3_df%>%mutate(dist=abs(POS1-POS4))%>%filter(dist<10000)
#tmp%>%filter(dist>10000)
#ggplot(tmp,aes(x=dist))+
#  geom_histogram()+
#  scale_y_log10()+
#  scale_x_log10()
#uniq_split_4_df
#uniq_split_4_df%>%filter(POS1>POS2)

#uniq_split_3_df<-uniq_split_3_df%>%filter(CHR1==CHR2)
#uniq_split_3_df<-uniq_split_3_df%>%mutate(dist=POS2-POS1)%>%filter(dist>0)
#uniq_split_3_df%>%mutate(cover_bp=ifelse(POS3>POS2,(POS2-PO1+1+POS4-POS3+1),POS1-POS2+302))
#uniq_split_3_df<-uniq_split_3_df%>%mutate(POS3_2=ifelse(CHR1==CHR2,
#                                                        ifelse(POS3>POS2,
#                                                               POS3,
#                                                               ifelse(POS4!=POS2,
#                                                                      POS2+1,
#                                                                      POS3)),
#                                                        POS3))

# For POS3_2, POS4_2 annotation, CHR1 and CHR2 has to be same for SEX chromosomes - modified by LWH
uniq_split_3_df$CHR2 <- as.character(uniq_split_3_df$CHR2)
uniq_split_3_df$CHR2 <- gsub("36","X",uniq_split_3_df$CHR2) 
uniq_split_3_df$CHR2 <- gsub("38","Y",uniq_split_3_df$CHR2)


uniq_split_3_df<-uniq_split_3_df%>%mutate(POS3_2=ifelse(CHR1==CHR2,
                                                        ifelse(POS3>POS2,
                                                               POS3,
                                                               ifelse(POS4!=POS2,
                                                                      ifelse(POS4<POS2,POS3,POS2+1),
                                                                      POS3)),
                                                        POS3)) %>%
  mutate(POS4_2=ifelse((CHR1==CHR2) & (POS3<POS1) & (POS2>POS4),POS1-1,POS4))


# After POS3_2, POS4_2 annotation, CHR1 and CHR2 has to be in double again for filtering below - modified by LWH
uniq_split_3_df$CHR2 <- gsub("X","36",uniq_split_3_df$CHR2) 
uniq_split_3_df$CHR2 <- gsub("Y","38",uniq_split_3_df$CHR2)
uniq_split_3_df$CHR2 <- as.double(uniq_split_3_df$CHR2)

#uniq_split_3_df$CHR2<-gsub("36","X",uniq_split_3_df$CHR2) # modified, but aren't chromosomes already written correctly? checked out and they weren't - LWH ==> moved to below (CHR2 need to be in double format to be filtered!!!)

#uniq_split_3_df$CHR2<-gsub("38","Y",uniq_split_3_df$CHR2) # modified, but aren't chromosomes already written correctly? checked out and they weren't - LWH ==> moved to below (CHR2 need to be in double format to be filtered!!!)

#uniq_split_3_df
#uniq_split_3_df<-uniq_split_3_df%>%mutate(new_CHR2= (gsub("23","X",CHR2) %>% gsub("24","Y")))
#uniq_split_4_df
#uniq_split_4_df%>%sum(dist,na.rm=TRUE)
#uniq_split_4_df[is.numeric(uniq_split_4_df$dist)]
#sum(uniq_split_4_df$dist)

#sorted_split_4_df
#head(sort_split_4_df,10)
### overlap 

#sorted_df$`F1R1(n,mq)`%>%str_split(",")
#uniq_split_3_df%>%filter(POS1==59573112)
uniq_split_3_df<-uniq_split_3_df%>%filter(!(abs(POS1-POS2)==1 | abs(POS3-POS4)==1))
#cover_df<-uniq_split_3_df %>% mutate(bed_POS1_2=POS1+150,bed_POS2_1=POS2-150)
#cover_df

filter_trim_bp <- as.numeric(args[4])

# Consider the original POS coordinates before 5bp trimming at both ends of all reads
# Split non-overlapping and overlapping read pairs
# Two kinds of overlapping read pairs: ones that overlapping area affect medial ends, and ones that overlapping area affect lateral ends
rest_uniq_split_3_df<-uniq_split_3_df%>%filter( !((POS2+5)>=(POS3-5)) )
small_overlap_uniq_split_3_df<-uniq_split_3_df%>%filter( ((POS2+5)>=(POS3-5)) & ((POS4-POS2)>=filter_trim_bp) )
large_overlap_uniq_split_3_df<-uniq_split_3_df%>%filter( ((POS2+5)>=(POS3-5)) & ((POS4-POS2)<filter_trim_bp) )


A<-rest_uniq_split_3_df%>%filter(((POS1<POS3 | POS4<POS2)) | (POS1==POS3 & POS4==POS2))%>% select(CHR1,POS1,POS2)
B<-rest_uniq_split_3_df%>%filter(((POS1>POS3 | POS4>POS2)) | (POS1==POS3 & POS4==POS2))%>% filter((CHR2<=38)|(CHR2=='Y')|(CHR2=='X')) %>%select(CHR2,POS3_2,POS4_2) # modified to not erase X or Y chromosome in df of reverse reads - LWH

# Large overlap; If overlapping area gets wide enough, 5bp trimming doesn't need to be considered. 
large_overlap_uniq_split_3_df<-large_overlap_uniq_split_3_df%>%mutate(SUB=ifelse( (POS2-(POS4-filter_trim_bp))>=5, 0, (5-POS2+POS4-filter_trim_bp)*2) )
C<-large_overlap_uniq_split_3_df%>%select(CHR1,POS1,POS4,SUB)


# Small overlap; IF overalapping area is small, 5bp trimming are carefully considered case by case
small_overlap_uniq_split_3_df<-small_overlap_uniq_split_3_df%>%mutate(SUB=ifelse( ((POS2+5)-(POS3-5)+1)>=10, 10, 
                                                   ifelse( ((POS2+5)-(POS3-5)+1)>=5, (POS2+5)-(POS3-5)+1, 10-((POS2+5)-(POS3-5)+1) ) ))
D<-small_overlap_uniq_split_3_df%>%select(CHR1,POS1,POS4,SUB)


B$CHR2 <- gsub("36","X",B$CHR2) # After filtering, now we can change numbers into actual letters (X, Y) - modified by LWH
B$CHR2 <- gsub("38","Y",B$CHR2)


colnames(A)<-c("CHR","POS1","POS2")
colnames(B)<-c("CHR","POS1","POS2")
colnames(C)<-c("CHR","POS1","POS2","SUB")
colnames(D)<-c("CHR","POS1","POS2","SUB")


# Trimming filtered bps
A['POS1']<- A['POS1']+(filter_trim_bp-5)
B['POS2']<- B['POS2']-(filter_trim_bp-5)
C['POS1']<-C['POS1']+(filter_trim_bp-5)
C['POS2']<-C['POS2']-(filter_trim_bp-5)
D['POS1']<-D['POS1']+(filter_trim_bp-5)
D['POS2']<-D['POS2']-(filter_trim_bp-5)


# Get final BED file
# This BED file shows overlapping read pairs in single row, instead of two seperate consecutive rows.
merged_bed<-rbind(A,B)
merged_bed<-merged_bed%>%filter(POS1>0 & POS2>0)
merged_bed<-merged_bed%>%arrange(CHR,POS1)%>%unique()

merged_bed_overlap<-rbind(C,D)
merged_bed_overlap<-merged_bed_overlap%>%filter(POS1>0 & POS2>0)
merged_bed_overlap<-merged_bed_overlap%>%arrange(CHR,POS1)%>%unique()

# Remove templates shorter than trimmed bps 
merged_bed <- merged_bed%>%filter(POS1<POS2)
merged_bed_overlap <- merged_bed_overlap%>%filter(POS1<POS2)

#merged_bed %>%sample_n(50)%>%view()
#merged_bed %>%filter(POS1>POS2)
#merged_bed

#id=gsub(".s.indel.bam.depth.v[0-9]*.txt","",basename(args[1]))
#write.table(merged_bed,paste(id,gsub(".depth.v[0-9]*.txt",".processed.F1R2.F2R1.region.v4.bed",basename(args[1])),sep="/"),quote=FALSE,sep="\t",col.names = F, row.names = F)     
write.table(merged_bed,args[2],quote=FALSE,sep="\t",col.names = F, row.names = F)
write.table(merged_bed_overlap,args[3],quote=FALSE,sep="\t",col.names = F, row.names = F)
 
#!/bin/bash

set -eu

tsvtovcf -O z -o "/home/users/wonhee720/Projects/08_mSTAM_BS/03_vcf/filtered_annot/snvs.annotfilter.merged.vcf.gz" \
"/home/users/wonhee720/Projects/08_mSTAM_BS/03_vcf/filtered_annot/snvs.annotfilter.merged.tsv"
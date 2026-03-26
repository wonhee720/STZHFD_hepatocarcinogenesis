#!/bin/bash

set -eu

tsvtovcf -O z -o "/home/users/wonhee720/Projects/08_mSTAM_BS/03_vcf/filtered_annot/snvs.annotfilter.merged.v2.vcf.gz" \
--vcf "/home/users/wonhee720/Projects/08_mSTAM_BS/03_vcf/filtered_annot/HFD32wk_211B-HFD32wk_211S/HFD32wk_211B-HFD32wk_211S.fin.filtered.modi.vep.readinfo.dbsnp.pon.vcf.gz" \
"/home/users/wonhee720/Projects/08_mSTAM_BS/03_vcf/filtered_annot/snvs.annotfilter.merged.v2.tsv"
#!/usr/bin/env bash
set -euo pipefail


# ===== configurable pair section (Example) =====
PAIR="HFD32wk_211B-HFD32wk_211S"
SOMATIC_BAM="demo.hepatocytes.bam"
NORMAL_BAM="demo.normal.bam"
SNV_VCF="demo.vcf.gz" # from varscan

# ===== core paths =====
PYTHON2="/anaconda3/envs/py27/bin/python2"
PYTHON3="/anaconda3/envs/genome_new/bin/python"
RSCRIPT="/anaconda3/envs/genome_new/bin/Rscript"
BEDTOOLS="/usr/bin/bedtools"
HEADER="/botseq/head.txt"
EXCLUDE_BED="/botseq/satellite_mm10_noexon.modi.bed"
SPLIT="/botseq/split.modi.py"
READINFO="/botseq/pysam_info.v13.py"
SOMATIC="/botseq/pre_filter.py"
MERGE="/botseq/merge.py"
FILTER="/botseq/bot_seq_reassembly_filter.v5.py"
DEPTH="/botseq/pysam_info.v11.additional.v2.py"
RASM="/botseq/bot_seq_read_local_reassembly.v4.py"
BCFTOOLS="/home/users/wonhee720/anaconda3/envs/genome/bin/bcftools"
MM10_dbSNP_ANNOTATION="/home/users/wonhee720/tools/References/GRCm38_mm10_references/MGP.v5.snp_and_indels.exclude_wild.edited.vcf.gz"
MM10_b6j_pon_snvs_jhy="/home/users/wonhee720/tools/References/GRCm38_mm10_references/PanelOfNormal_jhyouk/b6_germline.7s.q0Q0.all_chrs.mpileup.snv.edit.gz"
HEADERINFO="/home/users/wonhee720/tools/References/GRCm38_mm10_references/PanelOfNormal_jhyouk/headerinfo.txt"
READC_SCRIPT="/botseq/readcount_only_anno_bwa_181129.py"
CONTAM_BAM_ID="HEK293"
CONTAM_BAM="/botseq/HEK293_contam.s.mark.indel.bam"
READ_LOC_SCRIPT="/botseq/read_loc_info.py"
BASEQ_SCRIPT="/botseq/readc_loc_clip_info_basq.py"
FILTER_RE_SCRIPT="/botseq/bot_seq_reassembly_filter.v5.add.v3.modi.py"

# ===== directories =====
mkdir -p \
  "04_logs/rule" \
  "05_tmp/vcf_tmp/${PAIR}" \
  "03_vcf/filtered/${PAIR}" \
  "03_vcf/filtered_annot/${PAIR}"

run_and_log () {
  local logfile_fail="$1"
  local logfile_success="$2"
  shift 2
  bash -lc "$*" &> "$logfile_fail"
  mv "$logfile_fail" "$logfile_success"
}

NORMAL_ID=$(samtools view -H "$NORMAL_BAM" | awk -F'\t' '/^@RG/ {for(i=1;i<=NF;i++) if($i ~ /^SM:/){sub(/^SM:/,"",$i); print $i; exit}}')
CANCER_ID=$(samtools view -H "$SOMATIC_BAM" | awk -F'\t' '/^@RG/ {for(i=1;i<=NF;i++) if($i ~ /^SM:/){sub(/^SM:/,"",$i); print $i; exit}}')

# chromosomes 01..21
CHROMS=()
for i in $(seq 1 21); do
  printf -v c "%02d" "$i"
  CHROMS+=("$c")
done

# 1. excluding
run_and_log \
  "04_logs/rule/${PAIR}.excluding.log" \
  "04_logs/rule/${PAIR}.excluding.success" \
  "${BEDTOOLS} subtract -a ${SNV_VCF} -b ${EXCLUDE_BED} > 05_tmp/vcf_tmp/${PAIR}.snp.exclude.vcf && \
   cat ${HEADER} 05_tmp/vcf_tmp/${PAIR}.snp.exclude.vcf > 05_tmp/vcf_tmp/${PAIR}/${PAIR}.snp.exclude.reheader.vcf"

# 2. somatic
run_and_log \
  "04_logs/rule/${PAIR}.somatic.log" \
  "04_logs/rule/${PAIR}.somatic.success" \
  "${PYTHON2} ${SOMATIC} 05_tmp/vcf_tmp/${PAIR}/${PAIR}.snp.exclude.reheader.vcf"

# 3. split
run_and_log \
  "04_logs/rule/${PAIR}.split.log" \
  "04_logs/rule/${PAIR}.split.success" \
  "${PYTHON2} ${SPLIT} 05_tmp/vcf_tmp/${PAIR}/${PAIR}.snp.exclude.reheader.somatic.vcf"

# 4. per-chromosome read_info + rasm
for CHR in "${CHROMS[@]}"; do
  run_and_log \
    "04_logs/rule/${PAIR}.read_info.${CHR}.log" \
    "04_logs/rule/${PAIR}.read_info.${CHR}.success" \
    "${PYTHON2} ${READINFO} 05_tmp/vcf_tmp/${PAIR}/${PAIR}.snp.exclude.reheader.somatic.${CHR}.vcf ${SOMATIC_BAM}"

  run_and_log \
    "04_logs/rule/${PAIR}.v4.rasm.${CHR}.log" \
    "04_logs/rule/${PAIR}.v4.rasm.${CHR}.success" \
    "${PYTHON2} ${RASM} 05_tmp/vcf_tmp/${PAIR}/${PAIR}.snp.exclude.reheader.somatic.${CHR}.vcf.v13.info.txt ${SOMATIC_BAM} ${NORMAL_BAM}"
done

# 5. merge
VCF_LIST="05_tmp/vcf_tmp/vcf_list.${PAIR}.txt"
: > "$VCF_LIST"
for CHR in "${CHROMS[@]}"; do
  readlink -f "05_tmp/vcf_tmp/${PAIR}/${PAIR}.snp.exclude.reheader.somatic.${CHR}.vcf.v13.info.txt.v4.rasm" >> "$VCF_LIST"
done
run_and_log \
  "04_logs/rule/${PAIR}.merge.log" \
  "04_logs/rule/${PAIR}.merge.success" \
  "${PYTHON2} ${MERGE} ${VCF_LIST}"

# 6. depth
run_and_log \
  "04_logs/rule/${PAIR}.depth.log" \
  "04_logs/rule/${PAIR}.depth.success" \
  "${PYTHON2} ${DEPTH} 05_tmp/vcf_tmp/${PAIR}/${PAIR}.snp.exclude.reheader.somatic.merged.vcf.v13.info.txt.v4.rasm ${SOMATIC_BAM}"

# 7. filter
run_and_log \
  "04_logs/rule/${PAIR}.filter.log" \
  "04_logs/rule/${PAIR}.filter.success" \
  "${PYTHON2} ${FILTER} 05_tmp/vcf_tmp/${PAIR}/${PAIR}.snp.exclude.reheader.somatic.merged.vcf.v13.info.txt.v4.rasm.vaf_info.v2.txt"

# 8. readc
run_and_log \
  "04_logs/rule/${PAIR}.readc.log" \
  "04_logs/rule/${PAIR}.readc.success" \
  "${PYTHON2} ${READC_SCRIPT} 05_tmp/vcf_tmp/${PAIR}/${PAIR}.snp.exclude.reheader.somatic.merged.vcf.v13.info.txt.v4.rasm.vaf_info.v2.txt.DS_mut.v5.150.filtered.vcf ${CONTAM_BAM} ${CONTAM_BAM_ID}"

# 9. read_loc
run_and_log \
  "04_logs/rule/${PAIR}.read_loc.log" \
  "04_logs/rule/${PAIR}.read_loc.success" \
  "${PYTHON2} ${READ_LOC_SCRIPT} 05_tmp/vcf_tmp/${PAIR}/${PAIR}.snp.exclude.reheader.somatic.merged.vcf.v13.info.txt.v4.rasm.vaf_info.v2.txt.DS_mut.v5.150.filtered.vcf.readc ${SOMATIC_BAM}"

# 10. baseq
run_and_log \
  "04_logs/rule/${PAIR}.baseq.log" \
  "04_logs/rule/${PAIR}.baseq.success" \
  "${PYTHON2} ${BASEQ_SCRIPT} 05_tmp/vcf_tmp/${PAIR}/${PAIR}.snp.exclude.reheader.somatic.merged.vcf.v13.info.txt.v4.rasm.vaf_info.v2.txt.DS_mut.v5.150.filtered.vcf.readc.read_loc.info.txt ${SOMATIC_BAM}"

# 11. filter_re_trim0
run_and_log \
  "04_logs/rule/${PAIR}.filter_re_trim0.log" \
  "04_logs/rule/${PAIR}.filter_re_trim0.success" \
  "${PYTHON2} ${FILTER_RE_SCRIPT} 05_tmp/vcf_tmp/${PAIR}/${PAIR}.snp.exclude.reheader.somatic.merged.vcf.v13.info.txt.v4.rasm.vaf_info.v2.txt.DS_mut.v5.150.filtered.vcf.readc.read_loc.info.txt.baseq.txt 0"

# 12. filter_re_trim5
run_and_log \
  "04_logs/rule/${PAIR}.filter_re_trim5.log" \
  "04_logs/rule/${PAIR}.filter_re_trim5.success" \
  "${PYTHON2} ${FILTER_RE_SCRIPT} 05_tmp/vcf_tmp/${PAIR}/${PAIR}.snp.exclude.reheader.somatic.merged.vcf.v13.info.txt.v4.rasm.vaf_info.v2.txt.DS_mut.v5.150.filtered.vcf.readc.read_loc.info.txt.baseq.txt 5"

cat <<'EOF'

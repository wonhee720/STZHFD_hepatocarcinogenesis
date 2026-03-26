#!/usr/bin/env bash
set -euo pipefail

########################################
# Single-sample bash version of:
#   botseq_depth_calc.v3.smk
# Assumed sample: HFD32wk_211B
########################################

# ===== configurable sample section =====
TUMOR="HFD32wk_211B"
BAM="demo.hepatocytes.bam"

# ===== core paths =====
PYTHON2="anaconda3/envs/py27/bin/python2"
PYTHON3="anaconda3/envs/genome_new/bin/python"
BEDTOOLS="/usr/bin/bedtools"
RSCRIPT="anaconda3/envs/genome_new/bin/Rscript"
GENOME="genome.txt"
EXCLUDE_BED="botseq/satellite_mm10_noexon.modi.bed"
P_DEPTH="botseq/pysam_depth.v8.modi.py"
R_DEPTH="botseq/depth_processing.v4.modi.R"
R_SS_DEPTH="botseq/depth_processing.v4.SS_lib.modi.R"
FIN_DEPTH="botseq/depth.py"
FIN_SS_DEPTH="botseq/depth.SS_lib.py"
PYTHON_TRIM5BP="botseq/adjusted_depth/adj_depth.trim5bp.py"
ADJ_R_DEPTH="botseq/adjusted_depth/depth_processing_adjusted.v4.modi.R"
ADJ_FIN_DEPTH="botseq/adjusted_depth/depth_adj.py"
FILTERED_BPS="35"

# ===== directories =====
mkdir -p \
  "04_logs/rule" \
  "06_results/botseq_depth/${TUMOR}" \
  "06_results/botseq_depth_adjusted/${TUMOR}"

run_and_log () {
  local logfile_fail="$1"
  local logfile_success="$2"
  shift 2
  bash -lc "$*" &> "$logfile_fail"
  mv "$logfile_fail" "$logfile_success"
}

# 1. python_depth
run_and_log \
  "04_logs/rule/${TUMOR}.python_depth.log" \
  "04_logs/rule/${TUMOR}.python_depth.success" \
  "${PYTHON2} ${P_DEPTH} ${BAM} 06_results/botseq_depth/${TUMOR}.s.indel.bam.depth.v8.txt"

# 2. mv
run_and_log \
  "04_logs/rule/${TUMOR}.mv.log" \
  "04_logs/rule/${TUMOR}.mv.success" \
  "mv 06_results/botseq_depth/${TUMOR}.s.indel.bam.depth.v8.txt 06_results/botseq_depth/${TUMOR}/${TUMOR}.s.indel.bam.depth.v8.txt"

# 3. r_depth
run_and_log \
  "04_logs/rule/${TUMOR}.r_depth.log" \
  "04_logs/rule/${TUMOR}.r_depth.success" \
  "${RSCRIPT} ${R_DEPTH} \
      06_results/botseq_depth/${TUMOR}/${TUMOR}.s.indel.bam.depth.v8.txt \
      06_results/botseq_depth/${TUMOR}/${TUMOR}.s.indel.bam.processed.F1R2.F2R1.region.v4.bed && \
   ${RSCRIPT} ${R_SS_DEPTH} \
      06_results/botseq_depth/${TUMOR}/${TUMOR}.s.indel.bam.depth.v8.txt \
      06_results/botseq_depth/${TUMOR}/${TUMOR}.s.indel.bam.processed.F1R2.F2R1.Only_SS_lib.region.v4.bed"

# 4. genomecov
run_and_log \
  "04_logs/rule/${TUMOR}.genomecov.log" \
  "04_logs/rule/${TUMOR}.genomecov.success" \
  "${BEDTOOLS} genomecov \
      -i 06_results/botseq_depth/${TUMOR}/${TUMOR}.s.indel.bam.processed.F1R2.F2R1.region.v4.bed \
      -g ${GENOME} -bg \
      > 06_results/botseq_depth/${TUMOR}/${TUMOR}.s.indel.bam.processed.F1R2.F2R1.region.v4.bed.covered_region.txt && \
   ${BEDTOOLS} genomecov \
      -i 06_results/botseq_depth/${TUMOR}/${TUMOR}.s.indel.bam.processed.F1R2.F2R1.Only_SS_lib.region.v4.bed \
      -g ${GENOME} -bg \
      > 06_results/botseq_depth/${TUMOR}/${TUMOR}.s.indel.bam.processed.F1R2.F2R1.Only_SS_lib.region.v4.bed.covered_region.txt"

# 5. exclude
run_and_log \
  "04_logs/rule/${TUMOR}.exclude.log" \
  "04_logs/rule/${TUMOR}.exclude.success" \
  "${BEDTOOLS} subtract \
      -a 06_results/botseq_depth/${TUMOR}/${TUMOR}.s.indel.bam.processed.F1R2.F2R1.region.v4.bed.covered_region.txt \
      -b ${EXCLUDE_BED} \
      > 06_results/botseq_depth/${TUMOR}/${TUMOR}.s.indel.bam.processed.F1R2.F2R1.region.v4.bed.excl.covered_region.txt && \
   ${BEDTOOLS} subtract \
      -a 06_results/botseq_depth/${TUMOR}/${TUMOR}.s.indel.bam.processed.F1R2.F2R1.Only_SS_lib.region.v4.bed.covered_region.txt \
      -b ${EXCLUDE_BED} \
      > 06_results/botseq_depth/${TUMOR}/${TUMOR}.s.indel.bam.processed.F1R2.F2R1.Only_SS_lib.region.v4.bed.excl.covered_region.txt"

# 6. sum
run_and_log \
  "04_logs/rule/${TUMOR}.FIN_DEPTH.log" \
  "04_logs/rule/${TUMOR}.FIN_DEPTH.success" \
  "${PYTHON2} ${FIN_DEPTH} \
      06_results/botseq_depth/${TUMOR}/${TUMOR}.s.indel.bam.processed.F1R2.F2R1.region.v4.bed.excl.covered_region.txt && \
   ${PYTHON2} ${FIN_SS_DEPTH} \
      06_results/botseq_depth/${TUMOR}/${TUMOR}.s.indel.bam.processed.F1R2.F2R1.Only_SS_lib.region.v4.bed.excl.covered_region.txt"

# 7. hardtrim
run_and_log \
  "04_logs/rule/${TUMOR}.hardtrim.log" \
  "04_logs/rule/${TUMOR}.hardtrim.success" \
  "${PYTHON3} ${PYTHON_TRIM5BP} \
      06_results/botseq_depth/${TUMOR}/${TUMOR}.s.indel.bam.depth.v8.txt \
      06_results/botseq_depth_adjusted/${TUMOR}/${TUMOR}.s.indel.bam.depth.v8.trim5bp.txt"

# 8. adj_r_depth
run_and_log \
  "04_logs/rule/${TUMOR}.adj_r_depth.log" \
  "04_logs/rule/${TUMOR}.adj_r_depth.success" \
  "${RSCRIPT} ${ADJ_R_DEPTH} \
      06_results/botseq_depth_adjusted/${TUMOR}/${TUMOR}.s.indel.bam.depth.v8.trim5bp.txt \
      06_results/botseq_depth_adjusted/${TUMOR}/${TUMOR}.s.indel.bam.processed.F1R2.F2R1.region.v4.bed \
      06_results/botseq_depth_adjusted/${TUMOR}/${TUMOR}.s.indel.bam.processed.F1R2.F2R1.region.v4.overlap.bed \
      ${FILTERED_BPS}"

# 9. adj_exclude
run_and_log \
  "04_logs/rule/${TUMOR}.adj_exclude.log" \
  "04_logs/rule/${TUMOR}.adj_exclude.success" \
  "${BEDTOOLS} subtract \
      -a 06_results/botseq_depth_adjusted/${TUMOR}/${TUMOR}.s.indel.bam.processed.F1R2.F2R1.region.v4.bed \
      -b ${EXCLUDE_BED} \
      > 06_results/botseq_depth_adjusted/${TUMOR}/${TUMOR}.s.indel.bam.processed.F1R2.F2R1.region.v4.bed.excl.txt && \
   ${BEDTOOLS} subtract \
      -a 06_results/botseq_depth_adjusted/${TUMOR}/${TUMOR}.s.indel.bam.processed.F1R2.F2R1.region.v4.overlap.bed \
      -b ${EXCLUDE_BED} \
      > 06_results/botseq_depth_adjusted/${TUMOR}/${TUMOR}.s.indel.bam.processed.F1R2.F2R1.region.v4.bed.excl.overlap.txt"

# 10. adj_sum
run_and_log \
  "04_logs/rule/${TUMOR}.adj_FIN_DEPTH.log" \
  "04_logs/rule/${TUMOR}.adj_FIN_DEPTH.success" \
  "${PYTHON3} ${ADJ_FIN_DEPTH} \
      06_results/botseq_depth_adjusted/${TUMOR}/${TUMOR}.s.indel.bam.processed.F1R2.F2R1.region.v4.bed.excl.txt \
      06_results/botseq_depth_adjusted/${TUMOR}/${TUMOR}.s.indel.bam.processed.F1R2.F2R1.region.v4.bed.excl.overlap.txt \
      06_results/botseq_depth_adjusted/${TUMOR}/${TUMOR}.fin.covered_region.txt"

echo "Done:"
echo "  06_results/botseq_depth/${TUMOR}/${TUMOR}.fin.covered_region.txt"
echo "  06_results/botseq_depth/${TUMOR}/${TUMOR}.fin.Only_SS_lib.covered_region.txt"
echo "  06_results/botseq_depth_adjusted/${TUMOR}/${TUMOR}.fin.covered_region.txt"

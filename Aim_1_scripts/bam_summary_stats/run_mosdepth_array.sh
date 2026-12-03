#!/bin/bash
#SBATCH --job-name=bamdepth
#SBATCH --array=0-90
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=2:00:00
#SBATCH --output=logs/%A_%a.out
# BAM summary statistics for all consented DNA Screen BAMs (runs 4-35).
# Per-target depth with mosdepth v0.3.8 (default exclusion of duplicate / secondary /
# QC-fail / unmapped reads; MAPQ >= 20) over the 3427651_Covered capture targets (hg38),
# plus read and duplicate counts from samtools v1.19.3 flagstat.
# bam_list.txt: one BAM path per line, relative to ROOT (e.g. consented/run4/bams_run4/X.bam).
# 100 BAMs per array task; 91 tasks cover 9,013 BAM paths.
module load mosdepth/0.3.8 samtools/1.19.3
ROOT=/path/to/project
BED=$ROOT/bed_files/3427651_Covered.bed
cd $ROOT/bam_depth_summary
START=$((SLURM_ARRAY_TASK_ID*100+1)); END=$((START+99))
sed -n "${START},${END}p" bam_list.txt | while read rel; do
  bam=$ROOT/$rel
  run=$(echo $rel | cut -d/ -f2)
  s=$(basename $bam .hq.sorted.marked.bam)
  mkdir -p out/$run
  [ -s out/$run/$s.flagstat.tsv ] && continue
  mosdepth -n -t 2 -Q 20 --by $BED --thresholds 20,50,100,200,500 out/$run/$s $bam 2>/dev/null
  samtools flagstat -@2 -O tsv $bam > out/$run/$s.flagstat.tsv
  rm -f out/$run/$s.mosdepth.global.dist.txt out/$run/$s.*.csi
done

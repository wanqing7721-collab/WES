#!/usr/bin/env bash
set -euo pipefail

### 传入参数
sample_name=$1
bam_file=$2
ref_genome=$3
snp_known_sites=$4
outdir=$5

### 激活conda环境及目录创建
source "$HOME/miniconda3/bin/activate" myenv

### 定义输出目录及临时目录
bqsr_dir="$outdir/03_bqsr"
mkdir -p "$bqsr_dir"
javatmp="$bqsr_dir/javatmp"
mkdir -p "$javatmp"

# 碱基质量值矫正
gatk BaseRecalibrator \
    -I "$bam_file" -O "$bqsr_dir/${sample_name}.recal_data.grp" \
    -R "$ref_genome" --tmp-dir "$javatmp" --known-sites "$snp_known_sites" 
gatk ApplyBQSR \
    -I "$bam_file" -O "$bqsr_dir/${sample_name}.final.bam" \
    -R "$ref_genome" --tmp-dir "$javatmp" -bqsr "$bqsr_dir/${sample_name}.recal_data.grp"

### 可选步骤 提取线粒体的bam
samtools view -Sb $bqsr_dir/${sample_name}.final.bam chrM > $bam_dir/${sample_name}.chrM.bam
samtools index $bqsr_dir/${sample_name}.chrM.bam
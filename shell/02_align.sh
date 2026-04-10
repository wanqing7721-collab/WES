#!/usr/bin/env bash
set -euo pipefail

### 传入参数
sample_name=$1
sample_r1=$2
sample_r2=$3
ref_genome=$4
outdir=$5

### 激活conda环境及目录创建
source "$HOME/miniconda3/bin/activate" myenv

### 创建输出目录
align_dir="$outdir/02_align"
mkdir -p "$align_dir"


### 给参考基因组创建索引,索引文件需要完整,否则会报错，完整的索引文件有7个
# 以hg38为例，参考基因组是hg38.fa，索引文件分别是：
# hg38.fa.fai, hg38.fa.dict, hg38.fa.amb, hg38.fa.ann, hg38.fa.bwt, hg38.fa.pac, hg38.fa.sa
samtools faidx "$ref_genome"
gatk CreateSequenceDictionary -R "$ref_genome" -O "$ref_genome.dict"
bwa index "$ref_genome"

### 比对
bwa mem -t 8 -M -a -R "@RG\tID:CS\tSM:$sample_name\tLB:$sample_name\tPL:ILLUMINA" "$ref_genome" \
    "$sample_r1" "$sample_r2" \
    | samtools view -S -b -o "$align_dir/${sample_name}.raw.bam" -

### 排序
gatk SortSam \
    -I "$align_dir/${sample_name}.raw.bam" -O "$align_dir/${sample_name}.sort.bam"
    -SO coordinate --TMP_DIR "$javatmp" --CREATE_INDEX

### 创建索引
samtools index "$align_dir/${sample_name}.sort.bam"

### 标记重复
run_gatk MarkDuplicates \
    -I "$align_dir/${sample_name}.sort.bam" -O "$align_dir/${sample_name}.dup.bam" \
    -M "$align_dir/${sample_name}.dup.metrics"
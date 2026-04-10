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
filter_dir="$outdir/01_filter"
mkdir -p "$filter_dir"

# 使用fastp进行过滤
fastp \
  -i "$sample_r1" -I "$sample_r2" \
  -o "$filter_dir/$sample_name.clean.r1.fq.gz" -O "$filter_dir/$sample_name.clean.r2.fq.gz" \
  -h "$filter_dir/$sample_name.fastp.html" -j "$filter_dir/$sample_name.fastp.json" \
  -w "4"


# 统计关键质控指标
bash /pipeline/scripts/cal_qc.sh \
      --sample "${sample_name}" \
      --outdir "$filter_dir/${sample_name}"
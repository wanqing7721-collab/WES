#!/usr/bin/env bash
set -euo pipefail

### 传入参数
sample_name=$1
in_vcf=$2
ref_genome=$3
outdir=$4

### T2T 注释参数（写死）

VEP_SPECIES="homo_sapiens_gca009914755v4"
VEP_ASSEMBLY="T2T-CHM13v2.0"
VEP_CACHE_DIR="/path/to/vep_t2t_cache" #vep


### ANNOVAR 注释参数（写死）
# 注意：ANNOVAR 常用 buildver 为 hg19/hg38；若你有 CHM13/T2T 专用 humandb，再改成对应 buildver
ANNOVAR_HUMANDB="/path/to/annovar/humandb"
ANNOVAR_BUILDVER="hg38"
ANNOVAR_PROTOCOL="refGene"
ANNOVAR_OPERATION="g"


### 激活conda环境及目录创建
source "$HOME/miniconda3/bin/activate" myenv

### 定义输出目录及临时目录
annotation_dir="$outdir/05_annotation"
mkdir -p "$annotation_dir"

### 输入VCF（必须）
[[ -f "$in_vcf" ]] || { echo "VCF不存在: $in_vcf"; exit 1; }

tmp_vcf="$annotation_dir/${sample_name}.input.vcf"
gzip -dc "$in_vcf" > "$tmp_vcf"

### ANNOVAR 注释
ann_prefix="${annotation_dir}/${sample_name}.annovar"
table_annovar.pl "$tmp_vcf" "$ANNOVAR_HUMANDB" \
  -buildver "$ANNOVAR_BUILDVER" \
  -out "$ann_prefix" \
  -remove \
  -protocol "$ANNOVAR_PROTOCOL" \
  -operation "$ANNOVAR_OPERATION" \
  -nastring . \
  -polish \
  -vcfinput

### VEP注释（T2T，离线cache）
vep_raw="$annotation_dir/${sample_name}.vep.vcf"
vep_out="$annotation_dir/${sample_name}.vep.vcf.gz"
vep -i "$tmp_vcf" -o "$vep_raw" \
  --vcf \
  --species "$VEP_SPECIES" \
  --assembly "$VEP_ASSEMBLY" \
  --offline --cache --dir_cache "$VEP_CACHE_DIR" \
  --fasta "$ref_genome" \
  --fork 4
bgzip -f "$vep_raw"
tabix -f -p vcf "$vep_out"

rm -f "$tmp_vcf"

echo "Step5 注释完成:"
echo "  输入VCF: $in_vcf"
echo "  ANNOVAR: ${annotation_dir}/${sample_name}.annovar.*"
echo "  VEP VCF: ${annotation_dir}/${sample_name}.vep.vcf.gz"
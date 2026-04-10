#!/usr/bin/env bash
set -euo pipefail

### 传入参数
sample_name=$1
bam_file=$2
ref_genome=$3
outdir=$4

### 激活conda环境及目录创建
source "$HOME/miniconda3/bin/activate" myenv

### 定义输出目录及临时目录
mutation_dir="$outdir/04_mutation"
mkdir -p "$mutation_dir"
javatmp="$mutation_dir/javatmp"
mkdir -p "$javatmp"


# 变异检测
gatk HaplotypeCaller \
    -I "$bam_file" -O "$mutation_dir/${sample_name}.gvcf.gz" \
    -R "$ref_genome" --tmp-dir "$javatmp" -ERC GVCF -bamout "$outdir/03_bqsr/${sample_name}.haplotypes.bam"
gatk GenotypeGVCFs \
    -V "$mutation_dir/${sample_name}.gvcf.gz" -O "$mutation_dir/${sample_name}.final.vcf.gz" \
    -R "$ref_genome" --tmp-dir "$javatmp"

# 可选 线粒体变异检测
gatk Mutect2 \
    -I "$outdir/03_bqsr/${sample_name}.final.bam" -O "$mutation_dir/${sample_name}.chrM.vcf.gz" \
    -R "$ref_genome" --tmp-dir "$javatmp" --genotype-germline-sites true --mitochondria-mode true

# 标准化与拆分
bcftools norm -f $ref_genome -m- -O z -o $mutation_dir/${sample_name}.final.norm.vcf.gz $mutation_dir/${sample_name}.final.vcf.gz
tabix -f -p vcf $mutation_dir/${sample_name}.final.norm.vcf.gz
bcftools norm -f $ref_genome -m- -O z -o $mutation_dir/${sample_name}.chrM.norm.vcf.gz $mutation_dir/${sample_name}.chrM.vcf.gz
tabix -f -p vcf $mutation_dir/${sample_name}.chrM.norm.vcf.gz

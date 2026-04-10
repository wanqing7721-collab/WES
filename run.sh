#!/usr/bin/env bash
set -euo pipefail


## 定义路径
pipeline=~/pipeline #定义这个项目脚本的存放文件夹
sample_name=test #样本名称
sample_r1=$pipeline/test_fq/test_1.fq.gz # 样本双端测序数据1
sample_r2=$pipeline/test_fq/test_2.fq.gz # 样本双端测序数据2
ref_genome=$pipeline/database/T2T_CHM13v2.0.fa # 参考基因组
snp_known_sites=$pipeline/database/T2T_CHM13v2.0.vcf.gz # snp known sites
outdir=~/wes_result # 输出目录

## 运行脚本
# 运行fastp, 传入参数样本名称，样本双端测序数据1，样本双端测序数据2，输出目录
bash $pipeline/shell/01_fastp.sh \
$sample_name \
$sample_r1 \
$sample_r2 \
$outdir \
> $outdir/01_fastp.log 2>&1

# 运行bwa, 传入参数样本名称，样本双端测序数据1，样本双端测序数据2，参考基因组，输出目录
bash $pipeline/shell/02_bwa.sh \
$sample_name \
$sample_r1 \
$sample_r2 \
$ref_genome \
$outdir \
> $outdir/02_bwa.log 2>&1

# 运行bqsr, 传入参数样本名称，bam文件，参考基因组，snp known sites，输出目录
bash $pipeline/shell/03_bqsr.sh \
$sample_name \
$bam_file \
$ref_genome \
$snp_known_sites \
$outdir \
> $outdir/03_bqsr.log 2>&1

# 运行mutation, 传入参数样本名称，bam文件，参考基因组，snp known sites，输出目录
bash $pipeline/shell/04_mutation.sh \
$sample_name \
$outdir/03_bqsr/${sample_name}.final.bam \
$ref_genome \
$outdir \
> $outdir/04_mutation.log 2>&1

# 运行annotation, 传入参数样本名称，vcf文件，输出目录
bash $pipeline/shell/05_annotation.sh \
$sample_name \
$outdir/04_mutation/${sample_name}.norm.vcf.gz
$ref_genome \
$outdir \
> $outdir/05_annotation.log 2>&1
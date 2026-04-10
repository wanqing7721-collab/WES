# WES

## Getting started
这是基于WES双端下机数据搭建的标准化检测流程，流程包括
1. 数据质控过滤
2. 数据比对，排序，去重
3. 碱基质量矫正
4. 变异检测和变异过滤
5. 变异注释


## conda 环境的搭建
使用到的工具需要基于conda 环境进行搭建
1. 下载安装 anaconda，配置基础软件环境，教程 https://zhuanlan.zhihu.com/p/385728139
2. 创建conda环境并安装需要的工具
    conda create -n WES
    conda activate WES
### 安装 fastp 与 multiqc
```bash
conda install fastp
conda install -c bioconda multiqc
```
### 安装bwa samtools gatk4 bcftools
```bash
conda install -c bioconda bwa samtools gatk4 bcftools
```
### 安装tabix bgzip 
```bash
conda install -c bioconda tabix bgzip
```
### 安装工具ensembl vep snpeff htslib
```bash
conda install -c bioconda ensembl-vep snpeff htslib
```

## Project
shell/ 存放每个步骤的脚本
database/ 数据库
run 运行示例
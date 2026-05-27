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


# WES 外显子测序分析流程

基于 Shell 的 WES（Whole Exome Sequencing）单样本分析流程，包含质控过滤、比对、去重与变异检测等步骤。

## 流程概览

```
原始 FASTQ (R1/R2)
    │
    ▼
┌─────────────────┐
│ 01_filter       │  fastp 质控与过滤
│ 01_filter/      │
└────────┬────────┘
         │ *.clean.r1/r2.fq.gz
         ▼
┌─────────────────┐
│ 02_align        │  BWA-MEM 比对 → SortSam → MarkDuplicates
│ 02_align/       │
└────────┬────────┘
         │ *.sort.bam（变异检测输入）
         ▼
┌─────────────────┐
│ 04_mutation     │  HaplotypeCaller → GenotypeGVCFs
│ 04_mutation/    │  Mutect2（线粒体）→ bcftools norm
└─────────────────┘
```

> 说明：步骤编号为 `01`、`02`、`04`，无独立 `03` 步骤；QC 模块（`call_qc.sh`）在 `run.sh` 中默认注释，可按需启用。

## 目录结构

```
WES_pipeline/
├── run.sh                 # 主入口：串联各步骤
├── README.md              # 本文档
├── shell/
│   ├── shell.sh           # 运行示例
│   ├── 01_filter.sh       # fastp 过滤
│   ├── 02_align.sh        # 比对与去重
│   ├── 04_mutation.sh     # 变异检测与标准化
│   └── call_qc.sh         # QC 指标统计（可选）
├── test_fq/               # 测试用原始 FASTQ
└── workdir/               # 默认输出目录（测试运行产物）
```

## 依赖软件

| 工具 | 用途 |
|------|------|
| [fastp](https://github.com/OpenGene/fastp) | 原始数据质控与过滤 |
| [BWA](http://bio-bwa.sourceforge.net/) | 序列比对 |
| [samtools](http://www.htslib.org/) | BAM 查看与索引 |
| [GATK](https://gatk.broadinstitute.org/) | SortSam、MarkDuplicates、HaplotypeCaller、GenotypeGVCFs、Mutect2 |
| [bcftools](http://samtools.github.io/bcftools/) | VCF 标准化（多等位拆分） |
| [tabix](http://www.htslib.org/doc/tabix.html) | VCF 索引 |
| python | `call_qc.sh` 中 QC 统计（可选） |

建议在 conda 环境中安装并激活后再运行；各子脚本内预留了 `source ... activate` 注释，可按环境修改。

## 参考基因组准备

比对与变异检测前，参考基因组需具备完整索引。以 `ref.fa` 为例，需准备：

| 索引类型 | 工具 | 生成文件示例 |
|----------|------|----------------|
| SAMtools | `samtools faidx ref.fa` | `ref.fa.fai` |
| GATK 字典 | `gatk CreateSequenceDictionary -R ref.fa` | `ref.fa.dict` |
| BWA | `bwa index ref.fa` | `ref.fa.amb`, `.ann`, `.bwt`, `.pac`, `.sa` |

`02_align.sh` 中相关命令已注释，首次使用新参考基因组时需手动执行一次。

## 使用方法

### 主流程

```bash
bash /hwfsms104/B2C_RD1/hanwanqing/WES_pipeline/run.sh \
  <样本名> \
  <R1.fastq.gz> \
  <R2.fastq.gz> \
  <参考基因组.fa> \
  <输出目录>
```

**参数说明：**

| 位置 | 参数 | 说明 |
|------|------|------|
| 1 | `sample_name` | 样本 ID，用于输出文件命名 |
| 2 | `sample_r1` | 双端测序 R1（支持 `.fq.gz`） |
| 3 | `sample_r2` | 双端测序 R2 |
| 4 | `ref_genome` | 参考基因组 FASTA 路径（需已建索引） |
| 5 | `outdir` | 结果输出根目录（自动创建） |

### 测试示例

```bash
bash /root/WES_pipeline/run.sh \
  test \
  /root/WES_pipeline/test_fq/V350375904_L01_15_1.fq.gz \
  /root/WES_pipeline/test_fq/V350375904_L01_15_2.fq.gz \
  /root/pipelines/CSP_wdl/carrier_screening_perfect/db/GRCh37/ref/ref.fa \
  /root/WES_pipeline/workdir
```

更多示例见 `shell/shell.sh`。

### 分步运行

各步骤可单独调用，便于调试：

```bash
# 01 过滤
bash shell/01_filter.sh <样本名> <R1> <R2> <outdir>

# 02 比对（输入为 clean FASTQ）
bash shell/02_align.sh <样本名> <clean.R1> <clean.R2> <ref.fa> <outdir>

# 04 变异检测（输入为 sort.bam）
bash shell/04_mutation.sh <样本名> <sort.bam> <ref.fa> <outdir>
```

## 各步骤说明

### 01_filter — 质控过滤

- **脚本：** `shell/01_filter.sh`
- **工具：** fastp（`-w 4` 线程）
- **输入：** 原始 R1/R2 FASTQ
- **输出目录：** `{outdir}/01_filter/`

| 输出文件 | 说明 |
|----------|------|
| `{sample}.clean.r1.fq.gz` | 过滤后 R1 |
| `{sample}.clean.r2.fq.gz` | 过滤后 R2 |
| `{sample}.fastp.html` | fastp HTML 报告 |
| `{sample}.fastp.json` | fastp JSON 报告（供 QC 使用） |

### 02_align — 比对与去重

- **脚本：** `shell/02_align.sh`
- **流程：**
  1. `bwa mem`（8 线程，带 Read Group）
  2. `samtools view` 转 BAM
  3. `gatk SortSam` 坐标排序并建索引
  4. `gatk MarkDuplicates` 标记重复

- **输出目录：** `{outdir}/02_align/`

| 输出文件 | 说明 |
|----------|------|
| `{sample}.raw.bam` | 原始比对 BAM |
| `{sample}.sort.bam` | 排序后 BAM（**下游变异检测使用此文件**） |
| `{sample}.sort.bam.bai` | 排序 BAM 索引 |
| `{sample}.dup.bam` | 去重后 BAM |
| `{sample}.dup.metrics` | 重复率统计 |

> **注意：** `04_mutation` 当前使用 `{sample}.sort.bam`（排序后、MarkDuplicates 之前），而非 `dup.bam`。若需在去重后做变异检测，需修改 `run.sh` 中 `bam_file` 变量。

### 04_mutation — 变异检测

- **脚本：** `shell/04_mutation.sh`
- **流程：**
  1. `gatk HaplotypeCaller`（`-ERC GVCF`）→ gVCF
  2. `gatk GenotypeGVCFs` → 全基因组 VCF
  3. `gatk Mutect2`（`--mitochondria-mode true`）→ 线粒体 VCF
  4. `bcftools norm -m-` + `tabix` → 标准化并索引

- **输出目录：** `{outdir}/04_mutation/`

| 输出文件 | 说明 |
|----------|------|
| `{sample}.gvcf.gz` | 联合基因型 gVCF |
| `{sample}.final.vcf.gz` | 全基因组变异 VCF |
| `{sample}.final.norm.vcf.gz` | 标准化后的全基因组 VCF |
| `{sample}.chrM.vcf.gz` | 线粒体变异 VCF |
| `{sample}.chrM.norm.vcf.gz` | 标准化后的线粒体 VCF |
| `*.tbi` | 对应 tabix 索引 |

比对阶段还会在 `02_align/` 生成 `{sample}.haplotypes.bam`（HaplotypeCaller 的 `-bamout` 输出）。

## 日志文件

主流程在 `{outdir}` 下生成步骤日志：

| 日志 | 对应步骤 |
|------|----------|
| `01_fastp.log` | 01_filter |
| `02_align.log` | 02_align |
| `04_mutation.log` | 04_mutation |


## 注意事项

1. **参考基因组版本** 需与 capture 探针、注释库一致（如 GRCh37 / hg38）。
2. **线程与内存**：fastp 默认 4 线程，BWA 8 线程；GATK 步骤对内存要求较高，建议在计算节点运行。
3. **单样本流程**：当前为单样本串联脚本，无样本间联合基因型（joint calling）；多样本 gVCF 合并需另行配置 GATK GenomicsDBImport / GenotypeGVCFs 流程。
4. **外显子靶向分析**：本流程产出全基因组/全参考 VCF；外显子区域过滤、注释（如 VEP、ANNOVAR）需下游单独完成。
5. **路径配置**：`01_filter.sh` 内存在未使用的 `pipeline=/root/WES_pipeline/` 占位路径，实际以 `run.sh` 传入参数为准。

## 维护信息

- **路径：** `/root/WES_pipeline`
- **入口脚本：** `run.sh`
- **作者/维护：** hanwanqing

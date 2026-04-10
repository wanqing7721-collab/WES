#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

usage() {
  cat <<EOF
用法:
  bash scripts/cal_qc.sh [--sample NAME] [--fastq-r1 PATH] [--fastq-r2 PATH] [--fastp-json PATH] [--outdir PATH]

默认按当前流程读取:
  --sample      L01-SMA009-88_quarter
  --fastq-r1    results/01_filter/\${sample}_R1.clean.fq.gz
  --fastq-r2    results/01_filter/\${sample}_R2.clean.fq.gz
  --fastp-json  results/01_filter/\${sample}.fastp.json
  --outdir      results/01_filter
EOF
}

sample="L01-SMA009-88_quarter"
fastq_r1=""
fastq_r2=""
fastp_json=""
outdir=""

while [ $# -gt 0 ]; do
  case "$1" in
    --sample) sample="$2"; shift 2 ;;
    --fastq-r1) fastq_r1="$2"; shift 2 ;;
    --fastq-r2) fastq_r2="$2"; shift 2 ;;
    --fastp-json) fastp_json="$2"; shift 2 ;;
    --outdir) outdir="$2"; shift 2 ;;
    -h|--help) usage; exit 0 ;;
    *) echo "[ERROR] Unknown argument: $1"; usage; exit 1 ;;
  esac
done

fastq_r1="${fastq_r1:-${ROOT_DIR}/results/01_filter/${sample}_R1.clean.fq.gz}"
fastq_r2="${fastq_r2:-${ROOT_DIR}/results/01_filter/${sample}_R2.clean.fq.gz}"
fastp_json="${fastp_json:-${ROOT_DIR}/results/01_filter/${sample}.fastp.json}"
outdir="${outdir:-${ROOT_DIR}/results/01_filter}"

mkdir -p "$outdir"

if ! command -v python >/dev/null 2>&1; then
  echo "[ERROR] Missing required command: python"
  exit 1
fi

[[ -f "$fastq_r1" ]] || { echo "[ERROR] FASTQ R1 not found: $fastq_r1"; exit 1; }
[[ -f "$fastq_r2" ]] || { echo "[ERROR] FASTQ R2 not found: $fastq_r2"; exit 1; }

python - "$sample" "$fastq_r1" "$fastq_r2" "$fastp_json" "$outdir/qc_step1_metrics.tsv" <<'PY'
import gzip
import json
import sys
from pathlib import Path

sample, r1, r2, fastp_json, out = sys.argv[1:]

def open_fastq(path: str):
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "rt")

def parse_fastq(path: str):
    reads = bases = gc = q20 = q30 = 0
    with open_fastq(path) as fh:
        while True:
            h = fh.readline()
            if not h:
                break
            seq = fh.readline().strip()
            fh.readline()
            qual = fh.readline().strip()
            reads += 1
            bases += len(seq)
            gc += sum(1 for c in seq if c in "GCgc")
            q20 += sum(1 for q in qual if ord(q) - 33 >= 20)
            q30 += sum(1 for q in qual if ord(q) - 33 >= 30)
    return reads, bases, gc, q20, q30

r1_reads, r1_bases, r1_gc, r1_q20, r1_q30 = parse_fastq(r1)
r2_reads, r2_bases, r2_gc, r2_q20, r2_q30 = parse_fastq(r2)

reads = r1_reads + r2_reads
bases = r1_bases + r2_bases
gc = r1_gc + r2_gc
q20 = r1_q20 + r2_q20
q30 = r1_q30 + r2_q30

gc_rate = (gc / bases * 100.0) if bases else 0.0
q20_rate = (q20 / bases * 100.0) if bases else 0.0
q30_rate = (q30 / bases * 100.0) if bases else 0.0
avg_len = (bases / reads) if reads else 0.0

before_reads = after_reads = before_bases = after_bases = 0
dup_pct = None
fp = Path(fastp_json)
if fp.exists():
    j = json.loads(fp.read_text())
    bf = j.get("summary", {}).get("before_filtering", {})
    af = j.get("summary", {}).get("after_filtering", {})
    before_reads = int(bf.get("total_reads", 0))
    after_reads = int(af.get("total_reads", 0))
    before_bases = int(bf.get("total_bases", 0))
    after_bases = int(af.get("total_bases", 0))
    dup = j.get("duplication", {}).get("rate")
    if dup is not None:
        dup_pct = float(dup) * 100.0

reads_retained = (after_reads / before_reads * 100.0) if before_reads else 0.0
bases_retained = (after_bases / before_bases * 100.0) if before_bases else 0.0

rows = [
    ("sample", sample),
    ("total_reads", str(reads)),
    ("total_bases", str(bases)),
    ("avg_read_len", f"{avg_len:.2f}"),
    ("gc_rate_pct", f"{gc_rate:.4f}"),
    ("q20_rate_pct", f"{q20_rate:.4f}"),
    ("q30_rate_pct", f"{q30_rate:.4f}"),
    ("before_total_reads", str(before_reads) if before_reads else "NA"),
    ("after_total_reads", str(after_reads) if after_reads else "NA"),
    ("reads_retained_pct", f"{reads_retained:.4f}" if before_reads else "NA"),
    ("before_total_bases", str(before_bases) if before_bases else "NA"),
    ("after_total_bases", str(after_bases) if after_bases else "NA"),
    ("bases_retained_pct", f"{bases_retained:.4f}" if before_bases else "NA"),
    ("duplication_rate_pct", f"{dup_pct:.4f}" if dup_pct is not None else "NA"),
]

with open(out, "w") as fw:
    fw.write("metric\tvalue\n")
    for k, v in rows:
        fw.write(f"{k}\t{v}\n")

print(f"[OK] {out}")
PY

echo "[OK] Step1 QC metrics generated: $outdir/qc_step1_metrics.tsv"
#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'EOF'
Usage:
  bash scripts/04_calc_qc_metrics.sh \
    --sample SAMPLE \
    --fastq-r1 R1.fastq.gz \
    [--fastq-r2 R2.fastq.gz] \
    --bam sample.bam \
    [--vcf sample.filtered.vcf.gz] \
    [--markdup-metrics sample.markdup.metrics.txt] \
    --outdir qc_output_dir
EOF
}

sample=""
fastq_r1=""
fastq_r2=""
bam=""
vcf=""
markdup_metrics=""
outdir=""

while [ $# -gt 0 ]; do
  case "$1" in
    --sample) sample="$2"; shift 2;;
    --fastq-r1) fastq_r1="$2"; shift 2;;
    --fastq-r2) fastq_r2="$2"; shift 2;;
    --bam) bam="$2"; shift 2;;
    --vcf) vcf="$2"; shift 2;;
    --markdup-metrics) markdup_metrics="$2"; shift 2;;
    --outdir) outdir="$2"; shift 2;;
    -h|--help) usage; exit 0;;
    *) echo "[ERROR] Unknown argument: $1"; usage; exit 1;;
  esac
done

if [ -z "$sample" ] || [ -z "$fastq_r1" ] || [ -z "$bam" ] || [ -z "$outdir" ]; then
  echo "[ERROR] Missing required arguments."
  usage
  exit 1
fi

mkdir -p "$outdir"

for t in samtools bgzip python; do
  if ! command -v "$t" >/dev/null 2>&1; then
    echo "[ERROR] Missing required command: $t"
    exit 1
  fi
done

if [ ! -f "$fastq_r1" ]; then
  echo "[ERROR] FASTQ R1 not found: $fastq_r1"
  exit 1
fi
if [ ! -f "$bam" ]; then
  echo "[ERROR] BAM not found: $bam"
  exit 1
fi

echo "[INFO] Step1: FASTQ metrics calculation"
python - "$fastq_r1" "$fastq_r2" "$outdir/fastq_metrics.tsv" <<'PY'
import gzip
import sys
from pathlib import Path

def open_fastq(path):
    p = Path(path)
    if not path:
        return None
    if not p.exists():
        raise FileNotFoundError(path)
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "rt")

def parse_one(path):
    reads = 0
    bases = 0
    gc = 0
    q20 = 0
    q30 = 0
    with open_fastq(path) as fh:
        while True:
            h = fh.readline()
            if not h:
                break
            seq = fh.readline().strip()
            fh.readline()
            qual = fh.readline().strip()
            reads += 1
            bases += len(seq)
            gc += sum(1 for c in seq if c in "GCgc")
            q20 += sum(1 for q in qual if (ord(q) - 33) >= 20)
            q30 += sum(1 for q in qual if (ord(q) - 33) >= 30)
    return reads, bases, gc, q20, q30

r1 = sys.argv[1]
r2 = sys.argv[2]
out = sys.argv[3]

r1_reads, r1_bases, r1_gc, r1_q20, r1_q30 = parse_one(r1)
reads = r1_reads
bases = r1_bases
gc = r1_gc
q20 = r1_q20
q30 = r1_q30

if r2:
    r2_reads, r2_bases, r2_gc, r2_q20, r2_q30 = parse_one(r2)
    reads += r2_reads
    bases += r2_bases
    gc += r2_gc
    q20 += r2_q20
    q30 += r2_q30

gc_rate = (gc / bases * 100.0) if bases else 0.0
q20_rate = (q20 / bases * 100.0) if bases else 0.0
q30_rate = (q30 / bases * 100.0) if bases else 0.0
avg_len = (bases / reads) if reads else 0.0

with open(out, "w") as fw:
    fw.write("metric\tvalue\n")
    fw.write(f"total_reads\t{reads}\n")
    fw.write(f"total_bases\t{bases}\n")
    fw.write(f"avg_read_len\t{avg_len:.2f}\n")
    fw.write(f"gc_rate_pct\t{gc_rate:.4f}\n")
    fw.write(f"q20_rate_pct\t{q20_rate:.4f}\n")
    fw.write(f"q30_rate_pct\t{q30_rate:.4f}\n")
PY

echo "[INFO] Step2: BAM mapping and depth metrics"
samtools flagstat "$bam" > "$outdir/bam.flagstat.txt"
samtools depth -aa "$bam" > "$outdir/bam.depth.tsv"

mapped_rate_pct=$(awk '/ mapped \(/ {gsub(/[()%]/,"",$5); print $5; exit}' "$outdir/bam.flagstat.txt")
proper_pair_rate_pct=$(awk '/ properly paired \(/ {gsub(/[()%]/,"",$6); print $6; exit}' "$outdir/bam.flagstat.txt")
mean_depth=$(awk '{sum+=$3; n++} END {if(n==0) print 0; else printf "%.4f", sum/n}' "$outdir/bam.depth.tsv")
cov20_pct=$(awk '{n++; if($3>=20) c++} END {if(n==0) print 0; else printf "%.4f", c*100/n}' "$outdir/bam.depth.tsv")
cov30_pct=$(awk '{n++; if($3>=30) c++} END {if(n==0) print 0; else printf "%.4f", c*100/n}' "$outdir/bam.depth.tsv")
q20_rate_pct=$(awk -F '\t' '$1=="q20_rate_pct"{print $2}' "$outdir/fastq_metrics.tsv")
q30_rate_pct=$(awk -F '\t' '$1=="q30_rate_pct"{print $2}' "$outdir/fastq_metrics.tsv")

dup_rate="NA"
if [ -n "$markdup_metrics" ] && [ -f "$markdup_metrics" ]; then
  dup_rate=$(awk -F '\t' '/^LIBRARY\t/ {getline; print $9; exit}' "$markdup_metrics")
fi

echo "[INFO] Step3: VCF metrics (optional)"
total_variants="NA"
pass_variants="NA"
if [ -n "$vcf" ] && [ -f "$vcf" ]; then
  total_variants=$(bgzip -dc "$vcf" | awk 'BEGIN{n=0} !/^#/ {n++} END{print n+0}')
  pass_variants=$(bgzip -dc "$vcf" | awk 'BEGIN{n=0} !/^#/ && $7=="PASS" {n++} END{print n+0}')
fi

cat > "$outdir/qc_metrics.tsv" <<EOF
metric	value
sample	$sample
mapped_rate_pct	${mapped_rate_pct:-NA}
proper_pair_rate_pct	${proper_pair_rate_pct:-NA}
mean_depth	$mean_depth
coverage_ge_20x_pct	$cov20_pct
coverage_ge_30x_pct	$cov30_pct
q20_rate_pct	${q20_rate_pct:-NA}
q30_rate_pct	${q30_rate_pct:-NA}
duplication_rate	$dup_rate
total_variants	$total_variants
pass_variants	$pass_variants
EOF

cat > "$outdir/qc_calc_process.md" <<EOF
# QC 指标计算过程（$sample）

## 1. FASTQ 指标
- 输入：$fastq_r1 ${fastq_r2:+, $fastq_r2}
- 计算方式：
  - total_reads：FASTQ 记录数（4 行为 1 条 read）
  - total_bases：所有 read 碱基总和
  - avg_read_len = total_bases / total_reads
  - gc_rate_pct = (G+C)/total_bases * 100
  - q20_rate_pct = Q>=20 碱基数 / total_bases * 100（Phred+33）
  - q30_rate_pct = Q>=30 碱基数 / total_bases * 100（Phred+33）
- 输出：$outdir/fastq_metrics.tsv

## 2. BAM 指标
- 命令：samtools flagstat $bam
- 原始输出：$outdir/bam.flagstat.txt
- 命令：samtools depth -aa $bam
- 原始输出：$outdir/bam.depth.tsv
- 计算：
  - mapped_rate_pct：flagstat 中 mapped 百分比
  - proper_pair_rate_pct：flagstat 中 properly paired 百分比
  - mean_depth：depth 第3列均值
  - coverage_ge_20x_pct：depth>=20 的位点占比
  - coverage_ge_30x_pct：depth>=30 的位点占比
  - duplication_rate：MarkDuplicates metrics 的 PERCENT_DUPLICATION（如提供）

## 3. VCF 指标（可选）
- 输入：$vcf
- 计算：
  - total_variants：VCF 非注释行总数
  - pass_variants：FILTER=PASS 的变异数

## 4. 汇总结果
- 主结果：$outdir/qc_metrics.tsv
EOF

echo "[OK] QC metrics generated: $outdir/qc_metrics.tsv"
echo "[OK] QC process document: $outdir/qc_calc_process.md"

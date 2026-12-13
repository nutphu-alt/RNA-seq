#!/usr/bin/env bash
# Channel-wiring check: every process runs its stub block on tiny dummy files. Needs only Nextflow + Java.
# usage: bash tests/stub_test.sh            (from the pipeline folder)
set -euo pipefail
PIPE=$(cd "$(dirname "$0")/.." && pwd)
D=$PIPE/tests/stub_data
mkdir -p "$D"
for s in A1 A2 B1 B2; do for r in 1 2; do printf '@r\nACGT\n+\nIIII\n' | gzip > "$D/${s}_${r}.fastq.gz"; done; done
printf '>chr1\nACGTACGTACGT\n' | gzip > "$D/genome.fa.gz"
printf 'chr1\tt\ttranscript\t1\t12\t.\t+\t.\tgene_id "g1"; transcript_id "t1"; gene_name "G1";\n' > "$D/genes.gtf"
printf '>adapter\nAGATCGGAAGAGC\n' > "$D/adapters.fa"
{ echo "sample,condition,fastq_1,fastq_2"
  echo "A1,ctrl,$D/A1_1.fastq.gz,$D/A1_2.fastq.gz"
  echo "A2,ctrl,$D/A2_1.fastq.gz,$D/A2_2.fastq.gz"
  echo "B1,treat,$D/B1_1.fastq.gz,$D/B1_2.fastq.gz"
  echo "B2,treat,$D/B2_1.fastq.gz,$D/B2_2.fastq.gz"; } > "$D/samplesheet.csv"
printf 'id,variable,reference,target\ntreat_vs_ctrl,condition,ctrl,treat\n' > "$D/contrasts.csv"
cd "$D"
for m in 1 2 3; do
  nextflow run "$PIPE" -stub-run -profile stub --mode $m \
    --input "$D/samplesheet.csv" --contrasts "$D/contrasts.csv" \
    --genome_fasta "$D/genome.fa.gz" --gtf "$D/genes.gtf" --adapters "$D/adapters.fa" \
    --reference_cache "$D/reference_cache" --outdir "$D/results_mode$m" \
    --max_cpus 2 --max_memory '2 GB'      # stub tasks need 1 CPU / 1 GB; keeps the RAM launch check happy on any machine
done
# mode 3 without Trimmomatic (2026-12-13): raw reads straight to STAR, no --adapters needed
nextflow run "$PIPE" -stub-run -profile stub --mode 3 --run_trimmomatic false \
  --input "$D/samplesheet.csv" --contrasts "$D/contrasts.csv" \
  --genome_fasta "$D/genome.fa.gz" --gtf "$D/genes.gtf" --adapters "$D/no_such_adapters.fa" \
  --reference_cache "$D/reference_cache" --outdir "$D/results_mode3_notrim" \
  --max_cpus 2 --max_memory '2 GB'
echo "stub runs OK (modes 1-3, mode 3 without Trimmomatic)"

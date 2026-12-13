#!/usr/bin/env bash
# REAL-tools end-to-end test on a tiny simulated data set (~2 Mb genome, 745 real mouse gene ids,
# 4 samples x ~150k read pairs, known truth). Needs Nextflow + conda/mamba and ~6 GB RAM; ~15 min
# the first time (conda environments are built), ~3 min after.
# usage: bash tests/mini/run_mini_test.sh [workdir]
set -euo pipefail
PIPE=$(cd "$(dirname "$0")/../.." && pwd)
W=${1:-$PIPE/tests/mini/run}
mkdir -p "$W"
python3 "$PIPE/tests/mini/make_mini_data.py" "$PIPE/tests/mini/mouse_genes_ens112.tsv" "$W/data" 150000
cat > "$W/mini.config" <<CFG
params {
    input = '$W/data/samplesheet.csv';  contrasts = '$W/data/contrasts.csv'
    genome_fasta = '$W/data/genome.fa.gz';  gtf = '$W/data/genes.gtf';  adapters = '$W/data/adapters.fa'
    species = 'mouse';  genome_version = 'mini';  read_length = 100      // mouse gene ids (pipeline default: human)
    trimmomatic_qual = 'LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36'
    reference_cache = '$W/reference_cache'
    max_cpus = 2;  max_memory = '6 GB'
}
process {
    withName: 'fastqc_raw|fastqc_trimmed|trim_reads|gunzip_fasta|gunzip_gtf|star_index|star_align|salmon_reference|salmon_quant|tximport|deseq2_qc|deseq2_de|enrichment|cluster_analysis|multiqc|qualimap_rnaseq' { cpus = 2; memory = '5 GB' }
}
CFG
cd "$W"
NXF_VER=26.04.6 nextflow run "$PIPE" --mode 3 -c "$W/mini.config" --outdir "$W/results" -resume   # outdir on the command line: see nextflow.config
# expected (2026-12-11 test, defaults): 718 genes tested, 143 significant: 99 up in 4T1 (all 99 true "up"),
# 44 down (all true 'down'), 0 false positives; GO BP 'translation' top term for the up genes
cat "$W/results/mode_3/deseq2/4T1_vs_B16F10/4T1_vs_B16F10_de_counts.txt"

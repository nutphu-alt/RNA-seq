# RNA-seq

A Nextflow pipeline for bulk RNA sequencing analysis: read QC and trimming, alignment and quantification, differential expression, GO / KEGG enrichment and gene clustering.

## 1. About this project

The pipeline takes paired-end RNA-seq reads and a table of the comparisons you want, and returns:

- gene-level counts and TPM for every sample,
- sample-level QC (PCA, sample distances, size factors, gene types, mitochondrial %),
- differentially expressed genes for each comparison, with volcano plots, MA plots and heatmaps,
- GO and KEGG over-representation for the up- and down-regulated genes,
- gene clusters across all conditions,
- one MultiQC report covering reads, trimming, alignment and quantification.

Reads are aligned once with STAR [3]; the transcriptome alignments are quantified with Salmon [4] and summed to genes with tximport [5]. DESeq2 [6] fits the model once and tests each comparison, with apeglm [7] fold-change shrinkage. Enrichment uses clusterProfiler [8].

The default settings are for human (Ensembl GRCh38, release 116). Mouse is supported: see [Mouse data](#mouse-data).

## 2. Download and run

### Download

```bash
git clone https://github.com/nutphu-alt/RNA-seq.git
cd RNA-seq
```

**Requirements**

- Linux (or WSL2 on Windows), Nextflow 26.04.6, Java 17–26 and Conda. The pipeline stops on any other Nextflow version; run it with `NXF_VER=26.04.6` in front of the command. Every tool is installed by Conda on the first run; no container engine is needed.
- Memory and CPUs: STAR needs about 44 GB of memory for a mouse or human genome, so mode 3 needs a machine with at least 48 GB available to Linux (WSL2). The defaults, `--max_cpus 30` and `--max_memory '50 GB'`, are set for a 16-core / 32-thread workstation with 64 GB RAM and a 54 GB WSL2 VM (see below). On another machine, set both to what it has: mode 3 stops at launch if `max_memory` is more than the machine has.
- How the steps share that machine: STAR aligns one sample at a time (20 CPUs, 44 GB); trimming, FastQC and Salmon run beside it; Qualimap runs for each sample after its STAR and Salmon steps (it uses the strandedness Salmon detects). Per-step CPUs and memory are in `nextflow.config` (`process` block).
- Disk space:
  - Reference indices: about 30 GB, kept in `D:\RNA_seq\reference_cache` (`/mnt/d/RNA_seq/reference_cache` in WSL) so they survive a new download of the pipeline. Without a D: drive, choose another folder with `--reference_cache`.
  - Intermediate files in the work folder: 100 GB or more (four samples of ~25 M read pairs).
- Internet access on the first run (Conda environments) and for KEGG (skipped with a note if the KEGG website cannot be reached).
- On WSL2, keep the work folder and Conda environments on the Linux filesystem, not on `/mnt/c` and not in a path with a space: `-w ~/rnaseq_work` and `export NXF_CONDA_CACHEDIR=~/nxf_conda`. Give WSL enough memory: by default it gets only half of the computer's RAM. For the default settings (64 GB computer), write in `C:\Users\<you>\.wslconfig`:

  ```ini
  [wsl2]
  memory=54GB
  processors=32
  swap=16GB
  ```

  then run `wsl --shutdown` in Windows and open WSL again.

### Run

```bash
nextflow run main.nf --mode <1, 2 or 3> [other arguments]
```

| Argument | Default | Meaning |
|---|---|---|
| `--mode` | `3` | `1`, `2` or `3` (see below) |
| `--data_dir` | `data` | Folder with the input files above |
| `--design` | `~ condition` | DESeq2 design; every variable must be a sample-sheet column |
| `--species` | `human` | `human` or `mouse`; sets the GO database and KEGG organism |
| `--genome_version` | `GRCh38_ens116` | Label of the reference cache. Give each genome + annotation pair its own label |
| `--read_length` | `151` | Read length; STAR uses `read_length - 1` as `--sjdbOverhang` |
| `--de_padj`, `--de_lfc` | `0.01`, `1` | A gene is significant when padj < `de_padj` and \|log2FC\| ≥ `de_lfc` |
| `--de_lfc_type` | `shrunken` | Apply the cutoff to the apeglm-`shrunken` or the `unshrunken` log2FC |
| `--de_lfc_test` | `false` | `true`: DESeq2 tests \|log2FC\| > `de_lfc` directly (stricter) |
| `--salmon_libtype` | `A` | Library strandedness: `A` (detect), `IU`, `ISF` or `ISR` |
| `--min_trimmed_reads` | `10000` | Mode 3: a sample with fewer read pairs left after Trimmomatic is dropped (`0` keeps all) |
| `--qualimap_protocol` | `auto` | `auto` uses each sample's detected strandedness; or `non-strand-specific`, `strand-specific-forward`, `strand-specific-reverse` for all samples |
| `--stranded_threshold`, `--unstranded_threshold` | `0.8`, `0.1` | Rules of the strandedness check (see Mode 3) |
| `--run_trimmomatic`, `--run_fastqc`, `--run_kegg`, `--run_enrichment`, `--run_cluster_analysis`, `--run_qualimap`, `--run_multiqc` | `true` | Turn a step off with `false` (mode 3) |
| `--cluster_variable` | `condition` | Sample-sheet column whose groups are compared in the cluster analysis |
| `--max_cpus`, `--max_memory` | `30`, `50 GB` | Limits of your machine |
| `--reference_cache` | `/mnt/d/RNA_seq/reference_cache` | Folder for the reference indices (built once) |
| `--outdir` | `results_<date>` | Output folder. Each mode writes into its own sub-folder (`mode_1/`, `mode_2/`, `mode_3/`) |
| `-resume` | – | Continue a stopped run. On a later day, add `--run_date` with the first run's date (`yyyy-mm-dd`) |

All other settings are in `nextflow.config`.

**Reference indices are built once.** The decompressed genome, the STAR index and the Salmon reference are built on the first mode 3 run and kept in the reference cache (`D:\RNA_seq\reference_cache`; `--reference_cache`). A new `--read_length` or a GTF with a new file name gets its own index. If you replace a reference file but keep its name, delete its folder in the reference cache first, or the old index is reused.

### Mode 1: check raw reads

```bash
nextflow run main.nf --mode 1
```

Checks read quality with FastQC [1]. Reports are in `mode_1/fastqc/raw/`.

<p align="center">
<img width="700" alt="Flow chart of mode 1" src="docs/images/flowchart_mode1.png" />
</p>

### Mode 2: trim reads

```bash
nextflow run main.nf --mode 2
```

Trims the reads with Trimmomatic [2], then checks them again with FastQC. Use it to test the trimming before mode 3. Reports are in `mode_2/fastqc/trimmed/`, and the share of reads kept per sample in `mode_2/trimmed_reads/summaries/`.

<p align="center">
<img width="700" alt="Flow chart of mode 2" src="docs/images/flowchart_mode2.png" />
</p>

### Mode 3: full analysis

```bash
nextflow run main.nf --mode 3 -w ~/rnaseq_work
```

```
FastQC (raw) -> Trimmomatic -> FastQC (trimmed) -> drop samples with < 10,000 read pairs left
  -> STAR (genome BAM + transcriptome BAM, one run per sample)
  -> Salmon (alignment mode) -> strandedness check -> Qualimap rnaseq (protocol from the strandedness)
  -> tximport (gene counts and TPM)
  -> DESeq2 (model fitted once) -> one DE analysis per contrast -> GO / KEGG enrichment
                                -> cluster analysis over all conditions
  -> MultiQC report
```

Trimmomatic, FastQC, Qualimap, MultiQC, enrichment and the cluster analysis can each be turned off (`--run_trimmomatic false`, `--run_fastqc false` and so on). Without Trimmomatic the raw reads go straight to STAR, which soft-clips leftover adapter; no adapter file is needed.

**Samples with too few reads.** After Trimmomatic, a sample with fewer than `--min_trimmed_reads` read pairs left (default 10,000, as nf-core/rnaseq) is dropped with a warning: it is not aligned, and tximport and DESeq2 use the other samples. The numbers for every sample are in `trimmed_reads/summaries/read_pairs_after_trimming.tsv`. The run stops if a contrast group, or a variable of the design, is left without samples. The filter needs Trimmomatic, so it is off with `--run_trimmomatic false`.

**Strandedness check.** Salmon counts how many fragments of each sample look forward-stranded (read 1 on the gene's strand) or reverse-stranded (dUTP / TruSeq Stranded). A sample is called `forward` or `reverse` when at least 80 % agree (`--stranded_threshold`), `unstranded` when the two shares differ by at most 10 points (`--unstranded_threshold`), and `undetermined` otherwise, with the same thresholds as nf-core/rnaseq. The calls are in `expression/strandedness.tsv` and in the MultiQC report. Samples that differ (for example a different library kit, or a sample swap), an undetermined sample, or a `--salmon_libtype` that does not match the data each give a warning, but the run goes on: Salmon counts every sample with its own library type. Qualimap uses each sample's call (`--qualimap_protocol auto`).

<p align="center">
<a href="docs/images/flowchart_mode3.png"><img width="850" alt="Flow chart of mode 3" src="docs/images/flowchart_mode3.png" /></a>
<br><em>Click to enlarge.</em>
</p>

### Input files

Put your files in the `data` folder. Each mode needs only the files marked for it.

| File in `data/` | What it is | Needed by mode |
|---|---|:---:|
| `samplesheet.csv` | One row per sample: `sample,condition,fastq_1,fastq_2` | 1, 2, 3 |
| `raw_reads/<sample>_{1,2}.fastq.gz` | Paired-end reads (any location works; see below) | 1, 2, 3 |
| `adapters/adapters.fa` | Adapter sequences for Trimmomatic | 2, 3 (not with `--run_trimmomatic false`) |
| `contrasts.csv` | One row per comparison: `id,variable,reference,target` | 3 |
| `reference/Homo_sapiens.GRCh38.dna_sm.primary_assembly.fa.gz` | Genome, `.gz` or uncompressed | 3 |
| `reference/Homo_sapiens.GRCh38.116.gtf.gz` | Gene annotation, `.gz` or uncompressed | 3 |

Examples are in `assets/samplesheet_example.csv` and `assets/contrasts_example.csv`. They come from a mouse data set (4T1 and B16F10 cell lines); run such data as shown in [Mouse data](#mouse-data).

```
sample,condition,fastq_1,fastq_2
4T1_RNA1,4T1,raw_reads/4T1_RNA1_1.fastq.gz,raw_reads/4T1_RNA1_2.fastq.gz
...
id,variable,reference,target
4T1_vs_B16F10,condition,B16F10,4T1
```

- FASTQ paths can be absolute, or relative to the folder of the sample sheet.
- Sample names may contain only letters, digits, `.`, `_` and `-`, and must all be different.
- Extra columns (for example `batch`) can be used in the design: `--design "~ batch + condition"`. Put the variable you compare last.
- In `contrasts.csv`, a positive log2 fold change means higher in `target` than in `reference`.
- Save the CSV files as plain CSV. Excel's "CSV UTF-8" adds a hidden character that the pipeline rejects.

The human reference files come from Ensembl release 116 (June 2026), the last numbered Ensembl release:

```bash
mkdir -p data/reference && cd data/reference
wget https://ftp.ensembl.org/pub/release-116/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna_sm.primary_assembly.fa.gz
wget https://ftp.ensembl.org/pub/release-116/gtf/homo_sapiens/Homo_sapiens.GRCh38.116.gtf.gz
```

To keep the files elsewhere, point to them with `--data_dir`, or one by one with `--input`, `--contrasts`, `--genome_fasta`, `--gtf` and `--adapters`.

### Mouse data

For mouse samples, such as the 4T1 / B16F10 example, set the species, a cache label and the mouse reference files:

```bash
nextflow run main.nf --mode 3 -w ~/rnaseq_work \
    --species mouse --genome_version GRCm39_ens112 \
    --genome_fasta data/reference/Mus_musculus.GRCm39.dna_sm.primary_assembly.fa.gz \
    --gtf data/reference/Mus_musculus.GRCm39.112.gtf.gz
```

The same settings can be kept in a file and passed with `-params-file` (one `name: value` per line). The mouse files used for the example come from Ensembl release 112:

```bash
mkdir -p data/reference && cd data/reference
wget https://ftp.ensembl.org/pub/release-112/fasta/mus_musculus/dna/Mus_musculus.GRCm39.dna_sm.primary_assembly.fa.gz
wget https://ftp.ensembl.org/pub/release-112/gtf/mus_musculus/Mus_musculus.GRCm39.112.gtf.gz
```

`--species` must match the genome: it chooses the GO database (org.Hs.eg.db or org.Mm.eg.db) and the KEGG organism (hsa or mmu), which look up the gene ids of the annotation. Mouse genes with the human setting (or the reverse) give empty enrichment results.

## 3. Output

Mode 3 writes to `results_<date>/mode_3/`:

| Folder | Contents |
|---|---|
| `multiqc/` | `multiqc_report.html`: FastQC, Trimmomatic, STAR, Qualimap, Salmon, strandedness, gene types and mitochondrial % |
| `fastqc/raw/`, `fastqc/trimmed/` | FastQC reports (not with `--run_fastqc false`) |
| `trimmed_reads/summaries/` | Trimmomatic log and read pairs kept, per sample; `read_pairs_after_trimming.tsv`: kept or dropped (`--min_trimmed_reads`) |
| `star/<sample>/` | Sorted genome BAM + index (for IGV), STAR logs, splice junctions |
| `qualimap/<sample>/` | Reads in exons / introns / between genes, 5'–3' coverage bias, strandedness |
| `salmon/<sample>/` | Salmon quantification (`quant.sf`) and library type |
| `expression/` | `gene_counts.tsv`, `gene_tpm.tsv`, `gene_tpm_expressed.tsv` (mean TPM ≥ 1), gene types, library summary, `strandedness.tsv` |
| `deseq2/qc/` | Normalised and VST counts, PCA, sample distances, size factors, dispersion plot |
| `deseq2/<contrast>/` | `<contrast>_de_all_genes.tsv`, `<contrast>_de_significant.tsv`, volcano, MA plot, heatmaps |
| `enrichment/<contrast>/` | GO (BP, CC, MF) and KEGG tables and plots, for all, up and down genes |
| `cluster_analysis/` | Gene clusters (`gene_clusters.tsv`), heatmaps, cluster profiles |
| `pipeline_info/` | Nextflow trace, report and timeline |

The DE tables keep both the raw (`log2FoldChange`) and the shrunken (`log2FoldChange_shrunk`) fold change; `log2FC_used` and `direction` (`up`, `down`, `ns`) show the call that the volcano, heatmaps and enrichment all use.

## 4. Testing

```bash
bash tests/stub_test.sh            # checks the workflow wiring in modes 1-3 with dummy files (no tools; seconds)
bash tests/mini/run_mini_test.sh   # real tools on a small simulated data set with a known answer (~15 min first time)
```

The mini test (run as mouse) simulates 4 samples over 745 mouse genes, with ribosomal genes 8× higher and collagen / integrin / laminin / MMP genes 8× lower in one condition. Expected: 143 significant genes (99 up, 44 down), no false positives.

## 5. References

1. **FastQC:** Andrews S. FastQC: a quality control tool for high throughput sequence data. 2010. https://www.bioinformatics.babraham.ac.uk/projects/fastqc/
2. **Trimmomatic:** Bolger AM, Lohse M, Usadel B. Trimmomatic: a flexible trimmer for Illumina sequence data. *Bioinformatics.* 2014;30(15):2114–2120. [doi:10.1093/bioinformatics/btu170](https://doi.org/10.1093/bioinformatics/btu170)
3. **STAR:** Dobin A, et al. STAR: ultrafast universal RNA-seq aligner. *Bioinformatics.* 2013;29(1):15–21. [doi:10.1093/bioinformatics/bts635](https://doi.org/10.1093/bioinformatics/bts635)
4. **Salmon:** Patro R, et al. Salmon provides fast and bias-aware quantification of transcript expression. *Nat Methods.* 2017;14:417–419. [doi:10.1038/nmeth.4197](https://doi.org/10.1038/nmeth.4197)
5. **tximport:** Soneson C, Love MI, Robinson MD. Differential analyses for RNA-seq: transcript-level estimates improve gene-level inferences. *F1000Research.* 2015;4:1521. [doi:10.12688/f1000research.7563.2](https://doi.org/10.12688/f1000research.7563.2)
6. **DESeq2:** Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biol.* 2014;15:550. [doi:10.1186/s13059-014-0550-8](https://doi.org/10.1186/s13059-014-0550-8)
7. **apeglm:** Zhu A, Ibrahim JG, Love MI. Heavy-tailed prior distributions for sequence count data: removing the noise and preserving large differences. *Bioinformatics.* 2019;35(12):2084–2092. [doi:10.1093/bioinformatics/bty895](https://doi.org/10.1093/bioinformatics/bty895)
8. **clusterProfiler:** Wu T, et al. clusterProfiler 4.0: a universal enrichment tool for interpreting omics data. *The Innovation.* 2021;2(3):100141. [doi:10.1016/j.xinn.2021.100141](https://doi.org/10.1016/j.xinn.2021.100141)
9. **RSEM** (transcript sequences for Salmon): Li B, Dewey CN. RSEM: accurate transcript quantification from RNA-Seq data with or without a reference genome. *BMC Bioinformatics.* 2011;12:323. [doi:10.1186/1471-2105-12-323](https://doi.org/10.1186/1471-2105-12-323)
10. **Qualimap 2:** Okonechnikov K, Conesa A, García-Alcalde F. Qualimap 2: advanced multi-sample quality control for high-throughput sequencing data. *Bioinformatics.* 2016;32(2):292–294. [doi:10.1093/bioinformatics/btv566](https://doi.org/10.1093/bioinformatics/btv566)
11. **SAMtools:** Danecek P, et al. Twelve years of SAMtools and BCFtools. *GigaScience.* 2021;10(2):giab008. [doi:10.1093/gigascience/giab008](https://doi.org/10.1093/gigascience/giab008)
12. **MultiQC:** Ewels P, et al. MultiQC: summarize analysis results for multiple tools and samples in a single report. *Bioinformatics.* 2016;32(19):3047–3048. [doi:10.1093/bioinformatics/btw354](https://doi.org/10.1093/bioinformatics/btw354)
13. **EnhancedVolcano:** Blighe K, Rana S, Lewis M. EnhancedVolcano: publication-ready volcano plots with enhanced colouring and labeling. Bioconductor package. [doi:10.18129/B9.bioc.EnhancedVolcano](https://doi.org/10.18129/B9.bioc.EnhancedVolcano)
14. **Nextflow:** Di Tommaso P, et al. Nextflow enables reproducible computational workflows. *Nat Biotechnol.* 2017;35:316–319. [doi:10.1038/nbt.3820](https://doi.org/10.1038/nbt.3820)

#!/usr/bin/env python3
"""Tiny simulated RNA-seq data set for a REAL-tools test of the pipeline (added 2026-12-11).

Builds, in <outdir>:
  genome.fa.gz   one synthetic chromosome '1' holding every gene (Ensembl-style name)
  genes.gtf      Ensembl-style gene / transcript / exon records, real mouse gene ids and names
                 (mouse_genes_ens112.tsv = protein-coding genes from Ensembl GRCm39 release 112),
                 1-2 transcripts per gene, 2-3 exons each -> STAR splices, Salmon / tximport sum isoforms
  <sample>_{1,2}.fastq.gz  2 x 100 bp paired-end reads (unstranded by default), 4 samples:
                 4T1_RNA1, 4T1_RNA2 (condition 4T1), B16F10_RNA1, B16F10_RNA2 (condition B16F10)
  samplesheet.csv, contrasts.csv

Known truth (truth.tsv): genes named Rpl*/Rps*/Mrpl*/Mrps* are 8x higher in 4T1, genes named
Col*/Itg*/Lam*/Mmp* are 8x lower in 4T1; everything else is unchanged. Replicates differ by
negative-binomial noise (dispersion 0.02).

usage: make_mini_data.py <mouse_genes_ens112.tsv> <outdir> [fragments_per_sample=150000] [library=unstranded]
  library: unstranded | forward (read 1 on the transcript's strand, Salmon ISF) | reverse (dUTP, Salmon ISR)
  (2026-12-13, to test the pipeline's strandedness check; the same seed gives the same fragments)
"""
import gzip, os, random, re, sys

random.seed(7)
genes_tsv, outdir = sys.argv[1], sys.argv[2]
n_frag = int(sys.argv[3]) if len(sys.argv) > 3 else 150000
library = sys.argv[4] if len(sys.argv) > 4 else "unstranded"
if library not in ("unstranded", "forward", "reverse"):
    sys.exit("library must be unstranded, forward or reverse -- got " + library)
os.makedirs(outdir, exist_ok=True)
READ, FRAG_MEAN, FRAG_SD = 100, 250, 30
COMP = str.maketrans("ACGT", "TGCA")


def rseq(n):
    return "".join(random.choice("ACGT") for _ in range(n))


genes = [l.rstrip("\n").split("\t") for l in open(genes_tsv) if l.strip()]
genes = [(g, n if n else g) for g, n in genes]

up = re.compile(r"^(Rp[ls]\d|Mrp[ls]\d)")
down = re.compile(r"^(Col\d|Itg[ab]\d|Lam[abc]\d|Mmp\d)")

chrom, gtf, transcripts, truth = [], [], [], []
pos = 1
chrom.append(rseq(1000)); pos += 1000
for gi, (gid, gname) in enumerate(genes):
    n_tx = 2 if gi % 4 == 0 else 1
    exons = [rseq(random.randint(250, 700)) for _ in range(3)]
    introns = [rseq(random.randint(200, 600)) for _ in range(2)]
    strand = "+" if gi % 2 == 0 else "-"
    gene_start = pos
    coords = []
    for k in range(3):
        coords.append((pos, pos + len(exons[k]) - 1)); chrom.append(exons[k]); pos += len(exons[k])
        if k < 2:
            chrom.append(introns[k]); pos += len(introns[k])
    gene_end = pos - 1
    chrom.append(rseq(800)); pos += 800
    attrs_g = f'gene_id "{gid}"; gene_version "1"; gene_name "{gname}"; gene_source "ensembl"; gene_biotype "protein_coding";'
    gtf.append(f"1\tensembl\tgene\t{gene_start}\t{gene_end}\t.\t{strand}\t.\t{attrs_g}")
    tx_defs = [[0, 1, 2]] + ([[0, 2]] if n_tx == 2 else [])        # isoform 2 skips exon 2
    fold = 8.0 if up.match(gname) else (1 / 8.0 if down.match(gname) else 1.0)
    base = random.lognormvariate(3.0, 1.2)
    truth.append((gid, gname, "up_in_4T1" if fold > 1 else ("down_in_4T1" if fold < 1 else "unchanged")))
    for ti, ex in enumerate(tx_defs):
        tid = "ENSMUST" + gid[7:] + f"{ti}"
        tx_start, tx_end = coords[ex[0]][0], coords[ex[-1]][1]
        attrs_t = (f'gene_id "{gid}"; gene_version "1"; transcript_id "{tid}"; transcript_version "1"; '
                   f'gene_name "{gname}"; gene_biotype "protein_coding"; transcript_name "{gname}-20{ti+1}"; transcript_biotype "protein_coding";')
        gtf.append(f"1\tensembl\ttranscript\t{tx_start}\t{tx_end}\t.\t{strand}\t.\t{attrs_t}")
        order = ex if strand == "+" else list(reversed(ex))
        for en, e in enumerate(order, 1):
            gtf.append(f'1\tensembl\texon\t{coords[e][0]}\t{coords[e][1]}\t.\t{strand}\t.\t{attrs_t} exon_number "{en}";')
        seq = "".join(exons[e] for e in ex)
        if strand == "-":
            seq = seq.translate(COMP)[::-1]
        transcripts.append((tid, seq, base * (0.7 if ti == 0 else 0.3), fold))

genome = "".join(chrom)
with gzip.open(os.path.join(outdir, "genome.fa.gz"), "wt") as f:
    f.write(">1 dna_sm:chromosome chromosome:mini:1:1:%d:1 REF\n" % len(genome))
    for i in range(0, len(genome), 60):
        f.write(genome[i:i + 60] + "\n")
with open(os.path.join(outdir, "genes.gtf"), "w") as f:
    f.write("#!genome-build mini\n" + "\n".join(gtf) + "\n")
with open(os.path.join(outdir, "truth.tsv"), "w") as f:
    f.write("gene_id\tgene_name\ttruth\n" + "".join(f"{a}\t{b}\t{c}\n" for a, b, c in truth))


def nb(mean, disp=0.02):
    # negative binomial via gamma-Poisson
    lam = random.gammavariate(1 / disp, mean * disp) if mean > 0 else 0
    # Poisson by inversion for small lam, normal approx for large
    if lam > 50:
        return max(0, int(round(random.gauss(lam, lam ** 0.5))))
    L, k, p = 2.718281828 ** (-lam), 0, 1.0
    while True:
        p *= random.random()
        if p <= L:
            return k
        k += 1


samples = [("4T1_RNA1", "4T1"), ("4T1_RNA2", "4T1"), ("B16F10_RNA1", "B16F10"), ("B16F10_RNA2", "B16F10")]
qual = "I" * READ
for sid, cond in samples:
    w = [(t, s, (a * f if cond == "4T1" else a) * len(s)) for t, s, a, f in transcripts]
    tot = sum(x[2] for x in w)
    with gzip.open(os.path.join(outdir, f"{sid}_1.fastq.gz"), "wt", compresslevel=1) as r1, \
         gzip.open(os.path.join(outdir, f"{sid}_2.fastq.gz"), "wt", compresslevel=1) as r2:
        k = 0
        for tid, seq, wt in w:
            cnt = nb(n_frag * wt / tot)
            L = len(seq)
            for _ in range(cnt):
                fl = max(READ + 20, min(L, int(random.gauss(FRAG_MEAN, FRAG_SD))))
                if fl > L:
                    continue
                st = random.randint(0, L - fl)
                frag = seq[st:st + fl]
                a, b = frag[:READ], frag[-READ:].translate(COMP)[::-1]
                swap = random.random() < 0.5                    # drawn for every library: same fragments
                if library == "reverse" or (library == "unstranded" and swap):
                    a, b = b, a                                 # read 1 from the antisense strand
                k += 1
                r1.write(f"@{sid}.{k} 1\n{a}\n+\n{qual}\n")
                r2.write(f"@{sid}.{k} 2\n{b}\n+\n{qual}\n")
    print(f"{sid}: {k} fragments")

with open(os.path.join(outdir, "samplesheet.csv"), "w") as f:
    f.write("sample,condition,fastq_1,fastq_2\n")
    for sid, cond in samples:
        f.write(f"{sid},{cond},{outdir}/{sid}_1.fastq.gz,{outdir}/{sid}_2.fastq.gz\n")
with open(os.path.join(outdir, "contrasts.csv"), "w") as f:
    f.write("id,variable,reference,target\n4T1_vs_B16F10,condition,B16F10,4T1\n")
with open(os.path.join(outdir, "adapters.fa"), "w") as f:
    f.write(">TruSeq_R1\nAGATCGGAAGAGCACACGTCTGAACTCCAGTCA\n>TruSeq_R2\nAGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT\n")
print("genome %d bp, %d genes, %d transcripts" % (len(genome), len(genes), len(transcripts)))

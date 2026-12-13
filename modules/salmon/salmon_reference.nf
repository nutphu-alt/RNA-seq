// Copied from Neoantigen-discovery-V.2 on 2026-12-11; code unchanged, comments updated for RNA_seq.
/*
 * Salmon reference (added 2026-11-23): transcript FASTA + transcript -> gene table, built
 * ONCE from the reference FASTA and params.gtf and cached with storeDir under
 * <reference_cache>/salmon/<genome_version>/ (like the STAR / BWA indices).
 *
 *   <gtf base>.transcripts.fa   rsem-prepare-reference --gtf (nf-core/rnaseq's default way to
 *                               make the transcript FASTA for star_salmon; RSEM 1.3.3)
 *   <gtf base>.tx2gene_biotype.tsv  transcript_id, gene_id, gene_name, gene_biotype -- one line per GTF
 *                               'transcript' record; tximport sums transcripts to gene_id and keeps
 *                               gene_name as a label (bin/tximport_genes.R)
 *
 * The output names contain the GTF's base name, so a GTF with a NEW name gets a new cache entry.
 * 2026-12-11: the table gained a 4th column (gene_biotype from Ensembl's gene_biotype or GENCODE's gene_type)
 * and was renamed .tx2gene.tsv -> .tx2gene_biotype.tsv, so a cached 3-column table is never reused.
 * A GTF replaced IN PLACE is not detected (storeDir keys on names) -- delete the cache folder,
 * (see the reference-cache notes in nextflow.config). star_align's transcript check catches it.
 * Checks: every transcript has a transcript_id and gene_id; FASTA and table list the same number.
 */
process salmon_reference {

    tag "${params.genome_version}"
    label 'process_medium'

    // force_rebuild_salmon = true: cache bypassed for this run only (the cached copy is left untouched)
    storeDir { params.force_rebuild_salmon.toString().toBoolean()
                 ? null
                 : "${params.reference_cache}/salmon/${params.genome_version}" }

    conda "${moduleDir}/rsem_env.yaml"

    input:
    path(reference)
    path(gtf)

    output:
    tuple path("${gtf.baseName}.transcripts.fa"), path("${gtf.baseName}.tx2gene_biotype.tsv")

    script:
    """
    mkdir -p rsem
    rsem-prepare-reference --gtf ${gtf} --num-threads ${task.cpus} ${reference} rsem/genome
    mv rsem/genome.transcripts.fa ${gtf.baseName}.transcripts.fa
    rm -rf rsem

    awk -F'\\t' -v OFS='\\t' '
        \$3 == "transcript" {
            t = g = n = b = ""
            if (match(\$9, /transcript_id "[^"]+"/)) t = substr(\$9, RSTART + 15, RLENGTH - 16)
            if (match(\$9, /gene_id "[^"]+"/))       g = substr(\$9, RSTART + 9,  RLENGTH - 10)
            if (match(\$9, /gene_name "[^"]+"/))     n = substr(\$9, RSTART + 11, RLENGTH - 12)
            # gene type: Ensembl writes gene_biotype, GENCODE gene_type (2026-12-11)
            if (match(\$9, /gene_biotype "[^"]+"/))      b = substr(\$9, RSTART + 14, RLENGTH - 15)
            else if (match(\$9, /gene_type "[^"]+"/))    b = substr(\$9, RSTART + 11, RLENGTH - 12)
            if (t == "" || g == "") { bad++; next }
            print t, g, n, (b == "" ? "unknown" : b)
        }
        END { if (bad) { printf "ERROR: %d transcript record(s) without transcript_id or gene_id\\n", bad > "/dev/stderr"; exit 1 } }
    ' ${gtf} > ${gtf.baseName}.tx2gene_biotype.tsv

    n_fa=\$(grep -c '^>' ${gtf.baseName}.transcripts.fa)
    n_tx=\$(cut -f1 ${gtf.baseName}.tx2gene_biotype.tsv | sort -u | wc -l)
    n_rows=\$(wc -l < ${gtf.baseName}.tx2gene_biotype.tsv)
    if [ "\$n_fa" -ne "\$n_tx" ] || [ "\$n_tx" -ne "\$n_rows" ]; then
        echo "ERROR: transcript FASTA has \$n_fa records, tx2gene \$n_rows rows / \$n_tx unique transcripts" >&2
        exit 1
    fi
    echo "salmon_reference: \$n_fa transcripts, \$(cut -f3 ${gtf.baseName}.tx2gene_biotype.tsv | sort -u | wc -l) gene names, \$(cut -f4 ${gtf.baseName}.tx2gene_biotype.tsv | sort -u | wc -l) gene types"
    """

    stub:
    """
    touch ${gtf.baseName}.transcripts.fa ${gtf.baseName}.tx2gene_biotype.tsv
    """
}

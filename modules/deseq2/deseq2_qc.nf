/*
 * DESeq2 model (fitted ONCE) + sample-level QC (added 2026-12-11). bin/deseq2_qc.R -- see its header.
 * Output folder: <outdir>/deseq2/qc/. dds.rds is the input of every contrast and of the cluster analysis.
 */
process deseq2_qc {

    tag "design ${params.design}"
    label 'process_medium'
    publishDir "${params.outdir}/mode_${params.mode}/deseq2/qc", mode: 'copy'

    conda "${moduleDir}/../../envs/r_env.yaml"     // one shared R env for all R steps

    input:
    path(txi)
    path(annotation)
    path(samplesheet)

    output:
    path("dds.rds"), emit: dds
    path("*.{tsv,pdf,png,txt}"), emit: qc

    script:
    """
    deseq2_qc.R \\
        --txi ${txi} \\
        --samplesheet ${samplesheet} \\
        --annotation ${annotation} \\
        --design '${params.design}' \\
        --min_count ${params.min_count} \\
        --min_samples ${params.min_samples}
    """

    stub:
    """
    touch dds.rds normalized_counts.tsv vst_counts.tsv pca_PC1_PC2.pdf
    """
}

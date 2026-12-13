/*
 * Differential expression for ONE contrast (added 2026-12-11). bin/deseq2_de.R -- see its header.
 * One task per row of params.contrasts. Output folder: <outdir>/deseq2/<contrast id>/.
 */
process deseq2_de {

    tag "${id}"
    label 'process_low'
    publishDir { "${params.outdir}/mode_${params.mode}/deseq2/${id}" }, mode: 'copy'

    conda "${moduleDir}/../../envs/r_env.yaml"     // one shared R env for all R steps

    input:
    tuple val(id), val(variable), val(reference), val(target)
    path(dds)
    path(annotation)

    output:
    tuple val(id), path("${id}_de_all_genes.tsv"), emit: table
    path("*.{tsv,pdf,png,txt}"),                   emit: files

    script:
    """
    deseq2_de.R \\
        --dds ${dds} \\
        --annotation ${annotation} \\
        --id '${id}' \\
        --variable '${variable}' \\
        --reference '${reference}' \\
        --target '${target}' \\
        --padj ${params.de_padj} \\
        --lfc ${params.de_lfc} \\
        --lfc_type ${params.de_lfc_type} \\
        --lfc_test ${params.de_lfc_test} \\
        --high_lfc ${params.heatmap_high_lfc} \\
        --n_labels ${params.volcano_labels}
    """

    stub:
    """
    touch ${id}_de_all_genes.tsv ${id}_de_significant.tsv ${id}_volcano.pdf
    """
}

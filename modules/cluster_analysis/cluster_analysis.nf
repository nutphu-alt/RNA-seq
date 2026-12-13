/*
 * Cluster analysis of DE genes over every pair of conditions (added 2026-12-11).
 * bin/cluster_analysis.R -- see its header. Output folder: <outdir>/cluster_analysis/.
 */
process cluster_analysis {

    tag "${params.cluster_variable}"
    label 'process_low'
    publishDir "${params.outdir}/mode_${params.mode}/cluster_analysis", mode: 'copy'

    conda "${moduleDir}/../../envs/r_env.yaml"     // one shared R env for all R steps

    input:
    path(dds)
    path(annotation)

    output:
    path("*.{tsv,pdf,png,txt}")

    script:
    """
    cluster_analysis.R \\
        --dds ${dds} \\
        --annotation ${annotation} \\
        --variable '${params.cluster_variable}' \\
        --padj ${params.cluster_padj} \\
        --lfc ${params.cluster_lfc} \\
        --k ${params.cluster_k}
    """

    stub:
    """
    touch gene_clusters.tsv cluster_heatmap.pdf
    """
}

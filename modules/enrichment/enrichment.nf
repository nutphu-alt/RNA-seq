/*
 * GO + KEGG over-representation for ONE contrast (added 2026-12-11). bin/enrichment.R -- see its header.
 * Gene sets = the DE table's direction column, so the de_* settings apply here unchanged.
 * KEGG queries the KEGG website at run time; without network access it is skipped and
 * <id>_kegg_status.txt says why (GO still runs: it uses the local org.*.eg.db package).
 * Output folder: <outdir>/enrichment/<contrast id>/.
 */
process enrichment {

    tag "${id}"
    label 'process_low'
    publishDir { "${params.outdir}/mode_${params.mode}/enrichment/${id}" }, mode: 'copy'

    conda "${moduleDir}/../../envs/r_env.yaml"     // one shared R env for all R steps

    input:
    tuple val(id), path(de_table)

    output:
    path("*.{tsv,pdf,png,txt}")

    script:
    """
    enrichment.R \\
        --de ${de_table} \\
        --id '${id}' \\
        --species ${params.species} \\
        --qvalue ${params.enrichment_qvalue} \\
        --kegg ${params.run_kegg}
    """

    stub:
    """
    touch ${id}_GO_BP_all.tsv ${id}_kegg_status.txt
    """
}

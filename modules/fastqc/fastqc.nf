/*
 * FastQC on one paired-end sample (from Neoantigen-discovery-V.2's fastqc_raw_reads / fastqc_trimmed_reads,
 * which were identical; merged into one module 2026-12-11). main.nf passes the stage
 * ('raw' or 'trimmed'), which sets the output folder: <outdir>/fastqc/<stage>/.
 */
process fastqc {

    tag "${stage}_${condition}_${sample_id}"
    label 'process_low'
    publishDir { "${params.outdir}/mode_${params.mode}/fastqc/${stage}" }, mode: 'copy'

    conda "${moduleDir}/fastqc_env.yaml"

    input:
    tuple val(condition), val(sample_id), path(reads)
    val(stage)

    output:
    tuple val(condition), val(sample_id), path("*_fastqc.html"), path("*_fastqc.zip")

    script:
    """
    fastqc -t ${task.cpus} ${reads[0]} ${reads[1]} -o .
    """

    stub:
    """
    # named like real FastQC output (read file name minus .fastq.gz), so raw and trimmed never collide
    touch ${reads[0].simpleName}_fastqc.html ${reads[1].simpleName}_fastqc.html
    touch ${reads[0].simpleName}_fastqc.zip  ${reads[1].simpleName}_fastqc.zip
    """
}

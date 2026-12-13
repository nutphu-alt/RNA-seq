/*
 * MultiQC: one HTML report over the run's QC output (added 2026-12-11).
 *
 * Runs in mode 3 only (modes 1 and 2 give the FastQC reports alone; 2026-12-11):
 *   FastQC raw + trimmed (unless --run_fastqc false), Trimmomatic, STAR (Log.final.out), Salmon (aux_info, lib_format_counts.json),
 *   gene types and mitochondrial % (tximport_genes.R, *_mqc.tsv custom content)
 *
 * assets/multiqc_config.yaml (params.multiqc_config) sets the title, the section order (raw and trimmed
 * FastQC as two sections) and merges read 1 / read 2 into one row per sample in the General Statistics.
 * Output: <outdir>/multiqc/multiqc_report.html (+ multiqc_report_data/ with every number as a table).
 */
process multiqc {

    tag "mode ${params.mode}"
    label 'process_low'
    publishDir "${params.outdir}/mode_${params.mode}/multiqc", mode: 'copy'

    conda "${moduleDir}/multiqc_env.yaml"

    input:
    path(qc_files, stageAs: 'qc_?/*')   // every QC file / folder of the run, each staged in its own numbered folder:
                                        // Salmon and Qualimap both write one folder per sample, named by the sample id
    path(mqc_config)

    output:
    path("multiqc_report.html"), emit: report
    path("multiqc_report_data"), emit: data

    script:
    """
    multiqc --force --no-ansi --config ${mqc_config} --filename multiqc_report.html .
    """

    stub:
    """
    touch multiqc_report.html
    mkdir -p multiqc_report_data
    """
}

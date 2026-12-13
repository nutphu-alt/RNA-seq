/*
 * Qualimap rnaseq: RNA-seq QC from each sample's genome BAM (added 2026-12-12, mode 3 only).
 *
 * What it adds to the other QC steps:
 *   - reads' genomic origin: exonic / intronic / intergenic  (high intronic -> unspliced pre-mRNA;
 *     high intergenic -> genomic DNA contamination)
 *   - coverage along transcripts, 5'-3' bias                  (3'-heavy coverage = degraded RNA,
 *     especially in oligo-dT / polyA libraries)
 *   - junction motifs and a strandedness estimate (SSP)
 *
 * Input: star_align's coordinate-sorted genome BAM and the (decompressed) GTF. With -pe Qualimap counts
 * fragments and sorts each BAM by read name itself, in the task's tmp/ folder (temporary space ~ BAM size).
 * Protocol (2026-12-13): given per sample by main.nf. With params.qualimap_protocol = 'auto' (default) it is the
 * sample's strandedness detected from Salmon's lib_format_counts.json (forward -> strand-specific-forward,
 * reverse -> strand-specific-reverse, unstranded / undetermined -> non-strand-specific), so Qualimap waits for
 * that sample's Salmon run; any other value of params.qualimap_protocol is used for every sample.
 * Java heap = 80 % of task.memory.
 * Output: <outdir>/qualimap/<sample>/ (qualimapReport.html, rnaseq_qc_results.txt, raw_data_qualimapReport/),
 * also shown in the MultiQC report.
 */
process qualimap_rnaseq {

    tag "${sample_id}"
    label 'process_medium'
    publishDir "${params.outdir}/mode_${params.mode}/qualimap", mode: 'copy'

    conda "${moduleDir}/qualimap_env.yaml"

    input:
    tuple val(condition), val(sample_id), path(bam), path(bai), val(protocol)
    path(gtf)

    output:
    tuple val(sample_id), path("${sample_id}"), emit: results

    script:
    def java_mem = task.memory ? "${Math.max(1L, (task.memory.toGiga() * 0.8) as long)}G" : '4G'
    """
    unset DISPLAY                                   # headless: Qualimap draws its plots without a screen
    mkdir -p tmp
    export _JAVA_OPTIONS="-Djava.io.tmpdir=\$PWD/tmp"

    qualimap --java-mem-size=${java_mem} rnaseq \\
        -bam ${bam} \\
        -gtf ${gtf} \\
        -outdir ${sample_id} \\
        -p ${protocol} \\
        -pe \\
        -outformat HTML

    test -s ${sample_id}/rnaseq_qc_results.txt || { echo "ERROR: Qualimap wrote no ${sample_id}/rnaseq_qc_results.txt" >&2; exit 1; }
    rm -rf tmp
    """

    stub:
    """
    mkdir -p ${sample_id}/raw_data_qualimapReport
    touch ${sample_id}/rnaseq_qc_results.txt ${sample_id}/qualimapReport.html
    """
}

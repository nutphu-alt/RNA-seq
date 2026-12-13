// Copied from Neoantigen-discovery-V.2 on 2026-12-11 and adapted for RNA_seq:
//   - the first tuple element is the sample's condition (Neoantigen-discovery-V.2: sample_type);
//   - Trimmomatic's -summary (input / surviving read pairs) is written and always published (2026-12-11 review),
//     so the share of reads lost to trimming can be checked per sample;
//   - its console log is kept as <sample>_trimmomatic.log for MultiQC (MultiQC reads the log, not -summary);
//   - the -summary is emitted with the sample id (2026-12-13): main.nf reads "Both Surviving Reads" from it and drops
//     a sample with fewer than params.min_trimmed_reads read pairs (mode 3).
process trim_reads {

    tag "${sample_id}"
    // FASTQs are published only with publish_intermediates = true (disk space); the summary and log always
    publishDir { "${params.outdir}/mode_${params.mode}/trimmed_reads/${condition}" }, mode: 'copy', pattern: '*.fastq.gz', enabled: params.publish_intermediates.toString().toBoolean()
    // 2026-12-13: was '*_trimmomatic_{summary.txt,log}', which never matched <sample>_trimmomatic.log
    publishDir "${params.outdir}/mode_${params.mode}/trimmed_reads/summaries", mode: 'copy', pattern: '*_trimmomatic{_summary.txt,.log}'

    conda "${moduleDir}/trimmomatic_env.yaml"

    input:
    tuple val(condition), val(sample_id), path(reads)
    path(adapters)

    /*
     * Both paired FASTQs are matched by one glob, so consumers can index reads[0] / reads[1]
     * exactly as for the raw input. Unpaired reads are produced but not emitted (nothing uses them).
     */
    output:
    tuple val(condition), val(sample_id), path("trimmed_${sample_id}_{1,2}_paired.fastq.gz"), emit: reads
    tuple val(sample_id), path("${sample_id}_trimmomatic_summary.txt"),                      emit: summary
    path("${sample_id}_trimmomatic.log"),                                                    emit: log

    script:
    """
    trimmomatic ${params.trimmomatic} -threads ${task.cpus} \\
        -summary ${sample_id}_trimmomatic_summary.txt \\
        ${reads[0]} ${reads[1]} \\
        trimmed_${sample_id}_1_paired.fastq.gz \\
        trimmed_${sample_id}_1_unpaired.fastq.gz \\
        trimmed_${sample_id}_2_paired.fastq.gz \\
        trimmed_${sample_id}_2_unpaired.fastq.gz \\
        ILLUMINACLIP:${adapters}:${params.trimmomatic_clip} \\
        ${params.trimmomatic_qual} \\
        2> ${sample_id}_trimmomatic.log \\
        || { cat ${sample_id}_trimmomatic.log >&2; exit 1; }
    cat ${sample_id}_trimmomatic.log >&2          # still visible in .command.err
    """

    stub:
    """
    touch trimmed_${sample_id}_1_paired.fastq.gz
    touch trimmed_${sample_id}_2_paired.fastq.gz
    touch ${sample_id}_trimmomatic.log
    # same lines as a real -summary, so main.nf's read-pair check runs in stub tests too
    printf 'Input Read Pairs: 1000000\\nBoth Surviving Reads: 950000\\nBoth Surviving Read Percent: 95.00\\n' > ${sample_id}_trimmomatic_summary.txt
    """
}

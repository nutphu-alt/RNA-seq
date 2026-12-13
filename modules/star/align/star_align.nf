/*
 * STAR, ONE run per RNA sample (2026-12-11): genome BAM + transcriptome BAM.
 *
 * Neoantigen-discovery-V.2 ran STAR twice per sample: star_align_reads (variant-calling options, incl.
 * --outSAMmultNmax 1) and star_quant (Salmon options). This pipeline only quantifies, so the two
 * runs are merged into one with nf-core/rnaseq's star_salmon option set (params.star, = Neoantigen-discovery-V.2's
 * params.star_quant):
 *   --quantMode TranscriptomeSAM  -> <id>_Aligned.toTranscriptome.out.bam  (Salmon, alignment mode)
 *   genome alignments             -> <id>_sorted.bam + .bai                 (IGV / QC; coordinate-sorted)
 * No --outSAMmultNmax 1: STAR would apply it to the transcriptome BAM too, and Salmon needs every
 * locus of a multimapping read.
 *
 * Genome BAM sorting: STAR writes it Unsorted and samtools sort coordinate-sorts it with bounded
 * memory (Neoantigen-discovery-V.2 finding 2026-11-26: STAR's in-memory sort ran out of memory on > 65 M pairs).
 *
 * Check (from Neoantigen-discovery-V.2's star_quant): the transcriptome BAM's @SQ names must be exactly the
 * transcripts of the Salmon FASTA (salmon_reference). Both come from the same GTF, so a mismatch
 * means a stale cache (GTF replaced without deleting the STAR or Salmon cache folder). Fails here,
 * before Salmon.
 */
process star_align {

    tag "${condition}_${sample_id}"
    label 'process_high'

    // genome BAM + index only (2026-12-13: '*.{bam,bai}' also copied the transcriptome BAM, the Salmon input)
    publishDir { "${params.outdir}/mode_${params.mode}/star/${sample_id}" }, mode: 'copy', pattern: '*_sorted.bam*', enabled: params.publish_bams.toString().toBoolean()
    publishDir { "${params.outdir}/mode_${params.mode}/star/${sample_id}" }, mode: 'copy', pattern: '*_{Log.final.out,Log.out,SJ.out.tab}'

    conda "${moduleDir}/star_env.yaml"

    input:
    tuple val(condition), val(sample_id), path(reads)
    path(star_index_files)
    tuple path(transcripts), path(tx2gene)

    output:
    tuple val(condition), val(sample_id), path("${sample_id}_sorted.bam"), path("${sample_id}_sorted.bam.bai"), emit: bam
    tuple val(sample_id), path("${sample_id}_Aligned.toTranscriptome.out.bam"),                                emit: tx_bam
    tuple val(sample_id), path("${sample_id}_Log.final.out"),                                                  emit: log
    path("${sample_id}_SJ.out.tab"),                                                                           emit: sj
    path("${sample_id}_Log.out"),                                                                              emit: run_log

    script:
    def read_files_cmd = reads[0].name.endsWith('.gz') ? '--readFilesCommand zcat' : ''
    def sort_mem_mb    = task.memory ? Math.max(768L, ((task.memory.toMega() * 0.7) / task.cpus) as long) : 768L
    """
    STAR --runMode alignReads \\
        --runThreadN ${task.cpus} \\
        --genomeDir ${star_index_files} \\
        --readFilesIn ${reads[0]} ${reads[1]} \\
        ${read_files_cmd} \\
        --outSAMtype BAM Unsorted \\
        --quantMode TranscriptomeSAM \\
        --outSAMattrRGline ID:${sample_id} SM:${sample_id} PL:ILLUMINA LB:${sample_id} PU:unit1 \\
        --outFileNamePrefix ${sample_id}_ \\
        ${params.star}

    # genome BAM: coordinate sort (bounded memory, spills to the work dir) + index
    mkdir -p sort_tmp
    samtools sort -@ ${task.cpus} -m ${sort_mem_mb}M -T sort_tmp/${sample_id} \\
        -o ${sample_id}_sorted.bam ${sample_id}_Aligned.out.bam
    rm -rf sort_tmp ${sample_id}_Aligned.out.bam
    samtools index -@ ${task.cpus} ${sample_id}_sorted.bam

    # transcriptome BAM must list exactly the Salmon FASTA's transcripts
    samtools view -H ${sample_id}_Aligned.toTranscriptome.out.bam \\
      | awk -F'\\t' '\$1 == "@SQ" { sub(/^SN:/, "", \$2); print \$2 }' | LC_ALL=C sort > bam_transcripts.txt
    grep '^>' ${transcripts} | sed 's/^>//; s/[[:space:]].*//' | LC_ALL=C sort > fasta_transcripts.txt
    if ! cmp -s bam_transcripts.txt fasta_transcripts.txt; then
        echo "ERROR: transcripts in the STAR transcriptome BAM (\$(wc -l < bam_transcripts.txt)) differ from ${transcripts} (\$(wc -l < fasta_transcripts.txt))." >&2
        echo "       The STAR index and the Salmon reference were built from different GTFs -- delete the stale cache folder." >&2
        echo "       only in BAM: \$(LC_ALL=C comm -23 bam_transcripts.txt fasta_transcripts.txt | head -3 | tr '\\n' ' ')" >&2
        echo "       only in FASTA: \$(LC_ALL=C comm -13 bam_transcripts.txt fasta_transcripts.txt | head -3 | tr '\\n' ' ')" >&2
        exit 1
    fi
    echo "star_align: \$(wc -l < bam_transcripts.txt) transcripts, same set as the Salmon FASTA"
    rm -f bam_transcripts.txt fasta_transcripts.txt
    """

    stub:
    """
    touch ${sample_id}_sorted.bam ${sample_id}_sorted.bam.bai ${sample_id}_Aligned.toTranscriptome.out.bam
    touch ${sample_id}_Log.final.out ${sample_id}_Log.out ${sample_id}_SJ.out.tab
    """
}

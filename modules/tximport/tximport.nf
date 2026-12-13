/*
 * Gene-level counts and TPM from all Salmon runs (added 2026-12-11; replaces Neoantigen-discovery-V.2's salmon_tpm),
 * plus the gene-type QC (share of reads per gene type, mitochondrial %) for the report and MultiQC.
 * bin/tximport_genes.R -- see its header. Cohort level: one task over every sample.
 */
process tximport {

    tag "all_samples"
    label 'process_low'
    publishDir "${params.outdir}/mode_${params.mode}/expression", mode: 'copy', pattern: '*.{tsv,rds,pdf,png}', saveAs: { f -> f.endsWith('_mqc.tsv') ? null : f }   // *_mqc.tsv go to MultiQC only

    conda "${moduleDir}/../../envs/r_env.yaml"     // one shared R env for all R steps

    input:
    path(quant_dirs)                       // one Salmon folder per sample, named by sample id
    tuple path(transcripts), path(tx2gene)
    path(samplesheet)

    output:
    path("txi.rds"),                    emit: txi
    path("gene_annotation.tsv"),        emit: annotation
    path("gene_counts.tsv"),            emit: counts
    path("gene_tpm.tsv"),               emit: tpm
    path("gene_tpm_expressed.tsv"),     emit: expressed
    path("gene_lengths.tsv"),           emit: lengths
    path("salmon_library_summary.tsv"), emit: library_summary
    path("gene_biotype_summary.tsv"),   emit: biotype_summary
    path("gene_biotype_composition.{pdf,png}"), emit: biotype_plot
    path("*_mqc.tsv"),                  emit: mqc          // gene types + mitochondrial % for MultiQC

    script:
    def dirs = quant_dirs instanceof List ? quant_dirs : [quant_dirs]
    """
    tximport_genes.R ${tx2gene} ${samplesheet} ${params.tpm_threshold} ${dirs.join(' ')}
    """

    stub:
    """
    touch txi.rds gene_annotation.tsv gene_counts.tsv gene_tpm.tsv gene_tpm_expressed.tsv gene_lengths.tsv salmon_library_summary.tsv
    touch gene_biotype_summary.tsv gene_biotype_composition.pdf gene_biotype_composition.png gene_biotype_mqc.tsv mito_percent_mqc.tsv
    """
}

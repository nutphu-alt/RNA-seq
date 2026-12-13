// Copied from Neoantigen-discovery-V.2 on 2026-12-11; code unchanged, comments updated for RNA_seq.
/*
 * Salmon, alignment-based mode, one task per RNA sample (Neoantigen-discovery-V.2, 2026-11-23).
 * Salmon 2.12.0 (salmon_env.yaml). As nf-core/rnaseq 3.28.0 star_salmon: salmon quant -t <transcripts.fa> -a <STAR
 * transcriptome BAM> --libType=<explicit>. Not passed: --geneMap -- genes are summed afterwards by tximport.
 *
 * --libType from params.salmon_libtype: ISF = paired, read 1 on the transcript's strand;
 * ISR = reverse-stranded (dUTP / TruSeq Stranded); IU = unstranded; A = let Salmon detect it.
 * lib_format_counts.json (published) reports how many fragments agreed with it -- tximport_genes.R
 * prints that ratio per sample, warns when it is low, and writes expression/salmon_library_summary.tsv.
 * Extra arguments: params.salmon (default none, as nf-core).
 */
process salmon_quant {

    tag "${sample_id}"
    label 'process_medium'
    publishDir "${params.outdir}/mode_${params.mode}/salmon", mode: 'copy'

    conda "${moduleDir}/salmon_env.yaml"

    input:
    tuple val(sample_id), path(bam)
    tuple path(transcripts), path(tx2gene)

    output:
    tuple val(sample_id), path("${sample_id}"), emit: quant

    script:
    """
    salmon quant \\
        --threads ${task.cpus} \\
        -t ${transcripts} \\
        -a ${bam} \\
        --libType=${params.salmon_libtype} \\
        ${params.salmon} \\
        -o ${sample_id}

    test -s ${sample_id}/quant.sf || { echo "ERROR: Salmon wrote no ${sample_id}/quant.sf" >&2; exit 1; }
    """

    stub:
    """
    mkdir -p ${sample_id}
    touch ${sample_id}/quant.sf
    # reverse-stranded counts, so main.nf's strandedness check and Qualimap's protocol run in stub tests too
    printf '{"expected_format": "ISR", "compatible_fragment_ratio": 0.98, "ISF": 20, "ISR": 980, "IU": 0, "SF": 0, "SR": 0, "U": 0}\\n' > ${sample_id}/lib_format_counts.json
    """
}

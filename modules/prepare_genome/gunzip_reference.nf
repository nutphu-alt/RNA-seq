/*
 * Decompress a gzipped reference file (genome FASTA or GTF) ONCE and cache it (added 2026-12-11).
 *
 * STAR --genomeGenerate and rsem-prepare-reference both need plain-text input. main.nf calls this
 * only for files whose name ends in .gz; an uncompressed file is used in place (no 3 GB copy).
 * gz.baseName drops only the last extension: genome.fa.gz -> genome.fa.
 *
 * storeDir: <reference_cache>/genome/<genome_version>/<name without .gz>. Like every storeDir step,
 * the cache is keyed on the OUTPUT NAME only -- a .gz replaced in place with the same name is NOT
 * re-extracted: delete the cached file first.
 */
process gunzip_reference {

    tag "${gz.name}"
    label 'process_low'

    storeDir { params.force_rebuild_reference.toString().toBoolean()
                 ? null
                 : "${params.reference_cache}/genome/${params.genome_version}" }

    conda "${moduleDir}/gunzip_env.yaml"

    input:
    path(gz)

    output:
    path("${gz.baseName}")

    script:
    """
    gzip -cd ${gz} > ${gz.baseName}
    test -s ${gz.baseName} || { echo "ERROR: ${gz} decompressed to an empty file" >&2; exit 1; }
    """

    stub:
    """
    touch ${gz.baseName}
    """
}

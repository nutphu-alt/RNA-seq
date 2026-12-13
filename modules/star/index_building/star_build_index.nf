// Module to Build Reference Index for STAR Aligner (copied from Neoantigen-discovery-V.2, 2026-12-11)
process star_index {

    tag "star_build_index"
    label 'process_high'

    /*
     * Permanent cache -- built once, skipped on every later run.
     * To use an index you built yourself, place it at
     *   ${params.reference_cache}/star/${params.genome_version}_<GTF name>_sjdb<read_length - 1>/star_index/
     * and this process will be skipped automatically; there is no flag to set.
     *
     * The STAR version is pinned in star_env.yaml because an index is NOT
     * portable between STAR releases.
     */
    // force_rebuild_star = true: cache bypassed for this run only (the cached copy is left untouched)
    // 2026-12-11 (RNA_seq): the cache folder carries the GTF's file name and the sjdbOverhang, so a GTF
    // with a new name or a new read_length builds a new index instead of silently reusing one made for
    // another annotation / read length (Neoantigen-discovery-V.2 traps 1 and 2). A GTF replaced IN PLACE (same name)
    // is still not detected -- star_align's transcript check catches that case.
    storeDir { params.force_rebuild_star.toString().toBoolean()
                 ? null
                 : "${params.reference_cache}/star/${params.genome_version}_${file(params.gtf).name.replaceAll(/\.gz$/, '').replaceAll(/\.gtf$/, '')}_sjdb${(params.read_length as int) - 1}" }

    conda "${moduleDir}/star_env.yaml"

    input:
    path(reference)
    path(gtf)

    output:
    path("star_index")

    script:
    /*
     * STAR does NOT create --genomeDir; it aborts if the directory is absent,
     * so the declared output never existed.
     *
     * read_length is cast explicitly: a CLI override arrives as a String and
     * "150" - 1 is not valid arithmetic.
     */
    /*
     * --genomeSAindexNbases is scaled to the genome, as the STAR manual
     * requires: min(14, log2(GenomeLength)/2 - 1). The default of 14 is right
     * for a whole mouse genome but STAR itself warns it "may cause seg-fault at
     * the mapping step" on small references -- found in the Stage 8 real-tool
     * run on a 110 kb slice. A chr19-only test run (~61 Mb) needs 11.
     */
    /*
     * 2026-11-20 review: --limitGenomeGenerateRAM = task.memory. STAR's default (31 GB) is
     * enough for mouse but a human GRCh38 index can need more, and STAR then stops with
     * "not enough memory for genome generation". Only a ceiling -- the index is unchanged.
     */
    def genome_ram = task.memory ? "--limitGenomeGenerateRAM ${task.memory.toBytes()}" : ''
    """
    mkdir -p star_index

    GENOME_LEN=\$(grep -v '^>' ${reference} | tr -d '\\n' | wc -c)
    SA_NBASES=\$(awk -v L="\$GENOME_LEN" 'BEGIN { n = int(log(L) / log(2) / 2 - 1); if (n > 14) n = 14; if (n < 4) n = 4; print n }')
    echo "genome length \$GENOME_LEN bp -> --genomeSAindexNbases \$SA_NBASES"

    STAR --runMode genomeGenerate \\
        --runThreadN ${task.cpus} \\
        --genomeDir star_index \\
        --genomeFastaFiles ${reference} \\
        --sjdbGTFfile ${gtf} \\
        --sjdbOverhang ${(params.read_length as int) - 1} \\
        --genomeSAindexNbases \$SA_NBASES \\
        ${genome_ram}
    """

    stub:
    """
    mkdir -p star_index
    touch star_index/SA star_index/Genome star_index/genomeParameters.txt
    """
}

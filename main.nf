#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/*
 * RNA-seq -- bulk RNA-seq pipeline (created 2026-12-11).
 *
 * Built from two sources:
 *   - the RNA-seq part of Neoantigen-discovery-V.2 (FastQC, Trimmomatic, STAR, Salmon), and
 *   - the author's earlier interactive R scripts (DESeq2 QC, DE, volcano / MA / heatmaps, GO / KEGG ORA,
 *     cluster analysis), rewritten as non-interactive steps (bin/*.R).
 *
 * Inputs are read from params.data_dir (default data/); results go to <outdir>/mode_<mode>/ (see README.md).
 *
 *   mode 1   FastQC on raw reads
 *   mode 2   Trimmomatic + FastQC on trimmed reads
 *   mode 3   full analysis:
 *              FastQC (raw, trimmed; params.run_fastqc) -> Trimmomatic -> STAR (ONE run: genome BAM + transcriptome BAM)
 *              -> Salmon (alignment mode) -> tximport (gene counts / TPM by gene_id)
 *              -> DESeq2 QC (model fitted once) -> DESeq2 DE per contrast
 *              -> GO / KEGG enrichment per contrast -> cluster analysis over all conditions
 *              -> Qualimap rnaseq on each genome BAM (read origin, 5'-3' coverage bias)
 *              -> MultiQC report (mode 3 only)
 *
 * Differences from Neoantigen-discovery-V.2:
 *   - input is a sample sheet (sample, condition, fastq_1, fastq_2) and a contrasts table;
 *   - STAR runs once per sample (Neoantigen-discovery-V.2: twice -- variant calling + Salmon);
 *   - no duplicate removal, SplitNCigarReads, BQSR, variant callers, VEP, Sequenza;
 *   - gene tables keyed by gene_id (Neoantigen-discovery-V.2: gene_name) and estimated counts added (DESeq2 needs them);
 *   - gzipped genome FASTA / GTF accepted (decompressed once into the reference cache);
 *   - every tool is conda-based: no container engine needed.
 *
 * All parameter defaults live in nextflow.config -- not re-declared here.
 */

include { gunzip_reference as gunzip_fasta
        ; gunzip_reference as gunzip_gtf }      from './modules/prepare_genome/gunzip_reference.nf'
include { fastqc as fastqc_raw
        ; fastqc as fastqc_trimmed }            from './modules/fastqc/fastqc.nf'
include { trim_reads }                          from './modules/trimmomatic/trim_reads.nf'
include { star_index }                          from './modules/star/index_building/star_build_index.nf'
include { star_align }                          from './modules/star/align/star_align.nf'
include { salmon_reference }                    from './modules/salmon/salmon_reference.nf'
include { salmon_quant }                        from './modules/salmon/salmon_quant.nf'
include { tximport }                            from './modules/tximport/tximport.nf'
include { deseq2_qc }                           from './modules/deseq2/deseq2_qc.nf'
include { deseq2_de }                           from './modules/deseq2/deseq2_de.nf'
include { enrichment }                          from './modules/enrichment/enrichment.nf'
include { cluster_analysis }                    from './modules/cluster_analysis/cluster_analysis.nf'
include { multiqc }                             from './modules/multiqc/multiqc.nf'
include { qualimap_rnaseq }                     from './modules/qualimap/qualimap_rnaseq.nf'


/*
 * Sample sheet -> (condition, sample, [fastq_1, fastq_2]).
 * Required columns: sample, condition, fastq_1, fastq_2. Extra columns (e.g. batch) are allowed and
 * can be used in params.design. Sample ids name every output file and Salmon folder, so they must be
 * unique and file-name safe. FASTQ paths are absolute, or relative to the sample sheet's folder
 * (2026-12-13), so data/samplesheet.csv can list raw_reads/<sample>_1.fastq.gz.
 */
def read_samplesheet(path) {
    check_no_bom(path)
    def sheet_dir = file(path).parent
    return channel.fromPath(path, checkIfExists: true)
        .splitCsv(header: true, strip: true)
        .map { row ->
            ['sample', 'condition', 'fastq_1', 'fastq_2'].each { col ->
                if (!row[col]) error "Sample sheet ${path}: column '${col}' missing or empty in row ${row}"
            }
            if (!(row.sample ==~ /[A-Za-z0-9._-]+/)) error "Sample id '${row.sample}': use only letters, digits, '.', '_' and '-'"
            tuple(row.condition, row.sample,
                  [ resolve_fastq(row.fastq_1, sheet_dir), resolve_fastq(row.fastq_2, sheet_dir) ])
        }
}

// absolute path or URL: as written; relative path: relative to the sample sheet's folder
def resolve_fastq(p, sheet_dir) {
    def s = p.toString()
    return (s.startsWith('/') || s.contains('://'))
        ? file(s, checkIfExists: true)
        : file("${sheet_dir}/${s}", checkIfExists: true)
}


/*
 * A CSV saved by Excel as "CSV UTF-8" starts with an invisible byte-order mark, which becomes part of the
 * first column name ('sample' / 'id' is then reported as missing). Stop with a clear message (2026-12-13).
 */
def check_no_bom(path) {
    if (file(path, checkIfExists: true).text.startsWith('\uFEFF')) {
        error "${path} starts with a byte-order mark (Excel 'CSV UTF-8'): save it as plain CSV ('CSV (Comma delimited)')"
    }
}


// FastQC output (condition, id, [html], [zip]) -> the zip files only, for MultiQC
def fastqc_zips(ch) {
    return ch.map { _cond, _id, _html, zip -> zip }.flatten()
}


workflow {

    def executionMode = params.mode.toString().toInteger()
    if (!(executionMode in [1, 2, 3])) error "params.mode must be 1, 2 or 3 -- got '${params.mode}'"

    samplesheet = file(params.input, checkIfExists: true)
    reads_ch    = read_samplesheet(params.input)

    // sample ids must be unique
    reads_ch
        .map { _cond, id, _reads -> id }
        .toList()
        .subscribe { ids ->
            def dup = ids.countBy { i -> i }.findAll { _id, n -> n > 1 }.keySet()
            if (dup) error "Sample ids must be unique in ${params.input} -- found more than once: ${dup.join(', ')}"
        }


    // Mode 1: FastQC on raw reads
    if (executionMode == 1) {
        log.info "MODE 1 -- FastQC on raw reads"
        fastqc_raw(reads_ch, 'raw')
    }

    // Mode 2: trim + FastQC on trimmed reads
    else if (executionMode == 2) {
        log.info "MODE 2 -- Trimmomatic + FastQC on trimmed reads"
        trim = trim_reads(reads_ch, file(params.adapters, checkIfExists: true))
        fastqc_trimmed(trim.reads, 'trimmed')
    }

    // Mode 3: full analysis
    else {
        log.info "MODE 3 -- full RNA-seq analysis: design ${params.design}, contrasts ${params.contrasts}"
        adapters = file(params.adapters, checkIfExists: true)

        /*
         * Launch-time checks (2026-12-11 review): the design and the contrasts are otherwise only checked
         * by the R steps, AFTER trimming, STAR and Salmon -- hours into a real run.
         *   - every design variable is a sample-sheet column
         *   - every contrast's variable is in the design, and its reference / target are values of it
         *   - a contrast group with < 2 samples gets a warning (no replicate -> no dispersion estimate)
         *   - the DE settings (de_lfc_type, de_lfc_test, volcano_labels, de_padj, de_lfc) have valid values
         */
        if (!(params.qualimap_protocol.toString() in ['non-strand-specific', 'strand-specific-forward', 'strand-specific-reverse'])) error "params.qualimap_protocol must be non-strand-specific, strand-specific-forward or strand-specific-reverse -- got '${params.qualimap_protocol}'"
        if (!(params.de_lfc_type.toString() in ['shrunken', 'unshrunken'])) error "params.de_lfc_type must be 'shrunken' or 'unshrunken' -- got '${params.de_lfc_type}'"
        if (!(params.de_lfc_test.toString().toLowerCase() in ['true', 'false'])) error "params.de_lfc_test must be true or false -- got '${params.de_lfc_test}'"
        if (params.volcano_labels.toString().isInteger() == false || params.volcano_labels.toString().toInteger() < 0) error "params.volcano_labels must be a whole number >= 0 -- got '${params.volcano_labels}'"
        if ((params.de_padj as double) <= 0 || (params.de_padj as double) >= 1) error "params.de_padj must be between 0 and 1 -- got '${params.de_padj}'"
        if ((params.de_lfc as double) < 0) error "params.de_lfc must be >= 0 -- got '${params.de_lfc}'"
        def sheet_rows    = file(params.input).splitCsv(header: true, strip: true)
        def sheet_cols    = sheet_rows ? sheet_rows[0].keySet() : [] as Set
        def design_vars   = (params.design.toString() =~ /[A-Za-z.][A-Za-z0-9._]*/).findAll() as List
        def missing_vars  = design_vars.findAll { v -> !(v in sheet_cols) }
        if (missing_vars) error "Design '${params.design}': column(s) ${missing_vars.join(', ')} not in ${params.input}"
        check_no_bom(params.contrasts)
        file(params.contrasts, checkIfExists: true).splitCsv(header: true, strip: true).each { row ->
            if (!(row.variable in design_vars)) error "Contrast '${row.id}': variable '${row.variable}' is not in the design '${params.design}'"
            def levels = sheet_rows.collect { r -> r[row.variable] }
            [row.reference, row.target].each { lv ->
                if (!(lv in levels)) error "Contrast '${row.id}': '${lv}' is not a value of '${row.variable}' in ${params.input} (values: ${levels.toUnique().join(', ')})"
                def n = levels.count { x -> x == lv }
                if (n < 2) log.warn "Contrast '${row.id}': '${lv}' has ${n} sample -- DESeq2 needs replicates for reliable results"
            }
        }

        /*
         * Launch-time checks added 2026-12-13:
         *   - the cluster analysis variable is in the design and has >= 2 values; cluster_k is valid
         *     (before: a mistake surfaced only in the last step)
         *   - max_memory is not above the machine's RAM (STAR would be killed by the kernel, exit 137);
         *     max_cpus above the machine's CPUs only warns (oversubscription, slower)
         *   - a work dir with a space or on a Windows drive (WSL /mnt/<drive>) only warns: conda envs
         *     are built inside it by default, and conda handles both badly
         */
        if (params.run_cluster_analysis.toString().toBoolean()) {
            if (!(params.cluster_variable.toString() in design_vars)) error "params.cluster_variable '${params.cluster_variable}' is not in the design '${params.design}'"
            def n_cluster_lv = sheet_rows.collect { r -> r[params.cluster_variable.toString()] }.toUnique().size()
            if (n_cluster_lv < 2) error "params.cluster_variable '${params.cluster_variable}' has ${n_cluster_lv} value(s) in ${params.input} -- the cluster analysis needs >= 2"
            if (params.cluster_k.toString().isInteger() == false || params.cluster_k.toString().toInteger() < 1) error "params.cluster_k must be a whole number >= 1 -- got '${params.cluster_k}'"
        }

        def meminfo = file('/proc/meminfo')
        if (meminfo.exists()) {
            def ram_kb  = meminfo.readLines().find { l -> l.startsWith('MemTotal:') }.tokenize()[1] as long
            def max_mem = new nextflow.util.MemoryUnit(params.max_memory.toString())
            if (max_mem.toKilo() > ram_kb) error "params.max_memory = ${params.max_memory}, but this machine has ${String.format('%.1f', ram_kb / 1048576.0)} GB RAM (under WSL2: raise memory= in C:/Users/<you>/.wslconfig, then wsl --shutdown). Set --max_memory to the real value; STAR needs ~40 GB for a mouse / human genome."
        }
        def n_cpus = Runtime.getRuntime().availableProcessors()
        if ((params.max_cpus as int) > n_cpus) log.warn "params.max_cpus = ${params.max_cpus}, but this machine has ${n_cpus} CPUs -- tasks will be oversubscribed (set --max_cpus ${n_cpus})"

        def work_dir = workflow.workDir.toString()
        if (work_dir.contains(' ') || work_dir.startsWith('/mnt/')) log.warn "Work dir '${work_dir}' contains a space or is on a Windows drive; conda envs are built inside it by default. Use -w ~/rnaseq_work and NXF_CONDA_CACHEDIR=~/nxf_conda (see README.md)."

        /*
         * Contrasts table -> (id, variable, reference, target). log2FC > 0 = higher in target.
         */
        contrasts_ch = channel.fromPath(params.contrasts, checkIfExists: true)
            .splitCsv(header: true, strip: true)
            .map { row ->
                ['id', 'variable', 'reference', 'target'].each { col ->
                    if (!row[col]) error "Contrasts ${params.contrasts}: column '${col}' missing or empty in row ${row}"
                }
                if (!(row.id ==~ /[A-Za-z0-9._-]+/)) error "Contrast id '${row.id}': use only letters, digits, '.', '_' and '-'"
                if (row.reference == row.target) error "Contrast '${row.id}': reference and target are the same"
                tuple(row.id, row.variable, row.reference, row.target)
            }

        /*
         * Reference: gzipped FASTA / GTF are decompressed ONCE into the reference cache; plain files are
         * used in place. Both channels are value channels, shared by STAR and Salmon.
         */
        def fasta_in = file(params.genome_fasta, checkIfExists: true)
        def gtf_in   = file(params.gtf,          checkIfExists: true)
        genome_fa = fasta_in.name.endsWith('.gz') ? gunzip_fasta(fasta_in) : channel.value(fasta_in)
        gtf       = gtf_in.name.endsWith('.gz')   ? gunzip_gtf(gtf_in)     : channel.value(gtf_in)

        star_idx   = star_index(genome_fa, gtf)            // storeDir-cached
        salmon_ref = salmon_reference(genome_fa, gtf)      // storeDir-cached: (transcripts.fa, tx2gene_biotype.tsv)

        // QC + trimming. FastQC on raw and trimmed reads is on by default; --run_fastqc false skips both
        // (the reads are then checked with modes 1 and 2 only). Modes 1 and 2 always run FastQC.
        def run_fastqc = params.run_fastqc.toString().toBoolean()
        fq_raw  = run_fastqc ? fastqc_raw(reads_ch, 'raw') : channel.empty()
        trim    = trim_reads(reads_ch, adapters)
        trimmed = trim.reads
        fq_trim = run_fastqc ? fastqc_trimmed(trimmed, 'trimmed') : channel.empty()

        // Alignment (one STAR run per sample) and Salmon
        star = star_align(trimmed, star_idx, salmon_ref)
        quant_dirs = salmon_quant(star.tx_bam, salmon_ref).quant
            .map { _id, dir -> dir }
            .toSortedList { a, b -> a.name <=> b.name }     // fixed order -> reproducible task hash

        // Gene level
        genes = tximport(quant_dirs, salmon_ref, samplesheet)

        // Qualimap rnaseq: genomic origin of reads, coverage along genes (RNA degradation), per sample
        qualimap_dirs = params.run_qualimap.toString().toBoolean()
            ? qualimap_rnaseq(star.bam, gtf).results.map { _id, dir -> dir }
            : channel.empty()

        // MultiQC (mode 3 only): FastQC raw + trimmed (if run_fastqc), Trimmomatic, STAR, Qualimap, Salmon, gene types / mitochondrial %
        if (params.run_multiqc.toString().toBoolean()) {
            def mqc_config = file(params.multiqc_config, checkIfExists: true)
            mqc_files = fastqc_zips(fq_raw)
                .mix(fastqc_zips(fq_trim),
                     trim.log,
                     star.log.map { _id, f -> f },
                     qualimap_dirs,
                     quant_dirs.flatten(),
                     genes.mqc.flatten())
            multiqc(mqc_files.collect(), mqc_config)
        }

        // DESeq2: model fitted once, then one task per contrast
        qc = deseq2_qc(genes.txi, genes.annotation, samplesheet)
        de = deseq2_de(contrasts_ch, qc.dds, genes.annotation)

        if (params.run_enrichment.toString().toBoolean()) {
            enrichment(de.table)
        }
        if (params.run_cluster_analysis.toString().toBoolean()) {
            cluster_analysis(qc.dds, genes.annotation)
        }
    }   // end mode 3
}

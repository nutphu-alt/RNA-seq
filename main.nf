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
 *              FastQC (raw, trimmed; params.run_fastqc) -> Trimmomatic (params.run_trimmomatic)
 *              -> samples with < params.min_trimmed_reads read pairs left are dropped (2026-12-13)
 *              -> STAR (ONE run: genome BAM + transcriptome BAM)
 *              -> Salmon (alignment mode) -> strandedness per sample (2026-12-13)
 *              -> tximport (gene counts / TPM by gene_id)
 *              -> DESeq2 QC (model fitted once) -> DESeq2 DE per contrast
 *              -> GO / KEGG enrichment per contrast -> cluster analysis over all conditions
 *              -> Qualimap rnaseq on each genome BAM (read origin, 5'-3' coverage bias; protocol from the strandedness)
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
include { samplesheet_kept }                    from './modules/samplesheet/samplesheet_kept.nf'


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


/*
 * Trimmomatic -summary -> [input read pairs, read pairs with both reads kept] (2026-12-13). Stops on a summary without
 * these lines (Trimmomatic failed or changed its format) rather than treating the sample as empty.
 */
def trimmomatic_pairs(summary) {
    def lines = summary.readLines()
    def value = { String key ->
        def line = lines.find { l -> l.startsWith(key + ':') }
        if (!line) error "${summary.name}: no '${key}:' line -- cannot check the read pairs left after trimming"
        return line.substring(key.length() + 1).trim() as long
    }
    return [value.call('Input Read Pairs'), value.call('Both Surviving Reads')]
}


/*
 * After low-read samples are dropped (2026-12-13): stop when a contrast group, a design variable or the cluster
 * variable is left without the samples DESeq2 needs; warn for a contrast group left with one sample.
 */
def check_kept_samples(kept, sheet_rows, contrast_rows, design_vars) {
    def table = "trimmed_reads/summaries/read_pairs_after_trimming.tsv"
    if (!kept) error "No sample has >= ${params.min_trimmed_reads} read pairs after Trimmomatic (--min_trimmed_reads) -- see ${table}"
    def dropped = sheet_rows.collect { r -> r.sample }.findAll { id -> !(id in kept) }
    if (!dropped) return
    log.warn "Dropped (< ${params.min_trimmed_reads} read pairs after Trimmomatic): ${dropped.join(', ')}. Analysing ${kept.size()} sample(s); see ${table}"
    def rows = sheet_rows.findAll { r -> r.sample in kept }
    contrast_rows.each { c ->
        [c.reference, c.target].each { lv ->
            def n = rows.count { r -> r[c.variable] == lv }
            if (n == 0) error "Contrast '${c.id}': no '${lv}' sample left after dropping ${dropped.join(', ')} (--min_trimmed_reads ${params.min_trimmed_reads}) -- see ${table}"
            if (n == 1) log.warn "Contrast '${c.id}': '${lv}' has 1 sample left after dropping low-read samples -- DESeq2 needs replicates for reliable results"
        }
    }
    design_vars.each { v ->
        if (rows.collect { r -> r[v] }.toUnique().size() < 2) error "Design variable '${v}' has a single value left after dropping ${dropped.join(', ')} -- DESeq2 cannot fit '${params.design}'"
    }
    if (params.run_cluster_analysis.toString().toBoolean() && rows.collect { r -> r[params.cluster_variable.toString()] }.toUnique().size() < 2) {
        error "params.cluster_variable '${params.cluster_variable}' has a single value left after dropping ${dropped.join(', ')} -- the cluster analysis needs >= 2"
    }
}


/*
 * Strandedness of one sample from Salmon's lib_format_counts.json (2026-12-13), with nf-core/rnaseq's thresholds
 * (params.stranded_threshold 0.8, params.unstranded_threshold 0.1). Fragments compatible with a forward format
 * (read 1 on the transcript's strand: ISF, SF, OSF, MSF) against a reverse one (ISR, SR, OSR, MSR):
 *   forward share >= stranded_threshold -> 'forward'    reverse share >= stranded_threshold -> 'reverse'
 *   |forward - reverse| <= unstranded_threshold -> 'unstranded'    otherwise (or no counts) -> 'undetermined'
 */
def salmon_strandedness(quant_dir) {
    def json   = quant_dir.resolve('lib_format_counts.json')
    def counts = (json.exists() && json.size() > 0) ? (new groovy.json.JsonSlurper().parseText(json.text) as Map) : [:]
    def total  = { List keys -> keys.collect { k -> (counts[k] ?: 0) as long }.sum() as long }
    def fwd    = total.call(['ISF', 'SF', 'OSF', 'MSF'])
    def rev    = total.call(['ISR', 'SR', 'OSR', 'MSR'])
    def call   = 'undetermined'
    def f_pct  = null
    def r_pct  = null
    if (fwd + rev > 0) {
        def f = fwd / ((fwd + rev) as double)
        def r = rev / ((fwd + rev) as double)
        f_pct = Math.round(f * 1000) / 10.0d          // double: 50.0, not BigDecimal 5E+1
        r_pct = Math.round(r * 1000) / 10.0d
        if (f >= (params.stranded_threshold as double))                  call = 'forward'
        else if (r >= (params.stranded_threshold as double))             call = 'reverse'
        else if (Math.abs(f - r) <= (params.unstranded_threshold as double)) call = 'unstranded'
    }
    return [strandedness: call, forward: fwd, reverse: rev, forward_pct: f_pct, reverse_pct: r_pct,
            salmon_format: counts.expected_format ?: 'NA']
}


// Qualimap -p for a strandedness call (forward = read 1 on the transcript's strand, as Salmon ISF)
def qualimap_protocol_for(strandedness) {
    if (params.qualimap_protocol.toString() != 'auto') return params.qualimap_protocol.toString()
    if (strandedness == 'forward') return 'strand-specific-forward'
    if (strandedness == 'reverse') return 'strand-specific-reverse'
    return 'non-strand-specific'
}


/*
 * Warnings over all samples' strandedness calls (2026-12-13). Warnings only: Salmon counted each sample with its own
 * library type, so the counts stay valid, but different strandedness means a different kit or a sample swap.
 */
def check_strandedness(rows) {
    rows.findAll { r -> r[1].strandedness == 'undetermined' }.each { r ->
        log.warn "Sample '${r[0]}': strandedness undetermined (forward ${r[1].forward_pct} %, reverse ${r[1].reverse_pct} %) -- Qualimap runs it as non-strand-specific; see expression/strandedness.tsv"
    }
    def by_call = rows.findAll { r -> r[1].strandedness != 'undetermined' }.groupBy { r -> r[1].strandedness }
    if (by_call.size() > 1) {
        def detail = by_call.collect { call, rs -> "${call}: ${rs.collect { r -> r[0] }.join(', ')}" }.join(' | ')
        log.warn "Samples differ in strandedness (${detail}) -- different library kits or a sample swap? Each sample is still counted with its own library type; see expression/strandedness.tsv"
    }
    def expected = [ISF: 'forward', ISR: 'reverse', IU: 'unstranded'][params.salmon_libtype.toString()]
    if (expected) {
        def off = rows.findAll { r -> r[1].strandedness != expected }
        if (off) log.warn "--salmon_libtype ${params.salmon_libtype} expects ${expected} libraries, but ${off.collect { r -> "${r[0]} looks ${r[1].strandedness}" }.join(', ')} -- check --salmon_libtype (or use A)"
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
        def run_trimmomatic = params.run_trimmomatic.toString().toBoolean()
        if (!run_trimmomatic) log.info "run_trimmomatic = false: raw reads go straight to STAR (no Trimmomatic, no min_trimmed_reads filter)"

        /*
         * Launch-time checks (2026-12-11 review): the design and the contrasts are otherwise only checked
         * by the R steps, AFTER trimming, STAR and Salmon -- hours into a real run.
         *   - every design variable is a sample-sheet column
         *   - every contrast's variable is in the design, and its reference / target are values of it
         *   - a contrast group with < 2 samples gets a warning (no replicate -> no dispersion estimate)
         *   - the DE settings (de_lfc_type, de_lfc_test, volcano_labels, de_padj, de_lfc) have valid values
         */
        if (!(params.qualimap_protocol.toString() in ['auto', 'non-strand-specific', 'strand-specific-forward', 'strand-specific-reverse'])) error "params.qualimap_protocol must be auto, non-strand-specific, strand-specific-forward or strand-specific-reverse -- got '${params.qualimap_protocol}'"
        if (!(params.run_trimmomatic.toString().toLowerCase() in ['true', 'false'])) error "params.run_trimmomatic must be true or false -- got '${params.run_trimmomatic}'"
        if (params.min_trimmed_reads.toString().isLong() == false || params.min_trimmed_reads.toString().toLong() < 0) error "params.min_trimmed_reads must be a whole number >= 0 -- got '${params.min_trimmed_reads}'"
        if ((params.stranded_threshold as double) <= 0.5 || (params.stranded_threshold as double) > 1) error "params.stranded_threshold must be above 0.5 and at most 1 -- got '${params.stranded_threshold}'"
        if ((params.unstranded_threshold as double) < 0 || (params.unstranded_threshold as double) >= 0.5) error "params.unstranded_threshold must be from 0 to below 0.5 -- got '${params.unstranded_threshold}'"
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
        def contrast_rows = file(params.contrasts, checkIfExists: true).splitCsv(header: true, strip: true)
        contrast_rows.each { row ->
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

        /*
         * QC + trimming. FastQC on raw and trimmed reads is on by default; --run_fastqc false skips both
         * (the reads are then checked with modes 1 and 2 only). Modes 1 and 2 always run FastQC.
         * Trimmomatic is on by default; --run_trimmomatic false sends the raw reads to STAR (2026-12-13).
         * With trimming, a sample with < min_trimmed_reads read pairs left is dropped from STAR onwards (as
         * nf-core/rnaseq); FastQC still runs on its trimmed reads, to show what went wrong.
         */
        def run_fastqc = params.run_fastqc.toString().toBoolean()
        fq_raw = run_fastqc ? fastqc_raw(reads_ch, 'raw') : channel.empty()
        def fq_trim
        def trim_log
        def to_star                         // (condition, id, [read 1, read 2]) aligned by STAR
        if (run_trimmomatic) {
            trim     = trim_reads(reads_ch, file(params.adapters, checkIfExists: true))
            fq_trim  = run_fastqc ? fastqc_trimmed(trim.reads, 'trimmed') : channel.empty()
            trim_log = trim.log

            def min_pairs = params.min_trimmed_reads.toString().toLong()
            trim_pairs = trim.reads
                .map { cond, id, reads -> tuple(id, cond, reads) }
                .join(trim.summary.map { id, summary -> def n = trimmomatic_pairs(summary); tuple(id, n[0], n[1]) })   // (id, cond, reads, pairs in, pairs kept)
            to_star = trim_pairs
                .filter { r ->
                    if (r[4] < min_pairs) log.warn "Sample '${r[0]}': ${r[4]} of ${r[3]} read pairs left after Trimmomatic (< --min_trimmed_reads ${min_pairs}) -- dropped from STAR onwards"
                    r[4] >= min_pairs
                }
                .map { id, cond, reads, _n_in, _n_kept -> tuple(cond, id, reads) }
            trim_pairs
                .map { id, cond, _reads, n_in, n_kept -> "${id}\t${cond}\t${n_in}\t${n_kept}\t${n_kept >= min_pairs ? 'kept' : 'dropped'}" }
                .collectFile(name: 'read_pairs_after_trimming.tsv', newLine: true, sort: true,
                             seed: "sample\tcondition\tinput_read_pairs\tread_pairs_kept\tstatus_min_${min_pairs}",
                             storeDir: "${params.outdir}/mode_${params.mode}/trimmed_reads/summaries")
        } else {
            fq_trim  = channel.empty()
            trim_log = channel.empty()
            to_star  = reads_ch
        }

        // Samples that go on: checked against the contrasts / design, then a sample sheet with only them for tximport and DESeq2
        kept_ids = to_star
            .map { _cond, id, _reads -> id }
            .toSortedList()
            .map { ids -> check_kept_samples(ids, sheet_rows, contrast_rows, design_vars); ids }
        kept_sheet = samplesheet_kept(samplesheet, kept_ids)

        // Alignment (one STAR run per sample) and Salmon
        star = star_align(to_star, star_idx, salmon_ref)
        quant = salmon_quant(star.tx_bam, salmon_ref).quant
        quant_dirs = quant
            .map { _id, dir -> dir }
            .toSortedList { a, b -> a.name <=> b.name }     // fixed order -> reproducible task hash

        /*
         * Strandedness per sample from Salmon (2026-12-13): expression/strandedness.tsv, a MultiQC table, warnings
         * (check_strandedness), and Qualimap's protocol when qualimap_protocol = 'auto'.
         */
        strand = quant.map { id, dir -> tuple(id, salmon_strandedness(dir)) }
        strand_rows = strand
            .toSortedList { a, b -> a[0] <=> b[0] }
            .map { rows -> check_strandedness(rows); rows }
        strand_rows
            .map { rows ->
                (["sample\tstrandedness\tforward_fragments\treverse_fragments\tforward_pct\treverse_pct\tsalmon_libtype\tqualimap_protocol"] +
                 rows.collect { id, x -> "${id}\t${x.strandedness}\t${x.forward}\t${x.reverse}\t${x.forward_pct}\t${x.reverse_pct}\t${x.salmon_format}\t${qualimap_protocol_for(x.strandedness)}" }).join('\n')
            }
            .collectFile(name: 'strandedness.tsv', newLine: true, storeDir: "${params.outdir}/mode_${params.mode}/expression")
        strand_mqc = strand_rows
            .map { rows ->
                (["# id: 'strandedness'",
                  "# section_name: 'Strandedness'",
                  "# description: 'Library strandedness per sample from Salmon (lib_format_counts.json): forward / reverse share of stranded fragments; forward or reverse at >= ${params.stranded_threshold}, unstranded when they differ by <= ${params.unstranded_threshold}.'",
                  "# plot_type: 'table'",
                  "Sample\tStrandedness\tForward (%)\tReverse (%)\tSalmon library type\tQualimap protocol"] +
                 rows.collect { id, x -> "${id}\t${x.strandedness}\t${x.forward_pct}\t${x.reverse_pct}\t${x.salmon_format}\t${qualimap_protocol_for(x.strandedness)}" }).join('\n')
            }
            .collectFile(name: 'strandedness_mqc.tsv', newLine: true)

        // Gene level
        genes = tximport(quant_dirs, salmon_ref, kept_sheet)

        // Qualimap rnaseq: genomic origin of reads, coverage along genes (RNA degradation), per sample.
        // qualimap_protocol = 'auto': each sample's protocol from its strandedness (waits for its Salmon run)
        qualimap_in = params.qualimap_protocol.toString() == 'auto'
            ? star.bam.map { cond, id, bam, bai -> tuple(id, cond, bam, bai) }
                .join(strand)
                .map { id, cond, bam, bai, x -> tuple(cond, id, bam, bai, qualimap_protocol_for(x.strandedness)) }
            : star.bam.map { cond, id, bam, bai -> tuple(cond, id, bam, bai, params.qualimap_protocol.toString()) }
        qualimap_dirs = params.run_qualimap.toString().toBoolean()
            ? qualimap_rnaseq(qualimap_in, gtf).results.map { _id, dir -> dir }
            : channel.empty()

        // MultiQC (mode 3 only): FastQC raw + trimmed (if run_fastqc), Trimmomatic (if run_trimmomatic), STAR, Qualimap, Salmon,
        // strandedness, gene types / mitochondrial %
        if (params.run_multiqc.toString().toBoolean()) {
            def mqc_config = file(params.multiqc_config, checkIfExists: true)
            mqc_files = fastqc_zips(fq_raw)
                .mix(fastqc_zips(fq_trim),
                     trim_log,
                     star.log.map { _id, f -> f },
                     qualimap_dirs,
                     quant_dirs.flatten(),
                     strand_mqc,
                     genes.mqc.flatten())
            multiqc(mqc_files.collect(), mqc_config)
        }

        // DESeq2: model fitted once, then one task per contrast
        qc = deseq2_qc(genes.txi, genes.annotation, kept_sheet)
        de = deseq2_de(contrasts_ch, qc.dds, genes.annotation)

        if (params.run_enrichment.toString().toBoolean()) {
            enrichment(de.table)
        }
        if (params.run_cluster_analysis.toString().toBoolean()) {
            cluster_analysis(qc.dds, genes.annotation)
        }
    }   // end mode 3
}

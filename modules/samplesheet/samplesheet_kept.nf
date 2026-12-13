/*
 * Sample sheet restricted to the samples that go on to STAR (added 2026-12-13, mode 3).
 *
 * A sample with fewer than params.min_trimmed_reads read pairs left after Trimmomatic is dropped (as nf-core/rnaseq's
 * min_trimmed_reads). tximport and DESeq2 read the sample sheet to find their samples, so they get this copy:
 * the header plus the rows whose 'sample' value is in kept_ids, in the original order and unchanged.
 * Without dropped samples it is the original sheet. Plain awk: no conda environment.
 */
process samplesheet_kept {

    tag "${kept_ids.size()} samples"
    label 'process_low'

    input:
    path(samplesheet)
    val(kept_ids)

    output:
    path("samplesheet_kept.csv")

    script:
    """
    awk -F',' -v keep="${kept_ids.join(' ')}" '
        function trim(x) { gsub(/^[ \\t"]+|[ \\t"\\r]+\$/, "", x); return x }
        BEGIN { n = split(keep, k, " "); for (i = 1; i <= n; i++) want[k[i]] = 1 }
        NR == 1 { for (i = 1; i <= NF; i++) if (trim(\$i) == "sample") col = i; print; next }
        trim(\$col) in want { print }
    ' ${samplesheet} > samplesheet_kept.csv

    n_kept=\$(( \$(wc -l < samplesheet_kept.csv) - 1 ))
    if [ "\$n_kept" -ne ${kept_ids.size()} ]; then
        echo "ERROR: samplesheet_kept.csv has \$n_kept sample rows, expected ${kept_ids.size()} (${kept_ids.join(', ')})" >&2
        exit 1
    fi
    """
}

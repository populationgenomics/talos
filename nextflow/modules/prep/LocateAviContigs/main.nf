process LocateAviContigs {
    container params.container

    // where each contig's rows lie in DeepMind's AVI SNV zip: one line per contig, in table order, as
    // chrom, offset, length, rows. Reads only the zip's directory, the tabix index and a few blocks. Fails unless the
    // table's header is exactly the AVI columns, so a reordered table can't be encoded under the wrong names
    input:
        path table_zip

    output:
        path "ranges.tsv"

    script:
        """
        set -euo pipefail

        python -m talos.avi.zip_tabix_ranges ${table_zip} \
            --header '#CHROM' POS REF ALT raw_score PHRED \
            > ranges.tsv
        """
}

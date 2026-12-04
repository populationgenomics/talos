process EncodeAviContig {
    container params.container
    tag "${chrom}"

    // one contig of the AVI table as an echtvar archive. Its byte range of the zip is streamed through gzip and awk
    // straight into echtvar encode, so nothing but the archive is written. Fails unless echtvar reports encoding
    // exactly `rows` variants, the tabix index's count for the contig.
    //
    // The zip is staged whole but read only over this contig's range - a symlink locally or on a shared
    // filesystem. A cloud executor without lazy, ranged reads (e.g. Fusion) copies the entire zip into every task
    input:
        tuple val(chrom), val(offset), val(length), val(rows)
        path table_zip
        path header

    output:
        path "${chrom}.zip"

    script:
        """
        set -euo pipefail

        bash /talos/src/talos/avi/echtvar_encode_contig.sh \
            ${table_zip} ${chrom} ${offset} ${length} ${rows} \
            ${header} \
            /talos/src/talos/avi/alphagenome_avi_to_vcf.awk \
            /talos/echtvar/alphagenome_avi.json \
            ${chrom}.zip
        """
}

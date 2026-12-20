process EncodePerlof {
    container params.container
    publishDir params.processed_annotations, mode: 'copy'

    input:
        path parquet

    output:
        tuple path("perlof.vcf.gz"), path("perlof.zip")

    script:
        """
        set -euo pipefail

        python -m talos.scripts.parse_perlof \
            --input ${parquet} \
            --output perlof.vcf.gz

        echtvar encode perlof.zip /talos/echtvar/perlof_config.json perlof.vcf.gz
        """
}

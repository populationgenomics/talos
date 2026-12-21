process EncodePerlof {
    container params.container
    publishDir { publish_dir }, mode: 'copy'

    // PERLoF scores, one row per variant per gene, collapsed to one record per variant (perlof=GENE1:s1,GENE2:s2)
    // and encoded for echtvar. Writes <stem>.vcf.gz, the intermediate VCF, and <stem>.zip
    input:
        path parquet
        val publish_dir
        val stem

    output:
        tuple path("${stem}.vcf.gz"), path("${stem}.zip")

    script:
        """
        set -euo pipefail

        # polars sizes its thread pool from the host's cores, not the container's allocation - each thread adds buffers
        export POLARS_MAX_THREADS=${task.cpus}

        python -m talos.scripts.parse_perlof \
            --input ${parquet} \
            --output ${stem}.vcf.gz

        echtvar encode ${stem}.zip /talos/echtvar/perlof_config.json ${stem}.vcf.gz
        """
}

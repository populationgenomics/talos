process EncodeSpliceAi2Contig {
    container params.container
    tag "${chrom}"

    // one contig of the SpliceAI2 precomputed scores as an echtvar archive. The SNV and indel tables are streamed,
    // merged on position and collapsed to one record per variant straight into echtvar encode, so nothing but the
    // archive is written. Either table may be absent ([]) - there is no chrY indel table. Fails unless echtvar
    // reports encoding as many variants as records were sent. See src/talos/spliceai2/echtvar_encode_contig.sh
    input:
        tuple val(chrom), path(snv, stageAs: 'snv/*'), path(indel, stageAs: 'indel/*')

    output:
        tuple val(chrom), path("${chrom}.zip")

    script:
        // SNV rows before indel rows at a shared position
        def tables = [snv, indel].findAll { table -> table }.join(' ')
        """
        set -euo pipefail

        bash /talos/src/talos/spliceai2/echtvar_encode_contig.sh \
            ${chrom} \
            /talos/src/talos/vcf_headers/spliceai2_header.txt \
            /talos/echtvar/spliceai2_config.json \
            ${chrom}.zip \
            ${tables}
        """
}

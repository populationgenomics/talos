process AnnotateClinvarWithBcftools {
    container params.container

    input:
        tuple path(vcf), path(vcf_idx)
        // the .fai is staged beside the FASTA, where htslib looks for it - otherwise every task rebuilds it
        tuple path(ref_fa), path(ref_fai)
        path gff3

    output:
        path "clinvarbitration.annotated.tsv"

    script:
        """
        set -euo pipefail

        bcftools csq \
            --force \
            -f "${ref_fa}" \
            -g "${gff3}" \
            --unify-chr-names 'chr,-,chr' \
            "${vcf}" |
        bcftools +split-vep \
            -d \
            -s :missense \
            -f "%transcript\t%amino_acid_change\t%allele_id\t%gold_stars\n" \
            - \
            > clinvarbitration.annotated.tsv
        """
}

process AnnotateMitoVcf {
    tag "${cohort}"
    container params.container

    input:
        tuple val(cohort), path(vcf), path(panelapp_data), path(pedigree), path(talos_config), path(mitimpact), path(mitotip)
        // the .fai is staged beside the FASTA, where htslib looks for it - otherwise every task rebuilds it
        tuple path(ref_fa), path(ref_fai)
        path gff3
        path clinvar_zip

    output:
        tuple val(cohort), path("${cohort}_mito_labelled.vcf.bgz")

    script:
        """
        set -euo pipefail

        bcftools norm \
            -m -any \
            -f "${ref_fa}" \
            -Ou ${vcf} \
            --no-version | \
        bcftools csq \
            --force \
            -f "${ref_fa}" \
            -g "${gff3}" \
            --local-csq \
            -C 2 \
            --threads 4 \
            -B 10 \
            --unify-chr-names 'chr,-,chr' \
            -Oz -o "${cohort}_mito_csq_annotated.vcf.bgz" \
            -

        echtvar anno \
            -e ${clinvar_zip} \
            -e ${mitimpact} \
            -e ${mitotip} \
            "${cohort}_mito_csq_annotated.vcf.bgz" \
            "${cohort}_mito_all_annotated.vcf.bgz"

        export TALOS_CONFIG=${talos_config}

        python -m talos.reformat_and_label_mito_vcf \\
            --input "${cohort}_mito_all_annotated.vcf.bgz" \\
            --output "${cohort}_mito_labelled.vcf.bgz" \\
            --pedigree ${pedigree} \\
            --panelapp ${panelapp_data}
        """
}

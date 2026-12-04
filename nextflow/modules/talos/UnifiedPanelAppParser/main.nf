process UnifiedPanelAppParser {
    tag "${cohort}"
    container params.container
    publishDir { analysis_dir }, mode: 'copy'

    input:
        tuple val(cohort), path(check_file), path(talos_config), path(pedigree), val(analysis_dir)
        path panelapp_cache
        path hpo

    output:
        tuple val(cohort), path("${cohort}_panelapp.json")

    script:
        """
        set -euo pipefail

        export TALOS_CONFIG=${talos_config}
        python -m talos.unified_panelapp_parser \
            --input $panelapp_cache \
            --output ${cohort}_panelapp.json \
            --pedigree $pedigree \
            --hpo $hpo
        """
}

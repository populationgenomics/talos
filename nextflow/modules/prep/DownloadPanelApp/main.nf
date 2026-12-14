process DownloadPanelApp {
    container params.container
    publishDir params.processed_annotations, mode: 'copy'

    input:
        val timestamp
        // optional Talos config ([] if absent) - sets the PanelApp endpoint/default panel, and the timezone for dates
        path talos_config

    output:
        path "panelapp_${timestamp}.json"

    script:
        """
        set -euo pipefail

        ${talos_config ? "export TALOS_CONFIG=${talos_config}" : ''}
        python -m talos.download_panelapp --output panelapp_${timestamp}.json
        """
}

process PublishStaticReports {
    container params.container

    // write the report index, and copy each dataset's latest registered report to its static page, straight to GCS
    // from Metamist's aip-report analyses - so nothing is published from here. Overwrites both, so only
    // cpg_static_reports.nf calls it, at the full access level. Needs Metamist credentials in the task environment
    input:
        val(index_name)

    script:
        """
        set -euo pipefail

        python -m talos.cpg_internal.publish_static_reports --index_name ${index_name}
        """
}

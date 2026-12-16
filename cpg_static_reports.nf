#!/usr/bin/env nextflow

nextflow.enable.dsl=2

/*
    Talos Static Reports - CPG only
    ===============================

    From the HTML reports registered in Metamist (aip-report, see cpg_main.nf --metamist), overwrites:

        gs://cpg-common-test-web/reanalysis/<dataset>_index.html                                 (every report)
        gs://cpg-<dataset>-main-web/[exome/]talos/talos_static/CreateTalosHtml/summary_output.html  (latest report)

    The index is named after the run's own dataset (params.dataset, set by analysis-runner). Each report dataset is a
    main project visible to the run's credentials - see docs/CpgDeployment.md.

    Both are overwritten in place, so this only runs at the full access level.

    Usage:
    nextflow run cpg_static_reports.nf --access_level full --dataset talos
*/

include { PublishStaticReports } from './nextflow/modules/cpg/PublishStaticReports/main'


workflow {
	main:
	if (params.access_level != 'full') {
		println "cpg_static_reports.nf overwrites published pages, so only runs with --access_level full (got ${params.access_level})"
		exit 1
	}

	if (!params.dataset) {
		println "Required --dataset argument not provided"
		exit 1
	}

	PublishStaticReports(params.dataset)
}

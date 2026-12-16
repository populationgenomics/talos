#!/usr/bin/env python3

"""
Publish the CPG static report pages, from the HTML reports registered in Metamist (`aip-report`). This is the
only process of cpg_static_reports.nf. Both pages are overwritten on every run:

- an index, written to `gs://cpg-common-test-web/reanalysis/<index_name>_index.html`, linking to each dataset's
  latest report per sequencing type and short/long read (one per long-read cohort)
- a copy of each dataset's latest short-read report, per sequencing type, at a fixed address in the dataset's web
  bucket, `gs://cpg-<dataset>-main-web/[exome/]talos/talos_static/CreateTalosHtml/summary_output.html`. Genome
  reports have no prefix, as genome is the CPG default. Long-read reports have no static page

Each registered report is a single HTML file. "Latest" is by completion time, among the dataset's active, completed
reports. Datasets are the main (non `-test`) projects the run's credentials can see. Reports outside the dataset's
`main-web` bucket can't be linked, so they're skipped.

Only the `_query` and `fetch_*` functions talk to Metamist, so everything else can be tested against fixture
responses. Those import `metamist` lazily, as it's in the `cpg` extra, which only the container installs.

    python -m talos.cpg_internal.publish_static_reports --index_name talos
"""

import re
from argparse import ArgumentParser
from collections.abc import Iterable
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import jinja2
from cloudpathlib.anypath import to_anypath
from loguru import logger

from talos.cpg_internal.input_tsv_from_metamist import output_path

REPORT_TYPE = 'aip-report'

WEB_BUCKET = 'gs://cpg-{}-main-web'
WEB_URL = 'https://main-web.populationgenomics.org.au/{}'
INDEX_PATH = 'gs://cpg-common-test-web/reanalysis/{}_index.html'
STATIC_REPORT = 'talos/talos_static/CreateTalosHtml/summary_output.html'

# (long_read, is_exome): one latest report per dataset for each
type ReportKey = tuple[bool | str, bool]

COHORT_RE = re.compile(r'COH\d+')
DATE_RE = re.compile(r'(\d{4}-\d{2}-\d{2})')

JINJA_TEMPLATE_DIR = Path(__file__).absolute().parent.parent / 'templates'

PROJECTS_QUERY = """
query TalosProjects {
    myProjects {
        name
    }
}
"""

REPORTS_QUERY = """
query TalosReports($project: String!, $type: String!) {
    project(name: $project) {
        analyses(type: {eq: $type}, status: {eq: COMPLETED}, active: {eq: true}) {
            outputs
            meta
            timestampCompleted
        }
    }
}
"""


@dataclass(frozen=True)
class RegisteredReport:
    """One active aip-report analysis."""

    path: str
    is_exome: bool
    # False for short-read. For long-read, the cohort ID in the path, or True if there isn't one
    long_read: bool | str
    completed: str


@dataclass(frozen=True)
class IndexEntry:
    """One row of the index page, as report_index.html.jinja reads it."""

    dataset: str
    address: str
    is_exome: bool
    is_long_read: bool | str
    date: str


# ---- Metamist I/O ----


def _query(query_string: str, variables: dict[str, Any] | None = None) -> dict[str, Any]:
    from metamist.graphql import gql, query  # noqa: PLC0415 - the cpg extra is only installed in the container

    return query(gql(query_string), variables=variables)


def fetch_datasets() -> list[str]:
    """The main projects visible to the run's credentials. Their names are the dataset names."""
    names = {project['name'] for project in _query(PROJECTS_QUERY)['myProjects']}
    return sorted(name for name in names if not name.endswith('-test'))


def fetch_reports(dataset: str) -> list[dict[str, Any]]:
    return _query(REPORTS_QUERY, {'project': dataset, 'type': REPORT_TYPE})['project']['analyses']


# ---- transforms ----


def parse_report(analysis: dict[str, Any]) -> RegisteredReport | None:
    """
    One analysis as a report, or None if its outputs aren't a single path.

    Exome or genome is meta.sequencing_type where it's set, otherwise inferred from the path (genome is the default
    in CPG paths, so only exome appears). Long-read is inferred from the path: Talos v1 kept a separate callset per
    long-read cohort, so several can be live for one dataset.
    """
    if (path := output_path(analysis['outputs'])) is None:
        logger.debug(f'Skipping report with unexpected outputs: {analysis["outputs"]}')
        return None

    if sequencing_type := (analysis.get('meta') or {}).get('sequencing_type'):
        is_exome = sequencing_type == 'exome'
    else:
        is_exome = 'exome' in path

    long_read: bool | str = False
    if 'long_read' in path:
        long_read = cohorts[0] if (cohorts := COHORT_RE.findall(path)) else True

    return RegisteredReport(path=path, is_exome=is_exome, long_read=long_read, completed=analysis['timestampCompleted'])


def web_address(dataset: str, path: str) -> str | None:
    """The public URL of a file in the dataset's main-web bucket, or None if it's elsewhere."""
    bucket = WEB_BUCKET.format(dataset)
    if not path.startswith(f'{bucket}/'):
        return None
    return path.replace(bucket, WEB_URL.format(dataset), 1)


def static_report_path(dataset: str, is_exome: bool) -> str:
    """The fixed address of the dataset's latest short-read report. Genome, the CPG default, has no prefix."""
    return f'{WEB_BUCKET.format(dataset)}/{"exome/" if is_exome else ""}{STATIC_REPORT}'


def latest_reports(dataset: str, reports: Iterable[RegisteredReport]) -> dict[ReportKey, RegisteredReport]:
    """
    {(long_read, is_exome): report} of the newest report by completion time, for each sequencing type and
    short-read/long-read cohort. Reports outside the dataset's web bucket are skipped.
    """
    latest: dict[ReportKey, RegisteredReport] = {}
    for report in reports:
        if web_address(dataset, report.path) is None:
            logger.debug(f'Skipping {report.path}, not in the {dataset} web bucket')
            continue
        key = (report.long_read, report.is_exome)
        # ISO timestamps, so they sort as strings
        if key not in latest or report.completed > latest[key].completed:
            latest[key] = report
    return latest


def index_entry(dataset: str, report: RegisteredReport) -> IndexEntry:
    """
    The index row for one of the dataset's latest reports, linking to the report itself. The date is the one in
    its filename (`*YYYY-MM-DD*.html`), or its completion date if there isn't one.
    """
    address = web_address(dataset, report.path)
    if address is None:
        raise ValueError(f'{report.path} is not in the {dataset} web bucket')
    date = match.group(1) if (match := DATE_RE.search(Path(report.path).name)) else report.completed[:10]
    return IndexEntry(
        dataset=dataset,
        address=address,
        is_exome=report.is_exome,
        is_long_read=report.long_read,
        date=date,
    )


def render_index(entries: list[IndexEntry]) -> str:
    env = jinja2.Environment(loader=jinja2.FileSystemLoader(JINJA_TEMPLATE_DIR), autoescape=True)
    content = env.get_template('report_index.html.jinja').render(reports=entries)
    return '\n'.join(line for line in content.split('\n') if line.strip())


# ---- gather and write ----


def copy_report(source: str, destination: str) -> bool:
    """Copy a report over the static one. False, with a warning, if the registered report is gone."""
    if not (source_path := to_anypath(source)).exists():
        logger.warning(f'Registered report {source} is missing, leaving {destination} as it is')
        return False
    logger.info(f'Copying {source} to {destination}')
    source_path.copy(to_anypath(destination), force_overwrite_to_cloud=True)
    return True


def cli_main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--index_name', required=True, help=f'The index is written to {INDEX_PATH.format("<name>")}')
    args = parser.parse_args()
    main(index_name=args.index_name)


def main(index_name: str):
    """
    Find every dataset's registered reports, write the index page, and copy each latest report to its static page.

    Args:
        index_name (str): the index is written to INDEX_PATH, with this name
    """
    datasets = fetch_datasets()
    logger.info(f'Finding reports for datasets: {", ".join(datasets)}')

    # gather everything before writing anything, so a Metamist failure leaves the existing pages as they are
    reports: dict[str, list[RegisteredReport]] = {}
    for dataset in datasets:
        reports[dataset] = [report for analysis in fetch_reports(dataset) if (report := parse_report(analysis))]

    latest = {dataset: latest_reports(dataset, reports[dataset]) for dataset in datasets}

    entries = [index_entry(dataset, report) for dataset in datasets for report in latest[dataset].values()]
    index_path = INDEX_PATH.format(index_name)
    logger.info(f'Writing an index of {len(entries)} reports to {index_path}')
    to_anypath(index_path).write_text(render_index(entries))

    # only short-read reports have a static page
    for dataset in datasets:
        for (long_read, is_exome), report in latest[dataset].items():
            if not long_read:
                copy_report(report.path, static_report_path(dataset, is_exome))


if __name__ == '__main__':
    cli_main()

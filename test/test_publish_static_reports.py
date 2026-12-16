"""
Tests for talos.cpg_internal.publish_static_reports. The fetch_* functions are the only Metamist I/O, so they're
replaced with fixtures, along with copy_report.
"""

from typing import Any

import pytest

from talos.cpg_internal import publish_static_reports as psr

WEB = 'gs://cpg-alpha-main-web'
V2_REPORT = 'talos/COH1/analysis_20261201/COH1_report_2026-12-01.html'
URL = 'https://main-web.populationgenomics.org.au/alpha'


def _analysis(path: str, completed: str = '2026-01-01T00:00:00', meta: dict | None = None) -> dict[str, Any]:
    return {'outputs': {'path': path}, 'meta': meta or {}, 'timestampCompleted': completed}


def _report(
    path: str,
    completed: str = '2026-01-01T00:00:00',
    is_exome: bool = False,
    long_read: bool | str = False,
) -> psr.RegisteredReport:
    return psr.RegisteredReport(path=path, is_exome=is_exome, long_read=long_read, completed=completed)


@pytest.mark.parametrize(
    ('analysis', 'is_exome', 'long_read'),
    [
        # Talos v2 layout, sequencing type from meta
        (_analysis(f'{WEB}/exome/{V2_REPORT}', meta={'sequencing_type': 'exome'}), True, False),
        (_analysis(f'{WEB}/genome/{V2_REPORT}', meta={'sequencing_type': 'genome'}), False, False),
        # Talos v1 layout, inferred from the path
        (_analysis(f'{WEB}/exome/reanalysis/2025-01-01.html'), True, False),
        (_analysis(f'{WEB}/reanalysis/2025-01-01.html'), False, False),
        (_analysis(f'{WEB}/reanalysis/long_read/COH0042/2025-01-01.html'), False, 'COH0042'),
        (_analysis(f'{WEB}/reanalysis/long_read/2025-01-01.html'), False, True),
    ],
)  # fmt: skip
def test_parse_report(analysis, is_exome, long_read):
    report = psr.parse_report(analysis)
    assert report is not None
    assert (report.is_exome, report.long_read) == (is_exome, long_read)


def test_parse_report_unexpected_outputs():
    assert psr.parse_report({'outputs': {'other': 1}, 'meta': {}, 'timestampCompleted': 'x'}) is None


def test_web_address():
    assert psr.web_address('alpha', f'{WEB}/genome/talos/r.html') == f'{URL}/genome/talos/r.html'
    assert psr.web_address('alpha', 'gs://cpg-alpha-main/genome/talos/r.html') is None
    # another dataset sharing a prefix
    assert psr.web_address('alpha', 'gs://cpg-alpha-main-web2/r.html') is None


def test_static_report_path():
    assert psr.static_report_path('alpha', is_exome=False) == (
        f'{WEB}/talos/talos_static/CreateTalosHtml/summary_output.html'
    )
    assert psr.static_report_path('alpha', is_exome=True) == (
        f'{WEB}/exome/talos/talos_static/CreateTalosHtml/summary_output.html'
    )


def test_latest_reports():
    reports = [
        _report(f'{WEB}/genome/a/old.html', completed='2026-01-01T00:00:00'),
        _report(f'{WEB}/genome/a/new.html', completed='2026-06-01T00:00:00'),
        _report(f'{WEB}/exome/a/exome.html', completed='2026-02-01T00:00:00', is_exome=True),
        # each long-read cohort is kept separately
        _report(f'{WEB}/long_read/COH1/old.html', completed='2026-03-01T00:00:00', long_read='COH1'),
        _report(f'{WEB}/long_read/COH1/new.html', completed='2026-04-01T00:00:00', long_read='COH1'),
        _report(f'{WEB}/long_read/COH2/lr.html', completed='2026-01-01T00:00:00', long_read='COH2'),
        # newest, but can't be linked
        _report('gs://cpg-alpha-main/genome/a/not_web.html', completed='2026-07-01T00:00:00'),
    ]
    latest = psr.latest_reports('alpha', reports)
    assert {key: report.path for key, report in latest.items()} == {
        (False, False): f'{WEB}/genome/a/new.html',
        (False, True): f'{WEB}/exome/a/exome.html',
        ('COH1', False): f'{WEB}/long_read/COH1/new.html',
        ('COH2', False): f'{WEB}/long_read/COH2/lr.html',
    }


def test_latest_reports_none():
    assert psr.latest_reports('alpha', []) == {}


def test_index_entry():
    report = _report(f'{WEB}/exome/{V2_REPORT}', completed='2026-12-02T03:00:00', is_exome=True)
    assert psr.index_entry('alpha', report) == psr.IndexEntry(
        dataset='alpha',
        address=f'{URL}/exome/{V2_REPORT}',
        is_exome=True,
        is_long_read=False,
        date='2026-12-01',
    )


def test_index_entry_undated_filename():
    # no date in the filename, so the completion date
    report = _report(f'{WEB}/reanalysis/summary_output.html', completed='2025-03-04T05:00:00')
    assert psr.index_entry('alpha', report).date == '2025-03-04'


def test_index_entry_outside_web_bucket():
    with pytest.raises(ValueError, match='not in the alpha web bucket'):
        psr.index_entry('alpha', _report('gs://cpg-alpha-main/r.html'))


def test_render_index():
    entries = [psr.IndexEntry('alpha', f'{URL}/r_2026-12-01.html', True, 'COH0042', '2026-12-01')]
    html = psr.render_index(entries)
    assert f'href="{URL}/r_2026-12-01.html"' in html
    assert 'Exome' in html
    assert 'Long-Read (COH0042)' in html
    assert '\n\n' not in html


def test_main(monkeypatch, tmp_path):
    analyses = {
        'alpha': [
            _analysis(f'{WEB}/genome/talos/COH1/analysis_20260101/COH1_report_2026-01-01.html', '2026-01-01T00:00:00'),
            _analysis(f'{WEB}/genome/talos/COH1/analysis_20260601/COH1_report_2026-06-01.html', '2026-06-01T00:00:00'),
            _analysis(f'{WEB}/reanalysis/long_read/COH9/2026-07-01.html', '2026-07-01T00:00:00'),
        ],
        'beta': [],
    }
    monkeypatch.setattr(psr, 'fetch_datasets', lambda: ['alpha', 'beta'])
    monkeypatch.setattr(psr, 'fetch_reports', lambda dataset: analyses[dataset])
    monkeypatch.setattr(psr, 'INDEX_PATH', str(tmp_path / '{}_index.html'))
    copies = []
    monkeypatch.setattr(psr, 'copy_report', lambda source, destination: copies.append((source, destination)))

    psr.main(index_name='talos')

    # only the latest short-read report, and the long-read report, are indexed
    index = (tmp_path / 'talos_index.html').read_text()
    assert index.count(f'href="{URL}/') == 2
    assert f'href="{URL}/genome/talos/COH1/analysis_20260601/COH1_report_2026-06-01.html"' in index
    assert f'href="{URL}/reanalysis/long_read/COH9/2026-07-01.html"' in index
    assert 'Long-Read (COH9)' in index
    # the long-read report has no static page
    assert copies == [
        (
            f'{WEB}/genome/talos/COH1/analysis_20260601/COH1_report_2026-06-01.html',
            f'{WEB}/talos/talos_static/CreateTalosHtml/summary_output.html',
        ),
    ]

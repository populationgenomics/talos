"""
tests for the report-building helpers in talos.create_talos_html
"""

from typing import Any

import pytest

from talos import config
from talos.create_talos_html import gnomad_sv_browser_id, remove_ignored_categories
from talos.models import (
    Coordinates,
    ParticipantMeta,
    ParticipantResults,
    ReportPanel,
    ReportVariant,
    ResultData,
    SmallVariant,
)
from talos.utils import generate_summary_stats, get_categories_translated

OLD_DATE = '2020-01-01'


@pytest.mark.parametrize(
    ('svid', 'expected'),
    [
        ('gnomAD-SV_v3_DEL_chr1_143f6519', 'DEL_chr1_143f6519'),
        ('gnomAD-SV_v4_DUP_chrX_eb9a525a', 'DUP_chrX_eb9a525a'),
        # already in browser form
        ('DEL_chr1_143f6519', 'DEL_chr1_143f6519'),
    ],
)
def test_gnomad_sv_browser_id(svid: str, expected: str):
    """SVAFotate's gnomAD SV IDs are stripped to the ID the gnomAD browser resolves (dataset=gnomad_sv_r4)"""
    assert gnomad_sv_browser_id(svid) == expected


@pytest.fixture
def ignore_config(monkeypatch):
    """exomiser is ignored, AlphaMissense needs a phenotype match, SpliceAI is support."""
    monkeypatch.setattr(
        config,
        '_config',
        {
            'ValidateMOI': {
                'ignore_categories': ['exomiser'],
                'phenotype_match': ['alphamissense'],
                'support_categories': ['spliceai'],
            }
        },
    )
    get_categories_translated.cache_clear()
    yield
    get_categories_translated.cache_clear()


def report_variant(pos: int, *categories: str, partners: tuple[int, ...] = (), **kwargs: Any) -> ReportVariant:
    """a variant at this position, with these (translated) categories, and comp-het partners at these positions"""
    return ReportVariant(
        sample='male',
        var_data=SmallVariant(
            info={'gene_id': 'ENSG1', 'var_link': f'1-{pos}-A-C'},
            coordinates=Coordinates(chrom='1', pos=pos, ref='A', alt='C'),
            transcript_consequences=[],
        ),
        categories=dict.fromkeys(categories, OLD_DATE),
        support_vars={f'1-{partner}-A-C' for partner in partners},
        **kwargs,
    )


def strip_ignored(*variants: ReportVariant) -> tuple[ResultData, dict[int, set[str]]]:
    """run the ignored category filter over one participant, returning the results, and categories by position"""
    meta = ParticipantMeta(ext_id='male', family_id='family_1')
    results = ResultData(results={'male': ParticipantResults(metadata=meta, variants=list(variants))})
    generate_summary_stats(results)
    remove_ignored_categories(results)
    return results, {var.var_data.coordinates.pos: set(var.categories) for var in results.results['male'].variants}


@pytest.mark.usefixtures('ignore_config')
@pytest.mark.parametrize(
    ('categories', 'kwargs', 'expected'),
    [
        # nothing left
        (('Exomiser',), {}, {}),
        # something left
        (('Exomiser', 'ClinVar P/LP'), {}, {1: {'ClinVar P/LP'}}),
        # only a phenotype_match category left, without & with a match
        (('Exomiser', 'AlphaMissense'), {}, {}),
        (('Exomiser', 'AlphaMissense'), {'panels': ReportPanel(matched={1: 'panel'})}, {1: {'AlphaMissense'}}),
        # only a support category left, then the same with nothing stripped (e.g. Mitochondrial)
        (('Exomiser', 'SpliceAI'), {}, {}),
        (('SpliceAI',), {}, {1: {'SpliceAI'}}),
        # nothing ignored
        (('ClinVar P/LP',), {}, {1: {'ClinVar P/LP'}}),
    ],
)
def test_remove_ignored_categories(categories: tuple[str, ...], kwargs: dict, expected: dict[int, set[str]]):
    assert strip_ignored(report_variant(1, *categories, **kwargs))[1] == expected


@pytest.mark.usefixtures('ignore_config')
def test_remove_ignored_categories_comp_het():
    """a comp-het call goes if its only partner is removed, unrelated calls stay"""
    _, kept = strip_ignored(
        report_variant(1, 'Exomiser', partners=(2,)),
        report_variant(2, 'High Impact', partners=(1,)),
        report_variant(3, 'High Impact'),
    )
    assert kept == {3: {'High Impact'}}


@pytest.mark.usefixtures('ignore_config')
def test_remove_ignored_categories_comp_het_support():
    """a comp-het call left with only support categories is kept if its partner has a full category"""
    _, kept = strip_ignored(
        report_variant(1, 'Exomiser', 'SpliceAI', partners=(2,)),
        report_variant(2, 'High Impact', partners=(1,)),
    )
    assert kept == {1: {'SpliceAI'}, 2: {'High Impact'}}


@pytest.mark.usefixtures('ignore_config')
def test_remove_ignored_categories_summary_stats():
    """the report's summary table and list of samples without variants reflect what's left"""
    results, _ = strip_ignored(report_variant(1, 'Exomiser'), report_variant(2, 'High Impact', 'Exomiser'))
    assert set(results.metadata.variant_breakdown) == {'any', 'High Impact'}
    assert results.metadata.variant_breakdown['any']['total'] == 1

    results, _ = strip_ignored(report_variant(1, 'Exomiser'))
    assert results.metadata.variant_breakdown == {}
    assert results.metadata.samples_with_no_variants == ['male']

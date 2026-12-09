from pathlib import Path
from typing import Any

import pytest

from talos import config
from talos.hpo_flagging import (
    HpoOntology,
    annotate_phenotype_matches,
    find_genes_in_these_results,
    remove_phenotype_required_variants,
)
from talos.models import (
    Coordinates,
    HpoTerm,
    ParticipantMeta,
    ParticipantResults,
    ReportPanel,
    ReportVariant,
    ResultData,
    SmallVariant,
)
from talos.static_values import get_granular_date
from talos.utils import get_categories_translated

# All
# ├── Phenotypic abnormality
# │   ├── Abnormality of the nervous system > Abnormal nervous system physiology > Seizure (alt_id HP:0001275)
# │   │                                                                           ├── Focal-onset seizure
# │   │                                                                           └── Bilateral tonic-clonic seizure
# │   └── Abnormality of the eye > Visual impairment
# └── Mode of inheritance > Autosomal dominant inheritance
# plus obsolete HP:0009999, replaced by Seizure
OBO = str(Path(__file__).parent / 'input' / 'hpo_phenotype_match.obo')

SEIZURE = 'HP:0001250'
FOCAL = 'HP:0007359'
TONIC_CLONIC = 'HP:0002069'
VISUAL = 'HP:0000505'
AD_INHERITANCE = 'HP:0000006'

TEST_COORDS = Coordinates(chrom='1', pos=1, ref='A', alt='C')
SMALL_1 = SmallVariant(
    info={'gene_id': 'ENSG1'},
    coordinates=TEST_COORDS,
    transcript_consequences=[],
)
SV_1 = SmallVariant(
    info={'gene_id': 'ENSG2', 'lof': 'ENSG3,ENSG4'},
    coordinates=TEST_COORDS,
    transcript_consequences=[],
)


@pytest.fixture(name='ontology', scope='module')
def fixture_ontology() -> HpoOntology:
    return HpoOntology(OBO)


def test_find_genes_in_these_results():
    pm = ParticipantMeta(ext_id='male', family_id='family_1')
    test_results = ResultData(
        results={
            'male': ParticipantResults(metadata=pm, variants=[ReportVariant(sample='male', var_data=SMALL_1)]),
            'female': ParticipantResults(metadata=pm, variants=[ReportVariant(sample='male', var_data=SV_1)]),
        },
    )
    identified = find_genes_in_these_results(test_results)
    assert identified == {'ENSG1', 'ENSG2', 'ENSG3', 'ENSG4'}


def test_ontology_counts_phenotypic_abnormality_subtree(ontology):
    assert ontology.descendant_count[SEIZURE] == 3
    assert ontology.descendant_count['HP:0000118'] == 8
    assert AD_INHERITANCE not in ontology.ancestors


def test_ontology_filters_and_redirects(ontology):
    """inheritance and the root are dropped, alt_ids and obsolete IDs with a replacement are redirected"""
    terms = {AD_INHERITANCE, 'HP:0000118', 'HP:0001275', 'HP:0009999', VISUAL, 'HP:1234567'}
    assert ontology.phenotypic_abnormalities(terms) == {SEIZURE, VISUAL}


@pytest.fixture
def hpo_config(monkeypatch):
    """swap in a config holding only an HPOFlagging section - note: no max_ancestor_descendants unless given"""

    def _set(semantic_match: bool, **extra: int) -> None:
        monkeypatch.setattr(config, '_config', {'HPOFlagging': {'semantic_match': semantic_match, **extra}})

    return _set


def one_variant_result(*hpos: str, date_of_phenotype_match: str | None = None) -> tuple[ResultData, ReportVariant]:
    """a single participant with these HPO terms, carrying one variant in ENSG1"""
    variant = ReportVariant(sample='male', var_data=SMALL_1, date_of_phenotype_match=date_of_phenotype_match)
    meta = ParticipantMeta(
        ext_id='male',
        family_id='family_1',
        phenotypes=[HpoTerm(id=hpo, label='participant label') for hpo in hpos],
    )
    result = ResultData(results={'male': ParticipantResults(metadata=meta, variants=[variant])})
    return result, variant


def test_exact_match_labelled_and_dated(hpo_config, ontology):
    hpo_config(semantic_match=False)
    result, variant = one_variant_result(SEIZURE, VISUAL)
    annotate_phenotype_matches(result, {'ENSG1': {SEIZURE, FOCAL}}, ontology)
    assert variant.phenotype_labels == {'HP:0001250: Seizure'}
    assert variant.date_of_phenotype_match == get_granular_date()


def test_exact_match_keeps_earlier_date(hpo_config, ontology):
    hpo_config(semantic_match=False)
    result, variant = one_variant_result(SEIZURE, date_of_phenotype_match='2020-01-01')
    annotate_phenotype_matches(result, {'ENSG1': {SEIZURE}}, ontology)
    assert variant.phenotype_labels == {'HP:0001250: Seizure'}
    assert variant.date_of_phenotype_match == '2020-01-01'


def test_no_match_no_labels_no_date(hpo_config, ontology):
    hpo_config(semantic_match=False)
    result, variant = one_variant_result(VISUAL)
    annotate_phenotype_matches(result, {'ENSG1': {SEIZURE}}, ontology)
    assert variant.phenotype_labels == set()
    assert variant.date_of_phenotype_match is None


def test_exact_match_via_alt_id(hpo_config, ontology):
    hpo_config(semantic_match=False)
    result, variant = one_variant_result('HP:0001275')
    annotate_phenotype_matches(result, {'ENSG1': {SEIZURE}}, ontology)
    assert variant.phenotype_labels == {'HP:0001250: Seizure'}


@pytest.mark.parametrize('semantic_match', [False, True])
def test_inheritance_never_matches(hpo_config, ontology, semantic_match):
    hpo_config(semantic_match=semantic_match)
    result, variant = one_variant_result(AD_INHERITANCE)
    annotate_phenotype_matches(result, {'ENSG1': {AD_INHERITANCE}}, ontology)
    assert variant.phenotype_labels == set()
    assert variant.date_of_phenotype_match is None


def test_semantic_match_labels_gene_term(hpo_config, ontology):
    """siblings under Seizure (3 descendants) match at the default threshold"""
    hpo_config(semantic_match=True)
    result, variant = one_variant_result(TONIC_CLONIC)
    annotate_phenotype_matches(result, {'ENSG1': {FOCAL, VISUAL}}, ontology)
    assert variant.phenotype_labels == {'HP:0007359: Focal-onset seizure'}
    assert variant.date_of_phenotype_match == get_granular_date()


def test_semantic_match_threshold(hpo_config, ontology):
    """Seizure has 3 descendants, so a threshold of 2 rejects the sibling match"""
    hpo_config(semantic_match=True, max_ancestor_descendants=2)
    result, variant = one_variant_result(TONIC_CLONIC)
    annotate_phenotype_matches(result, {'ENSG1': {FOCAL}}, ontology)
    assert variant.phenotype_labels == set()


def test_semantic_match_off(hpo_config, ontology):
    hpo_config(semantic_match=False)
    result, variant = one_variant_result(TONIC_CLONIC)
    annotate_phenotype_matches(result, {'ENSG1': {FOCAL}}, ontology)
    assert variant.phenotype_labels == set()


def test_semantic_match_only_for_unmatched_terms(hpo_config, ontology):
    """an exact match isn't joined by a semantic one for the same participant term"""
    hpo_config(semantic_match=True)
    result, variant = one_variant_result(SEIZURE)
    annotate_phenotype_matches(result, {'ENSG1': {SEIZURE, FOCAL}}, ontology)
    assert variant.phenotype_labels == {'HP:0001250: Seizure'}


@pytest.fixture
def pheno_config(monkeypatch):
    """
    phenotype_match (and optionally support_categories) set to the given category names
    get_categories_translated is cached, so clear either side
    """

    def _set(*categories: str, support: tuple[str, ...] = ()) -> None:
        monkeypatch.setattr(
            config,
            '_config',
            {'ValidateMOI': {'phenotype_match': list(categories), 'support_categories': list(support)}},
        )
        get_categories_translated.cache_clear()

    yield _set
    get_categories_translated.cache_clear()


def pheno_variant(var_id: str, *categories: str, partners: tuple[str, ...] = (), **kwargs: Any) -> ReportVariant:
    """a report variant with this var_link ID, these (translated) categories, and these comp-het partners"""
    return ReportVariant(
        sample='male',
        var_data=SmallVariant(
            info={'gene_id': 'ENSG1', 'var_link': var_id}, coordinates=TEST_COORDS, transcript_consequences=[]
        ),
        categories=dict.fromkeys(categories, get_granular_date()),
        support_vars=set(partners),
        **kwargs,
    )


def kept_after_filter(*variants: ReportVariant) -> set[str]:
    """run the phenotype-required filter over one participant, returning var_link IDs of the variants kept"""
    meta = ParticipantMeta(ext_id='male', family_id='family_1')
    result = ResultData(results={'male': ParticipantResults(metadata=meta, variants=list(variants))})
    remove_phenotype_required_variants(result)
    return {variant.var_data.info['var_link'] for variant in result.results['male'].variants}


@pytest.mark.parametrize('config_name', ['alphamissense', '6', 'AlphaMissense'])
def test_pheno_required_config_aliases(pheno_config, config_name):
    """short IDs, raw names and descriptive names in config all match the translated category on the variant"""
    pheno_config(config_name)
    assert kept_after_filter(pheno_variant('A', 'AlphaMissense')) == set()


@pytest.mark.parametrize(
    'kwargs',
    [
        {'phenotype_labels': {'HP:0001250: Seizure'}},
        {'panels': ReportPanel(matched={1: 'panel'})},
        {'panels': ReportPanel(forced={1: 'panel'})},
    ],
)
def test_pheno_required_kept_when_matched(pheno_config, kwargs):
    pheno_config('alphamissense')
    assert kept_after_filter(pheno_variant('A', 'AlphaMissense', **kwargs)) == {'A'}


def kept_variants(*variants: ReportVariant) -> dict[str, ReportVariant]:
    """as kept_after_filter, but returning the kept variants by var_link ID (one entry per ID)"""
    meta = ParticipantMeta(ext_id='male', family_id='family_1')
    result = ResultData(results={'male': ParticipantResults(metadata=meta, variants=list(variants))})
    remove_phenotype_required_variants(result)
    return {variant.var_data.info['var_link']: variant for variant in result.results['male'].variants}


def test_pheno_required_other_category_kept(pheno_config):
    """a variant with another category is kept, minus its phenotype_match categories"""
    pheno_config('alphamissense')
    kept = kept_variants(pheno_variant('A', 'AlphaMissense', 'ClinVar P/LP'), pheno_variant('B', 'SpliceAI'))
    assert set(kept) == {'A', 'B'}
    assert set(kept['A'].categories) == {'ClinVar P/LP'}


def test_pheno_required_matched_keeps_categories(pheno_config):
    """a phenotype matched variant keeps its phenotype_match categories"""
    pheno_config('alphamissense')
    kept = kept_variants(pheno_variant('A', 'AlphaMissense', 'ClinVar P/LP', panels=ReportPanel(matched={1: 'p'})))
    assert set(kept['A'].categories) == {'AlphaMissense', 'ClinVar P/LP'}


def test_pheno_required_solo_left_with_support_only(pheno_config):
    """a solo call left with only support categories once stripped is removed"""
    pheno_config('alphamissense', support=('spliceai',))
    assert kept_after_filter(pheno_variant('A', 'AlphaMissense', 'SpliceAI')) == set()


def test_pheno_required_solo_support_only_untouched(pheno_config):
    """a solo support-only call with nothing stripped (e.g. Mitochondrial) keeps ValidateMOI's verdict"""
    pheno_config('alphamissense', support=('spliceai',))
    assert kept_after_filter(pheno_variant('A', 'SpliceAI')) == {'A'}


def test_pheno_required_comp_het_both_pheno_only(pheno_config):
    """two pheno-only variants don't justify each other"""
    pheno_config('alphamissense')
    assert (
        kept_after_filter(
            pheno_variant('A', 'AlphaMissense', partners=('B',)),
            pheno_variant('B', 'AlphaMissense', partners=('A',)),
        )
        == set()
    )


def test_pheno_required_comp_het_partner_doesnt_justify(pheno_config):
    """
    an unmatched pheno-only variant is removed whatever its partner, and the partner's comp-het call goes with it
    """
    pheno_config('alphamissense')
    assert (
        kept_after_filter(
            pheno_variant('A', 'AlphaMissense', partners=('B',)),
            pheno_variant('B', 'ClinVar P/LP', partners=('A',)),
        )
        == set()
    )


def test_pheno_required_comp_het_other_calls_kept(pheno_config):
    """removing a comp-het call doesn't remove the partner's calls under other MOIs"""
    pheno_config('alphamissense')
    assert kept_after_filter(
        pheno_variant('A', 'AlphaMissense', partners=('B',)),
        pheno_variant('B', 'High Impact', partners=('A',)),
        pheno_variant('B', 'High Impact'),
    ) == {'B'}


def test_pheno_required_comp_het_partner_pruned(pheno_config):
    """a comp-het call keeps the partners which survive, and loses the rest"""
    pheno_config('alphamissense')
    kept = kept_variants(
        pheno_variant('A', 'AlphaMissense', partners=('C',)),
        pheno_variant('C', 'ClinVar P/LP', partners=('A', 'D')),
        pheno_variant('D', 'High Impact', partners=('C',)),
    )
    assert set(kept) == {'C', 'D'}
    assert kept['C'].support_vars == {'D'}


def test_pheno_required_comp_het_support_left_with_full_partner(pheno_config):
    """a variant left with only support categories is kept alongside a partner with a non-support category"""
    pheno_config('alphamissense', support=('spliceai',))
    kept = kept_variants(
        pheno_variant('A', 'AlphaMissense', 'SpliceAI', partners=('B',)),
        pheno_variant('B', 'ClinVar P/LP', partners=('A',)),
    )
    assert set(kept) == {'A', 'B'}
    assert set(kept['A'].categories) == {'SpliceAI'}


def test_pheno_required_comp_het_support_pair(pheno_config):
    """a pair left with only support categories between them once stripped is removed"""
    pheno_config('alphamissense', support=('spliceai',))
    assert (
        kept_after_filter(
            pheno_variant('A', 'AlphaMissense', 'SpliceAI', partners=('B',)),
            pheno_variant('B', 'SpliceAI', partners=('A',)),
        )
        == set()
    )


def test_pheno_required_comp_het_partner_absent(pheno_config):
    """a partner absent from the report (e.g. support-only) doesn't justify the pair"""
    pheno_config('alphamissense')
    assert kept_after_filter(pheno_variant('A', 'AlphaMissense', partners=('B',))) == set()


def test_pheno_required_comp_het_partner_absent_full_call_kept(pheno_config):
    """a call with a non-support category keeps a partner which was never in the report"""
    pheno_config('alphamissense')
    assert kept_variants(pheno_variant('A', 'ClinVar P/LP', partners=('B',)))['A'].support_vars == {'B'}

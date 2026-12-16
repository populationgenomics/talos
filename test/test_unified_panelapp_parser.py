from unittest.mock import MagicMock, patch

import networkx as nx
import pendulum
import pytest
from obonet import read_obo

from talos.models import (
    CURRENT_VERSION,
    DownloadedPanelApp,
    DownloadedPanelAppGene,
    DownloadedPanelAppPanel,
    DownloadedPanelAppRegion,
    GeneDetail,
    HpoTerm,
    PanelApp,
    PanelShort,
    ParticipantHPOPanels,
    StrDetail,
)
from talos.static_values import get_granular_date
from talos.unified_panelapp_parser import (
    CUSTOM_PANEL_CONFIDENCE,
    CUSTOM_PANEL_ID,
    DEFAULT_PANEL,
    ORDERED_MOIS,
    extract_participant_data_from_pedigree,
    fetch_genes_for_panels,
    get_simple_moi,
    match_hpos_to_panels,
    match_participants_to_panels,
    remove_blacklisted_genes,
    remove_pheno_match_only,
    update_moi_from_config,
)

OTHER_PANEL = 999


def test_remove_pheno_match_only(monkeypatch):
    """
    pheno-match-only entries lose the default panel: removed entirely if it was their only panel, otherwise
    the default panel is dropped from their set. Entries not on the default panel are left alone - this used to
    raise KeyError, removing a panel the entry didn't have
    """
    # every config lookup returns its default - pheno_match_strs is True, so every STR is pheno-match-only
    monkeypatch.setattr('talos.unified_panelapp_parser.config_retrieve', lambda _key, default=None: default)
    panelapp = PanelApp(
        genes={
            'ENSG_ONLY_DEFAULT': GeneDetail(symbol='A', panels={DEFAULT_PANEL}),
            'ENSG_BOTH': GeneDetail(symbol='B', panels={DEFAULT_PANEL, OTHER_PANEL}),
            'ENSG_NOT_DEFAULT': GeneDetail(symbol='C', panels={OTHER_PANEL}),
        },
        strs={
            'STR_ONLY_DEFAULT': StrDetail(symbol='D', panels={DEFAULT_PANEL}),
            'STR_BOTH': StrDetail(symbol='E', panels={DEFAULT_PANEL, OTHER_PANEL}),
            'STR_NOT_DEFAULT': StrDetail(symbol='F', panels={OTHER_PANEL}),
        },
    )

    remove_pheno_match_only(panelapp, pheno_match=['all'])

    assert {ensg: gene.panels for ensg, gene in panelapp.genes.items()} == {
        'ENSG_BOTH': {OTHER_PANEL},
        'ENSG_NOT_DEFAULT': {OTHER_PANEL},
    }
    assert {name: str_.panels for name, str_ in panelapp.strs.items()} == {
        'STR_BOTH': {OTHER_PANEL},
        'STR_NOT_DEFAULT': {OTHER_PANEL},
    }


def test_match_hpos_to_panels(fake_obo_path):
    """
    test the hpo-to-panel matching
    this has now been adjusted to account for the full leaf-to-root traversal, instead of stopping at 3 layers
    """
    hpo_panel_map = {
        1: [HpoTerm(id='HP:2', label='')],
        2: [HpoTerm(id='HP:2', label='')],
        5: [HpoTerm(id='HP:5', label='')],
    }

    hpo_graph = read_obo(fake_obo_path)
    # full depth from the terminal node should capture all panels
    result = match_hpos_to_panels(hpo_panel_map, hpo_graph=hpo_graph, all_hpos={'HP:4', 'HP:7a'})

    assert result == {
        'HP:4': {1, 2},
        'HP:7a': {1, 2, 5},
    }


def test_match_hpos_to_panels_diamond():
    """
    every ancestor is reached, including those only reachable through a second parent, and the root.
    edges run child -> parent, as obonet builds them:

        HP:root
           |
        HP:top
         /    \\
    HP:left  HP:right
         \\    /
        HP:leaf
    """
    hpo_graph = nx.MultiDiGraph()
    hpo_graph.add_edges_from(
        [
            ('HP:leaf', 'HP:left'),
            ('HP:leaf', 'HP:right'),
            ('HP:left', 'HP:top'),
            ('HP:right', 'HP:top'),
            ('HP:top', 'HP:root'),
        ],
    )
    hpo_panel_map = {
        1: [HpoTerm(id='HP:leaf', label='')],
        2: [HpoTerm(id='HP:left', label='')],
        3: [HpoTerm(id='HP:right', label='')],
        4: [HpoTerm(id='HP:top', label='')],
        5: [HpoTerm(id='HP:root', label='')],
    }

    result = match_hpos_to_panels(hpo_panel_map, all_hpos={'HP:leaf', 'HP:right', 'HP:root'}, hpo_graph=hpo_graph)

    assert result == {
        'HP:leaf': {1, 2, 3, 4, 5},
        'HP:right': {3, 4, 5},
        'HP:root': {5},
    }


def test_match_hpos_to_panels_unknown_term():
    """a term absent from the graph is skipped, not raised"""
    hpo_graph = nx.MultiDiGraph([('HP:1', 'HP:2')])
    hpo_panel_map = {1: [HpoTerm(id='HP:2', label='')]}
    assert match_hpos_to_panels(hpo_panel_map, all_hpos={'HP:missing', 'HP:1'}, hpo_graph=hpo_graph) == {'HP:1': {1}}


def test_match_participants_to_panels():
    """

    Returns:

    """

    cached_panelapp = DownloadedPanelApp(
        versions=[
            PanelShort(id=1, version='2'),
            PanelShort(id=3, version='4'),
            PanelShort(id=5, version='6'),
            # 99 is a forced panel in the test config
            PanelShort(id=99, version='99'),
        ],
    )

    papp = PanelApp(
        participants={
            'sam1': ParticipantHPOPanels(
                hpo_terms=[
                    HpoTerm(id='HP:1', label='1'),
                    HpoTerm(id='HP:2', label='2'),
                ],
            ),
            'sam2': ParticipantHPOPanels(
                hpo_terms=[
                    HpoTerm(id='HP:1', label='1'),
                ],
            ),
        },
    )

    hpo_panels = {'HP:1': {1, 3}, 'HP:2': {1, 5}}

    match_participants_to_panels(
        panelapp_data=papp,
        hpo_panels=hpo_panels,
        cached_panelapp=cached_panelapp,
    )

    assert dict(papp) == {
        'creation_date': get_granular_date(),
        'metadata': {
            1: PanelShort(id=1, name='', version='2'),
            3: PanelShort(id=3, name='', version='4'),
            5: PanelShort(id=5, name='', version='6'),
            99: PanelShort(id=99, name='', version='99'),
        },
        'genes': {},
        'participants': {
            'sam1': ParticipantHPOPanels(
                family_id='',
                hpo_terms=[HpoTerm(id='HP:1', label='1'), HpoTerm(id='HP:2', label='2')],
                panels={99, 1, 3, 5},
                matched_genes=set(),
                matched_phenotypes=set(),
            ),
            'sam2': ParticipantHPOPanels(
                family_id='',
                hpo_terms=[HpoTerm(id='HP:1', label='1')],
                panels={99, 1, 3},
                matched_genes=set(),
                matched_phenotypes=set(),
            ),
        },
        'version': CURRENT_VERSION,
        'strs': {},
        'regions': {},
    }


@pytest.mark.parametrize(
    'strings,expected,chrom',
    [
        (set(), 'Biallelic', '1'),
        (set(), 'Hemi_Bi_In_Female', 'X'),
        ({'blag'}, 'Biallelic', '1'),
        ({'blag'}, 'Hemi_Bi_In_Female', 'X'),
        ({'biallelic ANY'}, 'Biallelic', '1'),
        ({'both something', 'something'}, 'Mono_And_Biallelic', '1'),
        ({'monoallelic', 'something'}, 'Monoallelic', '1'),
        ({'monoallelic', 'something'}, 'Hemi_Mono_In_Female', 'X'),
        ({'monoallelic', 'biallelic'}, 'Mono_And_Biallelic', '1'),
        ({'monoallelic', 'biallelic'}, 'Hemi_Mono_In_Female', 'X'),
        ({'x-linked'}, 'Hemi_Mono_In_Female', 'X'),
        ({'x-linked biallelic'}, 'Hemi_Bi_In_Female', 'X'),
    ],
)
def test_get_simple_moi(strings: set[str], expected: str, chrom: str):
    """
    Tests the string parsing down to simple representation
    """
    assert get_simple_moi(strings, chrom) == expected


def test_extract_participant_data_from_pedigree():
    pedigree = MagicMock()
    pedigree.participants = {
        'S1': MagicMock(sample_id='S1', family_id='F1', hpo_terms={'HP:1', 'HP:2'}),
        'S2': MagicMock(sample_id='S2', family_id='F1', hpo_terms={'HP:2'}),
    }
    hpo_lookup = {'HP:1': 'foo', 'HP:2': 'bar'}
    shell, all_hpos = extract_participant_data_from_pedigree(pedigree, hpo_lookup)
    assert isinstance(shell, PanelApp)
    assert all_hpos == {'HP:1', 'HP:2'}
    assert shell.participants['S1'].hpo_terms[0].label in {'foo', 'bar'}


def test_match_hpos_to_panels_no_graph():
    hpo_panel_map = {1: [HpoTerm(id='HP:1', label='foo')]}
    all_hpos = {'HP:1'}
    result = match_hpos_to_panels(hpo_panel_map, all_hpos, None)
    assert result == {}


def test_update_moi_from_config_add_new_gene():
    panelapp_data = PanelApp()
    add_genes = [{'ensg': 'ENSG1', 'symbol': 'GENE1', 'moi': ORDERED_MOIS[0], 'chrom': '1'}]
    update_moi_from_config(panelapp_data, add_genes)
    assert 'ENSG1' in panelapp_data.genes
    assert panelapp_data.genes['ENSG1'].moi == ORDERED_MOIS[0]
    assert CUSTOM_PANEL_ID in panelapp_data.genes['ENSG1'].panels
    assert panelapp_data.genes['ENSG1'].panel_confidences[CUSTOM_PANEL_ID] == CUSTOM_PANEL_CONFIDENCE


def test_update_moi_from_config_update_existing_gene():
    panelapp_data = PanelApp()
    panelapp_data.genes['ENSG2'] = GeneDetail(symbol='GENE2', moi=ORDERED_MOIS[1], panels={1}, chrom='2')
    add_genes = [{'ensg': 'ENSG2', 'moi': ORDERED_MOIS[2]}]
    update_moi_from_config(panelapp_data, add_genes)
    assert panelapp_data.genes['ENSG2'].moi == ORDERED_MOIS[2]
    assert CUSTOM_PANEL_ID in panelapp_data.genes['ENSG2'].panels
    assert panelapp_data.genes['ENSG2'].panel_confidences[CUSTOM_PANEL_ID] == CUSTOM_PANEL_CONFIDENCE


def test_remove_blacklisted_genes():
    panelapp_data = PanelApp()
    panelapp_data.genes = {'ENSG1': GeneDetail(symbol='GENE1', moi='Monoallelic', panels={1}, chrom='1')}
    remove_blacklisted_genes(panelapp_data, {'ENSG1'})
    assert 'ENSG1' not in panelapp_data.genes


def _make_downloaded_gene(ensg: str, panel_id: int, confidence: int, moi: str = 'biallelic') -> DownloadedPanelAppGene:
    return DownloadedPanelAppGene(
        symbol=ensg,
        chrom='1',
        ensg=ensg,
        panels={panel_id: DownloadedPanelAppPanel(moi=moi, date='2020-01-01', confidence=confidence)},
    )


def test_fetch_genes_for_panels_excludes_low_confidence():
    """genes whose panel association is below the default threshold must not appear in the output"""
    panel_id = 137
    cached = DownloadedPanelApp(
        genes={
            'GREEN': _make_downloaded_gene('GREEN', panel_id, confidence=3),
            'AMBER': _make_downloaded_gene('AMBER', panel_id, confidence=2),
        },
    )
    papp = PanelApp(participants={'S1': ParticipantHPOPanels(panels={panel_id})})

    fetch_genes_for_panels(panelapp_data=papp, cached_panelapp=cached)

    assert 'GREEN' in papp.genes
    assert 'AMBER' not in papp.genes


def test_fetch_genes_for_panels_includes_amber_when_threshold_lowered():
    """lowering MIN_GENE_CONFIDENCE to 2 must include amber associations"""

    panel_id = 137
    cached = DownloadedPanelApp(
        genes={
            'GREEN': _make_downloaded_gene('GREEN', panel_id, confidence=3),
            'AMBER': _make_downloaded_gene('AMBER', panel_id, confidence=2),
            'RED': _make_downloaded_gene('RED', panel_id, confidence=1),
        },
    )
    papp = PanelApp(participants={'S1': ParticipantHPOPanels(panels={panel_id})})

    with patch('talos.unified_panelapp_parser.MIN_GENE_CONFIDENCE', 2):
        fetch_genes_for_panels(panelapp_data=papp, cached_panelapp=cached)

    assert 'GREEN' in papp.genes
    assert 'AMBER' in papp.genes
    assert 'RED' not in papp.genes


def test_only_currently_green_panels_are_recently_green():
    """A historical green date must not promote a downgraded association."""
    gene = _make_downloaded_gene('ENSG1', 137, confidence=3)
    for rating in range(4):
        gene.panels[100 + rating] = DownloadedPanelAppPanel(moi='biallelic', date='2025-02-01', confidence=rating)
    cached = DownloadedPanelApp(genes={'ENSG1': gene})
    panels = set(gene.panels)
    result = PanelApp(participants={'S1': ParticipantHPOPanels(panels=panels)})

    with (
        patch('talos.unified_panelapp_parser.MIN_GENE_CONFIDENCE', 0),
        patch('talos.unified_panelapp_parser.NEW_THRESHOLD', pendulum.datetime(2025, 1, 1)),
    ):
        fetch_genes_for_panels(result, cached)

    assert result.genes['ENSG1'].panels == panels
    assert result.genes['ENSG1'].new == {103}


def test_fetch_genes_for_panels_includes_regions():
    """regions on an analysed panel are carried through, with a consensus MOI"""
    cached = DownloadedPanelApp(
        regions={
            'REGION': DownloadedPanelAppRegion(
                name='REGION',
                chrom='17',
                start=1000,
                end=2000,
                variant_type='cnv_loss',
                required_overlap=80,
                panels={
                    137: DownloadedPanelAppPanel(moi='monoallelic', confidence=3),
                    999: DownloadedPanelAppPanel(moi='biallelic', confidence=3),
                },
            ),
        },
    )
    papp = PanelApp(participants={'S1': ParticipantHPOPanels(panels={137})})

    fetch_genes_for_panels(panelapp_data=papp, cached_panelapp=cached)

    region = papp.regions['REGION']
    assert region.moi == 'Monoallelic'
    assert region.panels == {137}
    assert (region.start, region.end, region.variant_type, region.required_overlap) == (1000, 2000, 'cnv_loss', 80)

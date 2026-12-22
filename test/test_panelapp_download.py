import asyncio

import pytest

from talos.download_panelapp import (
    PANEL_TEMPLATE_URL,
    PANELS_ENDPOINT,
    get_latest_ensembl_data,
    get_panels_and_hpo_terms,
    get_single_panel,
    main,
    parse_panel,
    parse_panel_activity,
)
from talos.liftover.lift_2_2_0_to_2_3_0 import dl_panelapp as dl_pa_220_to_230
from talos.liftover.lift_2_3_0_to_2_4_0 import dl_panelapp as dl_pa_230_to_240
from talos.liftover.lift_2_3_0_to_2_4_0 import panelapp as pa_230_to_240
from talos.models import (
    CURRENT_VERSION,
    DownloadedPanelApp,
    DownloadedPanelAppPanel,
    HpoTerm,
    lift_up_model_version,
)


class _FakeResponse:
    """stands in for an aiohttp response: usable as an async context manager, with an awaitable .json()"""

    def __init__(self, payload: dict):
        self.payload = payload

    async def json(self) -> dict:
        return self.payload

    async def __aenter__(self) -> '_FakeResponse':  # noqa: PYI034
        return self

    async def __aexit__(self, *_args) -> None:  # noqa: ANN002
        return None


class FakeSession:
    """stands in for aiohttp.ClientSession, serving one canned payload and recording requested URLs"""

    def __init__(self, payload: dict):
        self.payload = payload
        self.urls: list[str] = []

    def get(self, url: str) -> _FakeResponse:
        self.urls.append(url)
        return _FakeResponse(self.payload)


def run_get_single_panel(payload: dict, panel_id: int = 137) -> tuple[dict, FakeSession]:
    """drive the async get_single_panel synchronously against a canned payload"""
    session = FakeSession(payload)
    result = asyncio.run(get_single_panel(session, panel_id))  # type: ignore[arg-type]
    return result, session


def test_str_panel(str_payload):

    result, session = run_get_single_panel(str_payload, panel_id=137)
    assert session.urls == [PANEL_TEMPLATE_URL.format(id=137)]
    assert list(result) == [137]

    panel = result[137]
    assert panel['name'] == 'STR_Mendeliome'
    assert panel['version'] == 1

    assert panel['strs'] == [
        {
            'ensg': 'ENSG00000117528',
            'symbol': 'ABCD3',
            'name': 'ABCD3_OPDM_GCC',
            'chrom': '1',
            'location': '1:94418242-94518666',
            'moi': 'monoallelic, autosomal or pseudoautosomal, not imprinted',
            'confidence_level': 3,
            'normal_repeats': 50,
            'pathogenic_repeats': 118,
            'repeat_unit': 'GCC',
        },
    ]


def test_region_panel():
    """CNV regions are parsed, non-CNV or coordinate-less regions are skipped"""
    region = {
        'entity_name': 'ISCA-1-Loss',
        'verbose_name': 'a deletion syndrome',
        'chromosome': '17',
        'grch38_coordinates': [1000, 2000],
        'type_of_variants': 'cnv_loss',
        'required_overlap_percentage': 80,
        'mode_of_inheritance': 'MONOALLELIC',
        'confidence_level': '3',
    }
    payload = {
        'name': 'Regions',
        'version': 1,
        'regions': [
            region,
            region | {'entity_name': 'small', 'type_of_variants': 'small'},
            region | {'entity_name': 'no_coords', 'grch38_coordinates': None},
        ],
    }
    result, _session = run_get_single_panel(payload)
    assert result[137]['regions'] == [
        {
            'name': 'ISCA-1-Loss',
            'verbose_name': 'a deletion syndrome',
            'chrom': '17',
            'start': 1000,
            'end': 2000,
            'variant_type': 'cnv_loss',
            'required_overlap': 80,
            'moi': 'monoallelic',
            'confidence_level': 3,
            'tags': [],
        },
    ]


def test_panel_hpo_query(httpx_mock, panels_and_hpos):
    """check that the default parsing delivers correct data"""

    httpx_mock.add_response(url=PANELS_ENDPOINT, json=panels_and_hpos)

    parsed_response = get_panels_and_hpo_terms()

    assert parsed_response == {
        3149: [HpoTerm(id='HP:0011516', label='')],
        4059: [
            HpoTerm(id='HP:0001638', label=''),
            HpoTerm(id='HP:0001637', label=''),
            HpoTerm(id='HP:0011675', label=''),
        ],
        3302: [],
    }


def test_activity_parser(panel_activities):
    """
    check that we correctly parse the activities JSON
    """

    activity_dict = parse_panel_activity(panel_activities)

    # this should be absent
    assert 'NOT_GENE' not in activity_dict

    assert 'GENE1' in activity_dict
    assert activity_dict['GENE1'] == '2022-02-01'

    assert 'GENE2' in activity_dict
    assert activity_dict['GENE2'] == '2024-04-25'

    assert 'GENE3' in activity_dict
    assert activity_dict['GENE3'] == '2023-08-15'


def test_parse_panel(latest_mendeliome, panel_activities):
    result = parse_panel(panel_data=latest_mendeliome, panel_activities=panel_activities)
    assert result == {
        'ENSG00ABCD': {
            'symbol': 'ABCD',
            'chrom': '1',
            'location': '1:2-3',
            'moi': 'Biallelic',
            'green_date': '1970-01-01',
            'confidence_level': 3,
        },
        'ENSG00EFGH': {
            'symbol': 'EFGH',
            'chrom': '1',
            'location': '1:3-4',
            'moi': 'Monoallelic',
            'green_date': '1970-01-01',
            'confidence_level': 3,
        },
        'ENSG00IJKL': {
            'symbol': 'IJKL',
            'chrom': '1',
            'location': '1:5-6',
            'moi': 'BOTH',
            'green_date': '1970-01-01',
            'confidence_level': 3,
        },
    }


_GENE_TEMPLATE = {'chrom': '1', 'location': '1:2-3', 'moi': 'Biallelic', 'confidence_level': 3}


def _make_gene(symbol: str, confidence: int) -> dict:
    return {
        **_GENE_TEMPLATE,
        'symbol': symbol,
        'ensg': f'ENSG{symbol}',
        'confidence_level': confidence,
    }


def test_parse_panel_includes_all_when_threshold_one(panel_activities):
    """setting GENE_CONFIDENCE to 1 admits red, amber, and green genes"""
    panel_genes = [
        _make_gene('GREEN', 3),
        _make_gene('AMBER', 2),
        _make_gene('RED', 1),
    ]
    result = parse_panel(panel_data={'genes': panel_genes}, panel_activities=panel_activities)
    assert 'ENSGGREEN' in result
    assert 'ENSGAMBER' in result
    assert 'ENSGRED' in result
    assert result['ENSGRED']['confidence_level'] == 1


@pytest.mark.parametrize(
    ('entries', 'expected'),
    [
        ([(3, 'biallelic'), (1, 'monoallelic')], (3, 'biallelic')),
        ([(1, 'monoallelic'), (3, 'biallelic')], (3, 'biallelic')),
        ([(1, 'unknown'), (3, 'biallelic'), (2, 'monoallelic')], (3, 'biallelic')),
        # ties at the highest confidence take the most lenient MOI, lower confidence MOIs are ignored
        ([(3, 'biallelic'), (3, 'monoallelic')], (3, 'monoallelic')),
        ([(1, 'both'), (3, 'monoallelic'), (3, 'both, a')], (3, 'both, a')),
        ([(3, 'unknown'), (3, 'monoallelic')], (3, 'monoallelic')),
        ([(3, 'unknown'), (3, 'unknown')], (3, 'unknown')),
    ],
)
def test_parse_panel_superpanel_keeps_highest_confidence(entries, expected):
    """a gene repeated within a (super)panel takes confidence and MOI from its highest confidence entry"""
    genes = [_make_gene('REPEAT', confidence) | {'moi': moi} for confidence, moi in entries]
    result = parse_panel(panel_data={'genes': genes}, panel_activities=[])
    assert list(result) == ['ENSGREPEAT']
    assert (result['ENSGREPEAT']['confidence_level'], result['ENSGREPEAT']['moi']) == expected


def test_main_strs_keep_highest_confidence(monkeypatch, tmp_path):
    """an STR gene repeated within a panel takes the most lenient MOI at the highest confidence, not the last listed"""
    template = {
        'ensg': 'ENSG1',
        'symbol': 'GENE1',
        'chrom': 'X',
        'location': 'X:1-2',
        'normal_repeats': 10,
        'pathogenic_repeats': 20,
        'repeat_unit': 'CAG',
    }
    strs = [
        template | {'name': 'RED', 'moi': 'both', 'confidence_level': 1},
        template | {'name': 'GREEN', 'moi': 'x-linked biallelic', 'confidence_level': 3},
        template | {'name': 'GREEN', 'moi': 'monoallelic', 'confidence_level': 3},
        template | {'name': 'AMBER', 'moi': 'both', 'confidence_level': 2},
    ]

    async def fake_panels(_panel_ids: set[int], activities: bool = False) -> dict:
        return {1: [] if activities else {'name': 'P', 'version': '1', 'genes': [], 'strs': strs, 'regions': []}}

    monkeypatch.setattr('talos.download_panelapp.get_panels_and_hpo_terms', lambda: {1: []})
    monkeypatch.setattr('talos.download_panelapp.get_all_known_panels', fake_panels)

    output = tmp_path / 'panelapp.json'
    main(str(output))
    result = DownloadedPanelApp.model_validate_json(output.read_text())
    assert result.strs['ENSG1'].name == 'GREEN'
    assert result.strs['ENSG1'].panels[1].confidence == 3
    assert result.strs['ENSG1'].panels[1].moi == 'monoallelic'


def test_downloaded_panel_app_gene_panel_detail_confidence():
    """DownloadedPanelAppGenePanelDetail must persist the confidence field"""
    detail = DownloadedPanelAppPanel(moi='biallelic', date='2024-01-01', confidence=2)
    assert detail.confidence == 2

    detail_default = DownloadedPanelAppPanel(moi='monoallelic')
    assert detail_default.confidence == 0


def test_liftover_dl_panelapp_220_to_230():
    """liftover function must add confidence=3 to every panel entry and bump version"""
    data = {
        'version': '2.2.0',
        'genes': {
            'ENSG001': {
                'panels': {
                    137: {'moi': 'biallelic', 'date': '2023-01-01'},
                    42: {'moi': 'monoallelic', 'date': '2022-06-15'},
                },
            },
            'ENSG002': {
                'panels': {
                    137: {'moi': 'both', 'date': '2021-03-10'},
                },
            },
        },
    }
    result = dl_pa_220_to_230(data)
    assert result['version'] == '2.3.0'
    for gene_data in result['genes'].values():
        for panel_data in gene_data['panels'].values():
            assert panel_data['confidence'] == 3


def test_liftover_downloaded_panelapp_via_model():
    """lift_up_model_version must walk the chain from 2.2.0 to current and produce a valid model"""
    data = {
        'version': '2.2.0',
        'genes': {
            'ENSG001': {
                'symbol': 'GENE1',
                'chrom': '1',
                'ensg': 'ENSG001',
                'panels': {
                    137: {'moi': 'biallelic', 'date': '2023-01-01'},
                },
            },
        },
        'versions': [],
        'hpos': {},
    }
    lifted = lift_up_model_version(data, model=DownloadedPanelApp)
    assert lifted['version'] == CURRENT_VERSION
    parsed = DownloadedPanelApp.model_validate(lifted)
    assert parsed.genes['ENSG001'].panels[137].confidence == 3
    assert parsed.genes['ENSG001'].location == ''


def test_liftover_dl_panelapp_230_to_240():
    """liftover function must drop mane_symbol, add an empty location, and bump version"""
    data = {
        'version': '2.3.0',
        'genes': {
            'ENSG001': {
                'symbol': 'GENE1',
                'chrom': '1',
                'mane_symbol': 'GENE1',
                'ensg': 'ENSG001',
            },
            'ENSG002': {
                'symbol': 'GENE2',
                'chrom': 'X',
                'mane_symbol': '',
                'ensg': 'ENSG002',
            },
        },
    }
    result = dl_pa_230_to_240(data)
    assert result['version'] == '2.4.0'
    for gene_data in result['genes'].values():
        assert 'mane_symbol' not in gene_data
        assert gene_data['location'] == ''


def test_liftover_panelapp_230_to_240():
    """liftover function must add an empty location to every gene, and bump version"""
    data = {
        'version': '2.3.0',
        'genes': {
            'ENSG001': {'symbol': 'GENE1', 'chrom': '1'},
            'ENSG002': {'symbol': 'GENE2', 'chrom': 'X'},
        },
    }
    result = pa_230_to_240(data)
    assert result['version'] == '2.4.0'
    for gene_data in result['genes'].values():
        assert gene_data['location'] == ''


def test_latest_ensembl_none():
    assert get_latest_ensembl_data(None) is None


def test_latest_ensembl_populated_none():
    data = {
        '1': {
            'location': '1:123-456',
        }
    }
    assert get_latest_ensembl_data(data) is None


def test_latest_ensembl_populated():
    data = {
        '1': {
            'ensembl_id': 'FISH',
            'location': '1:123-456',
        },
        '100': {
            'ensembl_id': 'CHIPS',
            'location': '1:123-456',
        },
    }
    assert get_latest_ensembl_data(data) == ('CHIPS', '1:123-456')

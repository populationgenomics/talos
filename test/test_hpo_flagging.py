from talos.hpo_flagging import find_genes_in_these_results, remove_phenotype_required_variants
from talos.models import Coordinates, ParticipantMeta, ParticipantResults, ReportVariant, ResultData, SmallVariant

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


def test_remove_phenotype_required_variants():
    """
    test config has phenotype_match = ['6'], which must be translated to 'AlphaMissense' to match variant categories
    """
    pm = ParticipantMeta(ext_id='male', family_id='family_1')
    pheno_only = ReportVariant(sample='male', var_data=SMALL_1, categories={'AlphaMissense': '2026-01-01'})
    pheno_matched = ReportVariant(
        sample='male',
        var_data=SMALL_1,
        categories={'AlphaMissense': '2026-01-01'},
        phenotype_labels={'HP:1: thing'},
    )
    mixed = ReportVariant(
        sample='male',
        var_data=SMALL_1,
        categories={'AlphaMissense': '2026-01-01', 'ClinVar P/LP': '2026-01-01'},
    )
    test_results = ResultData(
        results={'male': ParticipantResults(metadata=pm, variants=[pheno_only, pheno_matched, mixed])},
    )
    remove_phenotype_required_variants(test_results)
    assert test_results.results['male'].variants == [pheno_matched, mixed]


def test_remove_phenotype_required_comp_hets():
    """
    comp-hets where every member is phenotype-only (and unmatched) are removed
    comp-hets with a partner carrying a non-phenotype-only category are retained
    """
    pm = ParticipantMeta(ext_id='male', family_id='family_1')
    coords_a = Coordinates(chrom='1', pos=10, ref='A', alt='C')
    coords_b = Coordinates(chrom='1', pos=20, ref='A', alt='C')
    coords_c = Coordinates(chrom='1', pos=30, ref='A', alt='C')
    var_a = SmallVariant(info={'gene_id': 'ENSG1'}, coordinates=coords_a, transcript_consequences=[])
    var_b = SmallVariant(info={'gene_id': 'ENSG1'}, coordinates=coords_b, transcript_consequences=[])
    var_c = SmallVariant(info={'gene_id': 'ENSG1'}, coordinates=coords_c, transcript_consequences=[])

    # a <-> b: both phenotype-only, should both go
    a_with_b = ReportVariant(
        sample='male', var_data=var_a, categories={'AlphaMissense': 'd'}, support_vars={coords_b.string_format}
    )
    b_with_a = ReportVariant(
        sample='male', var_data=var_b, categories={'AlphaMissense': 'd'}, support_vars={coords_a.string_format}
    )
    # a <-> c: c is ClinVar P/LP, so both are retained
    a_with_c = ReportVariant(
        sample='male', var_data=var_a, categories={'AlphaMissense': 'd'}, support_vars={coords_c.string_format}
    )
    c_with_a = ReportVariant(
        sample='male', var_data=var_c, categories={'ClinVar P/LP': 'd'}, support_vars={coords_a.string_format}
    )
    # partner absent from the report - doesn't justify the pair
    a_with_missing = ReportVariant(
        sample='male', var_data=var_a, categories={'AlphaMissense': 'd'}, support_vars={'1-99-A-C'}
    )
    test_results = ResultData(
        results={
            'male': ParticipantResults(
                metadata=pm,
                variants=[a_with_b, b_with_a, a_with_c, c_with_a, a_with_missing],
            ),
        },
    )
    remove_phenotype_required_variants(test_results)
    assert test_results.results['male'].variants == [a_with_c, c_with_a]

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

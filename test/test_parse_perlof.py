import polars as pl

from talos.scripts.parse_perlof import collapse_contig


def test_collapse_keeps_highest_score():
    """rows sharing a variant collapse to one, keeping the highest score across genes; bad rows are dropped"""
    lf = pl.LazyFrame(
        {
            'chrom': ['1', '1', '1', '1', 'chr1', '2'],
            'pos': [200, 100, 100, 300, 100, 100],
            'ref': ['A', 'C', 'C', 'N', 'C', 'C'],
            'alt': ['G', 'T', 'T', 'G', 'T', 'T'],
            'perlof_score': [-0.05, 0.25, 0.8, 0.9, 0.5, 0.99],
        },
    )
    vcf, rows = collapse_contig(lf, 'chr1', ['1', 'chr1'])
    assert rows == 4
    assert vcf['#CHROM'].to_list() == ['chr1', 'chr1']
    assert vcf['POS'].to_list() == [100, 200]
    assert vcf['INFO'].to_list() == ['perlof=0.8', 'perlof=-0.05']

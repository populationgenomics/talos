"""
Takes the PERLoF parquet as input, outputs a VCF ready for echtvar encoding (echtvar/perlof_config.json).

input columns:
chrom pos ref alt gene_id perlof_score

One row per variant per gene. Rows sharing chrom/pos/ref/alt are collapsed into a single record, with one String
INFO field holding every gene and its score, sorted by gene: perlof=GENE1:score1,GENE2:score2

echtvar stores each distinct String value once, in a lookup table held in memory at annotation time, so scores are
rounded (--decimals) to bound the number of distinct gene:score values.

Contigs are processed one at a time, so peak memory follows the largest contig, not the whole table.

Rows are dropped, and counted in the log, if any column is null, if either allele is not purely ACGT (echtvar would
encode other bases as T), or if the contig is not declared in the header.
"""

import gzip
import re
from argparse import ArgumentParser
from importlib import resources

import polars as pl
from loguru import logger

COLUMNS = ['chrom', 'pos', 'ref', 'alt', 'gene_id', 'perlof_score']
HEADER = resources.files('talos') / 'vcf_headers' / 'perlof_header.txt'


def read_header() -> tuple[str, list[str]]:
    """The header text, and the contigs it declares in order."""
    text = HEADER.read_text()
    contigs = re.findall(r'^##contig=<ID=([^,>]+)', text, flags=re.MULTILINE)
    return text, contigs


def contig_sources(lf: pl.LazyFrame, contigs: list[str]) -> dict[str, list[str]]:
    """
    The raw chrom values feeding each declared contig, in header order. 'chr' is added to bare names (1 -> chr1).
    Reads only the chrom column.
    """
    raw = lf.select(pl.col('chrom').cast(pl.String).unique().drop_nulls()).collect().to_series().to_list()
    sources: dict[str, list[str]] = {}
    for value in raw:
        name = value if value.startswith('chr') else f'chr{value}'
        sources.setdefault(name, []).append(value)
    undeclared = sorted(set(sources) - set(contigs))
    if undeclared:
        logger.warning(f'Dropping contigs not declared in the header: {", ".join(undeclared)}')
    return {contig: sources[contig] for contig in contigs if contig in sources}


def collapse_contig(lf: pl.LazyFrame, contig: str, sources: list[str], decimals: int) -> tuple[pl.DataFrame, int]:
    """One contig's variants, one row per variant sorted by position, as VCF columns. Also the rows collapsed."""
    variants = (
        lf.filter(pl.col('chrom').cast(pl.String).is_in(sources))
        .drop('chrom')
        .drop_nulls()
        .filter(
            pl.col('ref').str.contains(r'^[ACGT]+$'),
            pl.col('alt').str.contains(r'^[ACGT]+$'),
        )
        .with_columns(
            entry=pl.concat_str(
                pl.col('gene_id'),
                pl.lit(':'),
                pl.col('perlof_score').round(decimals).cast(pl.String),
            ),
        )
        .group_by(['pos', 'ref', 'alt'])
        .agg(
            pl.col('entry').unique().sort().str.join(',').alias('perlof'),
            pl.len().alias('rows'),
        )
        .sort(['pos', 'ref', 'alt'])
        .collect()
    )
    rows = variants['rows'].sum()
    vcf = variants.select(
        pl.lit(contig).alias('#CHROM'),
        pl.col('pos').alias('POS'),
        pl.lit('.').alias('ID'),
        pl.col('ref').alias('REF'),
        pl.col('alt').alias('ALT'),
        pl.lit('60').alias('QUAL'),
        pl.lit('PASS').alias('FILTER'),
        pl.concat_str(pl.lit('perlof='), pl.col('perlof')).alias('INFO'),
    )
    return vcf, rows


def main(input_parquet: str, output: str, decimals: int):
    """
    Collapses and writes one contig at a time, so peak memory follows the largest contig rather than the whole table.
    Each contig is a separate (pushed-down) read of the parquet.
    """
    header, contigs = read_header()
    lf = pl.scan_parquet(input_parquet).select(COLUMNS)
    total = lf.select(pl.len()).collect().item()

    kept = written = 0
    with gzip.open(output, 'wb') as out:
        out.write(header.encode())
        for contig, sources in contig_sources(lf, contigs).items():
            vcf, rows = collapse_contig(lf, contig, sources, decimals)
            # the header file carries the #CHROM line, the frame's column names are only for readability
            vcf.write_csv(out, separator='\t', include_header=False, quote_style='never')
            logger.info(f'{contig}: {rows} rows collapsed into {vcf.height} variants')
            kept += rows
            written += vcf.height
            del vcf

    logger.info(f'{total} rows read, {total - kept} dropped (null, non-ACGT allele, or undeclared contig)')
    logger.info(f'{kept} rows collapsed into {written} variants')


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('--input', required=True, help='input PERLoF parquet')
    parser.add_argument('--output', required=True, help='output VCF (.vcf.gz)')
    parser.add_argument('--decimals', type=int, default=3, help='decimal places each score is rounded to')
    args = parser.parse_args()
    main(input_parquet=args.input, output=args.output, decimals=args.decimals)

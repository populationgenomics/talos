"""
Takes the PERLoF parquet as input, outputs a VCF ready for echtvar encoding (echtvar/perlof_config.json).

input columns:
chrom pos ref alt gene_id perlof_score

One row per variant per gene. Rows sharing chrom/pos/ref/alt are collapsed into a single record, with one String
INFO field holding every gene and its score, sorted by gene: perlof=GENE1:score1,GENE2:score2

echtvar stores each distinct String value once, in a lookup table held in memory at annotation time, so scores are
rounded (--decimals) to bound the number of distinct gene:score values.

Rows are dropped, and counted in the log, if any column is null, if either allele is not purely ACGT (echtvar would
encode other bases as T), or if the contig is not declared in the header.
"""

import gzip
import re
from argparse import ArgumentParser
from importlib import resources

import polars as pl
from loguru import logger

KEY = ['chrom', 'pos', 'ref', 'alt']
HEADER = resources.files('talos') / 'vcf_headers' / 'perlof_header.txt'


def read_header() -> tuple[str, list[str]]:
    """The header text, and the contigs it declares in order."""
    text = HEADER.read_text()
    contigs = re.findall(r'^##contig=<ID=([^,>]+)', text, flags=re.MULTILINE)
    return text, contigs


def collapse(input_parquet: str, contigs: list[str], decimals: int) -> pl.DataFrame:
    """One row per variant, sorted by header contig order then position, with the INFO string built."""
    raw = pl.scan_parquet(input_parquet).select([*KEY, 'gene_id', 'perlof_score'])
    total = raw.select(pl.len()).collect().item()

    rows = (
        raw.drop_nulls()
        .with_columns(
            chrom=pl.when(pl.col('chrom').cast(pl.String).str.starts_with('chr'))
            .then(pl.col('chrom').cast(pl.String))
            .otherwise(pl.concat_str(pl.lit('chr'), pl.col('chrom').cast(pl.String))),
        )
        .filter(
            pl.col('chrom').is_in(contigs),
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
    )

    collapsed = (
        rows.group_by(KEY)
        .agg(pl.col('entry').unique().sort().str.join(',').alias('perlof'))
        .with_columns(rank=pl.col('chrom').replace_strict(contigs, list(range(len(contigs))), return_dtype=pl.UInt8))
        .sort(['rank', 'pos', 'ref', 'alt'])
        .select(
            pl.col('chrom').alias('#CHROM'),
            pl.col('pos').alias('POS'),
            pl.lit('.').alias('ID'),
            pl.col('ref').alias('REF'),
            pl.col('alt').alias('ALT'),
            pl.lit('60').alias('QUAL'),
            pl.lit('PASS').alias('FILTER'),
            pl.concat_str(pl.lit('perlof='), pl.col('perlof')).alias('INFO'),
        )
    )

    kept = rows.select(pl.len()).collect().item()
    result = collapsed.collect()
    logger.info(f'{total} rows read, {total - kept} dropped (null, non-ACGT allele, or undeclared contig)')
    logger.info(f'{kept} rows collapsed into {result.height} variants')
    return result


def main(input_parquet: str, output: str, decimals: int):
    header, contigs = read_header()
    variants = collapse(input_parquet, contigs, decimals)

    with gzip.open(output, 'wb') as out:
        out.write(header.encode())
        # the header file carries the #CHROM line, the frame's column names are only for readability
        variants.write_csv(out, separator='\t', include_header=False, quote_style='never')


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('--input', required=True, help='input PERLoF parquet')
    parser.add_argument('--output', required=True, help='output VCF (.vcf.gz)')
    parser.add_argument('--decimals', type=int, default=3, help='decimal places each score is rounded to')
    args = parser.parse_args()
    main(input_parquet=args.input, output=args.output, decimals=args.decimals)

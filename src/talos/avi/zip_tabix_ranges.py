#!/usr/bin/env python3

"""
Print where each chromosome's rows lie in a zip that stores a bgzipped table and its
tabix index without compression, as DeepMind packs AlphaGenome's score tables.

    python3 zip_tabix_ranges.py avi_scores_snvs_tabix.zip \\
        --header '#CHROM' POS REF ALT raw_score PHRED > ranges.tsv

The run fails unless the table's text before its first row is one line holding exactly
the --header columns, so a table whose columns moved can't be encoded under the old
names. Quote '#CHROM': unquoted, the shell reads it as a comment.

One line per sequence in the index, in the table's order, without a header:

    chrom   offset  length  rows

`offset` and `length` are bytes of the zip. They span whole BGZF blocks, from the
block in which the chromosome's first row starts to the end of the block in which its
last row ends, so the range decompresses on its own. Its first block can also hold
the table's header and the previous chromosome's last rows, and its last block the
next chromosome's first rows: filter on the first column. `rows` is the index's count
of the chromosome's rows.

A per-chromosome job reads only its range (GNU dd):

    dd if=table.zip iflag=skip_bytes,count_bytes skip="$offset" count="$length" \\
            bs=4M status=none \\
        | gzip -dc \\
        | awk -F'\\t' -v c="$chrom" '$1 == c'
"""

import gzip
import struct
import zipfile
import zlib
from argparse import ArgumentParser

# tabix's pseudo-bin per sequence: the virtual offsets of its first row and of the
# end of its last row, then its numbers of rows with and without a position.
SUMMARY_BIN = 37450
LOCAL_HEADER_BYTES = 30
# The table's first row must start within this many compressed bytes.
HEADER_LIMIT = 2**20


def sequences(index: bytes):
    """Yield (name, start, end, rows) per sequence of an inflated tabix index, where
    start and end are virtual offsets: block offset << 16 | offset in the block."""
    if index[:4] != b'TBI\x01':
        raise ValueError('the .tbi member is not a tabix index')
    (names_length,) = struct.unpack_from('<i', index, 32)
    names = index[36 : 36 + names_length].split(b'\x00')[:-1]
    at = 36 + names_length
    for name in names:
        (bins,) = struct.unpack_from('<i', index, at)
        at += 4
        summary = None
        for _ in range(bins):
            number, chunks = struct.unpack_from('<Ii', index, at)
            if number == SUMMARY_BIN:
                summary = struct.unpack_from('<4Q', index, at + 8)
            at += 8 + 16 * chunks
        (windows,) = struct.unpack_from('<i', index, at)
        at += 4 + 8 * windows
        if summary is None:
            raise ValueError(f'the index has no row summary for {name.decode()}')
        yield name.decode(), summary[0], summary[1], summary[2]


def block_size(raw, at: int) -> int:
    """The size in bytes of the BGZF block whose header starts at byte `at`."""
    raw.seek(at)
    header = raw.read(18)
    if header[:4] != b'\x1f\x8b\x08\x04' or header[12:14] != b'BC':
        raise ValueError(f'no BGZF block starts at byte {at} of the zip')
    return struct.unpack_from('<H', header, 16)[0] + 1


def table_header(raw, base: int, first_row: int) -> bytes:
    """The table's text before its first row, which starts at virtual offset
    `first_row` of the member whose bytes start at byte `base` of the zip."""
    first_block, in_block = first_row >> 16, first_row & 0xFFFF
    if first_block > HEADER_LIMIT:
        raise ValueError(f'the first row starts {first_block} bytes into the table')

    def inflate(at: int) -> tuple[bytes, int]:
        size = block_size(raw, base + at)
        raw.seek(base + at)
        return zlib.decompress(raw.read(size), wbits=31), size

    text = b''
    at = 0
    while at < first_block:
        block, size = inflate(at)
        text += block
        at += size
    if at != first_block:
        raise ValueError(f'the index puts the first row at {first_row}, in no block')
    if in_block:
        text += inflate(at)[0][:in_block]
    return text


def main(path: str, columns: list[str]) -> None:
    with open(path, 'rb') as raw, zipfile.ZipFile(raw) as archive:
        tables = [i for i in archive.infolist() if i.filename.endswith('.tsv.gz')]
        if len(tables) != 1:
            raise ValueError(f'{path} does not hold exactly one .tsv.gz')
        table = tables[0]
        index_info = archive.getinfo(f'{table.filename}.tbi')
        for info in (table, index_info):
            if info.compress_type != zipfile.ZIP_STORED:
                raise ValueError(f'{info.filename} is compressed inside the zip')
        index = gzip.decompress(archive.read(index_info))

        # The member's bytes start after its local header, whose extra field can
        # differ in length from the one in the central directory.
        raw.seek(table.header_offset)
        local = raw.read(LOCAL_HEADER_BYTES)
        if local[:4] != b'PK\x03\x04':
            raise ValueError(f'no local header at byte {table.header_offset}')
        name_length, extra_length = struct.unpack_from('<2H', local, 26)
        base = table.header_offset + LOCAL_HEADER_BYTES + name_length + extra_length

        contigs = list(sequences(index))
        if not contigs:
            raise ValueError(f'the index of {table.filename} lists no sequence')
        header = table_header(raw, base, contigs[0][1]).decode()
        expected = '\t'.join(columns) + '\n'
        if header != expected:
            raise ValueError(
                f'{table.filename} starts with {header[:300]!r} before its first '
                f'row, not the --header line {expected[:300]!r}'
            )

        for name, start, end, rows in contigs:
            first_block = start >> 16
            last_block, end_in_block = end >> 16, end & 0xFFFF
            # An end at offset 0 of a block means the rows end before that block.
            stop = last_block
            if end_in_block:
                stop += block_size(raw, base + last_block)
            print(name, base + first_block, stop - first_block, rows, sep='\t')


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__.split('\n\n')[0])
    parser.add_argument('zip', help='the zip of the bgzipped table and its .tbi')
    parser.add_argument(
        '--header',
        nargs='+',
        required=True,
        metavar='COLUMN',
        help="the table's header columns, in order, e.g. '#CHROM' POS REF ALT",
    )
    args = parser.parse_args()
    main(args.zip, args.header)

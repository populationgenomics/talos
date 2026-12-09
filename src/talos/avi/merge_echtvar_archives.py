#!/usr/bin/env python3

"""
Merge per-contig echtvar archives into one, as one `echtvar encode` over all contigs would write it.

    merge_echtvar_archives.py --ranges ranges.tsv --dir archives --out alphagenome_avi.zip
    merge_echtvar_archives.py --contigs contigs.txt --dir archives --out spliceai2.zip

The contigs, and the order of their entries in the merged archive, come from the first column of
`ranges.tsv` (zip_tabix_ranges.py), or from `contigs.txt` (one contig per line), never from the directory
listing. `--dir` must hold exactly one `<chrom>.zip` per contig listed, and no other `*.zip`.

Beside `<name>.zip` this writes `<name>.zip.sha256` (sha256sum format) and `<name>.config.json`, the
configuration echtvar embedded in the archive.

An echtvar archive is a zip. `echtvar encode` (0.2.4) writes a directory entry `echtvar/`, then
`echtvar/config.json`, then for every 1 Mb block of every chromosome one `<alias>.bin` per field, `var32.bin` and
`too-long-for-var32.enc` under `echtvar/<chromosome>/<block>/`. `echtvar anno` opens entries by name. A block
belongs to one chromosome, so an archive encoded from one chromosome holds exactly the entries that a whole-genome
encode writes for that chromosome. `merge` copies the entries of per-chromosome archives into one archive, as bytes
and without inflating them, and writes a new central directory. It refuses inputs whose `config.json` differ.

The zip-handling code (`other_extra` to `verify_archive`) is ported unchanged in behaviour from
alphagenome_echtvar_steps.py (populationgenomics/references, commit d4afd60). Standard library only.
"""

import hashlib
import re
import struct
import sys
import zipfile
import zlib
from argparse import ArgumentParser
from collections.abc import Sequence
from pathlib import Path
from typing import BinaryIO

# The fixed parts of a zip's records, from the ZIP application note (APPNOTE.TXT).
LOCAL_HEADER = struct.Struct('<4s5H3I2H')
CENTRAL_HEADER = struct.Struct('<4s6H3I5H2I')
END_RECORD = struct.Struct('<4s4H2IH')
END_RECORD_64 = struct.Struct('<4sQ2H2I4Q')
END_LOCATOR_64 = struct.Struct('<4sIQI')
# A size or an offset from this value up, and a number of entries from 0xFFFF up, is
# written to the zip64 records.
ZIP64_BYTES = 0xFFFFFFFF
ZIP64_ENTRIES = 0xFFFF
ZIP64_EXTRA = 0x0001
ZIP64_VERSION = 45
COPY_STEP = 16 * 2**20

ARCHIVE_ROOT = 'echtvar/'
ARCHIVE_CONFIG = 'echtvar/config.json'
# echtvar numbers the values of a string field in the order that one encode meets
# them, so the numbers of two encodes do not agree.
ARCHIVE_STRINGS = 'echtvar/strings/'
ARCHIVE_ENTRY = re.compile(r'echtvar/[^/]+/[0-9]+/[^/]+\.(?:bin|enc)')

HASH_STEP = 16 * 2**20
RANGES_COLUMNS = 4  # chrom  offset  length  rows


def other_extra(extra: bytes, where: str) -> bytes:
    """
    An entry's extra fields without the zip64 one, whose values `zipfile` has already
    read into the entry.

    Raises:
        ValueError: if the bytes are not whole extra fields
    """
    kept = b''
    at = 0
    while at < len(extra):
        if at + 4 > len(extra):
            raise ValueError(f'{where}: an extra field is cut short')
        kind, size = struct.unpack_from('<2H', extra, at)
        if at + 4 + size > len(extra):
            raise ValueError(f'{where}: an extra field is cut short')
        if kind != ZIP64_EXTRA:
            kept += extra[at : at + 4 + size]
        at += 4 + size
    return kept


def copy_entry(archive: BinaryIO, info: zipfile.ZipInfo, out: BinaryIO, where: str) -> None:
    """
    Copies one entry of a zip, its local header and its data, as the bytes they are.

    Raises:
        ValueError: if the entry's local header is not the one that the zip's
            directory describes, or the zip ends inside the entry
    """
    archive.seek(info.header_offset)
    header = archive.read(LOCAL_HEADER.size)
    if len(header) != LOCAL_HEADER.size or header[:4] != b'PK\x03\x04':
        raise ValueError(f'{where}: no entry starts at byte {info.header_offset}')
    flags = LOCAL_HEADER.unpack(header)[2]
    name_length, extra_length = LOCAL_HEADER.unpack(header)[-2:]
    # With this flag the sizes follow the data, in a record that the copy would
    # leave behind. echtvar writes them into the header.
    if flags & 0x08:
        raise ValueError(f'{where}: the sizes of the entry follow its data')
    name = archive.read(name_length)
    if name != info.filename.encode():
        raise ValueError(f'{where}: the entry at byte {info.header_offset} is named {name!r}')
    out.write(header)
    out.write(name)
    left = extra_length + info.compress_size
    while left:
        data = archive.read(min(left, COPY_STEP))
        if not data:
            raise ValueError(f'{where}: the zip ends inside the entry')
        out.write(data)
        left -= len(data)


def central_record(info: zipfile.ZipInfo, offset: int, where: str, zip64_from: int = ZIP64_BYTES) -> bytes:
    """
    The record of one entry in a zip's central directory, for the entry's local
    header at `offset`. The record is the entry's own with the new offset.

    Args:
        info: the entry, as the directory of its own zip describes it
        offset: where the entry's local header starts in the new zip
        where: the entry's place, for a message
        zip64_from: the smallest size or offset that goes into the zip64 field

    Raises:
        ValueError: if the entry has an extra field or a comment, which echtvar does
            not write and this function would not carry over
    """
    if other_extra(info.extra, where) or info.comment:
        raise ValueError(f'{where}: the entry has an extra field or a comment')
    name = info.filename.encode()
    # The zip64 field holds, in this order, the values that the record's 32 bits do
    # not hold. The record holds 0xFFFFFFFF in the place of each.
    values = (info.file_size, info.compress_size, offset)
    large = [value for value in values if value >= zip64_from]
    file_size, compress_size, start = (ZIP64_BYTES if value >= zip64_from else value for value in values)
    extra = b''
    version = info.extract_version
    if large:
        extra = struct.pack(f'<2H{len(large)}Q', ZIP64_EXTRA, 8 * len(large), *large)
        version = max(version, ZIP64_VERSION)
    year, month, day, hour, minute, second = info.date_time
    return (
        CENTRAL_HEADER.pack(
            b'PK\x01\x02',
            info.create_system << 8 | info.create_version,
            version,
            info.flag_bits,
            info.compress_type,
            hour << 11 | minute << 5 | second // 2,
            (year - 1980) << 9 | month << 5 | day,
            info.CRC,
            compress_size,
            file_size,
            len(name),
            len(extra),
            0,
            0,
            info.internal_attr,
            info.external_attr,
            start,
        )
        + name
        + extra
    )


def end_records(entries: int, size: int, start: int, zip64_from: int = ZIP64_BYTES) -> bytes:
    """
    The records that end a zip whose central directory has `entries` records in
    `size` bytes from byte `start`: the zip64 records where a value needs them, laid
    out as the zip library of echtvar writes them, and the end record.

    Args:
        entries: the number of entries of the zip
        size: the bytes of the central directory
        start: where the central directory starts
        zip64_from: the smallest size or offset that goes into the zip64 records
    """
    records = b''
    if entries >= ZIP64_ENTRIES or max(size, start) >= zip64_from:
        records += END_RECORD_64.pack(b'PK\x06\x06', 44, 46, 46, 0, 0, entries, entries, size, start)
        records += END_LOCATOR_64.pack(b'PK\x06\x07', 0, start + size, 1)
    counted = min(entries, ZIP64_ENTRIES)
    records += END_RECORD.pack(
        b'PK\x05\x06',
        0,
        0,
        counted,
        counted,
        ZIP64_BYTES if size >= zip64_from else size,
        ZIP64_BYTES if start >= zip64_from else start,
        0,
    )
    return records


def merge(archives: Sequence[Path], out: Path, zip64_from: int = ZIP64_BYTES) -> int:
    """
    Writes one echtvar archive with the entries of several, each of which was
    encoded from other chromosomes with the same configuration.

    The entries keep their order: the directory entry and `config.json` of the first
    archive, then the blocks of each archive in the order given. That is the order
    in which one `echtvar encode` over the same inputs writes them. `echtvar anno`
    opens entries by name, so the order does not matter to it.

    Args:
        archives: the archives, in the order of their chromosomes
        out: the archive to write
        zip64_from: the smallest size or offset that is written in the zip64 form.
            A test gives a small one, to write that form for a small archive.

    Returns:
        the number of entries written

    Raises:
        ValueError: if an archive is not as `echtvar encode` writes one, the
            archives' `config.json` differ, two archives hold an entry of the same
            name, or an archive has a string field
    """
    if not archives:
        raise ValueError('no archive to merge')
    config = None
    written: list[tuple[zipfile.ZipInfo, int]] = []
    names: dict[str, Path] = {}
    with out.open('wb') as merged:
        for path in archives:
            with zipfile.ZipFile(path) as archive, path.open('rb') as raw:
                infos = archive.infolist()
                first = [info.filename for info in infos[:2]]
                if first != [ARCHIVE_ROOT, ARCHIVE_CONFIG]:
                    raise ValueError(
                        f'{path}: its first entries are {first}, and not '
                        f'{ARCHIVE_ROOT} and {ARCHIVE_CONFIG} as echtvar writes them',
                    )
                this_config = archive.read(ARCHIVE_CONFIG)
                if config is None:
                    config = this_config
                elif this_config != config:
                    raise ValueError(
                        f'{path}: its {ARCHIVE_CONFIG} differs from that of {archives[0]}, '
                        f'so the two were not encoded alike',
                    )
                for number, info in enumerate(infos):
                    where = f'{path}, {info.filename}'
                    if number < len(first):
                        # The directory entry and the configuration are written
                        # once, from the first archive.
                        if path != archives[0]:
                            continue
                    elif info.filename.startswith(ARCHIVE_STRINGS):
                        raise ValueError(
                            f'{where}: the archive has a string field, whose numbers differ between two encodes',
                        )
                    elif not ARCHIVE_ENTRY.fullmatch(info.filename):
                        raise ValueError(f'{where}: not an entry that echtvar writes')
                    if info.filename in names:
                        raise ValueError(f'{where}: {names[info.filename]} holds an entry of the same name')
                    names[info.filename] = path
                    offset = merged.tell()
                    copy_entry(raw, info, merged, where)
                    written.append((info, offset))
        start = merged.tell()
        for info, offset in written:
            merged.write(central_record(info, offset, info.filename, zip64_from))
        size = merged.tell() - start
        merged.write(end_records(len(written), size, start, zip64_from))
    return len(written)


def verify_archive(path: Path, entries: int) -> None:
    """
    Inflates every entry of a merged archive and compares the bytes with the size
    and the checksum that echtvar recorded for the entry when it encoded it.

    Raises:
        ValueError: if the archive does not list `entries` entries, or an entry does
            not inflate to the bytes of its checksum
    """
    with zipfile.ZipFile(path) as archive:
        listed = len(archive.infolist())
        if listed != entries:
            raise ValueError(f'{path} lists {listed} entries, and {entries} were written')
        try:
            bad = archive.testzip()
        except zlib.error as error:
            raise ValueError(f'{path}: an entry does not inflate: {error}') from error
    if bad is not None:
        raise ValueError(f'{path}: the entry {bad} does not match its checksum')


# ---- the CLI: ordering from ranges.tsv, and the files published beside the archive ----


def contigs_in_order(ranges: Path) -> list[str]:
    """
    The contigs of a zip_tabix_ranges.py output, in the table's order.

    Raises:
        ValueError: if the file lists no contig, a line is not four columns, or a contig appears twice
    """
    contigs: list[str] = []
    for number, line in enumerate(ranges.read_text().splitlines(), start=1):
        columns = line.split('\t')
        if len(columns) != RANGES_COLUMNS or not columns[0]:
            raise ValueError(f'{ranges}, line {number}: not "chrom  offset  length  rows": {line!r}')
        if columns[0] in contigs:
            raise ValueError(f'{ranges}, line {number}: {columns[0]} is listed twice')
        contigs.append(columns[0])
    if not contigs:
        raise ValueError(f'{ranges} lists no contig')
    return contigs


def contigs_listed(path: Path) -> list[str]:
    """
    The contigs of a file holding one per line, in the file's order.

    Raises:
        ValueError: if the file lists no contig, a line is not one contig, or a contig appears twice
    """
    contigs: list[str] = []
    for number, line in enumerate(path.read_text().splitlines(), start=1):
        if not line or line != line.strip() or '\t' in line:
            raise ValueError(f'{path}, line {number}: not one contig: {line!r}')
        if line in contigs:
            raise ValueError(f'{path}, line {number}: {line} is listed twice')
        contigs.append(line)
    if not contigs:
        raise ValueError(f'{path} lists no contig')
    return contigs


def archives_in_order(contigs: Sequence[str], directory: Path) -> list[Path]:
    """
    `<directory>/<chrom>.zip` for each contig, in the given order.

    Raises:
        ValueError: if an archive is missing, or the directory holds a *.zip of no listed contig
    """
    archives = [directory / f'{contig}.zip' for contig in contigs]
    missing = [str(path) for path in archives if not path.is_file()]
    if missing:
        raise ValueError(f'no archive for {len(missing)} listed contig(s): {", ".join(missing)}')
    expected = {path.name for path in archives}
    extra = sorted(path.name for path in directory.glob('*.zip') if path.name not in expected)
    if extra:
        raise ValueError(f'{directory} holds archive(s) of no listed contig: {", ".join(extra)}')
    return archives


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open('rb') as handle:
        while chunk := handle.read(HASH_STEP):
            digest.update(chunk)
    return digest.hexdigest()


def main(contigs: Sequence[str], directory: Path, out: Path, zip64_from: int = ZIP64_BYTES) -> None:
    """Merges `<directory>/<chrom>.zip` for each of `contigs`, in that order, into `out`."""
    if out.suffix != '.zip':
        raise ValueError(f'--out must end in .zip, not {out}')
    archives = archives_in_order(contigs, directory)
    if out.resolve() in {path.resolve() for path in archives}:
        raise ValueError(f'--out {out} is one of the inputs')

    try:
        entries = merge(archives, out, zip64_from)
        verify_archive(out, entries)
    except BaseException:
        # never leave a partial or unverified archive where a published one is expected
        out.unlink(missing_ok=True)
        raise

    # beside alphagenome_avi.zip: alphagenome_avi.zip.sha256 and alphagenome_avi.config.json
    out.with_name(f'{out.name}.sha256').write_text(f'{sha256(out)}  {out.name}\n')
    with zipfile.ZipFile(out) as archive:
        out.with_suffix('.config.json').write_bytes(archive.read(ARCHIVE_CONFIG))
    print(f'merged {len(archives)} archives, {entries} entries, into {out}', file=sys.stderr)


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__.split('\n\n')[0].strip())
    order = parser.add_mutually_exclusive_group(required=True)
    order.add_argument('--ranges', type=Path, help='zip_tabix_ranges.py output; sets contig order')
    order.add_argument('--contigs', type=Path, help='one contig per line; sets contig order')
    parser.add_argument('--dir', type=Path, required=True, help='directory holding one <chrom>.zip per contig')
    parser.add_argument('--out', type=Path, required=True, help='the merged archive to write, ending in .zip')
    args = parser.parse_args()
    main(contigs_in_order(args.ranges) if args.ranges else contigs_listed(args.contigs), args.dir, args.out)

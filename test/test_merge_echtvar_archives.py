"""
Tests for src/talos/avi/merge_echtvar_archives.py, using small zips that carry echtvar's entry names.
No echtvar binary is needed.
"""

import hashlib
import io
import subprocess
import sys
import zipfile
from pathlib import Path

import pytest

from talos.avi import merge_echtvar_archives as mea

CONFIG = b'[{"field": "raw_score", "alias": "avi_raw", "multiplier": 1000000}]'
FIELDS = ('avi_raw', 'avi_phred')
STAMP = (2026, 11, 30, 12, 0, 0)


def entries_for(contig: str, blocks: tuple[int, ...] = (0, 1)) -> list[tuple[str, bytes]]:
    """The block entries one echtvar encode of `contig` writes, with deterministic, compressible payloads."""
    entries = []
    for block in blocks:
        for name in (*(f'{field}.bin' for field in FIELDS), 'var32.bin', 'too-long-for-var32.enc'):
            payload = f'{contig}:{block}:{name}:'.encode() * (50 + block)
            entries.append((f'echtvar/{contig}/{block}/{name}', payload))
    return entries


def write_zip(target, entries: list[tuple[str, bytes]], config: bytes = CONFIG, head: bool = True) -> None:
    """Write entries in echtvar's layout: echtvar/, echtvar/config.json, then the blocks."""
    with zipfile.ZipFile(target, 'w', zipfile.ZIP_DEFLATED) as archive:
        if head:
            archive.writestr(zipfile.ZipInfo('echtvar/', STAMP), b'')
            archive.writestr(zipfile.ZipInfo('echtvar/config.json', STAMP), config, zipfile.ZIP_DEFLATED)
        for name, payload in entries:
            archive.writestr(zipfile.ZipInfo(name, STAMP), payload, zipfile.ZIP_DEFLATED)


def contig_archive(directory: Path, contig: str, config: bytes = CONFIG) -> Path:
    path = directory / f'{contig}.zip'
    write_zip(path, entries_for(contig), config=config)
    return path


def write_ranges(path: Path, contigs: list[str]) -> Path:
    path.write_text(''.join(f'{contig}\t{1000 * n}\t500\t{10 * n}\n' for n, contig in enumerate(contigs, 1)))
    return path


def names(path: Path) -> list[str]:
    with zipfile.ZipFile(path) as archive:
        return archive.namelist()


# ---- merge ----


def test_merge_equals_single_archive(tmp_path: Path):
    """Merged per-contig archives are byte-identical to one archive written over all contigs, in the same order."""
    contigs = ['chr1', 'chr2', 'chrX']
    archives = [contig_archive(tmp_path, contig) for contig in contigs]
    whole = tmp_path / 'whole.zip.ref'
    write_zip(whole, [entry for contig in contigs for entry in entries_for(contig)])

    out = tmp_path / 'merged.zip.out'
    written = mea.merge(archives, out)
    mea.verify_archive(out, written)

    assert written == 2 + 3 * len(entries_for('chr1'))
    assert out.read_bytes() == whole.read_bytes()


def test_merge_keeps_entry_bytes_and_order(tmp_path: Path):
    archives = [contig_archive(tmp_path, 'chr2'), contig_archive(tmp_path, 'chr1')]
    out = tmp_path / 'merged.out'
    mea.merge(archives, out)

    expected = ['echtvar/', 'echtvar/config.json'] + [name for name, _ in entries_for('chr2') + entries_for('chr1')]
    assert names(out) == expected
    with zipfile.ZipFile(out) as merged:
        assert merged.testzip() is None
        for path in archives:
            with zipfile.ZipFile(path) as source:
                for info in source.infolist():
                    got = merged.getinfo(info.filename)
                    assert (got.CRC, got.compress_size, got.file_size) == (info.CRC, info.compress_size, info.file_size)
                    assert merged.read(info.filename) == source.read(info.filename)


def test_merge_zip64(tmp_path: Path):
    """With a threshold of 1 every size, offset and the directory are written in the zip64 form."""
    archives = [contig_archive(tmp_path, contig) for contig in ('chr1', 'chr2')]
    out = tmp_path / 'merged.out'
    written = mea.merge(archives, out, zip64_from=1)
    mea.verify_archive(out, written)

    data = out.read_bytes()
    assert b'PK\x06\x06' in data
    assert b'PK\x06\x07' in data
    with zipfile.ZipFile(out) as merged:
        assert merged.read('echtvar/chr2/1/avi_raw.bin') == dict(entries_for('chr2'))['echtvar/chr2/1/avi_raw.bin']


def test_merge_zip64_by_entry_count(tmp_path: Path):
    """More than 0xFFFF entries needs the zip64 end records even when every size is small."""
    path = tmp_path / 'chr1.zip'
    # stored one-byte entries keep this quick; only the count matters
    with zipfile.ZipFile(path, 'w', zipfile.ZIP_STORED) as archive:
        archive.writestr(zipfile.ZipInfo('echtvar/', STAMP), b'')
        archive.writestr(zipfile.ZipInfo('echtvar/config.json', STAMP), CONFIG)
        for block in range(mea.ZIP64_ENTRIES):
            archive.writestr(zipfile.ZipInfo(f'echtvar/chr1/{block}/var32.bin', STAMP), b'x')
    out = tmp_path / 'merged.out'
    written = mea.merge([path], out)
    assert written == mea.ZIP64_ENTRIES + 2
    mea.verify_archive(out, written)
    assert b'PK\x06\x06' in out.read_bytes()


def test_merge_refuses_no_archives(tmp_path: Path):
    with pytest.raises(ValueError, match='no archive'):
        mea.merge([], tmp_path / 'out')


def test_merge_refuses_missing_head(tmp_path: Path):
    path = tmp_path / 'chr1.zip'
    write_zip(path, entries_for('chr1'), head=False)
    with pytest.raises(ValueError, match='first entries'):
        mea.merge([path], tmp_path / 'out')


def test_merge_refuses_different_config(tmp_path: Path):
    archives = [contig_archive(tmp_path, 'chr1'), contig_archive(tmp_path, 'chr2', config=CONFIG + b' ')]
    with pytest.raises(ValueError, match='differs'):
        mea.merge(archives, tmp_path / 'out')


def test_merge_refuses_string_field(tmp_path: Path):
    path = tmp_path / 'chr1.zip'
    write_zip(path, [*entries_for('chr1'), ('echtvar/strings/gene.txt', b'x')])
    with pytest.raises(ValueError, match='string field'):
        mea.merge([path], tmp_path / 'out')


def test_merge_refuses_foreign_entry(tmp_path: Path):
    path = tmp_path / 'chr1.zip'
    write_zip(path, [*entries_for('chr1'), ('echtvar/notes.txt', b'x')])
    with pytest.raises(ValueError, match='not an entry that echtvar writes'):
        mea.merge([path], tmp_path / 'out')


def test_merge_refuses_duplicate_entry(tmp_path: Path):
    """Two archives encoding the same contig would silently shadow each other."""
    first = contig_archive(tmp_path, 'chr1')
    second = tmp_path / 'again.zip'
    write_zip(second, entries_for('chr1'))
    with pytest.raises(ValueError, match='same name'):
        mea.merge([first, second], tmp_path / 'out')


def test_merge_refuses_data_descriptor(tmp_path: Path):
    """An archive written to an unseekable stream puts sizes after the data (flag 0x08), which a copy can't carry."""

    class Unseekable(io.RawIOBase):
        def __init__(self):
            self.buffer = io.BytesIO()

        def writable(self) -> bool:
            return True

        def write(self, data: bytes) -> int:  # type: ignore[override]
            return self.buffer.write(data)

        def seekable(self) -> bool:
            return False

        def seek(self, *_: int) -> int:
            raise OSError('unseekable')

    stream = Unseekable()
    write_zip(stream, entries_for('chr1'))
    path = tmp_path / 'chr1.zip'
    path.write_bytes(stream.buffer.getvalue())
    with pytest.raises(ValueError, match='sizes of the entry follow its data'):
        mea.merge([path], tmp_path / 'out')


def test_merge_refuses_comment(tmp_path: Path):
    path = tmp_path / 'chr1.zip'
    with zipfile.ZipFile(path, 'w', zipfile.ZIP_DEFLATED) as archive:
        archive.writestr(zipfile.ZipInfo('echtvar/', STAMP), b'')
        archive.writestr(zipfile.ZipInfo('echtvar/config.json', STAMP), CONFIG)
        info = zipfile.ZipInfo('echtvar/chr1/0/var32.bin', STAMP)
        info.comment = b'not from echtvar'
        archive.writestr(info, b'data')
    with pytest.raises(ValueError, match='extra field or a comment'):
        mea.merge([path], tmp_path / 'out')


def test_verify_catches_corrupt_entry(tmp_path: Path):
    path = contig_archive(tmp_path, 'chr1')
    data = bytearray(path.read_bytes())
    with zipfile.ZipFile(path) as archive:
        info = archive.getinfo('echtvar/chr1/1/var32.bin')
    # flip a byte in the middle of that entry's compressed data
    data[info.header_offset + 30 + len(info.filename) + info.compress_size // 2] ^= 0xFF
    path.write_bytes(bytes(data))

    out = tmp_path / 'out'
    written = mea.merge([path], out)
    with pytest.raises(ValueError, match=r'inflate|checksum'):
        mea.verify_archive(out, written)


def test_verify_catches_wrong_count(tmp_path: Path):
    out = tmp_path / 'out'
    written = mea.merge([contig_archive(tmp_path, 'chr1')], out)
    with pytest.raises(ValueError, match='lists'):
        mea.verify_archive(out, written + 1)


# ---- ordering and the CLI ----


def test_contigs_in_order_rejects_bad_ranges(tmp_path: Path):
    path = tmp_path / 'ranges.tsv'
    path.write_text('')
    with pytest.raises(ValueError, match='no contig'):
        mea.contigs_in_order(path)
    path.write_text('chr1\t0\t10\n')
    with pytest.raises(ValueError, match='line 1'):
        mea.contigs_in_order(path)
    path.write_text('chr1\t0\t10\t1\nchr1\t10\t10\t1\n')
    with pytest.raises(ValueError, match='listed twice'):
        mea.contigs_in_order(path)


def test_main_orders_by_contigs(tmp_path: Path):
    """Order follows the contigs given, not the alphabetical (or completion) order of the files."""
    archives = tmp_path / 'archives'
    archives.mkdir()
    contigs = ['chr2', 'chr10', 'chr1']
    for contig in contigs:
        contig_archive(archives, contig)
    out = tmp_path / 'alphagenome_avi.zip'
    mea.main(contigs, archives, out)

    blocks = [name.split('/')[1] for name in names(out)[2:]]
    assert list(dict.fromkeys(blocks)) == contigs

    digest = hashlib.sha256(out.read_bytes()).hexdigest()
    assert (tmp_path / 'alphagenome_avi.zip.sha256').read_text() == f'{digest}  alphagenome_avi.zip\n'
    assert (tmp_path / 'alphagenome_avi.config.json').read_bytes() == CONFIG


def test_contigs_listed(tmp_path: Path):
    path = tmp_path / 'contigs.txt'
    path.write_text('chr2\nchr10\nchr1\n')
    assert mea.contigs_listed(path) == ['chr2', 'chr10', 'chr1']
    path.write_text('')
    with pytest.raises(ValueError, match='no contig'):
        mea.contigs_listed(path)
    path.write_text('chr1\t0\t10\t1\n')
    with pytest.raises(ValueError, match='line 1'):
        mea.contigs_listed(path)
    path.write_text('chr1\n\nchr2\n')
    with pytest.raises(ValueError, match='line 2'):
        mea.contigs_listed(path)
    path.write_text('chr1\nchr1\n')
    with pytest.raises(ValueError, match='listed twice'):
        mea.contigs_listed(path)


def test_main_missing_archive(tmp_path: Path):
    archives = tmp_path / 'archives'
    archives.mkdir()
    contig_archive(archives, 'chr1')
    out = tmp_path / 'out.zip'
    with pytest.raises(ValueError, match='no archive for 1 listed contig'):
        mea.main(['chr1', 'chr2'], archives, out)
    assert not out.exists()


def test_main_extra_archive(tmp_path: Path):
    archives = tmp_path / 'archives'
    archives.mkdir()
    contig_archive(archives, 'chr1')
    contig_archive(archives, 'chrUn')
    with pytest.raises(ValueError, match=r'no listed contig: chrUn\.zip'):
        mea.main(['chr1'], archives, tmp_path / 'out.zip')


def test_main_removes_failed_output(tmp_path: Path):
    archives = tmp_path / 'archives'
    archives.mkdir()
    contig_archive(archives, 'chr1')
    contig_archive(archives, 'chr2', config=b'{}')
    out = tmp_path / 'out.zip'
    with pytest.raises(ValueError, match='differs'):
        mea.main(['chr1', 'chr2'], archives, out)
    assert not out.exists()


def test_cli(tmp_path: Path):
    archives = tmp_path / 'archives'
    archives.mkdir()
    for contig in ('chr1', 'chr2'):
        contig_archive(archives, contig)
    ranges = write_ranges(tmp_path / 'ranges.tsv', ['chr1', 'chr2'])
    out = tmp_path / 'merged.zip'
    result = subprocess.run(  # noqa: S603
        [sys.executable, mea.__file__, '--ranges', ranges, '--dir', archives, '--out', out],
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stderr
    assert 'merged 2 archives' in result.stderr
    assert (tmp_path / 'merged.zip.sha256').exists()
    assert (tmp_path / 'merged.config.json').exists()


def test_cli_contigs(tmp_path: Path):
    """--contigs, one contig per line, orders the merge instead of --ranges."""
    archives = tmp_path / 'archives'
    archives.mkdir()
    for contig in ('chr1', 'chr2'):
        contig_archive(archives, contig)
    contigs = tmp_path / 'contigs.txt'
    contigs.write_text('chr2\nchr1\n')
    out = tmp_path / 'spliceai2.zip'
    result = subprocess.run(  # noqa: S603
        [sys.executable, mea.__file__, '--contigs', contigs, '--dir', archives, '--out', out],
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stderr
    blocks = [name.split('/')[1] for name in names(out)[2:]]
    assert list(dict.fromkeys(blocks)) == ['chr2', 'chr1']

# AlphaGenome echtvar archives, one contig at a time

A small, local-filesystem way to turn one of DeepMind's AlphaGenome score zips into an
echtvar archive. It is meant to become a Nextflow sub-workflow. It does the same job as
`alphagenome_echtvar.py` / `alphagenome_echtvar_steps.py` (Hail Batch, GCS, the
case-annotation tools image). Here everything is a plain file, and each contig's rows
stream from the zip into `echtvar encode` without being copied to disk.

Status, 2026-11-30:

- **Built:** steps 1–4, the five scripts below.
- **Tested end to end on Linux** with real echtvar (0.2.4 and 0.2.2), GNU `dd` and mawk, on a
  synthetic table (`test/avi_contigs_integration.sh`). The merged archive was byte-identical
  to one `echtvar encode` over the whole table. See [What has been verified](#what-has-been-verified).
- **Not built:** step 5, the check of the merged archive before publishing.
- **Not run on a real DeepMind zip.**
- **Not committed:** all files are untracked in git.

## The pipeline

```
DeepMind zip (stored, uncompressed members):  <table>.tsv.gz  +  <table>.tsv.gz.tbi
        │
        │ 1. zip_tabix_ranges.py --header ...          (once; reads index + a few blocks)
        ▼
ranges.tsv   chrom  offset  length  rows             (one line per contig, table order)
        │
        │ 2. alphagenome_avi_header.sh <ref.fai>       (once)
        ▼
header.vcf
        │
        │ 3. echtvar_encode_contig.sh  ×N in parallel  (one job per ranges.tsv line)
        │       dd range | gzip -dc | awk (contig filter + alphagenome_avi_to_vcf.awk)
        │       | echtvar encode <chrom>.zip config.json /dev/stdin
        ▼
<chrom>.zip  ×N                                      (per-contig echtvar archives)
        │
        │ 4. merge_echtvar_archives.py --ranges ranges.tsv  (once; copies entries, no inflating)
        ▼
alphagenome_avi.zip  (+ alphagenome_avi.zip.sha256, alphagenome_avi.config.json)
                                                     (one archive, as one encode would write)
        │
        │ 5. check (recommended, not yet written)
        ▼
published
```

## The files

All are in `src/talos/avi/`. Unit tests for the merge are in `test/test_merge_echtvar_archives.py`;
the Linux integration test is `test/avi_contigs_integration.sh`.

### `zip_tabix_ranges.py`: where each contig's rows lie

`python3 zip_tabix_ranges.py <table.zip> --header '#CHROM' POS REF ALT raw_score PHRED > ranges.tsv`

- Uses only the standard library and reads only a few kilobytes. It finds the
  `.tsv.gz` member and its `.tbi` and requires both to be stored (`ZIP_STORED`). It
  takes the member's data start from the **local** header, not the central directory,
  because their extra fields can differ in length. It then reads the tabix index.
- For each sequence it takes the index's summary pseudo-bin (37450): the virtual offset
  of the first row, the virtual offset just past the last row, and the row count.
- **Header check.** It decompresses only the blocks before the first row and fails
  unless that text is exactly one line made of the `--header` columns. This catches a
  table whose columns were reordered, which would otherwise be encoded under the wrong
  names, because the contig filter in step 3 throws the header line away.
- **Output** has no header line, one line per contig in table order:
  `chrom  offset  length  rows`. `offset`/`length` are bytes **of the zip**, covering
  whole BGZF blocks: from the block holding the first row to the end of the block
  holding the last row. To find that last block's end it reads the 18-byte BGZF header
  at `end >> 16`, unless the end offset falls on a block boundary. The range therefore
  decompresses on its own, but its first and last blocks can contain the table header
  and the neighbouring contigs' rows. **Every consumer must filter on column 1.**
- **Fix needed:** lines 33–67 of the module docstring are an accidentally pasted chat
  transcript (they start with `⏺`). Notify the user, but do not Delete them.

### `alphagenome_avi_header.sh`: the VCF header

`alphagenome_avi_header.sh <reference.fasta.fai> > header.vcf`

Writes the same header as https://github.com/populationgenomics/case-annotation-pipeline 's' `case-annotation alphagenome-vcf --table alphagenome_avi`:
`##fileformat=VCFv4.2`, a `##source` line, `##contig` lines with lengths for chr1–22, X,
Y and M in that order (others in the `.fai` are left out; the script fails if none are
found), one `##INFO=<…Type=Float…>` line each for `raw_score` and `PHRED`, and the
`#CHROM` line. Every contig's job uses this same file, and echtvar reads the contigs from
it.

### `alphagenome_avi_to_vcf.awk`: rows to VCF records

The transform for the AVI score table, whose columns are
`#CHROM POS REF ALT raw_score PHRED`. Each row becomes
`chrom pos . REF ALT . . raw_score=<v>;PHRED=<v>`, with the values passed through as
text, exactly as the pipeline does. It rejects rows exactly as the pipeline's
`_row_pattern` does, and a bad row makes awk exit 1. A row is rejected when:

- it does not have 6 columns;
- POS does not match `[1-9][0-9]*`;
- REF or ALT is not a single `ACGT` base;
- a value does not match `-?d{1,3}(.d+)?(e-d+)?`. With multiplier 1e6, echtvar can only
  store values below 1000 in 32 bits.

Contract for any transform used with `echtvar_encode_contig.sh`:

- input is tab-split, `OFS` is a tab, and the variable `chrom` is set;
- it sees only rows of `chrom`, because the wrapper's filter runs first;
- it prints exactly one record per row;
- it must not rely on `NR`, which still counts the dropped neighbouring lines;
- it must work in Debian's **mawk**: no `{n,m}` intervals, so write the digit runs out.

### `echtvar_encode_contig.sh`: one contig, streamed into echtvar

```
echtvar_encode_contig.sh <table.zip> <chrom> <offset> <length> <rows> \
    <header.vcf> <rows_to_vcf.awk> <config.json> <out.zip>
```

- Arguments 2–5 are one line of `ranges.tsv`.
- It checks that the numeric arguments are whole numbers, that the files are readable,
  and that `header.vcf` ends with `#CHROM`.
- It writes `contig_filter.awk` (`$1 != chrom { next }`) to the working directory and
  runs it as `awk -f contig_filter.awk -f <transform>`: one awk process, with the filter
  running first.
- The stream is `{ cat header; dd … | gzip -dc | awk …; } | echtvar encode <out>
  <config> /dev/stdin 2> encode.log`. `set -o pipefail` makes a short read, a corrupt
  block or an awk rejection fail the job even when echtvar exits 0.
- At the end it requires `wrote <rows> total variants` in `encode.log`. That is the row
  count from the index, so the transform must be one row → one record.
- `LC_ALL=C`.
- **Container needs:** GNU coreutils `dd` (`iflag=skip_bytes,count_bytes`; BusyBox and
  macOS `dd` lack it), `gzip`, `awk`, `echtvar`. `images/images/echtvar/Dockerfile` in
  the `images` repo is `debian:bookworm-slim` plus the echtvar release binary, so it has
  them. See the echtvar version note below.
- Do not swap `dd` for `tail -c +N | head -c L`: `tail` dies of SIGPIPE (exit 141) and
  `pipefail` fails the job.

### `config.json`

Not in this repo. Use the case-annotation pipeline's file unchanged:
https://github.com/populationgenomics/case-annotation-pipeline/blob/main/src/case_annotation/echtvar/alphagenome_avi.json
`populationgenomics/case-annotation-pipeline`, `src/case_annotation/echtvar/alphagenome_avi.json`
(`raw_score` → `avi_raw`, `PHRED` → `avi_phred`, multiplier 1e6, zigzag,
missing_value 2139095041). It is passed to every contig's job, and step 4 requires it to
be identical in every archive.

## What has been verified

Each check used synthetic tables made with `bgzip`, `tabix -s1 -b2 -e2 -c'#'` and `zip -0`.

- **Ranges:** for 5 contigs, including a 3-row and a 5-row contig sitting inside a shared
  block, reading each range, decompressing and filtering gave exactly that contig's
  rows. Every range contained 300–3,400 lines of other contigs, so the filter is
  required.
- **Header check:**
  - accepts the correct header, and the ranges it prints are unchanged;
  - fails on swapped columns, a missing header line, an extra `##` line, and a missing
    `--header` argument;
  - reads correctly a 200 KB header that spans several blocks, and catches one wrong
    column in it.
- **Parity with the pipeline:** the pipeline's own `to_vcf` (from `alphagenome_archives.py`,
  with `pysam` stubbed) was run against header.sh + the wrapper + the awk on 360,933 rows
  over 6 contigs, with a `.fai` that lists chrM first plus an alt contig. The header and
  all records were byte-identical.
- **Validation parity:** on 12 edge-case rows, the awk and `_row_pattern` accepted and
  rejected the same ones (`999.99999` ok, `1000.0` no, `1e-05` ok, `1.5e+05` no,
  `1.5E-05` no, `N` allele, POS 0, `nan`, 7 columns, `-12.`, `.5`, `AC` REF).
- **Wrapper failure paths:**
  - a transform that drops a row → fails on the count;
  - a truncated range → fails through `pipefail`, even though the echtvar stand-in exited 0;
  - a bad value in the table → fails, and the error names the row;
  - a malformed header → fails;
  - a non-numeric argument → fails.

  These failure paths were run with stand-ins for echtvar and GNU `dd`, not repeated
  with the real tools.
- **End to end on Linux** (`test/avi_contigs_integration.sh`, `debian:trixie-slim` amd64,
  mawk 1.3.4, echtvar 0.2.4 **and** 0.2.2). The synthetic table had 135,992 rows over chr1,
  chr2, chrM and chrX. chrM's 86 rows share BGZF blocks with both neighbours, and the large
  contigs span several 1 Mb echtvar blocks. The `.fai` also lists a chrY with no rows and an
  alt contig. Steps 1–4 ran with the four contig jobs in parallel, and then:
  - echtvar read `/dev/stdin`, and the log line is
    `[echtvar] wrote 79775 total variants and 0 long variants (0.00%)`, so the wrapper's
    row-count check matches it;
  - the awk ran unchanged under mawk;
  - the merged archive was **byte-identical** (`cmp`) to one `echtvar encode` over all rows
    under the same header, with both echtvar versions;
  - `echtvar anno` gave identical output from the merged and the whole archive for every
    row plus two absent variants. Every value was within `1e-6 + |v| × 2**-22` of the table,
    plus htslib's 6-significant-digit printing. Both absent variants were missing.
- **Merge unit tests** (`test/test_merge_echtvar_archives.py`, 20 tests):
  - merged fake archives are byte-identical to one `zipfile` archive over all the entries;
  - entry bytes and order are kept;
  - the zip64 path works, forced by `zip64_from=1` and by more than 65,535 entries;
  - every refusal case fails: no inputs, a missing head, a different config, a string
    field, a foreign entry, a duplicate entry, a data descriptor, an entry comment;
  - `verify_archive` catches a corrupt entry and a wrong count;
  - order follows `ranges.tsv`, and a missing or extra archive fails;
  - on failure the partial output is deleted;
  - the CLI writes the `.sha256` and `.config.json`.
- echtvar re-serialises `config.json` when it embeds it, so `alphagenome_avi.config.json` is
  the same JSON as the input but not the same bytes. Every per-contig archive embeds the
  same bytes, which is what the merge compares.

### Not yet verified

1. **A real DeepMind zip.** None of the code has run on one yet.
2. **echtvar release names.** From v0.2.3 the release asset is
   `echtvar-<version>-x86_64-unknown-linux-musl`, not `echtvar`. The talos `Dockerfile` now
   pins v0.2.4 with that URL. The layout this design relies on held for both 0.2.2 and 0.2.4.

## Step 4: merge into one archive

### Why per-contig archives can be merged by copying entries

An echtvar archive is a zip. `echtvar encode` (0.2.4) writes these entries, in this order:

1. `echtvar/` (a directory entry);
2. `echtvar/config.json`;
3. for every 1 Mb block of every chromosome, `echtvar/<chrom>/<block>/<alias>.bin` for
   each field, plus `var32.bin` and `too-long-for-var32.enc`.

A block belongs to exactly one chromosome, so an archive encoded from one contig holds
exactly the entries that a whole-genome encode would write for that contig.
`echtvar anno` opens entries by name, so their order does not affect lookups. It does
affect whether the merged archive is byte-identical to a single encode.

Merging therefore means:

- write `echtvar/` and `echtvar/config.json` once, from the first archive;
- copy every block entry of every archive, as raw bytes (local header, name, extra,
  compressed data), **without decompressing**;
- write a new central directory with the new offsets.

The original work found the merged archive byte-identical to one `echtvar encode` over
the same inputs, on sample rows of all three tables.

### Where the code comes from

`merge_echtvar_archives.py` ports these pieces of `alphagenome_echtvar_steps.py`
(`populationgenomics/references`, commit `d4afd60`) with the same behaviour, reformatted to
talos's ruff settings:

| Piece | Line | Role |
|---|---|---|
| `LOCAL_HEADER`, `CENTRAL_HEADER`, `END_RECORD`, `END_RECORD_64`, `END_LOCATOR_64`, `ZIP64_*`, `COPY_STEP` | 101–112 | zip record layouts and zip64 thresholds |
| `ARCHIVE_ROOT`, `ARCHIVE_CONFIG`, `ARCHIVE_STRINGS`, `ARCHIVE_ENTRY` | 114–119 | echtvar's entry names |
| `other_extra` | 789 | removes the zip64 extra field, whose values `zipfile` has already parsed |
| `copy_entry` | 811 | copies one entry's local header and data verbatim; refuses data-descriptor entries (flag 0x08) and a name that doesn't match |
| `central_record` | 847 | rebuilds the central-directory record with a new offset, adding a zip64 extra when size or offset ≥ 0xFFFFFFFF |
| `end_records` | 905 | zip64 end record and locator when needed (entries ≥ 0xFFFF or size/offset ≥ 4 GiB), then the classic end record |
| `merge` | 939 | the merge itself, with its checks |
| `verify_archive` | 1019 | reopens the result, checks the entry count, and runs `testzip()`, which inflates every entry and compares its CRC |

`merge()` refuses to merge when:

- an input's first two entries are not `echtvar/` and `echtvar/config.json`;
- `config.json` bytes differ between inputs;
- an input has an entry under `echtvar/strings/`. String fields are numbered in the
  order each encode meets them, so those numbers differ between per-contig encodes.
  None of the AlphaGenome configs has a string field;
- an entry name does not match `ARCHIVE_ENTRY`;
- two inputs hold an entry of the same name.

zip64 is **required** here: the archives are tens to hundreds of GB and have far more
than 65,535 entries. `merge(..., zip64_from=…)` accepts a small threshold so tests can
exercise the zip64 path with tiny archives.

### `merge_echtvar_archives.py`

It uses the standard library only. The talos image has Python, so it runs there. The
bookworm-slim echtvar image in the `images` repo **has no Python**. Its CLI:

```
merge_echtvar_archives.py --ranges ranges.tsv --dir <dir of <chrom>.zip> --out alphagenome_avi.zip
```

1. **Order comes from `ranges.tsv`, not from the command line.** It reads the contigs in
   table order and expects exactly `<dir>/<chrom>.zip` for each. It fails on a missing
   archive, an unexpected extra `*.zip`, a malformed line or a contig listed twice. In Nextflow, `collect()` gives outputs in
   completion order, so taking the order from `ranges.tsv` is what keeps the output
   deterministic and equal to a single encode.
2. It calls `merge(archives, out)` and then `verify_archive(out, entries)`. If either
   fails, it deletes `out`, so no partial or unverified archive is left to publish.
3. It writes `<name>.zip.sha256` (`sha256sum` format: `<hex>  <name>.zip`) and extracts
   `echtvar/config.json` to `<name>.config.json`, as `alphagenome_echtvar.py` names them.
   Both are published next to the archive.
4. Disk: inputs plus output, about 2 × the total archive size. The copy and the hash
   stream in 16 MiB chunks, and no entry is read into memory. `testzip()` inflates each
   entry in a stream.

### Step 5: check the merged archive (recommended)

Mirror the original pipeline's check job (`alphagenome_echtvar.py` `check_job`, plus
`alphagenome_archives.check` in the case-annotation pipeline):

1. Sample rows. Take a few BGZF blocks of each contig: the first, the last and some in
   between, using `ranges.tsv` offsets with the same `dd | gzip -dc | awk` read. Keep
   whole lines of that contig only.
2. Turn them into a VCF with `header.vcf` + the awk. Strip INFO
   (`bcftools annotate -x INFO`, or have a variant of the awk print `.`), then
   `echtvar anno -e alphagenome_avi.zip in.vcf out.bcf`.
3. For every sampled allele, compare `avi_raw`/`avi_phred` with the row's
   `raw_score`/`PHRED`. Allowed difference: `1/multiplier + |v| × 2**-22`, because
   echtvar truncates the product to an integer and works in 32-bit floats. A missing
   value for a sampled row is a failure.
4. Publish only if this passes. `alphagenome_echtvar.py` also writes a `receipt.json`
   (source size and checksum, row counts per contig, tool versions, commit). That is
   optional here but cheap: the ranges file and `echtvar --version` give most of it.

## Nextflow

Implemented as the `AVI_ECHTVAR` sub-workflow (`nextflow/avi_echtvar.nf`), called from
`preparation.nf`:

| Process | Module | Runs |
|---|---|---|
| `LocateAviContigs` | `nextflow/modules/prep/LocateAviContigs` | `python -m talos.avi.zip_tabix_ranges`, once |
| `MakeAviVcfHeader` | `nextflow/modules/prep/MakeAviVcfHeader` | `alphagenome_avi_header.sh`, once. It uses `ref.fa.fai` if present, otherwise contig lengths from one pass over `ref.fa` |
| `EncodeAviContig` | `nextflow/modules/prep/EncodeAviContig` | `echtvar_encode_contig.sh`, once per line of `ranges.tsv`, in parallel |
| `MergeAviContigArchives` | `nextflow/modules/prep/MergeAviContigArchives` | `python -m talos.avi.merge_echtvar_archives`, publishing to `params.avi_snv_echtvar`'s directory |

- **When it runs.** `params.avi_snv_echtvar` is set and absent, and `params.avi_snv` is set and
  present. Otherwise the step is skipped. When `params.avi_snv_echtvar` exists, annotation
  (`AnnotateShard`) adds `-e <archive>` to `echtvar anno`, which writes `avi_raw` and `avi_phred`.
- **Container.** Every process uses the talos image. The scripts are at
  `/talos/src/talos/avi/`, and the config is `/talos/echtvar/alphagenome_avi.json`, a verbatim
  copy of the case-annotation pipeline's. The image is Debian, so it has GNU `dd`, `gzip`,
  mawk and echtvar.
- **Staging the zip.** With the local executor, or HPC on a shared filesystem, the zip is
  symlinked and each task reads only its range. On Google Batch or AWS Batch **without
  Fusion**, Nextflow copies the whole zip into every `EncodeAviContig` task, which defeats the
  design. Use a shared filesystem or Fusion, whose reads are lazy and by range.
- **Resources.**
  - `EncodeAviContig` gets 4 CPUs (`nextflow.config`), because dd, gzip, awk and echtvar run
    concurrently and echtvar encode is mostly single-threaded. Disk is only for the output
    archive, which the original estimated at up to 1.2 × the contig's compressed bytes
    (`length`). Runtime: the original estimated up to ~5 h for the largest contig of the
    slowest table.
  - `MergeAviContigArchives` needs about 2 × the total archive size in disk.
- **Every job uses the same `header.vcf` and config.** The merge requires the embedded config
  to be byte-identical.

## Other tables (not done)

Each needs its own awk and header script, following the AVI pair. Column lists and
rules are in `alphagenome_archives.py` (`TABLES`, `_row_pattern`, `to_vcf`) in the
case-annotation pipeline, and the configs sit next to `alphagenome_avi.json`.

- **`alphagenome_avi_breakdown`** (`avi_feature_importances_snvs_tabix.zip`)
  - Columns: 16 value columns (`MERGED_SPLICING` … `PHASTCONS_470_WAY`), then
    `IS_INSERTION` and `IS_DELETION`.
  - The last two must be zero in every row (pattern `-?0+(\.0+)?(e[-+]?[0-9]+)?`) and are
    **left out** of the VCF.
  - The multiplier is **1e7**, so values must have at most 2 whole digits (< 100).
  - Each config field has a `description` that includes DeepMind's notice. The header's
    INFO `Description` must use it (`to_vcf` does).
  - Non-commercial terms: publish a `TERMS.txt` (see `terms_text` in
    `alphagenome_echtvar_steps.py`).
- **`alphagenome_splicing`** (`combined_splicing_snvs_tabix.zip`)
  - Columns: one value column, `alphagenome_splicing`.
  - Multiplier 1e7, so values must be < 100.
  - Its description and non-commercial terms are handled as for the breakdown table.

`--header` for `zip_tabix_ranges.py` is the table's full header line, split into columns.

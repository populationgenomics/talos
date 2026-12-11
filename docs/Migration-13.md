# Migrating to Talos 13.0.0

Talos 13.0.0 is a complete rearchitecture of the original application. Since the beginning Talos was built around a core
of Hail/Spark, because those were the technologies in place at CPG. As Talos gained traction at various sites, it became
clear that containerised Hail was a poor use of the technology, and the required transitions from VCF to MatrixTable and
back were huge bottlenecks. A secondary impact was that CPG and non-CPG sites were using different versions of the same
application, so multiple interfaces needed to be maintained.

Talos 13 is a ground-up rewrite. This version runs an annotation and labelling pipeline entirely in VCF format, 
scattering work to reduce resource requirements, and enable massive speed boosts. An additional benefit is that without
the Hail/Java stack, the required container is ~80% smaller.

Nearly every part of a <=12.x deployment is affected: container, large files, prepared data, annotated intermediate
products, the Talos config, and the Nextflow config. Most of these changes are minor, and if you haven't made 
substantial private changes to the config files, you will be able to pull the latest default config and workflow files 
provided, and hit the ground running.

Your cohort inputs (VCFs, pedigrees, the input TSV) and your history JSONs carry over unchanged. Depending on the exact 
Talos version you are migrating from you may have needed 'asset' files (e.g. `nextflow/assets/NO_FILE`) to indicate empty
fields in your input TSV. These are no longer required - an empty or missing field is parsed as an absent input. 

To migrate a local deployent, work through the steps below in order. Each step names the files or settings it touches.

---

## 1. Rebuild or pull the container

The 12.x image is not compatible with 13.0.0. The new image drops Hail and Java, moves to Python 3.12, and adds echtvar 
and a rewritten SVAFotate. One image now runs every process. GATK SVAnnotate still runs from the public 
`broadinstitute/gatk` image.

**Option A: pull the published image**

```bash
docker pull mwellandcpg/talos:13.0.0-1
```

Then set `params.container` in `nextflow.config` (or pass `--container`) to that image name.

**Option B: build locally**

The Dockerfile has moved from `docker/Dockerfile` to the repository root, and the 12.x build args
(`PYTHON_BASE_TAG`, `JDK_PACKAGE`) no longer exist:

```bash
docker build -t talos:13.0.0 .
```

The tag must match `params.container` (default `talos:13.0.0`). Delete any `talos:12.*` images you no longer use.

---

## 2. Update `large_files`

Re-run the download script. It skips files that are already present, so only the new files are downloaded:

```bash
cd <large_files>
./gather_files.sh
```

Some of the files it fetches have new names or versions, so you'll also need to delete the old ones by hand.

### gnomAD: re-download (required)

The old gnomAD echtvar zip (Zenodo record 15222100) is **not compatible** with 13.0.0. The new zip (Zenodo record
[22297079](https://zenodo.org/records/22297079)) covers every base in gnomAD 4.1. The old one could be missing
frequencies in places, because its region filtering was too aggressive. The new zip has a different file name, so the
script downloads it alongside the old one.

| Old (delete)                                     | New (`params.gnomad_zip`)                    |
|--------------------------------------------------|----------------------------------------------|
| `gnomad_4.1_region_merged_GRCh38_whole_genome`   | `gnomad_4.1_22297079_GRCh38_whole_genome`    |

### Mitochondrial sources: delete and re-download (required)

MitImpact 3.1.3 and the separate nAPOGEE file are replaced by MitImpact 4, a single zip that holds both APOGEE2 and
nAPOGEE.

| Old (delete)                    | New (`params.mitimpact_tsv`) |
|---------------------------------|------------------------------|
| `MitImpact_db_3.1.3.txt.zip`    | `MitImpact4_V059.zip`        |
| `nAPOGEE_v1.0.0.txt.zip`        | (included in the above)      |

`mitotip_scores.txt` is unchanged.

### Phenio: delete

Phenotype matching no longer uses Semsimian or the Monarch Phenio DB, so `phenio.db` (about 17 GB) and `phenio.db.gz`
can be deleted. `params.phenio_db` has been removed.

### Reference index

The reference FASTA now needs an index beside it (`ref.fa.fai`). `preparation.nf` creates the index if it's missing.

### Extra files

In this release, Talos is built to handle annotations from AlphaGenome and SpliceAI2. As these are attached to specific
licence terms, and for AlphaGenome a HuggingFace account is required, we cannot distribute them. If you are eligible to
use these resources, scroll down to section 7 (Optional) before running the preparation workflow.

---

## 3. Refresh the prepared data in `processed_annotations`

`preparation.nf` skips anything that already exists in `params.processed_annotations`. Delete the outdated products
first, or the run will keep them:

```bash
cd <processed_annotations>
rm -f mitimpact.zip napogee.zip        # required: MitImpact 4 changes the fields
rm -rf clinvarbitration_*.ht           # optional cleanup: ClinVar data is no longer stored as Hail Tables
```

These products are still compatible and are kept: `alphamissense.zip`, `mitotip.zip`, `mane.json`, the Ensembl BED
files and `panelapp_YYYY-MM.json`.

Then run the preparation workflow. It no longer needs an output directory, because every product is published straight
to `params.processed_annotations`:

```bash
nextflow -c nextflow.config run preparation.nf [--processed_annotations <path>] [--large_files <path>]
```

This run produces the current month's ClinVar data in its new form: `clinvarbitration_YYYY-MM.all.vcf.bgz`, `.tsv`,
`.pm5.json` and an echtvar `.zip`. These replace the old `.ht` / `.pm5.ht` files. If `ref.fa.fai` is missing, this
run also writes it.

---

## 4. Re-annotate every cohort

Annotation products from 12.x (MatrixTables under `${cohort}_outputs/`) can't be read by 13.0.0. They also carry
gnomAD frequencies from the old, incompatible zip. Every cohort has to be annotated again. Sorry 😬

Annotation products now publish to `${outdir}/${cohort}_annotated/` (annotated shards plus a `${cohort}_manifest.json`
to track all the fragments).

Analysis results go to `${outdir}/${cohort}_analysis_YYYYMMDD/`. Annotation runs once per callset: later reanalysis
cycles find the manifest and reuse the shards. If you point `--outdir` at a new directory, there's nothing to
delete first. Once 13.0.0 results are in place, you can delete the old `${cohort}_outputs/` directories, **after
copying out any results JSON you still need as history**.

If you plan to add SpliceAI2 or AlphaGenome scores (step 7), set them up **before** this step. Annotation adds them,
and existing annotation products are never re-annotated: you'd have to delete `${cohort}_annotated/` to add them later.

---

## 5. Update the Talos config (TOML)

Several sections are renamed from their Hail-era names. Keys in the old sections are silently ignored, and Talos
falls back to its defaults, so rename every section header:

| 12.x section                   | 13.0.0 section                 |
|--------------------------------|--------------------------------|
| `[RunHailFiltering]`           | `[RunSmallFiltering]`          |
| `[RunHailFiltering.de_novo]`   | `[RunSmallFiltering.de_novo]`  |
| `[RunHailFilteringSv]`         | `[RunSvFiltering]`             |

`[GeneratePanelData]`, `[ValidateMOI]`, `[CreateTalosHTML]` and `[HPOFlagging]` keep their names.

Key-level changes:

| Section                   | Change                                                                                                                                                                                                                                                       |
|---------------------------|--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| `RunSmallFiltering`       | `csq_string`: the `mane` element is now `mane_status`. **If your config sets `csq_string`, update it.**                                                                                                                                                      |
| `RunSmallFiltering`       | New: `avi_low` (10.0) and `avi_high` (20.0), the AlphaGenome AVI PHRED bands. Only used if the AVI scores were added during annotation                                                                                                                       |
| `RunSmallFiltering`       | New: `af_threshold` (0.01) and `min_ac_to_filter` (5), the callset frequency pre-filter, previously hard-coded                                                                                                                                               |
| `RunSmallFiltering`       | `spliceai` now applies to the SpliceAI2 `spliceai2_summary_score`, if present                                                                                                                                                                                |
| `HPOFlagging`             | `min_similarity` is replaced by `max_ancestor_descendants` (default 25, close to the old 14.0). `min_similarity` is ignored, with a warning. `strict` has been removed; use `semantic_match = false` for exact matching only                                     |
| `ValidateMOI`             | `gnomad_max_hemizygotes` has been removed, as the gnomAD zip has no hemizygote count. The key is ignored if still present                                                                                                                                    |
| `ValidateMOI`             | `phenotype_match` and `support_categories` gain `avilow` and `avihigh` in the example config. Add them if you enable AVI. `phenotype_match` categories are now removed from variants with no phenotype match, instead of only removing variants with nothing else |

Compare your config against [`src/talos/example_config.toml`](https://github.com/populationgenomics/talos/blob/main/src/talos/example_config.toml);
[Configuration](Configuration.md) describes every key.

---

## 6. Update the Nextflow config and invocation

### Invocation

- `main.nf` now takes the output root from the **required** `--outdir` parameter. `-output-dir` / `outputDir` is no
  longer read.
- `talos_only.nf` has been removed. Every analysis goes through `main.nf`. A reanalysis cycle is simply a repeat run
  of `main.nf`, which reuses each cohort's existing annotation products.
- Each `main.nf` run writes `talos_input_YYYYMMDD.tsv` to the root of `--outdir`. It is your input TSV with every
  `history` cell pointing at this run's results JSON, ready for use as the input to the next cycle.

```bash
nextflow -c nextflow.config run main.nf --input_tsv <tsv> --outdir <dir>
```

### Input TSV

Existing columns are unchanged. New optional columns:

- `str`: a bgzipped multi-sample STR VCF built from STRipy reports (see [STR data](#str-data) below)
- `sv_annotated`: a pre-annotated SV VCF (e.g. GATK-SV output), which skips SV annotation. A row can't set both `sv`
  and `sv_annotated`

SV annotation is now decided row by row, so the SV reference files (`svafotate_bed`, `mane_gtf`,
`svannotate_noncoding_bed`) must be present for every run, whether or not it includes SVs.

#### STR data

Talos 13.0.0 can analyse short tandem repeats, but it doesn't take STRipy output directly. First, combine the
cohort's per-sample STRipy JSON reports into a single VCF with `talos.scripts.stripy_json_to_vcf`. The script is
included in the Talos container, or in a local install with the `stripy` extra (`pysam`):

```bash
python -m talos.scripts.stripy_json_to_vcf \
    --json sample1.json sample2.json ... \
    --output cohort_str.vcf.bgz \
    --mapping <processed_annotations>/GRCh38_symbol_to_ensg.json
```

- `--json`: one STRipy JSON report per sample. Sample IDs aren't read from the report contents. They come from the
  file name of the BAM/CRAM STRipy was run on (`JobDetails.InputFile`, up to the first `__`), or, if that is empty,
  from the JSON file name up to the first `.`. The resulting IDs must match the pedigree.
- `--output`: the cohort's STR VCF (bgzipped, `.vcf.bgz`). Put its path in the `str` column.
- `--mapping`: the gene symbol → ENSG lookup that `preparation.nf` writes (`params.ensembl_symbol_lookup`). STRipy
  reports only a locus name, and Talos matches STRs to PanelApp STR entities by ENSG ID. Without the mapping, `GENE`
  holds the bare symbol, and those STRs won't match any panel.

Each allele in STRipy's pathogenic range gets `GT` `1`. STRipy's own filter status is copied to
`FORMAT/STR_FILTER`, and loci where STRipy reported no alleles are skipped. Talos doesn't annotate or filter the VCF:
it goes straight to `ValidateMOI`.

Three config keys control which STRs can be reported:

- `GeneratePanelData.pheno_match_strs` (default `true`): STRs are only analysed through phenotype-matched or forced
  panels.
- `ValidateMOI.noisy_strs`: STRipy loci that are never reported.
- `stripy.loci_lists.default_with_exclusions` (optional): limits the conversion script to the listed loci. The script
  reads it from the TOML at `TALOS_CONFIG`; if the key isn't set, every locus is converted.

See [Nextflow Configuration](NextflowConfiguration.md#short-tandem-repeats) for the fields Talos reads.

Small-variant and `sv` VCFs are now subset to the pedigree's participants during annotation. To keep the AC/AF/AN of a
larger callset instead of recalculating them, set `--recalculate_ac_af_an false`.

### `nextflow.config`

If you keep a customised `nextflow.config`, start again from the 13.0.0 file and re-apply your changes. In particular:

- Removed params: `phenio_db`, `napogee_tsv`, `napogee_zip`, `annotated_dir`. Also removed: `outputDir` and
  `workflow.output.mode`
- Changed params: `container`, `gnomad_zip`, `mitimpact_tsv` (see above). `outdir` now defaults to `null`
- New params: `recalculate_ac_af_an`, `avi_snv`, `avi_snv_echtvar`, `spliceai2_snv`, `spliceai2_indel`,
  `spliceai2_echtvar`
- Renamed or replaced processes. Update any `withName:` resource blocks:

| 12.x process                                     | 13.0.0 process                                    |
|--------------------------------------------------|---------------------------------------------------|
| `RunHailFiltering`                               | `RunSmallFiltering` (per shard)                   |
| `RunHailFilteringSv`                             | `RunSvFiltering`                                  |
| `AnnotateWithEchtvar`, `AnnotateCsqWithBcftools` | `AnnotateShard`                                   |
| `SplitVcf`                                       | `MakeScatterRegions` (no physical split)          |
| `AnnotatedVcfIntoMatrixTable`                    | removed                                           |
| `SortCpxIntervals`                               | `PrepareSvForSvAnnotate`                          |
| `EncodeNapogee`                                  | removed (folded into `EncodeMitimpact`)           |

Process names now carry a `TALOS_PIPELINE:` prefix, so `-resume` can't reuse tasks cached by a 12.x run.

---

## 7. Optional: SpliceAI2 and AlphaGenome AVI scores

Talos 13.0.0 can annotate with SpliceAI2 precomputed scores and AlphaGenome AVI SNV scores. **Talos doesn't distribute
either dataset, and `gather_files.sh` doesn't download them.** Both are released under their own licence terms. Check
that your deployment is eligible, accept the licence, and download the data yourself. Talos only converts the raw
files into echtvar archives and annotates with them.

Set both up **before** annotating your cohorts (step 4). Cohorts that are already annotated aren't updated: delete
`${cohort}_annotated/` and annotate them again to add the scores.

### SpliceAI2

Source: [illumina-ai/SpliceAI2-data](https://huggingface.co/datasets/illumina-ai/SpliceAI2-data) on HuggingFace (a
non-commercial licence must be accepted before download). SpliceAI2 is **off by default**.

1. Place the per-contig score tables as `chrN.tsv.gz` files in two directories, one for SNVs and one for indels (there
   is no chrY indel table). The defaults are `large_files/spliceai2/snv` and `large_files/spliceai2/indel`. Override
   them with `params.spliceai2_snv` / `params.spliceai2_indel`.
2. Set `params.spliceai2_echtvar`, e.g. `"${params.processed_annotations}/spliceai2.zip"`. This enables SpliceAI2.
3. Run `preparation.nf`. If the archive is absent, the run encodes each contig in parallel and merges them into it.
   The run fails if either score directory is missing.

Annotation then adds `spliceai2_summary_score`, `donor_gain`, `donor_loss`, `acceptor_gain` and `acceptor_loss`.
The `spliceai` category uses `spliceai2_summary_score`, with the `RunSmallFiltering.spliceai` threshold. Once
`spliceai2_echtvar` is set, annotation **fails** if the archive doesn't exist.

### AlphaGenome AVI

AVI is **on whenever its archive exists**, so there's no switch to set:

1. Obtain DeepMind's AlphaGenome AVI SNV score zip under its licence terms. The zip contains a bgzipped table with its
   tabix index, stored uncompressed. Place it at `params.avi_snv` (default `large_files/avi_snv.zip`).
2. Run `preparation.nf`. If `params.avi_snv` exists and `params.avi_snv_echtvar` (default
   `${processed_annotations}/avi_snv_echtvar.zip`) doesn't, the run encodes the scores one contig at a time and merges
   them into that archive. If the source zip is absent, the step is skipped with a message.

Annotation then adds `avi_raw` and `avi_phred`, and `RunSmallFiltering` assigns the `avilow` / `avihigh` categories
using `avi_low` / `avi_high`. In the example config, both categories are phenotype-match-only support categories (see
step 5). To turn AVI off while an archive exists, set `params.avi_snv_echtvar = null`.

---

## 8. Things that carry over unchanged

- **History**: results JSONs from 12.x are lifted forward to the current model version on read, so `history` cells can
  keep pointing at them. The 13.0.0 changes to history matching also fix `first_tagged` dates for variants reported
  under more than one MOI.
- **Pedigrees, `ext_ids`, `seqr_map`**: unchanged.
- **Input types** (`vcf`, `shards`, `ss_vcf_dir`): unchanged. A `shards` directory with no matching files now fails the
  run instead of quietly dropping the cohort.

---

## Checklist

- [ ] New container pulled or built, and `params.container` updated
- [ ] `gather_files.sh` re-run; old gnomAD zip, MitImpact 3.1.3, nAPOGEE and Phenio deleted
- [ ] `mitimpact.zip` and `napogee.zip` deleted from `processed_annotations`
- [ ] (Optional) SpliceAI2 / AVI raw data sourced, and `spliceai2_echtvar` set if wanted
- [ ] `preparation.nf` run for the current month
- [ ] TOML sections renamed (`RunHailFiltering` → `RunSmallFiltering`, `RunHailFilteringSv` → `RunSvFiltering`), `csq_string` updated
- [ ] `nextflow.config` rebased on 13.0.0; `withName:` blocks renamed
- [ ] `main.nf` run with `--outdir`; every cohort re-annotated into `${cohort}_annotated/`

#!/usr/bin/env nextflow

nextflow.enable.dsl=2

/*
Encodes DeepMind's AlphaGenome AVI SNV scores (params.avi_snv) as one echtvar archive, one contig at a time.

The source zip stores a bgzipped, tabix-indexed table uncompressed, so each contig's rows are one byte range of
the zip. LocateAviContigs reads the index for those ranges, EncodeAviContig streams each range into its own
echtvar archive in parallel, and MergeAviContigArchives copies their entries into one archive - byte-identical to
a single, many-hour echtvar encode over the whole table. The scripts, and what has been verified, are described in
src/talos/avi/alphagenome_echtvar_contigs_README.md.
*/

include { EncodeAviContig } from './modules/prep/EncodeAviContig/main'
include { LocateAviContigs } from './modules/prep/LocateAviContigs/main'
include { MakeAviVcfHeader } from './modules/prep/MakeAviVcfHeader/main'
include { MergeAviContigArchives } from './modules/prep/MergeAviContigArchives/main'


workflow AVI_ECHTVAR {
    take:
        // the AVI SNV zip, the reference FASTA and its .fai ([] if absent), as single paths (not queue channels):
        // every contig job reuses them
        table_zip
        ref_fa
        ref_fai
        // where the merged archive is published, and its name without .zip
        publish_dir
        stem

    main:
        LocateAviContigs(table_zip)
        MakeAviVcfHeader(ref_fa, ref_fai)

        ch_contigs = LocateAviContigs.out
            .splitCsv(sep: '\t')
            .map { row -> tuple(row[0], row[1], row[2], row[3]) }

        EncodeAviContig(
            ch_contigs,
            table_zip,
            MakeAviVcfHeader.out,
        )

        MergeAviContigArchives(
            LocateAviContigs.out,
            EncodeAviContig.out.collect(),
            publish_dir,
            stem,
        )

    emit:
        archive = MergeAviContigArchives.out
}

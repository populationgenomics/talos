#!/usr/bin/env nextflow

nextflow.enable.dsl=2

/*
Encodes Illumina's precomputed SpliceAI2 scores as one echtvar archive, one contig at a time.

The scores are two directories of per-contig tables, <snv_dir>/chrN.tsv.gz and <indel_dir>/chrN.tsv.gz (there is no
chrY indel table), each sorted by position with ~85 columns. EncodeSpliceAi2Contig merges a contig's SNV and indel
rows, collapses the per-strand rows of a variant into one record and encodes them, using
echtvar/spliceai2_config.json and src/talos/vcf_headers/spliceai2_header.txt. MergeSpliceAi2ContigArchives then
copies the per-contig archives, in contig order, into one - byte-identical to a single encode over every contig.

Only tables of chr1-22, X and Y (the contigs the header declares) are encoded; any other is skipped with a warning.
*/

include { EncodeSpliceAi2Contig } from './modules/prep/EncodeSpliceAi2Contig/main'
include { MergeSpliceAi2ContigArchives } from './modules/prep/MergeSpliceAi2ContigArchives/main'

// encoding, and merge, order. Must match the contigs of src/talos/vcf_headers/spliceai2_header.txt
def spliceai2Contigs() {
    return (1..22).collect { n -> "chr${n}".toString() } + ['chrX', 'chrY']
}


workflow SPLICEAI2_ECHTVAR {
    take:
        // directories of <chrom>.tsv.gz SNV and indel tables
        snv_dir
        indel_dir
        // where the merged archive is published, and its name without .zip
        publish_dir
        stem

    main:
        def contigs = spliceai2Contigs()

        // [chrom, label, table] for every table of either directory
        ch_tables = channel.fromPath("${snv_dir}/*.tsv.gz", checkIfExists: true)
            .map { table -> tuple(table.name.replace('.tsv.gz', ''), 'snv', table) }
            .mix(
                channel.fromPath("${indel_dir}/*.tsv.gz", checkIfExists: true)
                    .map { table -> tuple(table.name.replace('.tsv.gz', ''), 'indel', table) }
            )
            .filter { chrom, _label, table ->
                if (chrom in contigs) {
                    return true
                }
                log.warn("SpliceAI2: ${table} is not a table of chr1-22, X or Y, skipping")
                return false
            }

        // [chrom, snv table or [], indel table or []], one row per contig with a table in either directory
        ch_contigs = ch_tables
            .groupTuple(by: 0)
            .map { chrom, labels, tables ->
                def snv = labels.indexOf('snv')
                def indel = labels.indexOf('indel')
                tuple(chrom, snv >= 0 ? tables[snv] : [], indel >= 0 ? tables[indel] : [])
            }

        EncodeSpliceAi2Contig(ch_contigs)

        // every contig's archive, and the contigs in encoding order - not the order the jobs finish in
        ch_encoded = EncodeSpliceAi2Contig.out
            .toList()
            .map { rows -> rows.sort { row -> contigs.indexOf(row[0]) } }

        MergeSpliceAi2ContigArchives(
            ch_encoded.map { rows -> rows.collect { row -> row[0] } },
            ch_encoded.map { rows -> rows.collect { row -> row[1] } },
            publish_dir,
            stem,
        )

    emit:
        archive = MergeSpliceAi2ContigArchives.out
}

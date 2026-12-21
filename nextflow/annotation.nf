#!/usr/bin/env nextflow

nextflow.enable.dsl=2

/*
This workflow is the annotation process for the Talos pipeline.

It requires a single VCF, which can be single- or multi-sample. This is then annotated and reformatted for Talos.
The specific annotations are:

- gnomAD v4.1 frequencies and alphamissense annotations, applied using echtvar
- optionally, AlphaGenome AVI SNV scores (avi_raw, avi_phred), also echtvar, if params.avi_snv_echtvar exists
- optionally, PERLoF scores (perlof, the highest score across genes), also echtvar, if params.perlof_echtvar exists
- optionally, SpliceAI2 scores (spliceai2_summary_score, donor_gain, donor_loss, acceptor_gain, acceptor_loss), also
  echtvar, if params.spliceai2_echtvar is set - it must then exist
- Transcript consequences, using bcftools csq

Both run on a sites-only copy of each normalised shard (all samples dropped), and the resulting INFO
fields are lifted back onto the full-width shard with bcftools annotate - see AnnotateShard.

Everything here is cohort-agnostic and cacheable. Output is the annotated VCF shards themselves -
MANE and ClinVar are applied in the per-run workflow, where the labelling happens.

Noted once to prevent repetition - file paths are kept as Path types and resolve()'d to correctly build cloud
or local paths. Interpolating a cloud Path into a string dropped the scheme prefix (e.g. gs://), so an exists()
check silently ran against the local filesystem. To prevent this resolve() is used to maintain correct URIs, and
resolveSibling() is used for an adjacency check on a cloud or local file (e.g. index alongside VCF)
*/

include { AnnotateShard } from './modules/annotation/AnnotateShard/main'
include { IndexVcf } from './modules/annotation/IndexVcf/main'
include { MakeScatterRegions } from './modules/annotation/MakeScatterRegions/main'
include { MergeVcfsWithBcftools } from './modules/annotation/MergeVcfsWithBcftools/main'
include { NormaliseVcf } from './modules/annotation/NormaliseVcf/main'
include { WriteShardManifest } from './modules/annotation/WriteShardManifest/main'


// read a cohort's shard manifest and return the Path of every listed shard.
// The manifest - never a directory glob - decides which shards are consumed, so shards left
// behind by an earlier annotation run (e.g. with a different vcf_split_n) are never double-counted
def shardsFromManifest(cohort, dir, manifest, source) {
    def parsed = new groovy.json.JsonSlurper().parseText(manifest.text)
    def listed = parsed.shards as Set
    def stale = dir.listFiles().findAll { it -> it.name.endsWith('_csq.vcf.bgz') && !listed.contains(it.name) }
    if (stale) {
        println "WARNING: ${cohort}: ignoring ${stale.size()} shard(s) in ${dir} not listed in the manifest: ${stale*.name.join(', ')}"
    }
    if (parsed.vcf_split_n != params.vcf_split_n) {
        println "WARNING: ${cohort}: existing shards were generated with vcf_split_n=${parsed.vcf_split_n} (current setting ${params.vcf_split_n}) - delete ${dir} to re-annotate"
    }
    if (parsed.source != source.toString()) {
        println "WARNING: ${cohort}: existing shards were generated from ${parsed.source}, not the current input (${source}) - delete ${dir} to re-annotate"
    }
    return parsed.shards.collect { name ->
        def shard = dir.resolve(name)
        if (!shard.exists()) {
            error("Manifest for ${cohort} lists ${name}, but it is missing from ${dir}")
        }
        shard
    }
}


workflow ANNOTATION {
	take:
		ch_gff
		// [fasta, fai]
		ch_ref_genome
		// one entry per cohort: [cohort, path, type, pedigree, annotated_dir] - the input is cut down to the
		// pedigree's samples as it is normalised. annotated_dir is where this cohort's annotation products are published
		ch_inputs

    main:
    // populate various input channels - these are downloaded by the large_files/gather_files.sh script, or the prep wf
    if (!file(params.alphamissense_zip).exists()) {
        println "AlphaMissense data must be encoded for echtvar, run the Talos Prep workflow (talos_preparation.nf)"
        exit 1
    }
    ch_alphamissense_zip = channel.fromPath(params.alphamissense_zip, checkIfExists: true).first()

    // Pre-formatted, this must be downloaded from Zenodo using the large_files/gather_files.sh script
    ch_gnomad_zip = channel.fromPath(params.gnomad_zip, checkIfExists: true).first()

    // Optional, built by preparation.nf from params.avi_snv. Absent, [] stages nothing and AnnotateShard skips it.
    // Cohorts already annotated are reused as they are - delete their annotated directory to add the AVI scores
    ch_avi_zip = (params.avi_snv_echtvar && file(params.avi_snv_echtvar).exists())
        ? channel.value(file(params.avi_snv_echtvar))
        : channel.value([])

    // Optional, built by preparation.nf from params.perlof_parquet. Absent, [] stages nothing and AnnotateShard skips it.
    // Cohorts already annotated are reused as they are - delete their annotated directory to add the PERLoF scores
    ch_perlof_zip = (params.perlof_echtvar && file(params.perlof_echtvar).exists())
        ? channel.value(file(params.perlof_echtvar))
        : channel.value([])

    // Optional, built by preparation.nf from params.spliceai2_snv/indel. Unset (null), [] stages nothing and
    // AnnotateShard skips it. Set, it must exist - a missing archive is an error, not a silent skip.
    // Cohorts already annotated are reused as they are - delete their annotated directory to add the SpliceAI2 scores
    if (params.spliceai2_echtvar && !file(params.spliceai2_echtvar).exists()) {
        error("params.spliceai2_echtvar is set to ${params.spliceai2_echtvar}, which does not exist. Build it with preparation.nf, or unset it to annotate without SpliceAI2")
    }
    ch_spliceai2_zip = params.spliceai2_echtvar
        ? channel.value(file(params.spliceai2_echtvar))
        : channel.value([])

    // skip annotation entirely for cohorts whose shard manifest already exists - reuse the
    // published shards instead. Annotation is expensive and its inputs stable; delete the
    // cohort's annotated directory to force re-annotation
    ch_reuse_branched = ch_inputs.branch { row ->
        complete: file(row[4]).resolve("${row[0]}_manifest.json").exists()
        pending:  true
    }

    // [cohort, [shards]] - each manifest is read once, feeding both the shards and the cohort's shard count
    ch_complete = ch_reuse_branched.complete.map { row ->
        def cohort = row[0]
        def dir = file(row[4])
        def manifest = dir.resolve("${cohort}_manifest.json")
        println "Annotated shards for ${cohort} already exist (${manifest}), skipping annotation"
        tuple(cohort, shardsFromManifest(cohort, dir, manifest, row[1]))
    }
    ch_complete_shards = ch_complete.flatMap { cohort, shards -> shards.collect { shard -> tuple(cohort, shard) } }

    ch_inputs_branched = ch_reuse_branched.pending.branch { row ->
        shards: row[2] == 'shards'
        vcf_dir: row[2] == 'ss_vcf_dir'
        single_vcf: row[2] == 'vcf'
    }

    // Process shards - a pre-split joint-called VCF (e.g. a callset divided by Contigs)
    // an empty glob would otherwise drop the cohort silently - no shards, no manifest, no report
    ch_shard_inputs = ch_inputs_branched.shards.map { cohort, path, _type, _pedigree, _annotated_dir ->
        def vcfs = files("${path}/*.${params.input_vcf_extension}")
        if (!vcfs) {
            error("Cohort ${cohort}: no *.${params.input_vcf_extension} files in ${path}")
        }
        tuple(cohort, vcfs)
    }
    ch_from_shards = ch_shard_inputs.flatMap { cohort, vcfs -> vcfs.collect { vcf -> tuple(cohort, vcf) } }

    // Entrypoint for single-sample VCFs which are merged then annotated within the workflow
    ch_vcf_dir_inputs = ch_inputs_branched.vcf_dir.map { cohort, path, _type, _pedigree, _annotated_dir ->
        def vcfs = files("${path}/*.${params.input_vcf_extension}")
        def tbis = vcfs.collect { vcf -> vcf.resolveSibling("${vcf.name}.tbi") }
        tuple(cohort, vcfs, tbis)
    }

    MergeVcfsWithBcftools(
        ch_vcf_dir_inputs,
        ch_ref_genome,
    )
    ch_merged_vcfs = MergeVcfsWithBcftools.out

    // Process single VCF - reuse an index sitting next to the input, build one otherwise
    ch_single_vcfs = ch_inputs_branched.single_vcf.map { cohort, path, _type, _pedigree, _annotated_dir ->
        tuple(cohort, file(path, checkIfExists: true))
    }
    ch_singles_branched = ch_single_vcfs.branch { row ->
        indexed: row[1].resolveSibling("${row[1].name}.tbi").exists()
        unindexed: true
    }

    // An index is essential for the MergedVCF to be split into approximately even fragments
    // This can be avoided by providing a multisample VCF with a corresponding TBI file
    IndexVcf(ch_singles_branched.unindexed)
    ch_singles_indexed = ch_singles_branched.indexed
        .map { cohort, vcf -> tuple(cohort, vcf, vcf.resolveSibling("${vcf.name}.tbi")) }
        .mix(ch_singles_branched.unindexed.join(IndexVcf.out))

    // Combine single VCFs and merged VCFs, as [cohort, vcf, tbi]
    ch_whole_vcfs = ch_singles_indexed.mix(ch_merged_vcfs)

    // Use the index of the input VCF to derive approximately density-weighted intervals to scatter over, then
    // fan the whole VCF out across them - each NormaliseVcf task reads only its region's blocks through the tbi
    if ((params.vcf_split_n ?: 0) > 0) {
        // contig lengths come from the reference index, which preparation.nf writes alongside the FASTA
        MakeScatterRegions(
            ch_whole_vcfs.map { cohort, _vcf, tbi -> tuple(cohort, tbi) },
            ch_ref_genome.map { _ref_fa, ref_fai -> ref_fai },
        )
        ch_regions = MakeScatterRegions.out
            .splitText(elem: 1)
            .map { cohort, region -> tuple(cohort, region.trim()) }
        // combine (not join) - every region row repeats that cohort's vcf+tbi
        ch_vcfs = ch_whole_vcfs.combine(ch_regions, by: 0)
        // one shard per region line, exactly as splitText emits them
        ch_whole_vcf_counts = MakeScatterRegions.out.map { cohort, regions -> tuple(cohort, regions.countLines() as int) }
    } else {
        ch_vcfs = ch_whole_vcfs.map { cohort, vcf, tbi -> tuple(cohort, vcf, tbi, 'all') }
        ch_whole_vcf_counts = ch_whole_vcfs.map { cohort, _vcf, _tbi -> tuple(cohort, 1) }
    }

    // [cohort, n] - how many shards each newly annotated cohort produces. Each scatter row is one NormaliseVcf
    // and one AnnotateShard task, so this is known before any shard is annotated
    ch_new_shard_counts = ch_whole_vcf_counts.mix(ch_shard_inputs.map { cohort, vcfs -> tuple(cohort, vcfs.size()) })

    // mix in pre-sharded inputs - streamed whole ('all'), so no index is needed ([] stages nothing)
    ch_all_vcfs = ch_vcfs.mix(
        ch_from_shards.map { cohort, vcf -> tuple(cohort, vcf, [], 'all') }
    )

    // each scatter region carries its cohort's pedigree, which NormaliseVcf subsets the region to.
    // combine (not join) - every region of a cohort repeats that cohort's pedigree
    ch_pedigrees = ch_reuse_branched.pending.map { row -> tuple(row[0], row[3]) }

	  NormaliseVcf(
        ch_all_vcfs.combine(ch_pedigrees, by: 0),
        ch_ref_genome,
    )

    // where each pending cohort's annotation products are published
    ch_annotated_dirs = ch_reuse_branched.pending.map { row -> tuple(row[0], row[4]) }

    // echtvar + bcftools csq on the sites-only copy, INFO lifted onto the full-width shard.
    // One process, not a chain: the channel is keyed by cohort only, so the full-width shard could
    // not be joined back to its annotated sites downstream without threading a shard key throughout.
    // combine (not join) - every shard of a cohort carries that cohort's annotated dir
    AnnotateShard(
        NormaliseVcf.out.combine(ch_annotated_dirs, by: 0),
        ch_gnomad_zip,
        ch_alphamissense_zip,
        ch_avi_zip,
        ch_perlof_zip,
        ch_spliceai2_zip,
        ch_gff,
        ch_ref_genome,
    )

    // gather each cohort's shard names into a manifest, alongside the input identity and split
    // setting - the manifest existence check above reads this on the next run, and it names
    // exactly the shards to consume, so no directory globbing is ever needed.
    // groupKey carries the cohort's shard count, so its manifest is written as soon as its last shard is annotated.
    // A bare groupTuple waits for every cohort's shards: one cohort failing would leave the finished ones with no
    // manifest, and the next run would annotate them all over again. The key is unwrapped straight after grouping
    ch_shard_names = AnnotateShard.out
        .map { cohort, vcf, _tbi -> tuple(cohort, vcf.name) }
        .combine(ch_new_shard_counts, by: 0)
        .map { cohort, name, n -> tuple(groupKey(cohort, n), name) }
        .groupTuple()
        .map { key, names -> tuple(key.getGroupTarget(), names) }
    WriteShardManifest(
        ch_shard_names.join(ch_reuse_branched.pending.map { cohort, path, type, _pedigree, annotated_dir ->
            tuple(cohort, path, type, annotated_dir)
        })
    )

    emit:
        // one entry per shard, as [cohort, vcf], newly annotated and reused alike - the per-run workflow keeps the scatter open.
        // The index is dropped here: the per-run workflow streams every shard whole, so it never needs one
    	shards = AnnotateShard.out.map { cohort, vcf, _tbi -> tuple(cohort, vcf) }.mix(ch_complete_shards)
    	// one entry per cohort, as [cohort, n] - how many entries `shards` carries for that cohort
    	shard_counts = ch_new_shard_counts.mix(ch_complete.map { cohort, shards -> tuple(cohort, shards.size()) })
}

#!/usr/bin/env nextflow

/*
This workflow takes ownership over all the input data preparation steps across both Talos workflows (annotation + talos)

The data prepared in this workflow is:

- AlphaMissense data, encoded for echtvar
- PanelApp data, freshly downloaded
- ClinVar data, freshly downloaded and re-summarised into a VCF of all decisions, a TSV of the same,
  a JSON codon map for PM5, and the same "all decisions" VCF encoded as an echtvar zip
- Mane data, downloaded and reformatted
- BED file representing ROI for all Ensembl genes
- The reference FASTA index (.fai), saved alongside the FASTA rather than in processed_annotations
- Optional: AlphaGenome AVI SNV scores, encoded for echtvar (only if params.avi_snv is present)
- Optional: PERLoF scores, collapsed per variant and encoded for echtvar (only if params.perlof_parquet is present)
- Optional: SpliceAI2 precomputed SNV and indel scores, encoded for echtvar (only if params.spliceai2_echtvar is set)

Every step is skipped if its product already exists. Each process publishes what it makes straight to
params.processed_annotations with publishDir - see docs/adr/0001.
*/

nextflow.enable.dsl=2

include { AVI_ECHTVAR } from './nextflow/avi_echtvar'
include { SPLICEAI2_ECHTVAR } from './nextflow/spliceai2_echtvar'
include { AnnotateClinvarWithBcftools } from './nextflow/modules/prep/AnnotateClinvarWithBcftools/main'
include { CreateRoiFromGff3 } from './nextflow/modules/prep/CreateRoiFromGff3/main'
include { DownloadClinVarFiles } from './nextflow/modules/prep/DownloadClinVarFiles/main'
include { DownloadPanelApp } from './nextflow/modules/prep/DownloadPanelApp/main'
include { EncodeAlphaMissense } from './nextflow/modules/prep/EncodeAlphaMissense/main'
include { EncodeClinvarEchtvar } from './nextflow/modules/prep/EncodeClinvarEchtvar/main'
include { EncodeMitimpact } from './nextflow/modules/prep/EncodeMitimpact/main'
include { EncodeMitotip } from './nextflow/modules/prep/EncodeMitotip/main'
include { EncodePerlof } from './nextflow/modules/prep/EncodePerlof/main'
include { IndexReference } from './nextflow/modules/prep/IndexReference/main'
include { MakeClinvarbitrationPm5 } from './nextflow/modules/prep/MakeClinvarbitrationPm5/main'
include { ResummariseRawSubmissions } from './nextflow/modules/prep/ResummariseRawSubmissions/main'
include { ParseManeIntoJson } from './nextflow/modules/prep/ParseManeIntoJson/main'


workflow {
    def timestamp = new java.util.Date().format('yyyy-MM')

    ch_gff = channel.fromPath(params.ensembl_gff, checkIfExists: true)

    // index the reference FASTA, once, writing <fasta>.fai next to it. Annotation reads the contig lengths from it
    // to split VCFs into scatter regions
    // ch_ref_genome is [fasta, fai] for the bcftools steps, which stage the index beside the FASTA
    def ref_genome = file(params.ref_genome, checkIfExists: true)
    def ref_fai = file("${params.ref_genome}.fai")
    if (ref_fai.exists()) {
        ch_ref_genome = channel.value(tuple(ref_genome, ref_fai))
    } else {
        IndexReference(ref_genome, ref_genome.parent)
        ch_ref_genome = IndexReference.out.map { fai -> tuple(ref_genome, fai) }.first()
    }

    // generate the AlphaMissense HT - long running, stored in a separate folder
    if (!file(params.alphamissense_zip).exists()) {
        EncodeAlphaMissense(channel.fromPath(params.alphamissense_tsv, checkIfExists: true))
    }

    // generate/format the various Mitochondrial annotation sources
    if (!file(params.mitimpact_zip).exists()) {
        EncodeMitimpact(channel.fromPath(params.mitimpact_tsv, checkIfExists: true))
    }
    if (!file(params.mitotip_zip).exists()) {
        EncodeMitotip(channel.fromPath(params.mitotip_tsv, checkIfExists: true))
    }

    // optional: AlphaGenome AVI SNV scores, encoded for echtvar. Built once, from the source zip if it's present,
    // and published to params.avi_snv_echtvar. Annotation adds the scores whenever that archive exists
    if (params.avi_snv_echtvar && !file(params.avi_snv_echtvar).exists()) {
        if (params.avi_snv && file(params.avi_snv).exists()) {
            def avi_echtvar = file(params.avi_snv_echtvar)
            if (avi_echtvar.extension != 'zip') {
                error("params.avi_snv_echtvar must end in .zip, not ${params.avi_snv_echtvar}")
            }
            AVI_ECHTVAR(
                file(params.avi_snv, checkIfExists: true),
                ref_genome,
                ref_fai.exists() ? ref_fai : [],
                avi_echtvar.parent,
                avi_echtvar.baseName,
            )
        } else {
            println "No AlphaGenome AVI SNV scores at params.avi_snv (${params.avi_snv}), skipping the AVI echtvar archive"
        }
    }

    // optional: PERLoF scores, encoded for echtvar. Built once, from the source parquet if it's present, and
    // published to params.perlof_echtvar
    if (params.perlof_echtvar && !file(params.perlof_echtvar).exists()) {
        if (params.perlof_parquet && file(params.perlof_parquet).exists()) {
            def perlof_echtvar = file(params.perlof_echtvar)
            if (perlof_echtvar.extension != 'zip') {
                error("params.perlof_echtvar must end in .zip, not ${params.perlof_echtvar}")
            }
            EncodePerlof(
                file(params.perlof_parquet, checkIfExists: true),
                perlof_echtvar.parent,
                perlof_echtvar.baseName,
            )
        } else {
            println "No PERLoF scores at params.perlof_parquet (${params.perlof_parquet}), skipping the PERLoF echtvar archive"
        }
    }

    // optional: SpliceAI2 precomputed SNV and indel scores, encoded for echtvar. Only if params.spliceai2_echtvar is
    // set, as annotation then requires it: built once, from the per-contig tables in params.spliceai2_snv and
    // params.spliceai2_indel, and published to params.spliceai2_echtvar
    if (params.spliceai2_echtvar && !file(params.spliceai2_echtvar).exists()) {
        def spliceai2_echtvar = file(params.spliceai2_echtvar)
        if (spliceai2_echtvar.extension != 'zip') {
            error("params.spliceai2_echtvar must end in .zip, not ${params.spliceai2_echtvar}")
        }
        [params.spliceai2_snv, params.spliceai2_indel].each { dir ->
            if (!dir || !file(dir).isDirectory()) {
                error("params.spliceai2_echtvar is set, but the SpliceAI2 score directory ${dir} does not exist. Download the scores, or unset params.spliceai2_echtvar")
            }
        }
        SPLICEAI2_ECHTVAR(
            params.spliceai2_snv,
            params.spliceai2_indel,
            spliceai2_echtvar.parent,
            spliceai2_echtvar.baseName,
        )
    }

    // does this month's clinvarbitration data exist?
    // the "all" VCF holds every decision and is the echtvar annotation source, the TSV is the same
    // content read directly by the mito process, and the PM5 JSON is the codon map
    String current_clinvarbitration_all = "${params.processed_annotations}/clinvarbitration_${timestamp}.all.vcf.bgz"
    String current_clinvarbitration_pm5 = "${params.processed_annotations}/clinvarbitration_${timestamp}.pm5.json"
    String current_clinvarbitration_tsv = "${params.processed_annotations}/clinvarbitration_${timestamp}.tsv"

    if (file(current_clinvarbitration_all).exists() && file(current_clinvarbitration_pm5).exists() && file(current_clinvarbitration_tsv).exists()) {
        // only needed if this month's echtvar zip is missing, below
        ch_clinvar_all_vcf = channel.fromPath(current_clinvarbitration_all)
    } else {
        // new workflow elements to go and create it from raw data
        String subfile = "${params.large_files}/submissions_${timestamp}.txt.gz"
        String varfile = "${params.large_files}/variants_${timestamp}.txt.gz"

        if (file(subfile).exists() && file(varfile).exists()) {
            ch_clinvar_sub = channel.fromPath(subfile)
            ch_clinvar_var = channel.fromPath(varfile)
        } else {
            println "Attempting to download ClinVar raw data, requires internet connection."
            println "If this step fails, try re-running gather_files.sh in the `large_files` directory."
            // this step requires an internet connection, which may be problematic at some sites
            DownloadClinVarFiles(timestamp)
            ch_clinvar_sub = DownloadClinVarFiles.out.submissions
            ch_clinvar_var = DownloadClinVarFiles.out.variants
        }

        // reinterpret the results using altered heuristics
        ResummariseRawSubmissions(
            ch_clinvar_var,
            ch_clinvar_sub,
            timestamp,
        )

        // annotate the SNV VCF using BCFtools
        AnnotateClinvarWithBcftools(
            ResummariseRawSubmissions.out.vcf,
            ch_ref_genome,
            ch_gff,
        )

        MakeClinvarbitrationPm5(
            AnnotateClinvarWithBcftools.out,
            timestamp,
        )

        ch_clinvar_all_vcf = ResummariseRawSubmissions.out.all_vcf.map { vcf, _tbi -> vcf }
    }

    // encode this month's ClinVar decisions for echtvar, once. Talos previously did this on every
    // run; the source VCF is month-stamped so the zip only needs regenerating alongside it
    String current_clinvarbitration_zip = "${params.processed_annotations}/clinvarbitration_${timestamp}.zip"

    if (!file(current_clinvarbitration_zip).exists()) {
        EncodeClinvarEchtvar(
            ch_clinvar_all_vcf,
            timestamp,
        )
    }

    // generate the Region-of-interest BED file from Ensembl GFF3
    // generates a per-gene BED file with ID annotations
    // and a overlap-merged version of the same for more efficient region filtering
    if (!file(params.ensembl_bed).exists() || !file(params.ensembl_merged_bed).exists() || !file(params.ensembl_symbol_lookup).exists()) {
        CreateRoiFromGff3(ch_gff)
    }

    // pull and parse the MANE data into a Hail Table
    if (!file(params.mane_json).exists()) {
        ParseManeIntoJson(channel.fromPath(params.mane, checkIfExists: true))
    }

    String current_panelapp = "${params.processed_annotations}/panelapp_${timestamp}.json"

    // optional Talos config: without it the download uses the default PanelApp endpoint, panel, and timezone
    if (!file(current_panelapp).exists()) {
        DownloadPanelApp(
            timestamp,
            params.talos_config ? file(params.talos_config, checkIfExists: true) : [],
        )
    }
}

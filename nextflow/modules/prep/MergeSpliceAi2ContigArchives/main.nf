process MergeSpliceAi2ContigArchives {
    container params.container
    publishDir { publish_dir }, mode: 'copy'

    // the per-contig archives as one, byte-identical to a single echtvar encode over every contig. Entries are
    // copied without inflating, in `contigs` order - never the order the archives arrive in. Every entry is
    // CRC-checked before anything is written out. Needs disk for the inputs plus the output, ~2x the archive.
    //
    // Writes <stem>.zip, <stem>.zip.sha256 and <stem>.config.json (the config echtvar embedded)
    input:
        val contigs
        path "archives/*"
        val publish_dir
        val stem

    output:
        tuple path("${stem}.zip"), path("${stem}.zip.sha256"), path("${stem}.config.json")

    script:
        """
        set -euo pipefail

        printf '%s\\n' ${contigs.join(' ')} > contigs.txt

        python -m talos.avi.merge_echtvar_archives \
            --contigs contigs.txt \
            --dir archives \
            --out ${stem}.zip
        """
}

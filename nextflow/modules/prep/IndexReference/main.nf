process IndexReference {
    container params.container

    // saved alongside the FASTA, not in processed_annotations: htslib looks for <fasta>.fai next to the FASTA, and
    // annotation reads the contig lengths from it to cut VCFs into scatter regions
    publishDir { publish_dir }, mode: 'copy'

    // the image has no samtools CLI, but pysam (an SVAFotate dependency) bundles samtools faidx
    input:
        path ref_fa
        val publish_dir

    output:
        path "${ref_fa}.fai"

    script:
        """
        set -euo pipefail

        python -c "import pysam; pysam.faidx('${ref_fa}')"
        """
}

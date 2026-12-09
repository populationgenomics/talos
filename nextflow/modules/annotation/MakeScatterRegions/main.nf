process MakeScatterRegions {
    tag "${cohort}"
    container params.container

    // derive scatter regions from the VCF index and the reference index, so the VCF itself is never staged.
    // bcftools index -s gives each contig's record count from the tbi - but not its length, which a tbi doesn't
    // hold (it reports "."), so lengths come from the reference .fai. Each contig is cut into
    // ceil(records / vcf_split_n) equal-length windows, keeping shard record counts near the target.
    // Only canonical contigs (chr1-22, X, Y) are scattered; alts, decoys, and unplaced/unlocalised
    // contigs are dropped.
    // A separate Mito pathway exists ('mito' in the input file) with Mito-genome sensitive consequence annotation
    // so chrM is also removed at this point.
    input:
        tuple val(cohort), path(tbi)
        path ref_fai

    output:
        tuple val(cohort), path("${cohort}_scatter_regions.txt")

    script:
        """
        set -euo pipefail

        bcftools index -s ${tbi} | \
        awk -v target=${params.vcf_split_n} '
            # first file: the reference .fai - contig name and length
            NR == FNR { contig_len[\$1] = \$2; next }
            # second file (stdin): the VCF index stats - contig, length (always "." from a tbi), record count
            {
                chr = \$1; n = \$3
                if (n == 0) next
                if (chr !~ /^(chr)?([1-9]|1[0-9]|2[0-2]|X|Y)\$/) next
                if (!(chr in contig_len)) {
                    print "ERROR: contig " chr " is in the VCF but not the reference index ${ref_fai}" > "/dev/stderr"
                    exit 1
                }
                len = contig_len[chr]
                k = int((n + target - 1) / target)
                if (k <= 1) { print chr; next }
                step = int((len + k - 1) / k)
                for (start = 1; start <= len; start += step) {
                    end = start + step - 1
                    if (end > len) end = len
                    printf "%s:%d-%d\\n", chr, start, end
                }
            }' ${ref_fai} - > "${cohort}_scatter_regions.txt"

        # an empty regions file means an empty (or unindexable) VCF - fail here, not downstream
        [ -s "${cohort}_scatter_regions.txt" ]
        """
}

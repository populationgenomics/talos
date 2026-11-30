# Rows of AlphaGenome's AVI SNV score table (#CHROM POS REF ALT raw_score PHRED) as VCF
# records, for echtvar_encode_contig.sh. The records are those that `case-annotation
# alphagenome-vcf --table alphagenome_avi` writes, and the rows are checked as strictly:
# a value of 1000 or more, or in another form than -?digits[.digits][e-digits], stops the
# job, because echtvar would store it, multiplied by 1,000,000, as another number.
#
# The ranges are whole numbers of digits rather than {1,3}, which Debian's mawk lacks.
# NR counts every line of the contig's byte range, not the contig's rows.

function fail(why) {
    printf "alphagenome_avi_to_vcf.awk: line %d of the range: %s: %s\n", NR, why, $0 > "/dev/stderr"
    exit 1
}

NF != 6 { fail("not 6 columns") }
$2 !~ /^[1-9][0-9]*$/ || $3 !~ /^[ACGT]$/ || $4 !~ /^[ACGT]$/ {
    fail("not a position and two single bases")
}
$5 !~ /^-?[0-9][0-9]?[0-9]?(\.[0-9]+)?(e-[0-9]+)?$/ || $6 !~ /^-?[0-9][0-9]?[0-9]?(\.[0-9]+)?(e-[0-9]+)?$/ {
    fail("a value echtvar cannot store with the multiplier 1000000")
}
{ print $1, $2, ".", $3, $4, ".", ".", "raw_score=" $5 ";PHRED=" $6 }

function fail(why) {
    printf "select.awk: %s line %d: %s\n", label, NR, why > "/dev/stderr"
    failed = 1
    exit 1
}
BEGIN { FS = OFS = "\t"; n = split(cols, want, ",") }
NR == 1 {
    for (i = 1; i <= NF; i++) at[$i] = i
    for (j = 1; j <= n; j++) {
        if (!(want[j] in at)) fail("the header has no column " want[j])
        idx[j] = at[want[j]]
    }
    next
}
$1 != chrom { fail("a row of " $1 " in the table of " chrom) }
{
    line = $(idx[1])
    for (j = 2; j <= n; j++) line = line OFS $(idx[j])
    print line
}
END { if (!failed && NR < 2) { printf "select.awk: %s has no rows\n", label > "/dev/stderr"; exit 1 } }

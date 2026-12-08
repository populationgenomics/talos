function fail(why) {
    printf "collapse.awk: row %d: %s: %s\n", NR, why, $0 > "/dev/stderr"
    failed = 1
    exit 1
}
function flush(    i, j, key, info, v) {
    for (i = 1; i <= n_keys; i++) {
        key = order[i]
        info = ""
        for (j = 1; j <= n_fields; j++) {
            if (!((key, j) in best)) continue
            v = best[key, j]
            # echtvar truncates value * 100: the nudge keeps 0.53 from being stored as 0.52
            if (v > 0) v += 0.003
            else if (v < 0) v -= 0.003
            else v = 0
            info = info (info == "" ? "" : ";") name[j] "=" sprintf("%.3f", v)
        }
        print chrom, pos, ".", key, ".", ".", (info == "" ? "." : info)
        written++
    }
    split("", order)
    split("", seen)
    split("", best)
    n_keys = 0
}
BEGIN { FS = OFS = "\t"; n_fields = split(names, name, ","); pos = 0 }
NF != n_fields + 5 { fail("not " (n_fields + 5) " columns") }
$1 != chrom { fail("not a row of " chrom) }
$2 !~ /^[1-9][0-9]*$/ { fail("not a position") }
$2 + 0 < pos { fail("position below the previous row's " pos) }
$2 + 0 > pos { flush(); pos = $2 + 0 }
$3 !~ /^[ACGT]+$/ || $4 !~ /^[ACGT]+$/ {
    # echtvar would encode any other base as T
    if (skipped++ < 10) printf "collapse.awk: skipping non-ACGT allele: %s\n", $0 > "/dev/stderr"
    next
}
{
    key = $3 OFS $4
    if (!(key in seen)) { seen[key] = 1; order[++n_keys] = key }
    for (j = 1; j <= n_fields; j++) {
        cell = $(j + 5)
        if (cell == "" || cell == "." || cell == "NA" || cell == "nan" || cell == "NaN") continue
        if (cell !~ /^-?[01](\.[0-9][0-9]?)?$/ || cell + 0 > 1 || cell + 0 < -1) {
            fail("column " (j + 5) " is not a two-decimal value in [-1, 1]")
        }
        v = cell + 0
        if (!((key, j) in best)) { best[key, j] = v; continue }
        b = best[key, j]
        if ((v < 0 ? -v : v) > (b < 0 ? -b : b)) best[key, j] = v
    }
}
END {
    if (failed) exit 1
    flush()
    printf "collapse.awk: %d records, %d rows skipped for non-ACGT alleles\n", written, skipped > "/dev/stderr"
    print written + 0 > count_file
}

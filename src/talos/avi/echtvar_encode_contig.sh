#!/usr/bin/env bash
# Encodes one contig of a zipped, tabix-indexed table into an echtvar archive. The contig's
# rows are streamed from the zip, through awk, into echtvar: only the archive is written.
#
#   usage: echtvar_encode_contig.sh <table.zip> <chrom> <offset> <length> <rows> \
#              <header.vcf> <rows_to_vcf.awk> <config.json> <out.zip>
#
# <chrom> <offset> <length> <rows> are one line of zip_tabix_ranges.py. The bytes at <offset>
# are whole BGZF blocks holding every row of <chrom>, and at either end possibly the table's
# header and rows of the neighbouring contigs. Rows whose first column is not <chrom> are
# dropped before <rows_to_vcf.awk> sees them.
#
# <rows_to_vcf.awk> gets <chrom>'s rows split on tabs, with OFS set to a tab and the
# variable `chrom`, and prints one VCF record per row, e.g.
#     { print $1, $2, ".", $3, $4, ".", ".", "score=" $5 }
# NR still counts the dropped lines, so don't rely on it.
# <header.vcf> is the whole VCF header, ending with the #CHROM line, and declares the contig
# and every INFO field that <config.json> encodes.
#
# The job fails unless echtvar reports that it wrote <rows> variants, the index's count.
# Needs GNU dd (iflag=skip_bytes,count_bytes), gzip, awk and echtvar.
set -euo pipefail
export LC_ALL=C

usage='usage: echtvar_encode_contig.sh <table.zip> <chrom> <offset> <length> <rows> <header.vcf> <rows_to_vcf.awk> <config.json> <out.zip>'
if [[ $# -ne 9 ]]; then
    echo "${usage}" >&2
    exit 1
fi
ZIP=$1
CHROM=$2
OFFSET=$3
LENGTH=$4
ROWS=$5
HEADER=$6
TRANSFORM=$7
CONFIG=$8
OUT=$9

for name in OFFSET LENGTH ROWS; do
    if [[ ! ${!name} =~ ^[0-9]+$ ]]; then
        echo "echtvar_encode_contig.sh: ${name} is '${!name}', not a whole number" >&2
        exit 1
    fi
done
for file in "${ZIP}" "${HEADER}" "${TRANSFORM}" "${CONFIG}"; do
    if [[ ! -r ${file} ]]; then
        echo "echtvar_encode_contig.sh: cannot read ${file}" >&2
        exit 1
    fi
done
if [[ $(tail -n 1 "${HEADER}") != '#CHROM'* ]]; then
    echo "echtvar_encode_contig.sh: ${HEADER} does not end with the #CHROM line" >&2
    exit 1
fi

# Runs before the transform's own rules, so the transform sees only this contig's rows.
printf '$1 != chrom { next }\n' > contig_filter.awk

# pipefail makes a failure anywhere in the stream (a short read, a corrupt block, an awk
# error) fail the pipeline, even if echtvar exits 0 on what it received.
if ! {
    cat "${HEADER}"
    dd if="${ZIP}" iflag=skip_bytes,count_bytes skip="${OFFSET}" count="${LENGTH}" \
            bs=4M status=none \
        | gzip -dc \
        | awk -F '\t' -v OFS='\t' -v chrom="${CHROM}" -f contig_filter.awk -f "${TRANSFORM}"
} | echtvar encode "${OUT}" "${CONFIG}" /dev/stdin 2> encode.log; then
    cat encode.log >&2
    echo "echtvar_encode_contig.sh: encoding ${CHROM} failed" >&2
    exit 1
fi
cat encode.log >&2

# echtvar ends its log with the number of records it encoded.
if ! grep -q -F "wrote ${ROWS} total variants" encode.log; then
    echo "echtvar_encode_contig.sh: echtvar did not encode the ${ROWS} rows of ${CHROM}" >&2
    exit 1
fi

#!/usr/bin/env bash
# Encodes one contig of Illumina's precomputed SpliceAI2 scores into an echtvar archive.
#
#   usage: echtvar_encode_contig.sh <chrom> <header.vcf> <config.json> <out.zip> <label>/<chrom>.tsv.gz...
#
# Each table (the SNV and/or the indel table of <chrom>, ~85 columns, sorted by position) is labelled by the
# directory it is staged in, e.g. snv/chr1.tsv.gz. The tables are streamed
#
#     gzip -dc  ->  select.awk (keep 10 columns)  ->  sort -m on position
#         ->  collapse.awk (one VCF record per variant)  ->  echtvar encode  ->  <out.zip>
#
# so nothing but the archive is written. Rows at one position keep table order: all of the first table's, then
# the next's. Things the encoding relies on, all checked here, failing rather than guessing:
#
# - Strands. A variant inside genes on both strands has one row per strand. echtvar keeps both rows of a repeated
#   chrom/pos/ref/alt and annotates with an arbitrary one, so collapse.awk merges them: each field takes the value
#   furthest from zero, sign kept. The strand column is not encoded.
# - Signed values. Every field is encoded with zigzag, which echtvar needs for negatives.
# - Precision. The tables hold two decimal places, and the multiplier is 100. echtvar truncates value * 100
#   computed in 32-bit floats, which would store 0.53 as 0.52, so collapse.awk nudges each value 0.003 away from
#   zero (0.53 as 0.533). Every two-decimal value in [-1, 1] then decodes to exactly itself.
# - Missing values. An empty, '.', NA or NaN cell leaves the field out of the record. The config's missing_value,
#   2139095041 (0x7F800001, the bit pattern of a VCF missing float), makes echtvar annotate '.' for those cells and
#   for variants not in the archive.
# - Alleles. A row with a non-ACGT allele is skipped (echtvar would encode the base as T), and logged.
# - Row count. Fails unless echtvar reports as many variants as collapse.awk wrote records.
#
# <header.vcf> must end with the #CHROM line and declare every field of NAMES, and <config.json> must encode each.
# Needs GNU sort, gzip, awk, mkfifo and echtvar.
set -euo pipefail
export LC_ALL=C

usage='usage: echtvar_encode_contig.sh <chrom> <header.vcf> <config.json> <out.zip> <label>/<chrom>.tsv.gz...'
if [[ $# -lt 5 ]]; then
    echo "${usage}" >&2
    exit 1
fi
CHROM=$1
HEADER=$2
CONFIG=$3
OUT=$4
shift 4

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
SELECT="${HERE}/select.awk"
COLLAPSE="${HERE}/collapse.awk"

# the table columns kept: the key, then the scores, which collapse.awk writes as the INFO fields of NAMES, in order
KEYS='chrom,pos,ref,alt,strand'
SCORES='spliceai2_summary_score,donor_gain_delta_score_0,donor_loss_delta_score_0,acceptor_gain_delta_score_0,acceptor_loss_delta_score_0'
NAMES='spliceai2_summary_score,donor_gain,donor_loss,acceptor_gain,acceptor_loss'

for file in "${HEADER}" "${CONFIG}" "${SELECT}" "${COLLAPSE}" "$@"; do
    if [[ ! -r ${file} ]]; then
        echo "echtvar_encode_contig.sh: cannot read ${file}" >&2
        exit 1
    fi
done
if [[ $(tail -n 1 "${HEADER}") != '#CHROM'* ]]; then
    echo "echtvar_encode_contig.sh: ${HEADER} does not end with the #CHROM line" >&2
    exit 1
fi
if ! grep -q -F "##contig=<ID=${CHROM}," "${HEADER}"; then
    echo "echtvar_encode_contig.sh: ${HEADER} declares no contig ${CHROM}" >&2
    exit 1
fi
IFS=, read -r -a names <<< "${NAMES}"
for name in "${names[@]}"; do
    if ! grep -q -F "##INFO=<ID=${name},Number=1,Type=Float," "${HEADER}"; then
        echo "echtvar_encode_contig.sh: ${HEADER} declares no Float INFO field ${name}" >&2
        exit 1
    fi
    if ! grep -q -E "\"alias\": *\"${name}\"" "${CONFIG}"; then
        echo "echtvar_encode_contig.sh: ${CONFIG} does not encode ${name}" >&2
        exit 1
    fi
done

# each table is read by a background pipeline into its own FIFO, and waited for by pid below
pids=''
fifos=()
for table in "$@"; do
    label=$(basename "$(dirname "${table}")")
    if [[ $(basename "${table}") != "${CHROM}.tsv.gz" ]]; then
        echo "echtvar_encode_contig.sh: ${table} is not a table of ${CHROM}" >&2
        exit 1
    fi
    fifo="${label}.fifo"
    if [[ -e ${fifo} ]]; then
        echo "echtvar_encode_contig.sh: two tables labelled ${label}" >&2
        exit 1
    fi
    mkfifo "${fifo}"
    fifos+=("${fifo}")
    gzip -dc "${table}" \
        | awk -v chrom="${CHROM}" -v label="${label}" -v cols="${KEYS},${SCORES}" -f "${SELECT}" > "${fifo}" &
    pids="${pids} $!"
done

# -s: rows at one position stay in table order, all of the first table's then the next's
# pipefail makes a failure in sort, collapse.awk or echtvar fail the pipeline
if ! {
    cat "${HEADER}"
    sort -m -s -t "$(printf '\t')" -k2,2n "${fifos[@]}" \
        | awk -v chrom="${CHROM}" -v names="${NAMES}" -v count_file=records.count -f "${COLLAPSE}"
} | echtvar encode "${OUT}" "${CONFIG}" /dev/stdin 2> encode.log; then
    cat encode.log >&2
    # shellcheck disable=SC2086
    kill ${pids} 2> /dev/null || true
    echo "echtvar_encode_contig.sh: encoding ${CHROM} failed" >&2
    exit 1
fi
cat encode.log >&2

# a table that failed part-way (a corrupt gzip, a missing column) only shows here, in its pipeline's status
for pid in ${pids}; do
    if ! wait "${pid}"; then
        echo "echtvar_encode_contig.sh: reading a table of ${CHROM} failed" >&2
        exit 1
    fi
done

# echtvar ends its log with the number of records it encoded
records=$(cat records.count)
if [[ ${records} -lt 1 ]] || ! grep -q -F "wrote ${records} total variants" encode.log; then
    echo "echtvar_encode_contig.sh: echtvar did not encode the ${records} records of ${CHROM}" >&2
    exit 1
fi

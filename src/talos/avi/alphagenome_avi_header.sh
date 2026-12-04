#!/usr/bin/env bash
# The VCF header for alphagenome_avi_to_vcf.awk, as `case-annotation alphagenome-vcf --table
# alphagenome_avi` writes it: the primary contigs of the reference, chr1-22, X, Y and M in that
# order with their lengths, and one Float INFO field per value column. Every contig's job uses
# the same header.
#
#   usage: alphagenome_avi_header.sh <reference.fasta.fai> > header.vcf
set -euo pipefail

if [[ $# -ne 1 ]]; then
    echo 'usage: alphagenome_avi_header.sh <reference.fasta.fai>' >&2
    exit 1
fi

contigs=$(awk -F '\t' '
    { length_of[$1] = $2 }
    END {
        for (i = 1; i <= 25; i++) {
            name = "chr" (i <= 22 ? i : (i == 23 ? "X" : (i == 24 ? "Y" : "M")))
            if (name in length_of) printf "##contig=<ID=%s,length=%s>\n", name, length_of[name]
        }
    }' "$1")
if [[ -z ${contigs} ]]; then
    echo "alphagenome_avi_header.sh: $1 has no contig chr1-22, X, Y or M" >&2
    exit 1
fi

printf '##fileformat=VCFv4.2\n'
printf "##source=AlphaGenome's AVI SNV scores\n"
printf '%s\n' "${contigs}"
for column in raw_score PHRED; do
    printf '##INFO=<ID=%s,Number=1,Type=Float,Description="%s of AlphaGenome'"'"'s AVI SNV scores">\n' \
        "${column}" "${column}"
done
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'

#!/usr/bin/env bash
# Integration test for src/talos/avi: the per-contig AlphaGenome AVI echtvar pipeline, end to end, on a synthetic
# table. Linux only (GNU dd, echtvar). Run it in a throwaway container, from the repository root:
#
#   docker run --rm --platform linux/amd64 \
#       -e ECHTVAR_URL=https://github.com/brentp/echtvar/releases/download/v0.2.4/echtvar-v0.2.4-x86_64-unknown-linux-musl \
#       -v "$PWD/src/talos/avi:/avi:ro" -v "$PWD/test/avi_contigs_integration.sh:/run.sh:ro" \
#       debian:trixie-slim bash -c '
#           set -e
#           apt-get update -qq
#           apt-get install -y -qq --no-install-recommends tabix bcftools python3 wget ca-certificates >/dev/null
#           wget -q -O /usr/local/bin/echtvar "${ECHTVAR_URL}" && chmod +x /usr/local/bin/echtvar
#           bash /run.sh /avi /tmp/work'
#
# Releases up to v0.2.2 name the asset plainly: .../download/v0.2.2/echtvar
#
#   usage: avi_contigs_integration.sh <src/talos/avi> <empty work dir>
#
# It builds a bgzipped, tabix-indexed table in a stored zip, as DeepMind packs it, then:
#   1-3. zip_tabix_ranges.py, alphagenome_avi_header.sh, echtvar_encode_contig.sh per contig, in parallel
#   4.   merge_echtvar_archives.py
# and checks the claims the design rests on:
#   a. the merged archive is byte-identical to one `echtvar encode` over the whole table (reported; not required
#      if (b) holds, since echtvar anno reads entries by name)
#   b. `echtvar anno` gives identical output from the merged and the whole archive, for every row
#   c. every annotated value matches the table within 1/multiplier + |v| * 2**-22 (plus the rounding of htslib's
#      6-significant-digit float printing), and absent variants are missing
set -euo pipefail
export LC_ALL=C

if [[ $# -ne 2 ]]; then
    echo 'usage: avi_contigs_integration.sh <src/talos/avi> <empty work dir>' >&2
    exit 1
fi
AVI=$(cd "$1" && pwd)
mkdir -p "$2"
cd "$2"

echo "== $(echtvar --version 2>&1 | head -1), $(awk -W version 2>&1 | head -1)"

# ---- a synthetic AVI table: several BGZF blocks and several 1 Mb echtvar blocks per large contig, a contig small
# enough to share a BGZF block with both neighbours, and values at the edges of what the awk accepts

python3 - <<'EOF'
import random

random.seed(7)
contigs = {'chr1': (3_500_000, 40_000), 'chr2': (2_200_000, 20_000), 'chrM': (16_569, 40), 'chrX': (1_500_000, 8_000)}
edge_values = ['999.999999', '-999.999999', '0', '1e-05', '-3.2e-07', '0.000001', '12']

with open('table.tsv', 'w') as table:
    table.write('#CHROM\tPOS\tREF\tALT\traw_score\tPHRED\n')
    for contig, (size, sites) in contigs.items():
        for pos in sorted(random.sample(range(1, size + 1), sites)):
            ref = random.choice('ACGT')
            for alt in sorted(random.sample([b for b in 'ACGT' if b != ref], random.randint(1, 3))):
                raw = random.choice(edge_values) if random.random() < 0.01 else f'{random.uniform(-8, 8):.6f}'
                table.write(f'{contig}\t{pos}\t{ref}\t{alt}\t{raw}\t{random.uniform(0, 99):.5f}\n')

with open('ref.fa.fai', 'w') as fai:
    # chrY is declared but has no rows; chrUn_x is not a primary contig and must be left out of the header
    for contig, length in [('chr1', 3_500_000), ('chr2', 2_200_000), ('chrX', 1_500_000), ('chrY', 900_000),
                           ('chrM', 16_569), ('chrUn_x', 5_000)]:
        fai.write(f'{contig}\t{length}\t0\t60\t61\n')
EOF

bgzip -c table.tsv > avi_scores_snvs_tabix.tsv.gz
tabix -s1 -b2 -e2 -c'#' avi_scores_snvs_tabix.tsv.gz
python3 - <<'EOF'
import zipfile

with zipfile.ZipFile('table.zip', 'w', zipfile.ZIP_STORED) as archive:
    for name in ('avi_scores_snvs_tabix.tsv.gz', 'avi_scores_snvs_tabix.tsv.gz.tbi'):
        archive.write(name)
EOF

# populationgenomics/case-annotation-pipeline src/case_annotation/echtvar/alphagenome_avi.json, verbatim
cat > config.json <<'EOF'
[
  {"field": "raw_score", "alias": "avi_raw", "multiplier": 1000000, "zigzag": true, "missing_value": 2139095041},
  {"field": "PHRED", "alias": "avi_phred", "multiplier": 1000000, "zigzag": true, "missing_value": 2139095041}
]
EOF
echo "== table: $(($(wc -l < table.tsv) - 1)) rows, $(wc -c < table.zip) bytes zipped"

# ---- steps 1-4

python3 "${AVI}/zip_tabix_ranges.py" table.zip --header '#CHROM' POS REF ALT raw_score PHRED > ranges.tsv
echo '== ranges.tsv'
cat ranges.tsv
bash "${AVI}/alphagenome_avi_header.sh" ref.fa.fai > header.vcf

mkdir archives
pids=()
while IFS=$'\t' read -r chrom offset length rows; do
    mkdir "job_${chrom}"
    (
        cd "job_${chrom}"
        bash "${AVI}/echtvar_encode_contig.sh" ../table.zip "${chrom}" "${offset}" "${length}" "${rows}" \
            ../header.vcf "${AVI}/alphagenome_avi_to_vcf.awk" ../config.json "../archives/${chrom}.zip" \
            2> job.log
    ) &
    pids+=($!)
done < ranges.tsv
for pid in "${pids[@]}"; do
    if ! wait "${pid}"; then
        tail -n 20 job_*/job.log >&2
        echo 'FAIL: a contig job failed' >&2
        exit 1
    fi
done
echo "== encode log of chr1: $(tail -n 3 job_chr1/encode.log | tr '\n' ' ')"

python3 "${AVI}/merge_echtvar_archives.py" --ranges ranges.tsv --dir archives --out alphagenome_avi.zip
ls -l alphagenome_avi.*
sha256sum -c alphagenome_avi.zip.sha256

# ---- the reference: one encode over the whole table, under the same header

{
    cat header.vcf
    tail -n +2 table.tsv | awk -F '\t' -v OFS='\t' -f "${AVI}/alphagenome_avi_to_vcf.awk"
} | echtvar encode whole.zip config.json /dev/stdin 2> whole_encode.log

if cmp -s alphagenome_avi.zip whole.zip; then
    echo 'PASS a: merged archive is byte-identical to a single encode'
else
    echo "NOTE a: merged archive differs from a single encode ($(wc -c < alphagenome_avi.zip) vs $(wc -c < whole.zip) bytes)"
    python3 - <<'EOF'
import zipfile

merged, whole = zipfile.ZipFile('alphagenome_avi.zip'), zipfile.ZipFile('whole.zip')
m, w = merged.namelist(), whole.namelist()
print(f'  entries: {len(m)} vs {len(w)}; same names: {sorted(m) == sorted(w)}; same order: {m == w}')
diff = [n for n in set(m) & set(w) if merged.read(n) != whole.read(n)]
print(f'  entries whose content differs: {len(diff)} {sorted(diff)[:5]}')
EOF
fi

# ---- annotate every row, plus variants that are absent, from both archives

{
    grep -v '^##INFO' header.vcf
    tail -n +2 table.tsv | awk -F '\t' -v OFS='\t' '{ print $1, $2, ".", $3, $4, ".", ".", "." }'
    # absent: a position past every row of chr2, and an allele on chrY, which has no rows
    printf 'chr2\t2199999\t.\tA\tC\t.\t.\t.\nchrY\t100\t.\tA\tC\t.\t.\t.\n'
} > query.vcf
query='%CHROM\t%POS\t%REF\t%ALT\t%avi_raw\t%avi_phred\n'
for archive in alphagenome_avi whole; do
    echtvar anno -e "${archive}.zip" query.vcf "anno_${archive}.bcf" 2> "anno_${archive}.log"
    bcftools query -f "${query}" "anno_${archive}.bcf" > "anno_${archive}.tsv"
done
if cmp -s anno_alphagenome_avi.tsv anno_whole.tsv; then
    echo "PASS b: echtvar anno is identical from merged and whole archives ($(wc -l < anno_whole.tsv) records)"
else
    diff anno_alphagenome_avi.tsv anno_whole.tsv | head >&2
    echo 'FAIL b: echtvar anno differs between merged and whole archives' >&2
    exit 1
fi

python3 - <<'EOF'
import sys

expected = {}
with open('table.tsv') as table:
    next(table)
    for line in table:
        chrom, pos, ref, alt, raw, phred = line.rstrip('\n').split('\t')
        expected[(chrom, pos, ref, alt)] = (float(raw), float(phred))

def close(got: str, want: float) -> bool:
    # echtvar's error (truncation to 1/multiplier, float32) plus htslib printing 6 significant digits
    return got != '.' and abs(float(got) - want) <= 1e-6 + abs(want) * (2**-22 + 5e-6)

bad, seen, absent = [], 0, 0
with open('anno_alphagenome_avi.tsv') as anno:
    for line in anno:
        chrom, pos, ref, alt, raw, phred = line.rstrip('\n').split('\t')
        want = expected.get((chrom, pos, ref, alt))
        if want is None:
            absent += 1
            if (raw, phred) != ('.', '.'):
                bad.append(('absent variant annotated', line))
        else:
            seen += 1
            if not (close(raw, want[0]) and close(phred, want[1])):
                bad.append((want, line))
if bad or seen != len(expected) or absent != 2:
    print(f'FAIL c: {len(bad)} wrong values, {seen}/{len(expected)} rows annotated, {absent}/2 absent', file=sys.stderr)
    for item in bad[:10]:
        print('  ', item, file=sys.stderr)
    sys.exit(1)
print(f'PASS c: all {seen} rows annotated within tolerance; both absent variants missing')
EOF
echo 'ALL PASSED'

process MakeAviVcfHeader {
    container params.container

    // the VCF header every EncodeAviContig job shares: chr1-22, X, Y, M with their lengths, and the raw_score/PHRED
    // INFO fields that /talos/echtvar/alphagenome_avi.json encodes. Lengths come from the reference's .fai if there
    // is one ([] otherwise), else from one pass over the FASTA
    input:
        path ref_fa
        path ref_fai

    output:
        path "header.vcf"

    script:
        def fai = ref_fai ?: 'lengths.fai'
        def lengths = ref_fai ? '' : """
        awk '/^>/ { if (name) print name "\\t" bases; name = substr(\$1, 2); bases = 0; next }
             { bases += length(\$0) }
             END { if (name) print name "\\t" bases }' ${ref_fa} > lengths.fai
        """
        """
        set -euo pipefail
        ${lengths}
        bash /talos/src/talos/avi/alphagenome_avi_header.sh ${fai} > header.vcf
        """
}

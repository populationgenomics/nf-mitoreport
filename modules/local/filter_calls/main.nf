/*
 * Filtering of the Mutect2 calls, as cpg-flow-mito's filter_variants and split_multi_allelics, after Broad's
 * AlignAndCall.wdl. Each round is FilterMutectCalls, then VariantFiltration masking the blacklisted sites.
 */

// round 1: the blacklist, the max alt allele count, and AF 0. Then its multiallelics split and only PASS sites kept,
// for haplocheck's contamination estimate
process FILTER_INITIAL {
    tag "${meta.id}"

    input:
    tuple val(meta), path(vcf), path(tbi), path(stats)
    tuple path(fasta), path(fai), path(dict)
    tuple path(blacklist), path(blacklist_idx)
    val max_alt_allele_count
    val f_score_beta

    output:
    tuple val(meta), path('filtered.vcf.gz'), path('filtered.vcf.gz.tbi'), path(stats, includeInputs: true), emit: filtered
    tuple val(meta), path('pass.vcf.gz'), emit: pass

    script:
    """
    ${filterCalls(vcf, fasta, stats, blacklist, max_alt_allele_count, 0, f_score_beta, '', 'filtered.vcf.gz')}
    ${splitMultiallelics(fasta, 'filtered.vcf.gz', 'split.vcf.gz')}
    gatk SelectVariants \\
        -V split.vcf.gz \\
        -O pass.vcf.gz \\
        --exclude-filtered
    """

    stub:
    """
    touch filtered.vcf.gz filtered.vcf.gz.tbi pass.vcf.gz
    """
}

// round 2, on round 1's output: the VAF threshold, and the contamination estimate if there is one. Then its
// multiallelics split, which gives the SG's mito VCF
process FILTER_FINAL {
    tag "${meta.id}"

    input:
    tuple val(meta), path(vcf), path(tbi), path(stats), path(contamination)
    tuple path(fasta), path(fai), path(dict)
    tuple path(blacklist), path(blacklist_idx)
    val max_alt_allele_count
    val f_score_beta
    val vaf_filter_threshold

    output:
    tuple val(meta), path("${meta.id}.mito.vcf.bgz"), path("${meta.id}.mito.vcf.bgz.tbi")

    script:
    // the estimate file is empty when there's none: the SG is then filtered without one
    def estimate = '\${ESTIMATE:+--contamination-estimate \$ESTIMATE}'
    """
    ESTIMATE=\$(cat ${contamination})
    ${filterCalls(vcf, fasta, stats, blacklist, max_alt_allele_count, vaf_filter_threshold, f_score_beta, estimate, 'filtered.vcf.gz')}
    ${splitMultiallelics(fasta, 'filtered.vcf.gz', 'split.vcf.gz')}
    mv split.vcf.gz ${meta.id}.mito.vcf.bgz
    mv split.vcf.gz.tbi ${meta.id}.mito.vcf.bgz.tbi
    """

    stub:
    """
    touch ${meta.id}.mito.vcf.bgz ${meta.id}.mito.vcf.bgz.tbi
    """
}

def filterCalls(vcf, fasta, stats, blacklist, max_alt_allele_count, min_allele_fraction, f_score_beta, contamination, output) {
    """
    gatk --java-options "-Xmx2500m" FilterMutectCalls -V ${vcf} \\
        -R ${fasta} \\
        -O mutect_filtered.vcf.gz \\
        --stats ${stats} \\
        --max-alt-allele-count ${max_alt_allele_count} \\
        --mitochondria-mode \\
        --min-allele-fraction ${min_allele_fraction} \\
        --f-score-beta ${f_score_beta} \\
        ${contamination}
    gatk VariantFiltration -V mutect_filtered.vcf.gz \\
        -O ${output} \\
        --apply-allele-specific-filters \\
        --mask ${blacklist} \\
        --mask-name "blacklisted_site"
    """
}

def splitMultiallelics(fasta, vcf, output) {
    """
    gatk LeftAlignAndTrimVariants \\
        -R ${fasta} \\
        -V ${vcf} \\
        -O ${output} \\
        --split-multi-allelics \\
        --dont-trim-alleles \\
        --keep-original-ac
    """
}

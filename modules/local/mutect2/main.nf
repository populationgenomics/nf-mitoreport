/*
 * Mutect2 in mitochondria mode, as cpg-flow-mito's mito_mutect2 and merge_mutect_stats, after Broad's
 * AlignAndCall.wdl: on the mito CRAM outside the control region, and on the shifted mito CRAM inside it (where the
 * shifted reference has it away from the ends), then the two runs' stats merged for filtering.
 */
process MUTECT2 {
    tag "${meta.id}"

    input:
    tuple val(meta), path(cram), path(crai), path(shifted_cram), path(shifted_crai)
    tuple path(fasta), path(fai), path(dict)
    tuple path(shifted_fasta), path(shifted_fai), path(shifted_dict)

    output:
    tuple val(meta), path('non_shifted.vcf.gz'), path('non_shifted.vcf.gz.tbi'), path('shifted.vcf.gz'), path('shifted.vcf.gz.tbi'), path('combined.stats')

    script:
    def java_mem = "-Xmx${(task.memory.toGiga() * 0.85).intValue()}g"
    """
    ${mutect2(cram, fasta, 'chrM:576-16024', 'non_shifted.vcf.gz', java_mem)}
    ${mutect2(shifted_cram, shifted_fasta, 'chrM:8025-9144', 'shifted.vcf.gz', java_mem)}

    gatk MergeMutectStats \\
        --stats non_shifted.vcf.gz.stats \\
        --stats shifted.vcf.gz.stats -O combined.stats
    """

    stub:
    """
    touch non_shifted.vcf.gz non_shifted.vcf.gz.tbi shifted.vcf.gz shifted.vcf.gz.tbi combined.stats
    """
}

def mutect2(cram, fasta, region, output, java_mem) {
    """
    gatk --java-options "${java_mem}" Mutect2 \\
        -R ${fasta} \\
        -I ${cram} \\
        --read-filter MateOnSameContigOrNoMappedMateReadFilter \\
        --read-filter MateUnmappedAndUnmappedReadFilter \\
        -O ${output} \\
        --annotation StrandBiasBySample \\
        --mitochondria-mode \\
        --max-reads-per-alignment-start 75 \\
        --max-mnp-distance 0 \\
        -L ${region}
    """
}

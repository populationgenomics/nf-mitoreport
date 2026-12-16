// the control region's calls lifted back from shifted chrM, and merged with the rest, as cpg-flow-mito's
// liftover_and_combine_vcfs, after Broad's AlignAndCall.wdl
process LIFTOVER_AND_COMBINE {
    tag "${meta.id}"

    input:
    tuple val(meta), path(vcf), path(tbi), path(shifted_vcf), path(shifted_tbi), path(stats)
    tuple path(fasta), path(fai), path(dict)
    path chain

    output:
    tuple val(meta), path('merged.vcf.gz'), path('merged.vcf.gz.tbi'), path(stats, includeInputs: true)

    script:
    """
    picard LiftoverVcf \\
        -I ${shifted_vcf} \\
        -O lifted.vcf.gz \\
        -R ${fasta} \\
        -CHAIN ${chain} \\
        -REJECT rejected.vcf.gz

    picard MergeVcfs \\
        I=${vcf} \\
        I=lifted.vcf.gz \\
        O=merged.vcf.gz
    """

    stub:
    """
    touch merged.vcf.gz merged.vcf.gz.tbi
    """
}

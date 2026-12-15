/*
 * The read pairs with at least one read on chrM, from the SG's CRAM, as cpg-flow-mito's subset_cram_to_chrm, after
 * Broad's MitochondriaPipeline.wdl. Which reads are extracted affects NUMTs, so this is Broad's command exactly.
 * The CRAM is read over gcsfuse, so only its chrM slice is fetched.
 */
process SUBSET_CHRM {
    tag "${meta.id}"

    input:
    // the CRAM's own reference, staged apart so it can't collide with the CRAM's name
    tuple val(meta), path(cram), path(crai), path(fasta, stageAs: 'ref/*'), path(fai, stageAs: 'ref/*'), path(dict, stageAs: 'ref/*')

    output:
    tuple val(meta), path("${meta.id}.chrM.bam"), path("${meta.id}.chrM.bai")

    script:
    """
    gatk PrintReads \\
        -R ${fasta} \\
        -L chrM \\
        --read-filter MateOnSameContigOrNoMappedMateReadFilter \\
        --read-filter MateUnmappedAndUnmappedReadFilter \\
        -I ${cram} \\
        -O ${meta.id}.chrM.bam
    """

    stub:
    """
    touch ${meta.id}.chrM.bam ${meta.id}.chrM.bai
    """
}

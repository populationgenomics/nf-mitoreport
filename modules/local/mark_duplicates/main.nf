/*
 * Picard MarkDuplicates on both realignments, each then written as a CRAM against its own reference, as
 * cpg-flow-mito's picard.markdup, run once for each: the mito CRAM (published, and a secondary file of the
 * mitoreport analysis) and the shifted mito CRAM (published, unregistered).
 */
process MARK_DUPLICATES {
    tag "${meta.id}"

    input:
    tuple val(meta), path(bam), path(shifted_bam)
    tuple path(fasta), path(fai)
    tuple path(shifted_fasta), path(shifted_fai)

    output:
    tuple val(meta), path("${meta.id}.mito.cram"), path("${meta.id}.mito.cram.crai"), path("${meta.id}.shifted_mito.cram"), path("${meta.id}.shifted_mito.cram.crai")

    script:
    // cpg-flow-mito's java_mem_options: most of the VM, leaving room for samtools
    def heap = (task.memory.toGiga() * 0.85).intValue()
    def java_mem = "-Xms${heap}g -Xmx${heap}g"
    """
    ${markdup(meta.id, bam, fasta, java_mem, task.cpus, 'mito')}
    ${markdup(meta.id, shifted_bam, shifted_fasta, java_mem, task.cpus, 'shifted_mito')}
    """

    stub:
    """
    touch ${meta.id}.mito.cram ${meta.id}.mito.cram.crai ${meta.id}.shifted_mito.cram ${meta.id}.shifted_mito.cram.crai
    """
}

def markdup(id, bam, fasta, java_mem, cpus, name) {
    """
    picard ${java_mem} MarkDuplicates \\
        -I ${bam} \\
        -O ${name}.markdup.bam \\
        -M ${name}.markdup_metrics \\
        -TMP_DIR picard-tmp \\
        -ASSUME_SORT_ORDER coordinate
    samtools view --write-index -@${Math.max(cpus * 2 - 1, 1)} \\
        -T ${fasta} \\
        -O cram \\
        -o ${id}.${name}.cram \\
        ${name}.markdup.bam
    rm ${name}.markdup.bam
    """
}

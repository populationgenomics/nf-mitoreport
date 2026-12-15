/*
 * The chrM reads, realigned with bwa to chrM and to shifted chrM (the same sequence, linearised 8000 bases on, so
 * that the control region isn't split across the ends), as cpg-flow-mito's mito_realign, run once for each, after
 * Broad's AlignmentPipeline.wdl. The awk strips /1 /2 read-name suffixes that some demultiplexers leave, which
 * would stop samtools pairing mates; it touches nothing but the QNAME.
 */
process REALIGN {
    tag "${meta.id}"

    input:
    tuple val(meta), path(bam), path(bai)
    // each FASTA with its .fai and bwa index beside it, staged under its own name: the FASTA is the index prefix
    tuple path(fasta), path(fasta_index)
    tuple path(shifted_fasta), path(shifted_index)

    output:
    tuple val(meta), path("${meta.id}.realigned.bam"), path("${meta.id}.shifted_realigned.bam")

    script:
    // cpg-flow-mito: min(nthreads, 6), with 2 threads per CPU
    def fastq_threads = Math.min(task.cpus * 2, 6)
    """
    ${realign(meta.id, bam, fasta, fastq_threads, 'realigned')}
    ${realign(meta.id, bam, shifted_fasta, fastq_threads, 'shifted_realigned')}
    """

    stub:
    """
    touch ${meta.id}.realigned.bam ${meta.id}.shifted_realigned.bam
    """
}

def realign(id, bam, fasta, fastq_threads, name) {
    """
    samtools view -h ${bam} \\
        | awk 'BEGIN{FS=OFS="\\t"} !/^@/{sub(/\\/[12]\$/,"",\$1)} {print}' \\
        | samtools collate -u -O - collate_tmp_${name} \\
        | samtools fastq -n -@ ${fastq_threads} - \\
        | bwa mem -K 100000000 -p -v 3 -t 2 -Y ${fasta} -R '@RG\\tID:${id}\\tSM:${id}' - \\
        | samtools view -bSu -T ${fasta} - \\
        | samtools sort -o ${id}.${name}.bam
    """
}

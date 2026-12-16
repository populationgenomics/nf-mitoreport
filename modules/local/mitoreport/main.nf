/*
 * The SG's MitoReport, as cpg-flow-mito's mitoreport job: the mito CRAM as a BAM, with the VEP-annotated mito VCF,
 * the month's MitoMap annotations, and the gnomAD chrM sites and control BAMs bundled in the image (its WORKDIR,
 * /usr/local/bin). The report's default heteroplasmy filter is raised from [.02,1] to [.1,1]. The whole report
 * directory is published.
 */
process MITOREPORT {
    tag "${meta.id}"

    input:
    tuple val(meta), path(vcf), path(cram), path(crai)
    tuple path(fasta), path(fai)
    path annotations

    output:
    tuple val(meta), path("mitoreport-${meta.id}")

    script:
    def app = "mitoreport-${meta.id}/js/app.aa325a53.js"
    """
    samtools view -T ${fasta} -b -o ${meta.id}.bam ${cram}
    samtools index ${meta.id}.bam

    java -jar /usr/local/bin/mitoreport.jar mito-report \\
        -sample ${meta.id} \\
        -mann ${annotations} \\
        -gnomad /usr/local/bin/resources/gnomad.genomes.v3.1.sites.chrM.vcf.bgz \\
        -vcf ${vcf} \\
        ${meta.id}.bam /usr/local/bin/resources/controls/*.bam

    sed -i 's/vafRange:\\[\\.02,1\\]/vafRange:[.1,1]/g' "${app}"
    sed -i 's/vafRange: \\[0\\.02, 1\\]/vafRange: [0.1, 1]/g' "${app}.map"
    """

    stub:
    """
    mkdir -p mitoreport-${meta.id}/js
    touch mitoreport-${meta.id}/index.html mitoreport-${meta.id}/js/app.aa325a53.js
    """
}

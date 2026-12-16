/*
 * VEP 110 on the SG's mito VCF, as cpg-flow-mito's vep_one, with the offline cache and FASTA read in place from
 * vep_dir (over gcsfuse on Google Batch). The output is for MitoReport only, and isn't kept.
 */
process VEP {
    tag "${meta.id}"

    input:
    tuple val(meta), path(vcf), path(tbi)
    path vep_dir

    output:
    tuple val(meta), path("${meta.id}.mito.vep.vcf.gz")

    script:
    """
    vep \\
        --format vcf \\
        --vcf --compress_output bgzip \\
        -o ${meta.id}.mito.vep.vcf.gz \\
        -i ${vcf} \\
        --everything \\
        --mane_select \\
        --allele_number \\
        --minimal \\
        --species homo_sapiens \\
        --cache --offline --assembly GRCh38 \\
        --dir_cache ${vep_dir}/vep/ \\
        --fasta ${vep_dir}/vep/homo_sapiens/110/Homo_sapiens.GRCh38.dna.toplevel.fa.gz
    """

    stub:
    """
    touch ${meta.id}.mito.vep.vcf.gz
    """
}

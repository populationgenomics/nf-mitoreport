/*
 * The joint call of one SG hash: its SGs' mito VCFs merged, as cpg-flow-mito's naive_merge_vcfs. Each VCF is first
 * stripped of genotypes with more than two alleles (left behind by splitting multiallelics), then they're merged with
 * missing calls as reference. Named for the SG hash.
 */
process JOINT_CALL {
    tag "${meta.id}"

    input:
    // the VCFs in SG ID order, which is their samples' order in the joint call
    tuple val(meta), path(vcfs, stageAs: 'vcfs/*')

    output:
    tuple val(meta), path("${meta.sg_hash}.vcf.bgz"), path("${meta.sg_hash}.vcf.bgz.tbi")

    script:
    def inputs = vcfs instanceof List ? vcfs : [vcfs]
    // bcftools merge refuses a single file unless forced
    def force_single = inputs.size() == 1 ? '--force-single' : ''
    """
    mkdir reduced
    REDUCED=()
    N=0
    for VCF in ${inputs.join(' ')}; do
        bcftools view --no-version -h \$VCF -Oz -o reduced/\$N.vcf.bgz
        bcftools view --no-version -H \$VCF \\
            | awk -F'\\t' '{split(\$10, a, ":"); if (gsub("/", "", a[1]) < 2) print}' \\
            | bgzip >> reduced/\$N.vcf.bgz
        bcftools index -t reduced/\$N.vcf.bgz
        REDUCED+=(reduced/\$N.vcf.bgz)
        N=\$((N + 1))
    done

    bcftools merge --no-version ${force_single} "\${REDUCED[@]}" -Oz -o ${meta.sg_hash}.vcf.bgz -0 -W=tbi
    """

    stub:
    def inputs = vcfs instanceof List ? vcfs : [vcfs]
    """
    printf '%s\\n' ${inputs.join(' ')} > ${meta.sg_hash}.vcf.bgz
    touch ${meta.sg_hash}.vcf.bgz.tbi
    """
}

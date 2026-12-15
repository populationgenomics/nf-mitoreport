// cohorts -> one sample sheet for this sequencing type, and one row per dataset; see bin/build_samplesheet.py
process BUILD_SAMPLESHEET {
    tag "${access_level}"

    input:
    val access_level
    val sequencing_type
    val cohorts
    val aligned_ref_fasta // the reference of a CRAM whose analysis doesn't record one
    val joint_call_path   // a dataset's joint call, with {dataset} and {sg_hash} placeholders
    val index_page_path   // a dataset's index page, likewise
    val run_dir           // only read by publishDir (conf/base.config)

    output:
    tuple path('samplesheet.tsv'), path('datasets.tsv')

    script:
    """
    build_samplesheet.py \\
        --access-level ${access_level} \\
        --sequencing-type ${sequencing_type} \\
        --cohorts ${cohorts.join(' ')} \\
        --aligned-ref-fasta ${aligned_ref_fasta} \\
        --joint-call-path '${joint_call_path}' \\
        --index-page-path '${index_page_path}'
    """

    stub:
    // stub runs have no Metamist, so a test config hands over a directory with both prepared files
    def prepared = task.ext.stub_samplesheet
    """
    cp ${prepared}/samplesheet.tsv ${prepared}/datasets.tsv .
    """
}

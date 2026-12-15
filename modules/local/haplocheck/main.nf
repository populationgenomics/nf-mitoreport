/*
 * The SG's contamination estimate, as cpg-flow-mito's get_contamination and parse_contamination_results: haplocheck
 * on round 1's PASS calls, and the higher of its estimate and verifyBamID's FREEMIX when the SG has a verifyBamID
 * report (bin/parse_contamination.py).
 * Fallback: with no PASS calls, haplocheck has nothing to estimate from, so it isn't run, and the SG is filtered
 * without an estimate. CONTAMINATION, recorded in the mitoreport analysis meta, says which source was used:
 * haplocheck+verifybamid, haplocheck or none.
 */
process HAPLOCHECK {
    tag "${meta.id}"

    input:
    // verifybamid is [] when the SG's CRAM has no CRAM QC
    tuple val(meta), path(pass_vcf), path(verifybamid)

    output:
    tuple val(meta), path('contamination.txt'), env('CONTAMINATION'), emit: contamination
    path "${meta.id}.haplocheck.txt", optional: true, emit: report

    script:
    def verifybamid_arg = verifybamid ? "--verifybamid ${verifybamid}" : ''
    """
    PASSING=\$(zcat ${pass_vcf} | awk '!/^#/ { n++ } END { print n + 0 }')
    if [ "\$PASSING" -gt 0 ]; then
        # haplocheck reads every VCF in a directory, and writes its report to ./output
        mkdir haplocheck_in
        cp ${pass_vcf} haplocheck_in/
        java -jar /haplocheckCLI.jar haplocheck_in
        mv output ${meta.id}.haplocheck.txt
        CONTAMINATION=\$(parse_contamination.py --haplocheck ${meta.id}.haplocheck.txt ${verifybamid_arg} --estimate contamination.txt)
    else
        echo "No PASS calls for haplocheck: ${meta.id} is filtered without a contamination estimate" >&2
        CONTAMINATION=\$(parse_contamination.py ${verifybamid_arg} --estimate contamination.txt)
    fi
    """

    stub:
    // the stub stands for the fallback when the SG's meta says so, and for haplocheck alone otherwise
    def source = task.ext.stub_no_estimate?.contains(meta.id) ? 'none' : (verifybamid ? 'haplocheck+verifybamid' : 'haplocheck')
    def report = source == 'none' ? '' : "touch ${meta.id}.haplocheck.txt"
    """
    ${source == 'none' ? 'touch contamination.txt' : 'echo 0.01 > contamination.txt'}
    ${report}
    CONTAMINATION=${source}
    """
}

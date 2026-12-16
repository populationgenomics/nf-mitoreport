/*
 * The index page of one SG hash: a link to each of its SGs' MitoReports, rendered from cpg-flow-mito's template by
 * bin/build_index.py. The report paths come from the run (done SGs' from the sample sheet, new SGs' from where this
 * run published them), not from Metamist.
 */
process INDEX_PAGE {
    tag "${meta.id}"

    input:
    // reports: [[sg_id, participant, report path]]
    tuple val(meta), val(reports)
    path template
    val sequencing_type

    output:
    tuple val(meta), path("${sequencing_type}_index.html")

    script:
    """
    ${reportsTsv(reports)}
    ${buildIndex(meta, template, sequencing_type)}
    """

    stub:
    // the page is the command the script would run, for the stub tests to check
    """
    ${reportsTsv(reports)}
    echo ${buildIndex(meta, template, sequencing_type)} > ${sequencing_type}_index.html
    """
}

def buildIndex(meta, template, sequencing_type) {
    "build_index.py --dataset ${meta.dataset} --reports reports.tsv --template ${template} " +
        "--web-prefix ${meta.webRoot} --web-url ${meta.webUrl} --output ${sequencing_type}_index.html"
}

// participant IDs are free text, so each line is single-quoted: nothing in it is expanded
def reportsTsv(reports) {
    def lines = ([['sg_id', 'participant', 'path']] + reports).collect { line ->
        "'" + line.join('\t').replace("'", "'\\''") + "'"
    }
    "printf '%s\\n' ${lines.join(' ')} > reports.tsv"
}

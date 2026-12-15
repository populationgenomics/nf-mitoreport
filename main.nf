/*
 * Mitochondrial variant calling and MitoReports for one sequencing type: Metamist cohorts -> sample sheet -> each
 * aligned SG without a MitoReport realigned to chrM, called, filtered and reported, published to and registered in
 * its own dataset. Then, per dataset, once every SG behind its SG hash has a mito VCF: a joint call and (if the run
 * registers) an index page, unless already registered. Run records go to the analysis dataset (params.dataset). See
 * docs/DESIGN.md.
 */

include { BUILD_SAMPLESHEET } from './modules/local/build_samplesheet'
include { PREFLIGHT } from './modules/local/preflight'
include { JOINT_CALL } from './modules/local/joint_call'
include { INDEX_PAGE } from './modules/local/index_page'
include { REGISTER_ANALYSIS as REGISTER_MITOREPORT } from './modules/local/register_analysis'
include { REGISTER_ANALYSIS as REGISTER_JOINT_CALL } from './modules/local/register_analysis'
include { REGISTER_ANALYSIS as REGISTER_INDEX_PAGE } from './modules/local/register_analysis'
include { MITOMAP } from './subworkflows/local/mitomap'
include { MITO } from './subworkflows/local/mito'

/*
 * Types only: the defaults are in nextflow.config, which conf/base.config reads before this script is parsed.
 * Nextflow converts command-line values to these types, and fails the run if a param without `?` has no value.
 * cohorts is an Object, read by idList(): a comma-separated String on the command line, or a list from a params or
 * config file.
 */
params {
    dataset: String
    cohorts: Object
    sequencing_type: String
    accessLevel: String
    arGuid: String
    register: Boolean
    register_wait_minutes: Integer
    output_root: String?

    aligned_ref_fasta: String
    mitomap_annotations: String?
    mitomap_cache_root: String
    mitomap_server: String
    web_url_root: String?

    vaf_filter_threshold: Float
    f_score_beta: Float
    max_alt_allele_count: Integer

    mito_fasta: String
    mito_dict: String
    mito_shifted_fasta: String
    mito_shifted_dict: String
    mito_shift_back_chain: String
    mito_shifted_control_region_interval: String
    mito_non_control_region_interval: String
    mito_blacklist_sites: String
    mito_gff3: String
    mito_vep_mount: String
    microprotein_parents: Object

    bcftools_container: String
    bwa_container: String
    gatk_container: String
    mitoreport_container: String
    peer_container: String
    picard_container: String
    vep_container: String
    cpg_container: String
}

/*
 * Output destinations. Each SG's and each dataset's are worked out here and carried in its meta: publishDir
 * (conf/base.config), the pre-flight check and registration all read them from there, so they can't drift apart.
 * The sample sheet builder gets the per-dataset paths as templates (jointCallPath(), indexPagePath()) for the same
 * reason. Exomes' per-SG outputs live under exome/, as in cpg-flow-mito.
 */
def typePrefix() {
    params.sequencing_type == 'exome' ? 'exome/' : ''
}

def metamistProject(ds) {
    params.accessLevel == 'test' ? "${ds}-test" : ds
}

// a dataset's main (''), analysis ('-analysis') or web ('-web') bucket, or <output_root>/<ds><suffix> for local runs
def bucket(ds, suffix) {
    params.output_root
        ? uriOf(file(params.output_root).resolve("${ds}${suffix}"))
        : "gs://cpg-${ds}-${params.accessLevel == 'test' ? 'test' : 'main'}${suffix}"
}

// the URL a dataset's web bucket is served at
def webUrl(ds) {
    def root = params.web_url_root ?: "https://${params.accessLevel == 'test' ? 'test' : 'main'}-web.populationgenomics.org.au"
    "${root.replaceAll('/+$', '')}/${ds}"
}

// per-run records, in the analysis dataset: the sample sheet and dataset rows
def runDir() {
    "${bucket(params.dataset, '')}/mito_samplesheets/${params.arGuid}"
}

def jointCallPath(ds, sg_hash) {
    "${bucket(ds, '')}/${typePrefix()}mito/joint_call/${sg_hash}.vcf.bgz"
}

def indexPagePath(ds, sg_hash) {
    "${bucket(ds, '-web')}/mitoreport/${sg_hash}/${params.sequencing_type}_index.html"
}

// gs://bucket/path for cloud paths (Path.toString() drops the scheme), a plain path locally. No trailing slash
def uriOf(path) {
    (path.scheme == 'file' ? path.toString() : path.toUriString()).replaceAll('/+$', '')
}

// a list from a params or config file, or a comma/space separated string from the command line
def idList(param) {
    def ids = (param instanceof List) ? param : param.toString().tokenize(', ')
    ids.collect { id -> id.toString().trim() }.findAll { id -> id }
}

// the .dict beside a FASTA, where GATK and Picard look for it. null for a FASTA without a FASTA extension
def refDict(fasta) {
    def dict = fasta.replaceFirst(/\.(fasta|fa|fna)(\.gz)?$/, '.dict')
    dict == fasta ? null : dict
}

// every per-SG file this run publishes for an SG to analyse, registered or not, which the pre-flight check makes sure
// don't exist yet. The MitoReport is published as a whole directory, which publishDir skips if anything is already in
// it, so the directory itself is checked, not its index.html: a partly published one clashes too
def sgOutputs(meta) {
    def id = meta.id
    def main = ["${id}.mito.cram", "${id}.mito.cram.crai", "${id}.shifted_mito.cram", "${id}.shifted_mito.cram.crai", "${id}.base_level_coverage.tsv", "${id}.mito.vcf.bgz", "${id}.mito.vcf.bgz.tbi"]
    def analysis = ['coverage_metrics', 'coverage_mean', 'coverage_median', 'theoretical_sensitivity', 'haplocheck'].collect { name -> "${id}.${name}.txt" }
    (main.collect { name -> "${meta.mainDir}/${name}" } + analysis.collect { name -> "${meta.analysisDir}/${name}" } + ["${meta.webDir}/mitoreport-${id}"])
        .collect { uri -> uri.toString() }
}

/*
 * Where this run's MitoMap annotations come from (subworkflows/local/mitomap): --mitomap_annotations as is, or this
 * month's snapshot (Australia/Brisbane time) in mitomap_cache_root: its remapped annotations if they exist, else its
 * raw download remapped, else a new download, remapped.
 */
def mitomapPlan() {
    if (params.mitomap_annotations) {
        return [source: 'given', annotations: params.mitomap_annotations]
    }
    def month = java.time.ZonedDateTime.now(java.time.ZoneId.of('Australia/Brisbane')).format(java.time.format.DateTimeFormatter.ofPattern('yyyy-MM'))
    def dir = "${uriOf(file(params.mitomap_cache_root))}/${month}".toString()
    def remapped = "${dir}/mito_map_annotations.remapped.json".toString()
    def raw = "${dir}/mito_map_annotations.json".toString()
    if (file(remapped).exists()) {
        return [source: 'remapped', annotations: remapped, dir: dir]
    }
    file(raw).exists() ? [source: 'raw', raw: raw, dir: dir] : [source: 'download', dir: dir]
}

// what the params block can't check: allowed values
def validateParams() {
    if (!(params.sequencing_type in ['genome', 'exome'])) {
        error("--sequencing_type must be genome or exome, got '${params.sequencing_type}'")
    }
    if (!(params.accessLevel in ['full', 'standard', 'test'])) {
        error("--accessLevel must be full, standard or test, got '${params.accessLevel}'")
    }
    if (!idList(params.cohorts)) {
        error('--cohorts must name at least one cohort')
    }
    if (!(params.microprotein_parents instanceof Map)) {
        error('--microprotein_parents must be a map of microprotein to parent gene(s), set in a config or params file')
    }
}

/*
 * Fail before the sample sheet is built if this arGuid's run records already exist: publishDir would keep the
 * old ones silently. A resumed run finds its own records there, so -resume skips the check.
 */
def checkNoRunRecords() {
    if (workflow.resume) {
        return
    }
    def sheet = "${runDir()}/samplesheet.tsv"
    if (file(sheet).exists()) {
        error("Run records for arGuid ${params.arGuid} already exist. Launch with a new --arGuid:\n  ${sheet}")
    }
}

/*
 * A sample sheet row -> meta: the SG's destinations, its report (where this run publishes it, or the registered one)
 * and, to analyse, its CRAM and the reference that decodes it, or, done, its registered mito VCF.
 */
def parseRow(r) {
    if (!(r.kind in ['analyse', 'done'])) {
        fail("Unknown kind '${r.kind}' for ${r.sg_id}, expected analyse or done")
    }
    if (!r.dataset) {
        fail("${r.sg_id}: a row needs dataset, the dataset the SG belongs to")
    }
    def ds = r.dataset
    def meta = [
        id: r.sg_id,
        kind: r.kind,
        dataset: ds,
        project: metamistProject(ds),
        participant: r.participant ?: '',
        sgs: [r.sg_id],
        mainDir: "${bucket(ds, '')}/${typePrefix()}mito".toString(),
        analysisDir: "${bucket(ds, '-analysis')}/${typePrefix()}mito".toString(),
        webDir: "${bucket(ds, '-web')}/${typePrefix()}mito".toString(),
    ]
    if (r.kind == 'done') {
        if (!r.mitoreport || !r.mito_vcf) {
            fail("${r.sg_id}: done rows need mitoreport and mito_vcf")
        }
        return meta + [report: r.mitoreport, mito_vcf: r.mito_vcf]
    }
    // a CRAM decodes only against the reference it was written with. The sample sheet builder fills it in for a
    // CRAM whose analysis doesn't record one
    if (!r.cram || !r.cram_ref) {
        fail("${r.sg_id}: analyse rows need cram, and cram_ref, the reference the CRAM was written against")
    }
    def dict = refDict(r.cram_ref)
    if (!dict) {
        fail("${r.sg_id}: can't read a CRAM written against ${r.cram_ref}, as GATK needs the .dict beside a .fasta, .fa or .fna")
    }
    meta + [
        cram: r.cram,
        cram_ref: r.cram_ref,
        cram_dict: dict,
        verifybamid: r.verifybamid ?: '',
        report: "${meta.webDir}/mitoreport-${r.sg_id}/index.html".toString(),
    ]
}

/*
 * A datasets.tsv row -> the dataset's plan: its SG hash and SGs, what's still to be made (whatever isn't registered),
 * and where it goes.
 */
def datasetPlan(d, rows) {
    def ds = d.dataset
    def sgs = rows.findAll { meta -> meta.dataset == ds }.collect { meta -> meta.id }.toSorted()
    def joint_call = jointCallPath(ds, d.sg_hash).toString()
    def index_page = indexPagePath(ds, d.sg_hash).toString()
    [
        id: ds,
        dataset: ds,
        project: metamistProject(ds),
        sg_hash: d.sg_hash,
        sgs: sgs,
        make_joint_call: d.joint_call_registered != 'true',
        make_index_page: d.index_page_registered != 'true',
        jointCall: joint_call,
        jointCallDir: joint_call.substring(0, joint_call.lastIndexOf('/')),
        indexPage: index_page,
        indexPageDir: index_page.substring(0, index_page.lastIndexOf('/')),
        webRoot: bucket(ds, '-web'),
        webUrl: webUrl(ds).toString(),
    ]
}

// the sheet's rows and dataset plans, checked against each other: every SG's dataset has exactly one plan
def readSheet(samplesheet, datasets) {
    def rows = samplesheet.splitCsv(header: true, sep: '\t').collect { r -> parseRow(r) }
    def plans = datasets.splitCsv(header: true, sep: '\t').collect { d -> datasetPlan(d, rows) }
    def planned = plans.collect { plan -> plan.dataset }
    def unplanned = rows.collect { meta -> meta.dataset }.unique() - planned
    if (unplanned || planned.size() != planned.unique().size()) {
        fail("datasets.tsv must have one row per dataset in the sample sheet: missing ${unplanned}, got ${planned}")
    }
    [rows, plans]
}

/*
 * Whether this run makes a dataset's index page: only if it isn't registered yet, and only if the run registers. The
 * page links reports, which without registration are unregistered files that the next run analyses again, and the
 * page would itself be an unregistered file at its SG hash's path, which fails the next run's sample sheet.
 */
def makesIndexPage(plan) {
    params.register && plan.make_index_page
}

// the analysis meta of a dataset's joint call and index page
def datasetAnalysisMeta(plan) {
    [sg_hash: plan.sg_hash, sequencing_type: params.sequencing_type, 'ar-guid': params.arGuid]
}

// error() inside a channel operator reaches the console only as "Unexpected error", so log the reason first
def fail(message) {
    log.error(message)
    error(message)
}

workflow {
    validateParams()
    checkNoRunRecords()

    // A resumed run takes the sheet from the cache, not from Metamist, which would by now see the SGs its first
    // attempt registered as done. So it carries on with the same SGs, and the cached pre-flight check lets its own
    // published files through
    def sheet = BUILD_SAMPLESHEET(
        params.accessLevel,
        params.sequencing_type,
        idList(params.cohorts).unique(),
        params.aligned_ref_fasta,
        jointCallPath('{dataset}', '{sg_hash}'),
        indexPagePath('{dataset}', '{sg_hash}'),
        runDir(),
    )

    // hold every row until the whole sheet has passed the pre-flight check, so a clash fails the run before any
    // work starts
    def checked = PREFLIGHT(
        sheet.map { samplesheet, datasets ->
            def (rows, plans) = readSheet(samplesheet, datasets)
            [rows, plans, rows.findAll { meta -> meta.kind == 'analyse' }.collectMany { meta -> sgOutputs(meta) }]
        }
    )
    def rows = checked
        .flatMap { rows, _plans -> rows }
        .branch { meta ->
            analyse: meta.kind == 'analyse'
            done: true
        }
    def plans = checked.flatMap { _rows, plans -> plans }

    plans.filter { plan -> !plan.make_joint_call && !plan.make_index_page }.subscribe { plan ->
        log.info("${plan.dataset}: the joint call and index page of SG hash ${plan.sg_hash} are already registered")
    }

    // the MitoMap annotations, only if some SG is to be analysed
    MITOMAP(
        rows.analyse.first().map { _meta -> mitomapPlan() },
        params.mitomap_server,
        [file(params.mito_fasta), file("${params.mito_fasta}.fai")],
        file(params.mito_gff3),
        groovy.json.JsonOutput.toJson(params.microprotein_parents),
    )

    def bwa_index = ['amb', 'ann', 'bwt', 'pac', 'sa']
    def refs = [
        fasta: file(params.mito_fasta),
        fai: file("${params.mito_fasta}.fai"),
        dict: file(params.mito_dict),
        bwa: bwa_index.collect { ext -> file("${params.mito_fasta}.${ext}") },
        shifted_fasta: file(params.mito_shifted_fasta),
        shifted_fai: file("${params.mito_shifted_fasta}.fai"),
        shifted_dict: file(params.mito_shifted_dict),
        shifted_bwa: bwa_index.collect { ext -> file("${params.mito_shifted_fasta}.${ext}") },
        chain: file(params.mito_shift_back_chain),
        non_control_region: file(params.mito_non_control_region_interval),
        shifted_control_region: file(params.mito_shifted_control_region_interval),
        blacklist: file(params.mito_blacklist_sites),
        blacklist_idx: file("${params.mito_blacklist_sites}.idx"),
        vep_dir: file(params.mito_vep_mount, type: 'dir'),
    ]
    def filters = [
        max_alt_allele_count: params.max_alt_allele_count,
        f_score_beta: params.f_score_beta,
        vaf_filter_threshold: params.vaf_filter_threshold,
    ]
    MITO(rows.analyse, refs, MITOMAP.out.annotations.first(), filters)

    // each new SG, once its MitoReport is made, and registered if this run registers: a mitoreport analysis, with
    // the mito VCF and mito CRAM as secondary files, and the contamination estimate's source in its meta
    def reported = MITO.out.report.map { meta, _report -> meta }
    if (params.register) {
        reported = REGISTER_MITOREPORT(
            MITO.out.report.map { meta, _report ->
                def secondary = [mito_vcf: "${meta.mainDir}/${meta.id}.mito.vcf.bgz", mito_cram: "${meta.mainDir}/${meta.id}.mito.cram"]
                [meta, meta.report, secondary, [sequencing_type: params.sequencing_type, 'ar-guid': params.arGuid, contamination: meta.contamination]]
            },
            'mitoreport',
            params.register_wait_minutes,
        )
    }

    // every SG with a mito VCF and a MitoReport, new or done: [dataset, [id, participant, report, vcf]]
    def new_sgs = reported.map { meta -> [meta.id, meta] }
        .join(MITO.out.vcf.map { meta, vcf, _tbi -> [meta.id, vcf] })
        .map { _id, meta, vcf -> [meta.dataset, [id: meta.id, participant: meta.participant, report: meta.report, vcf: vcf]] }
    def done_sgs = rows.done
        .map { meta -> [meta.dataset, [id: meta.id, participant: meta.participant, report: meta.report, vcf: file(meta.mito_vcf)]] }

    if (!params.register) {
        log.info('--register false: no index pages are made')
    }

    // each dataset with something left to make, once every SG behind its SG hash has arrived. A dataset that lost an
    // SG never completes its group, so it gets no joint call and no index page from this run: either one would take
    // its SG hash's path, where the complete one could then never be written. [plan, SGs in ID order]
    def complete = new_sgs.mix(done_sgs)
        .combine(plans.filter { plan -> plan.make_joint_call || makesIndexPage(plan) }.map { plan -> [plan.dataset, plan] }, by: 0)
        .map { ds, sg, plan -> [groupKey(ds, plan.sgs.size()), sg, plan] }
        .groupTuple()
        .map { _ds, sgs, ds_plans -> [ds_plans[0], sgs.toSorted { sg -> sg.id }] }

    def joint_call = JOINT_CALL(
        complete
            .filter { plan, _sgs -> plan.make_joint_call }
            .map { plan, sgs -> [plan, sgs.collect { sg -> sg.vcf }] }
    )

    if (params.register) {
        // each SG's report has been published and registered by now (REGISTER_MITOREPORT waits for it)
        def index_page = INDEX_PAGE(
            complete
                .filter { plan, _sgs -> makesIndexPage(plan) }
                .map { plan, sgs -> [plan, sgs.collect { sg -> [sg.id, sg.participant, sg.report] }] },
            file("${projectDir}/assets/mito_index.html.jinja"),
            params.sequencing_type,
        )
        REGISTER_JOINT_CALL(
            joint_call.map { plan, _vcf, _tbi -> [plan, plan.jointCall, [index: "${plan.jointCall}.tbi".toString()], datasetAnalysisMeta(plan)] },
            'mito_joint_vcf',
            params.register_wait_minutes,
        )
        REGISTER_INDEX_PAGE(
            index_page.map { plan, _html -> [plan, plan.indexPage, [:], [type: 'mitoreport'] + datasetAnalysisMeta(plan)] },
            'dataset_report',
            params.register_wait_minutes,
        )
    }
}

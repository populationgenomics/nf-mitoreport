/*
 * The MitoMap annotations every MitoReport of the run reads (docs/DESIGN.md, "MitoMap annotations"). main.nf's
 * mitomapPlan() says where they come from: a file named with --mitomap_annotations, or this month's snapshot, used as
 * it is if already remapped, else remapped from its raw download, which is made first if it's missing too. There is
 * no fallback to an earlier month: a failed download fails the run.
 */

include { DOWNLOAD_MITOMAP ; MICROPROTEINS_TO_VCF ; MICROPROTEINS_CSQ ; REANNOTATE_MICROPROTEINS } from '../../../modules/local/mitomap'

workflow MITOMAP {
    take:
    plan    // channel: one [source, annotations, raw, dir] map (mitomapPlan()), only if some SG is to be analysed
    server  // string: the MitoMap host
    fasta   // [chrM FASTA, .fai]
    gff3    // the chrM GFF3 bcftools csq annotates against
    mapping // string: JSON {microprotein: parent gene, or [parent genes]}

    main:
    def sources = plan.branch { p ->
        ready: p.source in ['given', 'remapped']
        raw: p.source == 'raw'
        download: p.source == 'download'
    }
    sources.ready.subscribe { p -> log.info("MitoMap annotations: ${p.annotations}") }
    sources.raw.subscribe { p -> log.info("MitoMap annotations: remapping ${p.raw}") }
    sources.download.subscribe { p -> log.info("MitoMap annotations: downloading this month's from ${server} to ${p.dir}") }

    def downloaded = DOWNLOAD_MITOMAP(server, sources.download.map { p -> p.dir })

    // [raw annotations, snapshot dir]
    def raw = sources.raw.map { p -> [file(p.raw), p.dir] }.mix(downloaded)
    def sites = MICROPROTEINS_TO_VCF(raw.map { annotations, _dir -> annotations }, fasta, mapping)
    def csq = MICROPROTEINS_CSQ(sites, fasta, gff3)
    def remapped = REANNOTATE_MICROPROTEINS(
        raw.map { annotations, _dir -> annotations },
        csq,
        gff3,
        mapping,
        raw.map { _annotations, dir -> dir },
    )

    emit:
    annotations = sources.ready.map { p -> file(p.annotations) }.mix(remapped)
}

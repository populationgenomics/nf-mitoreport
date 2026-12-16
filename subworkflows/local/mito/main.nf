/*
 * The per-SG analysis (docs/DESIGN.md, "Per-SG analysis"), as cpg-flow-mito's RealignMito, GenotypeMito and
 * MitoReport: chrM reads realigned to chrM and shifted chrM, called with Mutect2, filtered (with a contamination
 * estimate where one can be made), annotated with VEP, and made into a MitoReport. Steps that share an image share a
 * task. A failed task drops its SG: the joins below emit only SGs that got through every step.
 */

include { SUBSET_CHRM } from '../../../modules/local/subset_chrm'
include { REALIGN } from '../../../modules/local/realign'
include { MARK_DUPLICATES } from '../../../modules/local/mark_duplicates'
include { COLLECT_COVERAGE ; MERGE_COVERAGE } from '../../../modules/local/coverage'
include { MUTECT2 } from '../../../modules/local/mutect2'
include { LIFTOVER_AND_COMBINE } from '../../../modules/local/liftover_and_combine'
include { FILTER_INITIAL ; FILTER_FINAL } from '../../../modules/local/filter_calls'
include { HAPLOCHECK } from '../../../modules/local/haplocheck'
include { VEP } from '../../../modules/local/vep'
include { MITOREPORT } from '../../../modules/local/mitoreport'

workflow MITO {
    take:
    rows        // [meta], each SG to analyse; meta.cram, cram_ref, cram_dict and verifybamid are URIs ('' for none)
    refs        // map of the mito references' files, from main.nf
    annotations // value: the MitoMap annotations
    filters     // map: max_alt_allele_count, f_score_beta, vaf_filter_threshold

    main:
    def mito = [refs.fasta, refs.fai, refs.dict]
    def shifted = [refs.shifted_fasta, refs.shifted_fai, refs.shifted_dict]

    // 1. Realign: chrM read pairs from the CRAM, against the CRAM's own reference, then bwa and MarkDuplicates
    // against chrM and shifted chrM, and coverage
    def chrm = SUBSET_CHRM(
        rows.map { meta -> [meta, file(meta.cram), file("${meta.cram}.crai"), file(meta.cram_ref), file("${meta.cram_ref}.fai"), file(meta.cram_dict)] }
    )
    def realigned = REALIGN(chrm, [refs.fasta, [refs.fai] + refs.bwa], [refs.shifted_fasta, [refs.shifted_fai] + refs.shifted_bwa])
    def crams = MARK_DUPLICATES(realigned, [refs.fasta, refs.fai], [refs.shifted_fasta, refs.shifted_fai])
    def coverage = COLLECT_COVERAGE(crams, mito, shifted, refs.non_control_region, refs.shifted_control_region)
    MERGE_COVERAGE(coverage)

    // 2. Genotype: Mutect2, lifted over and combined, then filter round 1
    def calls = MUTECT2(crams, mito, shifted)
    def merged = LIFTOVER_AND_COMBINE(calls, mito, refs.chain)
    def blacklist = [refs.blacklist, refs.blacklist_idx]
    FILTER_INITIAL(merged, mito, blacklist, filters.max_alt_allele_count, filters.f_score_beta)

    // 3. Contamination, from round 1's PASS calls, and verifyBamID's report where the SG has one
    HAPLOCHECK(FILTER_INITIAL.out.pass.map { meta, pass -> [meta, pass, meta.verifybamid ? file(meta.verifybamid) : []] })

    // 4. Filter round 2, with the estimate. Its source goes into meta, for the mitoreport analysis
    def final_vcf = FILTER_FINAL(
        FILTER_INITIAL.out.filtered.map { meta, vcf, tbi, stats -> [meta.id, meta, vcf, tbi, stats] }
            .join(HAPLOCHECK.out.contamination.map { meta, estimate, source -> [meta.id, estimate, source] })
            .map { _id, meta, vcf, tbi, stats, estimate, source -> [meta + [contamination: source], vcf, tbi, stats, estimate] },
        mito,
        blacklist,
        filters.max_alt_allele_count,
        filters.f_score_beta,
        filters.vaf_filter_threshold,
    )

    // 5. VEP, then 6. the MitoReport, with the mito CRAM
    def annotated = VEP(final_vcf, refs.vep_dir)
    def reports = MITOREPORT(
        annotated.map { meta, vcf -> [meta.id, meta, vcf] }
            .join(crams.map { meta, cram, crai, _shifted, _shifted_crai -> [meta.id, cram, crai] })
            .map { _id, meta, vcf, cram, crai -> [meta, vcf, cram, crai] },
        [refs.fasta, refs.fai],
        annotations,
    )

    emit:
    vcf = final_vcf // [meta, mito VCF, its index], meta with contamination
    report = reports // [meta, report directory], meta with contamination
}

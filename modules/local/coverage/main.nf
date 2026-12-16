/*
 * Coverage of the realigned reads, as cpg-flow-mito's collect_coverage_metrics, coverage_at_every_base,
 * extract_coverage_mean and merge_coverage: Picard's metrics in one task, then R's summaries in another.
 */

// CollectWgsMetrics on the mito CRAM (published), and coverage at every base: of the mito CRAM outside the control
// region, and of the shifted mito CRAM inside it (intermediate, for MERGE_COVERAGE)
process COLLECT_COVERAGE {
    tag "${meta.id}"

    input:
    tuple val(meta), path(cram), path(crai), path(shifted_cram), path(shifted_crai)
    tuple path(fasta), path(fai), path(dict)
    tuple path(shifted_fasta), path(shifted_fai), path(shifted_dict)
    path non_control_region
    path shifted_control_region

    output:
    tuple val(meta), path("${meta.id}.coverage_metrics.txt"), path("${meta.id}.theoretical_sensitivity.txt"), path('non_control_region.coverage.tsv'), path('control_region_shifted.coverage.tsv')

    script:
    // read length is for optimisation only: too small and CollectWgsMetrics may fail, but results aren't affected
    """
    picard \\
        CollectWgsMetrics \\
        -INPUT ${cram} \\
        -VALIDATION_STRINGENCY SILENT \\
        -REFERENCE_SEQUENCE ${fasta} \\
        -OUTPUT ${meta.id}.coverage_metrics.txt \\
        -USE_FAST_ALGORITHM true \\
        -READ_LENGTH 151 \\
        -COVERAGE_CAP 100000 \\
        -INCLUDE_BQ_HISTOGRAM true \\
        -THEORETICAL_SENSITIVITY_OUTPUT ${meta.id}.theoretical_sensitivity.txt

    ${perBaseCoverage(cram, fasta, non_control_region, 'non_control_region')}
    ${perBaseCoverage(shifted_cram, shifted_fasta, shifted_control_region, 'control_region_shifted')}
    """

    stub:
    """
    touch ${meta.id}.coverage_metrics.txt ${meta.id}.theoretical_sensitivity.txt
    touch non_control_region.coverage.tsv control_region_shifted.coverage.tsv
    """
}

def perBaseCoverage(cram, fasta, intervals, name) {
    """
    picard CollectHsMetrics \\
      -I ${cram} \\
      -R ${fasta} \\
      -PER_BASE_COVERAGE ${name}.coverage.tsv \\
      -O ${name}.hs_metrics \\
      -TI ${intervals} \\
      -BI ${intervals} \\
      -covMax 20000 \\
      -SAMPLE_SIZE 1
    """
}

// chrM's mean and median coverage (published), and the two per-base tracks merged into one in chrM coordinates: the
// shifted control region's positions shifted back
process MERGE_COVERAGE {
    tag "${meta.id}"

    input:
    tuple val(meta), path(metrics), path(sensitivity), path(non_control_region), path(control_region_shifted)

    output:
    tuple val(meta), path("${meta.id}.coverage_mean.txt"), path("${meta.id}.coverage_median.txt"), path("${meta.id}.base_level_coverage.tsv")

    script:
    // bin/merge_coverage.R, run as R --vanilla ran cpg-flow-mito's inline code
    """
    Rscript --vanilla "\$(command -v merge_coverage.R)" \\
        ${metrics} ${non_control_region} ${control_region_shifted} \\
        ${meta.id}.coverage_mean.txt ${meta.id}.coverage_median.txt ${meta.id}.base_level_coverage.tsv
    """

    stub:
    """
    touch ${meta.id}.coverage_mean.txt ${meta.id}.coverage_median.txt ${meta.id}.base_level_coverage.tsv
    """
}

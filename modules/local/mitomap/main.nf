/*
 * The month's MitoMap annotations, as cpg-flow-mito's DownloadMitoMapData and RemapAnnotations: download them, then
 * replace each microprotein annotation with bcftools csq's consequence on its parent gene (to-vcf, csq, apply). Each
 * publishes to the month's snapshot directory (snapshot_dir), which later runs that month reuse.
 */

// MitoMap's variant pages, disease and MitoTIP tables, joined into one JSON annotations file
process DOWNLOAD_MITOMAP {
    tag "${snapshot_dir}"

    input:
    val server
    val snapshot_dir // where it's published (conf/base.config)

    output:
    tuple path('mito_map_annotations.json'), val(snapshot_dir)

    script:
    """
    generate_annotation_data.py --output mito_map_annotations.json --mito-map-host ${server}
    """

    stub:
    """
    echo '[]' > mito_map_annotations.json
    """
}

// every distinct allele annotated on a microprotein in the mapping, as a sites-only VCF
process MICROPROTEINS_TO_VCF {
    input:
    path annotations
    tuple path(fasta), path(fai)
    val mapping // JSON: {microprotein: parent gene, or [parent genes]}

    output:
    path 'microproteins.vcf'

    script:
    """
    reannotate_microproteins.py --mapping '${mapping}' to-vcf -i ${annotations} -r ${fasta} -o microproteins.vcf
    """

    stub:
    """
    touch microproteins.vcf
    """
}

// --local-csq: each record is annotated independently, rather than as one haplotype
// -C 2: vertebrate mitochondrial genetic code
// --unify-chr-names: chrM in the VCF and FASTA, M in the Ensembl GFF3
process MICROPROTEINS_CSQ {
    input:
    path vcf
    tuple path(fasta), path(fai)
    path gff3

    output:
    path 'microproteins.csq.vcf'

    script:
    """
    bcftools csq --force --no-version -f ${fasta} -g ${gff3} --local-csq -C 2 \\
        --unify-chr-names 'chr,-,chr' -Ov -o microproteins.csq.vcf ${vcf}
    """

    stub:
    """
    touch microproteins.csq.vcf
    """
}

// the annotations, with each microprotein's replaced by its parent gene's consequence where csq found one
process REANNOTATE_MICROPROTEINS {
    input:
    path annotations
    path csq_vcf
    path gff3
    val mapping      // JSON: {microprotein: parent gene, or [parent genes]}
    val snapshot_dir // only read by publishDir (conf/base.config)

    output:
    path 'mito_map_annotations.remapped.json'

    script:
    """
    reannotate_microproteins.py --mapping '${mapping}' apply \\
        -i ${annotations} -v ${csq_vcf} -g ${gff3} -o mito_map_annotations.remapped.json
    """

    stub:
    """
    cp ${annotations} mito_map_annotations.remapped.json
    """
}

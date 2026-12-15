#!/usr/bin/env bash
# Checks that an image built from the Dockerfile can run everything cpg_container serves: each script's --help (which
# imports all the script needs), the cpg_utils modules registration uses, ps (for Nextflow's task metrics), and
# haplocheck as the HAPLOCHECK task runs it, with parse_contamination.py reading its report.
# Usage: test/check_image.sh <image>
set -euo pipefail

image=${1:?usage: $0 <image>}
for script in build_samplesheet.py build_index.py create_mitoreport_analyses.py generate_annotation_data.py reannotate_microproteins.py; do
    docker run --rm "${image}" "${script}" --help > /dev/null
done
docker run --rm "${image}" python3 -c 'import cpg_utils.existence_checks, cpg_utils.metamist_registration'
docker run --rm "${image}" ps --version > /dev/null

# a few haplogroup H to U5 differences, H's homoplasmic and U5's at 10%, as Mutect2 writes them: haplocheck calls it
# contaminated, with U5 as the minor haplogroup, so the estimate is the minor's level
vcf=$(cat <<'VCF'
##fileformat=VCFv4.2
##contig=<ID=chrM,length=16569>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">
##FORMAT=<ID=AF,Number=A,Type=Float,Description="Allele fractions">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	SAMPLE
chrM	73	.	A	G	.	PASS	.	GT:AD:AF:DP	0/1:900,100:0.1:1000
chrM	263	.	A	G	.	PASS	.	GT:AD:AF:DP	1/1:0,1000:1.0:1000
chrM	750	.	A	G	.	PASS	.	GT:AD:AF:DP	1/1:0,1000:1.0:1000
chrM	1438	.	A	G	.	PASS	.	GT:AD:AF:DP	1/1:0,1000:1.0:1000
chrM	3197	.	T	C	.	PASS	.	GT:AD:AF:DP	0/1:900,100:0.1:1000
chrM	4769	.	A	G	.	PASS	.	GT:AD:AF:DP	1/1:0,1000:1.0:1000
chrM	9477	.	G	A	.	PASS	.	GT:AD:AF:DP	0/1:900,100:0.1:1000
chrM	11467	.	A	G	.	PASS	.	GT:AD:AF:DP	0/1:900,100:0.1:1000
chrM	13617	.	T	C	.	PASS	.	GT:AD:AF:DP	0/1:900,100:0.1:1000
chrM	15326	.	A	G	.	PASS	.	GT:AD:AF:DP	1/1:0,1000:1.0:1000
VCF
)
result=$(printf '%s\n' "${vcf}" | docker run --rm -i -w /tmp "${image}" bash -euo pipefail -c '
    mkdir haplocheck_in
    cat > haplocheck_in/check.vcf
    java -jar /haplocheckCLI.jar haplocheck_in > /dev/null
    echo "$(parse_contamination.py --haplocheck output --estimate estimate.txt) $(cat estimate.txt)"
')
[[ ${result} == 'haplocheck 0.1' ]] || { echo "unexpected contamination source and estimate: ${result}" >&2; exit 1; }
echo "${image}: OK"

#!/usr/bin/env bash
# Checks that an image built from the Dockerfile can run every script and module that cpg_container serves: each
# script's --help imports all it needs. Usage: test/check_image.sh <image>
set -euo pipefail

image=${1:?usage: $0 <image>}
for script in build_samplesheet.py build_index.py generate_annotation_data.py reannotate_microproteins.py; do
    docker run --rm "${image}" "${script}" --help > /dev/null
done
docker run --rm "${image}" python3 -c 'import cpg_utils.existence_checks, cpg_utils.metamist_registration'
docker run --rm "${image}" ps --version > /dev/null
echo "${image}: OK"

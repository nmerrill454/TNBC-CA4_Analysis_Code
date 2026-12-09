#!/usr/bin/env bash
# RNA sequencing, as run. Paths inside rnaseq_params.yaml must be set first.
set -euo pipefail
nextflow run nf-core/rnaseq -r 3.23.0 -profile singularity -params-file rnaseq_params.yaml

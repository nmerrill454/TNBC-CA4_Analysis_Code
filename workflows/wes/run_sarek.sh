#!/usr/bin/env bash
# Whole-exome sequencing, as run. Paths inside sarek_params.yaml must be set first.
set -euo pipefail
nextflow run nf-core/sarek -r 3.8.1 -profile singularity -params-file sarek_params.yaml

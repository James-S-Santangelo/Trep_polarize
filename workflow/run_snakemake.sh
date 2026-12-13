#!/bin/bash
# Run locally on the lab server, from anywhere:
#   workflow/run_snakemake.sh              # full run
#   workflow/run_snakemake.sh -n           # dry run
# Extra arguments are passed to snakemake. Run long jobs inside tmux/screen.
set -eo pipefail   # no -u: conda activate scripts reference unset variables

cd "$(dirname "$0")"
echo "Host: $(hostname)  Start: $(date)  Arguments: $*"
snakemake --version
apptainer --version || singularity --version || echo "WARNING: no apptainer/singularity on PATH (needed for Cactus)"

snakemake \
    --configfile ../config/server.yaml \
    --workflow-profile profiles/local \
    "$@"

echo "End: $(date)"

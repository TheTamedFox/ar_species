#!/bin/bash

# Require a working directory before forwarding options to Snakemake.
if [[ "$1" == "-d" && -n "$2" ]]; then
    WORKDIR="$2"
    shift 2
else
    echo "Please provide a working directory."
    echo "Usage: bash ar_analysis.sh -d path/to/workdir [Snakemake options]"
    exit 1
fi

# Resolve the Snakefile relative to the launcher, regardless of the working directory.
snakemake -d "$WORKDIR" -s "$(dirname "$(realpath "$0")")/Snakefile" "$@"

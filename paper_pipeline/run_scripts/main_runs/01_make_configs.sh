#!/bin/bash
# Creates the combined, RNA-only and ATAC-only configs for every manifest dataset by copying the
# sibling dataset's config and changing SAMPLE_NAME. Existing configs are left unchanged.
# Usage: bash 01_make_configs.sh [--dry-run]
#        MANIFEST=/path/to/bmmc_manifest.tsv bash 01_make_configs.sh   (another manifest)

# Stop on errors, unset variables and failed pipes
set -euo pipefail
# Run folder, manifest and --dry-run
S=${SCMP_RUNS_ROOT}
MANIFEST="${MANIFEST:-${SCMP_RESULTS_ROOT}/DATASET_PREP_2026-10-19/dataset_manifest.tsv}"
DRY_RUN=false
[ "${1:-}" = "--dry-run" ] && DRY_RUN=true

# Dataset and sibling config columns of the manifest, without the header
tail -n +2 "$MANIFEST" | cut -f1,2 | while IFS=$'\t' read -r DATASET SIBLING; do
    for ARM in scRNA_scATAC scRNA_only scATAC_only; do
        SRC="$S/$ARM/configs/$SIBLING/config.R"
        DST="$S/$ARM/configs/$DATASET/config.R"
        if [ -f "$DST" ]; then echo "exists   $ARM/$DATASET"; continue; fi
        if $DRY_RUN; then echo "would create $ARM/$DATASET from $SIBLING"; continue; fi
        mkdir -p "$(dirname "$DST")"
        # Copy of the sibling config with only the SAMPLE_NAME value replaced
        sed "s/^SAMPLE_NAME <- \"$SIBLING\"/SAMPLE_NAME <- \"$DATASET\"/" "$SRC" > "$DST"
        grep -q "^SAMPLE_NAME <- \"$DATASET\"" "$DST" || { echo "SAMPLE_NAME not set in $DST"; exit 1; }
        echo "created  $ARM/$DATASET from $SIBLING"
    done
done

#!/bin/bash
# ============================================================================
# Convenience Wrapper: ATAC-only Genome-wide Bin Cross-Dataset Transfer
# ============================================================================

# Stop on errors, unset variables and failed pipes
set -euo pipefail

# Folder of this script
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# Run submit_cross_datasets.sh on the genome-wide bin arm, passing all other options through
exec bash "$SCRIPT_DIR/submit_cross_datasets.sh" --feature-arm bins_500bp_genomewide "$@"

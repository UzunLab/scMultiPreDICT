#!/bin/bash
# ============================================================================
# Convenience Wrapper: ATAC-only Genome-wide Bin Cross-Dataset Transfer
# ============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

exec bash "$SCRIPT_DIR/submit_cross_datasets.sh" --feature-arm bins_500bp_genomewide "$@"

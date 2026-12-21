#!/bin/bash
# Downloads the external resources used to define cancer target genes and their druggability, and records
# the download date, URL, file size and MD5 checksum of each file in download_log.tsv.
#   Human Protein Atlas v23 (pathology.tsv: prognostic genes per cancer; proteinatlas.tsv: protein classes)
#   DGIdb latest release (interactions.tsv: drug-gene interactions)
# Usage: bash 01_download_external_data.sh

# Stop on errors, unset variables and failed pipes
set -euo pipefail
# Output folders and the download log, with a header when the log is new
DATA_DIR=${SCMP_DATA_ROOT}/CANCER_TARGET_RESOURCES
LOG="$DATA_DIR/download_log.tsv"
mkdir -p "$DATA_DIR/HPA_v23" "$DATA_DIR/DGIdb"
[ -f "$LOG" ] || printf "date\turl\tfile\tbytes\tmd5\n" > "$LOG"

# Download one URL to a file and append its date, size and checksum to the log
fetch() {
    local url="$1" out="$2"
    curl -sSL --fail -o "$out" "$url"
    printf "%s\t%s\t%s\t%s\t%s\n" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" "$url" "$out" "$(stat -c %s "$out")" \
        "$(md5sum "$out" | cut -d' ' -f1)" >> "$LOG"
    echo "Downloaded $out"
}

# Human Protein Atlas version 23: cancer prognostic genes and protein classes
fetch https://v23.proteinatlas.org/download/pathology.tsv.zip "$DATA_DIR/HPA_v23/pathology.tsv.zip"
fetch https://v23.proteinatlas.org/download/proteinatlas.tsv.zip "$DATA_DIR/HPA_v23/proteinatlas.tsv.zip"
unzip -o -q "$DATA_DIR/HPA_v23/pathology.tsv.zip" -d "$DATA_DIR/HPA_v23"
unzip -o -q "$DATA_DIR/HPA_v23/proteinatlas.tsv.zip" -d "$DATA_DIR/HPA_v23"

# DGIdb drug-gene interactions, latest release on the download date
fetch https://dgidb.org/data/latest/interactions.tsv "$DATA_DIR/DGIdb/interactions_$(date +%Y-%m-%d).tsv"

# Print the log
cat "$LOG"

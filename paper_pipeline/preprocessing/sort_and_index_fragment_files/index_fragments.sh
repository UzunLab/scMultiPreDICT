#!/usr/bin/env bash
# Index 10x/Cell Ranger ATAC fragment files with bgzip and tabix.
#
# The manifest is tab-delimited with this header:
#   sample_name<TAB>input_fragments<TAB>output_fragments<TAB>output_index
#
# Existing BGZF files are copied without recompression. Plain text files and
# ordinary gzip files are streamed through bgzip. Temporary files are created
# beside the requested outputs and removed on success or failure.

set -euo pipefail

# Print the usage and exit
usage() {
    cat >&2 <<'EOF'
Usage:
  index_fragments.sh --manifest MANIFEST [--row N] [--dry-run]

Manifest columns (tab-delimited, header required):
  sample_name  input_fragments  output_fragments  output_index

--row is 1-indexed and is intended for use with a Slurm array task.
EOF
    exit 2
}

# Defaults of the options
manifest=""
row=""
dry_run=0

# Read each option and its value
while (($# > 0)); do
    case "$1" in
        --manifest)
            (($# >= 2)) || usage
            manifest=$2
            shift 2
            ;;
        --row)
            (($# >= 2)) || usage
            row=$2
            shift 2
            ;;
        --dry-run)
            dry_run=1
            shift
            ;;
        -h|--help)
            usage
            ;;
        *)
            echo "ERROR: unknown argument: $1" >&2
            usage
            ;;
    esac
done

# Stop if the manifest is missing or --row is not a positive integer
[[ -n "$manifest" ]] || usage
[[ -f "$manifest" ]] || { echo "ERROR: manifest does not exist: $manifest" >&2; exit 1; }
if [[ -n "$row" && ! "$row" =~ ^[1-9][0-9]*$ ]]; then
    echo "ERROR: --row must be a positive integer: $row" >&2
    exit 1
fi

# Load the site module before checking for the executables. Override this when
# the cluster uses a versioned module, for example HTSLIB_MODULE=htslib/1.20.
if ! command -v bgzip >/dev/null 2>&1 || ! command -v tabix >/dev/null 2>&1; then
    if type module >/dev/null 2>&1; then
        module load "${HTSLIB_MODULE:-htslib}"
    fi
fi

# Stop if bgzip or tabix is still not available
command -v bgzip >/dev/null 2>&1 || {
    echo "ERROR: bgzip is not available. Load htslib (or set HTSLIB_MODULE)." >&2
    exit 1
}
command -v tabix >/dev/null 2>&1 || {
    echo "ERROR: tabix is not available. Load htslib (or set HTSLIB_MODULE)." >&2
    exit 1
}

# Rows to process: the --row row, else all rows
if [[ -n "$row" ]]; then
    start=$row
    end=$row
else
    start=1
    end=2147483647
fi

# Line, data-row, processed-row and failure counters
line_number=0
data_row=0
header_seen=0
processed=0
failures=0

while IFS=$'\t' read -r sample input_fragments output_fragments output_index extra || [[ -n "$sample" ]]; do
    ((line_number += 1))

    # Skip blank lines and comments, then skip the first non-comment row as
    # the header. Slurm row numbers refer only to data rows.
    [[ -z "${sample//[[:space:]]/}" || "$sample" == \#* ]] && continue
    if ((header_seen == 0)); then
        header_seen=1
        [[ "$sample" == "sample_name" ]] || {
            echo "ERROR: first non-comment manifest row must be the header" >&2
            exit 1
        }
        continue
    fi
    # Skip data rows outside the selected range
    ((data_row += 1))
    ((data_row < start || data_row > end)) && continue
    ((processed += 1))

    # Count a malformed row or missing input as a failure; the index defaults to <output>.tbi
    if [[ -n "$extra" || -z "$sample" || -z "$input_fragments" || -z "$output_fragments" ]]; then
        echo "ERROR: malformed manifest row ${line_number}; expected 4 tab-delimited fields" >&2
        ((failures += 1))
        continue
    fi
    if [[ -z "$output_index" ]]; then
        output_index="${output_fragments}.tbi"
    fi
    if [[ ! -f "$input_fragments" ]]; then
        echo "ERROR [$sample]: input does not exist: $input_fragments" >&2
        ((failures += 1))
        continue
    fi

    # Create the output folders
    output_dir=$(dirname "$output_fragments")
    index_dir=$(dirname "$output_index")
    mkdir -p "$output_dir" "$index_dir"

    # Temporary output and index beside the outputs, removed on exit
    tmp_fragments="${output_fragments}.tmp.$$"
    tmp_index="${tmp_fragments}.tbi"
    cleanup() {
        rm -f -- "$tmp_fragments" "$tmp_index"
    }
    trap cleanup EXIT

    # Print the input and output paths
    echo "[$sample] input:  $input_fragments"
    echo "[$sample] output: $output_fragments"
    echo "[$sample] index:  $output_index"

    # On a dry run, clean up and move to the next row
    if ((dry_run)); then
        echo "[$sample] dry run"
        trap - EXIT
        cleanup
        continue
    fi

    # BGZF input is copied; gzip input is decompressed and recompressed with bgzip; plain text is compressed with bgzip
    rm -f -- "$tmp_fragments" "$tmp_index"
    if bgzip -t "$input_fragments" >/dev/null 2>&1; then
        cp -- "$input_fragments" "$tmp_fragments"
    elif gzip -t "$input_fragments" >/dev/null 2>&1; then
        gzip -cd -- "$input_fragments" | bgzip -c > "$tmp_fragments"
    else
        bgzip -c -- "$input_fragments" > "$tmp_fragments"
    fi

    # Fragment files must be coordinate-sorted for a tabix BED index.
    tabix -f -p bed "$tmp_fragments"
    # Move the outputs into place
    mv -f -- "$tmp_fragments" "$output_fragments"
    mv -f -- "$tmp_index" "$output_index"
    trap - EXIT
    cleanup
    echo "[$sample] complete"
done < "$manifest"

# Stop with an error if no row was selected or a row failed
if ((processed == 0)); then
    echo "ERROR: no manifest rows selected" >&2
    exit 1
fi
if ((failures > 0)); then
    echo "ERROR: ${failures} manifest row(s) failed" >&2
    exit 1
fi

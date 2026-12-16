#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'EOF'
Collect Slurm runtime and memory usage for model jobs.

Usage:
  collect_slurm_resource_usage.sh --job-ids 123,456 --out usage.tsv
  collect_slurm_resource_usage.sh --logs-root /path/to/logs --out usage.tsv

Options:
  --job-ids LIST       Comma/space-separated job IDs.
  --logs-root DIR      Recursively scan log/error filenames for job IDs.
  --out PATH           Output TSV path.
  --format FORMAT      Optional sacct --format override.

Notes:
  - Memory comes from sacct MaxRSS, so completed jobs must still be available
    in Slurm accounting.
  - Use this on the HPC login node, not inside R/Python.
EOF
}

JOB_IDS_RAW=""
LOGS_ROOT=""
OUT=""
SACCT_FORMAT="JobIDRaw,JobName%80,Partition,State,ExitCode,Elapsed,TotalCPU,AllocCPUS,ReqMem,MaxRSS,MaxVMSize,NTasks,NNodes,Submit,Start,End"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --job-ids)
      JOB_IDS_RAW="${2:-}"
      shift 2
      ;;
    --logs-root)
      LOGS_ROOT="${2:-}"
      shift 2
      ;;
    --out)
      OUT="${2:-}"
      shift 2
      ;;
    --format)
      SACCT_FORMAT="${2:-}"
      shift 2
      ;;
    -h|--help)
      usage
      exit 0
      ;;
    *)
      echo "ERROR: unknown argument: $1" >&2
      usage >&2
      exit 1
      ;;
  esac
done

if [[ -z "$OUT" ]]; then
  echo "ERROR: --out is required" >&2
  usage >&2
  exit 1
fi

declare -a JOB_IDS=()

if [[ -n "$JOB_IDS_RAW" ]]; then
  while IFS= read -r id; do
    [[ -n "$id" ]] && JOB_IDS+=("$id")
  done < <(printf '%s\n' "$JOB_IDS_RAW" | tr ', ' '\n' | sed -nE 's/^([0-9]+)(\..*)?$/\1/p')
fi

if [[ -n "$LOGS_ROOT" ]]; then
  if [[ ! -d "$LOGS_ROOT" ]]; then
    echo "ERROR: logs root does not exist: $LOGS_ROOT" >&2
    exit 1
  fi
  while IFS= read -r id; do
    [[ -n "$id" ]] && JOB_IDS+=("$id")
  done < <(
    find "$LOGS_ROOT" -type f \( -name '*.log' -o -name '*.err' -o -name '*.out' \) -printf '%f\n' \
      | sed -nE 's/.*[_-]([0-9]{5,})(\.[A-Za-z0-9_.-]+)?$/\1/p'
  )
fi

if [[ ${#JOB_IDS[@]} -eq 0 ]]; then
  echo "ERROR: no job IDs found. Provide --job-ids or --logs-root." >&2
  exit 1
fi

mapfile -t JOB_IDS < <(printf '%s\n' "${JOB_IDS[@]}" | sort -n | uniq)
JOB_LIST="$(IFS=,; echo "${JOB_IDS[*]}")"

mkdir -p "$(dirname "$OUT")"

if ! command -v sacct >/dev/null 2>&1; then
  echo "ERROR: sacct not found in PATH. Run this on the HPC login node." >&2
  exit 1
fi

sacct \
  -j "$JOB_LIST" \
  --format="$SACCT_FORMAT" \
  --parsable2 \
  --noheader \
  -X \
  > "$OUT"

{
  IFS=',' read -r -a fields <<< "$SACCT_FORMAT"
  header=""
  for field in "${fields[@]}"; do
    clean="${field%%%*}"
    if [[ -z "$header" ]]; then
      header="$clean"
    else
      header="${header}|${clean}"
    fi
  done
  tmp="${OUT}.tmp"
  printf '%s\n' "$header" > "$tmp"
  cat "$OUT" >> "$tmp"
  mv "$tmp" "$OUT"
}

echo "Wrote Slurm resource table: $OUT"
echo "Jobs queried: ${#JOB_IDS[@]}"

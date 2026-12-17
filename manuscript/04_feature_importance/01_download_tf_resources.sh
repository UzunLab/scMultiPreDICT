#!/bin/bash
# Downloads the transcription-factor resources for the RNA-only predictor analyses (Figure 6 and 8):
#   Human TFs: Lambert et al. 2018, Cell (humantfs v1.01, TF_names_v_1.01.txt)
#   CollecTRI regulons (Mueller-Dott et al. 2023, NAR; Zenodo record 8192729): human TF -> target gene pairs
#   MGI mouse-human homology report (HOM_MouseHumanSequence.rpt): one-to-one orthologs to map both to mouse genes
#   (AnimalTFDB blocks automated downloads, so mouse TFs are the mouse orthologs of the human TF list)
# Each file's date, URL, size and MD5 are appended to download_log.tsv in the output folder.
# Usage: bash 04_feature_importance/01_download_tf_resources.sh

# Stop on any error; paths from paths.sh
set -euo pipefail
source "$(dirname "$0")/../paths.sh"
# Output folder; log file with a header line if new
OUT=$SCMP_DATA_ROOT/TF_RESOURCES
mkdir -p "$OUT"
[ -f "$OUT/download_log.tsv" ] || printf "date_utc\turl\tfile\tbytes\tmd5\n" > "$OUT/download_log.tsv"

# Downloads one URL to a file (skipped when present) and logs it
get() {
  local url=$1 file=$2
  # Download unless the file exists and is non-empty (3 retries; fail on HTTP errors)
  [ -s "$file" ] || curl -sSL --fail --retry 3 -o "$file" "$url"
  printf "%s\t%s\t%s\t%s\t%s\n" "$(date -u +%FT%TZ)" "$url" "$file" "$(stat -c %s "$file")" "$(md5sum "$file" | cut -d' ' -f1)" \
    >> "$OUT/download_log.tsv"
  echo "ok $file"
}

# Human TF list, CollecTRI regulons, MGI homology report
get https://humantfs.ccbr.utoronto.ca/download/v_1.01/TF_names_v_1.01.txt "$OUT/humantfs_TF_names_v_1.01.txt"
get "https://zenodo.org/records/8192729/files/CollecTRI_regulons.csv?download=1" "$OUT/CollecTRI_regulons.csv"
get https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt "$OUT/HOM_MouseHumanSequence.rpt"
echo "done $(date)"

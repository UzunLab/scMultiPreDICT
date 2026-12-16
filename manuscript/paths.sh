# Folders used by the manuscript shell scripts, read from the same environment variables as paths.R.
# Usage: source manuscript/paths.sh after exporting the variables; manuscript/README.md describes each folder.

# Stops with a message when a required variable is not set
for var in SCMP_RESULTS_ROOT SCMP_DATA_ROOT SCMP_RUNS_ROOT SCMP_SOURCE_ROOT; do
  [ -n "${!var:-}" ] || { echo "Set the environment variable $var (see manuscript/README.md)" >&2; return 1 2>/dev/null || exit 1; }
done
# Figures and tables written by the manuscript scripts
SCMP_FIGURES_ROOT="${SCMP_FIGURES_ROOT:-$SCMP_RESULTS_ROOT/MANUSCRIPT_FIGURES}"
export SCMP_RESULTS_ROOT SCMP_DATA_ROOT SCMP_RUNS_ROOT SCMP_SOURCE_ROOT SCMP_FIGURES_ROOT

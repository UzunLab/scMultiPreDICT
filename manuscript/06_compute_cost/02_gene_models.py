# Collects the per-gene compute records (model_resource_usage.csv; for Supplementary Table S5) of the 1,000-target runs at the default parameters
# (k = 20, 1,000 HVG predictors, 250 kb window, peak approach) for every population, arm and model family.
# Each record: wall, user CPU and system CPU seconds, peak RAM and peak GPU memory of one model on one gene.
# Output: tables/compute/targets1000_model_resources.tsv.gz (one row per context, arm, model and gene)
# Usage: python 06_compute_cost/02_gene_models.py [n_workers]

import csv
import glob
import gzip
import os
import sys
from multiprocessing import Pool

# Results root; run folder; output folder; model family folders
RESULTS = os.environ["SCMP_RESULTS_ROOT"]
RUN = os.path.join(RESULTS, "TARGETS1000_2026-10-22")
OUT_DIR = os.path.join(os.environ.get("SCMP_FIGURES_ROOT", os.path.join(RESULTS, "MANUSCRIPT_FIGURES")), "tables", "compute")
FAMILIES = ["LINEAR_AND_TREE_BASED", "XGBOOST", "MLP", "RESNET"]
# Folder of the default run of each arm below models/<family>/<context>, then <model config>/<approach>/HVG/<gene>
ARMS = {
    "RNA only": ("scRNA_only", "pca/k20/hvg1000/*/HVG/*"),
    "ATAC only": ("scATAC_only", "lsi/k20/w250kb/*/peak_approach/HVG/*"),
    "Combined": ("scRNA_scATAC", "pca_lsi/k20/w250kb_hvg1000/*/peak_approach/HVG/*"),
}
# Columns kept from each resource file
FIELDS = ["Model", "Timing_Scope", "Wall_Seconds", "User_CPU_Seconds", "System_CPU_Seconds", "Max_RSS_MB",
          "Peak_CUDA_Allocated_MB", "Gene", "N_Features", "N_Train", "N_Validation", "N_Test"]


def read_gene(task):
    """Rows of one gene folder's resource file, tagged with context, arm and family."""
    arm, family, context, gene_dir = task
    # No file: no rows
    path = os.path.join(gene_dir, "model_resource_usage.csv")
    if not os.path.exists(path):
        return []
    with open(path) as fh:
        return [[context, arm, family] + [r.get(f, "") for f in FIELDS] for r in csv.DictReader(fh)]


def tasks():
    """One task per gene folder of every default run."""
    for arm, (arm_dir, pattern) in ARMS.items():
        for family in FAMILIES:
            # Every population folder of the family, then every gene folder of its default run
            base = os.path.join(RUN, arm_dir, "results", "models", family)
            for context in sorted(os.listdir(base)) if os.path.isdir(base) else []:
                for gene_dir in glob.glob(os.path.join(base, context, pattern)):
                    yield arm, family, context, gene_dir


if __name__ == "__main__":
    # Workers (first argument, default 16); gzipped output file
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 16
    os.makedirs(OUT_DIR, exist_ok=True)
    out = os.path.join(OUT_DIR, "targets1000_model_resources.tsv.gz")
    # Rows of every gene folder, read in parallel and written as they arrive
    n = 0
    with Pool(workers) as pool, gzip.open(out, "wt", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["Context", "Arm", "Family"] + FIELDS)
        for rows in pool.imap_unordered(read_gene, tasks(), chunksize=200):
            w.writerows(rows)
            n += len(rows)
    print(f"Wrote {n} rows to {out}")

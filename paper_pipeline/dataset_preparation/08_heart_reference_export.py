# Balanced subset of a healthy reference atlas as the SingleR reference of 10_heart_source.R:
# up to MAX_CELLS raw-count cells per label, labels with fewer than MIN_LABEL_CELLS cells left out.
# Outputs: <atlas folder>/subset_500_per_label/matrix.mtx.gz (genes x cells), features.tsv.gz (gene symbols),
#          barcodes.tsv.gz, labels.tsv (label, coarse)
# Usage: python 08_heart_reference_export.py heart_rv   (Python with anndata, scipy, pandas, numpy)

import gzip
import os
import sys

import anndata as ad
import numpy as np
import pandas as pd
import scipy.io

# Reference atlas folder under SCMP_DATA_ROOT (README.md)
REFERENCES = os.path.join(os.environ["SCMP_DATA_ROOT"], "REFERENCES")
MAX_CELLS = 500
MIN_LABEL_CELLS = 20
SEED = 123

# Atlas file, fine label column and coarse label column of each tissue
ATLASES = {
    "heart_rv": ("HEART_LITVINUKOVA/litvinukova_adult_heart.h5ad", "cell_states", "cell_type"),
}


def usable_cells(tissue, obs):
    """Boolean mask of the atlas cells allowed in the reference."""
    # Nuclei only, matching the single-nucleus query; unlabelled cells and annotated doublets left out
    states = obs["cell_states"].astype(str).values
    return (obs["suspension_type"].astype(str).values == "nucleus") & ~np.isin(states, ["nan", "doublets"])


# Tissue from the argument; its atlas opened on disk, fine labels and usable cells
tissue = sys.argv[1]
path, label_column, coarse_column = ATLASES[tissue]
atlas = ad.read_h5ad(os.path.join(REFERENCES, path), backed="r")
labels = atlas.obs[label_column].astype(str)
usable = usable_cells(tissue, atlas.obs)

# Row positions of the cells kept: up to MAX_CELLS per label
rng = np.random.default_rng(SEED)
keep = []
for label in sorted(labels[usable].unique()):
    rows = np.flatnonzero((labels.values == label) & usable)
    if len(rows) >= MIN_LABEL_CELLS:
        keep.append(rng.choice(rows, min(MAX_CELLS, len(rows)), replace=False))
keep = np.sort(np.concatenate(keep))

# Raw counts (cells x genes) of the kept cells
counts = atlas.raw.X[keep, :]
if counts.shape[0] != len(keep):
    raise ValueError(f"Subset has {counts.shape[0]} cells, expected {len(keep)}")
if (counts.data != np.round(counts.data)).any():
    raise ValueError("Reference values are not raw counts")
symbols = atlas.raw.var["feature_name"].astype(str)

# Write the counts as genes x cells, the gene symbols, cell names, and fine and coarse labels
out_dir = os.path.join(REFERENCES, os.path.dirname(path), "subset_500_per_label")
os.makedirs(out_dir, exist_ok=True)
with gzip.open(os.path.join(out_dir, "matrix.mtx.gz"), "wb") as handle:
    scipy.io.mmwrite(handle, counts.T.tocsc())
symbols.to_csv(os.path.join(out_dir, "features.tsv.gz"), index=False, header=False)
pd.Series(atlas.obs_names[keep]).to_csv(os.path.join(out_dir, "barcodes.tsv.gz"), index=False, header=False)
pd.DataFrame({"label": labels.iloc[keep].values, "coarse": atlas.obs[coarse_column].astype(str).iloc[keep].values}).to_csv(
    os.path.join(out_dir, "labels.tsv"), sep="\t", index=False)
print(f"{counts.shape[0]} cells, {counts.shape[1]} genes, {labels.iloc[keep].nunique()} labels")

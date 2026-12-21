# Balanced subset of the Human Lung Cell Atlas core (Sikkema et al. 2023) as the SingleR reference of 06_lung_source.R:
# up to MAX_CELLS raw-count cells per finest annotation, without nasal labels (the query sample is lung tissue).
# Outputs: <OUT_DIR>/matrix.mtx.gz (genes x cells), features.tsv.gz (gene symbols), barcodes.tsv.gz, labels.tsv
# Usage: python 05_lung_reference_export.py   (Python with anndata, scipy, pandas, numpy)

import gzip
import os

import anndata as ad
import numpy as np
import pandas as pd
import scipy.io

# Folders from the environment variables described in README.md
OUT_DIR = os.path.join(os.environ["SCMP_DATA_ROOT"], "REFERENCES/HLCA/subset_500_per_label")
ATLAS = os.path.join(os.environ["SCMP_DATA_ROOT"], "REFERENCES/HLCA/hlca_core.h5ad")
MAX_CELLS = 500
SEED = 123

# Atlas opened on disk and its finest labels
atlas = ad.read_h5ad(ATLAS, backed="r")
labels = atlas.obs["ann_finest_level"].astype(str)

# Row positions of the cells kept: up to MAX_CELLS per label, nasal labels left out
rng = np.random.default_rng(SEED)
keep = []
for label in sorted(labels.unique()):
    if "nasal" in label:
        continue
    rows = np.flatnonzero(labels.values == label)
    keep.append(rng.choice(rows, min(MAX_CELLS, len(rows)), replace=False))
keep = np.sort(np.concatenate(keep))

# Raw counts (cells x genes) of the kept cells
counts = atlas.raw.X[keep, :]
if counts.shape[0] != len(keep):
    raise ValueError(f"Subset has {counts.shape[0]} cells, expected {len(keep)}")
if (counts.data != np.round(counts.data)).any():
    raise ValueError("Reference values are not raw counts")
symbols = atlas.raw.var["feature_name"].astype(str)
# Write the counts as genes x cells, the gene symbols, cell names and annotation levels
os.makedirs(OUT_DIR, exist_ok=True)
with gzip.open(os.path.join(OUT_DIR, "matrix.mtx.gz"), "wb") as handle:
    scipy.io.mmwrite(handle, counts.T.tocsc())
symbols.to_csv(os.path.join(OUT_DIR, "features.tsv.gz"), index=False, header=False)
pd.Series(atlas.obs_names[keep]).to_csv(os.path.join(OUT_DIR, "barcodes.tsv.gz"), index=False, header=False)
atlas.obs.iloc[keep][["ann_finest_level", "ann_level_1", "ann_level_2", "ann_level_3"]].to_csv(os.path.join(OUT_DIR, "labels.tsv"), sep="\t")
print(f"{counts.shape[0]} cells, {counts.shape[1]} genes, {labels.iloc[keep].nunique()} labels")

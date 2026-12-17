# Exports the RNA and 5 kb tile matrices of one ENCODE library from h5ad to Matrix Market for 10_heart_source.R.
# Cells are named by their ATAC barcode, the barcode used in the fragment file.
# Outputs: <out_dir>/rna/ and <out_dir>/atac_tiles/ (matrix.mtx.gz, features.tsv.gz, barcodes.tsv.gz)
# Usage: python 07_heart_matrix_export.py <screen_dir> <out_dir>   (Python with anndata, scipy, pandas)

import gzip
import os
import sys

import anndata as ad
import pandas as pd
import scipy.io

# Input folder and output folder from the arguments
SCREEN, OUT_DIR = sys.argv[1:3]

# RNA barcode -> ATAC barcode of each called cell
cells = pd.read_csv(os.path.join(SCREEN, "cells.tsv"), sep="\t").set_index("barcode_gex")
if cells.barcode_atac.duplicated().any():
    raise ValueError("ATAC barcodes are not unique")


def export(h5ad, folder):
    """Writes cells x features from an h5ad as features x cells Matrix Market, with cells named by ATAC barcode."""
    data = ad.read_h5ad(os.path.join(SCREEN, h5ad))
    out = os.path.join(OUT_DIR, folder)
    os.makedirs(out, exist_ok=True)
    with gzip.open(os.path.join(out, "matrix.mtx.gz"), "wb") as handle:
        scipy.io.mmwrite(handle, data.X.T.tocsc())
    pd.Series(data.var_names).to_csv(os.path.join(out, "features.tsv.gz"), index=False, header=False)
    cells.barcode_atac.loc[data.obs_names].to_csv(os.path.join(out, "barcodes.tsv.gz"), index=False, header=False)
    print(f"{folder}: {data.n_vars} features, {data.n_obs} cells")


# Export the RNA and the 5 kb ATAC tile matrices
export("rna.h5ad", "rna")
export("atac_tiles_5kb.h5ad", "atac_tiles")

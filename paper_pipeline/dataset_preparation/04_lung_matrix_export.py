# Exports the ENCODE adult lung matrices (donor ENCDO528BHB) from h5ad to Matrix Market for 06_lung_source.R.
# Cells are named by their ATAC barcode, the barcode used in the fragment file.
# Outputs: <PREP_DIR>/lung/rna/ and <PREP_DIR>/lung/atac_tiles/ (matrix.mtx.gz, features.tsv.gz, barcodes.tsv.gz)
# Usage: python 04_lung_matrix_export.py   (Python with anndata, scipy, pandas)

import gzip
import os

import anndata as ad
import pandas as pd
import scipy.io

# Folders from the environment variables described in README.md
SCREEN = os.path.join(os.environ["SCMP_ENCODE_RAW_DIR"], "ENCODE_multiome_10x_raw/lung_adult/ENCDO528BHB_ENCBS709MGO/screen")
PREP_DIR = os.path.join(os.environ["SCMP_RESULTS_ROOT"], "DATASET_PREP_2026-11-06")

# RNA barcode -> ATAC barcode of each called cell
cells = pd.read_csv(os.path.join(SCREEN, "cells.tsv"), sep="\t").set_index("barcode_gex")
if cells.barcode_atac.duplicated().any():
    raise ValueError("ATAC barcodes are not unique")


def export(h5ad, folder):
    """Writes cells x features from an h5ad as features x cells Matrix Market, with cells named by ATAC barcode."""
    data = ad.read_h5ad(os.path.join(SCREEN, h5ad))
    out = os.path.join(PREP_DIR, "lung", folder)
    os.makedirs(out, exist_ok=True)
    with gzip.open(os.path.join(out, "matrix.mtx.gz"), "wb") as handle:
        scipy.io.mmwrite(handle, data.X.T.tocsc())
    pd.Series(data.var_names).to_csv(os.path.join(out, "features.tsv.gz"), index=False, header=False)
    cells.barcode_atac.loc[data.obs_names].to_csv(os.path.join(out, "barcodes.tsv.gz"), index=False, header=False)
    print(f"{folder}: {data.n_vars} features, {data.n_obs} cells")


# Export the RNA and the 5 kb ATAC tile matrices
export("rna.h5ad", "rna")
export("atac_tiles_5kb.h5ad", "atac_tiles")

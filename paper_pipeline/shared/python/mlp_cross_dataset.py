#!/usr/bin/env python3
# ============================================================================
# Cross-dataset MLP (refit mode), native PyTorch
# ============================================================================
# Per gene: trains the arm's MLP (TabularMLP of <arm>/python/mlp_model.py, same
# scaling, early stopping and metrics) on the source sample's training cells,
# using only the predictors present in both samples (source training-column
# order, target gene left out), as prepare_cross_gene_data() of
# combined/R/utils/cross_dataset_utils.R does for 05a. Scores the source
# train/validation/test cells and the external sample's chosen splits.
#
# Input:  per-gene exports of both samples (11_export_features_for_pytorch.R):
#         <dir>/<gene>/{train,val,test}.csv
# Output: <output-dir>/<gene>/metrics.csv (columns as 05a's metrics.csv),
#         <output-dir>/all_genes_cross_dataset_metrics.csv, processing_status.csv
#
# Usage:
#   python shared/python/mlp_cross_dataset.py --mlp-module rna_only/python/mlp_model.py \
#       --source-dir .../features_extracted_pytorch/PBMC_10K_D1_NK/pca/k20/hvg1000/HVG \
#       --external-dir .../features_extracted_pytorch/PBMC_10K_D2_NK/pca/k20/hvg1000/HVG \
#       --output-dir .../CROSS_DATASET/MLP/PBMC_10K_D1_NK_to_PBMC_10K_D2_NK/pca/rna_only/mode_refit/HVG \
#       --train-dataset PBMC_10K_D1_NK --test-dataset PBMC_10K_D2_NK --feature-arm rna_only \
#       --hidden-dim 256 --n-layers 3 --dropout 0.1 --epochs 100 --batch-size 256 --lr 0.001 \
#       --weight-decay 0.0001 --patience 10 --seed 123
# ============================================================================

import argparse
import importlib.util
import os
import time

import numpy as np
import pandas as pd
import torch
import torch.nn as nn

SPLIT_FILES = {"train": "train.csv", "validation": "val.csv", "test": "test.csv"}
SOURCE_LABEL = {"train": "SourceTrain", "validation": "SourceVal", "test": "SourceTest"}
EXTERNAL_LABEL = {"train": "ExternalTrain", "validation": "ExternalVal", "test": "ExternalTest"}


def get_args():
    p = argparse.ArgumentParser(description="Cross-dataset MLP per gene (refit mode)")
    p.add_argument("--mlp-module", required=True, help="The arm's mlp_model.py (model, scaling, metrics)")
    p.add_argument("--source-dir", required=True)
    p.add_argument("--external-dir", required=True)
    p.add_argument("--output-dir", required=True)
    p.add_argument("--train-dataset", required=True)
    p.add_argument("--test-dataset", required=True)
    p.add_argument("--feature-arm", required=True)
    p.add_argument("--gene-set", default="HVG")
    p.add_argument("--external-splits", default="test", help="Comma-separated: train,validation,test")
    p.add_argument("--genes", default=None, help="Comma-separated genes (default: genes exported in both samples)")
    p.add_argument("--run-label", default=None,
                   help="Chunk label: writes processing_status_<label>.csv and all_genes_cross_dataset_metrics_<label>.csv "
                        "and only refuses when one of its genes already has results")
    p.add_argument("--hidden-dim", type=int, default=256)
    p.add_argument("--n-layers", type=int, default=3)
    p.add_argument("--dropout", type=float, default=0.1)
    p.add_argument("--epochs", type=int, default=100)
    p.add_argument("--batch-size", type=int, default=256)
    p.add_argument("--lr", type=float, default=1e-3)
    p.add_argument("--weight-decay", type=float, default=1e-4)
    p.add_argument("--patience", type=int, default=10)
    p.add_argument("--seed", type=int, default=123)
    p.add_argument("--use-cpu", action="store_true")
    return p.parse_args()


def load_module(path):
    spec = importlib.util.spec_from_file_location("arm_mlp", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def read_split(gene_dir, split):
    return pd.read_csv(os.path.join(gene_dir, SPLIT_FILES[split]))


def features_of(frame):
    return [c for c in frame.columns if c not in ("cell_id", "y")]


def train_mlp(mlp, X_train, y_train, X_val, y_val, args, device):
    # Training loop of mlp_model.py: standardized y, AdamW (no decay on biases), early stopping on validation loss
    y_mu = float(y_train.mean())
    y_sd = float(y_train.std())
    if not np.isfinite(y_sd) or y_sd == 0:
        y_sd = 1.0
    torch.manual_seed(args.seed)
    np.random.seed(args.seed)
    model = mlp.TabularMLP(X_train.shape[1], hidden_dim=args.hidden_dim, n_layers=args.n_layers,
                           dropout=args.dropout).to(device)
    decay, no_decay = [], []
    for name, param in model.named_parameters():
        (no_decay if param.ndim <= 1 or name.endswith(".bias") else decay).append(param)
    optimizer = torch.optim.AdamW([{"params": decay, "weight_decay": args.weight_decay},
                                   {"params": no_decay, "weight_decay": 0.0}], lr=args.lr)
    loss_fn = nn.MSELoss()
    Xt = torch.from_numpy(X_train).to(device)
    yt = torch.from_numpy(((y_train - y_mu) / y_sd).astype(np.float32)).to(device)
    Xv = torch.from_numpy(X_val).to(device)
    yv = torch.from_numpy(((y_val - y_mu) / y_sd).astype(np.float32)).to(device)
    n = Xt.shape[0]
    best_loss, best_state, best_epoch, wait = float("inf"), None, -1, 0
    for epoch in range(args.epochs):
        model.train()
        perm = torch.randperm(n, device=device)
        for start in range(0, n, args.batch_size):
            idx = perm[start:start + args.batch_size]
            optimizer.zero_grad()
            loss = loss_fn(model(Xt[idx]), yt[idx])
            loss.backward()
            optimizer.step()
        model.eval()
        with torch.no_grad():
            val_loss = loss_fn(mlp.predict_in_batches(model, Xv, args.batch_size), yv).item()
        if val_loss < best_loss - 1e-6:
            best_loss, best_epoch, wait = val_loss, epoch, 0
            best_state = {k: v.detach().clone() for k, v in model.state_dict().items()}
        else:
            wait += 1
            if wait >= args.patience:
                break
    if best_state is None:
        raise RuntimeError("Training never produced a finite validation loss")
    model.load_state_dict(best_state)
    model.eval()

    def predict(X):
        with torch.no_grad():
            p = mlp.predict_in_batches(model, torch.from_numpy(X).to(device), args.batch_size).cpu().numpy()
        return p * y_sd + y_mu

    return predict, best_epoch


def run_gene(gene, mlp, args, device, external_splits):
    src_dir = os.path.join(args.source_dir, gene)
    ext_dir = os.path.join(args.external_dir, gene)
    src = {s: read_split(src_dir, s) for s in ("train", "validation", "test")}
    ext = {s: read_split(ext_dir, s) for s in external_splits}
    # Shared predictors: present in every split used, target gene left out, source training-column order
    common = set(features_of(src["train"]))
    for frame in list(src.values()) + list(ext.values()):
        common &= set(features_of(frame))
    common.discard(gene)
    order = [c for c in features_of(src["train"]) if c in common]
    if not order:
        raise ValueError("No common predictor features")
    n_src = len([c for c in features_of(src["train"]) if c != gene])
    n_ext = len([c for c in features_of(ext[external_splits[0]]) if c != gene])

    X = {("src", s): f[order].to_numpy(dtype=np.float32) for s, f in src.items()}
    X.update({("ext", s): f[order].to_numpy(dtype=np.float32) for s, f in ext.items()})
    Y = {("src", s): f["y"].to_numpy(dtype=np.float32) for s, f in src.items()}
    Y.update({("ext", s): f["y"].to_numpy(dtype=np.float32) for s, f in ext.items()})
    for key, values in list(X.items()) + list(Y.items()):
        if not np.isfinite(values).all():
            raise ValueError(f"{key} contains NA, NaN or infinite values")
    # Min-max scaling fitted on the source training cells (scale_min_max of mlp_model.py)
    train_s, val_s, _, mins, ranges, zero_var = mlp.scale_min_max(X[("src", "train")], X[("src", "validation")],
                                                                  X[("src", "test")])

    def scale(M):
        Ms = (M - mins) / ranges
        Ms[:, zero_var] = 0.0
        return Ms.astype(np.float32)

    predict, best_epoch = train_mlp(mlp, train_s, Y[("src", "train")], val_s, Y[("src", "validation")], args, device)
    rows = []
    for (side, split) in X:
        m = mlp.compute_metrics(Y[(side, split)], predict(scale(X[(side, split)])))
        rows.append({"Model": "MLP", "Split": (SOURCE_LABEL if side == "src" else EXTERNAL_LABEL)[split],
                     "EvalDataset": args.train_dataset if side == "src" else args.test_dataset, "EvalSourceSplit": split,
                     "RMSE": m["RMSE"], "R2": m["R2"], "Spearman": m["Spearman"], "Pearson": m["Pearson"],
                     "Gene": gene, "GeneSet": args.gene_set, "TrainDataset": args.train_dataset,
                     "TestDataset": args.test_dataset, "FeatureArm": args.feature_arm, "ModelMode": "refit",
                     "N_Common_Features": len(order), "N_Source_Features": n_src, "N_External_Features": n_ext,
                     "N_Source_Train_Cells": len(Y[("src", "train")]), "Best_Epoch": best_epoch})
    out = pd.DataFrame(rows)
    os.makedirs(os.path.join(args.output_dir, gene), exist_ok=True)
    out.to_csv(os.path.join(args.output_dir, gene, "metrics.csv"), index=False)
    return out


def main():
    args = get_args()
    mlp = load_module(args.mlp_module)
    external_splits = [s.strip() for s in args.external_splits.split(",") if s.strip()]
    device = torch.device("cuda" if torch.cuda.is_available() and not args.use_cpu else "cpu")
    print(f"Device: {device} | external splits: {external_splits}")
    if args.genes:
        genes = [g.strip() for g in args.genes.split(",") if g.strip()]
    else:
        genes = sorted(set(os.listdir(args.source_dir)) & set(os.listdir(args.external_dir)))
        genes = [g for g in genes if os.path.isdir(os.path.join(args.source_dir, g))]
    print(f"{len(genes)} genes")
    # Never overwrite: stop when the output folder (whole run) or a gene's folder (chunk run) already holds results
    if args.run_label is None and os.path.isdir(args.output_dir) and os.listdir(args.output_dir):
        raise SystemExit(f"{args.output_dir} is not empty; move it before rerunning")
    done = [g for g in genes if os.path.exists(os.path.join(args.output_dir, g))]
    if done:
        raise SystemExit(f"{len(done)} gene(s) already have results in {args.output_dir} (e.g. {done[0]})")
    os.makedirs(args.output_dir, exist_ok=True)
    suffix = f"_{args.run_label}" if args.run_label else ""
    results, status = [], []
    t0 = time.time()
    for i, gene in enumerate(genes, 1):
        try:
            results.append(run_gene(gene, mlp, args, device, external_splits))
            status.append({"Gene": gene, "Status": "success", "Error": ""})
        except Exception as e:
            status.append({"Gene": gene, "Status": "failed", "Error": str(e)})
            print(f"  {gene}: FAILED ({e})")
        if i % 50 == 0:
            print(f"  {i}/{len(genes)} genes ({time.time() - t0:.0f} s)")
    pd.DataFrame(status).to_csv(os.path.join(args.output_dir, f"processing_status{suffix}.csv"), index=False)
    if results:
        allm = pd.concat(results, ignore_index=True)
        allm.to_csv(os.path.join(args.output_dir, f"all_genes_cross_dataset_metrics{suffix}.csv"), index=False)
        print(allm.groupby("Split")["Spearman"].median())
    print(f"Done: {sum(s['Status'] == 'success' for s in status)}/{len(genes)} genes in {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()

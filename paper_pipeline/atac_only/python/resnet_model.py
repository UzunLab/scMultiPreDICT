#!/usr/bin/env python3
# ============================================================================
# Step_120: Gene Expression Prediction - ResNet (native PyTorch)
# ============================================================================
# Standalone addition to the pipeline (new script, nothing else edited).
# Trains a small residual-MLP ("ResNet for tabular data") per gene, reading
# the CSVs atac_only/R/11_export_features_for_pytorch.R already produced.
#
# This file is intentionally identical across combined/python/, rna_only/python/,
# and atac_only/python/ — resnet has no positional-encoding logic and never
# reads feature_metadata.csv, so there is no
# per-arm architectural difference to express; it's duplicated per-arm purely
# to keep every model script's folder layout consistent across arms.
#
# Why native PyTorch instead of reticulate (used by 06_neural_network.R for
# TensorFlow/Keras): batched, vectorized GPU training in the CONDA_ENV_PYTHON
# environment (torch).
#
# Input:  <input-dir>/<gene_name>/{train,val,test}.csv, feature_metadata.csv
#         (written by atac_only/R/11_export_features_for_pytorch.R)
# Output: <output-dir>/<gene_name>/metrics.csv, predictions_{train,val,test}.csv,
#         resnet_model.pt, resnet_model_metadata.json — same schema shape as
#         10_xgboost_model.R's output, so results are directly comparable.
#
# Usage:
#   python atac_only/python/resnet_model.py \
#       --input-dir  /path/to/features_extracted_pytorch/.../Random_genes \
#       --output-dir /path/to/results/models/RESNET/.../Random_genes \
#       --sample-name E7.5_rep1 --gene-set Random_genes
# ============================================================================

import argparse
import json
import os
import resource
import sys
import time

import numpy as np
import pandas as pd
import torch
import torch.nn as nn
from scipy import stats


# ============================================================================
# CLI
# ============================================================================
def get_args():
    # Command-line options
    parser = argparse.ArgumentParser(description="Train a residual-MLP (ResNet) per gene")
    parser.add_argument("--input-dir", type=str, required=True,
                        help="Directory of per-gene exports from 11_export_features_for_pytorch.R")
    parser.add_argument("--output-dir", type=str, required=True,
                        help="Directory to write per-gene results")
    parser.add_argument("--sample-name", type=str, default="sample")
    parser.add_argument("--gene-set", type=str, default=None,
                        help="Label recorded in metrics.csv (default: basename of --input-dir)")
    parser.add_argument("--genes", type=str, default=None,
                        help="Comma-separated gene names to process (default: every subfolder found)")
    parser.add_argument("--hidden-dim", type=int, default=128)
    parser.add_argument("--n-blocks", type=int, default=3, help="Number of residual blocks")
    parser.add_argument("--dropout", type=float, default=0.1)
    parser.add_argument("--epochs", type=int, default=200, help="Max epochs (early stopping usually stops sooner)")
    parser.add_argument("--batch-size", type=int, default=256)
    parser.add_argument("--lr", type=float, default=1e-3)
    parser.add_argument("--weight-decay", type=float, default=1e-4,
                            help="AdamW weight decay, applied only to weight matrices (not biases/BatchNorm)")
    parser.add_argument("--patience", type=int, default=15, help="Early stopping patience (epochs w/o val improvement)")
    parser.add_argument("--seed", type=int, default=123)
    parser.add_argument("--use-cpu", action="store_true", help="Force CPU training")
    parser.add_argument("--save-model", action="store_true", default=True)
    parser.add_argument("--no-save-model", dest="save_model", action="store_false")
    parser.add_argument("--skip-aggregate", action="store_true",
                        help="Skip writing combined metrics/summary files; useful for chunked SLURM jobs")
    args = parser.parse_args()
    # Check the option values
    if args.hidden_dim < 1 or args.n_blocks < 1:
        parser.error("--hidden-dim and --n-blocks must be positive")
    if args.epochs < 1 or args.patience < 1:
        parser.error("--epochs and --patience must be positive")
    if args.batch_size < 2:
        parser.error("--batch-size must be at least 2 because ResNet uses batch normalization")
    if args.lr <= 0:
        parser.error("--lr must be positive")
    if args.weight_decay < 0:
            parser.error("--weight-decay must be non-negative")
    if not 0 <= args.dropout < 1:
        parser.error("--dropout must be in [0, 1)")
    return args


# Return whether a CUDA GPU works, with a message
def check_gpu_available():
    if not torch.cuda.is_available():
        return False, "CUDA not available"
    try:
        device = torch.device("cuda")
        test_tensor = torch.zeros(1, device=device)
        del test_tensor
        torch.cuda.empty_cache()
        return True, f"GPU available: {torch.cuda.get_device_name(0)}"
    except Exception as e:
        return False, f"GPU test failed: {str(e)}"


def current_peak_rss_mb():
    """Return peak resident set size for this Python process in MB."""
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return float(peak) / 1024.0 if sys.platform != "darwin" else float(peak) / (1024.0 ** 2)


def current_cuda_peak_mb(device):
    # Peak GPU memory allocated in MB; NaN on CPU
    if device.type != "cuda" or not torch.cuda.is_available():
        return float("nan")
    return float(torch.cuda.max_memory_allocated(device)) / (1024.0 ** 2)


# ============================================================================
# MODEL
# ============================================================================
class ResidualBlock(nn.Module):
    """ResNetBlock from Gorishniy et al. (2021), 'Revisiting Deep Learning
    Models for Tabular Data': BatchNorm -> Linear -> ReLU -> Dropout ->
    Linear -> Dropout, added back to the block's input. Normalization and
    activation live only in the residual branch ("clear main path") — the
    skip path carries x through untouched, with no activation after the sum."""

    def __init__(self, dim, dropout):
        super().__init__()
        self.net = nn.Sequential(
            nn.BatchNorm1d(dim),
            nn.Linear(dim, dim),
            nn.ReLU(),
            nn.Dropout(dropout),
            nn.Linear(dim, dim),
            nn.Dropout(dropout),
        )

    def forward(self, x):
        return x + self.net(x)


class TabularResNet(nn.Module):
    def __init__(self, n_features, hidden_dim=128, n_blocks=3, dropout=0.1):
        super().__init__()
        # Input projection, residual blocks, and a BatchNorm-ReLU-Linear output head
        self.input_proj = nn.Linear(n_features, hidden_dim)
        self.blocks = nn.ModuleList([ResidualBlock(hidden_dim, dropout) for _ in range(n_blocks)])
        self.head = nn.Sequential(
            nn.BatchNorm1d(hidden_dim),
            nn.ReLU(),
            nn.Linear(hidden_dim, 1),
        )

    def forward(self, x):
        # Project, pass through each block, and return one prediction per cell
        x = self.input_proj(x)
        for block in self.blocks:
            x = block(x)
        return self.head(x).squeeze(-1)


# ============================================================================
# DATA
# ============================================================================
def load_gene_data(gene_dir):
    # Read the three split tables
    train = pd.read_csv(os.path.join(gene_dir, "train.csv"))
    val = pd.read_csv(os.path.join(gene_dir, "val.csv"))
    test = pd.read_csv(os.path.join(gene_dir, "test.csv"))
    # Stop if a split lacks cell_id or y, or has no rows
    required = {"cell_id", "y"}
    for split_name, frame in (("train", train), ("val", val), ("test", test)):
        missing = required.difference(frame.columns)
        if missing:
            raise ValueError(f"{split_name}.csv is missing required columns: {sorted(missing)}")
        if frame.empty:
            raise ValueError(f"{split_name}.csv contains no rows")
    # Predictor columns; stop if none
    feature_cols = [c for c in train.columns if c not in ("cell_id", "y")]
    if not feature_cols:
        raise ValueError("No predictor feature columns were found")
    # Stop if validation or test columns differ from training
    for split_name, frame in (("val", val), ("test", test)):
        split_features = [c for c in frame.columns if c not in ("cell_id", "y")]
        if split_features != feature_cols:
            raise ValueError(f"{split_name}.csv feature columns/order do not match train.csv")
    return train, val, test, feature_cols


def predict_in_batches(model, features, batch_size):
    # Predict in mini-batches and join the results
    predictions = []
    for start in range(0, features.shape[0], batch_size):
        predictions.append(model(features[start:start + batch_size]))
    return torch.cat(predictions, dim=0)


def scale_min_max(X_train, X_val, X_test):
    """Same min-max scaling convention as scale_mm() in the R model scripts —
    fit on train only, applied to val/test, zero-variance columns set to 0."""
    # Training min and range per column; a zero range becomes 1
    mins = X_train.min(axis=0)
    maxs = X_train.max(axis=0)
    ranges = maxs - mins
    zero_var = ranges == 0
    ranges = np.where(zero_var, 1.0, ranges)

    # Scale a matrix; constant columns become 0
    def apply(X):
        Xs = (X - mins) / ranges
        Xs[:, zero_var] = 0.0
        return Xs

    return apply(X_train), apply(X_val), apply(X_test), mins, ranges, zero_var


# ============================================================================
# METRICS (same definitions as the R model scripts' rmse()/r2()/sp()/pe())
# ============================================================================
def compute_metrics(y_true, y_pred):
    # RMSE, R2 (NaN if y is constant), Pearson and Spearman
    y_true = np.asarray(y_true, dtype=float)
    y_pred = np.asarray(y_pred, dtype=float)
    rmse = float(np.sqrt(np.mean((y_true - y_pred) ** 2)))
    ss_res = np.sum((y_true - y_pred) ** 2)
    ss_tot = np.sum((y_true - y_true.mean()) ** 2)
    r2 = float(1 - ss_res / ss_tot) if ss_tot > 0 else float("nan")
    pearson = float(stats.pearsonr(y_true, y_pred)[0]) if len(y_true) > 1 else float("nan")
    spearman = float(stats.spearmanr(y_true, y_pred)[0]) if len(y_true) > 1 else float("nan")
    return {"RMSE": rmse, "R2": r2, "Pearson": pearson, "Spearman": spearman}


# ============================================================================
# TRAIN ONE GENE
# ============================================================================
def train_one_gene(gene_name, gene_dir, output_dir, args, device):
    # Start the wall and CPU timers and reset the GPU memory peak
    gene_wall_start = time.time()
    gene_cpu_start = time.process_time()
    if device.type == "cuda" and torch.cuda.is_available():
        torch.cuda.reset_peak_memory_stats(device)

    print(f"\n=== Processing Gene: {gene_name} ===")
    # Read the gene's splits
    train_df, val_df, test_df, feature_cols = load_gene_data(gene_dir)
    n_features = len(feature_cols)
    print(f"  Features: {n_features} | Train: {len(train_df)} cells, "
          f"Val: {len(val_df)} cells, Test: {len(test_df)} cells")

    # Feature matrices and targets as float32
    X_train_raw = train_df[feature_cols].to_numpy(dtype=np.float32)
    X_val_raw = val_df[feature_cols].to_numpy(dtype=np.float32)
    X_test_raw = test_df[feature_cols].to_numpy(dtype=np.float32)
    y_train = train_df["y"].to_numpy(dtype=np.float32)
    y_val = val_df["y"].to_numpy(dtype=np.float32)
    y_test = test_df["y"].to_numpy(dtype=np.float32)

    # Stop on non-finite values
    for array_name, values in (
        ("X_train", X_train_raw), ("X_val", X_val_raw), ("X_test", X_test_raw),
        ("y_train", y_train), ("y_val", y_val), ("y_test", y_test),
    ):
        if not np.isfinite(values).all():
            raise ValueError(f"{array_name} contains NA, NaN, or infinite values")

    # Min-max scale with the training values
    X_train, X_val, X_test, mins, ranges, zero_var = scale_min_max(X_train_raw, X_val_raw, X_test_raw)

    # Standardize the target with the training mean and SD; a zero SD becomes 1
    y_mu = float(y_train.mean())
    y_sd = float(y_train.std())
    if not np.isfinite(y_sd) or y_sd == 0:
        y_sd = 1.0
    y_train_s = (y_train - y_mu) / y_sd
    y_val_s = (y_val - y_mu) / y_sd

    # Seeds
    torch.manual_seed(args.seed)
    np.random.seed(args.seed)

    # Model on the chosen device
    model = TabularResNet(n_features, hidden_dim=args.hidden_dim, n_blocks=args.n_blocks,
                           dropout=args.dropout).to(device)
    # Weight decay on weight matrices only
    decay_params, no_decay_params = [], []
    for name, param in model.named_parameters():
        if param.ndim <= 1 or name.endswith(".bias"):
            no_decay_params.append(param)  # BatchNorm weight/bias, Linear biases
        else:
            decay_params.append(param)      # Linear weight matrices only
    optimizer = torch.optim.AdamW(
        [
            {"params": decay_params, "weight_decay": args.weight_decay},
            {"params": no_decay_params, "weight_decay": 0.0},
        ],
        lr=args.lr,
    )
    # Mean squared error loss
    loss_fn = nn.MSELoss()

    # Tensors on the device
    X_train_t = torch.from_numpy(X_train).to(device)
    y_train_t = torch.from_numpy(y_train_s).to(device)
    X_val_t = torch.from_numpy(X_val).to(device)
    y_val_t = torch.from_numpy(y_val_s).to(device)
    X_test_t = torch.from_numpy(X_test).to(device)

    # Stop with fewer than two training cells
    n_train = X_train_t.shape[0]
    if n_train < 2:
        raise ValueError("ResNet requires at least two training observations because it uses batch normalization")
    # Best validation loss, its weights and epoch, and epochs without improvement
    best_val_loss = float("inf")
    best_state = None
    best_epoch = -1
    epochs_without_improvement = 0

    print("  -> Training ResNet...")
    # Train in shuffled mini-batches, then score the validation cells
    for epoch in range(args.epochs):
        model.train()
        perm = torch.randperm(n_train, device=device)
        for start in range(0, n_train, args.batch_size):
            idx = perm[start:start + args.batch_size]
            # BatchNorm1d cannot train on a singleton final batch. Skipping it
            # preserves the architecture and a different observation is omitted
            # after the next epoch's shuffle.
            if idx.numel() < 2:
                continue
            optimizer.zero_grad()
            pred = model(X_train_t[idx])
            loss = loss_fn(pred, y_train_t[idx])
            loss.backward()
            optimizer.step()

        model.eval()
        with torch.no_grad():
            val_pred = predict_in_batches(model, X_val_t, args.batch_size)
            val_loss = loss_fn(val_pred, y_val_t).item()

        # Keep the best weights; stop after patience epochs without improvement
        if val_loss < best_val_loss - 1e-6:
            best_val_loss = val_loss
            best_state = {k: v.detach().clone() for k, v in model.state_dict().items()}
            best_epoch = epoch
            epochs_without_improvement = 0
        else:
            epochs_without_improvement += 1
            if epochs_without_improvement >= args.patience:
                print(f"  Early stopping at epoch {epoch} (best epoch: {best_epoch}, best val loss: {best_val_loss:.4f})")
                break

    # Restore the best weights
    if best_state is None:
        raise RuntimeError("Training never produced a finite validation loss")
    model.load_state_dict(best_state)
    print(f"  done (best_epoch={best_epoch})")

    # Predict every split and return to the original target scale
    model.eval()
    with torch.no_grad():
        pred_train = predict_in_batches(model, X_train_t, args.batch_size).cpu().numpy()
        pred_val = predict_in_batches(model, X_val_t, args.batch_size).cpu().numpy()
        pred_test = predict_in_batches(model, X_test_t, args.batch_size).cpu().numpy()

        pred_train = pred_train * y_sd + y_mu
        pred_val = pred_val * y_sd + y_mu
        pred_test = pred_test * y_sd + y_mu

    # ---- Metrics (same schema as 10_xgboost_model.R's metrics.csv) ----
    rows = []
    for split_name, y_true, y_pred in [("Train", y_train, pred_train),
                                        ("Val", y_val, pred_val),
                                        ("Test", y_test, pred_test)]:
        m = compute_metrics(y_true, y_pred)
        rows.append({"Model": "ResNet", "Split": split_name, **m,
                     "Gene": gene_name, "GeneSet": args.gene_set,
                     "N_Features": n_features, "Best_Epoch": best_epoch})
    metrics_df = pd.DataFrame(rows)

    # Save the metrics
    gene_output_dir = os.path.join(output_dir, gene_name)
    os.makedirs(gene_output_dir, exist_ok=True)
    metrics_df.to_csv(os.path.join(gene_output_dir, "metrics.csv"), index=False)
    # Time, memory and size of this gene's run
    resource_df = pd.DataFrame([{
        "Sample": args.sample_name,
        "Gene": gene_name,
        "GeneSet": args.gene_set,
        "Model": "ResNet",
        "Timing_Scope": "train_predict_save",
        "Wall_Seconds": time.time() - gene_wall_start,
        "Process_CPU_Seconds": time.process_time() - gene_cpu_start,
        "Max_RSS_MB": current_peak_rss_mb(),
        "Peak_CUDA_Allocated_MB": current_cuda_peak_mb(device),
        "N_Features": n_features,
        "N_Train": len(train_df),
        "N_Validation": len(val_df),
        "N_Test": len(test_df),
        "Device": str(device),
        "Recorded_At": time.strftime("%Y-%m-%dT%H:%M:%S"),
    }])
    resource_df.to_csv(os.path.join(gene_output_dir, "model_resource_usage.csv"), index=False)

    # Save the predictions of each split
    pd.DataFrame({"Cell_ID": train_df["cell_id"], "Actual": y_train, "ResNet": pred_train}).to_csv(
        os.path.join(gene_output_dir, "predictions_train.csv"), index=False)
    pd.DataFrame({"Cell_ID": val_df["cell_id"], "Actual": y_val, "ResNet": pred_val}).to_csv(
        os.path.join(gene_output_dir, "predictions_val.csv"), index=False)
    pd.DataFrame({"Cell_ID": test_df["cell_id"], "Actual": y_test, "ResNet": pred_test}).to_csv(
        os.path.join(gene_output_dir, "predictions_test.csv"), index=False)

    # Save the weights and the settings needed to reuse the model
    if args.save_model:
        torch.save(model.state_dict(), os.path.join(gene_output_dir, "resnet_model.pt"))
        metadata = {
            "sample_name": args.sample_name, "gene_name": gene_name, "gene_set": args.gene_set,
            "best_epoch": best_epoch, "best_val_loss": best_val_loss, "seed": args.seed,
            "hyperparameters": {
                "hidden_dim": args.hidden_dim, "n_blocks": args.n_blocks, "dropout": args.dropout,
                "lr": args.lr, "weight_decay": args.weight_decay,
                "batch_size": args.batch_size, "patience": args.patience,
            },
            "preprocessing": {
                "feature_names": feature_cols,
                "mins": mins.tolist(), "ranges": ranges.tolist(), "zero_variance": zero_var.tolist(),
                "target_mean": y_mu, "target_std": y_sd,
            },
        }
        with open(os.path.join(gene_output_dir, "resnet_model_metadata.json"), "w") as f:
            json.dump(metadata, f, indent=2)

    print(f"  Saved outputs to: {gene_output_dir}")
    return metrics_df


# ============================================================================
# AGGREGATE (same shape as the R scripts' aggregate_results())
# ============================================================================
def aggregate_results(all_metrics, statuses, output_dir):
    # Save all genes' metrics and the median and mean metrics per model and split
    if all_metrics:
        combined = pd.concat(all_metrics, ignore_index=True)
        combined.to_csv(os.path.join(output_dir, "all_genes_combined_metrics.csv"), index=False)
        print(f"  Saved combined metrics for {combined['Gene'].nunique()} genes")

        summary = (
            combined.groupby(["Model", "Split"])
            .agg(N_Genes=("Gene", "nunique"), Median_R2=("R2", "median"), Median_RMSE=("RMSE", "median"),
                 Median_Pearson=("Pearson", "median"), Median_Spearman=("Spearman", "median"),
                 Mean_R2=("R2", "mean"), SD_R2=("R2", "std"))
            .reset_index()
        )
        summary.to_csv(os.path.join(output_dir, "summary_statistics.csv"), index=False)

        # Print the test summary
        print("\nPerformance Summary (Test Set, median-based):")
        print(summary[summary["Split"] == "Test"].to_string(index=False))

    # Save the status table and print the counts
    status_df = pd.DataFrame(statuses)
    status_df.to_csv(os.path.join(output_dir, "processing_status.csv"), index=False)
    n_success = (status_df["Status"] == "success").sum()
    print(f"\nProcessing Summary: {n_success} succeeded, {len(status_df) - n_success} failed")


# ============================================================================
# MAIN
# ============================================================================
def main():
    # Options; the set label defaults to the input folder name
    args = get_args()
    if args.gene_set is None:
        args.gene_set = os.path.basename(os.path.normpath(args.input_dir))

    # Print the banner
    print()
    print("=" * 70)
    print("STEP 120: Model Training (ResNet, native PyTorch)")
    print("=" * 70)

    # Use the GPU when it works and --use-cpu is not set
    gpu_ok, gpu_msg = check_gpu_available()
    use_gpu = gpu_ok and not args.use_cpu
    device = torch.device("cuda" if use_gpu else "cpu")
    print(f"\nDevice: {device} ({gpu_msg})")
    print(f"Input directory: {args.input_dir}")
    print(f"Output directory: {args.output_dir}")

    # Exit if the input folder is missing
    if not os.path.isdir(args.input_dir):
        print(f"ERROR: Input directory not found: {args.input_dir}")
        print("Run R/11_export_features_for_pytorch.R first.")
        sys.exit(1)

    # Genes: the given list (exit if any is missing), else every gene folder
    if args.genes:
        gene_names = [g.strip() for g in args.genes.split(",") if g.strip()]
        missing = [g for g in gene_names if not os.path.isdir(os.path.join(args.input_dir, g))]
        if missing:
            print(f"ERROR: requested gene(s) not found in {args.input_dir}: {', '.join(missing)}")
            sys.exit(1)
    else:
        gene_names = sorted(
            d for d in os.listdir(args.input_dir)
            if os.path.isdir(os.path.join(args.input_dir, d))
        )

    # Exit if there is no gene
    if not gene_names:
        print(f"ERROR: no gene subfolders found in {args.input_dir}")
        sys.exit(1)

    print(f"\nProcessing {len(gene_names)} gene(s)...")
    os.makedirs(args.output_dir, exist_ok=True)

    # Train each gene; record success or the error
    all_metrics = []
    statuses = []
    start_time = time.time()
    for gene_name in gene_names:
        gene_dir = os.path.join(args.input_dir, gene_name)
        try:
            metrics_df = train_one_gene(gene_name, gene_dir, args.output_dir, args, device)
            all_metrics.append(metrics_df)
            statuses.append({"Gene": gene_name, "Status": "success", "Error": None,
                             "GeneSet": args.gene_set})
        except Exception as e:
            print(f"  FAILED: {gene_name}: {e}")
            statuses.append({"Gene": gene_name, "Status": "failed", "Error": str(e),
                             "GeneSet": args.gene_set})

    # Print the time and rate
    elapsed = time.time() - start_time
    print(f"\nCompleted processing {len(gene_names)} genes in {elapsed:.1f} seconds "
          f"({len(gene_names) / elapsed:.2f} genes/sec)")

    # Write the combined tables unless --skip-aggregate is set
    if args.skip_aggregate:
        print("\nSkipping aggregate output because --skip-aggregate was set.")
    else:
        print("\n=== Aggregating results ===")
        aggregate_results(all_metrics, statuses, args.output_dir)

    # Exit with status 1 if any gene failed
    n_failed = sum(status["Status"] != "success" for status in statuses)
    if n_failed:
        print(f"ERROR: ResNet failed for {n_failed} gene(s). See processing_status.csv for details.")
        sys.exit(1)

    # Print the completion banner
    print()
    print("=" * 70)
    print("STEP 120 COMPLETE - ResNet training finished")
    print("=" * 70)
    print(f"\nOutput directory: {args.output_dir}\n")


if __name__ == "__main__":
    main()

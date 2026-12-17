#!/usr/bin/env python3
"""Aggregate chunked per-gene PyTorch model outputs into pipeline summary files."""

import argparse
import os
import sys

import pandas as pd


def main():
    # Command-line options
    parser = argparse.ArgumentParser(description="Aggregate per-gene PyTorch model outputs")
    parser.add_argument("--input-dir", required=True, help="PyTorch export directory with expected gene folders")
    parser.add_argument("--output-dir", required=True, help="Model output directory with per-gene metrics.csv files")
    parser.add_argument("--model", required=True, help="Model label used for messages only")
    parser.add_argument("--gene-set", required=True)
    parser.add_argument("--sample-name", required=True)
    args = parser.parse_args()

    # Stop if the export folder is missing, then create the output folder
    if not os.path.isdir(args.input_dir):
        sys.exit(f"Input directory not found: {args.input_dir}")
    os.makedirs(args.output_dir, exist_ok=True)

    # Expected genes: the gene folders of the export; exit if none
    expected_genes = sorted(
        name for name in os.listdir(args.input_dir)
        if os.path.isdir(os.path.join(args.input_dir, name))
    )
    if not expected_genes:
        sys.exit(f"No gene folders found in: {args.input_dir}")

    # Read each gene's metrics; record success or the reason it failed
    metrics_frames = []
    statuses = []
    for gene in expected_genes:
        metrics_path = os.path.join(args.output_dir, gene, "metrics.csv")
        if not os.path.isfile(metrics_path):
            statuses.append({"Gene": gene, "Status": "failed", "Error": "missing metrics.csv", "GeneSet": args.gene_set})
            continue
        try:
            df = pd.read_csv(metrics_path)
            if df.empty:
                raise ValueError("metrics.csv is empty")
            metrics_frames.append(df)
            statuses.append({"Gene": gene, "Status": "success", "Error": None, "GeneSet": args.gene_set})
        except Exception as exc:
            statuses.append({"Gene": gene, "Status": "failed", "Error": str(exc), "GeneSet": args.gene_set})

    # Save the status table
    status_df = pd.DataFrame(statuses)
    status_df.to_csv(os.path.join(args.output_dir, "processing_status.csv"), index=False)

    # Exit if no gene succeeded
    if not metrics_frames:
        sys.exit("No successful per-gene metrics were found; cannot aggregate.")

    # Save all per-gene metrics in one table
    combined = pd.concat(metrics_frames, ignore_index=True)
    combined.to_csv(os.path.join(args.output_dir, "all_genes_combined_metrics.csv"), index=False)

    # Median and mean metrics per model and split
    summary = (
        combined.groupby(["Model", "Split"])
        .agg(
            N_Genes=("Gene", "nunique"),
            Median_R2=("R2", "median"),
            Median_RMSE=("RMSE", "median"),
            Median_Pearson=("Pearson", "median"),
            Median_Spearman=("Spearman", "median"),
            Mean_R2=("R2", "mean"),
            SD_R2=("R2", "std"),
        )
        .reset_index()
    )
    summary.to_csv(os.path.join(args.output_dir, "summary_statistics.csv"), index=False)

    # Print the success count; exit with status 1 if any gene is missing or failed
    n_success = int((status_df["Status"] == "success").sum())
    n_failed = len(status_df) - n_success
    print(f"Aggregated {n_success}/{len(status_df)} genes for {args.sample_name} {args.gene_set} {args.model}.")
    if n_failed:
        print(f"WARNING: {n_failed} expected gene(s) are missing or failed; see processing_status.csv.")
        sys.exit(1)


if __name__ == "__main__":
    main()

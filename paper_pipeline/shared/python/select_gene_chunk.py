#!/usr/bin/env python3
"""Select a deterministic comma-separated gene chunk from a PyTorch export dir."""

import argparse
import math
import os
import sys


def main():
    # Command-line options
    parser = argparse.ArgumentParser(description="Select one gene chunk from per-gene export folders")
    parser.add_argument("--input-dir", required=True)
    parser.add_argument("--chunk-index", type=int, required=True, help="1-based chunk index")
    parser.add_argument("--chunks", type=int, required=True, help="Total number of chunks")
    args = parser.parse_args()

    # Check the chunk numbers and the input folder
    if args.chunks < 1:
        parser.error("--chunks must be >= 1")
    if args.chunk_index < 1 or args.chunk_index > args.chunks:
        parser.error("--chunk-index must be between 1 and --chunks")
    if not os.path.isdir(args.input_dir):
        sys.exit(f"Input directory not found: {args.input_dir}")

    # Gene folders in sorted order; exit if none
    genes = sorted(
        name for name in os.listdir(args.input_dir)
        if os.path.isdir(os.path.join(args.input_dir, name))
    )
    if not genes:
        sys.exit(f"No gene folders found in: {args.input_dir}")

    # Genes of the requested chunk, printed comma-separated
    chunk_size = int(math.ceil(len(genes) / float(args.chunks)))
    start = (args.chunk_index - 1) * chunk_size
    end = min(start + chunk_size, len(genes))
    selected = genes[start:end]
    print(",".join(selected))


if __name__ == "__main__":
    main()

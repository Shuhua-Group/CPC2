#!/usr/bin/env python3

import argparse
import gzip
import math
from pathlib import Path

import numpy as np
from scipy.stats import norm, rankdata


def open_text(path, mode="rt"):
    path = Path(path)
    if path.suffix == ".gz":
        return gzip.open(path, mode)
    return path.open(mode, encoding="utf-8")


def inverse_normal_transform(values):
    if not np.isfinite(values).all():
        raise ValueError("Expression matrix contains NaN or Inf values.")
    if np.all(values == values[0]):
        return np.zeros_like(values, dtype=np.float64)

    ranks = rankdata(values, method="average")
    quantiles = (ranks - 0.5) / values.size
    return norm.ppf(quantiles)


def format_values(values):
    return "\t".join(f"{value:.8g}" for value in values)


def parse_args():
    parser = argparse.ArgumentParser(
        description=(
            "Normalize a phenotype BED file for QTL mapping. "
            "Default workflow: filter low-expression genes, log2(x+1), "
            "then apply per-gene inverse normal transform across samples."
        )
    )
    parser.add_argument("--input", required=True, help="Input BED/TSV file")
    parser.add_argument("--output", required=True, help="Output BED/TSV file")
    parser.add_argument(
        "--min-expr",
        type=float,
        default=0.1,
        help="Keep genes with expression > this threshold in enough samples [0.1]",
    )
    parser.add_argument(
        "--min-fraction",
        type=float,
        default=0.2,
        help="Minimum sample fraction required above min-expr [0.2]",
    )
    parser.add_argument(
        "--pseudocount",
        type=float,
        default=1.0,
        help="Pseudocount added before log2 transform [1.0]",
    )
    parser.add_argument(
        "--skip-log2",
        action="store_true",
        help="Skip log2(x + pseudocount)",
    )
    parser.add_argument(
        "--skip-int",
        action="store_true",
        help="Skip per-gene inverse normal transform",
    )
    return parser.parse_args()


def main():
    args = parse_args()

    if not 0 <= args.min_fraction <= 1:
        raise ValueError("--min-fraction must be between 0 and 1.")
    if args.pseudocount < 0:
        raise ValueError("--pseudocount must be non-negative.")

    kept = 0
    filtered = 0

    with open_text(args.input) as fin, open_text(args.output, "wt") as fout:
        header = fin.readline()
        if not header:
            raise ValueError("Input file is empty.")

        header_fields = header.rstrip("\n").split("\t")
        if len(header_fields) < 5:
            raise ValueError("Input must contain 4 BED columns plus at least 1 sample column.")

        fout.write(header)
        sample_count = len(header_fields) - 4
        min_samples = max(1, math.ceil(sample_count * args.min_fraction))

        for line_number, line in enumerate(fin, start=2):
            fields = line.rstrip("\n").split("\t")
            if len(fields) != len(header_fields):
                raise ValueError(
                    f"Line {line_number} has {len(fields)} columns, expected {len(header_fields)}."
                )

            values = np.array(fields[4:], dtype=np.float64)
            if (values < 0).any():
                raise ValueError(f"Line {line_number} contains negative expression values.")

            if np.count_nonzero(values > args.min_expr) < min_samples:
                filtered += 1
                continue

            if not args.skip_log2:
                values = np.log2(values + args.pseudocount)

            if not args.skip_int:
                values = inverse_normal_transform(values)

            fout.write("\t".join(fields[:4]) + "\t" + format_values(values) + "\n")
            kept += 1

    print(f"Samples: {sample_count}")
    print(f"Kept genes: {kept}")
    print(f"Filtered genes: {filtered}")


if __name__ == "__main__":
    main()
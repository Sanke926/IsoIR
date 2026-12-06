"""Build the cohort matrix and group input for the paper's limma script."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def read_counts(path, mode):
    table = pd.read_csv(path, sep="\t")
    if mode == "iread":
        counts = table.set_index("intron_id")["fragments"]
    elif mode == "collapsed":
        counts = table.groupby("independent_intron", sort=False)["allocated_reads"].sum()
    else:
        event = (table["independent_intron"] + "_" + table["intron_in_isoform"]
                 + "_" + table["isoform_id"])
        counts = pd.Series(table["allocated_reads"].to_numpy(), index=event)
    if counts.empty or not counts.index.is_unique:
        raise ValueError(f"Empty input or duplicate event in {path}")
    if not np.isfinite(counts).all() or (counts < 0).any():
        raise ValueError(f"Invalid count in {path}")
    return counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("samples", type=Path, help="TSV manifest described in docs/reproduction.md")
    parser.add_argument("output", type=Path, help="New output directory")
    parser.add_argument("--mode", choices=["isoir", "collapsed", "iread"], default="isoir")
    args = parser.parse_args()
    samples = pd.read_csv(args.samples, sep="\t", dtype={"sample": str, "group": str, "counts": str})
    required = ["sample", "group", "paired_fragment_depth", "counts"]
    if samples[required].isna().any().any() or samples["sample"].duplicated().any():
        parser.error("The manifest has missing fields or duplicate sample IDs.")
    if set(samples["group"]) != {"exp", "ctrl"}:
        parser.error("The manifest needs both exp and ctrl samples.")
    if samples["sample"].str.contains(r"[,\r\n]").any():
        parser.error("Sample IDs cannot contain delimiters or line breaks.")
    depths = pd.to_numeric(samples["paired_fragment_depth"], errors="raise")
    if not np.isfinite(depths).all() or (depths <= 0).any():
        parser.error("Paired-fragment depths must be finite and positive.")
    samples["paired_fragment_depth"] = depths
    samples = pd.concat([samples[samples["group"] == group] for group in ("exp", "ctrl")])
    offset = 2 / (depths.mean() / 1e6)
    first = read_counts(args.samples.parent / samples.iloc[0]["counts"], args.mode)
    matrix = np.empty((len(first), len(samples)))
    for index, row in enumerate(samples.itertuples(index=False)):
        counts = first if index == 0 else read_counts(args.samples.parent / row.counts, args.mode)
        if len(counts) != len(first) or not counts.index.isin(first.index).all():
            raise ValueError(f"Event family differs for sample {row.sample}")
        matrix[:, index] = np.log2(counts.reindex(first.index).to_numpy()
                                   / row.paired_fragment_depth * 1e6 + offset)
    args.output.mkdir()
    names = samples["sample"]
    pd.DataFrame(matrix, index=first.index, columns=names).to_csv(
        args.output / "matrix.csv.gz", index_label="id", float_format="%.11g")
    with (args.output / "groups.csv").open("w", encoding="utf-8") as handle:
        for group in ("exp", "ctrl"):
            handle.write(",".join([group, *names[samples["group"] == group]]) + "\n")


if __name__ == "__main__":
    main()

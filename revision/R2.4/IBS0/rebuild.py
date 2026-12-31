#!/usr/bin/env python3
"""Rebuild the two IBS0 tables from a complete autosomal common-RAF query."""
import argparse
import csv
import math
from pathlib import Path

CHROMS = tuple(map(str, range(1, 23)))
FILTERS = ("all_common", "both_GP99")
HEADER = ("chromosome filter sites IBS0 observed percent expected_unrelated "
          "expected_full_siblings observed_over_full_sibling").split()


def call(gt, gp):
    gt = gt.replace("|", "/")
    if gt not in {"0/0", "0/1", "1/0", "1/1"}:
        raise ValueError("invalid diploid genotype")
    probs = [float(x) for x in gp.split(",")]
    # Match the numeric tolerance used for imputed probabilities in the study.
    if len(probs) != 3 or not all(math.isfinite(p) and -0.001 <= p <= 1.001 for p in probs):
        raise ValueError("invalid posterior probabilities")
    return gt, max(probs)


def aggregate(lines):
    counts = {(c, f): [0, 0, 0.0] for c in CHROMS for f in FILTERS}
    previous = {c: 0 for c in CHROMS}
    for num, line in enumerate(lines, 1):
        try:
            chrom, pos, raf, g1, p1, g2, p2 = line.rstrip("\r\n").split("\t")
            # bcftools already selected RAF[0] in [0.1, 0.9] before text export.
            p = float(raf.split(",")[0])
            if (chrom not in CHROMS or not pos.isdecimal() or int(pos) < 1
                    or int(pos) < previous[chrom] or not 0.099999 <= p <= 0.900001):
                raise ValueError("invalid autosomal common-RAF record")
            previous[chrom] = int(pos)
            a, x = call(g1, p1)
            b, y = call(g2, p2)
        except ValueError:
            raise ValueError(f"Invalid query at line {num}: check columns, coordinates, RAF, GT and GP") from None
        opposite = {a, b} == {"0/0", "1/1"}
        q = 1 - p
        for filt in FILTERS:
            if filt == "both_GP99" and min(x, y) < 0.99:
                continue
            row = counts[chrom, filt]
            row[0] += 1
            row[1] += opposite
            row[2] += 2*p*p*q*q
    for key, (n, _, _) in counts.items():
        if not n:
            raise ValueError(f"No qualifying records for {key}")
    for filt in FILTERS:
        counts["1-22", filt] = [sum(column) for column in zip(*(counts[c, filt] for c in CHROMS))]
    return counts


def rebuild(source, output):
    if output.exists():
        raise FileExistsError("Choose a new output directory")
    with source.open(encoding="utf-8") as rows:
        counts = aggregate(rows)
    output.mkdir()
    for name, chroms in (("autosomes", CHROMS), ("overall", ("1-22",))):
        with (output / (name + ".tsv")).open("x", encoding="utf-8", newline="") as out:
            writer = csv.writer(out, delimiter="\t", lineterminator="\n")
            writer.writerow(HEADER)
            for c in chroms:
                for filt in FILTERS:
                    n, k, total = counts[c, filt]
                    obs, unrelated = k/n, total/n
                    sibling = unrelated/4
                    writer.writerow([c, filt, n, k, f"{obs:.10f}", f"{100*obs:.8f}",
                                     f"{unrelated:.10f}", f"{sibling:.10f}", f"{obs/sibling:.8f}"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("query", type=Path)
    parser.add_argument("new_directory", type=Path)
    args = parser.parse_args()
    rebuild(args.query, args.new_directory)

#!/usr/bin/env python3
"""R2.4: within-pair uncertainty from the original and 22 deleted TKGWV2 HRCs.

Usage: python3 intervals.py OUTPUT_DIRECTORY
The numerator/denominator summaries alone are not HRC estimates. Always use
the upstream recomputation of the coefficient after dropping each autosome.
"""
import csv
import json
import math
import sys
from collections import Counter
from itertools import product
from pathlib import Path


GROUPS = ("nu_nu", "fu_fu", "15nu_16fu", "16nu_15fu")
STATES = ("raw", "trim5", "bamrefine5", "rescale5")
PANELS = ("native", "shared", "shared_tv")
B = 22
T975 = 2.079613844727662
CUT = 0.1875
COUNTS = ("n", "counts0", "counts4")


def require(condition, detail):
    if not condition:
        raise ValueError(str(detail))


def degree(x):
    # Use unrounded coefficients and the inequalities in plink2tkrelated.R.
    if x < 0.0625:
        return "unrelated"
    if x < CUT:
        return "second_degree"
    if x < 0.3126:
        return "first_degree"
    return "same_or_twins"


def position(stats, cutoff):
    if stats["lo"] > cutoff:
        return "above"
    if stats["hi"] < cutoff:
        return "below"
    return "includes"


def jackknife(x):
    # x[0] is the full estimate. Pair before calculating variation: corresponding
    # deletions in different treatments refer to exactly the same chromosome.
    require(len(x) == B + 1 and all(map(math.isfinite, x)), "invalid HRC vector")
    deleted = x[1:]
    mean = math.fsum(deleted) / B
    se = math.sqrt((B - 1) / B * math.fsum((v - mean) ** 2 for v in deleted))
    return dict(se=se, lo=x[0] - T975 * se, hi=x[0] + T975 * se,
                bias_corrected=B * x[0] - (B - 1) * mean,
                omit_min=min(deleted), omit_max=max(deleted))


def read_estimates(path):
    rows = {}
    expected = set(product(GROUPS, STATES, PANELS, range(B + 1)))
    with path.open(encoding="utf-8", newline="") as src:
        reader = csv.DictReader(src, delimiter="\t")
        needs = {"group", "state", "panel", "omit", "hrc", *COUNTS}
        require(needs <= set(reader.fieldnames or ()), "estimates.tsv header")
        for row in reader:
            key = row["group"], row["state"], row["panel"], int(row["omit"])
            require(key in expected and key not in rows, ("unexpected/duplicate", key))
            counts = {k: int(row[k]) for k in COUNTS}
            require(counts["n"] > 0 and min(counts.values()) >= 0 and
                    counts["n"] == counts["counts0"] + counts["counts4"],
                    ("invalid counts", key, counts))
            rows[key] = dict(hrc=float(row["hrc"]), **counts)
    require(set(rows) == expected, ("missing rows", sorted(expected - set(rows))[:5]))
    return rows


def verify_counts(rows):
    # Check both whole-panel and per-autosome nesting, using full minus
    # deletion to recover each omitted block. Equal counts alone cannot prove
    # SNP identity: the upstream site intersection must enforce that separately.
    blocks = {}
    for g, s, p in product(GROUPS, STATES, PANELS):
        full = rows[g, s, p, 0]
        blocks[g, s, p, 0] = {k: full[k] for k in COUNTS}
        for i in range(1, B + 1):
            omitted = {k: full[k] - rows[g, s, p, i][k] for k in COUNTS}
            require(omitted["n"] > 0 and min(omitted.values()) >= 0 and
                    omitted["n"] == omitted["counts0"] + omitted["counts4"],
                    ("invalid chromosome counts", g, s, p, i, omitted))
            blocks[g, s, p, i] = omitted
        for k in COUNTS:
            require(sum(blocks[g, s, p, i][k] for i in range(1, B + 1)) == full[k],
                    ("chromosome sum", g, s, p, k))
    for g, i in product(GROUPS, range(B + 1)):
        for p in ("shared", "shared_tv"):
            require(len({rows[g, s, p, i]["n"] for s in STATES}) == 1,
                    ("unequal common panel sizes", g, p, i))
        for s, k in product(STATES, COUNTS):
            native, shared, tv = (blocks[g, s, p, i][k] for p in PANELS)
            require(native >= shared >= tv, ("panel nesting", g, s, k, i))


def subtract(x, y):
    return [a - b for a, b in zip(x, y)]


def contrast(g, p, a, b, x):
    stats = jackknife(x)
    return dict(group=g, panel=p, contrast=a + "_minus_" + b, estimate=x[0],
                **stats, interval_vs_zero=position(stats, 0.0))


def summarize(rows):
    values, states, contrasts = {}, [], []
    for g, s, p in product(GROUPS, STATES, PANELS):
        full = rows[g, s, p, 0]
        x = [rows[g, s, p, i]["hrc"] for i in range(B + 1)]
        values[g, s, p] = x
        stats = jackknife(x)
        d = degree(x[0])
        calls = Counter(map(degree, x[1:]))
        first, second = calls["first_degree"], calls["second_degree"]
        states.append(dict(group=g, state=s, panel=p, n=full["n"],
                           counts0=full["counts0"], counts4=full["counts4"],
                           hrc=x[0], **stats, hrc_minus_cutoff=x[0] - CUT,
                           degree=d, interval_vs_cutoff=position(stats, CUT),
                           omit_first=first, omit_second=second,
                           omit_other=B - first - second, omit_same_degree=calls[d]))
    for g in GROUPS:
        shifts = {}
        for p in PANELS:
            for a, b in (("trim5", "raw"), ("bamrefine5", "raw"),
                         ("rescale5", "raw"), ("rescale5", "bamrefine5")):
                x = subtract(values[g, a, p], values[g, b, p])
                contrasts.append(contrast(g, p, a, b, x))
                if b == "raw":
                    shifts[p, a] = x
        # Difference of paired changes, not the difference of two marginal CIs.
        for a in STATES[1:]:
            x = subtract(shifts["shared_tv", a], shifts["shared", a])
            contrasts.append(contrast(g, "shared_tv_minus_shared", a, "raw", x))
    require((len(states), len(contrasts)) == (48, 60), "summary size")
    return states, contrasts


def write_tsv(path, data):
    with path.open("x", encoding="utf-8", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(data[0]), delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)


def main(folder):
    rows = read_estimates(folder / "estimates.tsv")
    verify_counts(rows)
    states, contrasts = summarize(rows)
    write_tsv(folder / "states.tsv", states)
    write_tsv(folder / "contrasts.tsv", contrasts)
    qc = dict(status="PASS", estimates=len(rows), states=len(states),
              contrasts=len(contrasts), autosomes=B, df=B - 1, t975=T975,
              ci_center="full estimate", cutoff=CUT, first_if="0.1875 <= HRC < 0.3126",
              verified=["complete unique keys", "chromosome count decomposition",
                        "nested panel counts", "equal post-QC shared counts across states"],
              contrast_sign="first minus second; shared_tv_minus_shared = (treatment - raw) on shared_tv minus (treatment - raw) on shared",
              scope="Within-pair autosomal variation conditional on archived genotypes. Leave-out calls are not independent probabilities.")
    with (folder / "interval_qc.json").open("x", encoding="utf-8") as out:
        json.dump(qc, out, indent=2, allow_nan=False)
        out.write("\n")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
